//! Inspect saved J1 reports without a project locus, a probe, or a new analysis.
use super::functional_groups::group_worker;
use crate::engine::{
    GentleEngine, JunctionComparisonReport as Report, JunctionComparisonRequest as Request,
    SequenceGenomeAnchorSummary as Anchor,
    gene_probe_navigation::{
        ProbeFocus,
        junction::{JunctionPick, JunctionSession},
    },
};
use eframe::egui::{self, Ui};
use gentle_protocol::gene_set_heatmap::{HeatmapFormat as Format, HeatmapInput};
use std::io::Write;
use std::path::PathBuf;
use std::sync::{Arc, RwLock, mpsc};

#[path = "junction_matrix_grid.rs"]
mod grid;
use grid::Matrix;

enum Action {
    FindWindows(usize),
    Open(JunctionPick, String),
    Export(Format, &'static str),
}

enum Output {
    Comparison(Arc<JunctionSession>),
    Windows(Vec<Anchor>),
    Focus(ProbeFocus),
    Staged(tempfile::NamedTempFile, PathBuf),
}
type Outcome = Result<Output, String>;

pub(super) struct JunctionView {
    project: Option<(u64, u64)>,
    request: Request,
    matrix: Option<Matrix>,
    pending: Option<mpsc::Receiver<Outcome>>,
    status: String,
}

impl Default for JunctionView {
    fn default() -> Self {
        Self {
            project: None,
            request: Request {
                gene_id: String::new(),
                assembly: String::new(),
                reference_fasta: String::new(),
                reports: Vec::new(),
                format: Format::Json,
            },
            matrix: None,
            pending: None,
            status: String::new(),
        }
    }
}

fn stage(request: &Request, report: &Report, format: Format, path: PathBuf) -> Outcome {
    let text = report.export_junction_comparison(format)?;
    let parent = path.parent().ok_or("Choose a destination directory")?;
    let mut file = tempfile::NamedTempFile::new_in(parent).map_err(|e| e.to_string())?;
    file.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    GentleEngine::recheck_junction_comparison(request, report, None).map_err(|e| {
        format!(
            "Check the original J1 reports and FASTA before exporting: {}",
            e.message
        )
    })?;
    Ok(Output::Staged(file, path))
}

impl JunctionView {
    pub(super) fn bind_project(&mut self, instance: u64, revision: u64) {
        if let Some((old, version)) = self.project
            && (old, version) != (instance, revision)
        {
            if old != instance {
                *self = Self::default();
            } else {
                self.stop_waiting();
                // The comparison has no project data. Only its DNA links are stale.
                if let Some(matrix) = &mut self.matrix {
                    matrix.windows.clear();
                }
            }
        }
        self.project = Some((instance, revision));
    }

    pub(super) fn stop_waiting(&mut self) {
        if self.pending.take().is_some() {
            self.status = "Stopped waiting. Any late result will be discarded.".into();
        }
    }

    pub(super) fn return_to_cell(&mut self, pick: &JunctionPick) {
        if self.matrix.as_mut().is_some_and(|m| m.reveal(pick)) {
            self.stop_waiting();
            self.status.clear();
        } else {
            self.status = "The original junction comparison is no longer active.".into();
        }
    }

    fn start(&mut self, activity: &'static str, work: impl FnOnce() -> Outcome + Send + 'static) {
        if self.pending.is_some() {
            return;
        }
        match group_worker("junction-comparison", activity, work) {
            Ok(rx) => {
                self.pending = Some(rx);
                self.status = activity.into();
            }
            Err(e) => self.status = e.to_string(),
        }
    }

    fn poll(&mut self, engine: &RwLock<GentleEngine>) -> Option<ProbeFocus> {
        let outcome = match self.pending.as_ref()?.try_recv() {
            Ok(result) => result,
            Err(mpsc::TryRecvError::Disconnected) => Err("Comparison worker disconnected.".into()),
            Err(mpsc::TryRecvError::Empty) => return None,
        };
        self.pending = None;
        self.status.clear();
        match outcome {
            Ok(Output::Comparison(session)) => self.matrix = Some(Matrix::new(session)),
            Ok(Output::Windows(windows)) => {
                if windows.is_empty() {
                    self.status = "No verified linear DNA window covers both edges on this assembly and contig.".into();
                }
                if let Some(matrix) = &mut self.matrix {
                    matrix.windows = windows;
                }
            }
            Ok(Output::Focus(target)) => {
                if engine
                    .read()
                    .is_ok_and(|e| target.matches_loaded_sequence(&e))
                {
                    return Some(target);
                }
                self.status = "The DNA or comparison changed. Select the junction again.".into();
            }
            Ok(Output::Staged(file, path)) => {
                self.status = match file.persist_noclobber(&path) {
                    Ok(_) => format!("Saved: {}", path.display()),
                    Err(e) if e.error.kind() == std::io::ErrorKind::AlreadyExists => {
                        "This file already exists. Choose a new name.".into()
                    }
                    Err(e) => format!("Export failed: {}", e.error),
                };
            }
            Err(e) => self.status = e,
        }
        None
    }

    fn compare(&mut self) {
        let request = self.request.clone();
        if let Err(e) = request.validate() {
            self.status = e.message;
            return;
        }
        self.start(
            "Checking J1 reports and the reference FASTA...",
            move || {
                let report =
                    GentleEngine::read_junction_comparison(&request).map_err(|e| e.message)?;
                Ok(Output::Comparison(Arc::new(JunctionSession {
                    request,
                    report: Arc::new(report),
                })))
            },
        );
    }

    fn handle(&mut self, action: Action, engine: &Arc<RwLock<GentleEngine>>) {
        let Some(matrix) = &self.matrix else { return };
        let engine = engine.clone();
        match action {
            Action::FindWindows(row) => {
                let report = matrix.session.report.clone();
                self.start("Finding linear DNA windows...", move || {
                    let guard = engine.read().map_err(|_| "Cannot read project")?;
                    Ok(Output::Windows(guard.junction_windows(&report, row)))
                });
            }
            Action::Open(pick, id) => {
                self.start(
                    "Verifying window bases, reference and RNA sources...",
                    move || pick.focus(&engine, &id).map(Output::Focus),
                );
            }
            Action::Export(format, ext) => {
                let Some(path) = rfd::FileDialog::new()
                    .set_file_name(format!("rna-junctions.{ext}"))
                    .save_file()
                else {
                    return;
                };
                let request = matrix.session.request.clone();
                let report = matrix.session.report.clone();
                self.start(
                    "Verifying sources and preparing the full comparison...",
                    move || stage(&request, &report, format, path),
                );
            }
        }
    }

    fn inputs(&mut self, ui: &mut Ui) {
        ui.strong("Compare recorded splice junctions");
        ui.label("Use the exact gene ID and assembly from J1. No array or project DNA is needed.");
        ui.horizontal_wrapped(|ui| {
            ui.label("Gene ID");
            ui.add(egui::TextEdit::singleline(&mut self.request.gene_id).desired_width(180.));
            ui.label("Assembly");
            ui.add(egui::TextEdit::singleline(&mut self.request.assembly).desired_width(160.));
        });
        ui.horizontal_wrapped(|ui| {
            if ui
                .button("Reference FASTA...")
                .on_hover_text("Full, uncompressed local FASTA used for all reports.")
                .clicked()
                && let Some(file) = rfd::FileDialog::new().pick_file()
            {
                if let Some(path) = file.to_str() {
                    self.request.reference_fasta = path.into();
                } else {
                    self.status = "Choose a UTF-8 path.".into();
                }
            }
            ui.add(
                egui::TextEdit::singleline(&mut self.request.reference_fasta)
                    .desired_width((ui.available_width() - 10.).max(200.))
                    .hint_text("Local reference path"),
            );
        });
        ui.horizontal_wrapped(|ui| {
            let reports = &mut self.request.reports;
            if ui
                .add_enabled(reports.len() < 16, egui::Button::new("Add J1 reports..."))
                .clicked()
                && let Some(files) = rfd::FileDialog::new()
                    .add_filter("J1 report", &["json"])
                    .pick_files()
            {
                if reports.len() + files.len() > 16
                    || files.iter().any(|file| file.to_str().is_none())
                {
                    self.status = "Choose up to 16 reports in total, with UTF-8 paths.".into();
                } else {
                    for file in files {
                        let mut n = reports.len() + 1;
                        while reports
                            .iter()
                            .any(|input| input.label == format!("Run {n}"))
                        {
                            n += 1;
                        }
                        reports.push(HeatmapInput {
                            label: format!("Run {n}"),
                            path: file.display().to_string(),
                        });
                    }
                    self.status.clear();
                }
            }
            ui.small(format!(
                "{} / 16   Choose report.json for each run. Give each a distinct label.",
                reports.len()
            ));
        });
        let mut remove = None;
        let mut up = None;
        for (i, input) in self.request.reports.iter_mut().enumerate() {
            ui.push_id(i, |ui| {
                ui.horizontal(|ui| {
                    if ui.add_enabled(i > 0, egui::Button::new("Up")).clicked() {
                        up = Some(i);
                    }
                    if ui.small_button("Remove").clicked() {
                        remove = Some(i);
                    }
                    ui.add(egui::TextEdit::singleline(&mut input.label).desired_width(116.));
                    ui.add(egui::Label::new(&input.path).truncate())
                        .on_hover_text(&input.path);
                })
            });
        }
        if let Some(i) = remove {
            self.request.reports.remove(i);
        }
        if let Some(i) = up {
            self.request.reports.swap(i - 1, i);
        }
        if ui
            .add_enabled(
                !self.request.reports.is_empty(),
                egui::Button::new("Compare junctions"),
            )
            .clicked()
        {
            self.compare();
        }
    }

    pub(super) fn render(
        &mut self,
        ui: &mut Ui,
        engine: &Arc<RwLock<GentleEngine>>,
    ) -> Option<ProbeFocus> {
        if self.pending.is_some() {
            ui.horizontal_wrapped(|ui| {
                ui.spinner();
                ui.label(&self.status);
                if ui
                    .button("Stop waiting")
                    .on_hover_text("Ignore late results and discard unpublished exports.")
                    .clicked()
                {
                    self.stop_waiting();
                }
            });
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(80));
            return self.poll(engine);
        }
        egui::ScrollArea::vertical()
            .id_salt(("junction_page", self.matrix.is_some()))
            .auto_shrink([false, false])
            .show(ui, |ui| {
                if !self.status.is_empty() {
                    ui.label(&self.status);
                }
                let Some(matrix) = &mut self.matrix else {
                    self.inputs(ui);
                    return;
                };
                let (edit, export) = comparison_bar(ui, &matrix.session.report);
                if edit {
                    self.matrix = None;
                    self.status.clear();
                } else if let Some(action) = export.or_else(|| matrix.show(ui)) {
                    self.handle(action, engine);
                }
            });
        None
    }
}

fn comparison_bar(ui: &mut Ui, report: &Report) -> (bool, Option<Action>) {
    let mut export = None;
    let edit = ui.horizontal_wrapped(|ui| {
        ui.strong(format!("{} / {}", report.gene_id, report.assembly));
        let edit = ui.small_button("Change inputs")
            .on_hover_text("Discard this comparison and its DNA links. Keep the report list.")
            .clicked();
        ui.label("Export all:");
        for (name, ext, format) in [
            ("JSON", "json", Format::Json),
            ("TSV", "tsv", Format::Tsv),
            ("SVG", "svg", Format::Svg),
        ] {
            if ui.small_button(name)
                .on_hover_text("All rows, levels and flank classes, regardless of filters. Choose a new file.")
                .clicked()
            {
                export = Some(Action::Export(format, ext));
            }
        }
        edit
    }).inner;
    (edit, export)
}
