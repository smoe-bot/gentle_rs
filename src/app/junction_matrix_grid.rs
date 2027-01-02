//! Fixed headers and a virtualized projection of G22. Filtering never pools columns.
use super::super::matrix_tiles::{tile, visible};
use super::{Action, Anchor, JunctionPick, JunctionSession, Report};
use crate::engine::{
    JunctionComparisonCell as Cell, JunctionComparisonStatus as Status,
    JunctionComparisonUnit as Unit, ObservedQualifiedCounts as Flanks,
};
use eframe::egui::{self, Color32, Rect, RichText, Ui, pos2, vec2};
use std::sync::Arc;

#[cfg(test)]
#[path = "junction_matrix_tests.rs"]
mod tests;

const UNITS: [(Unit, &str); 4] = [
    (Unit::Report, "Reports"),
    (Unit::Library, "Libraries"),
    (Unit::CdnaPrep, "cDNA preparations"),
    (Unit::BiologicalSample, "Biological samples"),
];

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
enum Quality {
    #[default]
    All,
    Qualified,
    Insufficient,
    Unassessed,
    Mixed,
}
const QUALITIES: [(Quality, &str); 5] = [
    (Quality::All, "All flanks"),
    (Quality::Qualified, "Qualified only"),
    (Quality::Insufficient, "Insufficient only"),
    (Quality::Unassessed, "Unassessed only"),
    (Quality::Mixed, "Mixed"),
];

impl Quality {
    fn counts(self, cell: &Cell) -> Option<(usize, usize)> {
        let c = cell.counts.as_ref()?;
        let n = |q: &Flanks| match self {
            Self::Qualified => q.qualified_only,
            Self::Insufficient => q.insufficient_only,
            Self::Unassessed => q.unassessed_only,
            Self::Mixed => q.mixed,
            Self::All => unreachable!(),
        };
        Some(if self == Self::All {
            (c.definite_records, c.possible_only_records)
        } else {
            (n(&c.flanks.definite), n(&c.flanks.possible_only))
        })
    }
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Filters {
    quality: Quality,
    definite_only: bool,
    min_reads: usize,
    extra_columns: usize,
}

impl Filters {
    fn includes(&self, cells: &[Cell], columns: &[usize]) -> bool {
        // With no cutoff even a row lacking support entries at this level stays inspectable.
        if self == &Self::default() {
            return true;
        }
        columns
            .iter()
            .filter(|&&c| {
                self.quality.counts(&cells[c]).is_some_and(|(d, p)| {
                    let support = if self.definite_only { d } else { d + p };
                    support >= self.min_reads.max(1)
                })
            })
            .nth(self.extra_columns)
            .is_some()
    }
}

pub(super) struct Matrix {
    pub(super) session: Arc<JunctionSession>,
    pub(super) windows: Vec<Anchor>,
    unit: Unit,
    filters: Filters,
    columns: Vec<usize>,
    rows: Vec<usize>,
    selected: Option<(usize, usize)>,
    scroll_to: Option<(usize, usize)>,
}

fn message(status: Status) -> &'static str {
    match status {
        Status::Recorded => "Recorded RNA support",
        Status::NoGroupSupportRow => "No support row for this group. Its count is unknown.",
        Status::NotObservedInReport => {
            "No exact skip in this comparable report. This does not establish absence."
        }
        Status::NotAssessable => {
            "Insufficient comparable gene context or no eligible evidence for this junction."
        }
    }
}

fn badge(cell: &Cell, quality: Quality) -> (Color32, String) {
    match quality.counts(cell) {
        Some((d, p)) => {
            let fill = if d > 0 {
                Color32::from_rgb(180, 232, 223)
            } else if p > 0 {
                Color32::from_rgb(255, 221, 162)
            } else {
                Color32::from_rgb(249, 250, 251)
            };
            (fill, format!("D {d}   P {p}"))
        }
        None => (
            Color32::from_rgb(220, 226, 233),
            match cell.status {
                Status::NoGroupSupportRow => "NA / group",
                Status::NotObservedInReport => "Not observed",
                _ => "NA / context",
            }
            .into(),
        ),
    }
}

fn names(report: &Report, column: usize) -> (&str, &str) {
    let c = &report.columns[column];
    (
        &report.sources[c.source_index].label,
        c.id.as_deref().unwrap_or("All records"),
    )
}

impl Matrix {
    pub(super) fn new(session: Arc<JunctionSession>) -> Self {
        let mut matrix = Self {
            session,
            windows: Vec::new(),
            unit: Unit::Report,
            filters: Filters::default(),
            columns: Vec::new(),
            rows: Vec::new(),
            selected: None,
            scroll_to: None,
        };
        matrix.filter();
        matrix
    }

    fn filter(&mut self) {
        let data = &self.session.report;
        self.columns = data
            .columns
            .iter()
            .enumerate()
            .filter_map(|(i, c)| (c.unit == self.unit).then_some(i))
            .collect();
        self.filters.extra_columns = self
            .filters
            .extra_columns
            .min(self.columns.len().saturating_sub(1));
        self.rows = data
            .rows
            .iter()
            .enumerate()
            .filter_map(|(r, row)| {
                self.filters
                    .includes(&row.cells, &self.columns)
                    .then_some(r)
            })
            .collect();
        if self.selected.is_some_and(|(r, c)| {
            self.rows.binary_search(&r).is_err() || !self.columns.contains(&c)
        }) {
            self.selected = None;
            self.windows.clear();
        }
        self.scroll_to = self.selected.is_none().then_some((0, 0));
    }

    fn pick(&self, row: usize, column: usize) -> JunctionPick {
        JunctionPick {
            session: Arc::downgrade(&self.session),
            row,
            column,
        }
    }

    fn select(&mut self, r: usize, c: usize) {
        if self.selected != Some((r, c)) {
            self.windows.clear();
            self.selected = Some((r, c));
        }
    }

    pub(super) fn reveal(&mut self, pick: &JunctionPick) -> bool {
        if !pick.session.ptr_eq(&Arc::downgrade(&self.session))
            || pick.row >= self.session.report.rows.len()
            || pick.column >= self.session.report.columns.len()
        {
            return false;
        }
        self.unit = self.session.report.columns[pick.column].unit;
        self.filter();
        if self.rows.binary_search(&pick.row).is_err() {
            self.filters = Filters::default();
            self.filter();
        }
        self.select(pick.row, pick.column);
        self.scroll_to = Some((
            self.rows.binary_search(&pick.row).unwrap(),
            self.columns.binary_search(&pick.column).unwrap(),
        ));
        true
    }

    fn controls(&mut self, ui: &mut Ui) {
        let before = (self.unit, self.filters);
        let report = &self.session.report;
        ui.horizontal_wrapped(|ui| {
            for (unit, title) in UNITS {
                let present = report.columns.iter().any(|c| c.unit == unit);
                ui.add_enabled_ui(present, |ui| {
                    ui.selectable_value(&mut self.unit, unit, title);
                })
                .response
                .on_disabled_hover_text("No saved groups at this level. No assignments inferred.");
            }
        });
        ui.horizontal_wrapped(|ui| {
            let current = QUALITIES
                .iter()
                .find(|(q, _)| *q == self.filters.quality)
                .unwrap();
            egui::ComboBox::from_id_salt("junction_quality")
                .selected_text(current.1)
                .show_ui(ui, |ui| {
                    for (q, name) in QUALITIES {
                        ui.selectable_value(&mut self.filters.quality, q, name);
                    }
                });
            ui.label("Min reads");
            ui.add(egui::DragValue::new(&mut self.filters.min_reads).range(0..=usize::MAX))
                .on_hover_text("Per cell. With other filters active, require at least one read.");
            ui.label("in at least");
            let mut required = self.filters.extra_columns + 1;
            ui.add(egui::DragValue::new(&mut required).range(1..=self.columns.len().max(1)));
            self.filters.extra_columns = required.saturating_sub(1);
            ui.label("columns")
                .on_hover_text("Repeated support, not independent samples or a new J1 decision.");
            ui.checkbox(&mut self.filters.definite_only, "Require D")
                .on_hover_text("Use only D for the cutoff. P remains visible.");
            if ui.small_button("Reset filters").clicked() {
                self.filters = Filters::default();
            }
        });
        if before != (self.unit, self.filters) {
            self.filter();
        }
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!(
                "{} / {} junctions",
                self.rows.len(),
                self.session.report.rows.len()
            ));
            ui.small("D: definite   P: possible only   NA: missing, not zero.");
            ui.small("Columns can overlap; do not sum.");
        });
        if self
            .session
            .report
            .limitations
            .iter()
            .any(|s| s == Report::SHARED_SOURCE_WARNING)
        {
            ui.colored_label(ui.visuals().warn_fg_color, Report::SHARED_SOURCE_WARNING);
        }
    }

    fn grid(&mut self, ui: &mut Ui) {
        let left = (ui.available_width() * 0.32).clamp(170., 250.);
        let width = 147.;
        let h = (ui.text_style_height(&egui::TextStyle::Body) * 2. + 10.).max(46.);
        let height = (ui.available_height() - if self.selected.is_some() { 175. } else { 36. })
            .clamp(h * 3., 540.);
        let report = &self.session.report;
        let mut clicked = None;
        let mut scroll = egui::ScrollArea::both()
            .id_salt("junction_cells")
            .auto_shrink([false, true])
            .max_height(height);
        if let Some((r, c)) = self.scroll_to.take() {
            scroll = scroll.scroll_offset(vec2(
                (c as f32 * width - (ui.available_width() - left - width) * 0.5).max(0.),
                (r as f32 * h - (height - 2. * h) * 0.5).max(0.),
            ));
            if self.selected.is_some() {
                ui.scroll_to_cursor(Some(egui::Align::Min));
            }
        }
        scroll.show_viewport(ui, |ui, viewport| {
            let (_, content) = ui.allocate_space(vec2(
                left + width * self.columns.len() as f32,
                h * (self.rows.len() + 1) as f32,
            ));
            let origin = content.min;
            let screen = viewport.translate(origin.to_vec2());
            let x = screen.left() + left;
            let y = screen.top() + h;
            let body = Rect::from_min_max(pos2(x, y), screen.max);
            let header = Rect::from_min_max(pos2(x, screen.top()), pos2(screen.right(), y));
            let labels = Rect::from_min_max(pos2(screen.left(), y), pos2(x, screen.bottom()));
            let range = visible(viewport.left(), body.width(), width, self.columns.len());
            let col_x = |c: usize| origin.x + left + width * c as f32;
            let corner = Rect::from_min_size(screen.min, vec2(left, h));
            tile(ui, "key", corner, corner).strong("Exon bases (1-based)");
            for i in range.clone() {
                let c = self.columns[i];
                let (source, name) = names(report, c);
                let rect = Rect::from_min_size(pos2(col_x(i), screen.top()), vec2(width, h));
                let mut head = tile(ui, ("head", c), rect, header);
                two_lines(&mut head, rect, source, name);
            }
            for n in visible(viewport.top(), body.height(), h, self.rows.len()) {
                let r = self.rows[n];
                let row = &report.rows[r];
                let top = origin.y + h * (n + 1) as f32;
                let rect = Rect::from_min_size(pos2(screen.left(), top), vec2(left, h));
                let mut label = tile(ui, ("row", r), rect, labels);
                let [lo, hi] = row.exon_edges_1based;
                two_lines(&mut label, rect, &format!("{lo}, {hi}"), &row.contig);
                for i in range.clone() {
                    let c = self.columns[i];
                    let cell = &row.cells[c];
                    let rect = Rect::from_min_size(pos2(col_x(i), top), vec2(width, h));
                    let mut tile_ui = tile(ui, ("cell", r, c), rect, body);
                    let (fill, caption) = badge(cell, self.filters.quality);
                    let ink = Color32::from_rgb(23, 45, 64);
                    let mut button = egui::Button::new(RichText::new(caption).color(ink))
                        .fill(fill)
                        .corner_radius(3.)
                        .truncate();
                    if self.selected == Some((r, c)) {
                        button = button.stroke(egui::Stroke::new(2., ink));
                    }
                    let response = tile_ui.add(button).on_hover_ui(|ui| {
                        let (source, name) = names(report, c);
                        ui.strong(format!("{source} / {name}"));
                        ui.label(format!("{}: {lo}, {hi}", row.contig));
                        ui.label(message(cell.status));
                        if let Some(k) = &cell.counts {
                            ui.label(format!(
                                "All flanks: D {}   P {}",
                                k.definite_records, k.possible_only_records
                            ));
                        }
                    });
                    if response.clicked() {
                        clicked = Some((r, c));
                    }
                }
            }
        });
        if let Some((r, c)) = clicked {
            self.select(r, c);
        }
    }

    fn detail(&self, ui: &mut Ui) -> Option<Action> {
        let (r, c) = self.selected?;
        let data = &self.session.report;
        let row = &data.rows[r];
        let column = &data.columns[c];
        let source = &data.sources[column.source_index];
        let cell = &row.cells[c];
        let (label, name) = names(data, c);
        let [lo, hi] = row.exon_edges_1based;
        let mut action = None;
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("{label} / {name}"));
            ui.label(format!(
                "{}: {lo}, {hi}  |  strand {}",
                row.contig,
                cell.orientation.unwrap_or('?')
            ));
            if cell.counts.is_some()
                && ui
                    .button("Find DNA windows")
                    .on_hover_text(
                        "List loaded linear DNA windows spanning both exon bases. No download.",
                    )
                    .clicked()
            {
                action = Some(Action::FindWindows(r));
            }
        });
        if cell.counts.is_some() {
            ui.horizontal_wrapped(|ui| {
                for (quality, title) in QUALITIES {
                    if let Some((d, p)) = quality.counts(cell) {
                        ui.label(format!("{title}: D {d}  P {p}"));
                    }
                }
            });
        } else {
            ui.label(message(cell.status));
        }
        if let Some(lib) = &column.library_denominator {
            ui.small(format!(
                "Library: {} records, {} gene-coherent, {} unassessed. Not junction coverage.",
                lib.total_records, lib.gene_coherent_records, lib.unassessed_records
            ));
        }
        for a in &self.windows {
            let label = format!(
                "Open {} / {}:{}..{} ({})",
                a.seq_id,
                a.chromosome,
                a.start_1based,
                a.end_1based,
                a.strand.unwrap_or('?')
            );
            if ui
                .button(label)
                .on_hover_text("Check this DNA against the FASTA and verify every J1 report.")
                .clicked()
            {
                action = Some(Action::Open(self.pick(r, c), a.seq_id.clone()));
            }
        }
        ui.collapsing("Evidence and source files", |ui| {
            ui.label(format!("Junction: {}", row.junction_id));
            ui.label(format!(
                "J1: {} / {}",
                self.session.request.reports[column.source_index].path,
                source.binding.report_content_sha256
            ));
            ui.label(format!(
                "Assessment: {} / S1: {}",
                source.assessment_sha256, source.s1_report_sha256
            ));
            ui.label(format!(
                "Manifest: {}",
                source
                    .sample_manifest_sha256
                    .as_deref()
                    .unwrap_or("not supplied")
            ));
            ui.label(format!(
                "FASTA: {} / {}",
                self.session.request.reference_fasta, data.reference_fasta_sha256
            ));
            for note in &data.limitations {
                ui.small(note);
            }
        });
        action
    }

    pub(super) fn show(&mut self, ui: &mut Ui) -> Option<Action> {
        self.controls(ui);
        if self.rows.is_empty() {
            ui.label("No junctions meet these filters. Reset filters to see all events.");
            return None;
        }
        self.grid(ui);
        if self.selected.is_none() {
            ui.small("Select a cell for all flank classes, sources and DNA navigation.");
        }
        self.detail(ui)
    }
}

fn two_lines(ui: &mut Ui, rect: Rect, first: &str, second: &str) {
    let mut top = rect.shrink(2.);
    top.max.y = rect.center().y;
    ui.place(
        top,
        egui::Label::new(RichText::new(first).strong()).truncate(),
    )
    .on_hover_text(first);
    ui.place(
        top.translate(vec2(0., top.height())),
        egui::Label::new(RichText::new(second).small()).truncate(),
    )
    .on_hover_text(second);
}
