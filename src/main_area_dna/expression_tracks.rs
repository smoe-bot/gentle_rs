//! Window-local G15 tracks. No annotation, display setting or measurement is written.

use super::{Arc, GentleEngine, MainAreaDna, Mutex, RwLock, egui};
use crate::engine::gene_probe_navigation::expression::{Band, ExpressionTracks};
use crate::engine::gene_probe_navigation::splice::{ROW_HEIGHT, SpliceTrack};
use std::sync::Weak;

mod splices;
use egui::{Color32, Rect, Sense, Stroke, Ui, pos2, vec2};
use splices::SpliceView;
use std::io::Write;
use std::path::PathBuf;
use std::sync::mpsc::{self, TryRecvError};

type StagedSvg = Result<(tempfile::NamedTempFile, PathBuf), String>;

#[derive(Debug)]
struct PendingSvg {
    rx: Mutex<mpsc::Receiver<StagedSvg>>,
    with_rna: bool,
}

#[cfg(test)]
mod tests;

/// A click belongs to the exact source matrix, not whichever group is now open.
#[derive(Clone)]
pub(crate) struct ExpressionPick {
    pub tracks: Arc<ExpressionTracks>,
    pub lane: usize,
    pub mark: usize,
}

#[derive(Clone)]
pub(crate) enum ExpressionAction {
    Probe(ExpressionPick),
    Junction(crate::engine::gene_probe_navigation::junction::JunctionPick),
    Splice(Weak<SpliceTrack>, Option<usize>),
    Transcripts(Arc<ExpressionTracks>, f64),
}

impl ExpressionAction {
    fn id() -> egui::Id {
        egui::Id::unique("gentle.expression.heatmap_pick")
    }

    fn send(self, ctx: &egui::Context) {
        ctx.data_mut(|data| data.insert_temp(Self::id(), Some(self)));
        ctx.request_repaint_of(egui::ViewportId::ROOT);
    }

    pub(crate) fn take(ctx: &egui::Context) -> Option<Self> {
        ctx.data_mut(|data| data.remove_temp::<Option<Self>>(Self::id()))
            .flatten()
    }
}

#[derive(Debug)]
pub(super) struct TrackView {
    tracks: Arc<ExpressionTracks>,
    scale: f64,
    geometry: Option<(usize, usize, u32)>,
    bands: Vec<Band>,
    splice: Option<SpliceView>,
    pending: Option<PendingSvg>,
    status: String,
}

impl Clone for TrackView {
    fn clone(&self) -> Self {
        // Layout is viewport-specific; only the originating window may publish its export.
        Self {
            scale: self.scale,
            ..Self::new(Arc::clone(&self.tracks))
        }
    }
}

impl TrackView {
    pub(super) fn shows(&self, tracks: &Arc<ExpressionTracks>) -> bool {
        Arc::ptr_eq(&self.tracks, tracks)
    }

    pub(super) fn new(tracks: Arc<ExpressionTracks>) -> Self {
        Self {
            scale: tracks.scale,
            tracks,
            geometry: None,
            bands: Vec::new(),
            splice: None,
            pending: None,
            status: String::new(),
        }
    }

    pub(super) fn show_splices(&mut self, session: &Weak<SpliceTrack>) {
        if let Some(view) = &mut self.splice
            && view.session.ptr_eq(session)
        {
            view.visible = true;
            return;
        }
        if self.pending.as_ref().is_some_and(|job| job.with_rna) {
            self.stop_waiting();
        }
        self.splice = Some(SpliceView::new(session.clone()));
    }

    fn export(&mut self, engine: Arc<RwLock<GentleEngine>>, start: usize, span: usize) {
        let mut splice = None;
        if let Some(view) = self.splice.as_ref().filter(|v| v.visible) {
            let Some(session) = view.session.upgrade() else {
                self.status = "RNA comparison closed. Reopen the matrix.".into();
                return;
            };
            splice = Some(((*session).clone(), view.weighted));
        }
        let Some(path) = rfd::FileDialog::new()
            .set_file_name(if splice.is_some() {
                "expression-rna-map.svg"
            } else {
                "expression-map.svg"
            })
            .add_filter("SVG", &["svg"])
            .save_file()
        else {
            return;
        };
        let tracks = self.tracks.clone();
        let scale = self.scale;
        let with_rna = splice.is_some();
        let (tx, rx) = mpsc::channel();
        let result = std::thread::Builder::new()
            .name("gene-expression-svg".into())
            .stack_size(16 * 1024 * 1024)
            .spawn(move || {
                let save = || -> StagedSvg {
                    if let Some((track, _)) = &splice {
                        GentleEngine::recheck_splice_sources(&tracks, track)
                            .map_err(|e| e.message)?;
                    }
                    tracks.audit.recheck_sources()?;
                    let svg = {
                        let guard = engine.read().map_err(|_| "Cannot read project")?;
                        if let Some((track, weighted)) = &splice {
                            crate::render_export::export_splice_svg(
                                &guard, &tracks, scale, start, span, track, *weighted,
                            )?
                        } else {
                            crate::render_export::export_expression_svg(
                                &guard, &tracks, scale, start, span,
                            )?
                        }
                    };
                    let mut file = tempfile::NamedTempFile::new_in(
                        path.parent().ok_or("Missing destination directory")?,
                    )
                    .map_err(|e| e.to_string())?;
                    file.write_all(svg.as_bytes()).map_err(|e| e.to_string())?;
                    Ok((file, path))
                };
                let _ = tx.send(save());
            });
        match result {
            Ok(_) => {
                self.status.clear();
                self.pending = Some(PendingSvg {
                    rx: Mutex::new(rx),
                    with_rna,
                });
            }
            Err(e) => self.status = e.to_string(),
        }
    }

    fn poll(&mut self, ui: &Ui) {
        let Some(job) = &mut self.pending else { return };
        match job
            .rx
            .get_mut()
            .map_or(Err(TryRecvError::Disconnected), |rx| rx.try_recv())
        {
            Ok(Ok((file, path))) => {
                self.status = match file.persist_noclobber(path) {
                    Ok(_) => "Expression map SVG saved.".into(),
                    Err(e) => format!("Choose a new SVG file: {}", e.error),
                }
            }
            Ok(Err(message)) => self.status = message,
            Err(TryRecvError::Empty) => {
                ui.ctx()
                    .request_repaint_after(std::time::Duration::from_millis(100));
                return;
            }
            Err(TryRecvError::Disconnected) => self.status = "SVG worker disconnected.".into(),
        }
        self.pending = None;
    }

    fn stop_waiting(&mut self) {
        self.pending = None;
        self.status = "SVG export discarded.".into();
    }

    fn paint_band(&self, ui: &mut Ui, index: usize, left: f32, right: f32, height: f32) {
        let band = &self.bands[index];
        let lane = &self.tracks.lanes[band.lane];
        let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), height), Sense::hover());
        let y = rect.bottom() - 9.0;
        if band.first {
            let text = Rect::from_min_max(rect.min, pos2(rect.right(), y - 9.0));
            ui.place(
                text,
                egui::Label::new(egui::RichText::new(lane.caption()).small()).truncate(),
            )
            .on_hover_text(format!(
                "{}\n{}\n{}",
                lane.caption(),
                lane.report_sha256,
                lane.contrast_sha256
            ));
        }
        ui.painter().hline(
            left..=right,
            y,
            ui.visuals().widgets.noninteractive.bg_stroke,
        );
        let edge = Stroke::new(1.0, Color32::from_rgb(71, 85, 105));
        let cross = |x: f32| {
            for dy in [-3.0, 3.0] {
                ui.painter()
                    .line_segment([pos2(x - 3.0, y - dy), pos2(x + 3.0, y + dy)], edge);
            }
        };
        for glyph in &band.glyphs {
            let mark = &lane.marks[glyph.mark];
            let color = mark.color(self.scale);
            let [r, g, b] = color.unwrap_or([226, 230, 233]);
            let fill = Color32::from_rgb(r, g, b);
            let hit = |rect: Rect, part: usize| {
                let id = ui
                    .scope_id()
                    .with(("expression", band.lane, glyph.mark, part));
                let response = ui
                    .interact(rect, id, Sense::click())
                    .on_hover_cursor(egui::CursorIcon::PointingHand)
                    .on_hover_ui(|ui| {
                        ui.label(self.tracks.tooltip(lane, mark));
                        ui.small("Click to return to this probe in the source heatmap.");
                    });
                if response.clicked() {
                    ExpressionAction::Probe(ExpressionPick {
                        tracks: self.tracks.clone(),
                        lane: band.lane,
                        mark: glyph.mark,
                    })
                    .send(ui.ctx());
                }
            };
            if glyph.edges == [None; 2] {
                let rect = Rect::from_min_max(
                    pos2(left + glyph.x.0, y - 7.0),
                    pos2(left + glyph.x.1, y + 7.0),
                );
                ui.painter().rect_filled(rect, 1.0, fill);
                ui.painter()
                    .rect_stroke(rect, 1.0, edge, egui::StrokeKind::Inside);
                if color.is_none() {
                    cross(rect.center().x);
                }
                hit(rect.expand(1.0), 0);
            } else {
                if let [Some(a), Some(b)] = glyph.edges {
                    let points = [pos2(left + a, y), pos2(left + b, y)];
                    ui.painter()
                        .extend(egui::Shape::dashed_line(&points, edge, 3.0, 3.0));
                }
                for (part, point) in glyph.edges.iter().enumerate() {
                    if let Some(x) = point {
                        let center = pos2(left + x, y);
                        ui.painter().circle(center, 4.0, fill, edge);
                        if color.is_none() {
                            cross(center.x);
                        }
                        hit(Rect::from_center_size(center, vec2(10.0, 16.0)), part);
                    }
                }
            }
        }
    }
}

impl MainAreaDna {
    pub(super) fn render_expression_tracks(
        &mut self,
        ui: &mut Ui,
        left: f32,
        right: f32,
        bottom: f32,
    ) {
        if self.junction_link.is_some() {
            self.render_junction_link(ui, left, right);
            return;
        }
        let Some(view) = self.expression_tracks.as_ref() else {
            return;
        };
        let Some(engine) = self.engine.as_ref() else {
            return;
        };
        let Ok((current, splice)) = engine.try_read().map(|guard| {
            let splice = view
                .splice
                .as_ref()
                .and_then(|v| v.session.upgrade())
                .filter(|s| s.current(&guard, &view.tracks));
            (
                view.tracks
                    .current(&guard, self.sequence_id().unwrap_or_default()),
                splice,
            )
        }) else {
            ui.small("Checking expression map target...");
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
            return;
        };
        if !current {
            self.expression_tracks = None;
            self.op_status = "Project changed. Locate the probe again in the heatmap.".into();
            return;
        }
        let (start, span, _) = self.current_linear_viewport();
        let width = right - left;
        if span == 0 || !width.is_finite() || width <= 0.0 {
            return;
        }
        let view = self.expression_tracks.as_mut().unwrap();
        if view.splice.is_some() && splice.is_none() {
            view.splice = None;
            if view.pending.as_ref().is_some_and(|job| job.with_rna) {
                view.stop_waiting();
            }
            view.status = "RNA comparison closed or changed. Splice arcs removed.".into();
        }
        let mut clear = false;
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("{} | logFC", view.tracks.gene))
                .on_hover_text("Saved measurements only. Blocks: intervals. Circles: individual junction edges, not evidence of splicing.");
            ui.small("-");
            let (bar, response) = ui.allocate_exact_size(vec2(82.0, 12.0), Sense::hover());
            for step in 0..41 {
                let [r, g, b] = GentleEngine::gene_heatmap_color(step as f64 / 20.0 - 1.0);
                let min = bar.min + vec2(step as f32 * 2.0, 0.0);
                ui.painter().rect_filled(
                    Rect::from_min_size(min, vec2(2.0, bar.height())),
                    0.0,
                    Color32::from_rgb(r, g, b),
                );
            }
            response.on_hover_text("Blue: negative. White: measured zero. Red: positive.");
            ui.small("+   X: incomplete");
            ui.add(
                egui::DragValue::new(&mut view.scale)
                    .speed(0.05)
                    .range(0.01..=1000.0)
                    .prefix("+/- "),
            )
            .on_hover_text("Shared colour limit only. Values do not change.");
            if view.pending.is_some() {
                ui.spinner();
                if ui.small_button("Stop waiting").clicked() {
                    view.stop_waiting();
                } else {
                    view.poll(ui);
                }
            } else {
                if let Some(arcs) = &mut view.splice {
                    arcs.controls(ui);
                } else if ui.small_button("Compare transcripts")
                    .on_hover_text("Compare all probes with annotated transcript models on the full DNA window.")
                    .clicked()
                {
                    ExpressionAction::Transcripts(view.tracks.clone(), view.scale).send(ui.ctx());
                }
                let export_label = if view.splice.as_ref().is_some_and(|v| v.visible) {
                    "Map + tracks + RNA SVG..."
                } else {
                    "Map + tracks SVG..."
                };
                if ui.small_button(export_label).clicked() {
                    view.export(engine.clone(), start, span);
                    ui.ctx().request_repaint();
                }
                clear = ui.small_button("Clear tracks").clicked();
            }
            if !view.status.is_empty() {
                ui.small(&view.status);
            }
        });
        if clear {
            self.expression_tracks = None;
            return;
        }
        let key = (start, span, width.to_bits());
        if view.geometry != Some(key) {
            view.bands = view.tracks.layout(start, span, width);
            view.geometry = Some(key);
        }
        let mut height = ui.text_style_height(&egui::TextStyle::Small) + 20.0;
        let mut rows = 0;
        if let (Some(splice), Some(arcs)) = (&splice, view.splice.as_mut().filter(|v| v.visible)) {
            arcs.prepare(ui, splice, key);
            rows = arcs.rows.len();
            height = height.max(ROW_HEIGHT);
        }
        let room = (bottom - ui.next_widget_position().y) * 0.4;
        egui::ScrollArea::vertical()
            .id_salt(("expression_bands", rows > 0))
            .max_height(room.clamp(height, 200.0))
            .auto_shrink([false, true])
            .show_rows(ui, height, rows + view.bands.len(), |ui, range| {
                for index in range {
                    if index >= rows {
                        view.paint_band(ui, index - rows, left, right, height);
                    } else if let (Some(splice), Some(arcs)) = (&splice, &view.splice) {
                        arcs.paint(ui, splice, index, left, height);
                    }
                }
            });
    }
}
