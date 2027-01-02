//! Interactive, window-local view of the originating matrix's RNA track.
use super::{ExpressionAction, SpliceTrack, Weak};
use crate::engine::gene_probe_navigation::splice::{self, SpliceGlyph};
use eframe::egui::{self, Color32, Rect, Sense, Stroke, Ui, pos2, vec2};

impl super::MainAreaDna {
    pub(in crate::main_area_dna) fn fit_junction_edges(&mut self) {
        let Some(link) = &self.junction_link else {
            return;
        };
        let [a, b] = link.local;
        let width = a.abs_diff(b) + 1;
        let pad = (width / 8).max(12);
        self.set_linear_viewport_in_view(
            a.min(b).saturating_sub(pad),
            width.saturating_add(2 * pad),
            false,
        );
        self.sync_linear_view_input_fields_to_viewport();
    }

    pub(super) fn render_junction_link(&mut self, ui: &mut Ui, left: f32, right: f32) {
        let Some(link) = &self.junction_link else {
            return;
        };
        let Some(engine) = self.engine.as_ref() else {
            return;
        };
        let Ok(current) = engine
            .try_read()
            .map(|guard| link.current(&guard, self.sequence_id().unwrap_or_default()))
        else {
            ui.small("Checking junction target...");
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
            return;
        };
        if !current {
            self.junction_link = None;
            self.op_status = "RNA comparison or project changed. Junction removed.".into();
            return;
        }
        let mut clear = false;
        let mut fit = false;
        let mut back = false;
        ui.horizontal_wrapped(|ui| {
            back = ui.small_button("Back to junctions").clicked();
            fit = ui.small_button("Fit both edges").clicked();
            clear = ui.small_button("Dismiss").clicked();
            let [lo, hi] = link.genomic;
            ui.strong(format!("RNA / {lo}, {hi}")).on_hover_text(
                "Genomic exon bases, 1-based. The intervening intron is not selected.",
            );
            ui.add(egui::Label::new(&link.caption).truncate())
                .on_hover_text(&link.caption);
        });
        let (start, span, _) = self.current_linear_viewport();
        let edges = link.edges(start, span, right - left);
        let (rect, hit) = ui.allocate_exact_size(vec2(ui.available_width(), 31.), Sense::click());
        let y = rect.bottom() - 5.;
        let color = ink(if link.definite {
            splice::DEFINITE
        } else {
            splice::POSSIBLE
        });
        if let Some(points) = splice::arc_points(edges) {
            ui.painter().add(egui::Shape::line(
                points
                    .into_iter()
                    .map(|[dx, dy]| pos2(left + dx, y + dy))
                    .collect(),
                Stroke::new(2., color),
            ));
        } else {
            ui.painter().text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "Junction partly or entirely outside view",
                egui::FontId::proportional(12.),
                ui.visuals().text_color(),
            );
        }
        for x in edges.into_iter().flatten() {
            ui.painter().circle_filled(pos2(left + x, y), 3.5, color);
        }
        if back
            || hit
                .on_hover_text("Return to the selected RNA matrix cell")
                .clicked()
        {
            ExpressionAction::Junction(link.pick.clone()).send(ui.ctx());
        }
        if clear {
            self.junction_link = None;
        } else if fit {
            self.fit_junction_edges();
        }
    }
}

#[derive(Debug)]
pub(super) struct SpliceView {
    pub session: Weak<SpliceTrack>,
    pub visible: bool,
    pub weighted: bool,
    geometry: Option<(usize, usize, u32)>,
    pub rows: Vec<Vec<SpliceGlyph>>,
}

fn ink([r, g, b]: [u8; 3]) -> Color32 {
    Color32::from_rgb(r, g, b)
}

impl SpliceView {
    pub fn new(session: Weak<SpliceTrack>) -> Self {
        Self {
            session,
            visible: true,
            weighted: false,
            geometry: None,
            rows: Vec::new(),
        }
    }

    pub fn controls(&mut self, ui: &mut Ui) {
        if ui.small_button("RNA matrix").clicked() {
            ExpressionAction::Splice(self.session.clone(), None).send(ui.ctx());
        }
        ui.checkbox(&mut self.visible, "RNA arcs")
            .on_hover_text("Show observed junctions in the map and its SVG export.");
        if self.visible {
            ui.checkbox(&mut self.weighted, "Width by records")
                .on_hover_text(splice::WIDTH_KEY);
        }
    }

    pub fn prepare(&mut self, ui: &mut Ui, track: &SpliceTrack, key: (usize, usize, u32)) {
        if self.geometry != Some(key) {
            self.rows = splice::layout(&track.events, key.0, key.1, f32::from_bits(key.2));
            self.geometry = Some(key);
        }
        ui.horizontal_wrapped(|ui| {
            ui.colored_label(ink(splice::DEFINITE), "D: definite");
            ui.colored_label(ink(splice::POSSIBLE), "P: possible only");
            ui.small("* no exact probe in matrix  |  < > other edge off screen")
                .on_hover_text("RNA records across all flank qualities, not isoform expression.");
            if self.rows.is_empty() {
                ui.small("No RNA junction edge in view.");
            }
        });
    }

    pub fn paint(&self, ui: &mut Ui, track: &SpliceTrack, index: usize, left: f32, height: f32) {
        let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), height), Sense::hover());
        let y = rect.bottom() - 5.;
        for glyph in &self.rows[index] {
            let event = &track.events[glyph.event];
            let hit = Rect::from_min_max(
                pos2(left + glyph.bounds[0], rect.top()),
                pos2(left + glyph.bounds[1], rect.bottom()),
            );
            let id = ui.scope_id().with(("splice", glyph.event));
            let response = ui
                .interact(hit, id, Sense::click())
                .on_hover_cursor(egui::CursorIcon::PointingHand)
                .on_hover_ui(|ui| {
                    ui.label(event.tooltip());
                    ui.small("Click for flank quality, libraries and exact probe matches.");
                });
            if response.clicked() {
                ExpressionAction::Splice(self.session.clone(), Some(glyph.event)).send(ui.ctx());
            }
            if response.hovered() {
                ui.painter()
                    .rect_filled(hit, 4., ui.visuals().widgets.hovered.bg_fill);
            }
            let color = ink(event.color());
            if let Some(points) = glyph.arc() {
                ui.painter().add(egui::Shape::line(
                    points
                        .into_iter()
                        .map(|[dx, dy]| pos2(left + dx, y + dy))
                        .collect(),
                    Stroke::new(event.stroke(self.weighted), color),
                ));
            }
            for x in glyph.edges.into_iter().flatten() {
                ui.painter().circle_filled(pos2(left + x, y), 3.5, color);
            }
            ui.painter().with_clip_rect(hit).text(
                pos2(left + glyph.label_x, y - 27.),
                egui::Align2::CENTER_BOTTOM,
                &glyph.tag,
                egui::FontId::monospace(12.),
                ui.visuals().text_color(),
            );
        }
    }
}
