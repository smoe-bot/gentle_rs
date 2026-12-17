//! Read-only links between a saved handoff, its project records and its diagrams.

use super::{GENtleApp, LineageAnalysisKind};
use crate::engine::protocol::RestrictionCloningPcrHandoffReport;
use eframe::egui::{self, Context, Id, Ui, Vec2};
use gentle_protocol::molecular_navigation::{
    CartoonStrand, MolecularNavigationBinding, MolecularNavigationMap, NavigationAvailability,
    ProjectNavigationKind,
};
use gentle_render::protocol_cartoon::{CartoonRegion, render_cartoon_with_regions};
use resvg::{tiny_skia, usvg};
use std::collections::BTreeSet;

#[path = "molecular_navigation_ui/diagram.rs"]
mod diagram;
use diagram::{Diagram, Hit, validate_cartoon_region_contract};

const OPEN_REQUEST_ID: &str = "gentle.molecular_navigation.open_request.v1";
const MAX_DIAGRAM_TEXTURE_PIXELS: usize = 8_000_000;

#[derive(Clone)]
struct DiagramTexture {
    handle: egui::TextureHandle,
    logical_size: Vec2,
    raster_dimensions: [usize; 2],
}

fn bounded_raster_dimensions(
    logical_size: Vec2,
    requested_raster_scale: f32,
    max_texture_side: usize,
) -> ([usize; 2], f32) {
    let limit = max_texture_side as f32;
    let base_pixels = (logical_size.x * logical_size.y).max(1.0);
    let pixel_scale = (MAX_DIAGRAM_TEXTURE_PIXELS as f32 / base_pixels).sqrt();
    let side_scale = (limit / logical_size.x.max(logical_size.y)).max(0.01);
    let raster_scale = requested_raster_scale
        .max(0.1)
        .min(pixel_scale)
        .min(side_scale);
    (
        [
            (logical_size.x * raster_scale).ceil().max(1.0) as usize,
            (logical_size.y * raster_scale).ceil().max(1.0) as usize,
        ],
        raster_scale,
    )
}

fn diagram_texture(
    ui: &Ui,
    slot: &'static str,
    svg: &str,
    requested_raster_scale: f32,
) -> Result<DiagramTexture, String> {
    // Keep only the current raster per panel. A selection changes the drawing,
    // not the graph or report ID. Resolve text with the native preview fonts.
    let tree = crate::svg_png::parse_preview_svg(svg, &usvg::Options::default())
        .map_err(|error| error.to_string())?;
    let logical_size = Vec2::new(tree.size().width(), tree.size().height());
    let (dimensions, raster_scale) = bounded_raster_dimensions(
        logical_size,
        requested_raster_scale,
        ui.ctx().input(|input| input.max_texture_side),
    );
    let key = ui.make_persistent_id(slot);
    let hash = crate::digest_utils::sha256_hex_bytes(svg.as_bytes());
    if let Some((previous, previous_dimensions, texture)) = ui.ctx().data(|data| {
        data.get_temp::<(String, [usize; 2], egui::TextureHandle)>(key)
    }) && hash == previous
        && dimensions == previous_dimensions
    {
        return Ok(DiagramTexture {
            handle: texture,
            logical_size,
            raster_dimensions: dimensions,
        });
    }
    let mut pixels = tiny_skia::Pixmap::new(dimensions[0] as u32, dimensions[1] as u32)
        .ok_or("Cannot allocate the diagram preview")?;
    resvg::render(
        &tree,
        tiny_skia::Transform::from_scale(raster_scale, raster_scale),
        &mut pixels.as_mut(),
    );
    let image = egui::ColorImage::from_rgba_premultiplied(dimensions, pixels.data());
    let texture = ui
        .ctx()
        .load_texture(slot, image, egui::TextureOptions::LINEAR);
    ui.ctx()
        .data_mut(|data| data.insert_temp(key, (hash, dimensions, texture.clone())));
    Ok(DiagramTexture {
        handle: texture,
        logical_size,
        raster_dimensions: dimensions,
    })
}

/// Show the same native-sized drawing in the Designer and workflow views.
pub(crate) fn show_molecular_diagram(ui: &mut Ui, slot: &'static str, svg: &str, height: f32) {
    match diagram_texture(ui, slot, svg, ui.ctx().pixels_per_point()) {
        Ok(texture) => {
            egui::ScrollArea::both()
                .id_salt(slot)
                .max_height(height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.add(
                        egui::Image::new(&texture.handle)
                            .fit_to_exact_size(texture.logical_size),
                    );
                });
        }
        Err(message) => {
            ui.colored_label(ui.visuals().error_fg_color, message);
        }
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct MolecularNavigationOpenRequest {
    pub handoff_id: String,
    pub workflow_node_id: Option<String>,
}

pub(crate) fn request_molecular_navigation_open(
    ctx: &Context,
    handoff_id: impl Into<String>,
    workflow_node_id: Option<String>,
) {
    ctx.data_mut(|data| {
        data.insert_temp(
            Id::unique(OPEN_REQUEST_ID),
            MolecularNavigationOpenRequest {
                handoff_id: handoff_id.into(),
                workflow_node_id,
            },
        )
    });
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Pick {
    node: String,
    target: Option<String>,
    strand: Option<CartoonStrand>,
}

impl Pick {
    fn node(id: &str) -> Self {
        Self {
            node: id.into(),
            target: None,
            strand: None,
        }
    }

    fn covers(&self, link: &Pick) -> bool {
        self.node == link.node
            && (self.target.is_none()
                || link.target.is_none()
                || (self.target == link.target
                    && (self.strand.is_none() || self.strand == link.strand)))
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Visit {
    handoff: String,
    picks: Vec<Pick>,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct MolecularNavigationUiState {
    pub show: bool,
    current: Visit,
    back: Vec<Visit>,
    forward: Vec<Visit>,
    chooser_candidates: Vec<(String, String)>,
    alternatives: Vec<Pick>,
    hover: Vec<Pick>,
    pub(super) project_hover: Option<String>,
    pub(super) hovered_rows: BTreeSet<String>,
    pub(super) linked_rows: BTreeSet<String>,
    menu: Option<(Diagram, Hit)>,
    zoom: Option<f32>,
    fit: bool,
    center_workflow: bool,
    center_cartoon: bool,
    reveal: Option<Diagram>,
    status: String,
}

impl MolecularNavigationUiState {
    fn visit(&mut self, next: Visit) {
        if self.current != next {
            if !self.current.handoff.is_empty() {
                if self.back.len() >= 80 {
                    self.back.remove(0);
                }
                self.back.push(std::mem::take(&mut self.current));
            }
            self.forward.clear();
            self.current = next;
        }
        self.reset_links();
    }

    fn reset_links(&mut self) {
        self.chooser_candidates.clear();
        self.alternatives.clear();
        self.hover.clear();
        self.hovered_rows.clear();
        self.linked_rows.clear();
        self.status.clear();
        self.menu = None;
        self.center_workflow = true;
        self.center_cartoon = true;
        self.reveal = None;
    }

    fn discard_stale_selection(&mut self, message: impl Into<String>) {
        self.current.picks.clear();
        self.chooser_candidates.clear();
        self.alternatives.clear();
        self.hover.clear();
        self.hovered_rows.clear();
        self.linked_rows.clear();
        self.menu = None;
        self.reveal = None;
        self.status = message.into();
    }

    fn travel(&mut self, forward: bool) {
        let (from, to) = if forward {
            (&mut self.forward, &mut self.back)
        } else {
            (&mut self.back, &mut self.forward)
        };
        if let Some(next) = from.pop() {
            to.push(std::mem::replace(&mut self.current, next));
            self.reset_links();
        }
    }

    fn select(&mut self, pick: Pick, extend: bool) {
        let mut next = self.current.clone();
        if extend {
            if let Some(i) = next.picks.iter().position(|p| p == &pick) {
                next.picks.remove(i);
            } else {
                next.picks.insert(0, pick);
            }
        } else {
            next.picks = vec![pick];
        }
        self.visit(next);
    }

    fn clear(&mut self) {
        self.visit(Visit {
            handoff: self.current.handoff.clone(),
            picks: vec![],
        });
    }

    fn follow(&mut self, hits: &[Pick], extend: bool) {
        match hits {
            [] => self.status = "Schematic only: no explicit link to a project object.".into(),
            [one] => self.select(one.clone(), extend),
            many => self.alternatives = many.to_vec(),
        }
    }
}

impl GENtleApp {
    fn consume_molecular_navigation_request(&mut self, ctx: &Context) {
        let request = ctx.data_mut(|data| {
            data.remove_temp::<MolecularNavigationOpenRequest>(Id::unique(OPEN_REQUEST_ID))
        });
        if let Some(request) = request {
            self.open_molecular_navigation_for_handoff(
                &request.handoff_id,
                request.workflow_node_id,
            );
        }
    }

    fn molecular_navigation_report(&self) -> Result<RestrictionCloningPcrHandoffReport, String> {
        let id = self.molecular_navigation.current.handoff.trim();
        if id.is_empty() {
            return Err("No restriction-cloning handoff selected".into());
        }
        self.engine
            .read()
            .map_err(|_| "Project is busy".to_string())?
            .get_restriction_cloning_pcr_handoff(id)
            .map_err(|error| error.message)
    }

    fn navigate_project_target(&mut self, kind: ProjectNavigationKind, record_id: &str) {
        match kind {
            ProjectNavigationKind::OwningHandoff => {
                let node_id = format!("analysis:restriction_cloning_pcr:{}", record_id);
                self.lineage_graph_selected_node_id = Some(node_id);
                self.molecular_navigation.status =
                    format!("Selected owning handoff '{record_id}' in project plan");
            }
            ProjectNavigationKind::SequenceRecord => {
                let node_id = self.engine.read().ok().and_then(|engine| {
                    let state = engine.state();
                    state.sequences.get(record_id)?;
                    state.lineage.seq_to_node.get(record_id).cloned()
                });
                if let Some(node_id) = node_id {
                    self.lineage_graph_selected_node_id = Some(node_id);
                    self.molecular_navigation.status =
                        format!("Selected project record '{record_id}'");
                } else {
                    self.molecular_navigation.status =
                        format!("Project record '{record_id}' is unavailable");
                }
            }
            ProjectNavigationKind::MaterialRecord => {
                self.molecular_navigation.status =
                    "Material navigation is unavailable for this schematic.".into();
            }
            ProjectNavigationKind::LineageOperation => {
                let owner = self
                    .molecular_navigation_report()
                    .is_ok_and(|report| report.op_id.as_deref() == Some(record_id));
                self.molecular_navigation.status = if owner
                    && self.focus_history_operation(record_id)
                {
                    format!("Showing owning operation '{record_id}' in Operation History")
                } else {
                    format!(
                        "Owning operation '{record_id}' is unavailable in this session's Operation History"
                    )
                };
            }
        }
    }

    fn render_navigation_binding(
        &mut self,
        ui: &mut Ui,
        binding: &MolecularNavigationBinding,
        pick: &Pick,
    ) {
        ui.small(&binding.workflow_node_id);
        ui.horizontal_wrapped(|ui| {
            for target in &binding.project_targets {
                let label = match target.kind {
                    ProjectNavigationKind::OwningHandoff => "Show handoff in project plan",
                    ProjectNavigationKind::LineageOperation => "Show owning operation",
                    ProjectNavigationKind::SequenceRecord => "Show sequence record",
                    ProjectNavigationKind::MaterialRecord => "Show material record",
                };
                if target.availability == NavigationAvailability::Available
                    && let Some(id) = target.record_id.as_deref()
                {
                    if ui.button(label).on_hover_text(id).clicked() {
                        self.navigate_project_target(target.kind, id);
                    }
                    if target.kind == ProjectNavigationKind::SequenceRecord {
                        ui.monospace(id);
                    }
                } else {
                    ui.add_enabled(false, egui::Button::new(label));
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            for target in &binding.cartoon_targets {
                if target.availability != NavigationAvailability::Available {
                    ui.small(format!(
                        "Mechanism unavailable: {}",
                        target.reason.as_deref().unwrap_or("missing link")
                    ));
                    continue;
                }
                let selected = pick.target.as_ref() == Some(&target.target_id);
                let relation = match target.relation {
                    gentle_protocol::molecular_navigation::CartoonRelation::Schematic =>
                        "schematic",
                    gentle_protocol::molecular_navigation::CartoonRelation::BoundRegion =>
                        "bound region",
                    gentle_protocol::molecular_navigation::CartoonRelation::Similarity =>
                        "sequence similarity",
                    gentle_protocol::molecular_navigation::CartoonRelation::Complementarity =>
                        "complementary sequence",
                };
                let label = format!(
                    "{} · {relation}",
                    target
                        .feature_id
                        .as_ref()
                        .or(target.molecule_id.as_ref())
                        .unwrap_or(&target.event_id)
                );
                if ui.selectable_label(selected, label).clicked() {
                    self.molecular_navigation.select(
                        Pick {
                            node: pick.node.clone(),
                            target: Some(target.target_id.clone()),
                            strand: None,
                        },
                        ui.input(|input| input.modifiers.shift),
                    );
                }
                if selected {
                    ui.small(format!(
                        "Event: {} · molecule: {} · strand: {}",
                        target.event_id,
                        target.molecule_id.as_deref().unwrap_or("not specified"),
                        match pick.strand.or(target.strand) {
                            Some(CartoonStrand::Top) => "top",
                            Some(CartoonStrand::Bottom) => "bottom",
                            Some(CartoonStrand::Both) => "both",
                            None => "not specified",
                        }
                    ));
                }
            }
        });
    }

    fn sync_molecular_selection(
        &mut self,
        map: &MolecularNavigationMap,
        hovered: Vec<Pick>,
        ctx: &Context,
    ) {
        let nav = &mut self.molecular_navigation;
        let Ok(engine) = self.engine.read() else {
            return;
        };
        let row_for = |pick: &Pick| {
            let binding = map.binding_for_workflow_node(&pick.node)?;
            let available = |kind| {
                binding
                    .project_targets
                    .iter()
                    .find(|t| t.kind == kind && t.availability == NavigationAvailability::Available)
                    .and_then(|t| t.record_id.as_ref())
            };
            if let Some(id) = available(ProjectNavigationKind::SequenceRecord) {
                if !engine.state().sequences.contains_key(id) {
                    return None;
                }
                return engine.state().lineage.seq_to_node.get(id).cloned();
            }
            available(ProjectNavigationKind::OwningHandoff)
                .filter(|id| *id == &map.handoff_id)
                .map(|id| format!("analysis:restriction_cloning_pcr:{id}"))
        };
        let mut hover = hovered;
        if let Some(row) = nav.project_hover.as_ref() {
            for binding in &map.bindings {
                let pick = Pick::node(&binding.workflow_node_id);
                if row_for(&pick).as_ref() == Some(row) {
                    hover.push(pick);
                }
            }
        }
        if nav.hover != hover {
            nav.hover = hover;
            nav.hovered_rows = nav.hover.iter().filter_map(row_for).collect();
            ctx.request_repaint();
        }
        let linked_rows = nav.current.picks.iter().filter_map(row_for).collect();
        if nav.linked_rows != linked_rows {
            nav.linked_rows = linked_rows;
            ctx.request_repaint();
        }
        if !nav.current.picks.is_empty() && nav.linked_rows.is_empty() && nav.status.is_empty() {
            nav.status = "No linked project row is available for this selection.".into();
        }
    }

    fn navigation_toolbar(&mut self, ui: &mut Ui, allow_escape: bool) {
        let nav = &mut self.molecular_navigation;
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(!nav.back.is_empty(), egui::Button::new("Back"))
                .clicked()
            {
                nav.travel(false);
            }
            if ui
                .add_enabled(!nav.forward.is_empty(), egui::Button::new("Forward"))
                .clicked()
            {
                nav.travel(true);
            }
            if ui.button("Clear selection").clicked()
                || (allow_escape
                    && ui.input_mut(|input| {
                        input.consume_key(egui::Modifiers::NONE, egui::Key::Escape)
                    }))
            {
                nav.clear();
            }
            let mut pct = nav.zoom.unwrap_or(1.0) * 100.0;
            if ui
                .add(
                    egui::Slider::new(&mut pct, 60.0..=250.0)
                        .suffix("%")
                        .text("Diagram zoom"),
                )
                .changed()
            {
                nav.fit = false;
                nav.zoom = Some(pct / 100.0);
            }
            if ui.button("Fit").clicked() {
                nav.fit = true;
            }
            if ui.button("100%").clicked() {
                nav.fit = false;
                nav.zoom = None;
            }
            if nav.fit {
                ui.small("Fit view");
            }
        });
    }

    fn molecular_diagram_height(workflow_window_height: f32) -> f32 {
        ((workflow_window_height - 190.0) * 0.5).clamp(150.0, 430.0)
    }

    fn render_molecular_navigation_contents(
        &mut self,
        ui: &mut Ui,
        workflow_window_height: f32,
    ) {
        if !self.molecular_navigation.chooser_candidates.is_empty() {
            ui.heading("Choose a molecular workflow match");
            ui.label("This project target belongs to more than one saved handoff. No match is chosen from labels or recency.");
            let candidates = self.molecular_navigation.chooser_candidates.clone();
            if !self.molecular_navigation.current.handoff.is_empty()
                && ui.button("Cancel").clicked()
            {
                self.molecular_navigation.reset_links();
                return;
            }
            for (handoff_id, node_id) in candidates {
                if ui.button(format!("{handoff_id} · {node_id}")).clicked() {
                    self.open_molecular_navigation_for_handoff(&handoff_id, Some(node_id));
                }
            }
            return;
        }
        let report = match self.molecular_navigation_report() {
            Ok(report) => report,
            Err(message) => {
                self.molecular_navigation
                    .discard_stale_selection("The saved handoff is no longer available.");
                ui.colored_label(egui::Color32::RED, message);
                return;
            }
        };
        let Some(graph) = report.workflow_hints.operation_product_graph.as_deref() else {
            ui.label("This legacy handoff has no molecular workflow graph.");
            return;
        };
        let Some(map) = report.workflow_hints.navigation_map.as_deref() else {
            ui.label("This legacy handoff has no navigation map. Links are unavailable rather than inferred.");
            return;
        };
        if map.handoff_id != report.report_id
            || map.handoff_id != self.molecular_navigation.current.handoff
            || map
                .bindings
                .iter()
                .flat_map(|b| &b.project_targets)
                .any(|t| {
                    t.kind == ProjectNavigationKind::OwningHandoff
                        && t.availability == NavigationAvailability::Available
                        && t.record_id.as_ref() != Some(&report.report_id)
                })
        {
            ui.label("The navigation map belongs to a different handoff. Links unavailable.");
            return;
        }
        if let Err(message) = map.validate(graph) {
            ui.colored_label(
                egui::Color32::RED,
                format!("Invalid navigation map: {message}"),
            );
            return;
        }
        let missing_sequence_target = |binding: &MolecularNavigationBinding| {
            let Ok(engine) = self.engine.read() else {
                return false;
            };
            binding.project_targets.iter().any(|target| {
                target.kind == ProjectNavigationKind::SequenceRecord
                    && target.availability == NavigationAvailability::Available
                    && target
                        .record_id
                        .as_ref()
                        .is_some_and(|id| !engine.state().sequences.contains_key(id))
            })
        };
        if self.molecular_navigation.current.picks.iter().any(|pick| {
            map.binding_for_workflow_node(&pick.node)
                .is_none_or(|binding| {
                    missing_sequence_target(binding)
                        || pick.target.as_ref().is_some_and(|id| {
                        !binding.cartoon_targets.iter().any(|t| {
                            &t.target_id == id
                                && t.availability == NavigationAvailability::Available
                        })
                    })
                })
        }) {
            self.molecular_navigation
                .discard_stale_selection("The saved selection is no longer available.");
        }
        ui.heading("Molecular Workflow");
        ui.small(format!(
            "Handoff {} · graph {}",
            map.handoff_id, map.graph_id
        ));
        ui.label("Planned dataflow only. Navigation never executes a step or creates a vial.");
        if ui.button("Open exact report in PCR Designer").clicked() {
            self.open_lineage_analysis_artifact(
                LineageAnalysisKind::RestrictionCloningPcrHandoff,
                &report.template,
                &report.report_id,
            );
        }
        let nav = &mut self.molecular_navigation;
        let mut hovered = Vec::new();
        ui.horizontal_wrapped(|ui| {
            for node in &graph.nodes {
                let selected = nav.current.picks.iter().any(|pick| pick.node == node.id);
                let response = ui
                    .selectable_label(selected, &node.label)
                    .on_hover_text(&node.id);
                if response.hovered() {
                    hovered.push(Pick::node(&node.id));
                }
                if response.clicked() {
                    nav.select(
                        Pick::node(&node.id),
                        ui.input(|input| input.modifiers.shift),
                    );
                }
            }
        });
        let picks = self.molecular_navigation.current.picks.clone();
        if !picks.is_empty() {
            ui.separator();
            ui.heading("Selection inspector");
        }
        for pick in picks {
            if let Some(binding) = map.binding_for_workflow_node(&pick.node) {
                ui.push_id(
                    (&pick.node, &pick.target, format!("{:?}", pick.strand)),
                    |ui| {
                        if let Some(node) = graph.nodes.iter().find(|n| n.id == pick.node) {
                            ui.strong(format!("{} · {}", node.label, node.claim_status.label()));
                            if let Some(product) = &node.product {
                                ui.small(product.binding_status.label());
                            }
                        }
                        self.render_navigation_binding(ui, binding, &pick);
                    },
                );
            }
        }
        let nav = &mut self.molecular_navigation;
        let height = Self::molecular_diagram_height(workflow_window_height);
        let selected_ids = nav.current.picks.iter().map(|p| p.node.clone()).collect();
        let (workflow, boxes) =
            gentle_render::molecular_workflow::render_workflow_with_regions(graph, &selected_ids);
        let nodes: Vec<_> = graph
            .nodes
            .iter()
            .map(|node| Hit {
                bounds: boxes[&node.id],
                label: node.label.clone(),
                links: vec![Pick::node(&node.id)],
            })
            .collect();
        Diagram::Workflow.show(ui, nav, &workflow, &nodes, height, &mut hovered);

        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let mut targets = Vec::new();
        for pick in &nav.current.picks {
            if let Some(binding) = map.binding_for_workflow_node(&pick.node) {
                for target in &binding.cartoon_targets {
                    if target.availability == NavigationAvailability::Available
                        && target.cartoon_id == spec.id
                        && pick
                            .target
                            .as_ref()
                            .is_none_or(|id| *id == target.target_id)
                    {
                        let mut target = target.clone();
                        target.strand = pick.strand.or(target.strand);
                        targets.push(target);
                    }
                }
            }
        }
        if nav.current.picks.is_empty() || !targets.is_empty() {
            ui.horizontal_wrapped(|ui| {
                ui.heading("PCR mechanism");
                ui.small(
                    "Schematic · Example lengths, not project coordinates. Shift-click to compare.",
                );
            });
            let (svg, regions) = render_cartoon_with_regions(&spec, &targets);
            if let Err(message) = validate_cartoon_region_contract(&spec.id, map, &regions) {
                ui.colored_label(
                    ui.visuals().error_fg_color,
                    format!("Cartoon navigation unavailable: {message}"),
                );
                return;
            }
            let hits: Vec<_> = regions
                .iter()
                .map(|r| Hit::cartoon(r, &spec.id, map))
                .collect();
            if targets
                .iter()
                .any(|t| !regions.iter().any(|r| r.matches(&spec.id, t)))
            {
                ui.label("The selected target has no exact region in this schematic.");
            }
            Diagram::Mechanism.show(ui, nav, &svg, &hits, height, &mut hovered);
        } else {
            ui.heading("PCR mechanism");
            ui.allocate_ui_with_layout(
                Vec2::new(ui.available_width(), height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.small("No linked PCR illustration for this selection. Clear selection to browse the schematic.");
                },
            );
        }
        if !nav.alternatives.is_empty() {
            ui.strong("Choose a workflow link");
            for link in nav.alternatives.clone() {
                if ui
                    .button(format!(
                        "{} · {}",
                        link.node,
                        link.target.as_deref().unwrap_or_default()
                    ))
                    .clicked()
                {
                    nav.select(link, false);
                }
            }
        }
        self.sync_molecular_selection(map, hovered, ui.ctx());
    }

    pub(super) fn render_molecular_navigation_dialog(&mut self, ctx: &Context) {
        self.consume_molecular_navigation_request(ctx);
        if !self.molecular_navigation.show {
            return;
        }
        let mut open = true;
        let spec = crate::egui_compat::HostedWindowSpec::new(
            "Molecular Workflow",
            Id::unique("hosted_molecular_navigation_window"),
            Vec2::new(1280.0, 900.0),
            Vec2::new(480.0, 360.0),
        )
        .collapsible(false)
        .resizable(true)
        .cleanup_legacy_title_layer(true);
        let allow_escape =
            crate::egui_compat::hosted_window_accepts_global_shortcuts(ctx, spec.stable_id);
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_molecular_navigation_page_with_shortcuts(ui, allow_escape);
        });
        self.molecular_navigation.show = open;
    }

    #[cfg(test)]
    fn render_molecular_navigation_page(&mut self, ui: &mut Ui) {
        self.render_molecular_navigation_page_with_shortcuts(ui, false);
    }

    fn render_molecular_navigation_page_with_shortcuts(&mut self, ui: &mut Ui, allow_escape: bool) {
        let workflow_window_height = ui.available_height();
        self.navigation_toolbar(ui, allow_escape);
        if !self.molecular_navigation.status.is_empty() {
            ui.small(&self.molecular_navigation.status);
        }
        egui::ScrollArea::vertical()
            .id_salt("molecular_navigation_page")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                self.render_molecular_navigation_contents(ui, workflow_window_height)
            });
    }

    pub(super) fn follow_molecular_lineage_row(&mut self, row: &super::LineageRow) {
        if !self.molecular_navigation.show {
            return;
        }
        if let Some((LineageAnalysisKind::RestrictionCloningPcrHandoff, _, id)) =
            Self::lineage_analysis_open_payload(row)
        {
            self.open_molecular_navigation_for_handoff(&id, None);
        } else if row.kind == super::LineageNodeKind::Sequence {
            self.open_molecular_navigation_for_project_record(
                ProjectNavigationKind::SequenceRecord,
                &row.seq_id,
            );
        }
    }

    pub(crate) fn open_molecular_navigation_for_handoff(
        &mut self,
        handoff_id: &str,
        node_id: Option<String>,
    ) {
        self.molecular_navigation.show = true;
        self.molecular_navigation.visit(Visit {
            handoff: handoff_id.to_owned(),
            picks: node_id.as_deref().map(Pick::node).into_iter().collect(),
        });
    }

    pub(crate) fn open_molecular_navigation_for_project_record(
        &mut self,
        kind: ProjectNavigationKind,
        record_id: &str,
    ) -> bool {
        let candidates = self
            .engine
            .read()
            .ok()
            .map(|engine| {
                engine
                    .list_restriction_cloning_pcr_handoffs()
                    .into_iter()
                    .flat_map(|summary| {
                        let Ok(report) =
                            engine.get_restriction_cloning_pcr_handoff(&summary.report_id)
                        else {
                            return Vec::new();
                        };
                        let (Some(map), Some(graph)) = (
                            report.workflow_hints.navigation_map.as_deref(),
                            report.workflow_hints.operation_product_graph.as_deref(),
                        ) else {
                            return Vec::new();
                        };
                        if map.handoff_id != summary.report_id || map.validate(graph).is_err() {
                            return Vec::new();
                        }
                        map.bindings
                            .iter()
                            .filter(|binding| {
                                binding.project_targets.iter().any(|target| {
                                    target.kind == kind
                                        && target.record_id.as_deref() == Some(record_id)
                                        && target.availability == NavigationAvailability::Available
                                })
                            })
                            .map(|binding| {
                                (report.report_id.clone(), binding.workflow_node_id.clone())
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let mut candidates = candidates;
        candidates.sort();
        candidates.dedup();
        match candidates.as_slice() {
            [] => false,
            [(handoff_id, node_id)] => {
                self.open_molecular_navigation_for_handoff(handoff_id, Some(node_id.clone()));
                true
            }
            _ => {
                self.molecular_navigation.show = true;
                self.molecular_navigation.reset_links();
                self.molecular_navigation.chooser_candidates = candidates;
                true
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::Engine;

    #[test]
    fn opening_two_handoffs_keeps_local_node_selection_scoped_and_project_unchanged() {
        let mut app = GENtleApp::default();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        app.open_molecular_navigation_for_handoff(
            "second-handoff",
            Some("operation.pcr_advanced".into()),
        );
        assert_eq!(app.molecular_navigation.current.handoff, "second-handoff");
        let ctx = Context::default();
        request_molecular_navigation_open(
            &ctx,
            "first-handoff",
            Some("operation.pcr_advanced".into()),
        );
        app.consume_molecular_navigation_request(&ctx);
        assert_eq!(app.molecular_navigation.current.handoff, "first-handoff");
        assert_eq!(
            app.molecular_navigation
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
            Some("operation.pcr_advanced")
        );
        let after = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        assert_eq!(before, after, "navigation must not mutate project data");
    }

    fn workflow_app() -> (GENtleApp, String) {
        let (mut app, owner) = super::super::tests::app_with_restriction_cloning_handoff();
        let id = app
            .engine
            .read()
            .unwrap()
            .list_restriction_cloning_pcr_handoffs()[0]
            .report_id
            .clone();
        app.open_molecular_navigation_for_handoff(&id, Some("product.forward_primer".into()));
        (app, owner)
    }

    #[test]
    fn workflow_export_retains_both_directed_ends_and_separates_parallel_captions() {
        let (app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_ref()
            .unwrap();
        let svg =
            gentle_render::molecular_workflow::render_molecular_operation_product_graph_svg(graph);
        for (id, left, right) in [
            ("product.insert_fragment", "EcoRI", "HindIII"),
            ("product.vector_fragment", "HindIII", "EcoRI"),
        ] {
            let group = svg
                .split_once(&format!("data-node-id=\"{id}\""))
                .unwrap()
                .1
                .split_once("</g>")
                .unwrap()
                .0;
            assert!(
                group.contains(&format!(">left: {left}: 5&apos; overhang (4 bp)</text>")),
                "{group}"
            );
            assert!(
                group.contains(&format!(">right: {right}: 5&apos; overhang (4 bp)</text>")),
                "{group}"
            );
        }
        let positions: BTreeSet<_> = svg
            .split("<text class=\"mw-edge-label\" ")
            .skip(1)
            .map(|s| s.split_once('>').unwrap().0)
            .collect();
        assert_eq!(positions.len(), graph.edges.len());
        assert!(svg.contains(">sequence-equivalent preview</text>"));
        assert!(svg.contains(">select retained backbone</text>"));
    }

    #[test]
    fn generated_navigation_map_matches_real_renderer_regions_and_unavailable_targets_do_not_link() {
        let (app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_deref()
            .unwrap();
        let map = report.workflow_hints.navigation_map.as_deref().unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (_, regions) = render_cartoon_with_regions(&spec, &[]);
        validate_cartoon_region_contract(&spec.id, map, &regions).unwrap();

        let mut unavailable = map.clone();
        let target = unavailable
            .bindings
            .iter_mut()
            .flat_map(|binding| &mut binding.cartoon_targets)
            .find(|target| target.target_id.ends_with(":forward-site"))
            .unwrap();
        let target_id = target.target_id.clone();
        target.availability = NavigationAvailability::Unavailable;
        target.reason = Some("review fixture".into());
        unavailable.validate(graph).unwrap();
        validate_cartoon_region_contract(&spec.id, &unavailable, &regions).unwrap();
        assert!(regions.iter().all(|region| {
            Hit::cartoon(region, &spec.id, &unavailable)
                .links
                .iter()
                .all(|link| link.target.as_ref() != Some(&target_id))
        }));

        let mut broken = map.clone();
        let target = broken
            .bindings
            .iter_mut()
            .flat_map(|binding| &mut binding.cartoon_targets)
            .find(|target| target.target_id.ends_with(":forward-site"))
            .unwrap();
        target.feature_id = Some("missing-renderer-feature".into());
        broken.validate(graph).unwrap();
        assert!(
            validate_cartoon_region_contract(&spec.id, &broken, &regions)
                .unwrap_err()
                .contains("no exact renderer region")
        );
    }

    #[test]
    fn owning_operation_opens_exact_history_entry_not_the_handoff() {
        let (mut app, owner) = workflow_app();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let previous = app.lineage_graph_selected_node_id.clone();
        app.navigate_project_target(ProjectNavigationKind::LineageOperation, "wrong-id");
        assert!(!app.history_ui.show_panel);
        assert!(app.molecular_navigation.status.contains("unavailable"));
        app.navigate_project_target(ProjectNavigationKind::LineageOperation, &owner);
        assert!(app.history_ui.show_panel);
        assert_eq!(
            app.history_ui.focused_operation.as_deref(),
            Some(owner.as_str())
        );
        assert_eq!(app.lineage_graph_selected_node_id, previous);
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
        app.engine.write().unwrap().undo_last_operation().unwrap();
        let ctx = Context::default();
        ctx.run_ui(Default::default(), |ui| app.render_history_panel(ui.ctx()))
            .drop_without_applying_deltas();
        assert!(app.history_ui.focused_operation.is_none());
    }

    type Uploads = Vec<(egui::TextureId, std::sync::Arc<egui::ColorImage>)>;

    fn paint(
        ctx: &Context,
        app: &mut GENtleApp,
        size: Vec2,
        events: Vec<egui::Event>,
    ) -> (egui::FullOutput, Uploads) {
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
                max_texture_side: Some(8192),
                events,
                ..Default::default()
            },
            |ui| app.render_molecular_navigation_page(ui),
        );
        let mut uploads: Uploads = output
            .textures_delta
            .set
            .iter()
            .filter_map(|(id, deltas)| {
                let egui::ImageData::Color(image) = &deltas.last()?.image;
                (*id != egui::TextureId::default()).then(|| (*id, image.clone()))
            })
            .collect();
        output.textures_delta.clear();
        uploads.sort_by_key(|(id, _)| *id);
        (output, uploads)
    }

    fn image_rect(output: &egui::FullOutput, id: egui::TextureId) -> egui::Rect {
        output
            .shapes
            .iter()
            .find(|item| item.shape.texture_id() == id)
            .expect("diagram painted")
            .shape
            .visual_bounding_rect()
    }

    fn text_rect(output: &egui::FullOutput, text: &str) -> egui::Rect {
        output
            .shapes
            .iter()
            .find_map(|item| match &item.shape {
                egui::Shape::Text(label) if label.galley.text() == text => {
                    Some(label.visual_bounding_rect())
                }
                _ => None,
            })
            .unwrap_or_else(|| panic!("missing text '{text}'"))
    }

    fn key_event(key: egui::Key) -> egui::Event {
        egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        }
    }

    #[test]
    fn raster_resolution_tracks_scale_one_and_two_with_texture_and_memory_caps() {
        let logical = Vec2::new(100.0, 50.0);
        assert_eq!(bounded_raster_dimensions(logical, 1.0, 4096).0, [100, 50]);
        assert_eq!(bounded_raster_dimensions(logical, 2.0, 4096).0, [200, 100]);

        let (large, scale) =
            bounded_raster_dimensions(Vec2::new(10_000.0, 5_000.0), 4.0, 4096);
        assert!(large[0] <= 4096 && large[1] <= 4096);
        assert!(large[0] * large[1] <= MAX_DIAGRAM_TEXTURE_PIXELS + large[0] + large[1]);
        assert!(scale < 1.0);
    }

    #[test]
    fn diagram_height_uses_workflow_window_height_and_keeps_small_windows_scrollable() {
        assert_eq!(GENtleApp::molecular_diagram_height(360.0), 150.0);
        assert_eq!(GENtleApp::molecular_diagram_height(600.0), 205.0);
        assert_eq!(GENtleApp::molecular_diagram_height(1_200.0), 430.0);
    }

    #[test]
    fn small_window_keeps_navigation_and_inspector_reachable_without_mechanism_layout_jump() {
        let (mut app, _) = workflow_app();
        let ctx = Context::default();
        let small = Vec2::new(800.0, 600.0);
        let _ = paint(&ctx, &mut app, small, vec![]);
        let (linked, _) = paint(&ctx, &mut app, small, vec![]);
        let linked_inspector = text_rect(&linked, "Selection inspector");
        assert!(linked_inspector.top() < small.y);
        assert!(text_rect(&linked, "Back").top() < 80.0);
        assert!(text_rect(&linked, "Clear selection").top() < 80.0);

        app.molecular_navigation
            .select(Pick::node("product.destination_vector"), false);
        let (missing, _) = paint(&ctx, &mut app, small, vec![]);
        let missing_inspector = text_rect(&missing, "Selection inspector");
        assert!(missing_inspector.top() < small.y);
        assert!(
            (linked_inspector.top() - missing_inspector.top()).abs() < 8.0,
            "mechanism availability moved inspector: {linked_inspector:?} -> {missing_inspector:?}"
        );
    }

    #[test]
    fn escape_does_not_clear_selection_while_another_hosted_dialog_is_active() {
        let (mut app, _) = workflow_app();
        let selected = app.molecular_navigation.current.clone();
        let ctx = Context::default();
        let foreign = crate::egui_compat::HostedWindowSpec::new(
            "Foreign dialog",
            Id::unique("foreign_dialog_above_molecular_navigation"),
            Vec2::new(420.0, 260.0),
            Vec2::new(240.0, 160.0),
        );
        let input = |events| egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                Vec2::new(1400.0, 1000.0),
            )),
            events,
            ..Default::default()
        };
        for events in [vec![], vec![key_event(egui::Key::Escape)]] {
            ctx.run_ui(input(events), |_| {
                app.render_molecular_navigation_dialog(&ctx);
                let mut open = true;
                crate::egui_compat::show_hosted_window(&ctx, &foreign, &mut open, |ui| {
                    ui.text_edit_singleline(&mut "foreign input".to_string());
                });
            })
            .drop_without_applying_deltas();
        }
        assert_eq!(app.molecular_navigation.current, selected);
    }

    #[test]
    fn synchronization_keeps_handoff_selected_and_uses_separate_link_highlights() {
        let (mut app, _) = workflow_app();
        let handoff = app.molecular_navigation.current.handoff.clone();
        let handoff_row = format!("analysis:restriction_cloning_pcr:{handoff}");
        app.lineage_graph_selected_node_id = Some(handoff_row.clone());
        let ctx = Context::default();
        let _ = paint(&ctx, &mut app, Vec2::new(1400.0, 1000.0), vec![]);
        assert_eq!(
            app.lineage_graph_selected_node_id.as_deref(),
            Some(handoff_row.as_str())
        );
        assert!(!app.molecular_navigation.linked_rows.is_empty());
        assert!(!app.molecular_navigation.linked_rows.contains(&handoff_row));
    }

    #[test]
    fn two_saved_handoffs_back_navigation_marks_only_the_original_instance() {
        let (mut app, _) = workflow_app();
        app.engine
            .write()
            .unwrap()
            .apply(
                crate::engine::Operation::PrepareRestrictionCloningPcrHandoff {
                    template: "tpl".into(),
                    primer_report_id: "tp73_primer_handoff".into(),
                    pair_index: 0,
                    destination_vector_seq_id: "vec".into(),
                    mode: crate::engine::protocol::RestrictionCloningPcrHandoffMode::DirectedPair,
                    forward_enzyme: "EcoRI".into(),
                    reverse_enzyme: Some("HindIII".into()),
                    forward_leader_5prime: Some("AA".into()),
                    reverse_leader_5prime: Some("CC".into()),
                },
            )
            .unwrap();
        let reports = app
            .engine
            .read()
            .unwrap()
            .list_restriction_cloning_pcr_handoffs()
            .into_iter()
            .map(|summary| {
                app.engine
                    .read()
                    .unwrap()
                    .get_restriction_cloning_pcr_handoff(&summary.report_id)
                    .unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(reports.len(), 2);
        assert_eq!(reports[0].template, reports[1].template);
        let first = &reports[0];
        let second = &reports[1];
        let snapshot = |app: &GENtleApp| {
            let engine = app.engine.read().unwrap();
            serde_json::to_value((
                engine.state(),
                engine.history_summary(),
                engine.operation_log(),
                engine.mutation_revision(),
                engine.execution_revision(),
            ))
            .unwrap()
        };
        let before = snapshot(&app);
        app.lineage_graph_selected_node_id = Some(format!(
            "analysis:restriction_cloning_pcr:{}",
            first.report_id
        ));
        let ctx = Context::default();
        let size = Vec2::new(1450.0, 1000.0);
        app.open_molecular_navigation_for_handoff(
            &first.report_id,
            Some("product.forward_primer".into()),
        );
        let _ = paint(&ctx, &mut app, size, vec![]);
        let first_rows = app.molecular_navigation.linked_rows.clone();
        assert_eq!(first_rows.len(), 1);

        app.open_molecular_navigation_for_handoff(
            &second.report_id,
            Some("product.reverse_primer".into()),
        );
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert_ne!(app.molecular_navigation.linked_rows, first_rows);
        app.molecular_navigation.travel(false);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert_eq!(app.molecular_navigation.current.handoff, first.report_id);
        assert_eq!(
            app.molecular_navigation.current.picks,
            vec![Pick::node("product.forward_primer")]
        );
        assert_eq!(app.molecular_navigation.linked_rows, first_rows);
        assert_eq!(
            app.lineage_graph_selected_node_id.as_deref(),
            Some(format!("analysis:restriction_cloning_pcr:{}", first.report_id).as_str())
        );
        assert_eq!(snapshot(&app), before);
    }

    #[test]
    fn workflow_box_click_selects_the_vector_without_inventing_a_mechanism() {
        let (mut app, _) = workflow_app();
        app.molecular_navigation.clear();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_deref()
            .unwrap();
        let (_, boxes) = gentle_render::molecular_workflow::render_workflow_with_regions(
            graph,
            &BTreeSet::new(),
        );
        let [x, y, w, h] = boxes["product.destination_vector"];
        let ctx = Context::default();
        let size = Vec2::new(1500.0, 1200.0);
        let (_, uploads) = paint(&ctx, &mut app, size, vec![]);
        let (frame, _) = paint(&ctx, &mut app, size, vec![]);
        let pos = image_rect(&frame, uploads[0].0).min + Vec2::new(x + w * 0.5, y + h * 0.5);
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let _ = paint(
            &ctx,
            &mut app,
            size,
            vec![egui::Event::PointerMoved(pos), button(true)],
        );
        let (frame, _) = paint(&ctx, &mut app, size, vec![button(false)]);
        assert_eq!(
            app.molecular_navigation.current.picks,
            vec![Pick::node("product.destination_vector")]
        );
        assert!(
            frame
                .shapes
                .iter()
                .any(|s| matches!(&s.shape, egui::Shape::Text(t)
            if t.galley.text().starts_with("No linked PCR illustration")))
        );
    }

    #[test]
    fn clicking_unlinked_segment_uses_explicit_linked_molecule_parent() {
        let (mut app, _) = workflow_app();
        app.molecular_navigation.clear();
        let report = app.molecular_navigation_report().unwrap();
        let map = report.workflow_hints.navigation_map.as_deref().unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (cartoon_svg, regions) = render_cartoon_with_regions(&spec, &[]);
        let site = regions
            .iter()
            .find(|region| {
                region.event_id == "insertion_intent"
                    && region.molecule_id.as_deref() == Some("insertion_intent_layout")
                    && region.feature_id.is_some()
                    && Hit::cartoon(region, &spec.id, map)
                        .label
                        .contains("Part of molecule insertion_intent_layout")
            })
            .unwrap();
        let link = Hit::cartoon(site, &spec.id, map);
        assert_eq!(link.links.len(), 1);
        assert_eq!(link.links[0].node, "product.template");
        assert!(
            link.links[0]
                .target
                .as_deref()
                .unwrap()
                .ends_with(":template-context")
        );

        let ctx = Context::default();
        ctx.set_pixels_per_point(2.0);
        let size = Vec2::new(1550.0, 1300.0);
        let (_, uploads) = paint(&ctx, &mut app, size, vec![]);
        let (frame, _) = paint(&ctx, &mut app, size, vec![]);
        let (id, raster) = &uploads[1];
        let image = image_rect(&frame, *id);
        let tree = crate::svg_png::parse_preview_svg(&cartoon_svg, &usvg::Options::default())
            .unwrap();
        let logical = Vec2::new(tree.size().width(), tree.size().height());
        assert!(raster.width() as f32 > image.width());
        let [x, y, w, h] = site.bounds;
        let pos = image.min
            + Vec2::new(
                (x + 0.5 * w) * image.width() / logical.x,
                (y + 0.5 * h) * image.height() / logical.y,
            );
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let _ = paint(
            &ctx,
            &mut app,
            size,
            vec![egui::Event::PointerMoved(pos), button(true)],
        );
        let _ = paint(&ctx, &mut app, size, vec![button(false)]);
        assert_eq!(app.molecular_navigation.current.picks, link.links);
    }

    #[test]
    fn cartoon_click_at_zoom_round_trips_to_the_exact_project_record_without_edits() {
        let (mut app, _) = workflow_app();
        app.refresh_lineage_cache_if_needed();
        app.lineage_graph_selected_node_id = Some("n_tpl".into());
        app.active_window_menu_key = Some(GENtleApp::native_menu_key_for_viewport(
            egui::ViewportId::ROOT,
        ));
        assert_eq!(app.selected_sequence_context(false).unwrap().0, "tpl");
        let snapshot = |app: &GENtleApp| {
            let engine = app.engine.read().unwrap();
            serde_json::to_value((
                engine.state(),
                engine.history_summary(),
                engine.operation_log(),
                engine.mutation_revision(),
                engine.execution_revision(),
            ))
            .unwrap()
        };
        let before = snapshot(&app);
        let report = app.molecular_navigation_report().unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (cartoon_svg, regions) = render_cartoon_with_regions(&spec, &[]);
        let tree = crate::svg_png::parse_preview_svg(&cartoon_svg, &usvg::Options::default())
            .unwrap();
        let logical_size = Vec2::new(tree.size().width(), tree.size().height());
        let site = regions
            .iter()
            .find(|r| {
                r.feature_id.as_deref() == Some("forward_primer_site")
                    && r.strand == Some(CartoonStrand::Bottom)
                    && r.event_id == "primers_tails"
            })
            .unwrap();
        let ctx = Context::default();
        let size = Vec2::new(1550.0, 1300.0);
        app.molecular_navigation.zoom = Some(1.35);
        let (_, uploads) = paint(&ctx, &mut app, size, vec![]);
        let (frame, _) = paint(&ctx, &mut app, size, vec![]);
        let (id, _) = &uploads[1];
        let image = image_rect(&frame, *id);
        let [x, y, w, h] = site.bounds;
        let pos = image.min
            + Vec2::new(
                (x + 0.5 * w) * image.width() / logical_size.x,
                (y + 0.5 * h) * image.height() / logical_size.y,
            );
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let original = app.molecular_navigation.current.clone();
        let _ = paint(&ctx, &mut app, size, vec![egui::Event::PointerMoved(pos)]);
        assert_eq!(app.molecular_navigation.current, original);
        assert_eq!(app.molecular_navigation.hover.len(), 1);
        let _ = paint(&ctx, &mut app, size, vec![button(true)]);
        let _ = paint(&ctx, &mut app, size, vec![button(false)]);
        let selected = app.molecular_navigation.current.clone();
        let pick = &selected.picks[0];
        assert_eq!(pick.node, "product.forward_primer");
        assert_eq!(pick.strand, Some(CartoonStrand::Bottom));
        assert!(pick.target.as_deref().unwrap().ends_with(":forward-site"));
        let row_id = app.engine.read().unwrap().state().lineage.seq_to_node
            [&report.extended_forward_seq_id]
            .clone();
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        assert_eq!(app.selected_sequence_context(false).unwrap().0, "tpl");
        let template = app
            .lineage_rows
            .iter()
            .find(|row| row.node_id == "n_tpl")
            .unwrap()
            .clone();
        app.follow_molecular_lineage_row(&template);
        let _ = paint(&ctx, &mut app, size, vec![egui::Event::PointerGone]);
        assert_eq!(
            app.molecular_navigation.current.picks,
            vec![Pick::node("product.template")]
        );
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        app.molecular_navigation.travel(false);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert_eq!(app.molecular_navigation.current, selected);
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        assert_eq!(app.selected_sequence_context(false).unwrap().0, "tpl");
        app.molecular_navigation.clear();
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        assert_eq!(app.selected_sequence_context(false).unwrap().0, "tpl");
        app.navigate_project_target(
            ProjectNavigationKind::SequenceRecord,
            &report.extended_forward_seq_id,
        );
        assert_eq!(app.lineage_graph_selected_node_id, Some(row_id));
        assert_eq!(
            app.selected_sequence_context(false).unwrap().0,
            report.extended_forward_seq_id
        );
        assert_eq!(snapshot(&app), before);
    }

    #[test]
    fn missing_handoff_or_sequence_discards_stale_navigation_highlights() {
        let (mut app, _) = workflow_app();
        let ctx = Context::default();
        let size = Vec2::new(1400.0, 1000.0);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert!(!app.molecular_navigation.linked_rows.is_empty());
        let report = app.molecular_navigation_report().unwrap();
        app.engine
            .write()
            .unwrap()
            .state_mut()
            .sequences
            .remove(&report.extended_forward_seq_id);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert!(app.molecular_navigation.linked_rows.is_empty());
        assert!(
            app.molecular_navigation
                .status
                .contains("no longer available")
        );

        app.molecular_navigation.current.handoff = "deleted-handoff".into();
        app.molecular_navigation.current.picks = vec![Pick::node("product.template")];
        app.molecular_navigation.linked_rows.insert("n_tpl".into());
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert!(app.molecular_navigation.linked_rows.is_empty());
        assert!(app.molecular_navigation.status.contains("handoff"));
    }

    #[test]
    fn mixed_selection_and_history_remain_handoff_scoped_and_never_guess() {
        let mut nav = MolecularNavigationUiState::default();
        let first = Pick::node("product.forward_primer");
        let second = Pick::node("product.reverse_primer");
        nav.visit(Visit {
            handoff: "one".into(),
            picks: vec![first.clone()],
        });
        nav.follow(&[first.clone(), second.clone()], false);
        assert_eq!(nav.alternatives.len(), 2);
        assert_eq!(nav.current.picks, vec![first.clone()]);
        nav.select(second.clone(), true);
        let both = nav.current.clone();
        assert_eq!(both.picks.len(), 2);
        nav.visit(Visit {
            handoff: "two".into(),
            picks: vec![first.clone()],
        });
        nav.travel(false);
        assert_eq!(nav.current, both);
        nav.travel(true);
        assert_eq!(nav.current.handoff, "two");
        nav.travel(false);
        nav.select(second, true);
        assert_eq!(nav.current.picks, vec![first]);
        assert!(nav.forward.is_empty());
        nav.follow(&[], false);
        assert!(nav.status.contains("no explicit link"));
        nav.clear();
        assert!(nav.current.picks.is_empty());
    }

    #[test]
    fn workflow_resize_and_selection_paint_current_native_scale_diagrams() {
        let (mut app, _) = workflow_app();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_ref()
            .unwrap();
        let reverse = graph
            .nodes
            .iter()
            .find(|node| node.id == "product.reverse_primer")
            .unwrap();
        let ctx = Context::default();
        let small = Vec2::new(800.0, 600.0);
        let large = Vec2::new(1500.0, 980.0);
        let (first, initial) = paint(&ctx, &mut app, large, vec![]);
        assert_eq!(initial.len(), 2, "workflow and mechanism textures");
        let (workflow, ref pixels) = initial[0];
        let original = image_rect(&first, workflow);
        assert!(original.width() > large.x && original.height() > small.y);
        assert_eq!(original.width(), pixels.width() as f32);
        assert!(
            pixels
                .pixels()
                .contains(&egui::Color32::from_rgb(255, 140, 0))
        );
        let (resized, cached) = paint(&ctx, &mut app, small, vec![]);
        assert_eq!(image_rect(&resized, workflow).size(), original.size());
        assert!(cached.is_empty(), "unchanged drawing should be reused");
        assert_eq!(
            app.molecular_navigation
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
            Some("product.forward_primer")
        );

        let (wide, _) = paint(&ctx, &mut app, large, vec![]);
        let pos = wide
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text() == reverse.label => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .expect("reverse primer selector");
        let click = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let _ = paint(
            &ctx,
            &mut app,
            large,
            vec![egui::Event::PointerMoved(pos), click(true)],
        );
        let (_, updated) = paint(&ctx, &mut app, large, vec![click(false)]);
        assert_eq!(
            app.molecular_navigation
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
            Some(reverse.id.as_str())
        );
        assert_eq!(updated.len(), 2);
        for ((old_id, old), (new_id, new)) in initial.iter().zip(&updated) {
            assert_ne!(old_id, new_id);
            assert!(
                old.pixels() != new.pixels(),
                "selection must change the actual raster"
            );
        }
        let id = updated[0].0;
        let (rest, _) = paint(&ctx, &mut app, small, vec![]);
        let rect = image_rect(&rest, id);
        let clip = rest
            .shapes
            .iter()
            .find(|item| item.shape.texture_id() == id)
            .unwrap()
            .clip_rect;
        let pointer = rect.intersect(clip).center();
        let _ = paint(
            &ctx,
            &mut app,
            small,
            vec![egui::Event::PointerMoved(pointer)],
        );
        let _ = paint(
            &ctx,
            &mut app,
            small,
            vec![egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(-40.0, -30.0),
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Trackpad,
                modifiers: Default::default(),
            }],
        );
        let (scrolled, _) = paint(&ctx, &mut app, small, vec![]);
        let moved = image_rect(&scrolled, id);
        assert!(
            moved.left() < rect.left() && moved.top() < rect.top(),
            "{rect:?} -> {moved:?}"
        );
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }
}
