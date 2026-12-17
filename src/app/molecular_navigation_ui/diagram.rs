//! Pointer navigation over the renderer's native coordinate system.

use super::*;
use egui::{Color32, Pos2, Rect, Sense, Stroke, StrokeKind};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Diagram {
    Workflow,
    Mechanism,
}

#[derive(Clone, Debug)]
pub(super) struct Hit {
    pub bounds: [f32; 4],
    pub label: String,
    pub links: Vec<Pick>,
}

impl Hit {
    pub fn cartoon(region: &CartoonRegion, cartoon: &str, map: &MolecularNavigationMap) -> Self {
        let mut direct = Vec::new();
        let mut molecule = Vec::new();
        let mut event = Vec::new();
        for binding in &map.bindings {
            for target in &binding.cartoon_targets {
                if region.matches(cartoon, target) {
                    direct.push(Pick {
                        node: binding.workflow_node_id.clone(),
                        target: Some(target.target_id.clone()),
                        strand: region.strand,
                    });
                } else if target.availability == NavigationAvailability::Available
                    && target.cartoon_id == cartoon
                    && target.event_id == region.event_id
                    && target.molecule_id == region.molecule_id
                    && target.feature_id.is_none()
                    && region.feature_id.is_some()
                {
                    molecule.push(Pick {
                        node: binding.workflow_node_id.clone(),
                        target: Some(target.target_id.clone()),
                        strand: region.strand,
                    });
                } else if target.availability == NavigationAvailability::Available
                    && target.cartoon_id == cartoon
                    && target.event_id == region.event_id
                    && target.molecule_id.is_none()
                    && target.feature_id.is_none()
                    && region.molecule_id.is_some()
                {
                    event.push(Pick {
                        node: binding.workflow_node_id.clone(),
                        target: Some(target.target_id.clone()),
                        strand: region.strand,
                    });
                }
            }
        }
        let mut label = region.label.clone();
        if let Some(strand) = region.strand {
            label.push_str(&format!(" · {}", strand_label(strand)));
        }
        let links = if !direct.is_empty() {
            direct
        } else if !molecule.is_empty() {
            if let Some(id) = region.molecule_id.as_deref() {
                label.push_str(&format!(" · Part of molecule {id}"));
            }
            molecule
        } else {
            if !event.is_empty() {
                label.push_str(&format!(" · Part of event {}", region.event_id));
            }
            event
        };
        Self {
            bounds: region.bounds,
            label,
            links,
        }
    }

    fn rect(&self, image: Rect, scale: Vec2) -> Rect {
        let [x, y, w, h] = self.bounds;
        Rect::from_min_size(image.min + Vec2::new(x, y) * scale, Vec2::new(w, h) * scale)
    }
}

fn strand_label(strand: CartoonStrand) -> &'static str {
    match strand {
        CartoonStrand::Top => "top strand",
        CartoonStrand::Bottom => "bottom strand",
        CartoonStrand::Both => "both strands",
    }
}

pub(super) fn validate_cartoon_region_contract(
    cartoon: &str,
    map: &MolecularNavigationMap,
    regions: &[CartoonRegion],
) -> Result<(), String> {
    for binding in &map.bindings {
        for target in &binding.cartoon_targets {
            if target.cartoon_id != cartoon {
                continue;
            }
            let direct = regions.iter().any(|region| region.matches(cartoon, target));
            if target.availability == NavigationAvailability::Available && !direct {
                return Err(format!(
                    "Available cartoon target '{}' has no exact renderer region",
                    target.target_id
                ));
            }
            if target.availability != NavigationAvailability::Available
                && regions.iter().any(|region| {
                    Hit::cartoon(region, cartoon, map)
                        .links
                        .iter()
                        .any(|link| link.target.as_ref() == Some(&target.target_id))
                })
            {
                return Err(format!(
                    "Unavailable cartoon target '{}' produced an active link",
                    target.target_id
                ));
            }
        }
    }
    Ok(())
}

fn hit_at(hits: &[Hit], image: Rect, scale: Vec2, clip: Rect, point: Pos2) -> Option<&Hit> {
    if !clip.intersect(image).contains(point) {
        return None;
    }
    // The paint order is panel, molecule, segments, primer glyphs.
    hits.iter()
        .rev()
        .find(|hit| hit.rect(image, scale).contains(point))
}

fn display_zoom(
    fit: bool,
    zoom: Option<f32>,
    available_width: f32,
    height: f32,
    logical_size: Vec2,
) -> f32 {
    if fit {
        ((available_width - 18.0).max(80.0) / logical_size.x)
            .min(height / logical_size.y)
            .clamp(0.1, 2.5)
    } else {
        zoom.unwrap_or(1.0)
    }
}

impl Diagram {
    pub fn show(
        self,
        ui: &mut Ui,
        nav: &mut MolecularNavigationUiState,
        svg: &str,
        hits: &[Hit],
        height: f32,
        hovered: &mut Vec<Pick>,
    ) {
        let slot = match self {
            Self::Workflow => "molecular_navigation_workflow_scroll",
            Self::Mechanism => "molecular_navigation_mechanism_scroll",
        };
        let logical_size = match crate::svg_png::parse_preview_svg(
            svg,
            &usvg::Options::default(),
        ) {
            Ok(tree) => Vec2::new(tree.size().width(), tree.size().height()),
            Err(error) => {
                ui.colored_label(ui.visuals().error_fg_color, error.to_string());
                return;
            }
        };
        let display_zoom = display_zoom(
            nav.fit,
            nav.zoom,
            ui.available_width(),
            height,
            logical_size,
        );
        let texture = match diagram_texture(
            ui,
            slot,
            svg,
            ui.ctx().pixels_per_point() * display_zoom,
        ) {
            Ok(texture) => texture,
            Err(message) => {
                ui.colored_label(ui.visuals().error_fg_color, message);
                return;
            }
        };
        debug_assert_eq!(texture.handle.resolution(), texture.raster_dimensions);
        let native = texture.logical_size;
        let size = native * display_zoom;
        let mut area = egui::ScrollArea::both()
            .id_salt(slot)
            .max_height(height)
            .min_scrolled_height(height)
            .auto_shrink([false, false]);
        let center = match self {
            Self::Workflow => std::mem::take(&mut nav.center_workflow),
            Self::Mechanism => std::mem::take(&mut nav.center_cartoon),
        };
        if center
            && let Some(pick) = nav.current.picks.first()
            && let Some(hit) = hits
                .iter()
                .find(|h| h.links.iter().any(|link| pick.covers(link)))
        {
            // Only explicit navigation may reposition a diagram; hovering never scrolls.
            let center = hit
                .rect(Rect::from_min_size(Pos2::ZERO, size), size / native)
                .center();
            let view = Vec2::new(ui.available_width(), height);
            area = area.scroll_offset((center.to_vec2() - view * 0.5).max(Vec2::ZERO));
        }
        let output = area.show(ui, |ui| {
            let response = ui.add(
                egui::Image::new(&texture.handle)
                    .fit_to_exact_size(size)
                    .sense(Sense::click()),
            );
            let image = response.rect;
            let scale = image.size() / native;
            let under = response
                .hover_pos()
                .and_then(|pos| hit_at(hits, image, scale, ui.clip_rect(), pos));
            for hit in hits {
                if under.is_some_and(|h| std::ptr::eq(h, hit))
                    || hit
                        .links
                        .iter()
                        .any(|link| nav.hover.iter().any(|p| p.covers(link)))
                {
                    ui.painter().rect_stroke(
                        hit.rect(image, scale).expand(1.5),
                        3.0,
                        Stroke::new(1.8, Color32::from_rgb(0, 110, 150)),
                        StrokeKind::Outside,
                    );
                }
            }
            if let Some(hit) = under {
                hovered.clone_from(&hit.links);
                let hint = if hit.links.is_empty() {
                    "No explicit workflow link".to_owned()
                } else {
                    ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                    hit.links
                        .iter()
                        .map(|p| p.node.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                };
                response
                    .clone()
                    .on_hover_text_at_pointer(format!("{}\n{hint}", hit.label));
                if response.clicked() {
                    nav.follow(&hit.links, ui.input(|input| input.modifiers.shift));
                    match self {
                        Self::Workflow => nav.center_workflow = false,
                        Self::Mechanism => nav.center_cartoon = false,
                    }
                    if response.double_clicked() && hit.links.len() == 1 {
                        nav.reveal = Some(match self {
                            Self::Workflow => Self::Mechanism,
                            Self::Mechanism => Self::Workflow,
                        });
                    }
                    ui.ctx().request_repaint();
                }
            }
            if response.secondary_clicked() {
                nav.menu = under.cloned().map(|hit| (self, hit));
            }
            response.context_menu(|ui| {
                if let Some((kind, hit)) = nav.menu.clone()
                    && kind == self
                {
                    ui.strong(hit.label);
                    if hit.links.is_empty() {
                        ui.label("No explicit workflow link");
                    }
                    for link in hit.links {
                        if ui.button(format!("Inspect {}", link.node)).clicked() {
                            nav.select(link, false);
                            ui.close();
                        }
                    }
                }
                if ui.button("Clear selection").clicked() {
                    nav.clear();
                    ui.close();
                }
            });
        });
        if nav.reveal == Some(self) {
            ui.scroll_to_rect(output.inner_rect, Some(egui::Align::Center));
            nav.reveal = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::molecular_navigation::{
        CartoonNavigationTarget, MolecularNavigationBinding,
    };

    fn map_with_targets(targets: Vec<CartoonNavigationTarget>) -> MolecularNavigationMap {
        MolecularNavigationMap {
            bindings: vec![MolecularNavigationBinding {
                workflow_node_id: "workflow.node".into(),
                cartoon_targets: targets,
                ..Default::default()
            }],
            ..Default::default()
        }
    }

    fn target(id: &str, feature: Option<&str>, strand: Option<CartoonStrand>) -> CartoonNavigationTarget {
        CartoonNavigationTarget {
            target_id: id.into(),
            cartoon_id: "cartoon".into(),
            event_id: "event".into(),
            molecule_id: Some("molecule".into()),
            feature_id: feature.map(str::to_string),
            strand,
            availability: NavigationAvailability::Available,
            ..Default::default()
        }
    }

    fn feature_region(strand: CartoonStrand) -> CartoonRegion {
        CartoonRegion {
            event_id: "event".into(),
            molecule_id: Some("molecule".into()),
            feature_id: Some("feature".into()),
            strand: Some(strand),
            label: "Unlinked segment".into(),
            bounds: [0.0, 0.0, 10.0, 10.0],
        }
    }

    #[test]
    fn direct_feature_link_precedes_explicit_molecule_parent_fallback() {
        let map = map_with_targets(vec![
            target("molecule-target", None, None),
            target("feature-target", Some("feature"), Some(CartoonStrand::Top)),
        ]);
        let hit = Hit::cartoon(&feature_region(CartoonStrand::Top), "cartoon", &map);
        assert_eq!(hit.links.len(), 1);
        assert_eq!(hit.links[0].target.as_deref(), Some("feature-target"));
        assert!(!hit.label.contains("Part of"));
    }

    #[test]
    fn unlinked_feature_uses_only_explicit_molecule_then_event_hierarchy() {
        let molecule = map_with_targets(vec![target("molecule-target", None, None)]);
        let hit = Hit::cartoon(&feature_region(CartoonStrand::Top), "cartoon", &molecule);
        assert_eq!(hit.links.len(), 1);
        assert_eq!(hit.links[0].target.as_deref(), Some("molecule-target"));
        assert!(hit.label.contains("Part of molecule molecule"));

        let mut event_target = target("event-target", None, None);
        event_target.molecule_id = None;
        let event = map_with_targets(vec![event_target]);
        let hit = Hit::cartoon(&feature_region(CartoonStrand::Top), "cartoon", &event);
        assert_eq!(hit.links[0].target.as_deref(), Some("event-target"));
        assert!(hit.label.contains("Part of event event"));
    }

    #[test]
    fn strand_specific_links_use_human_labels_and_never_cross_strands() {
        let map = map_with_targets(vec![target(
            "bottom-target",
            Some("feature"),
            Some(CartoonStrand::Bottom),
        )]);
        assert!(
            Hit::cartoon(&feature_region(CartoonStrand::Top), "cartoon", &map)
                .links
                .is_empty()
        );
        let bottom = Hit::cartoon(&feature_region(CartoonStrand::Bottom), "cartoon", &map);
        assert_eq!(bottom.links.len(), 1);
        assert!(bottom.label.contains("bottom strand"));
        assert!(!bottom.label.contains("Bottom"));
    }

    #[test]
    fn clipped_and_scrolled_hit_test_uses_paint_order_not_colour() {
        let image = Rect::from_min_size(egui::pos2(-140.0, -30.0), Vec2::splat(500.0));
        let clip = Rect::from_min_size(Pos2::ZERO, Vec2::splat(220.0));
        let hits = [
            Hit {
                bounds: [0., 0., 250., 250.],
                label: "event".into(),
                links: vec![],
            },
            Hit {
                bounds: [60., 40., 25., 10.],
                label: "segment".into(),
                links: vec![],
            },
        ];
        let at = |x, y| hit_at(&hits, image, Vec2::splat(2.0), clip, egui::pos2(x, y));
        assert_eq!(at(10., 55.).unwrap().label, "segment");
        assert_eq!(at(10., 95.).unwrap().label, "event");
        assert!(at(-10., 55.).is_none());
    }

    #[test]
    fn fit_and_explicit_zoom_use_logical_points_not_texture_pixels() {
        let logical = Vec2::new(1000.0, 500.0);
        assert_eq!(display_zoom(false, None, 600.0, 300.0, logical), 1.0);
        assert_eq!(display_zoom(false, Some(1.75), 600.0, 300.0, logical), 1.75);
        assert!((display_zoom(true, Some(2.0), 600.0, 300.0, logical) - 0.582).abs() < 0.001);
    }
}
