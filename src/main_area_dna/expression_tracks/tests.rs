//! Synthetic overlays on the G14 project; no native file dialog or external data.

use super::*;
use crate::engine::gene_probe_navigation::LiveProbeAudit;
use std::collections::BTreeSet;
use std::path::Path;

fn window(dir: &Path) -> MainAreaDna {
    let mut req = GentleEngine::synthetic_probe_audit(dir);
    let input = req.probe_audit.take().unwrap();
    let report = Arc::new(GentleEngine::inspect_gene_heatmap(&req).unwrap());
    let audit = Arc::new(LiveProbeAudit::check(&report, &input).unwrap());
    let engine = GentleEngine::synthetic_probe_project();
    let dna = engine.state().sequences["a"].clone();
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("a".into()), Some(engine.clone()));
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let mut target = engine
        .read()
        .unwrap()
        .probe_navigation_targets(&audit.checked_location("c1").unwrap(), &input.genome_id)
        .unwrap()
        .remove(0);
    let tracks = audit
        .project_expression(
            &engine.read().unwrap(),
            &target,
            &report,
            &BTreeSet::from([0, 1]),
        )
        .unwrap();
    target.expression = Some(Arc::new(tracks));
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((3, 6)));
    assert_eq!(
        before,
        serde_json::to_value(engine.read().unwrap().state()).unwrap()
    );
    area
}

#[test]
fn g18_map_handoff_and_probe_return_keep_the_local_colour_scale() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let ctx = egui::Context::default();
    let view = area.expression_tracks.as_mut().unwrap();
    view.scale = 4.5;
    ExpressionAction::Transcripts(view.tracks.clone(), view.scale).send(&ctx);
    let Some(ExpressionAction::Transcripts(tracks, scale)) = ExpressionAction::take(&ctx) else {
        panic!("missing matrix handoff")
    };
    assert!(ExpressionAction::take(&ctx).is_none());
    assert_eq!(scale, 4.5);
    let target = tracks
        .probe_focus(&area.engine.as_ref().unwrap().read().unwrap(), "c2", true)
        .unwrap();
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((10, 11)));
    assert_eq!(area.expression_tracks.as_ref().unwrap().scale, 4.5);
}

#[test]
fn g15_local_pan_and_redraw_use_the_visible_range_without_writing_the_project() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let engine = area.engine.clone().unwrap();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let revision = engine.read().unwrap().execution_revision();
    area.set_linear_viewport(10, 10);
    let ctx = egui::Context::default();
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
        area.render_expression_tracks(ui, 30.0, 430.0, 500.0);
    });
    output.textures_delta.clear();
    let view = area.expression_tracks.as_ref().unwrap();
    assert_eq!(view.geometry, Some((10, 10, 400.0_f32.to_bits())));
    assert_eq!(view.bands.len(), 2);
    assert_eq!(view.bands[0].glyphs[0].edges, [None, Some(20.0)]);
    assert_eq!(
        before,
        serde_json::to_value(engine.read().unwrap().state()).unwrap()
    );
    assert_eq!(revision, engine.read().unwrap().execution_revision());
    engine.write().unwrap().state_mut().sequences.remove("b");
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
        area.render_expression_tracks(ui, 30.0, 430.0, 500.0);
    });
    output.textures_delta.clear();
    assert!(area.expression_tracks.is_none());
}

#[test]
fn g15_stopping_discards_staged_svg_and_existing_destinations_are_protected() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let view = area.expression_tracks.as_mut().unwrap();
    let ctx = egui::Context::default();
    let path = dir.path().join("my map.svg");
    let stage = |view: &mut TrackView| {
        let file = tempfile::NamedTempFile::new_in(dir.path()).unwrap();
        let staged = file.path().to_owned();
        let (tx, rx) = mpsc::channel();
        view.pending = Some(PendingSvg {
            rx: Mutex::new(rx),
            with_rna: false,
        });
        tx.send(Ok((file, path.clone()))).unwrap();
        staged
    };
    let staged = stage(view);
    view.scale = 7.5;
    let copy = view.clone();
    assert!(Arc::ptr_eq(&copy.tracks, &view.tracks));
    assert_eq!(copy.scale, 7.5);
    assert!(copy.pending.is_none());
    assert!(view.pending.is_some() && staged.exists());
    view.stop_waiting();
    assert!(!path.exists() && !staged.exists());
    std::fs::write(&path, "keep").unwrap();
    let staged = stage(view);
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| view.poll(ui));
    output.textures_delta.clear();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "keep");
    assert!(!staged.exists());
    assert!(view.status.contains("Choose a new SVG"));
}

// A hand-made presentation snapshot only. The G20-to-map tests exercise actual J1 files.
fn sample_arc(area: &MainAreaDna) -> Arc<SpliceTrack> {
    use crate::engine::{
        ObservedSpliceJunctionResultBinding, ProbeJunctionEvidence,
        gene_probe_navigation::splice::SpliceEvent,
    };
    let tracks = &area.expression_tracks.as_ref().unwrap().tracks;
    let engine = area.engine.as_ref().unwrap().read().unwrap();
    let mut evidence = ProbeJunctionEvidence {
        orientation: None,
        source_relations: Default::default(),
        support: Default::default(),
        grouped_support: Vec::new(),
        recurrence: None,
    };
    evidence.support.definite.qualified_only = 3;
    Arc::new(SpliceTrack {
        owner: Arc::downgrade(tracks),
        generation: engine.state().sequences["a"].feature_generation(),
        events: vec![SpliceEvent {
            id: "mock".into(),
            genomic: [111, 191],
            local: [10, 90],
            probes: Vec::new(),
            evidence,
        }]
        .into(),
        binding: ObservedSpliceJunctionResultBinding {
            schema: String::new(),
            request_sha256: String::new(),
            report_content_sha256: String::new(),
            report_path: String::new(),
            outcome: String::new(),
        },
        report: String::new(),
        fasta: String::new(),
        fasta_sha256: String::new(),
        assessment_sha256: String::new(),
    })
}

#[test]
fn g21_click_on_an_unprobed_arc_returns_the_original_session_and_event_once() {
    let dir = tempfile::tempdir().unwrap();
    let area = window(dir.path());
    let track = sample_arc(&area);
    let mut view = SpliceView::new(Arc::downgrade(&track));
    let ctx = egui::Context::default();
    let mut frame = |events| {
        let mut center = egui::Pos2::ZERO;
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(Rect::from_min_size(egui::Pos2::ZERO, vec2(850., 460.))),
                events,
                ..Default::default()
            },
            |ui| {
                view.prepare(ui, &track, (0, 100, 400_f32.to_bits()));
                center = pos2(
                    30. + view.rows[0][0].label_x,
                    ui.next_widget_position().y + ROW_HEIGHT - 27.,
                );
                view.paint(ui, &track, 0, 30., ROW_HEIGHT);
            },
        );
        output.textures_delta.clear();
        center
    };
    let pos = frame(vec![]);
    let button = |pressed| egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed,
        modifiers: Default::default(),
    };
    frame(vec![egui::Event::PointerMoved(pos), button(true)]);
    frame(vec![button(false)]);
    let Some(ExpressionAction::Splice(session, Some(0))) = ExpressionAction::take(&ctx) else {
        panic!("missing arc pick")
    };
    assert!(session.ptr_eq(&Arc::downgrade(&track)));
    assert!(ExpressionAction::take(&ctx).is_none());
}

#[test]
fn g23_click_on_the_map_returns_the_exact_junction_cell_once() {
    use crate::engine::gene_probe_navigation::junction::{JunctionPick, JunctionSession};

    let dir = tempfile::tempdir().unwrap();
    let (engine, _, _, _) = GentleEngine::synthetic_probe_junctions(dir.path());
    let inputs = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_junction_comparison(inputs.path());
    let report = Arc::new(GentleEngine::read_junction_comparison(&request).unwrap());
    let session = Arc::new(JunctionSession { request, report });
    let pick = JunctionPick {
        session: Arc::downgrade(&session),
        row: 0,
        column: 1,
    };
    let dna = engine.state().sequences["reverse"].clone();
    let engine = Arc::new(RwLock::new(engine));
    let target = pick.focus(&engine, "reverse").unwrap();
    let mut area = MainAreaDna::new(dna, Some("reverse".into()), Some(engine));
    area.focus_heatmap_probe(&target).unwrap();
    let ctx = egui::Context::default();
    let mut frame = |events| {
        let mut center = egui::Pos2::ZERO;
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(Rect::from_min_size(egui::Pos2::ZERO, vec2(850., 460.))),
                events,
                ..Default::default()
            },
            |ui| {
                area.render_expression_tracks(ui, 0., 850., 460.);
                center = pos2(425., ui.next_widget_position().y - ui.spacing().item_spacing.y - 15.);
            },
        );
        output.textures_delta.clear();
        center
    };
    let pos = frame(vec![]);
    let button = |pressed| egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed,
        modifiers: Default::default(),
    };
    frame(vec![egui::Event::PointerMoved(pos), button(true)]);
    frame(vec![button(false)]);
    let Some(ExpressionAction::Junction(returned)) = ExpressionAction::take(&ctx) else {
        panic!("missing junction return")
    };
    assert!(returned.session.ptr_eq(&pick.session));
    assert_eq!((returned.row, returned.column), (0, 1));
    assert!(ExpressionAction::take(&ctx).is_none());
}

#[test]
fn g21_clearing_rna_removes_arcs_and_cancels_staged_svg_without_dropping_array_tracks() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let track = sample_arc(&area);
    let tracks = area.expression_tracks.as_ref().unwrap().tracks.clone();
    let probe = tracks
        .probe_focus(&area.engine.as_ref().unwrap().read().unwrap(), "c2", true)
        .unwrap();
    area.focus_heatmap_probe(&probe).unwrap();
    assert!(area.expression_tracks.as_ref().unwrap().splice.is_none());
    let focus = track
        .focus(
            &area.engine.as_ref().unwrap().read().unwrap(),
            &area.expression_tracks.as_ref().unwrap().tracks,
        )
        .unwrap();
    area.focus_heatmap_probe(&focus).unwrap();
    assert_eq!(area.current_linear_viewport(), (0, 100, 100));
    area.expression_tracks
        .as_mut()
        .unwrap()
        .splice
        .as_mut()
        .unwrap()
        .weighted = true;
    area.focus_heatmap_probe(&probe).unwrap();
    let view = area.expression_tracks.as_mut().unwrap();
    let arcs = view.splice.as_ref().unwrap();
    assert!(arcs.visible && arcs.weighted);
    let path = dir.path().join("not published.svg");
    let file = tempfile::NamedTempFile::new_in(dir.path()).unwrap();
    let staged = file.path().to_owned();
    let (tx, rx) = mpsc::channel();
    view.pending = Some(PendingSvg {
        rx: Mutex::new(rx),
        with_rna: true,
    });
    tx.send(Ok((file, path.clone()))).unwrap();
    drop(track);
    let ctx = egui::Context::default();
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
        area.render_expression_tracks(ui, 30., 430., 500.)
    });
    output.textures_delta.clear();
    let view = area.expression_tracks.as_ref().unwrap();
    assert!(view.splice.is_none() && view.pending.is_none());
    assert!(!view.bands.is_empty());
    assert!(!staged.exists() && !path.exists());
}
