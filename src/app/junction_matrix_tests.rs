//! Offline G23 checks. Reuse G19/G22 synthetic J1 bundles; mock cells only for display tests.
use super::super::{Format, GentleEngine, JunctionView, Outcome, Output, Request, stage};
use super::*;
use crate::engine::{JunctionComparisonCounts, ObservedJunctionSupportCounts};
use gentle_protocol::gene_set_heatmap::HeatmapInput;
use std::{
    fs,
    path::{Path, PathBuf},
    sync::{RwLock, mpsc},
};

fn session(request: Request) -> Arc<JunctionSession> {
    let report = GentleEngine::read_junction_comparison(&request).unwrap();
    Arc::new(JunctionSession {
        request,
        report: Arc::new(report),
    })
}

fn recorded(definite: usize, possible: usize) -> Cell {
    let mut flanks = ObservedJunctionSupportCounts::default();
    flanks.definite.qualified_only = definite;
    flanks.possible_only.mixed = possible;
    Cell {
        status: Status::Recorded,
        orientation: Some('+'),
        counts: Some(JunctionComparisonCounts {
            definite_records: definite,
            possible_only_records: possible,
            flanks,
        }),
    }
}

fn missing(status: Status) -> Cell {
    Cell {
        status,
        counts: None,
        orientation: None,
    }
}

fn queue(view: &mut JunctionView, result: Outcome) {
    let (tx, rx) = mpsc::channel();
    view.pending = Some(rx);
    assert!(tx.send(result).is_ok());
}

fn navigation(dir: &Path) -> (Arc<RwLock<GentleEngine>>, Matrix) {
    let (engine, _, path, reference_fasta) = GentleEngine::synthetic_probe_junctions(dir);
    let matrix = Matrix::new(session(Request {
        gene_id: "foreign_gene".into(),
        assembly: "invented_assembly".into(),
        reference_fasta,
        reports: vec![HeatmapInput {
            label: "Run".into(),
            path,
        }],
        format: Format::Json,
    }));
    (Arc::new(RwLock::new(engine)), matrix)
}

#[test]
fn g23_threshold_counts_matching_columns_without_pooling_reads() {
    let cells = [
        recorded(1, 1),
        recorded(0, 2),
        recorded(9, 0),
        missing(Status::NoGroupSupportRow),
    ];
    let mut filter = Filters {
        min_reads: 2,
        extra_columns: 1,
        ..Default::default()
    };
    assert!(filter.includes(&cells, &[0, 1]));
    filter.min_reads = 3;
    assert!(!filter.includes(&cells, &[0, 1, 2]));
    filter.min_reads = 2;
    filter.definite_only = true;
    assert!(!filter.includes(&cells, &[0, 1, 2]));
    filter.min_reads = 1;
    assert!(filter.includes(&cells, &[0, 1, 2]));
    assert!(!filter.includes(&cells, &[0, 1, 3]));
    filter.definite_only = false;
    filter.min_reads = 0;
    assert!(!filter.includes(&cells, &[0, 3]));
}

#[test]
fn g23_flank_partitions_keep_missing_distinct_from_zero() {
    let mut cell = recorded(2, 3);
    let c = cell.counts.as_mut().unwrap();
    c.flanks.definite.insufficient_only = 1;
    c.flanks.possible_only.unassessed_only = 4;
    c.definite_records += 1;
    c.possible_only_records += 4;
    for (quality, counts) in [
        (Quality::All, (3, 7)),
        (Quality::Qualified, (2, 0)),
        (Quality::Insufficient, (1, 0)),
        (Quality::Unassessed, (0, 4)),
        (Quality::Mixed, (0, 3)),
    ] {
        assert_eq!(quality.counts(&cell), Some(counts));
        for status in [
            Status::NotObservedInReport,
            Status::NotAssessable,
            Status::NoGroupSupportRow,
        ] {
            assert_eq!(quality.counts(&missing(status)), None);
            assert_ne!(
                badge(&missing(status), quality).1,
                badge(&recorded(0, 0), quality).1
            );
        }
    }
    assert_eq!(badge(&recorded(0, 2), Quality::Qualified).1, "D 0   P 0");
    assert_ne!(
        badge(&recorded(1, 0), Quality::All).0,
        badge(&recorded(0, 1), Quality::All).0
    );
}

#[test]
fn g23_unit_changes_keep_identical_group_names_local_to_each_report() {
    let dir = tempfile::tempdir().unwrap();
    let mut data = session(GentleEngine::synthetic_junction_comparison(dir.path()));
    let report = Arc::get_mut(&mut Arc::get_mut(&mut data).unwrap().report).unwrap();
    // Presentation-only data: one synthetic group at each level in both reports.
    for unit in [Unit::Library, Unit::CdnaPrep, Unit::BiologicalSample] {
        for source_index in 0..2 {
            report
                .columns
                .push(crate::engine::JunctionComparisonColumn {
                    source_index,
                    unit,
                    id: Some("same".into()),
                    library_denominator: None,
                });
            report.rows[0].cells.push(recorded(source_index + 1, 0));
        }
    }
    let mut matrix = Matrix::new(data);
    assert_eq!(matrix.columns, [0, 1]);
    for (unit, columns) in [
        (Unit::Library, [2, 3]),
        (Unit::CdnaPrep, [4, 5]),
        (Unit::BiologicalSample, [6, 7]),
    ] {
        matrix.unit = unit;
        matrix.filter();
        assert_eq!(matrix.columns, columns);
        assert!(matrix.selected.is_none());
        assert_eq!(names(&matrix.session.report, columns[0]), ("B", "same"));
        assert_eq!(names(&matrix.session.report, columns[1]), ("A", "same"));
        matrix.select(0, columns[0]);
    }
    matrix.filters = Filters {
        min_reads: 2,
        extra_columns: 1,
        ..Default::default()
    };
    matrix.filter();
    assert!(matrix.rows.is_empty() && matrix.selected.is_none());
    matrix.filters.extra_columns = 0;
    matrix.filter();
    assert_eq!(matrix.rows, [0]);
}

#[test]
fn g23_no_project_or_manifest_required_and_all_exports_match_g22_even_after_filtering() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_junction_comparison(dir.path());
    let mut matrix = Matrix::new(session(request.clone()));
    assert_eq!(matrix.columns, [0, 1]);
    matrix.filters.min_reads = usize::MAX;
    matrix.filter();
    assert!(matrix.rows.is_empty());
    let engine = GentleEngine::new();
    let mut view = JunctionView::default();
    for (ext, fmt) in [
        ("json", Format::Json),
        ("tsv", Format::Tsv),
        ("svg", Format::Svg),
    ] {
        let path = dir.path().join(format!("saved results.{ext}"));
        request.format = fmt;
        let expected = engine.inspect_junction_comparison(&request).unwrap();
        let staged = stage(
            &matrix.session.request,
            &matrix.session.report,
            fmt,
            path.clone(),
        );
        assert!(!path.exists());
        queue(&mut view, staged);
        assert!(view.poll(&RwLock::new(GentleEngine::new())).is_none());
        assert!(path.exists(), "{}", view.status);
        let text = fs::read_to_string(path).unwrap();
        match fmt {
            Format::Json => assert_eq!(
                serde_json::from_str::<serde_json::Value>(&text).unwrap(),
                serde_json::json!(expected)
            ),
            Format::Tsv => assert_eq!(text, expected.tsv.unwrap()),
            Format::Svg => assert_eq!(text, expected.svg.unwrap()),
        }
    }
}

#[test]
fn g23_worker_is_read_only_without_a_sequence_or_array() {
    let dir = tempfile::tempdir().unwrap();
    let engine = RwLock::new(GentleEngine::new());
    let mut view = JunctionView {
        request: GentleEngine::synthetic_junction_comparison(dir.path()),
        ..Default::default()
    };
    view.compare();
    let result = view.pending.take().unwrap().recv().unwrap();
    queue(&mut view, result);
    assert!(view.poll(&engine).is_none());
    let m = view.matrix.as_ref().expect(&view.status);
    assert_eq!(m.rows, [0]);
    assert!(
        m.session
            .report
            .sources
            .iter()
            .all(|s| s.sample_manifest_sha256.is_none())
    );
    let e = engine.read().unwrap();
    assert!(e.junction_windows(&m.session.report, 0).is_empty());
    assert_eq!(e.journal_len(), 0);
}

#[test]
fn g23_stop_waiting_and_project_changes_discard_stages_and_never_clobber_files() {
    let dir = tempfile::tempdir().unwrap();
    let data = session(GentleEngine::synthetic_junction_comparison(dir.path()));
    let engine = RwLock::new(GentleEngine::new());
    let mut view = JunctionView::default();
    view.bind_project(1, 1);
    queue(&mut view, Ok(Output::Comparison(data.clone())));
    view.stop_waiting();
    assert!(view.poll(&engine).is_none());
    assert!(view.matrix.is_none());
    let path = dir.path().join("export.svg");
    let staged = || stage(&data.request, &data.report, Format::Svg, path.clone());
    queue(&mut view, staged());
    view.stop_waiting();
    assert!(view.poll(&engine).is_none());
    assert!(!path.exists());
    queue(&mut view, staged());
    view.bind_project(1, 2);
    assert!(view.poll(&engine).is_none());
    assert!(!path.exists());
    queue(&mut view, staged());
    fs::write(&path, "keep").unwrap();
    assert!(view.poll(&engine).is_none());
    assert_eq!(fs::read_to_string(&path).unwrap(), "keep");
    assert!(view.status.contains("exists"));
}

#[test]
fn g23_map_checks_both_strands_and_keeps_genomic_edge_order() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, m) = navigation(dir.path());
    let anchors = engine
        .read()
        .unwrap()
        .junction_windows(&m.session.report, 0);
    assert_eq!(anchors.len(), 2);
    let pick = m.pick(0, 0);
    for a in anchors {
        let target = pick.focus(&engine, &a.seq_id).unwrap();
        let link = target.junction.unwrap();
        let [lo, hi] = m.session.report.rows[0].exon_edges_1based;
        let expected = if a.strand == Some('-') {
            [a.end_1based - lo, a.end_1based - hi]
        } else {
            [lo - a.start_1based, hi - a.start_1based]
        };
        assert_eq!(link.local, expected);
        assert_eq!(link.genomic, [lo, hi]);
        assert_eq!(link.edges(expected[0], 1, 100.), [Some(50.), None]);
        assert!(
            crate::engine::gene_probe_navigation::splice::arc_points(link.edges(
                expected[0],
                1,
                100.
            ))
            .is_none()
        );
    }
}

#[test]
fn g23_map_preserves_dna_selection_and_project_and_drops_expired_links() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, m) = navigation(dir.path());
    let target = m.pick(0, 0).focus(&engine, "forward").unwrap();
    let guard = engine.read().unwrap();
    let before = serde_json::json!(guard.state());
    let journal = guard.journal_len();
    let dna = guard.state().sequences["forward"].clone();
    drop(guard);
    let mut area =
        crate::main_area_dna::MainAreaDna::new(dna, Some("forward".into()), Some(engine.clone()));
    area.set_selection_range_0based(1, 3).unwrap();
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((1, 3)));
    let guard = engine.read().unwrap();
    assert_eq!(before, serde_json::json!(guard.state()));
    assert_eq!(journal, guard.journal_len());
    drop(guard);
    let _worker_snapshot = m.session.report.clone();
    drop(m);
    assert!(!target.matches_loaded_sequence(&engine.read().unwrap()));
    assert!(area.focus_heatmap_probe(&target).is_err());
}

#[test]
fn g23_mismatching_loaded_bases_or_topology_cannot_receive_an_arc() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, m) = navigation(dir.path());
    let pick = m.pick(0, 0);
    let old = pick.focus(&engine, "forward").unwrap();
    let mut e = engine.write().unwrap();
    let len = e.state().sequences["forward"].len();
    e.state_mut().sequences.insert(
        "forward".into(),
        crate::dna_sequence::DNAsequence::from_sequence(&"A".repeat(len)).unwrap(),
    );
    assert!(!old.matches_loaded_sequence(&e));
    drop(e);
    assert!(pick.focus(&engine, "forward").is_err());
    engine
        .write()
        .unwrap()
        .state_mut()
        .sequences
        .get_mut("reverse")
        .unwrap()
        .set_circular(true);
    assert!(pick.focus(&engine, "reverse").is_err());
}

#[test]
fn g23_modified_reference_or_assessment_blocks_map_and_export() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, m) = navigation(dir.path());
    let files = &m.session.request;
    let path = dir.path().join("not published.tsv");
    let pick = m.pick(0, 0);
    for source in [
        PathBuf::from(&files.reference_fasta),
        Path::new(&files.reports[0].path)
            .parent()
            .unwrap()
            .join("artifacts/assessment.json"),
    ] {
        let original = fs::read(&source).unwrap();
        let mut bytes = original.clone();
        bytes[0] ^= 1;
        fs::write(&source, bytes).unwrap();
        assert!(pick.focus(&engine, "forward").is_err());
        assert!(stage(files, &m.session.report, Format::Tsv, path.clone()).is_err());
        assert!(!path.exists());
        fs::write(source, original).unwrap();
    }
}

#[test]
fn g23_return_reveals_exact_cell_but_never_jumps_to_identical_reopened_report() {
    let dir = tempfile::tempdir().unwrap();
    let data = session(GentleEngine::synthetic_junction_comparison(dir.path()));
    let mut matrix = Matrix::new(data.clone());
    let pick = matrix.pick(0, 1);
    matrix.filters.min_reads = usize::MAX;
    matrix.filter();
    assert!(matrix.rows.is_empty());
    assert!(matrix.reveal(&pick));
    assert_eq!(matrix.selected, Some((0, 1)));
    assert_eq!(matrix.scroll_to, Some((0, 1)));
    let mut reopened = Matrix::new(session(data.request.clone()));
    assert!(!reopened.reveal(&pick));
    assert!(reopened.selected.is_none());
}

#[test]
fn g23_virtualized_matrix_shows_sources_and_missing_status_at_two_widths() {
    assert_eq!(visible(1200., 200., 50., 50000), 24..28);
    let dir = tempfile::tempdir().unwrap();
    let mut data = session(GentleEngine::synthetic_junction_comparison(dir.path()));
    let report = Arc::get_mut(&mut Arc::get_mut(&mut data).unwrap().report).unwrap();
    report.rows[0].cells[0] = missing(Status::NoGroupSupportRow);
    let mut matrix = Matrix::new(data);
    for width in [680., 1280.] {
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(width, 600.),
            )),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| {
                matrix.show(ui);
            },
        );
        let mut texts = vec![];
        for shape in &crate::egui_compat::end_test_pass(&ctx).shapes {
            crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
        }
        for word in ["Reports", "Libraries", "NA / group", "All records"] {
            assert!(texts.iter().any(|t| t.contains(word)), "{word}: {texts:?}");
        }
    }
}
