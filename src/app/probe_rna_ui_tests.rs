//! G20 uses G19's local synthetic J1 bundle and the same desktop entry point as G18.
use super::*;

#[path = "probe_splice_ui_tests.rs"]
mod splice_tests;

fn fixture(seq: &str) -> (Fixture, RnaFiles) {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, report, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    (
        Fixture::open(dir, engine, req, Default::default(), seq, "exact"),
        RnaFiles { report, fasta },
    )
}

fn attach(f: &mut Fixture, files: &RnaFiles) -> Arc<RnaView> {
    f.view.start_rna(&f.engine, files.clone());
    finish_worker(&mut f.view);
    let rna = &f.view.transcripts.as_ref().unwrap().rna;
    assert!(rna.is_some(), "{}", f.view.status);
    rna.clone().unwrap()
}

fn row(data: &MatrixData, id: &str) -> usize {
    data.report
        .rows
        .iter()
        .position(|p| p.feature_id == id)
        .unwrap()
}

#[test]
fn g20_heatmap_and_map_share_g19_counts_without_reopening_array_files_or_mutating_the_project() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let snapshot = |f: &Fixture| {
        let engine = f.engine.read().unwrap();
        (
            serde_json::to_value(engine.state()).unwrap(),
            engine.mutation_revision(),
            engine.journal_len(),
        )
    };
    let before = snapshot(&f);
    let expected = f
        .engine
        .read()
        .unwrap()
        .inspect_probe_junctions("forward", &f.req, &files.report, &files.fasta)
        .unwrap();
    assert_eq!(expected.matrix, data.report);
    let (d, p) = expected.evidence.values().next().unwrap().record_counts();
    assert!(d + p > 0);
    for input in f.req.reports.as_ref().unwrap() {
        fs::remove_file(&input.path).unwrap();
    }
    let from_heatmap = attach(&mut f, &files);
    assert!(Arc::ptr_eq(&data, &f.data()));
    f.view
        .compare_track_transcripts(&f.engine, data.tracks.clone(), 4.5);
    finish_worker(&mut f.view);
    assert!(f.view.transcripts.as_ref().unwrap().rna.is_none());
    let from_map = attach(&mut f, &files);
    assert_eq!(f.data().report.source.scale_max, 4.5);
    for rna in [from_heatmap, from_map] {
        for id in ["exact", "repeat"] {
            assert_eq!(rna.badge(row(&data, id)).2, format!("D {d}   P {p}"));
        }
    }
    assert_eq!(before, snapshot(&f));
}

#[test]
fn g20_filters_distinguish_unobserved_unassessable_and_interval_without_changing_models() {
    let (mut f, files) = fixture("forward");
    attach(&mut f, &files);
    let data = f.data();
    let v = f.view.transcripts.as_mut().unwrap();
    for (filter, id) in [
        (RnaFilter::NotObserved, "shifted"),
        (RnaFilter::NotAssessable, "outside"),
        (RnaFilter::Interval, "interval"),
    ] {
        v.rna_filter = filter;
        v.filter();
        assert_eq!(v.visible, [row(&data, id)]);
    }
    v.select(row(&data, "interval"), Column::Rna);
    v.search = "SHIFT".into();
    v.filter();
    assert!(v.selected.is_none() && v.visible.is_empty());
    v.rna_filter = RnaFilter::NotObserved;
    v.filter();
    assert_eq!(v.visible, [row(&data, "shifted")]);
    v.distinguishing = true;
    v.filter();
    assert!(v.visible.is_empty());
    v.distinguishing = false;
    v.filter();
    v.select(row(&data, "shifted"), Column::Rna);
    v.clear_rna();
    assert_eq!(v.rna_filter, RnaFilter::All);
    assert!(v.rna.is_none() && v.selected.is_none());
    assert_eq!(v.visible, [row(&data, "shifted")]);
    assert!(Arc::ptr_eq(&v.data, &data));
}

#[test]
fn g20_rna_selection_preserves_both_local_edges_and_the_exact_array_measurement() {
    let (mut f, files) = fixture("reverse");
    attach(&mut f, &files);
    let data = f.data();
    let i = row(&data, "exact");
    let v = f.view.transcripts.as_mut().unwrap();
    assert!(v.select(i, Column::Rna).is_none());
    assert!(matches!(v.selected, Some((r, Column::Rna)) if r == i));
    let Some(ProbeGeometry::Junction(a, b)) = data.geometry(i) else {
        panic!()
    };
    assert_ne!(a, b);
    for (second, base) in [(false, a), (true, b)] {
        let Output::ProbeFocus(target) = data.navigate(&f.engine, i, second).unwrap() else {
            panic!()
        };
        assert_eq!(target.seq_id, "reverse");
        assert_eq!((target.start, target.end_exclusive), (base - 1, base));
    }
    assert!(matches!(v.select(i, Column::Lane(0)), Some(Action::Measurement(r, 0)) if r == i));
    f.view.follow_measurement(i, 0);
    assert!(f.view.transcripts.is_none());
    let texts = f.draw(1100., 720.);
    assert!(texts.iter().any(|t| t == "foreign_gene / A"), "{texts:?}");
    assert!(texts.iter().any(|t| t.contains("exact |")), "{texts:?}");
}

#[test]
fn g20_full_exports_equal_g19_even_when_no_rows_visible_and_never_clobber() {
    let (mut f, files) = fixture("forward");
    let rna = attach(&mut f, &files);
    let data = f.data();
    let v = f.view.transcripts.as_mut().unwrap();
    v.search = "no such probe".into();
    v.filter();
    assert!(v.visible.is_empty());
    for format in [HeatmapFormat::Json, HeatmapFormat::Tsv, HeatmapFormat::Svg] {
        f.req.format = format;
        let expected = f
            .engine
            .read()
            .unwrap()
            .inspect_probe_junctions("forward", &f.req, &files.report, &files.fasta)
            .unwrap();
        let path = f.dir.path().join(format!("RNA export {format:?}"));
        f.queue(
            rna.export_snapshot()
                .stage(&f.engine, &data, format, path.clone()),
        );
        assert!(!path.exists());
        finish_worker(&mut f.view);
        let saved = fs::read_to_string(&path).unwrap();
        match format {
            HeatmapFormat::Json => {
                assert_eq!(saved, serde_json::to_string_pretty(&expected).unwrap())
            }
            HeatmapFormat::Tsv => assert_eq!(saved, expected.tsv.unwrap()),
            HeatmapFormat::Svg => assert_eq!(saved, expected.svg.unwrap()),
        }
        f.queue(
            rna.export_snapshot()
                .stage(&f.engine, &data, format, path.clone()),
        );
        finish_worker(&mut f.view);
        assert!(f.view.status.contains("already exists"));
        assert_eq!(saved, fs::read_to_string(path).unwrap());
    }
}

#[test]
fn g20_source_changes_block_comparison_and_exports_instead_of_falling_back_to_g17() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let rna = attach(&mut f, &files);
    let dest = f.dir.path().join("blocked.svg");
    for path in [
        PathBuf::from(&files.report),
        PathBuf::from(&files.fasta),
        PathBuf::from(&files.report)
            .parent()
            .unwrap()
            .join("artifacts/assessment.json"),
        PathBuf::from(&f.req.probe_audit.original_path),
        PathBuf::from(&f.req.probe_audit.coordinates_path),
    ] {
        let previous = fs::read(&path).unwrap();
        fs::write(&path, "changed").unwrap();
        assert!(files.clone().load(&f.engine, &data).is_err(), "{path:?}");
        assert!(
            rna.export_snapshot()
                .stage(&f.engine, &data, HeatmapFormat::Svg, dest.clone())
                .is_err(),
            "{path:?}"
        );
        fs::write(&path, previous).unwrap();
    }
    assert!(!dest.exists());
}

#[test]
fn g20_stop_waiting_discards_queued_comparison_and_unpublished_file() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let rna = Arc::new(files.load(&f.engine, &data).unwrap());
    f.queue(Ok(Output::Rna(rna.clone())));
    f.view.stop_transcript_work();
    assert!(f.view.pending.is_none() && f.view.transcripts.as_ref().unwrap().rna.is_none());
    f.view.attach_rna(rna.clone());
    let dest = f.dir.path().join("stopped.tsv");
    let staged = rna
        .export_snapshot()
        .stage(&f.engine, &data, HeatmapFormat::Tsv, dest.clone());
    assert!(matches!(&staged, Ok(Output::Staged(..))));
    f.queue(staged);
    f.view.stop_transcript_work();
    assert!(!dest.exists() && f.view.pending.is_none());
    assert!(f.view.transcripts.as_ref().unwrap().rna.is_some());
}

#[test]
fn g20_late_result_cannot_attach_to_a_reopened_matrix_with_identical_probes() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let stale = Arc::new(files.load(&f.engine, &data).unwrap());
    f.view
        .compare_track_transcripts(&f.engine, data.tracks.clone(), data.report.source.scale_max);
    finish_worker(&mut f.view);
    assert_eq!(f.data().report, data.report);
    assert!(
        stale
            .export_snapshot()
            .stage(
                &f.engine,
                &f.data(),
                HeatmapFormat::Json,
                f.dir.path().join("wrong.json")
            )
            .is_err()
    );
    f.queue(Ok(Output::Rna(stale)));
    finish_worker(&mut f.view);
    assert!(f.view.transcripts.as_ref().unwrap().rna.is_none());
    assert!(f.view.status.contains("Discarded"));
}

#[test]
fn g20_feature_edit_invalidates_pending_rna_and_old_exports() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let rna = attach(&mut f, &files);
    f.queue(Ok(Output::Rna(rna.clone())));
    let mut engine = f.engine.write().unwrap();
    engine
        .state_mut()
        .sequences
        .get_mut("forward")
        .unwrap()
        .features_mut()
        .clear();
    f.view
        .bind_project(engine.instance_id(), engine.execution_revision());
    drop(engine);
    assert!(f.view.pending.is_none() && f.view.transcripts.is_none());
    assert!(files.load(&f.engine, &data).is_err());
    assert!(
        rna.export_snapshot()
            .stage(
                &f.engine,
                &data,
                HeatmapFormat::Json,
                f.dir.path().join("stale.json")
            )
            .is_err()
    );
}

#[test]
fn g20_optional_rna_column_and_export_mode_are_visible_in_narrow_and_wide_grids() {
    let (mut f, files) = fixture("forward");
    let plain = f.draw(680., 640.);
    assert!(
        plain
            .iter()
            .any(|t| t.contains("Compare with RNA evidence"))
    );
    assert!(!plain.iter().any(|t| t == "RNA evidence"));
    attach(&mut f, &files);
    for width in [680., 1280.] {
        let labels = f.draw(width, 640.);
        for label in [
            "RNA evidence",
            "Clear RNA",
            "Export with RNA:",
            "D = definite",
        ] {
            assert!(
                labels.iter().any(|t| t.contains(label)),
                "{label}: {labels:?}"
            );
        }
    }
    let i = row(&f.data(), "exact");
    f.view.transcripts.as_mut().unwrap().select(i, Column::Rna);
    let ctx = egui::Context::default();
    // An egui Grid measures its columns invisibly on the first pass.
    f.draw_in(&ctx, 1280., 1000.);
    let labels = f.draw_in(&ctx, 1280., 1000.);
    for label in [
        "Edge 1:",
        "Edge 2:",
        "Qualified",
        "Insufficient",
        "Unassessed",
        "Mixed",
    ] {
        assert!(
            labels.iter().any(|t| t.contains(label)),
            "{label}: {labels:?}"
        );
    }
}
