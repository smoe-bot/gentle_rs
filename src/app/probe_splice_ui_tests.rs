//! G21 reuses G19's local J1 bundle. Vary only the synthetic coordinate supplement
//! to make the same physical skip observable with and without matching probes.
use super::*;
use crate::engine::gene_probe_navigation::splice;
use crate::render_export::{export_expression_svg, export_splice_svg};

fn without_exact_probe() -> (Fixture, RnaFiles) {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, report, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    let path = &req.probe_audit.coordinates_path;
    let input = fs::read_to_string(path).unwrap();
    let shifted = input
        .lines()
        .find_map(|line| line.strip_prefix("shifted\t"))
        .unwrap();
    let mut output = String::new();
    for line in input.lines() {
        let id = line.split('\t').next().unwrap();
        if matches!(id, "exact" | "repeat") {
            output.push_str(&format!("{id}\t{shifted}\n"));
        } else {
            output.push_str(line);
            output.push('\n');
        }
    }
    fs::write(path, output).unwrap();
    (
        Fixture::open(dir, engine, req, Default::default(), "forward", "interval"),
        RnaFiles { report, fasta },
    )
}

fn assessment(files: &RnaFiles) -> crate::engine::ObservedSpliceJunctionAssessment {
    let path = PathBuf::from(&files.report)
        .parent()
        .unwrap()
        .join("artifacts/assessment.json");
    let mut data: crate::engine::ObservedJunctionAssessmentData =
        serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
    data.junctions.remove(0)
}

#[test]
fn g21_both_strands_share_one_skip_not_one_per_probe_or_contrast() {
    for seq in ["forward", "reverse"] {
        let (mut f, files) = fixture(seq);
        let obs = assessment(&files);
        let rna = attach(&mut f, &files);
        let data = f.data();
        let [first, last] = data.report.source.anchor_1based;
        let (lo, end) = obs.skipped_interval;
        let events = &rna.track.events;
        assert_eq!(events.len(), 1);
        let e = &events[0];
        assert_eq!(e.id, obs.junction_id);
        assert_eq!(e.evidence.support, obs.support);
        assert_eq!(e.genomic, [lo, end + 1]);
        assert_eq!(
            e.local,
            if seq == "forward" {
                [lo - first, end + 1 - first]
            } else {
                [last - end - 1, last - lo]
            }
        );
        assert_eq!(
            e.probes,
            [
                (row(&data, "exact"), "exact".to_string()),
                (row(&data, "repeat"), "repeat".to_string())
            ]
        );
        let len = last - first + 1;
        let arcs = splice::layout(events, 0, len, 723.);
        let mut matched = 0;
        for band in data.tracks.layout(0, len, 723.) {
            for glyph in band.glyphs {
                let id = &data.tracks.lanes[band.lane].marks[glyph.mark].feature_id;
                if matches!(id.as_str(), "exact" | "repeat") {
                    // Probe order may differ, but both positions must coincide exactly.
                    let mut edges = glyph.edges;
                    if edges[0] > edges[1] {
                        edges.reverse();
                    }
                    assert_eq!(edges, arcs[0][0].edges);
                    matched += 1;
                }
            }
        }
        assert_eq!(matched, 2 * data.tracks.lanes.len());
    }
}

#[test]
fn g21_unprobed_skip_keeps_j1_support_without_creating_a_matrix_row_or_g19_hit() {
    let (mut f, files) = without_exact_probe();
    let data = f.data();
    let expected = f
        .engine
        .read()
        .unwrap()
        .inspect_probe_junctions("forward", &f.req, &files.report, &files.fasta)
        .unwrap();
    assert!(expected.evidence.is_empty());
    let rna = attach(&mut f, &files);
    assert_eq!(rna.track.events.len(), 1);
    let event = &rna.track.events[0];
    assert!(event.probes.is_empty());
    assert_eq!(event.evidence.support, assessment(&files).support);
    assert_eq!(expected.matrix, data.report);
    let engine = f.engine.read().unwrap();
    let svg = export_splice_svg(
        &engine,
        &data.tracks,
        2.,
        0,
        engine.state().sequences["forward"].len(),
        &rna.track,
        false,
    )
    .unwrap();
    assert!(svg.contains("data-probes=\"0\"") && svg.contains("No exact probe in this matrix"));
    drop(engine);
    f.view.select_splice(&Arc::downgrade(&rna.track), Some(0));
    let view = f.view.transcripts.as_ref().unwrap();
    assert!(view.selected.is_none());
    assert_eq!(view.splice_detail, Some(0));
    let labels = f.draw(1280., 1000.);
    assert!(
        labels
            .iter()
            .any(|t| t.contains("No exact probe in this matrix")),
        "{labels:?}"
    );
}

#[test]
fn g21_unrelated_unassessed_unsupported_and_partial_locus_rows_are_skipped() {
    let (f, files) = fixture("forward");
    let data = f.data();
    let source = &data.report.source;
    let obs = assessment(&files);
    let [first, last] = source.anchor_1based;
    for case in [
        "other gene",
        "contig",
        "unassessed",
        "empty",
        "left",
        "right",
    ] {
        let mut bad = obs.clone();
        match case {
            "other gene" => bad
                .sources
                .iter_mut()
                .for_each(|s| s.gene_id = Some("other".into())),
            "contig" => bad.contig.push_str("_other"),
            "unassessed" => bad
                .sources
                .iter_mut()
                .for_each(|s| s.relation = "not_assessable".into()),
            "empty" => bad.records.clear(),
            "left" => bad.skipped_interval.0 = first - 1,
            "right" => bad.skipped_interval.1 = last,
            _ => unreachable!(),
        }
        assert!(
            GentleEngine::splice_events(source, &[bad], &[]).is_empty(),
            "{case}"
        );
    }
    let mut boundary = obs;
    boundary.skipped_interval = (first, last - 1);
    let projected = GentleEngine::splice_events(source, &[boundary], &[]);
    assert_eq!(projected[0].local, [0, last - first]);
}

#[test]
fn g21_cropped_view_shows_only_real_edge_centres_and_never_extends_an_arc() {
    let (mut f, files) = fixture("forward");
    let rna = attach(&mut f, &files);
    let events = &rna.track.events;
    let [a, b] = events[0].local;
    let full = splice::layout(events, a, b - a + 1, (b - a + 1) as f32 * 10.);
    let points = full[0][0].arc().unwrap();
    assert_eq!(points[0], [5., 0.]);
    assert_eq!(points[32], [(b - a) as f32 * 10. + 5., 0.]);
    for (base, expected) in [(a, [Some(50.), None]), (b, [None, Some(50.)])] {
        let one = splice::layout(events, base, 1, 100.);
        assert_eq!(one[0][0].edges, expected);
        assert!(one[0][0].arc().is_none());
    }
    assert!(splice::layout(events, a + 1, b - a - 1, 300.).is_empty());
    assert!(splice::layout(events, a, 0, 100.).is_empty());
    assert!(splice::layout(events, a, 100, f32::NAN).is_empty());
}

#[test]
fn g21_packed_arcs_reserve_independent_labels_and_separate_certainty_from_width() {
    let (f, files) = fixture("forward");
    let obs = assessment(&files);
    let data = f.data();
    let marks = ["first", "second", "third"].map(|id| {
        let mut mark = obs.clone();
        mark.junction_id = id.to_string();
        mark
    });
    let mut events = GentleEngine::splice_events(&data.report.source, &marks, &[]);
    // Exercise the layout independently of J1 intake with three artificial marks.
    events[0].local = [0, 20];
    events[1].local = [2, 18];
    events[2].local = [80, 99];
    events[0].evidence.support = Default::default();
    events[0].evidence.support.possible_only.mixed = 1;
    events[1].evidence.support.definite.insufficient_only = 256;
    assert_eq!(events[0].color(), splice::POSSIBLE);
    assert_eq!(events[1].color(), splice::DEFINITE);
    assert_eq!(events[0].stroke(false), events[1].stroke(false));
    assert!(events[0].stroke(true) < events[1].stroke(true));
    assert_eq!(events[1].stroke(true), 6.);
    let rows = splice::layout(&events, 0, 100, 1000.);
    assert_eq!(rows.len(), 2);
    assert_eq!(rows.iter().flatten().count(), 3);
    for row in rows {
        for pair in row.windows(2) {
            assert!(pair[0].bounds[1] < pair[1].bounds[0]);
        }
    }
}

#[test]
fn g21_arc_return_keeps_all_matches_and_highlights_the_chosen_probe_after_filters() {
    let (mut f, files) = fixture("forward");
    let rna = attach(&mut f, &files);
    let session = Arc::downgrade(&rna.track);
    let view = f.view.transcripts.as_mut().unwrap();
    view.search = "outside".into();
    view.filter();
    f.view.select_splice(&session, Some(0));
    let view = f.view.transcripts.as_mut().unwrap();
    assert_eq!(view.splice_detail, Some(0));
    assert_eq!(view.search, "outside");
    assert!(view.selected.is_none());
    let (i, id) = &rna.track.events[0].probes[1];
    view.reveal_probe(*i);
    assert_eq!(id, "repeat");
    assert!(view.visible.contains(i));
    assert!(matches!(view.selected,Some((r,Column::Rna)) if r==*i));
    assert!(view.splice_detail.is_none());
    view.clear_rna();
    attach(&mut f, &files);
    f.view.select_splice(&session, Some(0));
    assert!(f.view.status.contains("no longer active"));
    assert!(f.view.transcripts.as_ref().unwrap().splice_detail.is_none());
}

#[test]
fn g21_show_whole_locus_keeps_selection_project_and_journal_unchanged() {
    let (mut f, files) = fixture("forward");
    let rna = attach(&mut f, &files);
    let data = f.data();
    let engine = f.engine.read().unwrap();
    let before = serde_json::to_value(engine.state()).unwrap();
    let journal = engine.journal_len();
    let target = rna.track.focus(&engine, &data.tracks).unwrap();
    let dna = engine.state().sequences["forward"].clone();
    drop(engine);
    let mut area =
        crate::main_area_dna::MainAreaDna::new(dna, Some("forward".into()), Some(f.engine.clone()));
    area.set_selection_range_0based(1, 3).unwrap();
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((1, 3)));
    let engine = f.engine.read().unwrap();
    assert_eq!(before, serde_json::to_value(engine.state()).unwrap());
    assert_eq!(journal, engine.journal_len());
    let pending_export = rna.export_snapshot();
    drop(rna);
    f.view.transcripts.as_mut().unwrap().clear_rna();
    assert!(!target.matches_loaded_sequence(&engine));
    drop(pending_export);
}

#[test]
fn g21_map_svg_distinguishes_uniform_weighted_and_cropped_views_without_changing_g15() {
    let (mut f, files) = fixture("reverse");
    let data = f.data();
    let rna = attach(&mut f, &files);
    let engine = f.engine.read().unwrap();
    let len = engine.state().sequences["reverse"].len();
    let svg = |start, span, weighted| {
        export_splice_svg(&engine, &data.tracks, 2., start, span, &rna.track, weighted).unwrap()
    };
    let full = svg(0, len, false);
    assert_eq!(full, svg(0, len, false));
    assert!(full.contains("expression-probe") && full.contains("Width: uniform"));
    assert!(full.contains(&rna.track.binding.report_content_sha256));
    assert!(full.contains(&rna.track.fasta_sha256));
    assert!(full.contains("data-probes=\"2\""));
    assert_eq!(full.matches("data-gentle-role=\"rna-junction\"").count(), 1);
    assert!(full.contains("<polyline"));
    assert!(svg(0, len, true).contains(splice::WIDTH_KEY));
    let crop = svg(rna.track.events[0].local[0], 1, false);
    assert!(crop.contains("rna-junction"));
    assert!(
        !crop
            .rsplit_once("rna-splice-track")
            .unwrap()
            .1
            .contains("<polyline")
    );
    let plain = export_expression_svg(&engine, &data.tracks, 2., 0, len).unwrap();
    assert!(!plain.contains("rna-splice-track"));
}

#[test]
fn g21_changed_reference_bundle_or_target_blocks_splice_export() {
    let (mut f, files) = fixture("forward");
    let data = f.data();
    let rna = attach(&mut f, &files);
    let recheck = || GentleEngine::recheck_splice_sources(&data.tracks, &rna.track);
    recheck().unwrap();
    // The local DNA still matches: only the full reference digest changes.
    let original = fs::read_to_string(&files.fasta).unwrap();
    fs::write(&files.fasta, format!(">extra_contig\nACGT\n{original}")).unwrap();
    assert!(
        recheck()
            .unwrap_err()
            .message
            .contains("probe_junctions_reference_binding_mismatch")
    );
    fs::write(&files.fasta, original).unwrap();
    let report = PathBuf::from(&files.report);
    for path in [
        report.clone(),
        report.parent().unwrap().join("artifacts/assessment.json"),
    ] {
        let original = fs::read(&path).unwrap();
        fs::write(&path, "invalid").unwrap();
        assert!(recheck().is_err());
        fs::write(path, original).unwrap();
    }
    recheck().unwrap();
    let mut engine = f.engine.write().unwrap();
    engine
        .state_mut()
        .sequences
        .get_mut("forward")
        .unwrap()
        .features_mut()
        .clear();
    assert!(rna.track.focus(&engine, &data.tracks).is_err());
    assert!(export_splice_svg(&engine, &data.tracks, 2., 0, 10, &rna.track, false).is_err());
}
