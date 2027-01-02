//! Synthetic, temporary J1 bundles; no live data, project sequences or aligner.
use super::*;
use crate::engine::{
    Engine, ObservedGroupedJunctionSupport, ObservedJunctionAssessmentData, Operation,
};
use gentle_protocol::gene_set_heatmap::HeatmapInput;
use serde_json::json;
use std::{fs, path::Path};

impl GentleEngine {
    // Two distinct J1 reports deliberately reuse one S1 source. They are not replicates.
    pub(crate) fn synthetic_junction_comparison(dir: &Path) -> Request {
        let (source, mut j1) = Self::observed_junctions_test_fixture(dir);
        let mut reports = Vec::new();
        for (i, label) in ["B", "A"].into_iter().enumerate() {
            j1.output_dir = dir
                .join(format!("J1's output {label}"))
                .display()
                .to_string();
            j1.near_window_bp = 5 + i;
            let path = Path::new(&j1.output_dir).join("report.json");
            let result = source
                .assess_observed_splice_junctions(j1.clone(), &mut |_| true)
                .unwrap();
            assert_eq!(result.status, "completed");
            reports.push(HeatmapInput {
                label: label.into(),
                path: path.display().to_string(),
            });
        }
        Request {
            gene_id: "foreign_gene".into(),
            assembly: "invented_assembly".into(),
            reference_fasta: dir.join("synthetic reference.fa").display().to_string(),
            reports,
            format: HeatmapFormat::Json,
        }
    }
}

fn saved(request: &Request) -> ObservedSpliceJunctionAssessment {
    let file = Path::new(&request.reports[0].path)
        .parent()
        .unwrap()
        .join("artifacts/assessment.json");
    let mut data: ObservedJunctionAssessmentData =
        serde_json::from_slice(&fs::read(file).unwrap()).unwrap();
    data.junctions.remove(0)
}

#[test]
fn g22_operation_without_manifest_preserves_j1_and_the_empty_project() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_junction_comparison(dir.path());
    let original = saved(&request);
    let mut engine = GentleEngine::new();
    let before = json!(engine.state());
    let revision = engine.mutation_revision();
    let undo = engine.history_summary().undo_count;
    let report = engine
        .apply(Operation::InspectJunctionComparison {
            request: Box::new(request.clone()),
        })
        .unwrap()
        .junction_comparison
        .unwrap();
    assert_eq!(report.schema, JUNCTION_COMPARISON_SCHEMA);
    assert_eq!(report.columns.len(), 2);
    assert_eq!(report.rows.len(), 1);
    assert_eq!(report.sources[0].label, "B");
    assert_eq!(report.sources[1].label, "A");
    assert!(report.limitations.iter().any(|s| s.contains("share an S1")));
    assert_eq!(report.rows[0].junction_id, original.junction_id);
    for (i, column) in report.columns.iter().enumerate() {
        assert_eq!(column.unit, Unit::Report);
        assert_eq!(column.source_index, i);
        assert!(report.sources[i].sample_manifest_sha256.is_none());
        let cell = &report.rows[0].cells[i];
        assert_eq!(cell.status, Status::Recorded);
        assert_eq!(cell.counts.as_ref().unwrap().flanks, original.support);
    }
    assert_eq!(
        json!(report),
        json!(engine.inspect_junction_comparison(&request).unwrap())
    );
    assert_eq!(json!(engine.state()), before);
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, undo);
}

#[test]
fn g22_rejects_another_gene_assembly_or_reference_even_outside_the_skip() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_junction_comparison(dir.path());
    let engine = GentleEngine::new();
    request.reports.truncate(1);
    assert!(engine.inspect_junction_comparison(&request).is_ok());
    request.gene_id.push_str(".2");
    assert!(
        engine
            .inspect_junction_comparison(&request)
            .unwrap_err()
            .message
            .contains("gene ID")
    );
    request.gene_id = "foreign_gene".into();
    request.assembly.push_str(".2");
    assert!(
        engine
            .inspect_junction_comparison(&request)
            .unwrap_err()
            .message
            .contains("binding_mismatch")
    );
    request.assembly = "invented_assembly".into();
    let fasta = fs::read_to_string(&request.reference_fasta).unwrap();
    fs::write(&request.reference_fasta, format!(">extra\nACGT\n{fasta}")).unwrap();
    assert!(
        engine
            .inspect_junction_comparison(&request)
            .unwrap_err()
            .message
            .contains("binding_mismatch")
    );
}

#[test]
fn g22_tampering_in_a_second_report_aborts_the_whole_comparison() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_junction_comparison(dir.path());
    let root = Path::new(&request.reports[1].path).parent().unwrap();
    for target in [
        "artifacts/assessment.json",
        "artifacts/unavailable.tsv",
        "report.json",
    ] {
        let path = root.join(target);
        let original = fs::read(&path).unwrap();
        fs::write(&path, b"tampered").unwrap();
        let err = GentleEngine::new()
            .inspect_junction_comparison(&request)
            .unwrap_err();
        assert!(err.message.starts_with("A: "), "{err}");
        fs::write(path, original).unwrap();
    }
}

#[test]
fn g22_nearby_skips_are_distinct_and_unbound_sources_are_not_negatives() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_junction_comparison(dir.path());
    let j = saved(&request);
    let mut shifted = j.clone();
    shifted.skipped_interval.1 += 1;
    shifted.junction_id = "synthetic shifted key".into();
    let lengths = BTreeMap::from([(j.contig.clone(), 1000)]);
    let mut columns = Vec::new();
    let mut loci = Loci::new();
    // Model the join after J1 identity verification. Nothing is written back.
    let first = index_source(
        &request.gene_id,
        &lengths,
        vec![],
        vec![j.clone()],
        0,
        &mut columns,
        &mut loci,
    )
    .unwrap();
    let second = index_source(
        &request.gene_id,
        &lengths,
        vec![],
        vec![shifted.clone()],
        1,
        &mut columns,
        &mut loci,
    )
    .unwrap();
    let other = index_source(
        "different",
        &lengths,
        vec![],
        vec![j.clone()],
        2,
        &mut columns,
        &mut loci,
    )
    .unwrap();
    assert_eq!(loci.len(), 2);
    assert_eq!(
        first.cell(&j.junction_id, &j.contig, &columns[0]).status,
        Status::Recorded
    );
    let absent = second.cell(&j.junction_id, &j.contig, &columns[1]);
    assert_eq!(absent.status, Status::NotObservedInReport);
    assert!(absent.counts.is_none());
    for id in [&j.junction_id, &shifted.junction_id] {
        let unknown = other.cell(id, &j.contig, &columns[2]);
        assert_eq!(unknown.status, Status::NotAssessable);
        assert!(unknown.counts.is_none());
    }
}

#[test]
fn g22_rejects_unbound_or_inconsistent_groups_and_off_contig_edges() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_junction_comparison(dir.path());
    let mut j = saved(&request);
    let rejected = |row: &ObservedSpliceJunctionAssessment, len| {
        index_source(
            &request.gene_id,
            &BTreeMap::from([(row.contig.clone(), len)]),
            vec![],
            vec![row.clone()],
            0,
            &mut Vec::new(),
            &mut Loci::new(),
        )
        .is_err()
    };
    assert!(rejected(&j, j.skipped_interval.1));
    let mut group = ObservedGroupedJunctionSupport {
        dimension: "library".into(),
        id: "L".into(),
        counts: j.support.clone(),
    };
    j.grouped_support = vec![group.clone()];
    assert!(rejected(&j, 1000));
    let empty: ObservedLibraryDenominator = serde_json::from_value(json!({
        "library_id": "L", "total_records": 0, "gene_coherent_records": 0,
        "excluded_records": 0, "unassessed_records": 0, "context_coverage_complete": true
    }))
    .unwrap();
    let result = index_source(
        &request.gene_id,
        &BTreeMap::from([(j.contig.clone(), 1000)]),
        vec![empty],
        vec![j.clone()],
        0,
        &mut Vec::new(),
        &mut Loci::new(),
    );
    assert!(matches!(result, Err(e) if e.message.contains("library size")));
    group.dimension = "cdna_prep".into();
    j.grouped_support = vec![group.clone()];
    assert!(!rejected(&j, 1000));
    j.grouped_support.push(group.clone());
    assert!(rejected(&j, 1000));
    group.counts.definite.mixed += 1;
    j.grouped_support = vec![group];
    assert!(rejected(&j, 1000));
}

#[test]
fn g22_tsv_has_provenance_and_refuses_ambiguous_spreadsheet_labels() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_junction_comparison(dir.path());
    request.format = HeatmapFormat::Tsv;
    request.reports[0].label = "=a".into();
    let engine = GentleEngine::new();
    let r = engine.inspect_junction_comparison(&request).unwrap();
    let tsv = r.tsv.unwrap();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.as_bytes());
    let rows = reader.records().map(Result::unwrap).collect::<Vec<_>>();
    assert_eq!(rows.len(), 2);
    assert_eq!(&rows[0][8], "'=a");
    assert_eq!(&rows[0][9], "report");
    assert_eq!(&rows[0][11], "recorded");
    assert_eq!(&rows[0][27], r.reference_fasta_sha256.as_str());
    assert_eq!(
        &rows[0][28],
        r.sources[0].binding.report_content_sha256.as_str()
    );
    assert_eq!(&rows[0][29], r.sources[0].assessment_sha256.as_str());
    assert_eq!(&rows[0][30], r.sources[0].s1_report_sha256.as_str());
    request.reports[1].label = "'=a".into();
    assert!(
        engine
            .inspect_junction_comparison(&request)
            .unwrap_err()
            .message
            .contains("collide")
    );
}

#[test]
fn g22_svg_escapes_labels_and_keeps_each_missing_reason_distinct() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_junction_comparison(dir.path());
    request.reports[0].label = "B<&>".into();
    request.format = HeatmapFormat::Svg;
    let mut report = GentleEngine::new()
        .inspect_junction_comparison(&request)
        .unwrap();
    let svg = report.svg.take().unwrap();
    assert!(svg.contains("B&lt;&amp;&gt;"));
    assert!(svg.contains(&report.sources[0].binding.report_content_sha256));
    assert!(svg.contains("data-status=\"recorded\""));
    for (status, caption) in [
        (Status::NoGroupSupportRow, "NA: no group row"),
        (Status::NotObservedInReport, "Not observed"),
        (Status::NotAssessable, "NA: not assessable"),
    ] {
        report.rows[0].cells[0] = Cell {
            status,
            counts: None,
            orientation: None,
        };
        let svg = display::svg(&report).unwrap();
        assert!(svg.contains(caption));
    }
}
