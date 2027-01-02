//! G22: compare the recorded support for physical splice junctions, without pooling samples.
use super::*;
use gentle_protocol::gene_set_heatmap::{HeatmapFormat, HeatmapInput};

pub const JUNCTION_COMPARISON_SCHEMA: &str = "gentle.junction_comparison.v1";

/// Only these explicit local paths are inputs. Do not follow saved source paths.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct JunctionComparisonRequest {
    pub gene_id: String,
    pub assembly: String,
    pub reference_fasta: String,
    pub reports: Vec<HeatmapInput>,
    #[serde(default)]
    pub format: HeatmapFormat,
}

/// Report provenance is independent of the user-supplied label.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonSource {
    pub label: String,
    pub binding: ObservedSpliceJunctionResultBinding,
    pub assessment_sha256: String,
    pub s1_report_sha256: String,
    pub sample_manifest_sha256: Option<String>,
    pub source_counts: ObservedJunctionAssessmentCounts,
    pub recurrence_policy: Option<ObservedRecurrencePolicy>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JunctionComparisonUnit {
    Report,
    Library,
    CdnaPrep,
    BiologicalSample,
}

/// A group ID is local to one source and dimension, not a cross-report identity.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonColumn {
    pub source_index: usize,
    pub unit: JunctionComparisonUnit,
    pub id: Option<String>,
    pub library_denominator: Option<ObservedLibraryDenominator>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JunctionComparisonStatus {
    Recorded,
    NoGroupSupportRow,
    NotObservedInReport,
    NotAssessable,
}

/// Only observed cells carry counts. A zero in a recorded partition is meaningful.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonCell {
    pub status: JunctionComparisonStatus,
    pub orientation: Option<char>,
    pub counts: Option<JunctionComparisonCounts>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonCounts {
    pub definite_records: usize,
    pub possible_only_records: usize,
    pub flanks: ObservedJunctionSupportCounts,
}

/// Ascending genomic coordinates, never inferred donor/acceptor order.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonRow {
    pub junction_id: String,
    pub contig: String,
    pub skipped_interval_0based: [usize; 2],
    pub exon_edges_1based: [usize; 2],
    pub cells: Vec<JunctionComparisonCell>,
}

/// Each row follows the same report-major column order, including missing cells.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct JunctionComparisonReport {
    pub schema: String,
    pub gene_id: String,
    pub assembly: String,
    pub reference_fasta_sha256: String,
    pub sources: Vec<JunctionComparisonSource>,
    pub columns: Vec<JunctionComparisonColumn>,
    pub rows: Vec<JunctionComparisonRow>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}
