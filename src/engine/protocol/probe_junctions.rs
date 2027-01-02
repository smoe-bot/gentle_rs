//! G19: physical junction observations beside, not inferred from, array measurements.
use super::*;

pub const PROBE_JUNCTION_SCHEMA: &str = "gentle.probe_junctions.v1";

/// Only an exact physical match can reference a support partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeJunctionStatus {
    Exact,
    NotObservedInReport,
    NotAssessable,
    NotJunction,
}

/// One row per G17 probe. Edges are genomic and sorted, not donor/acceptor order.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ProbeJunctionRow {
    pub feature_id: String,
    pub exon_edges_1based: Option<[usize; 2]>,
    pub skipped_interval_0based: Option<[usize; 2]>,
    pub status: ProbeJunctionStatus,
    pub reason: String,
    pub junction_id: Option<String>,
}

/// Copied once per distinct matched J1 ID, even when several probes share the skip.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ProbeJunctionEvidence {
    pub orientation: Option<char>,
    /// J1's relation to each bound annotation, not its match to the probe.
    pub source_relations: std::collections::BTreeMap<String, String>,
    pub support: ObservedJunctionSupportCounts,
    pub grouped_support: Vec<ObservedGroupedJunctionSupport>,
    pub recurrence: Option<ObservedJunctionRecurrence>,
}

impl ProbeJunctionEvidence {
    /// Definite and possible-only J1 records across the four disjoint flank
    /// classes. Never sum groups, probes or array contrasts.
    pub fn record_counts(&self) -> (usize, usize) {
        self.support.record_counts()
    }
}

impl ObservedJunctionSupportCounts {
    /// Total the disjoint flank classes within each certainty, not between groups.
    pub fn record_counts(&self) -> (usize, usize) {
        let total = |c: &ObservedQualifiedCounts| {
            c.qualified_only + c.insufficient_only + c.unassessed_only + c.mixed
        };
        (
            total(&self.definite),
            total(&self.possible_only),
        )
    }
}

/// Measurements and models remain in the intact G17 matrix, keyed by feature ID.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ProbeJunctionReport {
    pub schema: String,
    pub matrix: gentle_protocol::probe_transcripts::ProbeTranscriptMatrixReport,
    pub junction_report: ObservedSpliceJunctionResultBinding,
    pub assessment_sha256: String,
    pub reference_fasta_sha256: String,
    pub libraries: Vec<ObservedLibraryDenominator>,
    pub recurrence_policy: Option<ObservedRecurrencePolicy>,
    pub source_counts: ObservedJunctionAssessmentCounts,
    pub rows: Vec<ProbeJunctionRow>,
    pub evidence: std::collections::BTreeMap<String, ProbeJunctionEvidence>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}
