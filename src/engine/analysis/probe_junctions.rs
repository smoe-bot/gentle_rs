//! G19 joins audited exon edges to verified J1 skips, never to inferred isoform abundance.

use super::{EngineError, GentleEngine, HeatmapFormat, ProbeGeometry};
use crate::engine::{
    ObservedSpliceJunctionAssessment, PROBE_JUNCTION_SCHEMA, ProbeJunctionEvidence,
    ProbeJunctionReport, ProbeJunctionRow, ProbeJunctionStatus as Status,
};
use gentle_protocol::gene_expression_map::{GeneExpressionMapReport, GeneExpressionMapRequest};
use std::collections::BTreeMap;

#[path = "probe_junctions_display.rs"]
mod display;
#[cfg(test)]
#[path = "probe_junctions_tests.rs"]
mod tests;

pub(super) fn bound_gene(source: &crate::engine::ObservedJunctionSourceAssessment, gene: &str) -> bool {
    source.gene_id.as_deref() == Some(gene)
        && source.reason == "bound_gene_models"
        && source.relation != "not_assessable"
}

fn evidence_for(obs: &ObservedSpliceJunctionAssessment, gene: &str) -> ProbeJunctionEvidence {
    ProbeJunctionEvidence {
        orientation: obs.orientation,
        source_relations: obs
            .sources
            .iter()
            .filter(|s| bound_gene(s, gene))
            .map(|s| (s.source_id.clone(), s.relation.clone()))
            .collect(),
        support: obs.support.clone(),
        grouped_support: obs.grouped_support.clone(),
        recurrence: obs.recurrence.clone(),
    }
}

fn compare(
    map: &GeneExpressionMapReport,
    observations: &[ObservedSpliceJunctionAssessment],
) -> (
    Vec<ProbeJunctionRow>,
    BTreeMap<String, ProbeJunctionEvidence>,
) {
    let mut at = BTreeMap::new();
    let mut comparable = false;
    for obs in observations.iter().filter(|o| o.contig == map.chromosome) {
        let eligible = obs.sources.iter().any(|s| bound_gene(s, &map.gene_id));
        comparable |= eligible;
        at.insert(obs.skipped_interval, (obs, eligible));
    }
    let mut evidence = BTreeMap::new();
    let mut rows = Vec::new();
    for (id, location) in GentleEngine::probe_transcript_locations(map) {
        let mut row = ProbeJunctionRow {
            feature_id: id.into(),
            exon_edges_1based: None,
            skipped_interval_0based: None,
            status: Status::NotAssessable,
            reason: "unresolved_or_conflicting_placement".into(),
            junction_id: None,
        };
        match location {
            None => (),
            Some(ProbeGeometry::Interval(..)) => {
                row.status = Status::NotJunction;
                row.reason = "interval_probe".into();
            }
            Some(ProbeGeometry::Junction(a, b)) => {
                // Both positions are local 1-based EXON bases. Order in the
                // supplementary file is not a strand or a donor designation.
                let genomic = |p: usize| {
                    if map.anchor_strand == '-' {
                        map.anchor_1based[1] - (p - 1)
                    } else {
                        map.anchor_1based[0] + (p - 1)
                    }
                };
                let (x, y) = (genomic(a), genomic(b));
                let (lo, hi) = (x.min(y), x.max(y));
                row.exon_edges_1based = Some([lo, hi]);
                if hi - lo < 2 {
                    row.reason = "no_intervening_bases".into();
                } else {
                    let skip = (lo, hi - 1);
                    row.skipped_interval_0based = Some([skip.0, skip.1]);
                    match at.get(&skip).copied() {
                        Some((_, false)) => row.reason = "j1_gene_not_bound_at_skip".into(),
                        Some((obs, true)) if obs.records.is_empty() => {
                            row.reason = "j1_no_record_support".into()
                        }
                        Some((obs, true)) => {
                            row.status = Status::Exact;
                            row.reason = "same_reference_contig_gene_and_skip".into();
                            row.junction_id = Some(obs.junction_id.clone());
                            evidence
                                .entry(obs.junction_id.clone())
                                .or_insert_with(|| evidence_for(obs, &map.gene_id));
                        }
                        None if comparable => {
                            row.status = Status::NotObservedInReport;
                            row.reason = "no_exact_skip_in_saved_j1".into();
                        }
                        None => row.reason = "no_comparable_j1_gene_on_contig".into(),
                    }
                }
            }
        }
        rows.push(row);
    }
    (rows, evidence)
}

impl GentleEngine {
    /// Compare one G17 matrix to one completed local J1 bundle. No implicit file discovery.
    pub fn inspect_probe_junctions(
        &self,
        seq_id: &str,
        request: &GeneExpressionMapRequest,
        junction_report: &str,
        reference_fasta: &str,
    ) -> Result<ProbeJunctionReport, EngineError> {
        let matrix = self.inspect_probe_transcript_matrix(
            seq_id,
            &GeneExpressionMapRequest {
                format: HeatmapFormat::Json,
                ..request.clone()
            },
        )?;
        Self::probe_junctions_from_matrix(
            matrix,
            junction_report,
            reference_fasta,
            request.format,
            |_, _, _| (),
        )
        .map(|(report, ())| report)
    }

    /// Reuse an already checked, uncropped G17 matrix, including live heatmap
    /// snapshots whose original array report paths may no longer exist.
    pub(crate) fn probe_junctions_from_matrix<T>(
        matrix: gentle_protocol::probe_transcripts::ProbeTranscriptMatrixReport,
        junction_report: &str,
        reference_fasta: &str,
        format: HeatmapFormat,
        project: impl FnOnce(
            &GeneExpressionMapReport,
            &[ObservedSpliceJunctionAssessment],
            &[ProbeJunctionRow],
        ) -> T,
    ) -> Result<(ProbeJunctionReport, T), EngineError> {
        let verified =
            Self::verified_probe_evidence(junction_report, reference_fasta, &matrix.source)?;
        let (rows, evidence) = compare(&matrix.source, &verified.data.junctions);
        // A map needs eligible skips even when no probe row references them.
        // Consume the same verified snapshot, without extending G19 wire data.
        let projection = project(&matrix.source, &verified.data.junctions, &rows);
        let mut report = ProbeJunctionReport {
            schema: PROBE_JUNCTION_SCHEMA.into(),
            matrix,
            junction_report: verified.binding,
            assessment_sha256: verified.assessment_sha256,
            reference_fasta_sha256: verified.fasta_sha256,
            source_counts: verified.counts,
            libraries: verified.data.libraries,
            recurrence_policy: verified.recurrence_policy,
            rows,
            evidence,
            limitations: vec![
                "Exact means physical skip, not probe specificity, transcript expression or strand confirmation.".into(),
                "Saved J1 record partitions are not array sample assignments. Never add repeated junction IDs across probes or columns.".into(),
                "Not observed is scoped to this report only; missing support is not a measured zero.".into(),
            ],
            tsv: None,
            svg: None,
        };
        match format {
            HeatmapFormat::Json => (),
            HeatmapFormat::Tsv => report.tsv = Some(display::tsv(&report)?),
            HeatmapFormat::Svg => report.svg = Some(display::svg(&report)?),
        }
        Ok((report, projection))
    }

    #[cfg(feature = "desktop-gui")]
    pub(crate) fn splice_events(
        map: &GeneExpressionMapReport,
        observations: &[ObservedSpliceJunctionAssessment],
        rows: &[ProbeJunctionRow],
    ) -> Vec<crate::engine::gene_probe_navigation::splice::SpliceEvent> {
        use crate::engine::gene_probe_navigation::splice::SpliceEvent;
        let mut matched = BTreeMap::<&str, Vec<usize>>::new();
        for (i, row) in rows.iter().enumerate() {
            if let Some(id) = row.junction_id.as_deref() {
                matched.entry(id).or_default().push(i);
            }
        }
        let [first, last] = map.anchor_1based;
        let mut events = Vec::new();
        for obs in observations {
            let (lo, end) = obs.skipped_interval;
            // [lo,end) corresponds to exon bases lo and end+1, 1-based.
            // A partial *loaded* locus cannot establish both endpoints.
            if lo < first
                || end >= last
                || lo >= end
                || obs.contig != map.chromosome
                || obs.records.is_empty()
                || !obs.sources.iter().any(|s| bound_gene(s, &map.gene_id))
            {
                continue;
            }
            let hi = end + 1;
            let local = if map.anchor_strand == '-' {
                [last - hi, last - lo]
            } else {
                [lo - first, hi - first]
            };
            let probes = matched
                .remove(obs.junction_id.as_str())
                .unwrap_or_default()
                .into_iter()
                .map(|i| (i, rows[i].feature_id.clone()))
                .collect();
            events.push(SpliceEvent {
                id: obs.junction_id.clone(),
                genomic: [lo, hi],
                local,
                probes,
                evidence: evidence_for(obs, &map.gene_id),
            });
        }
        events.sort_by_key(|e| e.local);
        events
    }
}
