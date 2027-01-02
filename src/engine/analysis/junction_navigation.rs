//! G23: bind one recorded G22 cell to a verified linear DNA window, not to an array.
use super::{
    GentleEngine, ProbeFocus, SequenceGenomeAnchorSummary as Anchor, expression,
    sha256_prefixed_bytes,
};
use crate::engine::{
    JunctionComparisonReport as Report, JunctionComparisonRequest as Request,
    JunctionComparisonUnit as Unit,
};
use std::sync::{Arc, RwLock, Weak};

/// Only the live inspector owns this identity. Background jobs may retain the
/// report bytes, never the session itself.
#[derive(Debug)]
pub(crate) struct JunctionSession {
    pub request: Request,
    pub report: Arc<Report>,
}

#[derive(Clone, Debug)]
pub(crate) struct JunctionPick {
    pub session: Weak<JunctionSession>,
    pub row: usize,
    pub column: usize,
}

/// Both coordinate pairs follow ascending genomic order, including for minus windows.
#[derive(Clone, Debug)]
pub(crate) struct JunctionLink {
    pub pick: JunctionPick,
    pub genomic: [usize; 2],
    pub local: [usize; 2],
    pub caption: String,
    pub definite: bool,
    project: (u64, u64),
    seq_id: String,
}

impl JunctionLink {
    pub fn current(&self, engine: &GentleEngine, seq_id: &str) -> bool {
        self.pick.session.strong_count() > 0
            && self.seq_id == seq_id
            && self.project == (engine.instance_id(), engine.structural_revision())
    }

    pub fn edges(&self, start: usize, span: usize, width: f32) -> [Option<f32>; 2] {
        self.local
            .map(|base| expression::edge_center(base, start, span, width))
    }
}

fn compatible(engine: &GentleEngine, report: &Report, row: usize, anchor: &Anchor) -> bool {
    let Some(event) = report.rows.get(row) else {
        return false;
    };
    let [lo, hi] = event.exon_edges_1based;
    anchor.anchor_verified == Some(true)
        && matches!(anchor.strand, Some('+' | '-'))
        && anchor.genome_id == report.assembly
        && anchor.chromosome == event.contig
        && anchor.start_1based > 0
        && anchor.start_1based <= lo
        && hi <= anchor.end_1based
        && engine
            .state()
            .sequences
            .get(&anchor.seq_id)
            .is_some_and(|dna| {
                !dna.is_circular()
                    && !dna.is_protein_sequence()
                    && dna.len() == anchor.end_1based - anchor.start_1based + 1
            })
}

impl GentleEngine {
    /// Metadata candidates only. The chosen window must also match the FASTA bytes.
    pub(crate) fn junction_windows(&self, report: &Report, row: usize) -> Vec<Anchor> {
        self.list_sequence_genome_anchor_summaries()
            .into_iter()
            .filter(|a| compatible(self, report, row, a))
            .collect()
    }
}

impl JunctionPick {
    /// Called off the GUI thread. Drop the engine guard before scanning any files.
    pub fn focus(&self, engine: &RwLock<GentleEngine>, seq_id: &str) -> Result<ProbeFocus, String> {
        let session = self.session.upgrade().ok_or("Comparison closed")?;
        let report = &session.report;
        let event = report.rows.get(self.row).ok_or("Unknown junction")?;
        let column = report.columns.get(self.column).ok_or("Unknown group")?;
        let counts = event.cells[self.column]
            .counts
            .as_ref()
            .ok_or("No recorded support in this cell")?;
        let (anchor, project, structural, dna_sha256) = {
            let guard = engine.read().map_err(|_| "Cannot read project")?;
            let a = guard
                .sequence_genome_anchor_summary(seq_id)
                .map_err(|e| e.message)?;
            if !compatible(&guard, report, self.row, &a) {
                return Err(
                    "DNA window no longer covers both edges on this assembly and contig.".into(),
                );
            }
            let dna = &guard.state().sequences[seq_id];
            (
                a,
                (guard.instance_id(), guard.execution_revision()),
                guard.structural_revision(),
                sha256_prefixed_bytes(dna.forward_bytes()),
            )
        };
        let genomic = event.exon_edges_1based;
        let local = genomic.map(|p| {
            if anchor.strand == Some('-') {
                anchor.end_1based - p
            } else {
                p - anchor.start_1based
            }
        });
        let kind = match column.unit {
            Unit::Report => "All records",
            Unit::Library => "Library",
            Unit::CdnaPrep => "cDNA preparation",
            Unit::BiologicalSample => "Sample",
        };
        let group = column
            .id
            .as_ref()
            .map_or_else(|| kind.to_string(), |id| format!("{kind}: {id}"));
        let description = format!(
            "{} / {} / {group} / D {} P {} (all flanks)",
            report.gene_id,
            report.sources[column.source_index].label,
            counts.definite_records,
            counts.possible_only_records
        );
        let link = JunctionLink {
            pick: self.clone(),
            genomic,
            local,
            project: (project.0, structural),
            seq_id: seq_id.into(),
            caption: description.clone(),
            definite: counts.definite_records > 0,
        };
        let request = session.request.clone();
        let data = session.report.clone();
        drop(session);
        GentleEngine::recheck_junction_comparison(&request, &data, Some((&anchor, &dna_sha256)))
            .map_err(|e| e.message)?;
        let target = ProbeFocus {
            seq_id: seq_id.into(),
            description,
            start: local[0].min(local[1]),
            end_exclusive: local[0].max(local[1]) + 1,
            project,
            dna_sha256,
            exon: None,
            expression: None,
            splice: None,
            junction: Some(Box::new(link)),
        };
        let guard = engine.read().map_err(|_| "Cannot read project")?;
        if !target.matches_loaded_sequence(&guard) {
            return Err("DNA or comparison changed. Select the junction again.".into());
        }
        Ok(target)
    }
}
