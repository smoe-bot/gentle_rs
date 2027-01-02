//! Optional, session-only G19 evidence for the active transcript matrix.
//! Only explicitly selected J1 and FASTA paths are inputs, never saved array paths.

use super::{Arc, GentleEngine, HeatmapFormat, MatrixData, Outcome, PathBuf, RwLock};
use crate::engine::gene_probe_navigation::splice::{SpliceEvent, SpliceTrack};
use crate::engine::{
    ObservedLibraryDenominator, ObservedRecurrencePolicy, ProbeJunctionEvidence,
    ProbeJunctionReport, ProbeJunctionRow, ProbeJunctionStatus,
};
use std::sync::Weak;

#[path = "probe_rna_details.rs"]
mod details;

#[derive(Clone)]
pub(super) struct RnaFiles {
    pub(super) report: String,
    pub(super) fasta: String,
}

impl RnaFiles {
    pub(super) fn pick() -> Result<Option<Self>, String> {
        let Some(report) = rfd::FileDialog::new()
            .set_title("Select the saved J1 RNA assessment (report.json)")
            .add_filter("J1 report", &["json"])
            .pick_file()
        else {
            return Ok(None);
        };
        let Some(fasta) = rfd::FileDialog::new()
            .set_title("Select the original full, uncompressed reference FASTA")
            .add_filter("Reference FASTA", &["fa", "fasta", "fna", "fas"])
            .add_filter("All files", &["*"])
            .pick_file()
        else {
            return Ok(None);
        };
        let path = |p: PathBuf| {
            p.into_os_string()
                .into_string()
                .map_err(|_| "RNA comparison requires UTF-8 paths.".to_string())
        };
        Ok(Some(Self {
            report: path(report)?,
            fasta: path(fasta)?,
        }))
    }

    fn compare(
        &self,
        engine: &RwLock<GentleEngine>,
        data: &MatrixData,
        format: HeatmapFormat,
        include_track: bool,
    ) -> Result<(ProbeJunctionReport, Vec<SpliceEvent>), String> {
        let check = || -> Result<(), String> {
            data.tracks.audit.recheck_sources()?;
            let guard = engine.read().map_err(|_| "Cannot read project")?;
            if !data.current(&guard) {
                return Err("DNA or features changed. Reopen the matrix.".into());
            }
            Ok(())
        };
        check()?;
        // Never hold the project lock while checking a potentially genome-sized FASTA.
        let (report, events) = GentleEngine::probe_junctions_from_matrix(
            data.report.clone(),
            &self.report,
            &self.fasta,
            format,
            |source, observations, rows| {
                if include_track {
                    GentleEngine::splice_events(source, observations, rows)
                } else {
                    Vec::new()
                }
            },
        )
        .map_err(|e| format!("Cannot compare RNA evidence: {}", e.message))?;
        // G19 reads the bundle before streaming the reference. Recheck the
        // binding and its artifacts after that long read, before publication.
        GentleEngine::inspect_observed_splice_junctions(
            &self.report,
            Some(&report.junction_report),
            "junction_assessment.tsv",
            0,
            true,
        )
        .map_err(|e| format!("RNA report changed during comparison: {}", e.message))?;
        check()?;
        Ok((report, events))
    }

    pub(super) fn load(
        self,
        engine: &RwLock<GentleEngine>,
        data: &Arc<MatrixData>,
    ) -> Result<RnaView, String> {
        let (report, mut events) = self.compare(engine, data, HeatmapFormat::Json, true)?;
        // Both views use G17 order. Reject a missing/reordered ID rather than
        // shifting observations to neighbouring probes.
        if report.rows.len() != data.report.rows.len()
            || report
                .rows
                .iter()
                .zip(&data.report.rows)
                .any(|(r, m)| r.feature_id != m.feature_id)
        {
            return Err("RNA evidence does not match the active probe IDs.".into());
        }
        // Index only the library dimension for the virtualized details. Other
        // groupings overlap these counts; the full J1 partitions stay in G19 exports.
        let mut by_row = vec![None; report.rows.len()];
        for (i, event) in events.iter_mut().enumerate() {
            index_libraries(&mut event.evidence);
            for (row, _) in &event.probes {
                by_row[*row] = Some(i);
            }
        }
        if report
            .rows
            .iter()
            .zip(&by_row)
            .any(|(row, index)| row.junction_id.as_deref() != index.map(|i| events[i].id.as_str()))
        {
            return Err("The splice track and probe matrix disagree on a junction.".into());
        }
        let track = Arc::new(SpliceTrack {
            owner: Arc::downgrade(&data.tracks),
            generation: data.generation,
            events: events.into(),
            binding: report.junction_report,
            report: self.report,
            fasta: self.fasta,
            fasta_sha256: report.reference_fasta_sha256,
            assessment_sha256: report.assessment_sha256,
        });
        Ok(RnaView {
            owner: Arc::downgrade(data),
            track,
            by_row,
            rows: report.rows,
            libraries: report.libraries,
            recurrence_policy: report.recurrence_policy,
        })
    }
}

fn index_libraries(ev: &mut ProbeJunctionEvidence) {
    ev.grouped_support
        .retain(|group| group.dimension == "library");
    ev.grouped_support.sort_by(|a, b| a.id.cmp(&b.id));
}

/// Keep just the additional evidence, not a second copy of the G17 matrix.
pub(in crate::app::gene_set_ui) struct RnaView {
    owner: Weak<MatrixData>,
    pub(super) track: Arc<SpliceTrack>,
    by_row: Vec<Option<usize>>,
    rows: Vec<ProbeJunctionRow>,
    libraries: Vec<ObservedLibraryDenominator>,
    recurrence_policy: Option<ObservedRecurrencePolicy>,
}

#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
pub(super) enum RnaFilter {
    All,
    Definite,
    PossibleOnly,
    NotObserved,
    NotAssessable,
    Interval,
}

impl RnaFilter {
    fn for_exact_match(evidence: Option<&ProbeJunctionEvidence>) -> Self {
        match evidence.map(ProbeJunctionEvidence::record_counts) {
            Some((1.., _)) => Self::Definite,
            Some((0, 1..)) => Self::PossibleOnly,
            _ => Self::NotAssessable,
        }
    }
}

impl RnaView {
    pub(super) fn belongs_to(&self, data: &Arc<MatrixData>) -> bool {
        self.owner.ptr_eq(&Arc::downgrade(data))
    }

    pub(super) fn export_snapshot(&self) -> RnaExport {
        RnaExport {
            owner: self.owner.clone(),
            files: RnaFiles {
                report: self.track.report.clone(),
                fasta: self.track.fasta.clone(),
            },
            report_sha256: self.track.binding.report_content_sha256.clone(),
            assessment_sha256: self.track.assessment_sha256.clone(),
            fasta_sha256: self.track.fasta_sha256.clone(),
        }
    }
}

// Stop waiting may leave a file read in flight. It must not keep the map session alive.
pub(super) struct RnaExport {
    owner: Weak<MatrixData>,
    files: RnaFiles,
    report_sha256: String,
    assessment_sha256: String,
    fasta_sha256: String,
}

impl RnaExport {
    pub(super) fn stage(
        &self,
        engine: &RwLock<GentleEngine>,
        data: &Arc<MatrixData>,
        format: HeatmapFormat,
        path: PathBuf,
    ) -> Outcome {
        if !self.owner.ptr_eq(&Arc::downgrade(data)) {
            return Err("RNA evidence belongs to a different matrix.".into());
        }
        let (report, _) = self.files.compare(engine, data, format, false)?;
        if report.junction_report.report_content_sha256 != self.report_sha256
            || report.assessment_sha256 != self.assessment_sha256
            || report.reference_fasta_sha256 != self.fasta_sha256
        {
            return Err("The RNA evidence changed. Compare again before exporting.".into());
        }
        let text = match format {
            HeatmapFormat::Json => {
                serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
            }
            HeatmapFormat::Svg => report.svg.ok_or("Missing G19 SVG")?,
            HeatmapFormat::Tsv => report.tsv.ok_or("Missing G19 TSV")?,
        };
        data.stage_text(engine, path, text)
    }
}

impl RnaView {
    fn evidence_at(&self, row: usize) -> Option<&ProbeJunctionEvidence> {
        Some(&self.track.events[self.by_row[row]?].evidence)
    }

    fn class(&self, row: usize) -> RnaFilter {
        match self.rows[row].status {
            ProbeJunctionStatus::Exact => RnaFilter::for_exact_match(self.evidence_at(row)),
            ProbeJunctionStatus::NotObservedInReport => RnaFilter::NotObserved,
            ProbeJunctionStatus::NotAssessable => RnaFilter::NotAssessable,
            ProbeJunctionStatus::NotJunction => RnaFilter::Interval,
        }
    }

    pub(super) fn matches(&self, row: usize, filter: RnaFilter) -> bool {
        filter == RnaFilter::All || self.class(row) == filter
    }
}
