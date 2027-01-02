//! Shared G19/G22 intake: verify complete J1 bundles against the exact local FASTA.
use super::*;
use gentle_protocol::gene_expression_map::GeneExpressionMapReport;

pub(crate) struct VerifiedProbeEvidence {
    pub binding: ObservedSpliceJunctionResultBinding,
    pub s1_report_sha256: String,
    pub sample_manifest_sha256: Option<String>,
    pub assessment_sha256: String,
    pub fasta_sha256: String,
    pub counts: ObservedJunctionAssessmentCounts,
    pub recurrence_policy: Option<ObservedRecurrencePolicy>,
    pub data: ObservedJunctionAssessmentData,
}

// Hash original bytes (including line endings) while retaining just the requested
// window. A J1 excerpt or a project contig alias is not a full reference binding.
fn reference_digest(
    raw: &str,
    [start, end]: [usize; 2],
    strand: char,
    chromosome: &str,
    dna_sha256: &str,
) -> Result<String, EngineError> {
    if start == 0 || start > end || !matches!(strand, '+' | '-') {
        return Err(bad("probe_junctions_anchor"));
    }
    let mut window = Vec::new();
    let (digest, _) = scan_reference(raw, |name, offset, line| {
        if name == chromosome {
            let lo = offset.max(start - 1);
            let hi = (offset + line.len()).min(end);
            if lo < hi {
                window.extend_from_slice(&line[lo - offset..hi - offset]);
            }
        }
    })?;
    window.make_ascii_uppercase();
    if strand == '-' {
        window = bio::alphabets::dna::revcomp(&window);
    }
    if window.len() != end - start + 1
        || crate::digest_utils::sha256_prefixed_bytes(&window) != dna_sha256
    {
        return Err(bad("probe_junctions_reference_window_mismatch"));
    }
    Ok(digest)
}

fn scan_reference(
    raw: &str,
    mut visit: impl FnMut(&str, usize, &[u8]),
) -> Result<(String, BTreeMap<String, usize>), EngineError> {
    let path = publication::raw_path(raw)?;
    let before = regular(path)?;
    if before.len() > 64_000_000_000 {
        return Err(bad("probe_junctions_reference_budget"));
    }
    let mut reader = BufReader::new(fs::File::open(path).map_err(|e| bad(e.to_string()))?);
    let mut hash = Context::new(&SHA256);
    let mut lengths = BTreeMap::new();
    let mut names = 0usize;
    let mut offset = 0usize;
    let mut contig = String::new();
    let mut raw_line = Vec::new();
    let mut bytes = 0u64;
    loop {
        raw_line.clear();
        let n = (&mut reader)
            .take(1_048_577)
            .read_until(b'\n', &mut raw_line)
            .map_err(|e| bad(e.to_string()))?;
        if n == 0 {
            break;
        }
        bytes += n as u64;
        if n > 1_048_576 || bytes > before.len() {
            return Err(bad("probe_junctions_reference_budget"));
        }
        hash.update(&raw_line);
        if raw_line.last() == Some(&b'\n') {
            raw_line.pop();
        }
        if raw_line.last() == Some(&b'\r') {
            raw_line.pop();
        }
        if let Some(header) = raw_line.strip_prefix(b">") {
            if !contig.is_empty() {
                lengths.insert(std::mem::take(&mut contig), offset);
            }
            let name = std::str::from_utf8(header)
                .ok()
                .and_then(|h| h.split_ascii_whitespace().next())
                .ok_or_else(|| bad("probe_junctions_reference_header"))?;
            names += name.len();
            if name.len() > 4096
                || names > 8_000_000
                || lengths.len() >= 100_000
                || lengths.contains_key(name)
            {
                return Err(bad("probe_junctions_reference_header"));
            }
            contig.push_str(name);
            offset = 0;
        } else {
            if contig.is_empty()
                || raw_line.is_empty()
                || !raw_line
                    .iter()
                    .all(|b| b"ACGTRYSWKMBDHVNacgtryswkmbdhvn".contains(b))
            {
                return Err(bad("probe_junctions_reference_sequence"));
            }
            let next = offset
                .checked_add(raw_line.len())
                .ok_or_else(|| bad("probe_junctions_reference_length"))?;
            visit(&contig, offset, &raw_line);
            offset = next;
        }
    }
    if !contig.is_empty() {
        lengths.insert(contig, offset);
    }
    let after = regular(path)?;
    let opened = reader
        .get_ref()
        .metadata()
        .map_err(|e| bad(e.to_string()))?;
    if bytes != before.len()
        || [after, opened]
            .iter()
            .any(|m| m.len() != bytes || m.modified().ok() != before.modified().ok())
    {
        return Err(bad("probe_junctions_reference_changed"));
    }
    Ok((
        format!("sha256:{}", input::hex(hash.finish().as_ref())),
        lengths,
    ))
}

impl GentleEngine {
    pub(crate) fn junction_reference_index(
        raw: &str,
    ) -> Result<(String, BTreeMap<String, usize>), EngineError> {
        scan_reference(raw, |_, _, _| {})
    }

    /// Recheck only explicit inputs against the original G22 snapshot. A map
    /// request also has to match the actual bases of its loaded DNA window.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn recheck_junction_comparison(
        request: &crate::engine::JunctionComparisonRequest,
        report: &crate::engine::JunctionComparisonReport,
        window: Option<(&crate::engine::SequenceGenomeAnchorSummary, &str)>,
    ) -> Result<(), EngineError> {
        if request.gene_id != report.gene_id
            || request.assembly != report.assembly
            || request.reports.len() != report.sources.len()
        {
            return Err(bad("Junction comparison inputs changed"));
        }
        let digest = if let Some((anchor, dna_sha256)) = window {
            reference_digest(
                &request.reference_fasta,
                [anchor.start_1based, anchor.end_1based],
                anchor.strand.unwrap_or('?'),
                &anchor.chromosome,
                dna_sha256,
            )?
        } else {
            Self::junction_reference_index(&request.reference_fasta)?.0
        };
        if digest != report.reference_fasta_sha256 {
            return Err(bad("The reference FASTA changed. Compare again."));
        }
        for (input, source) in request.reports.iter().zip(&report.sources) {
            if source.label != input.label {
                return Err(bad("Junction comparison labels changed"));
            }
            Self::inspect_observed_splice_junctions(
                &input.path,
                Some(&source.binding),
                "junction_assessment.tsv",
                0,
                true,
            )?;
        }
        Ok(())
    }

    /// Revalidate the snapshot before publishing an interactive map, without
    /// reopening the original array reports or requiring an engine read lock.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn recheck_splice_sources(
        tracks: &crate::engine::gene_probe_navigation::expression::ExpressionTracks,
        splice: &crate::engine::gene_probe_navigation::splice::SpliceTrack,
    ) -> Result<(), EngineError> {
        let anchor = &tracks.anchor;
        let digest = reference_digest(
            &splice.fasta,
            [anchor.start_1based, anchor.end_1based],
            anchor.strand.unwrap_or('?'),
            &anchor.chromosome,
            &tracks.dna_sha256,
        )?;
        if digest != splice.fasta_sha256 {
            return Err(bad("probe_junctions_reference_binding_mismatch"));
        }
        Self::inspect_observed_splice_junctions(
            &splice.report,
            Some(&splice.binding),
            "junction_assessment.tsv",
            0,
            true,
        )?;
        Ok(())
    }

    pub(crate) fn verified_probe_evidence(
        path: &str,
        fasta: &str,
        map: &GeneExpressionMapReport,
    ) -> Result<VerifiedProbeEvidence, EngineError> {
        Self::verified_junction_evidence(path, &map.genome_id, || {
            reference_digest(
                fasta,
                map.anchor_1based,
                map.anchor_strand,
                &map.chromosome,
                &map.dna_sha256,
            )
        })
    }

    pub(crate) fn verified_junction_evidence(
        path: &str,
        assembly: &str,
        digest: impl FnOnce() -> Result<String, EngineError>,
    ) -> Result<VerifiedProbeEvidence, EngineError> {
        let report = Self::inspect_observed_splice_junctions(
            path,
            None,
            "junction_assessment.tsv",
            0,
            true,
        )?
        .report;
        if report.status != "completed" || report.source_status != "completed" {
            return Err(bad("probe_junctions_requires_completed_j1"));
        }
        let binding = validate_report(&report)?;
        let counts = report
            .counts
            .ok_or_else(|| bad("probe_junctions_missing_counts"))?;
        // Never join against inspection's paginated TSV. Verify the bytes actually parsed too.
        let a = report
            .artifacts
            .iter()
            .find(|a| a.path == "assessment.json")
            .ok_or_else(|| bad("probe_junctions_missing_assessment"))?;
        let root = Path::new(path)
            .parent()
            .unwrap_or(Path::new("."))
            .join("artifacts");
        let mut reader = BufReader::new(VerifiedReader::open(
            &artifact_file(&root, a)?,
            report.request.budgets.max_output_bytes,
        )?);
        let data: ObservedJunctionAssessmentData = serde_json::from_reader(&mut reader)
            .map_err(|e| bad(format!("probe_junctions_assessment: {e}")))?;
        reader.into_inner().finish()?;
        if data.schema != OBSERVED_JUNCTION_DATA_SCHEMA
            || data.junctions.len() != counts.distinct_junctions
        {
            return Err(bad("probe_junctions_assessment_counts"));
        }
        if data.junctions.is_empty() {
            return Err(bad("probe_junctions_no_j1_id_to_verify_reference"));
        }
        let reference = s1::ReferenceBinding {
            assembly: assembly.to_owned(),
            fasta_sha256: digest()?,
        };
        let mut seen = BTreeSet::new();
        for row in &data.junctions {
            // J1 IDs bind the exact assembly token, FASTA digest, contig and both skip endpoints.
            if row.junction_id != junction_id(&reference, &row.contig, row.skipped_interval)? {
                return Err(bad("probe_junctions_reference_binding_mismatch"));
            }
            let (start, end) = row.skipped_interval;
            if start >= end
                || row.intron_first_base_1based != start + 1
                || row.intron_last_base_1based != end
                || !seen.insert(&row.junction_id)
                || row.support != support::counts(&row.records)
                || row.records.windows(2).any(|p| p[0].record >= p[1].record)
                || row.records.iter().any(|r| {
                    !matches!(r.certainty.as_str(), "definite" | "possible")
                        || !matches!(
                            r.qualification.as_str(),
                            "qualified_only" | "insufficient_only" | "unassessed_only" | "mixed"
                        )
                })
            {
                return Err(bad("probe_junctions_invalid_j1_row"));
            }
        }
        let ObservedJunctionSource::S1Report { result, .. } = report.request.source;
        Ok(VerifiedProbeEvidence {
            binding,
            s1_report_sha256: result.report_content_sha256,
            sample_manifest_sha256: report.request.sample_manifest.map(|file| file.sha256),
            assessment_sha256: a.sha256.clone(),
            fasta_sha256: reference.fasta_sha256,
            counts,
            recurrence_policy: report.request.recurrence_policy,
            data,
        })
    }
}
