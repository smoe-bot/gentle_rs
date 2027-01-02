//! Long-form TSV and a report-major SVG matrix of recorded RNA support.
use super::super::super::super::groups::text;
use super::super::super::display::{escape, label};
use super::super::display::{code, unique_labels};
use super::*;
use std::fmt::Write;

fn check_size(size: usize) -> Result<(), EngineError> {
    if size > OUTPUT_LIMIT {
        return Err(invalid("Junction comparison export exceeds 64 MB"));
    }
    Ok(())
}

pub(super) fn tsv(report: &Report) -> Result<String, EngineError> {
    fn error(e: impl std::fmt::Display) -> EngineError {
        EngineError::internal(format!("Cannot export junction comparison: {e}"))
    }
    unique_labels(report.sources.iter().map(|s| s.label.as_str()))?;
    unique_labels(report.columns.iter().filter_map(|c| c.id.as_deref()))?;
    unique_labels(report.rows.iter().map(|r| r.contig.as_str()))?;
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    writer
        .write_record([
            "assembly",
            "gene_id",
            "contig",
            "skip_start_0based",
            "skip_end_exclusive",
            "left_exon_base_1based",
            "right_exon_base_1based",
            "junction_id",
            "report",
            "unit",
            "group_id",
            "status",
            "j1_orientation",
            "definite_records",
            "possible_only_records",
            "definite_qualified_only",
            "definite_insufficient_only",
            "definite_unassessed_only",
            "definite_mixed",
            "possible_only_qualified_only",
            "possible_only_insufficient_only",
            "possible_only_unassessed_only",
            "possible_only_mixed",
            "library_total_records",
            "library_gene_coherent_records",
            "library_unassessed_records",
            "library_context_coverage_complete",
            "reference_fasta_sha256",
            "j1_report_sha256",
            "assessment_sha256",
            "s1_report_sha256",
            "sample_manifest_sha256",
        ])
        .map_err(error)?;
    for row in &report.rows {
        for (c, cell) in report.columns.iter().zip(&row.cells) {
            let source = &report.sources[c.source_index];
            let mut fields = vec![
                text(&report.assembly),
                text(&report.gene_id),
                text(&row.contig),
                row.skipped_interval_0based[0].to_string(),
                row.skipped_interval_0based[1].to_string(),
                row.exon_edges_1based[0].to_string(),
                row.exon_edges_1based[1].to_string(),
                row.junction_id.clone(),
                text(&source.label),
                code(Some(c.unit))?,
                text(c.id.as_deref().unwrap_or_default()),
                code(Some(cell.status))?,
                cell.orientation.map(|s| s.to_string()).unwrap_or_default(),
            ];
            if let Some(counts) = &cell.counts {
                fields.extend([
                    counts.definite_records.to_string(),
                    counts.possible_only_records.to_string(),
                ]);
                for f in [&counts.flanks.definite, &counts.flanks.possible_only] {
                    fields.extend(
                        [
                            f.qualified_only,
                            f.insufficient_only,
                            f.unassessed_only,
                            f.mixed,
                        ]
                        .map(|n| n.to_string()),
                    );
                }
            } else {
                fields.extend([const { String::new() }; 10]);
            }
            if let Some(lib) = &c.library_denominator {
                fields.extend([
                    lib.total_records.to_string(),
                    lib.gene_coherent_records.to_string(),
                    lib.unassessed_records.to_string(),
                    lib.context_coverage_complete.to_string(),
                ]);
            } else {
                fields.extend([const { String::new() }; 4]);
            }
            fields.extend([
                report.reference_fasta_sha256.clone(),
                source.binding.report_content_sha256.clone(),
                source.assessment_sha256.clone(),
                source.s1_report_sha256.clone(),
                source.sample_manifest_sha256.clone().unwrap_or_default(),
            ]);
            writer.write_record(fields).map_err(error)?;
            check_size(writer.get_ref().len())?;
        }
    }
    let bytes = writer.into_inner().map_err(error)?;
    check_size(bytes.len())?;
    String::from_utf8(bytes).map_err(error)
}

fn tile(cell: &Cell) -> (&'static str, String) {
    if let Some(n) = &cell.counts {
        let fill = if n.definite_records > 0 {
            "#d1f1ec"
        } else if n.possible_only_records > 0 {
            "#ffe9c3"
        } else {
            "#ffffff"
        };
        return (
            fill,
            format!("D {}   P {}", n.definite_records, n.possible_only_records),
        );
    }
    let caption = match cell.status {
        Status::NotObservedInReport => "Not observed",
        Status::NoGroupSupportRow => "NA: no group row",
        _ => "NA: not assessable",
    };
    ("#edf1f5", caption.into())
}

pub(super) fn svg(report: &Report) -> Result<String, EngineError> {
    let left = 430;
    let stride = 188;
    let width = (left + stride * report.columns.len() + 20).max(1060);
    let top = 120 + 18 * report.limitations.len();
    let height = top + 36 * report.rows.len() + 22;
    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<title>Observed RNA junctions: {}</title><desc>Assembly: {} | FASTA: {}</desc>
<rect width="100%" height="100%" fill="white"/>
<g font-family="monospace" font-size="12" fill="#163249">
<text x="20" y="27" font-size="18" font-weight="bold">RNA junctions / {} / {}</text>
<text x="20" y="50">D: definite   P: possible only   |   All flank qualities   |   Not observed: no exact skip in a comparable report</text>"##,
        escape(&report.gene_id),
        escape(&report.assembly),
        escape(&report.reference_fasta_sha256),
        label(&report.gene_id, 35),
        label(&report.assembly, 32)
    );
    for (i, line) in report.limitations.iter().enumerate() {
        let _ = write!(
            out,
            r#"<text x="20" y="{}">{}</text>"#,
            68 + i * 18,
            escape(line)
        );
    }
    let _ = write!(
        out,
        r#"<text x="20" y="{}">CONTIG / EXON BASES (1-based, low to high)</text>"#,
        top - 12
    );
    for (i, column) in report.columns.iter().enumerate() {
        let source = &report.sources[column.source_index];
        let x = left + i * stride;
        let unit = code(Some(column.unit))?;
        let name = column.id.as_deref().unwrap_or("All records");
        let _ = write!(
            out,
            r##"<g><title>{} / {} / {} | J1 {} | assessment {} | S1 {}</title>
<rect x="{x}" y="{}" width="184" height="54" rx="4" fill="{}"/>
<text x="{}" y="{}" font-weight="bold">{}: {}</text>
<text x="{}" y="{}">{}</text><text x="{}" y="{}">{}</text></g>"##,
            escape(&source.label),
            unit,
            escape(name),
            escape(&source.binding.report_content_sha256),
            escape(&source.assessment_sha256),
            escape(&source.s1_report_sha256),
            top - 58,
            if column.unit == Unit::Report {
                "#c9deed"
            } else {
                "#e6eff6"
            },
            x + 8,
            top - 43,
            i + 1,
            label(&source.label, 17),
            x + 8,
            top - 27,
            unit,
            x + 8,
            top - 11,
            label(name, 21)
        );
    }
    for (i, row) in report.rows.iter().enumerate() {
        let y = top + i * 36;
        let [lo, hi] = row.exon_edges_1based;
        let _ = write!(
            out,
            r#"<g><title>{}:{lo}, {hi} | {}</title><text x="20" y="{}">{}</text><text x="206" y="{}">{lo}, {hi}</text>"#,
            escape(&row.contig),
            escape(&row.junction_id),
            y + 21,
            label(&row.contig, 22),
            y + 21
        );
        for (k, cell) in row.cells.iter().enumerate() {
            let (fill, caption) = tile(cell);
            let x = left + k * stride;
            let _ = write!(
                out,
                r#"<g data-status="{}"><title>{} | {} | J1 strand: {}</title><rect x="{x}" y="{y}" width="184" height="32" fill="{fill}" rx="4"/><text x="{}" y="{}" text-anchor="middle">{caption}</text></g>"#,
                code(Some(cell.status))?,
                k + 1,
                caption,
                cell.orientation.unwrap_or('?'),
                x + 92,
                y + 21
            );
        }
        out.push_str("</g>\n");
        check_size(out.len())?;
    }
    out.push_str("</g></svg>\n");
    check_size(out.len())?;
    Ok(out)
}
