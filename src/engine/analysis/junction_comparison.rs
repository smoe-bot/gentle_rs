//! Compare saved J1 observations. Physical skips are shared; evidence never crosses report boundaries.
use super::{EngineError, GentleEngine, HeatmapFormat, probe_junctions::bound_gene, valid_label};
use crate::engine::{
    JUNCTION_COMPARISON_SCHEMA, JunctionComparisonCell as Cell, JunctionComparisonColumn as Column,
    JunctionComparisonCounts as Counts, JunctionComparisonReport as Report,
    JunctionComparisonRequest as Request, JunctionComparisonRow as Row,
    JunctionComparisonSource as Source, JunctionComparisonStatus as Status,
    JunctionComparisonUnit as Unit, ObservedJunctionSupportCounts as Support,
    ObservedLibraryDenominator, ObservedQualifiedCounts, ObservedSpliceJunctionAssessment,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "junction_comparison_display.rs"]
mod display;
#[cfg(test)]
#[path = "junction_comparison_tests.rs"]
mod tests;

const COLUMN_LIMIT: usize = 512;
const CELL_LIMIT: usize = 100_000;
const INDEX_LIMIT: usize = 200_000;
const OUTPUT_LIMIT: usize = 64_000_000;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::invalid_input(message)
}

impl Request {
    pub(crate) fn validate(&self) -> Result<(), EngineError> {
        if !valid_label(&self.gene_id)
            || !valid_label(&self.assembly)
            || self.gene_id.len() > 4096
            || self.assembly.len() > 4096
            || self.reference_fasta.trim().is_empty()
            || !(1..=16).contains(&self.reports.len())
        {
            return Err(invalid(
                "Expected an exact gene ID, assembly, full reference FASTA and 1 to 16 J1 reports",
            ));
        }
        let mut labels = BTreeSet::new();
        let mut paths = BTreeSet::new();
        for r in &self.reports {
            if !valid_label(&r.label)
                || r.label.len() > 512
                || !labels.insert(&r.label)
                || r.path.trim().is_empty()
                || !paths.insert(&r.path)
            {
                return Err(invalid("J1 reports require distinct labels and paths"));
            }
        }
        Ok(())
    }
}

struct Observation {
    orientation: Option<char>,
    support: Support,
    groups: BTreeMap<Unit, BTreeMap<String, Support>>,
}

#[derive(Default)]
struct Index {
    comparable: BTreeSet<String>,
    // A skip in a different gene is not evidence *against* this gene.
    skips: BTreeMap<String, Option<Observation>>,
}

impl Index {
    fn cell(&self, id: &str, contig: &str, column: &Column) -> Cell {
        let missing = |status| Cell {
            status,
            orientation: None,
            counts: None,
        };
        let observation = match self.skips.get(id) {
            Some(Some(o)) => o,
            None if self.comparable.contains(contig) => {
                return missing(Status::NotObservedInReport);
            }
            _ => return missing(Status::NotAssessable),
        };
        let support = match column.id.as_deref() {
            None => &observation.support,
            Some(group) => match observation
                .groups
                .get(&column.unit)
                .and_then(|g| g.get(group))
            {
                Some(s) => s,
                None => return missing(Status::NoGroupSupportRow),
            },
        };
        let (definite_records, possible_only_records) = support.record_counts();
        Cell {
            status: Status::Recorded,
            orientation: observation.orientation,
            counts: Some(Counts {
                definite_records,
                possible_only_records,
                flanks: support.clone(),
            }),
        }
    }
}

fn within(group: &ObservedQualifiedCounts, total: &ObservedQualifiedCounts) -> bool {
    group.qualified_only <= total.qualified_only
        && group.insufficient_only <= total.insufficient_only
        && group.unassessed_only <= total.unassessed_only
        && group.mixed <= total.mixed
}

type Loci = BTreeMap<(String, usize, usize), String>;

fn index_source(
    gene: &str,
    lengths: &BTreeMap<String, usize>,
    libraries: Vec<ObservedLibraryDenominator>,
    junctions: Vec<ObservedSpliceJunctionAssessment>,
    source_index: usize,
    columns: &mut Vec<Column>,
    loci: &mut Loci,
) -> Result<Index, EngineError> {
    let mut index = Index::default();
    if libraries.len() >= COLUMN_LIMIT {
        return Err(invalid("Too many J1 libraries"));
    }
    let mut units = BTreeMap::new();
    for lib in libraries {
        if !valid_label(&lib.library_id)
            || lib.library_id.len() > 512
            || units
                .insert((Unit::Library, lib.library_id.clone()), Some(lib))
                .is_some()
        {
            return Err(invalid("Invalid or duplicate J1 library denominator"));
        }
    }
    for j in junctions {
        let (start, end) = j.skipped_interval;
        if start == 0 || !lengths.get(&j.contig).is_some_and(|&len| end < len) {
            return Err(invalid("J1 exon edges are not on the bound FASTA contig"));
        }
        if !matches!(j.orientation, None | Some('+' | '-')) {
            return Err(invalid("Invalid J1 orientation"));
        }

        let bound = j.sources.iter().any(|s| bound_gene(s, gene));
        if bound {
            index.comparable.insert(j.contig.clone());
        }
        if !bound || j.records.is_empty() {
            index.skips.insert(j.junction_id, None);
            continue;
        }
        let mut groups = BTreeMap::<Unit, BTreeMap<String, Support>>::new();
        for g in j.grouped_support {
            let unit = match g.dimension.as_str() {
                "library" => Unit::Library,
                "cdna_prep" => Unit::CdnaPrep,
                "biological_sample" => Unit::BiologicalSample,
                "cell_line" => continue,
                _ => return Err(invalid("Unknown J1 support dimension")),
            };
            if !valid_label(&g.id)
                || g.id.len() > 512
                || !within(&g.counts.definite, &j.support.definite)
                || !within(&g.counts.possible_only, &j.support.possible_only)
            {
                return Err(invalid("Invalid or inconsistent J1 group counts"));
            }
            let key = (unit, g.id.clone());
            if unit == Unit::Library {
                let Some(Some(lib)) = units.get(&key) else {
                    return Err(invalid("Missing J1 library denominator"));
                };
                let (definite, possible) = g.counts.record_counts();
                if definite + possible > lib.total_records {
                    return Err(invalid("Junction support exceeds the J1 library size"));
                }
            }
            if groups
                .entry(unit)
                .or_default()
                .insert(g.id, g.counts)
                .is_some()
            {
                return Err(invalid("Duplicate J1 support group"));
            }
            units.entry(key).or_insert(None);
            if units.len() >= COLUMN_LIMIT {
                return Err(invalid("Too many J1 groups"));
            }
        }
        loci.insert((j.contig, start, end), j.junction_id.clone());
        index.skips.insert(
            j.junction_id,
            Some(Observation {
                orientation: j.orientation,
                support: j.support,
                groups,
            }),
        );
    }
    columns.push(Column {
        source_index,
        unit: Unit::Report,
        id: None,
        library_denominator: None,
    });
    columns.extend(
        units
            .into_iter()
            .map(|((unit, id), library_denominator)| Column {
                source_index,
                unit,
                id: Some(id),
                library_denominator,
            }),
    );
    if columns.len() > COLUMN_LIMIT || loci.len().saturating_mul(columns.len()) > CELL_LIMIT {
        return Err(invalid(
            "Junction comparison exceeds 512 columns or 100000 cells",
        ));
    }
    Ok(index)
}

impl Report {
    pub(crate) const SHARED_SOURCE_WARNING: &'static str =
        "Multiple reports share an S1 source. They are not independent observations.";
}

impl GentleEngine {
    /// Compare exact physical skips from explicit, local J1 reports. No project or array required.
    pub fn inspect_junction_comparison(&self, request: &Request) -> Result<Report, EngineError> {
        Self::read_junction_comparison(request)
    }

    // Reading local evidence does not require holding the live project's lock.
    pub(crate) fn read_junction_comparison(request: &Request) -> Result<Report, EngineError> {
        request.validate()?;
        let (digest, lengths) = Self::junction_reference_index(&request.reference_fasta)?;
        let mut sources = Vec::new();
        let mut columns = Vec::new();
        let mut indices = Vec::new();
        let mut loci = Loci::new();
        let mut seen = BTreeSet::new();
        let mut s1_sources = BTreeSet::new();
        let mut shared_source = false;
        let mut indexed = 0usize;
        for (i, input) in request.reports.iter().enumerate() {
            let verified = Self::verified_junction_evidence(&input.path, &request.assembly, || {
                Ok(digest.clone())
            })
            .map_err(|e| invalid(format!("{}: {}", input.label, e.message)))?;
            if !seen.insert(verified.binding.report_content_sha256.clone()) {
                return Err(invalid("The same J1 report was supplied twice"));
            }
            shared_source |= !s1_sources.insert(verified.s1_report_sha256.clone());
            if verified.sample_manifest_sha256.is_none()
                && (!verified.data.libraries.is_empty()
                    || verified
                        .data
                        .junctions
                        .iter()
                        .any(|j| !j.grouped_support.is_empty()))
            {
                return Err(invalid("J1 sample groups require a bound manifest"));
            }
            indexed += verified.data.junctions.len();
            if indexed > INDEX_LIMIT {
                return Err(invalid("More than 200000 input junctions"));
            }
            let index = index_source(
                &request.gene_id,
                &lengths,
                verified.data.libraries,
                verified.data.junctions,
                i,
                &mut columns,
                &mut loci,
            )
            .map_err(|e| invalid(format!("{}: {}", input.label, e.message)))?;
            indices.push(index);
            sources.push(Source {
                label: input.label.clone(),
                binding: verified.binding,
                assessment_sha256: verified.assessment_sha256,
                s1_report_sha256: verified.s1_report_sha256,
                sample_manifest_sha256: verified.sample_manifest_sha256,
                source_counts: verified.counts,
                recurrence_policy: verified.recurrence_policy,
            });
        }
        if loci.is_empty() {
            return Err(invalid(
                "No supported junction is bound to this exact gene ID",
            ));
        }
        let rows = loci
            .into_iter()
            .map(|((contig, start, end), junction_id)| {
                let cells = columns
                    .iter()
                    .map(|column| indices[column.source_index].cell(&junction_id, &contig, column))
                    .collect();
                Row {
                    junction_id,
                    contig,
                    skipped_interval_0based: [start, end],
                    exon_edges_1based: [start, end + 1],
                    cells,
                }
            })
            .collect();
        let mut limitations = vec![
            "Recorded RNA reads only. Groups overlap; do not sum columns or infer sample independence.".into(),
            "Missing counts are not zero. No normalization, differential splicing or isoform expression claim.".into(),
        ];
        if shared_source {
            limitations.push(Report::SHARED_SOURCE_WARNING.into());
        }
        let mut report = Report {
            schema: JUNCTION_COMPARISON_SCHEMA.into(),
            gene_id: request.gene_id.clone(),
            assembly: request.assembly.clone(),
            reference_fasta_sha256: digest,
            sources,
            columns,
            rows,
            limitations,
            tsv: None,
            svg: None,
        };
        match request.format {
            HeatmapFormat::Json => (),
            HeatmapFormat::Tsv => report.tsv = Some(display::tsv(&report)?),
            HeatmapFormat::Svg => report.svg = Some(display::svg(&report)?),
        }
        Ok(report)
    }
}

#[cfg(feature = "desktop-gui")]
impl Report {
    /// Export the complete G22 result independently of GUI row and column filters.
    pub(crate) fn export_junction_comparison(
        &self,
        format: HeatmapFormat,
    ) -> Result<String, String> {
        match format {
            HeatmapFormat::Json => serde_json::to_string_pretty(self).map_err(|e| e.to_string()),
            HeatmapFormat::Tsv => display::tsv(self).map_err(|e| e.message),
            HeatmapFormat::Svg => display::svg(self).map_err(|e| e.message),
        }
    }
}
