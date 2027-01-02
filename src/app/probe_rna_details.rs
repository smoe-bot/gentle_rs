//! Presentation of existing J1 record partitions. Library groups are not array contrasts.
use super::{RnaFilter, RnaView};
use crate::engine::{
    ObservedJunctionSupportCounts, ObservedQualifiedCounts, ProbeJunctionEvidence,
};
use eframe::egui::{self, Ui};

impl RnaFilter {
    fn label(self) -> &'static str {
        match self {
            Self::All => "All probes",
            Self::Definite => "Any definite",
            Self::PossibleOnly => "Possible only",
            Self::NotObserved => "Not observed",
            Self::NotAssessable => "Not assessable",
            Self::Interval => "Interval",
        }
    }

    pub(in super::super) fn picker(&mut self, ui: &mut Ui) -> bool {
        let before = *self;
        egui::ComboBox::from_id_salt("rna_probe_filter")
            .selected_text(self.label())
            .show_ui(ui, |ui| {
                for choice in [
                    Self::All,
                    Self::Definite,
                    Self::PossibleOnly,
                    Self::NotObserved,
                    Self::NotAssessable,
                    Self::Interval,
                ] {
                    ui.selectable_value(self, choice, choice.label());
                }
            });
        *self != before
    }
}

fn flank_counts(q: &ObservedQualifiedCounts) -> String {
    format!(
        "{} / {} / {} / {}",
        q.qualified_only, q.insufficient_only, q.unassessed_only, q.mixed
    )
}

fn partitions(ui: &mut Ui, support: &ObservedJunctionSupportCounts) {
    egui::Grid::new("j1_flanks").striped(true).show(ui, |ui| {
        for title in [
            "Records",
            "Qualified",
            "Insufficient",
            "Unassessed",
            "Mixed",
        ] {
            ui.strong(title);
        }
        ui.end_row();
        for (name, q) in [
            ("Definite", &support.definite),
            ("Possible only", &support.possible_only),
        ] {
            ui.label(name);
            for count in [
                q.qualified_only,
                q.insufficient_only,
                q.unassessed_only,
                q.mixed,
            ] {
                ui.monospace(count.to_string());
            }
            ui.end_row();
        }
    });
}

fn library_support<'a>(
    ev: &'a ProbeJunctionEvidence,
    id: &str,
) -> Option<&'a ObservedJunctionSupportCounts> {
    let i = ev
        .grouped_support
        .binary_search_by(|g| g.id.as_str().cmp(id))
        .ok()?;
    Some(&ev.grouped_support[i].counts)
}

impl RnaView {
    pub(in super::super) fn badge(&self, row: usize) -> ([u8; 3], bool, String) {
        let class = self.class(row);
        let fill = match class {
            RnaFilter::Definite => [198, 235, 222],
            RnaFilter::PossibleOnly => [255, 227, 170],
            RnaFilter::NotObserved => [215, 230, 246],
            RnaFilter::NotAssessable => [235, 226, 217],
            _ => [239, 243, 246],
        };
        let label = match self.evidence_at(row) {
            Some(ev) => {
                let (d, p) = ev.record_counts();
                format!("D {d}   P {p}")
            }
            None => class.label().to_string(),
        };
        (fill, false, label)
    }

    pub(in super::super) fn summary(&self, row: usize) -> String {
        if let Some(ev) = self.evidence_at(row) {
            let (d, p) = ev.record_counts();
            return format!(
                "Both exon boundaries match. {d} definite, {p} possible-only RNA records. Select for flank quality and libraries."
            );
        }
        match self.rows[row].reason.as_str() {
            "interval_probe" => "Interval probe: no junction to compare.".into(),
            "no_exact_skip_in_saved_j1" => {
                "Not observed in this report. This does not rule out splicing.".into()
            }
            "j1_gene_not_bound_at_skip" => "The RNA observation is not bound to this gene.".into(),
            "j1_no_record_support" => "No record evidence for this junction.".into(),
            "no_comparable_j1_gene_on_contig" => {
                "No comparable RNA evidence for this gene and chromosome.".into()
            }
            "no_intervening_bases" => "No intron between these exon bases.".into(),
            "unresolved_or_conflicting_placement" => {
                "No consistent position across the selected measurements.".into()
            }
            other => other.replace('_', " "),
        }
    }

    pub(in super::super) fn sources(&self, ui: &mut Ui) {
        ui.separator();
        for (title, value) in [
            ("J1 report", &self.track.report),
            ("Report content", &self.track.binding.report_content_sha256),
            ("Assessment", &self.track.assessment_sha256),
            ("Full FASTA", &self.track.fasta),
            ("FASTA digest", &self.track.fasta_sha256),
        ] {
            ui.strong(title);
            ui.monospace(value);
        }
    }

    pub(in super::super) fn details(&self, ui: &mut Ui, row: usize) {
        let probe = &self.rows[row];
        if let Some([a, b]) = probe.exon_edges_1based {
            ui.label(format!(
                "Genomic exon bases: {a} and {b} (1-based, low to high)"
            ));
        }
        if let Some(i) = self.by_row[row] {
            self.event_details(ui, i);
        }
    }

    pub(in super::super) fn arc_panel(&self, ui: &mut Ui, index: usize) -> Option<usize> {
        let event = self.track.events.get(index)?;
        let mut selected = None;
        let data = self.owner.upgrade()?;
        ui.group(|ui| {
            ui.strong(format!(
                "RNA junction | {}:{} and {} (genomic exon bases, 1-based)",
                data.report.source.chromosome, event.genomic[0], event.genomic[1]
            ));
            if event.probes.is_empty() {
                ui.label(
                    "No exact probe in this matrix. No array value assigned to this junction.",
                );
            } else {
                let count = event.probes.len();
                egui::ComboBox::from_id_salt(("arc_probes", index))
                    .selected_text(format!("Show matching probe ({count}); reset row filters"))
                    .show_ui(ui, |ui| {
                        let h = ui.spacing().interact_size.y;
                        egui::ScrollArea::vertical().max_height(6.0 * h).show_rows(
                            ui,
                            h,
                            count,
                            |ui, range| {
                                for (row, id) in &event.probes[range] {
                                    let button = egui::Button::new(id.as_str()).truncate();
                                    if ui.add(button).on_hover_text(id).clicked() {
                                        selected = Some(*row);
                                        ui.close();
                                    }
                                }
                            },
                        );
                    });
            }
            self.event_details(ui, index);
        });
        selected
    }

    fn event_details(&self, ui: &mut Ui, index: usize) {
        let event = &self.track.events[index];
        let ev = &event.evidence;
        ui.small("Flank quality for this junction across all RNA records. Definite does not mean every flank was qualified.");
        partitions(ui, &ev.support);
        if let Some(rec) = &ev.recurrence {
            ui.label(format!(
                "Saved recurrence: {} ({})",
                rec.status,
                rec.reason.replace('_', " ")
            ));
            if let Some(policy) = &self.recurrence_policy {
                use crate::engine::{
                    ObservedRecurrenceCertainty as Certainty, ObservedRecurrenceUnit as Unit,
                };
                let unit = match policy.unit {
                    Unit::Library => "libraries",
                    Unit::CdnaPrep => "cDNA preparations",
                    Unit::BiologicalSample => "biological samples",
                };
                let certainty = match policy.certainty {
                    Certainty::Definite => "definite",
                    Certainty::DefiniteOrPossible => "definite or possible",
                };
                ui.small(format!(
                    "J1 policy: at least {} {unit}, {certainty} records, qualified flanks {}.",
                    policy.min_units,
                    if policy.require_qualified_flanks {
                        "required"
                    } else {
                        "not required"
                    }
                ));
            }
        }
        if self.libraries.is_empty() {
            ui.small("No library breakdown in this RNA report.");
        } else {
            ui.collapsing(format!("RNA libraries ({})", self.libraries.len()), |ui| {
                ui.small("D and P: qualified / insufficient / unassessed / mixed. NA: no saved support row, not a measured zero.");
                ui.small("Library totals cover the full report. Categories can overlap; do not add them.");
                let height = ui.text_style_height(&egui::TextStyle::Body)
                    + ui.text_style_height(&egui::TextStyle::Monospace)
                    + ui.spacing().item_spacing.y;
                egui::ScrollArea::vertical()
                    .id_salt(("rna_libraries", index))
                    .max_height(4.0 * height)
                    .show_rows(ui, height, self.libraries.len(), |ui, range| {
                        for library in &self.libraries[range] {
                            let detail = format!(
                                "{} | {} records, {} gene-coherent, {} excluded, {} unassessed | {} context",
                                library.library_id, library.total_records, library.gene_coherent_records,
                                library.excluded_records, library.unassessed_records,
                                if library.context_coverage_complete { "complete" } else { "incomplete" }
                            );
                            let counts = match library_support(ev, &library.library_id) {
                                Some(s) => format!(
                                    "D: {}    P: {}",
                                    flank_counts(&s.definite), flank_counts(&s.possible_only)
                                ),
                                None => "D: NA    P: NA".into(),
                            };
                            ui.allocate_ui(egui::vec2(ui.available_width(), height), |ui| {
                                ui.add(egui::Label::new(&detail).truncate()).on_hover_text(&detail);
                                let label = egui::RichText::new(&counts).monospace();
                                ui.add(egui::Label::new(label).truncate()).on_hover_text(&counts);
                            });
                        }
                    });
            });
        }
        ui.collapsing("RNA junction and annotation sources", |ui| {
            ui.monospace(&event.id);
            ui.label(format!(
                "J1 orientation: {}",
                ev.orientation
                    .map_or_else(|| "unknown".into(), |c| c.to_string())
            ));
            ui.small(
                "Relations below compare the observed skip to each annotation, not to the probe.",
            );
            for (id, relation) in &ev.source_relations {
                ui.label(format!("{id}: {}", relation.replace('_', " ")));
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::ObservedGroupedJunctionSupport;

    fn evidence() -> ProbeJunctionEvidence {
        ProbeJunctionEvidence {
            orientation: None,
            source_relations: Default::default(),
            support: Default::default(),
            grouped_support: Vec::new(),
            recurrence: None,
        }
    }

    #[test]
    fn g20_certainty_does_not_require_qualified_flanks_or_double_count_mixed_records() {
        let mut ev = evidence();
        assert_eq!(RnaFilter::for_exact_match(None), RnaFilter::NotAssessable);
        assert_eq!(
            RnaFilter::for_exact_match(Some(&ev)),
            RnaFilter::NotAssessable
        );
        ev.support.possible_only = ObservedQualifiedCounts {
            qualified_only: 1,
            insufficient_only: 2,
            unassessed_only: 3,
            mixed: 4,
        };
        assert_eq!(flank_counts(&ev.support.possible_only), "1 / 2 / 3 / 4");
        assert_eq!(ev.record_counts(), (0, 10));
        assert_eq!(
            RnaFilter::for_exact_match(Some(&ev)),
            RnaFilter::PossibleOnly
        );
        ev.support.definite.mixed = 1;
        assert_eq!(ev.record_counts(), (1, 10));
        assert_eq!(RnaFilter::for_exact_match(Some(&ev)), RnaFilter::Definite);
    }

    #[test]
    fn g20_libraries_use_exact_ids_not_overlapping_groups_or_invented_zeroes() {
        let mut ev = evidence();
        for (dimension, id, count) in [
            ("library", "B", 2),
            ("cdna_prep", "B", 5),
            ("library", "A", 3),
            ("biological_sample", "C", 5),
        ] {
            let mut counts = ObservedJunctionSupportCounts::default();
            counts.definite.qualified_only = count;
            ev.grouped_support.push(ObservedGroupedJunctionSupport {
                dimension: dimension.into(),
                id: id.into(),
                counts,
            });
        }
        super::super::index_libraries(&mut ev);
        assert_eq!(
            library_support(&ev, "B").unwrap().definite.qualified_only,
            2
        );
        assert_eq!(
            library_support(&ev, "A").unwrap().definite.qualified_only,
            3
        );
        assert!(library_support(&ev, "C").is_none());
        assert_eq!(ev.record_counts(), (0, 0));
    }
}
