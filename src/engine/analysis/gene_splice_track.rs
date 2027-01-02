//! G21: a transient, verified J1 window. Geometry is shared by the DNA view and SVG.
use super::{GentleEngine, ProbeFocus, expression::ExpressionTracks};
use crate::engine::{ObservedSpliceJunctionResultBinding, ProbeJunctionEvidence};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::sync::{Arc, Weak};

/// Only the originating G20 matrix owns the live session. Async exports
/// clone the immutable payload, not the session's strong reference.
#[derive(Clone, Debug)]
pub(crate) struct SpliceTrack {
    pub owner: Weak<ExpressionTracks>,
    pub generation: u64,
    pub events: Arc<[SpliceEvent]>,
    pub binding: ObservedSpliceJunctionResultBinding,
    pub report: String,
    pub fasta: String,
    pub fasta_sha256: String,
    pub assessment_sha256: String,
}

#[derive(Debug)]
pub(crate) struct SpliceEvent {
    pub id: String,
    /// Ascending genomic exon bases (1-based), not donor/acceptor order.
    pub genomic: [usize; 2],
    /// Ascending local exon bases (0-based), including on a reverse window.
    pub local: [usize; 2],
    pub probes: Vec<(usize, String)>,
    pub evidence: ProbeJunctionEvidence,
}

impl SpliceTrack {
    pub fn current(&self, engine: &GentleEngine, tracks: &ExpressionTracks) -> bool {
        std::ptr::eq(self.owner.as_ptr(), tracks)
            && tracks.current(engine, &tracks.seq_id)
            && engine
                .state()
                .sequences
                .get(&tracks.seq_id)
                .is_some_and(|dna| dna.feature_generation() == self.generation)
    }

    pub fn focus(
        self: &Arc<Self>,
        engine: &GentleEngine,
        tracks: &Arc<ExpressionTracks>,
    ) -> Result<ProbeFocus, String> {
        if !self.current(engine, tracks) {
            return Err("DNA or features changed. Reopen the matrix.".into());
        }
        Ok(ProbeFocus {
            seq_id: tracks.seq_id.clone(),
            description: format!("{} / RNA junctions", tracks.gene),
            start: 0,
            end_exclusive: tracks.anchor.end_1based - tracks.anchor.start_1based + 1,
            expression: Some(tracks.clone()),
            splice: Some(Arc::downgrade(self)),
            junction: None,
            project: (engine.instance_id(), engine.execution_revision()),
            dna_sha256: tracks.dna_sha256.clone(),
            exon: None,
        })
    }
}

pub(crate) const DEFINITE: [u8; 3] = [0, 123, 128];
pub(crate) const POSSIBLE: [u8; 3] = [189, 95, 16];
pub(crate) const ROW_HEIGHT: f32 = 47.0;
pub(crate) const KEY: &str = "D: definite   P: possible only   *: no exact probe in this matrix   < >: other edge off screen";
pub(crate) const WIDTH_KEY: &str = "Width: 1.5 + log2(D + P), capped at 6 px";

impl SpliceEvent {
    pub fn color(&self) -> [u8; 3] {
        if self.evidence.record_counts().0 > 0 {
            DEFINITE
        } else {
            POSSIBLE
        }
    }

    pub fn stroke(&self, weighted: bool) -> f32 {
        if !weighted {
            return 2.0;
        }
        let (d, p) = self.evidence.record_counts();
        (1.5 + ((d + p).max(1) as f32).log2()).min(6.0)
    }

    pub fn tooltip(&self) -> String {
        let (d, p) = self.evidence.record_counts();
        let probes = if self.probes.is_empty() {
            "No exact probe in this matrix".to_string()
        } else {
            let ids = self
                .probes
                .iter()
                .take(6)
                .map(|(_, id)| id.as_str())
                .collect::<Vec<_>>()
                .join(", ");
            format!(
                "Exact probes ({}): {ids}{}",
                self.probes.len(),
                if self.probes.len() > 6 { " ..." } else { "" }
            )
        };
        let [lo, hi] = self.genomic;
        let [a, b] = self.local;
        format!(
            "Genomic exon bases: {lo}, {hi} | local: {}, {} (1-based)\n{d} definite, {p} possible-only RNA records, all flank qualities\n{probes}\n{}",
            a + 1,
            b + 1,
            self.id
        )
    }
}

/// One lane contains only disjoint hit regions, including label space.
#[derive(Debug)]
pub(crate) struct SpliceGlyph {
    pub event: usize,
    pub edges: [Option<f32>; 2],
    pub tag: String,
    pub label_x: f32,
    pub bounds: [f32; 2],
}

impl SpliceGlyph {
    /// Local points measured from the left edge and the row's baseline.
    pub fn arc(&self) -> Option<[[f32; 2]; 33]> {
        arc_points(self.edges)
    }
}

/// Draw only between two visible exon bases, never to the viewport boundary.
pub(crate) fn arc_points(edges: [Option<f32>; 2]) -> Option<[[f32; 2]; 33]> {
    let [Some(a), Some(b)] = edges else {
        return None;
    };
    Some(std::array::from_fn(|i| {
        let t = i as f32 / 32.0;
        [a + (b - a) * t, -88.0 * t * (1.0 - t)]
    }))
}

pub(crate) fn layout(
    events: &[SpliceEvent],
    start: usize,
    span: usize,
    width: f32,
) -> Vec<Vec<SpliceGlyph>> {
    if span == 0 || !width.is_finite() || width <= 0.0 {
        return Vec::new();
    }
    let mut glyphs = Vec::new();
    for (event, obs) in events.iter().enumerate() {
        let edges = obs
            .local
            .map(|base| super::expression::edge_center(base, start, span, width));
        let (left, right, direction) = match edges {
            [Some(a), Some(b)] => (a, b, ""),
            [Some(a), None] => (a, a, " >"),
            [None, Some(b)] => (b, b, " <"),
            _ => continue,
        };
        let (d, p) = obs.evidence.record_counts();
        let tag = format!(
            "D{d} P{p}{}{direction}",
            if obs.probes.is_empty() { " *" } else { "" }
        );
        let half = (tag.len() as f32 * 4.5 + 6.0).min(width * 0.5);
        let label_x = ((left + right) * 0.5).clamp(half, (width - half).max(half));
        let bounds = [
            (left - 6.0).min(label_x - half).max(0.0),
            (right + 6.0).max(label_x + half).min(width),
        ];
        glyphs.push(SpliceGlyph {
            event,
            edges,
            tag,
            label_x,
            bounds,
        });
    }
    glyphs.sort_by(|a, b| a.bounds[0].total_cmp(&b.bounds[0]));
    let mut rows: Vec<Vec<SpliceGlyph>> = Vec::new();
    let mut ends = BinaryHeap::<Reverse<(usize, usize)>>::new();
    for glyph in glyphs {
        let lane = if let Some(&Reverse((right, i))) = ends.peek()
            && right <= glyph.bounds[0] as usize
        {
            ends.pop();
            i
        } else {
            rows.push(Vec::new());
            rows.len() - 1
        };
        ends.push(Reverse(((glyph.bounds[1] + 4.0).ceil() as usize, lane)));
        rows[lane].push(glyph);
    }
    rows
}
