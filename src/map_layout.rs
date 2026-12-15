//! Placing SBOL glyphs along a linear or circular backbone.
//!
//! Pure geometry in pixels along the backbone (`u`), no UI. Glyphs that would
//! overlap are pushed into lanes further from the backbone: forward-strand
//! features above (outside the circle), reverse-strand ones below (inside).
//! Lane 0 sits on the backbone and is shared, because centered glyphs such as a
//! CDS straddle it and reach into both sides.

use std::collections::HashMap;

use crate::model::Feature;
use crate::sbol::{Align, Glyph, Sizing};

#[derive(Clone, Debug, PartialEq)]
pub struct Placed {
    pub feature: usize,
    pub glyph: Glyph,
    pub reverse: bool,
    /// Feature extent in bases, `start < end`. On a circular map `end` may exceed the
    /// sequence length when the feature wraps the origin.
    pub start: usize,
    pub end: usize,
    /// The glyph's left edge and width along the backbone.
    pub u0: f32,
    pub w: f32,
    /// The feature's real extent along the backbone (may be narrower than the glyph).
    pub span: (f32, f32),
    pub lane: usize,
}

impl Placed {
    pub fn center(&self) -> f32 {
        self.u0 + self.w / 2.0
    }

    /// Drawn wider than its bases, because they are too few to see.
    fn enlarged(&self) -> bool {
        self.w > self.span.1 - self.span.0 + 0.01
    }
}

pub struct Placement {
    pub items: Vec<Placed>,
    /// Lanes used above (forward) and below (reverse) the backbone, at least 1 each.
    pub fwd_lanes: usize,
    pub rev_lanes: usize,
}

/// The smallest extent covering every segment. On a circular sequence that is the
/// complement of the largest gap between segments, which handles origin-spanning
/// features (stored as `[(0, a), (b, len)]`).
pub fn feature_extent(segments: &[(usize, usize)], len: usize, circular: bool) -> (usize, usize) {
    let start = segments.iter().map(|s| s.0).min().unwrap_or(0);
    let end = segments.iter().map(|s| s.1).max().unwrap_or(0);
    if !circular || segments.len() < 2 {
        return (start, end);
    }
    let mut segs = segments.to_vec();
    segs.sort_unstable();
    // Across the origin. Saturating: a file whose stated length disagrees with its
    // segments (a truncated GenBank) must not take the whole app down with it.
    let mut best_gap = len.saturating_sub(segs[segs.len() - 1].1) + segs[0].0;
    let mut extent = (segs[0].0, segs[segs.len() - 1].1);
    for i in 0..segs.len() - 1 {
        let gap = segs[i + 1].0.saturating_sub(segs[i].1);
        if gap > best_gap {
            best_gap = gap;
            extent = (segs[i + 1].0, segs[i].1 + len);
        }
    }
    extent
}

/// Glyph left edge and width for a feature spanning `[a, b)` pixels.
fn glyph_box(glyph: Glyph, a: f32, b: f32, reverse: bool) -> (f32, f32) {
    let span = b - a;
    match glyph.sizing() {
        Sizing::Span { min } => {
            let w = span.max(min);
            ((a + b) / 2.0 - w / 2.0, w)
        }
        Sizing::FromStart { min } => {
            let w = span.max(min);
            if reverse { (b - w, w) } else { (a, w) }
        }
        Sizing::Point { min, max } => {
            let w = span.clamp(min, max);
            ((a + b) / 2.0 - w / 2.0, w)
        }
    }
}

struct Lanes {
    len: usize,
    circumference: Option<f32>,
    gap: f32,
    /// `[side][lane]` items (by index) occupying it; side 0 forward, 1 reverse.
    sides: [Vec<Vec<usize>>; 2],
}

impl Lanes {
    /// Whether two glyphs can't share a lane. Features with bases in common need `gap`
    /// between their glyphs. Features that merely sit next to each other may touch, and
    /// the overhang of a glyph enlarged to its minimum width may lap over a wider
    /// neighbour drawn to scale. Two enlarged glyphs must not cover each other.
    fn conflict(&self, a: &Placed, b: &Placed) -> bool {
        let c = self.circumference;
        let share_bases = {
            let hit = |sa: usize, sb: usize| a.start + sa < b.end + sb && b.start + sb < a.end + sa;
            hit(0, 0) || c.is_some() && (hit(self.len, 0) || hit(0, self.len))
        };
        let cover = |gap: f32| {
            let hit = |s: f32| a.u0 < b.u0 + b.w + gap + s && b.u0 + s < a.u0 + a.w + gap;
            hit(0.0) || c.is_some_and(|c| hit(-c) || hit(c))
        };
        if share_bases {
            return cover(self.gap);
        }
        let (small, wide) = if a.w <= b.w { (a, b) } else { (b, a) };
        // Rounding can make touching boxes cover each other by a hair.
        cover(-0.01) && !(small.enlarged() && !wide.enlarged())
    }

    fn free(&self, side: usize, lane: usize, it: &Placed, items: &[Placed]) -> bool {
        self.sides[side].get(lane).is_none_or(|l| l.iter().all(|&o| !self.conflict(&items[o], it)))
    }

    fn take(&mut self, side: usize, lane: usize, ix: usize) {
        let lanes = &mut self.sides[side];
        if lanes.len() <= lane {
            lanes.resize(lane + 1, Vec::new());
        }
        lanes[lane].push(ix);
    }
}

/// Place every feature. `px_per_bp` scales bases to pixels along the backbone;
/// `circumference` is `Some` on a circular map so lanes wrap around. `gap` is
/// the minimum spacing between glyphs of features that share bases. Labels don't
/// affect lanes; see [`stack_labels`].
pub fn place(
    features: &[Feature],
    glyphs: &[Option<Glyph>],
    len: usize,
    px_per_bp: f32,
    circumference: Option<f32>,
    gap: f32,
) -> Placement {
    let mut items: Vec<Placed> = features
        .iter()
        .enumerate()
        .filter(|(i, f)| glyphs[*i].is_some() && !f.segments.is_empty())
        .map(|(i, f)| {
            let glyph = glyphs[i].expect("filtered");
            let (start, end) = feature_extent(&f.segments, len, circumference.is_some());
            let reverse = f.strand < 0;
            let span = (start as f32 * px_per_bp, end as f32 * px_per_bp);
            let (u0, w) = glyph_box(glyph, span.0, span.1, reverse);
            Placed { feature: i, glyph, reverse, start, end, u0, w, span, lane: 0 }
        })
        .collect();

    // Widest first: big genes hug the backbone, small sites stack outside them.
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by(|&a, &b| items[b].w.total_cmp(&items[a].w).then(items[a].u0.total_cmp(&items[b].u0)));

    let mut lanes = Lanes { len, circumference, gap, sides: [Vec::new(), Vec::new()] };
    for ix in order {
        let it = &items[ix];
        let side = it.reverse as usize;
        let centered = it.glyph.align() == Align::Centered;
        let mut lane = 0;
        while !(lanes.free(side, lane, it, &items) && (lane > 0 || !centered || lanes.free(1 - side, 0, it, &items))) {
            lane += 1;
        }
        lanes.take(side, lane, ix);
        if lane == 0 && centered {
            lanes.take(1 - side, 0, ix);
        }
        items[ix].lane = lane;
    }

    let fwd_lanes = lanes.sides[0].len().max(1);
    let rev_lanes = lanes.sides[1].len().max(1);
    Placement { items, fwd_lanes, rev_lanes }
}

/// The label row of each item within its own lane, 0 nearest the glyph, so that labels
/// wider than their features don't cover each other. `labels` holds each label's left
/// edge and width, `None` for items without one. A row-0 label sits right over its own
/// glyph, so it also keeps clear of taller glyphs beside it.
pub fn stack_labels(items: &[Placed], labels: &[Option<(f32, f32)>], gap: f32) -> Vec<usize> {
    // Widest first: labels that fit over their own feature stay next to it.
    let mut order: Vec<usize> = (0..items.len()).filter(|&i| labels[i].is_some()).collect();
    order.sort_by(|&a, &b| items[b].w.total_cmp(&items[a].w).then(items[a].u0.total_cmp(&items[b].u0)));
    let mut rows = vec![0; items.len()];
    let mut lanes: HashMap<(bool, usize), Vec<Vec<(f32, f32)>>> = HashMap::new();
    for ix in order {
        let it = &items[ix];
        let Some((x, w)) = labels[ix] else { continue };
        let taken = lanes.entry((it.reverse, it.lane)).or_default();
        let hits = |&(ox, ow): &(f32, f32)| x < ox + ow + gap && ox < x + w + gap;
        let mut row = 0;
        while taken.get(row).is_some_and(|r| r.iter().any(hits)) || row == 0 && under_taller_glyph(items, ix, (x, w)) {
            row += 1;
        }
        if taken.len() <= row {
            taken.resize(row + 1, Vec::new());
        }
        taken[row].push((x, w));
        rows[ix] = row;
    }
    rows
}

/// Whether a label right over the (centered) glyph `ix` would run into a baseline glyph
/// in the same lane, which reaches further from the backbone.
fn under_taller_glyph(items: &[Placed], ix: usize, (x, w): (f32, f32)) -> bool {
    let it = &items[ix];
    // Outside lane 0 every glyph reaches the same height.
    it.lane == 0
        && it.glyph.align() == Align::Centered
        && items.iter().any(|o| {
            o.lane == 0 && o.reverse == it.reverse && o.glyph.align() == Align::Baseline && x < o.u0 + o.w && o.u0 < x + w
        })
}

/// A "nice" tick spacing (1, 2 or 5 × 10ⁿ bases) giving roughly `target` ticks.
pub fn tick_step(len: usize, target: usize) -> usize {
    let raw = (len as f64 / target.max(1) as f64).max(1.0);
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * mag).find(|&s| s >= raw).unwrap_or(10.0 * mag);
    step as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    fn feat(kind: &str, segments: Vec<(usize, usize)>, strand: i8) -> Feature {
        Feature { kind: kind.into(), label: kind.into(), segments, strand, source: None }
    }

    fn glyphs(fs: &[Feature]) -> Vec<Option<Glyph>> {
        fs.iter().map(|f| Some(Glyph::classify(&f.kind, None))).collect()
    }

    #[test]
    fn extent_of_origin_spanning_feature() {
        assert_eq!(feature_extent(&[(0, 100), (900, 1000)], 1000, true), (900, 1100));
        assert_eq!(feature_extent(&[(0, 100), (900, 1000)], 1000, false), (0, 1000));
        // A spliced gene keeps its natural extent.
        assert_eq!(feature_extent(&[(100, 200), (300, 400)], 1000, true), (100, 400));
    }

    #[test]
    fn overlapping_cds_stack_on_their_own_strand() {
        let fs = vec![feat("CDS", vec![(0, 500)], 1), feat("CDS", vec![(100, 300)], 1), feat("CDS", vec![(600, 900)], 1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, None, 2.0);
        let lane = |i: usize| p.items.iter().find(|it| it.feature == i).unwrap().lane;
        assert_eq!((lane(0), lane(1), lane(2)), (0, 1, 0));
        assert_eq!(p.fwd_lanes, 2);
    }

    #[test]
    fn centered_glyphs_share_the_backbone_across_strands() {
        // Forward and reverse CDS over the same bases cannot both straddle the backbone.
        let fs = vec![feat("CDS", vec![(0, 500)], 1), feat("CDS", vec![(100, 400)], -1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, None, 2.0);
        assert_eq!(p.items[0].lane, 0);
        assert_eq!(p.items[1].lane, 1);
        assert!(p.items[1].reverse);
        // A promoter sits above the backbone, so a reverse CDS beneath it is fine.
        let fs = vec![feat("promoter", vec![(0, 50)], 1), feat("terminator", vec![(0, 50)], -1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, None, 2.0);
        assert_eq!((p.items[0].lane, p.items[1].lane), (0, 0));
    }

    #[test]
    fn circular_lanes_wrap_around_the_origin() {
        let fs = vec![feat("CDS", vec![(0, 100), (900, 1000)], 1), feat("CDS", vec![(20, 60)], 1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, Some(1000.0), 2.0);
        assert_eq!((p.items[0].start, p.items[0].end), (900, 1100));
        assert_eq!(p.items[1].lane, 1, "the wrapped CDS covers bases 20-60");
    }

    fn lanes(fs: &[Feature], k: f32, circumference: Option<f32>) -> Vec<usize> {
        place(fs, &glyphs(fs), 1000, k, circumference, 4.0).items.iter().map(|it| it.lane).collect()
    }

    #[test]
    fn adjacent_features_share_a_lane() {
        let fs = vec![feat("CDS", vec![(100, 333)], 1), feat("misc_feature", vec![(333, 400)], 1), feat("CDS", vec![(400, 700)], -1)];
        for k in [0.37, 1.0, 2.9] {
            assert_eq!(lanes(&fs, k, None), [0, 0, 0]);
            assert_eq!(lanes(&fs, k, Some(1000.0 * k)), [0, 0, 0]);
        }
        // Sharing a single base is an overlap.
        let fs = vec![feat("CDS", vec![(100, 333)], 1), feat("CDS", vec![(332, 400)], 1)];
        assert_eq!(lanes(&fs, 1.0, None), [0, 1]);
        // Meeting at the origin of a circle.
        let fs = vec![feat("CDS", vec![(0, 300)], 1), feat("CDS", vec![(700, 1000)], 1)];
        assert_eq!(lanes(&fs, 0.37, Some(370.0)), [0, 0]);
    }

    #[test]
    fn enlarged_glyphs_lap_over_wide_neighbours_but_not_each_other() {
        // The RBS covers 4 px but is drawn 12 px wide, between two long features.
        let fs = vec![feat("promoter", vec![(0, 100)], 1), feat("RBS", vec![(100, 104)], 1), feat("CDS", vec![(104, 500)], 1)];
        assert_eq!(lanes(&fs, 1.0, None), [0, 0, 0]);
        let fs = vec![feat("RBS", vec![(100, 104)], 1), feat("RBS", vec![(104, 108)], 1)];
        assert_eq!(lanes(&fs, 1.0, None), [0, 1]);
    }

    #[test]
    fn wide_labels_stack_without_moving_features() {
        let fs = vec![feat("CDS", vec![(0, 30)], 1), feat("CDS", vec![(30, 60)], 1), feat("CDS", vec![(500, 530)], 1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, None, 4.0);
        assert!(p.items.iter().all(|it| it.lane == 0));
        let labels: Vec<_> = p.items.iter().map(|it| Some((it.center() - 40.0, 80.0))).collect();
        assert_eq!(stack_labels(&p.items, &labels, 6.0), [0, 1, 0]);
        assert_eq!(stack_labels(&p.items, &[labels[0], None, None], 6.0), [0, 0, 0]);
        // A CDS label wider than the CDS clears the promoter standing next to it.
        let fs = vec![feat("promoter", vec![(0, 30)], 1), feat("CDS", vec![(30, 60)], 1)];
        let p = place(&fs, &glyphs(&fs), 1000, 1.0, None, 4.0);
        assert_eq!(stack_labels(&p.items, &[None, Some((5.0, 80.0))], 6.0), [0, 1]);
    }

    #[test]
    fn nice_ticks() {
        assert_eq!(tick_step(2686, 10), 500);
        assert_eq!(tick_step(48502, 10), 5000);
        assert_eq!(tick_step(100, 10), 10);
        assert_eq!(tick_step(5, 10), 1);
    }
}
