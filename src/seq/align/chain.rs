//! Chaining: collinear runs of seed anchors, by DP over anchors sorted by reference
//! position (the minimap2 recurrence: each anchor adds the new bases it covers and pays a
//! gap cost that grows with the difference between its read and reference gaps).

/// An exact k-mer match: reference start and read start (in the coordinates of the read
/// strand being chained, so reverse-strand reads use their reverse complement).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Anchor {
    pub r: u32,
    pub q: u32,
}

#[derive(Clone, Debug)]
pub struct Chain {
    pub score: i32,
    /// Sorted by reference (and so read) position.
    pub anchors: Vec<Anchor>,
}

impl Chain {
    pub fn ref_span(&self, k: u32) -> (u32, u32) {
        (self.anchors[0].r, self.anchors.last().unwrap().r + k)
    }
    pub fn query_span(&self, k: u32) -> (u32, u32) {
        (self.anchors[0].q, self.anchors.last().unwrap().q + k)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ChainParams {
    pub k: u32,
    /// Largest gap between consecutive anchors, on either sequence.
    pub max_gap: u32,
    /// Largest difference between the read and reference gaps: a bigger indel splits the
    /// chain, and the two halves become separate (supplementary) hits.
    pub max_indel: u32,
    /// How many earlier anchors each anchor considers as predecessors.
    pub lookback: usize,
    pub min_score: i32,
    pub min_anchors: usize,
}

fn gap_cost(l: u32, k: u32) -> f32 {
    if l == 0 {
        0.0
    } else {
        0.01 * k as f32 * l as f32 + 0.5 * (l as f32).log2()
    }
}

/// Chain `anchors` (all from one read strand). Returns chains best first; every anchor is
/// in at most one chain.
pub fn chain(anchors: &mut Vec<Anchor>, p: &ChainParams) -> Vec<Chain> {
    anchors.sort_unstable();
    anchors.dedup();
    let n = anchors.len();
    if n == 0 {
        return Vec::new();
    }
    let k = p.k;
    let mut f = vec![0f32; n];
    let mut prev = vec![usize::MAX; n];
    for i in 0..n {
        let ai = anchors[i];
        let mut best = k as f32;
        let mut from = usize::MAX;
        let stop = i.saturating_sub(p.lookback);
        for j in (stop..i).rev() {
            let aj = anchors[j];
            let dr = ai.r - aj.r;
            if dr > p.max_gap {
                break;
            }
            if dr == 0 || ai.q <= aj.q {
                continue;
            }
            let dq = ai.q - aj.q;
            if dq > p.max_gap {
                continue;
            }
            let l = dr.abs_diff(dq);
            if l > p.max_indel {
                continue;
            }
            let s = f[j] + dr.min(dq).min(k) as f32 - gap_cost(l, k);
            if s > best {
                best = s;
                from = j;
            }
        }
        f[i] = best;
        prev[i] = from;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| f[b].total_cmp(&f[a]));
    let mut used = vec![false; n];
    let mut chains = Vec::new();
    for &end in &order {
        if used[end] {
            continue;
        }
        let mut members = Vec::new();
        let mut i = end;
        let mut base = 0.0;
        loop {
            used[i] = true;
            members.push(anchors[i]);
            let j = prev[i];
            if j == usize::MAX {
                break;
            }
            if used[j] {
                base = f[j];
                break;
            }
            i = j;
        }
        let score = (f[end] - base).round() as i32;
        if score >= p.min_score && members.len() >= p.min_anchors {
            members.reverse();
            chains.push(Chain { score, anchors: members });
        }
    }
    chains.sort_by(|a, b| b.score.cmp(&a.score));
    chains
}

#[cfg(test)]
mod tests {
    use super::*;

    const P: ChainParams =
        ChainParams { k: 15, max_gap: 5000, max_indel: 500, lookback: 50, min_score: 40, min_anchors: 3 };

    #[test]
    fn collinear_anchors_form_one_chain() {
        let mut a: Vec<Anchor> = (0..20).map(|i| Anchor { r: 1000 + i * 10, q: i * 10 }).collect();
        // A 5 bp deletion in the read halfway along, and some noise elsewhere.
        for x in a.iter_mut().skip(10) {
            x.q -= 5;
        }
        a.push(Anchor { r: 50_000, q: 30 });
        a.push(Anchor { r: 7, q: 150 });
        let c = chain(&mut a, &P);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].anchors.len(), 20);
        assert_eq!(c[0].ref_span(15), (1000, 1205));
    }

    #[test]
    fn a_large_deletion_splits_the_chain() {
        let mut a: Vec<Anchor> = (0..10).map(|i| Anchor { r: i * 10, q: i * 10 }).collect();
        a.extend((10..20).map(|i| Anchor { r: 3000 + i * 10, q: i * 10 }));
        let p = ChainParams { max_indel: 100, ..P };
        let c = chain(&mut a, &p);
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].query_span(15).0.min(c[1].query_span(15).0), 0);
    }
}
