//! Comparing runs: every change called in any up-to-date run, with what each run says
//! about it. The usual case is several clones of one construct, each sequenced, and the
//! question of which clone is clean or carries the intended change.

use crate::seq::call::{Kind, Level, Status, Variant};
use crate::seq::Run;

#[derive(Clone, Debug, PartialEq)]
pub enum Cell {
    /// Called here: index into the run's variants.
    Called { vi: usize, af: f32, level: Level, status: Status },
    /// Enough reads here, and they agree with the sequence.
    Reference,
    /// Too few reads to say.
    NoData,
}

#[derive(Clone, Debug)]
pub struct Row {
    pub pos: usize,
    pub end: usize,
    pub reference: Vec<u8>,
    pub alt: Vec<u8>,
    pub kind: Kind,
    /// One per compared run, in `Comparison::runs` order.
    pub cells: Vec<Cell>,
}

impl Row {
    /// Runs that call it.
    pub fn called(&self) -> usize {
        self.cells.iter().filter(|c| matches!(c, Cell::Called { .. })).count()
    }
    pub fn change(&self) -> String {
        let s = |b: &[u8]| if b.is_empty() { "-".into() } else { String::from_utf8_lossy(b).into_owned() };
        format!("{}>{}", s(&self.reference), s(&self.alt))
    }
}

pub struct Comparison {
    /// Indices into the document's runs: the up-to-date ones.
    pub runs: Vec<usize>,
    /// Runs left out because the sequence changed since they were aligned.
    pub stale: usize,
    pub rows: Vec<Row>,
}

/// Variants that count: not held back and not rejected. Gaps are coverage, not changes,
/// and show as "no data" instead.
fn counts(v: &Variant) -> bool {
    !v.held() && v.status != Status::Rejected && v.kind != Kind::Gap
}

pub fn compare(runs: &[Run], hash: &str) -> Comparison {
    let fresh: Vec<usize> = (0..runs.len()).filter(|&i| !runs[i].stale(hash)).collect();
    let mut rows: Vec<Row> = Vec::new();
    for &ri in &fresh {
        for v in runs[ri].variants.iter().filter(|v| counts(v)) {
            if !rows.iter().any(|r| r.pos == v.pos && r.reference == v.reference && r.alt == v.alt) {
                rows.push(Row {
                    pos: v.pos,
                    end: v.end(),
                    reference: v.reference.clone(),
                    alt: v.alt.clone(),
                    kind: v.kind,
                    cells: Vec::new(),
                });
            }
        }
    }
    rows.sort_by(|a, b| (a.pos, &a.reference, &a.alt).cmp(&(b.pos, &b.reference, &b.alt)));
    for row in &mut rows {
        row.cells = fresh
            .iter()
            .map(|&ri| {
                let run = &runs[ri];
                let hit = run.variants.iter().enumerate().find(|(_, v)| {
                    v.pos == row.pos && v.reference == row.reference && v.alt == row.alt && v.status != Status::Rejected
                });
                match hit {
                    Some((vi, v)) => Cell::Called { vi, af: v.af(), level: v.level, status: v.status },
                    None if covered(run, row.pos, row.end) => Cell::Reference,
                    None => Cell::NoData,
                }
            })
            .collect();
    }
    Comparison { stale: runs.len() - fresh.len(), runs: fresh, rows }
}

/// Every base of `[pos, end)` (or the two either side of an insertion) has the depth
/// the run calls at.
fn covered(run: &Run, pos: usize, end: usize) -> bool {
    let len = run.coverage.len();
    if len == 0 {
        return false;
    }
    let (a, b) = if end > pos { (pos, end) } else { (pos.saturating_sub(1), (pos + 1).min(len)) };
    let min = run.params.min_depth.max(1);
    (a..b.min(len)).all(|p| run.coverage[p] >= min)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::call::Variant;

    fn snv(pos: usize, r: u8, a: u8, alt_reads: u32, depth: u32) -> Variant {
        Variant {
            pos,
            reference: vec![r],
            alt: vec![a],
            kind: Kind::Snv,
            level: Level::Mutation,
            depth,
            alt_count: alt_reads,
            flags: 0,
            status: Status::Pending,
            note: String::new()
        }
    }

    #[test]
    fn clones_side_by_side() {
        let mut a = crate::seq::tests::empty_run(100);
        let mut b = crate::seq::tests::empty_run(100);
        let mut c = crate::seq::tests::empty_run(100);
        a.coverage = std::sync::Arc::new(vec![30; 100]);
        b.coverage = std::sync::Arc::new(vec![30; 100]);
        // c has no reads past 50.
        c.coverage = std::sync::Arc::new((0..100).map(|p| if p < 50 { 30 } else { 0 }).collect());
        a.variants = vec![snv(10, b'A', b'G', 30, 30), snv(70, b'C', b'T', 29, 30)];
        b.variants = vec![snv(10, b'A', b'G', 28, 30)];
        let mut rejected = snv(20, b'G', b'C', 25, 30);
        rejected.status = Status::Rejected;
        c.variants = vec![rejected];
        for r in [&mut a, &mut b, &mut c] {
            r.ref_hash = "h".into();
        }
        let mut stale = crate::seq::tests::empty_run(100);
        stale.ref_hash = "old".into();
        stale.variants = vec![snv(5, b'T', b'A', 30, 30)];

        let cmp = compare(&[a, b, c, stale], "h");
        assert_eq!(cmp.runs, vec![0, 1, 2]);
        assert_eq!(cmp.stale, 1);
        let pos: Vec<usize> = cmp.rows.iter().map(|r| r.pos).collect();
        assert_eq!(pos, vec![10, 70], "rejected and stale calls are left out");
        assert_eq!(cmp.rows[0].called(), 2);
        assert!(matches!(cmp.rows[0].cells[2], Cell::Reference));
        assert!(matches!(cmp.rows[1].cells[0], Cell::Called { vi: 1, .. }));
        assert!(matches!(cmp.rows[1].cells[1], Cell::Reference));
        assert!(matches!(cmp.rows[1].cells[2], Cell::NoData));
        assert_eq!(cmp.rows[1].change(), "C>T");
    }
}
