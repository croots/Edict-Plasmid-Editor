//! A pileup around a variant: the reference across the top, then a row per read, with
//! matches as a quiet bar and only the differences drawn: mismatched bases in their
//! colour, deletions as a line, insertions as a caret.

use std::sync::Arc;

use gpui::{fill, point, px, size, App, Bounds, Pixels, Window};

use super::base_colour;
use crate::editor::paint_text;
use crate::seq::align::cigar::Op;
use crate::seq::align::revcomp;
use crate::seq::reads::pair_key;
use crate::seq::RunData;
use crate::theme;

pub const ROW_H: f32 = 7.0;
const HEADER_H: f32 = 30.0;
/// Most rows drawn: reads that don't fit are counted.
pub const MAX_ROWS: usize = 60;

pub fn height(data: &RunData, a: usize, b: usize) -> f32 {
    let l = layout(data, a, b);
    HEADER_H + l.rows.len() as f32 * (ROW_H + 1.0) + if l.hidden > 0 { 18.0 } else { 4.0 }
}

/// Reads packed into rows: each row holds reads that don't overlap, and the two mates
/// of a pair share a row, joined by a line.
pub struct Layout {
    /// Each row's units; a unit is one read's hits, or both mates' hits, by start.
    pub rows: Vec<Vec<Vec<(usize, usize, isize)>>>,
    /// Reads that didn't fit in `MAX_ROWS`.
    pub hidden: usize,
}

fn span(data: &RunData, &(ri, hi, shift): &(usize, usize, isize)) -> (isize, isize) {
    let h = &data.hits[ri][hi];
    (h.ref_start as isize + shift, h.ref_end as isize + shift)
}

pub fn layout(data: &RunData, a: usize, b: usize) -> Layout {
    let hits = data.spans.overlapping(a, b);
    // Group mates by the name they share.
    let mut units: Vec<Vec<(usize, usize, isize)>> = Vec::new();
    let mut by_pair: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for h in hits {
        let read = &data.reads[h.0];
        if read.mate > 0 {
            let key = pair_key(&read.name);
            if let Some(&u) = by_pair.get(key) {
                units[u].push(h);
                continue;
            }
            by_pair.insert(key, units.len());
        }
        units.push(vec![h]);
    }
    for u in &mut units {
        u.sort_by_key(|h| span(data, h).0);
    }
    let extent = |u: &[(usize, usize, isize)]| {
        let s = span(data, &u[0]).0;
        let e = u.iter().map(|h| span(data, h).1).max().unwrap_or(s);
        // Clipped to the window, so reads far off either side don't push others down.
        (s.max(a as isize), e.min(b as isize))
    };
    units.sort_by_key(|u| extent(u).0);
    let extents: Vec<(isize, isize)> = units.iter().map(|u| extent(u)).collect();
    let mut rows: Vec<Vec<Vec<(usize, usize, isize)>>> = Vec::new();
    let mut hidden = 0;
    for (u, r) in units.into_iter().zip(pack(&extents, MAX_ROWS)) {
        match r {
            Some(r) if r < rows.len() => rows[r].push(u),
            Some(_) => rows.push(vec![u]),
            None => hidden += u.len(),
        }
    }
    Layout { rows, hidden }
}

/// The row for each span, sorted by start: the first row it fits in with a column to
/// spare, or a new one, or none past `max` rows.
fn pack(spans: &[(isize, isize)], max: usize) -> Vec<Option<usize>> {
    let mut ends: Vec<isize> = Vec::new();
    spans
        .iter()
        .map(|&(s, e)| match ends.iter().position(|&end| end < s) {
            Some(r) => {
                ends[r] = e;
                Some(r)
            }
            None if ends.len() < max => {
                ends.push(e);
                Some(ends.len() - 1)
            }
            None => None,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn packs_reads_into_rows() {
        let spans = [(0, 10), (5, 15), (11, 20), (10, 12), (16, 30), (21, 25)];
        let rows = super::pack(&spans, 2);
        // (11, 20) fits after (0, 10) with a column between; (10, 12) touches both.
        assert_eq!(rows, vec![Some(0), Some(1), Some(0), None, Some(1), Some(0)]);
    }
}

/// The window shown for a variant: `cols` columns centred on it.
pub fn window_for(pos: usize, end: usize, cols: usize, len: usize) -> (usize, usize) {
    let mid = (pos + end.max(pos + 1)) / 2;
    let a = mid.saturating_sub(cols / 2);
    let b = (a + cols).min(len);
    (b.saturating_sub(cols), b)
}

#[allow(clippy::too_many_arguments)]
pub fn paint(
    bounds: Bounds<Pixels>,
    data: &Arc<RunData>,
    reference: &[u8],
    a: usize,
    b: usize,
    pos: usize,
    end: usize,
    window: &mut Window,
    cx: &mut App,
) {
    if b <= a {
        return;
    }
    let (x0, y0) = (f32::from(bounds.origin.x), f32::from(bounds.origin.y));
    let w = f32::from(bounds.size.width);
    let cw = w / (b - a) as f32;
    let col_x = |r: isize| x0 + (r - a as isize) as f32 * cw;
    let muted = theme::muted_text();

    // The variant's columns.
    let (va, vb) = (pos.max(a), end.max(pos + 1).min(b));
    if vb > va {
        let band = Bounds::new(
            point(px(col_x(va as isize)), px(y0)),
            size(px((vb - va) as f32 * cw), px(f32::from(bounds.size.height))),
        );
        window.paint_quad(fill(band, theme::selection()));
    }

    // Reference letters if they fit, else a ruler of ticks.
    let letters = cw >= 7.0;
    for r in a..b {
        let x = col_x(r as isize);
        if letters {
            let base = reference[r].to_ascii_uppercase();
            paint_text(
                (base as char).to_string(),
                x + cw / 2.0 - 3.5,
                y0 + 2.0,
                11.0,
                13.0,
                base_colour(base),
                window,
                cx,
            );
        }
        if (r + 1) % 10 == 0 {
            paint_text(crate::editor::thousands(r + 1), x, y0 + 15.0, 9.0, 11.0, muted, window, cx);
        }
    }

    let layout = layout(data, a, b);
    let mut y = y0 + HEADER_H;
    let row = |rect: Bounds<Pixels>, colour, window: &mut Window| window.paint_quad(fill(rect, colour));
    let clip = |r: isize| r >= a as isize && r < b as isize;
    for units in &layout.rows {
        for unit in units {
            // Mates joined by a thin line across the insert between them.
            for pair in unit.windows(2) {
                let (l, r) = (span(data, &pair[0]).1.max(a as isize), span(data, &pair[1]).0.min(b as isize));
                if r > l {
                    let rect = Bounds::new(point(px(col_x(l)), px(y + ROW_H / 2.0 - 0.5)), size(px((r - l) as f32 * cw), px(1.0)));
                    row(rect, theme::muted_text().opacity(0.35), window);
                }
            }
            for &(ri, hi, shift) in unit {
                let hit = &data.hits[ri][hi];
                let read = &data.reads[ri];
                let q = if hit.reverse { revcomp(&read.seq) } else { read.seq.clone() };
                let bar = if hit.reverse {
                    theme::muted_text().opacity(0.28)
                } else {
                    theme::muted_text().opacity(0.42)
                };
                let mut r = hit.ref_start as isize + shift;
                let mut i = 0usize;
                let len = reference.len() as isize;
                for &(op, n) in hit.cigar.ops() {
                    let n = n as usize;
                    match op {
                        Op::Match | Op::Mismatch => {
                            for _ in 0..n {
                                if clip(r) {
                                    let x = col_x(r);
                                    let refb = reference[(r.rem_euclid(len)) as usize].to_ascii_uppercase();
                                    let qb = q.get(i).copied().unwrap_or(b'N').to_ascii_uppercase();
                                    let colour = if qb == refb { bar } else { base_colour(qb) };
                                    row(Bounds::new(point(px(x), px(y)), size(px(cw.max(1.0)), px(ROW_H))), colour, window);
                                }
                                r += 1;
                                i += 1;
                            }
                        }
                        Op::Del => {
                            for _ in 0..n {
                                if clip(r) {
                                    let x = col_x(r);
                                    row(
                                        Bounds::new(point(px(x), px(y + ROW_H / 2.0 - 0.5)), size(px(cw.max(1.0)), px(1.0))),
                                        theme::text(),
                                        window,
                                    );
                                }
                                r += 1;
                            }
                        }
                        Op::Ins => {
                            if clip(r) {
                                let x = col_x(r);
                                row(
                                    Bounds::new(point(px(x - 1.0), px(y - 1.0)), size(px(2.0), px(ROW_H + 2.0))),
                                    theme::terminal_palette()[5],
                                    window,
                                );
                            }
                            i += n;
                        }
                        Op::SoftClip => i += n,
                    }
                }
            }
        }
        y += ROW_H + 1.0;
    }
    if layout.hidden > 0 {
        paint_text(
            format!("… and {} more reads", crate::editor::thousands(layout.hidden)),
            x0 + 4.0,
            y + 2.0,
            10.5,
            13.0,
            muted,
            window,
            cx,
        );
    }
}
