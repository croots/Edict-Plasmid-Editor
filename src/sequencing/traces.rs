//! Chromatograms around a variant: one lane per Sanger trace that covers it, drawn in
//! the reference's orientation (reverse reads flipped and complemented), with the
//! reference above each call and the variant's column highlighted.

use std::sync::Arc;

use gpui::{fill, point, px, size, App, Bounds, Hsla, PathBuilder, Pixels, Window};

use super::base_colour;
use crate::editor::paint_text;
use crate::seq::align::complement;
use crate::seq::call::walk_trace;
use crate::seq::RunData;
use crate::theme;

pub const LANE_H: f32 = 112.0;
/// Reference bases either side of the variant.
const FLANK: usize = 10;

/// The traces covering `[pos, end)` (at least `pos`), by index into `data.traces`.
pub fn covering(data: &RunData, len: usize, pos: usize, end: usize) -> Vec<usize> {
    let end = end.max(pos + 1);
    let mut out = Vec::new();
    for (i, t) in data.traces.iter().enumerate() {
        let Some(hit) = &t.hit else { continue };
        let covers = |p: usize| {
            let (s, e) = (hit.ref_start, hit.ref_end);
            (p >= s && p < e) || (e > len && p + len >= s && p + len < e)
        };
        if covers(pos) || covers(end - 1) {
            out.push(i);
        }
    }
    out
}

/// One lane's calls in the window: (reference position or None for an insertion, call
/// index into the trace as sequenced).
fn calls_in_window(data: &RunData, ti: usize, len: usize, a: usize, b: usize) -> Vec<(Option<usize>, Option<usize>)> {
    let t = &data.traces[ti];
    let Some(hit) = &t.hit else { return Vec::new() };
    let at = crate::seq::call::AlignedTrace { trace: &t.trace, trim: t.trim, hit };
    let inside = |p: usize| p >= a && p < b;
    let mut out = Vec::new();
    walk_trace(&at, len, |r, call, ins| {
        if !inside(r) {
            return;
        }
        for &c in ins {
            out.push((None, Some(c)));
        }
        out.push((Some(r), call));
    });
    out
}

pub fn paint(
    bounds: Bounds<Pixels>,
    data: &Arc<RunData>,
    reference: &[u8],
    lanes: &[usize],
    pos: usize,
    end: usize,
    window: &mut Window,
    cx: &mut App,
) {
    let len = reference.len();
    if len == 0 {
        return;
    }
    let (x0, y0) = (f32::from(bounds.origin.x), f32::from(bounds.origin.y));
    let w = f32::from(bounds.size.width);
    let a = pos.saturating_sub(FLANK);
    let b = (end.max(pos + 1) + FLANK).min(len);
    for (lane, &ti) in lanes.iter().enumerate() {
        let top = y0 + lane as f32 * LANE_H;
        paint_lane(data, ti, reference, a, b, pos, end, x0, top, w, window, cx);
    }
}

#[allow(clippy::too_many_arguments)]
fn paint_lane(
    data: &RunData,
    ti: usize,
    reference: &[u8],
    a: usize,
    b: usize,
    pos: usize,
    end: usize,
    x0: f32,
    top: f32,
    w: f32,
    window: &mut Window,
    cx: &mut App,
) {
    let len = reference.len();
    let t = &data.traces[ti];
    let Some(hit) = &t.hit else { return };
    let reverse = hit.reverse;
    let trace = &t.trace;
    let calls = calls_in_window(data, ti, len, a, b);
    let label_h = 14.0;
    let muted = theme::muted_text();
    let name = format!("{}{}", t.file, if reverse { "  (reverse)" } else { "" });
    paint_text(name, x0 + 4.0, top + 1.0, 10.5, label_h, muted, window, cx);
    let peaks: Vec<u32> = calls.iter().filter_map(|c| c.1).filter_map(|i| trace.peaks.get(i).copied()).collect();
    let (Some(&lo), Some(&hi)) = (peaks.iter().min(), peaks.iter().max()) else {
        paint_text("No calls here".into(), x0 + 4.0, top + label_h + 4.0, 11.0, 14.0, muted, window, cx);
        return;
    };
    // A little room beyond the outer peaks.
    let pad = ((hi - lo) / (calls.len().max(2) as u32)).max(6);
    let (s_lo, s_hi) = (lo.saturating_sub(pad) as f32, (hi + pad) as f32);
    let n_scans = trace.channels[0].len();
    let x_of = |s: f32| {
        let f = (s - s_lo) / (s_hi - s_lo).max(1.0);
        x0 + if reverse { (1.0 - f) * w } else { f * w }
    };
    let ref_y = top + label_h;
    let call_y = ref_y + 13.0;
    let plot_top = call_y + 15.0;
    let plot_bot = top + LANE_H - 6.0;
    let plot_h = plot_bot - plot_top;

    // Highlight the variant's calls.
    let in_variant = |r: usize| if end > pos { r >= pos && r < end } else { r == pos };
    for (r, c) in &calls {
        let hl = match r {
            Some(r) => in_variant(*r),
            None => end == pos,
        };
        if let (true, Some(i)) = (hl, c) {
            if let Some(&p) = trace.peaks.get(*i) {
                let x = x_of(p as f32);
                let half = (w / calls.len().max(1) as f32 / 2.0).max(4.0);
                let band = Bounds::new(point(px(x - half), px(ref_y)), size(px(half * 2.0), px(plot_bot - ref_y)));
                window.paint_quad(fill(band, theme::selection()));
            }
        }
    }

    // Peak height over the window, for scaling.
    let (sa, sb) = (s_lo as usize, (s_hi as usize).min(n_scans));
    let max = (0..4).flat_map(|c| trace.channels[c][sa.min(sb)..sb].iter().copied()).max().unwrap_or(1).max(1) as f32;
    for c in 0..4 {
        // Reverse reads read the complementary channel.
        let base = if reverse { complement(b"ACGT"[c]) } else { b"ACGT"[c] };
        let mut path = PathBuilder::stroke(px(1.2));
        let step = ((sb - sa) as f32 / w).max(1.0) as usize;
        let mut first = true;
        let mut s = sa;
        while s < sb {
            let v = trace.channels[c][s].max(0) as f32 / max;
            let p = point(px(x_of(s as f32)), px(plot_bot - v * plot_h));
            if first {
                path.move_to(p);
                first = false;
            } else {
                path.line_to(p);
            }
            s += step;
        }
        if let Ok(path) = path.build() {
            window.paint_path(path, base_colour(base));
        }
    }

    // Reference above, calls below it, at each call's peak.
    for (r, c) in &calls {
        let Some(i) = c else {
            // A deletion in the read: the reference base, struck through by a dash.
            continue;
        };
        let Some(&p) = trace.peaks.get(*i) else { continue };
        let x = x_of(p as f32) - 3.5;
        let call = trace.bases.get(*i).copied().unwrap_or(b'N');
        let call = if reverse { complement(call) } else { call };
        let qual = trace.quals.get(*i).copied().unwrap_or(0);
        if let Some(r) = r {
            let rb = reference[*r].to_ascii_uppercase();
            paint_text((rb as char).to_string(), x, ref_y, 11.0, 13.0, muted, window, cx);
        }
        let colour: Hsla = if r.is_some_and(|r| reference[r].eq_ignore_ascii_case(&call)) { base_colour(call) } else { theme::error() };
        let colour = if qual > 0 && qual < 20 { colour.opacity(0.55) } else { colour };
        paint_text((call as char).to_string(), x, call_y, 11.0, 13.0, colour, window, cx);
    }
    // Deletions: a dash where the reference has a base the read lacks.
    for (k, (r, c)) in calls.iter().enumerate() {
        let (Some(r), None) = (r, c) else { continue };
        // Between its neighbours' peaks.
        let before = calls[..k].iter().rev().find_map(|(_, c)| c.and_then(|i| trace.peaks.get(i)).map(|&p| x_of(p as f32)));
        let after = calls[k + 1..].iter().find_map(|(_, c)| c.and_then(|i| trace.peaks.get(i)).map(|&p| x_of(p as f32)));
        let x = match (before, after) {
            (Some(l), Some(h)) => (l + h) / 2.0,
            (Some(v), None) | (None, Some(v)) => v,
            _ => continue,
        };
        let rb = reference[*r].to_ascii_uppercase();
        paint_text((rb as char).to_string(), x - 3.5, ref_y, 11.0, 13.0, muted, window, cx);
        paint_text("–".into(), x - 3.5, call_y, 11.0, 13.0, theme::error(), window, cx);
    }

    let base = Bounds::new(point(px(x0), px(plot_bot)), size(px(w), px(1.0)));
    window.paint_quad(fill(base, theme::border()));
}
