//! The Sequencing pane: import Sanger traces or Illumina / nanopore reads, align them
//! to the document, review the called variants against chromatograms or a pileup, and
//! apply them, mark them as features, or export them.
//!
//! The analysis itself lives in [`crate::seq`]; this module is the UI around it.

pub mod compare;
pub mod import;
pub mod pileup_view;
pub mod traces;
pub mod view;

use gpui::Hsla;

use crate::model::Document;
use crate::seq::call::{Kind, Level, Status};
use crate::theme;

pub use view::SequencingView;

/// How a variant shows in the sequence and map views.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MarkKind {
    Mutation,
    Mixed,
    Gap,
    /// Accepted (or applied) in review.
    Accepted,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mark {
    pub start: usize,
    /// `start == end` for an insertion before `start`.
    pub end: usize,
    pub kind: MarkKind,
}

/// Variants of every visible, up-to-date run, to mark in the sequence and map views:
/// not rejected, not held back by the caller, ordered by position.
pub fn marks(doc: &Document) -> Vec<Mark> {
    if doc.runs.is_empty() {
        return Vec::new();
    }
    let hash = doc.ref_hash();
    let len = doc.len();
    let mut out: Vec<Mark> = doc
        .runs
        .iter()
        .filter(|r| r.visible && !r.stale(&hash))
        .flat_map(|r| r.variants.iter())
        .filter(|v| v.status != Status::Rejected && v.status != Status::Applied && !v.held())
        .filter(|v| v.pos <= len)
        .map(|v| Mark {
            start: v.pos,
            end: v.end().min(len),
            kind: match (v.status, v.kind, v.level) {
                (Status::Accepted, _, _) => MarkKind::Accepted,
                (_, Kind::Gap, _) => MarkKind::Gap,
                (_, _, Level::Mixed) => MarkKind::Mixed,
                _ => MarkKind::Mutation,
            },
        })
        .collect();
    out.sort_by_key(|m| (m.start, m.end));
    out
}

pub fn colour(kind: MarkKind) -> Hsla {
    let p = theme::terminal_palette();
    match kind {
        MarkKind::Mutation => p[1],
        MarkKind::Mixed => p[3],
        MarkKind::Gap => theme::muted_text(),
        MarkKind::Accepted => p[2],
    }
}

/// Colours of A, C, G, T in traces and pileups (the usual green, blue, black, red,
/// with the theme's text colour standing in for black).
pub fn base_colours() -> [Hsla; 4] {
    let p = theme::terminal_palette();
    [p[2], p[4], theme::text(), p[1]]
}

pub fn base_colour(b: u8) -> Hsla {
    match b.to_ascii_uppercase() {
        b'A' => base_colours()[0],
        b'C' => base_colours()[1],
        b'G' => base_colours()[2],
        b'T' => base_colours()[3],
        _ => theme::muted_text(),
    }
}

/// "1.2 MB".
pub fn megabytes(bytes: u64) -> String {
    let mb = bytes as f64 / (1024.0 * 1024.0);
    if mb < 0.1 {
        format!("{} KB", bytes.div_ceil(1024))
    } else if mb < 10.0 {
        format!("{mb:.1} MB")
    } else {
        format!("{mb:.0} MB")
    }
}
