//! The bits of table every list view shares: fixed-width columns that line up
//! between the header and the rows, and a tick box.

use gpui::{div, prelude::*, px, FontWeight};

use crate::theme;

pub trait Column: Copy {
    /// A fixed width in pixels, or `None` to share out what is left over.
    fn width(self) -> Option<f32>;
    /// Numbers, which line up on the right.
    fn numeric(self) -> bool {
        false
    }
}

/// A cell of column `c`: the same width in the header and every row.
pub fn col(c: impl Column, d: gpui::Div) -> gpui::Div {
    let d = match c.width() {
        Some(w) => d.w(px(w)).flex_none(),
        None => d.flex_1().min_w_0(),
    };
    d.overflow_hidden().whitespace_nowrap().text_ellipsis().when(c.numeric(), |d| d.text_right())
}

/// A table row. Full width: a uniform_list otherwise sizes each row to its content
/// and the flexible columns end in different places.
pub fn table_row() -> gpui::Div {
    div().w_full().flex_none().px_2().flex().flex_row().items_center().gap_2()
}

pub fn table_header() -> gpui::Div {
    table_row()
        .py(px(3.0))
        .text_xs()
        .font_weight(FontWeight::SEMIBOLD)
        .text_color(theme::muted_text())
        .border_b_1()
        .border_color(theme::border())
}

/// A small tick box.
pub fn check(on: bool) -> impl IntoElement {
    div()
        .w(px(12.0))
        .h(px(12.0))
        .flex_none()
        .rounded_sm()
        .border_1()
        .border_color(if on { theme::accent() } else { theme::muted_text() })
        .when(on, |d| d.bg(theme::accent()))
        .flex()
        .items_center()
        .justify_center()
        .text_size(px(9.0))
        .text_color(theme::editor_bg())
        .when(on, |d| d.child("✓"))
}

/// A radio dot, for a choice between a few options.
pub fn radio(on: bool) -> impl IntoElement {
    div()
        .w(px(12.0))
        .h(px(12.0))
        .flex_none()
        .rounded_full()
        .border_1()
        .border_color(if on { theme::accent() } else { theme::muted_text() })
        .flex()
        .items_center()
        .justify_center()
        .when(on, |d| d.child(div().w(px(6.0)).h(px(6.0)).rounded_full().bg(theme::accent())))
}
