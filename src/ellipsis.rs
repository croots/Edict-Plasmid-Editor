//! Text cut short with "…" when it doesn't fit its box, kept to one line.
//!
//! gpui's own `truncate()` (no wrapping, plus an ellipsis) keeps the first size it
//! measures a text at. Flex layout often measures before the width is settled, so the
//! text keeps its full width and is clipped mid-letter at the box's edge instead of
//! shortened. Two ways round that:
//!
//! - [`ellipsized`], a text element that shortens itself when painted, to whatever width
//!   it was given. The one to reach for: a `flex_1` stretch, a name sharing a row with
//!   details that should give way first, a box capped by `max_w`.
//! - [`OneLine::one_line`] on a box of fixed width, such as a table cell whose children
//!   vary: a text clamped to one wrapped line is measured again when its width changes.
//!   In a box whose width flex is still settling it can be measured at the wrong width
//!   and clipped after all, so there use `ellipsized`.

use std::panic::Location;

use gpui::{
    point, px, size, App, AvailableSpace, Bounds, Element, ElementId, GlobalElementId, InspectorElementId, IntoElement,
    LayoutId, Pixels, SharedString, Style, Styled, TextAlign, Window,
};

pub trait OneLine: Styled + Sized {
    fn one_line(self) -> Self {
        self.overflow_hidden().line_clamp(1).text_ellipsis()
    }
}

impl<T: Styled> OneLine for T {}

/// One line of `text` in the inherited text style: as wide as the text where there is
/// room, able to shrink to nothing in a flex row, and ending in "…" when it has shrunk.
pub fn ellipsized(text: impl Into<SharedString>) -> Ellipsized {
    Ellipsized { text: text.into() }
}

pub struct Ellipsized {
    text: SharedString,
}

impl IntoElement for Ellipsized {
    type Element = Self;

    fn into_element(self) -> Self {
        self
    }
}

impl Element for Ellipsized {
    type RequestLayoutState = ();
    type PrepaintState = ();

    fn id(&self) -> Option<ElementId> {
        None
    }

    fn source_location(&self) -> Option<&'static Location<'static>> {
        None
    }

    fn request_layout(
        &mut self,
        _: Option<&GlobalElementId>,
        _: Option<&InspectorElementId>,
        window: &mut Window,
        _: &mut App,
    ) -> (LayoutId, ()) {
        let style = window.text_style();
        let font_size = style.font_size.to_pixels(window.rem_size());
        let line_height = style.line_height.to_pixels(font_size.into(), window.rem_size());
        let full = window.text_system().shape_line(self.text.clone(), font_size, &[style.to_run(self.text.len())], None).width;
        let mut layout = Style::default();
        layout.min_size.width = px(0.0).into();
        layout.flex_shrink = 1.0;
        // Measured fresh each time: as wide as the text, or as the room offered if less.
        let id = window.request_measured_layout(layout, move |known, available, _, _| {
            let room = known.width.or(match available.width {
                AvailableSpace::Definite(w) => Some(w),
                _ => None,
            });
            size(room.map_or(full, |r| full.min(r)), line_height)
        });
        (id, ())
    }

    fn prepaint(&mut self, _: Option<&GlobalElementId>, _: Option<&InspectorElementId>, _: Bounds<Pixels>, _: &mut (), _: &mut Window, _: &mut App) {}

    fn paint(
        &mut self,
        _: Option<&GlobalElementId>,
        _: Option<&InspectorElementId>,
        bounds: Bounds<Pixels>,
        _: &mut (),
        _: &mut (),
        window: &mut Window,
        cx: &mut App,
    ) {
        let style = window.text_style();
        let font_size = style.font_size.to_pixels(window.rem_size());
        let line_height = style.line_height.to_pixels(font_size.into(), window.rem_size());
        let mut runs = vec![style.to_run(self.text.len())];
        let mut line = window.text_system().shape_line(self.text.clone(), font_size, &runs, None);
        // Half a pixel of slack, so rounding doesn't shorten a text that fits.
        if line.width > bounds.size.width + px(0.5) {
            let short = cx.text_system().line_wrapper(style.font(), font_size).truncate_line(self.text.clone(), bounds.size.width, "…", &mut runs);
            line = window.text_system().shape_line(short, font_size, &runs, None);
        }
        let x = match style.text_align {
            TextAlign::Left => bounds.origin.x,
            TextAlign::Center => bounds.origin.x + (bounds.size.width - line.width) / 2.0,
            TextAlign::Right => bounds.right() - line.width,
        };
        let y = bounds.origin.y + (bounds.size.height - line_height) / 2.0;
        line.paint(point(x, y), line_height, window, cx).ok();
    }
}
