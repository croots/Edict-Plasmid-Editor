//! A thin bar along the bottom of a sideways-scrolling area, so content that runs past
//! the edge reads as "there's more" rather than as cut off.
//!
//! Put the scrolling element and the bar in a `relative()` parent; the bar is drawn
//! over the bottom of the scroller and is only there while it has somewhere to scroll.
//! It shows position, not a drag handle: Shift+wheel or a touchpad scrolls the area.

use gpui::{canvas, fill, point, prelude::*, px, size, Bounds, ScrollHandle};

use crate::theme;

const THICKNESS: f32 = 3.0;

pub fn horizontal(handle: &ScrollHandle) -> impl IntoElement {
    let handle = handle.clone();
    canvas(
        |_, _, _| (),
        move |bounds, _, window, _| {
            let max = f32::from(handle.max_offset().width);
            let view = f32::from(handle.bounds().size.width);
            if max <= 0.5 || view <= 0.0 {
                return;
            }
            let x = (-f32::from(handle.offset().x)).clamp(0.0, max);
            let track = f32::from(bounds.size.width);
            let thumb = (track * view / (view + max)).max(24.0).min(track);
            let left = f32::from(bounds.origin.x) + (track - thumb) * x / max;
            let top = f32::from(bounds.origin.y) + f32::from(bounds.size.height) - THICKNESS - 1.0;
            let b = Bounds::new(point(px(left), px(top)), size(px(thumb), px(THICKNESS)));
            window.paint_quad(fill(b, theme::muted_text().opacity(0.45)).corner_radii(px(THICKNESS / 2.0)));
        },
    )
    .absolute()
    .left_0()
    .right_0()
    .bottom_0()
    .h(px(THICKNESS + 2.0))
}
