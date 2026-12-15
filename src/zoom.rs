//! A wrapper element that zooms a pane's whole subtree, the way a browser zooms a
//! page: everything sized in rems (text, padding, gaps, inputs) scales with the
//! factor, and Ctrl+wheel over the pane reports zoom steps to its owner. Sizes
//! given in absolute pixels do not scale; panes multiply those by the factor.

use std::rc::Rc;

use gpui::{
    AnyElement, App, Bounds, DispatchPhase, Element, ElementId, GlobalElementId, Hitbox, HitboxBehavior,
    InspectorElementId, IntoElement, LayoutId, Pixels, ScrollDelta, ScrollWheelEvent, Window,
};

/// The smallest and largest zoom factors, and one keyboard step.
pub const MIN: f32 = 0.6;
pub const MAX: f32 = 2.0;
pub const STEP: f32 = 0.1;

/// Clamp a factor into range, rounded to a whole step so repeated steps don't drift.
pub fn snap(z: f32) -> f32 {
    ((z / STEP).round() * STEP).clamp(MIN, MAX)
}

type OnZoom = Rc<dyn Fn(f32, &mut Window, &mut App)>;

pub struct Zoomed {
    factor: f32,
    child: AnyElement,
    on_zoom: Option<OnZoom>,
}

/// Lay `child` out and paint it with the rem size scaled by `factor`.
pub fn zoomed(factor: f32, child: impl IntoElement) -> Zoomed {
    Zoomed { factor, child: child.into_any_element(), on_zoom: None }
}

impl Zoomed {
    /// Called with a number of zoom steps (positive to enlarge; fractional from a
    /// touchpad) when the wheel turns with Ctrl held over the pane. The wheel event
    /// is consumed, so scroll areas inside don't also scroll.
    pub fn on_zoom(mut self, f: impl Fn(f32, &mut Window, &mut App) + 'static) -> Self {
        self.on_zoom = Some(Rc::new(f));
        self
    }

    fn rem(&self, window: &Window) -> Pixels {
        window.rem_size() * self.factor
    }
}

impl IntoElement for Zoomed {
    type Element = Self;
    fn into_element(self) -> Self {
        self
    }
}

impl Element for Zoomed {
    type RequestLayoutState = ();
    type PrepaintState = Option<Hitbox>;

    fn id(&self) -> Option<ElementId> {
        None
    }

    fn source_location(&self) -> Option<&'static std::panic::Location<'static>> {
        None
    }

    fn request_layout(&mut self, _: Option<&GlobalElementId>, _: Option<&InspectorElementId>, window: &mut Window, cx: &mut App) -> (LayoutId, ()) {
        let rem = self.rem(window);
        let id = window.with_rem_size(Some(rem), |window| self.child.request_layout(window, cx));
        (id, ())
    }

    fn prepaint(&mut self, _: Option<&GlobalElementId>, _: Option<&InspectorElementId>, bounds: Bounds<Pixels>, _: &mut (), window: &mut Window, cx: &mut App) -> Option<Hitbox> {
        // Inserted before the children, so anything the pane draws over itself (a
        // dialog, a menu) sits above it and keeps Ctrl+wheel from zooming through it.
        let hitbox = self.on_zoom.is_some().then(|| window.insert_hitbox(bounds, HitboxBehavior::Normal));
        let rem = self.rem(window);
        window.with_rem_size(Some(rem), |window| self.child.prepaint(window, cx));
        hitbox
    }

    fn paint(&mut self, _: Option<&GlobalElementId>, _: Option<&InspectorElementId>, _: Bounds<Pixels>, _: &mut (), hitbox: &mut Option<Hitbox>, window: &mut Window, cx: &mut App) {
        let rem = self.rem(window);
        window.with_rem_size(Some(rem), |window| self.child.paint(window, cx));
        let (Some(on_zoom), Some(hitbox)) = (self.on_zoom.clone(), hitbox.clone()) else { return };
        // Capture phase, so Ctrl+wheel zooms instead of scrolling whatever is under
        // the pointer.
        window.on_mouse_event(move |ev: &ScrollWheelEvent, phase, window, cx| {
            if phase != DispatchPhase::Capture || !(ev.modifiers.control || ev.modifiers.platform) || !hitbox.should_handle_scroll(window) {
                return;
            }
            // A notched wheel moves whole lines (a step each); a touchpad moves pixels,
            // spread over steps so a flick doesn't jump straight to the limit.
            let steps = match ev.delta {
                ScrollDelta::Lines(d) => d.y,
                ScrollDelta::Pixels(d) => f32::from(d.y) / 40.0,
            };
            if steps != 0.0 {
                on_zoom(steps, window, cx);
            }
            cx.stop_propagation();
        });
    }
}
