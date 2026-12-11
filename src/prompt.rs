//! Themed confirmation prompts. gpui falls back to its own renderer (white, unstyled)
//! wherever the platform has no native dialog; this replaces it everywhere so
//! `window.prompt` matches the current theme.

use gpui::{
    div, prelude::*, px, App, Context, FocusHandle, Focusable, FontWeight, KeyDownEvent, PromptButton, PromptHandle, PromptLevel,
    PromptResponse, RenderablePromptHandle, Window,
};

use crate::theme;

pub fn init(cx: &mut App) {
    cx.set_prompt_builder(build);
}

fn build(
    level: PromptLevel,
    message: &str,
    detail: Option<&str>,
    actions: &[PromptButton],
    handle: PromptHandle,
    window: &mut Window,
    cx: &mut App,
) -> RenderablePromptHandle {
    let view = cx.new(|cx| Prompt {
        level,
        message: message.to_string(),
        detail: detail.map(str::to_string),
        actions: actions.to_vec(),
        focus: cx.focus_handle(),
    });
    handle.with_view(view, window, cx)
}

struct Prompt {
    level: PromptLevel,
    message: String,
    detail: Option<String>,
    actions: Vec<PromptButton>,
    focus: FocusHandle,
}

impl Prompt {
    /// The answer Escape gives: the Cancel button, else the last one.
    fn cancel_index(&self) -> usize {
        self.actions.iter().position(|a| matches!(a, PromptButton::Cancel(_))).unwrap_or(self.actions.len().saturating_sub(1))
    }

    fn on_key(&mut self, ev: &KeyDownEvent, _: &mut Window, cx: &mut Context<Self>) {
        match ev.keystroke.key.as_str() {
            "enter" if !self.actions.is_empty() => cx.emit(PromptResponse(0)),
            "escape" if !self.actions.is_empty() => cx.emit(PromptResponse(self.cancel_index())),
            _ => return,
        }
        cx.stop_propagation();
    }
}

impl gpui::EventEmitter<PromptResponse> for Prompt {}

impl Focusable for Prompt {
    fn focus_handle(&self, _: &App) -> FocusHandle {
        self.focus.clone()
    }
}

impl Render for Prompt {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        // Callers list the answer the prompt is asking for first; it gets the
        // primary style (red when the level is Critical).
        let strong = if matches!(self.level, PromptLevel::Critical) { theme::error() } else { theme::accent() };
        let buttons = self.actions.iter().enumerate().map(|(ix, action)| {
            let primary = ix == 0;
            div()
                .id(ix)
                .px_3()
                .py_1()
                .rounded_md()
                .text_sm()
                .border_1()
                .cursor_pointer()
                .when(primary, |d| d.border_color(strong).bg(strong).text_color(theme::editor_bg()))
                .when(!primary, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(action.label().clone())
                .on_click(cx.listener(move |_, _, _, cx| cx.emit(PromptResponse(ix))))
        });
        let card = div()
            .id("prompt")
            .track_focus(&self.focus)
            .on_key_down(cx.listener(Self::on_key))
            .cursor_default()
            .w(px(420.0))
            .max_w(gpui::relative(0.9))
            .flex()
            .flex_col()
            .gap_2()
            .p_4()
            .rounded_lg()
            .border_1()
            .border_color(theme::border())
            .bg(theme::panel())
            .text_color(theme::text())
            .shadow_lg()
            .child(div().text_base().font_weight(FontWeight::SEMIBOLD).child(self.message.clone()))
            .children(self.detail.clone().map(|d| div().text_sm().text_color(theme::muted_text()).child(d)))
            .child(div().pt_2().flex().flex_row().flex_wrap().justify_end().gap_2().children(buttons.rev()));
        div()
            .id("prompt-backdrop")
            .absolute()
            .inset_0()
            .flex()
            .items_center()
            .justify_center()
            .p_6()
            .bg(gpui::hsla(0.0, 0.0, 0.0, 0.35))
            .occlude()
            .child(card)
    }
}
