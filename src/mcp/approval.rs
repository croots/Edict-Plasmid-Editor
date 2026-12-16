//! An agent's change waiting for the user's yes or no (the Ask level).
//!
//! It is a task like a BLAST search, of a kind that runs nothing: it sits in the
//! sidebar as "Waiting for you" until the user opens it and decides. While a terminal
//! is the front tab (the user is watching the agent), it comes up at once instead.
//! The agent's call waits for the answer. Closing the request without deciding
//! counts as a no.

use gpui::{div, prelude::*, px, Context, FontWeight, WeakEntity, Window};

use super::permissions::Permission;
use super::tools::Change;
use super::Reply;
use crate::editor::SeqEditor;
use crate::settings;
use crate::tasks::{self, TaskId};
use crate::theme;

/// What an agent asked to do, for the user to decide on.
pub struct Request {
    pub editor: WeakEntity<SeqEditor>,
    /// "Ada (Claude Opus 5.5)".
    pub author: String,
    pub tool: String,
    pub doc_name: String,
    /// What it does, as [`Change::describe`] puts it.
    pub what: String,
    pub change: Change,
    pub reply: Reply,
}

/// Put `request` in the task list, in front when `forward`.
pub fn ask(request: Request, forward: bool, cx: &mut gpui::App) {
    let title = format!("{} wants to {}", agent_name(&request.author), request.what);
    let editor = request.editor.clone();
    tasks::manager(cx).update(cx, |m, cx| {
        m.waiting("Agent", title, editor, |id, cx| cx.new(|_| ApprovalView { id, request: Some(request), error: None }).into(), forward, cx);
    });
}

/// The model's name out of "User (Model)", for short titles.
fn agent_name(author: &str) -> &str {
    author.rsplit_once('(').and_then(|(_, m)| m.strip_suffix(')')).unwrap_or(author)
}

pub struct ApprovalView {
    id: TaskId,
    /// Taken once decided.
    request: Option<Request>,
    error: Option<String>,
}

impl ApprovalView {
    fn decide(&mut self, allow: bool, always: bool, cx: &mut Context<Self>) {
        let Some(r) = self.request.take() else { return };
        let answer = if !allow {
            Err(format!("The user said no to this: {}. Ask them what they want instead.", r.what))
        } else {
            if always {
                if let Err(e) = settings::update_shared(|s| {
                    s.mcp.insert(r.tool.clone(), Permission::Write.key().into());
                }) {
                    eprintln!("couldn't save the agent setting: {e:#}");
                }
            }
            match r.editor.upgrade() {
                None => Err("The document's tab was closed before the user decided.".into()),
                Some(ed) => ed.update(cx, |ed, cx| r.change.apply(ed, &r.author, cx)),
            }
        };
        if let (true, Err(e)) = (allow, &answer) {
            // Allowed, but it no longer fits: say so here as well as to the agent.
            self.error = Some(e.clone());
        }
        r.reply.send(answer).ok();
        let id = self.id;
        if self.error.is_some() {
            return cx.notify();
        }
        // Not from inside this view's own update: dismissing drops it.
        cx.defer(move |cx| tasks::manager(cx).update(cx, |m, cx| m.dismiss(id, cx)));
    }
}

impl Drop for ApprovalView {
    fn drop(&mut self) {
        if let Some(r) = self.request.take() {
            r.reply.send(Err("The user closed the request without deciding, so nothing was changed.".into())).ok();
        }
    }
}

impl Render for ApprovalView {
    fn render(&mut self, _window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let id = self.id;
        let button = |bid: &'static str, text: &'static str, primary: bool| {
            div()
                .id(bid)
                .px_3()
                .py_1()
                .rounded_md()
                .text_sm()
                .border_1()
                .cursor_pointer()
                .when(primary, |d| d.border_color(theme::accent()).bg(theme::accent()).text_color(theme::editor_bg()))
                .when(!primary, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(text)
        };
        let muted = |t: String| div().text_xs().text_color(theme::muted_text()).child(t);
        let mut body = div().flex().flex_col().gap_2().px_4().py_3();
        let mut footer = div().flex().flex_row().items_center().gap_2().px_4().py_3().border_t_1().border_color(theme::border());
        match &self.request {
            Some(r) => {
                body = body
                    .child(div().text_sm().child(format!("{} wants to {} in {}.", r.author, r.what, r.doc_name)))
                    .child(muted(format!(
                        "Allowing makes the change as one undo step, logged in the file's history as {}. Nothing is saved until you save.",
                        r.author
                    )));
                footer = footer
                    .child(
                        div()
                            .id("always")
                            .text_xs()
                            .text_color(theme::accent())
                            .cursor_pointer()
                            .child("Always allow this")
                            .on_click(cx.listener(|this, _, _, cx| this.decide(true, true, cx))),
                    )
                    .child(div().flex_1())
                    .child(button("deny", "Deny", false).on_click(cx.listener(|this, _, _, cx| this.decide(false, false, cx))))
                    .child(button("allow", "Allow", true).on_click(cx.listener(|this, _, _, cx| this.decide(true, false, cx))));
            }
            None => {
                footer = footer
                    .child(div().flex_1())
                    .child(button("close", "Close", true).on_click(move |_, _, cx| tasks::manager(cx).update(cx, |m, cx| m.dismiss(id, cx))));
            }
        }
        if let Some(e) = &self.error {
            body = body.child(div().text_sm().text_color(theme::error()).child(format!("Not changed: {e}")));
        }
        div()
            .id("approval")
            .w(px(520.0))
            .max_w(gpui::relative(0.95))
            .flex()
            .flex_col()
            .rounded_lg()
            .border_1()
            .border_color(theme::border())
            .bg(theme::panel())
            .text_color(theme::text())
            .shadow_lg()
            .on_mouse_down(gpui::MouseButton::Left, |_, _, cx| cx.stop_propagation())
            .child(
                div()
                    .px_4()
                    .py_3()
                    .border_b_1()
                    .border_color(theme::border())
                    .flex()
                    .flex_row()
                    .gap_3()
                    .items_center()
                    .child(div().text_base().font_weight(FontWeight::SEMIBOLD).child("An agent wants to make a change"))
                    .child(div().flex_1())
                    .child(muted("Waiting for you".into())),
            )
            .child(body)
            .child(footer)
    }
}
