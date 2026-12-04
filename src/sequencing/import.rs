//! The import task: pick files, choose how to align them, then align and call in the
//! background. Re-aligning a run after the sequence changed runs as the same kind of
//! task. When it finishes, the run is added to (or replaces its old self in) the
//! document.

use std::path::PathBuf;
use std::sync::{Arc, Mutex};

use anyhow::Result;
use gpui::{
    div, prelude::*, px, AnyElement, App, Context, Div, Entity, FontWeight, ScrollHandle, Subscription, WeakEntity, Window,
};

use super::megabytes;
use crate::editor::{editor_font, EditorEvent, SeqEditor};
use crate::seq::{self, reads, Import, Platform, Progress, Run};
use crate::tasks::{self, LogKind, Output, TaskCtx, TaskId, TaskRunner, TaskStatus};
use crate::text_input::{InputEvent, TextInput};
use crate::theme;

/// Why a finished run is waiting.
const LOCKED: &str = "The sequence is locked. Unlock it in Sequence Info to add this run; closing this first discards it.";

/// What a finished task hands back: its run, taken once when the document adopts it.
pub struct RunOutput {
    pub run: Mutex<Option<Run>>,
    /// The id of the run this one re-aligned.
    pub replaces: Option<String>,
}

enum Job {
    Import(Import),
    Realign(Box<Run>),
}

struct AlignRunner {
    job: Job,
    reference: Vec<u8>,
    circular: bool,
    revision: u64,
}

impl TaskRunner for AlignRunner {
    fn service(&self) -> &'static str {
        "align"
    }

    fn run(self: Box<Self>, ctx: &TaskCtx) -> Result<Output> {
        let log = |s: String| ctx.log(s);
        let p = Progress { log: &log, cancel: ctx.cancel_flag() };
        let (run, replaces) = match &self.job {
            Job::Import(import) => {
                ctx.progress("Reading and aligning…");
                (seq::analyse(import, &self.reference, self.circular, self.revision, &p)?, None)
            }
            Job::Realign(old) => {
                ctx.progress(format!("Re-aligning {}…", old.name));
                (seq::realign(old, &self.reference, self.circular, self.revision, &p)?, Some(old.id.clone()))
            }
        };
        ctx.check()?;
        let shown = run.shown(false).count();
        ctx.log(format!(
            "{} variant{} called{}",
            shown,
            if shown == 1 { "" } else { "s" },
            match run.variants.len() - shown {
                0 => String::new(),
                n => format!(" ({n} more held back)"),
            }
        ));
        Ok(Arc::new(RunOutput { run: Mutex::new(Some(run)), replaces }))
    }
}

#[derive(Clone)]
enum Mode {
    Import,
    Realign { run: Box<Run> },
}

/// Depth targets offered for read files; `None` keeps every read.
const DEPTHS: [Option<f64>; 4] = [Some(200.0), Some(seq::DEFAULT_DEPTH), Some(1000.0), None];

pub struct ImportView {
    id: TaskId,
    editor: WeakEntity<SeqEditor>,
    mode: Mode,
    files: Vec<PathBuf>,
    name: Entity<TextInput>,
    /// `None` guesses from the reads.
    platform: Option<Platform>,
    depth: Option<f64>,
    error: Option<String>,
    /// The run went into the document: (its name, a one-line summary).
    adopted: Option<(String, String)>,
    log_scroll: ScrollHandle,
    log_seen: usize,
    _subs: Vec<Subscription>,
}

/// Open the import dialog for `files` (it can add more) on `editor`'s document.
pub fn open_import(editor: &Entity<SeqEditor>, files: Vec<PathBuf>, cx: &mut App) {
    let weak = editor.downgrade();
    let title = format!("Import into {}", editor.read(cx).doc.name);
    tasks::manager(cx).update(cx, |m, cx| {
        m.create("Sequencing", title, weak.clone(), |id, cx| cx.new(|cx| ImportView::new(id, weak, Mode::Import, files, cx)).into(), cx);
    });
}

/// Align run `run_id` again to the sequence as it is now.
pub fn start_realign(editor: &Entity<SeqEditor>, run_id: &str, cx: &mut App) {
    let Some(run) = editor.read(cx).doc.runs.iter().find(|r| r.id == run_id).cloned() else { return };
    let weak = editor.downgrade();
    let title = format!("Re-align {}", run.name);
    let mut made = None;
    tasks::manager(cx).update(cx, |m, cx| {
        m.create(
            "Sequencing",
            title,
            weak.clone(),
            |id, cx| {
                let v = cx.new(|cx| ImportView::new(id, weak, Mode::Realign { run: Box::new(run) }, Vec::new(), cx));
                made = Some(v.clone());
                v.into()
            },
            cx,
        );
    });
    if let Some(v) = made {
        v.update(cx, |v, cx| v.run(cx));
    }
}

impl ImportView {
    fn new(id: TaskId, editor: WeakEntity<SeqEditor>, mode: Mode, files: Vec<PathBuf>, cx: &mut Context<Self>) -> Self {
        let name = cx.new(|cx| TextInput::new("", seq::default_name(&files), cx));
        let mut subs = vec![
            cx.observe(&tasks::manager(cx), |this, _, cx| {
                this.adopt(cx);
                cx.notify();
            }),
            cx.subscribe(&name, |this, _, ev: &InputEvent, cx| match ev {
                InputEvent::Submit => this.run(cx),
                InputEvent::Changed => cx.notify(),
                _ => {}
            }),
        ];
        // A run that finished while the document was locked goes in once it's unlocked.
        if let Some(editor) = editor.upgrade() {
            subs.push(cx.observe(&editor, |this, _, cx| {
                if this.error.as_deref() == Some(LOCKED) {
                    this.adopt(cx);
                    cx.notify();
                }
            }));
        }
        let platform = guess_platform(&files);
        ImportView {
            id,
            editor,
            mode,
            files,
            name,
            platform,
            depth: Some(seq::DEFAULT_DEPTH),
            error: None,
            adopted: None,
            log_scroll: ScrollHandle::new(),
            log_seen: 0,
            _subs: subs,
        }
    }

    fn sanger(&self) -> bool {
        !self.files.is_empty() && self.files.iter().all(|f| matches!(reads::sniff_path(f), Ok(Some(reads::Format::Abif))))
    }

    fn add_files(&mut self, cx: &mut Context<Self>) {
        let picked = cx.prompt_for_paths(gpui::PathPromptOptions {
            files: true,
            directories: false,
            multiple: true,
            prompt: Some("Add Reads or Traces".into()),
        });
        cx.spawn(async move |this, cx| {
            let Ok(Ok(Some(paths))) = picked.await else { return };
            this.update(cx, |this, cx| {
                for p in paths {
                    if !this.files.contains(&p) {
                        this.files.push(p);
                    }
                }
                if this.platform.is_none() {
                    this.platform = guess_platform(&this.files);
                }
                this.error = None;
                cx.notify();
            })
            .ok();
        })
        .detach();
    }

    /// Start the alignment. Files that make several runs (two R1/R2 pairs, say) start
    /// one task each, with the same settings.
    fn run(&mut self, cx: &mut Context<Self>) {
        let manager = tasks::manager(cx);
        if manager.read(cx).task(self.id).map(|t| t.status.clone()) != Some(TaskStatus::Draft) {
            return;
        }
        let Some(editor) = self.editor.upgrade() else {
            self.error = Some("The sequence's tab has closed".into());
            return cx.notify();
        };
        let (reference, circular, revision, doc_name) = {
            let doc = &editor.read(cx).doc;
            (doc.seq.to_vec(), doc.circular, doc.revision, doc.name.clone())
        };
        if reference.is_empty() {
            self.error = Some("The sequence is empty: there's nothing to align to".into());
            return cx.notify();
        }
        let (job, title) = match &self.mode {
            Mode::Realign { run } => (Job::Realign(run.clone()), format!("Re-align {} to {doc_name}", run.name)),
            Mode::Import => {
                if self.files.is_empty() {
                    self.error = Some("Add the files to import first".into());
                    return cx.notify();
                }
                let mut groups = reads::group_files(&self.files);
                let first = groups.remove(0);
                let typed = self.name.read(cx).text().trim().to_string();
                for (i, g) in groups.into_iter().enumerate() {
                    // Further runs get their own names unless one was typed.
                    let name = if typed.is_empty() { String::new() } else { format!("{typed} ({})", i + 2) };
                    let weak = self.editor.clone();
                    let (platform, depth) = (self.platform, self.depth);
                    let mut made = None;
                    manager.update(cx, |m, cx| {
                        m.create(
                            "Sequencing",
                            format!("Import into {doc_name}"),
                            weak.clone(),
                            |id, cx| {
                                let v = cx.new(|cx| {
                                    let mut v = ImportView::new(id, weak, Mode::Import, g, cx);
                                    v.platform = platform;
                                    v.depth = depth;
                                    v.name.update(cx, |n, cx| n.set_text(&name, cx));
                                    v
                                });
                                made = Some(v.clone());
                                v.into()
                            },
                            cx,
                        );
                    });
                    if let Some(v) = made {
                        v.update(cx, |v, cx| v.run(cx));
                    }
                }
                self.files = first;
                let import = Import {
                    files: self.files.clone(),
                    name: typed,
                    platform: if self.sanger() { None } else { self.platform },
                    depth_target: if self.sanger() { None } else { self.depth },
                    params: None,
                };
                let name = if import.name.is_empty() { seq::default_name(&import.files) } else { import.name.clone() };
                (Job::Import(import), format!("{name} → {doc_name}"))
            }
        };
        let runner = AlignRunner { job, reference, circular, revision };
        let id = self.id;
        let r = manager.update(cx, |m, cx| {
            m.set_title(id, "Sequencing", title, cx);
            let r = m.submit(id, Box::new(runner), None, cx);
            // Bring this one back to the front: starting other runs may have covered it.
            m.bring_forward(id, cx);
            r
        });
        self.error = r.err().map(|e| format!("{e:#}"));
        cx.notify();
    }

    /// Once done, move the run into the document.
    fn adopt(&mut self, cx: &mut Context<Self>) {
        if self.adopted.is_some() {
            return;
        }
        let manager = tasks::manager(cx);
        let Some(out) = manager.read(cx).task(self.id).filter(|t| t.status == TaskStatus::Done).and_then(|t| t.output.clone()) else {
            return;
        };
        let Ok(out) = out.downcast::<RunOutput>() else { return };
        // The run waits here until the document is unlocked.
        if self.editor.upgrade().is_some_and(|e| e.read(cx).doc.locked) {
            self.error = Some(LOCKED.into());
            return;
        }
        if self.error.as_deref() == Some(LOCKED) {
            self.error = None;
        }
        let Some(run) = out.run.lock().ok().and_then(|mut r| r.take()) else { return };
        let Some(editor) = self.editor.upgrade() else {
            self.error = Some("The sequence's tab closed before the run finished".into());
            return;
        };
        let summary = summary(&run);
        let name = run.name.clone();
        editor.update(cx, |ed, cx| {
            match out.replaces.as_ref().and_then(|id| ed.doc.runs.iter().position(|r| &r.id == id)) {
                Some(ix) => {
                    ed.doc.runs[ix] = run;
                    ed.doc.runs_touched();
                }
                None => ed.doc.add_run(run),
            }
            cx.emit(EditorEvent::OpenSequencing);
            cx.notify();
        });
        self.adopted = Some((name, summary));
    }

    // ----- rendering -----

    fn log(&mut self, cx: &mut Context<Self>, tall: bool) -> AnyElement {
        let m = tasks::manager(cx);
        let m = m.read(cx);
        let Some(t) = m.task(self.id) else { return div().into_any_element() };
        if t.log.len() != self.log_seen {
            self.log_seen = t.log.len();
            self.log_scroll.scroll_to_bottom();
        }
        let lines: Vec<AnyElement> = t
            .log
            .iter()
            .map(|l| div().text_color(if l.kind == LogKind::Error { theme::error() } else { theme::text() }).child(l.text.clone()).into_any_element())
            .collect();
        div()
            .id("seq-import-log")
            .h(px(if tall { 260.0 } else { 140.0 }))
            .overflow_y_scroll()
            .track_scroll(&self.log_scroll)
            .p_2()
            .rounded_md()
            .border_1()
            .border_color(theme::border())
            .bg(theme::editor_bg())
            .font(editor_font())
            .text_xs()
            .children(lines)
            .into_any_element()
    }

    fn chips<T: Copy + PartialEq + 'static>(&self, id: &'static str, items: Vec<(T, String)>, current: T, set: fn(&mut Self, T), cx: &mut Context<Self>) -> Div {
        div().flex().flex_row().flex_wrap().gap_1().children(items.into_iter().enumerate().map(|(i, (value, text))| {
            let on = value == current;
            div()
                .id((id, i))
                .px_2()
                .py(px(2.0))
                .rounded_md()
                .border_1()
                .text_xs()
                .cursor_pointer()
                .when(on, |d| d.border_color(theme::accent()).bg(theme::accent()).text_color(theme::editor_bg()))
                .when(!on, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(text)
                .on_click(cx.listener(move |this, _, _, cx| {
                    set(this, value);
                    cx.notify();
                }))
        }))
    }

    fn form(&self, cx: &mut Context<Self>) -> Div {
        let label = |text: &'static str| div().w(px(130.0)).flex_none().pt(px(2.0)).text_sm().text_color(theme::muted_text()).child(text);
        let row = |l: &'static str, content: AnyElement| div().flex().flex_row().gap_3().child(label(l)).child(div().flex_1().min_w_0().child(content));
        let note = |text: String| div().text_xs().text_color(theme::muted_text()).child(text);
        let sanger = self.sanger();
        let mut files = div().flex().flex_col().gap_1();
        let mut total = 0u64;
        for (i, f) in self.files.iter().enumerate() {
            let bytes = std::fs::metadata(f).map(|m| m.len()).unwrap_or(0);
            total += embedded_size(f, bytes);
            files = files.child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_2()
                    .text_sm()
                    .child(div().flex_1().min_w_0().overflow_hidden().whitespace_nowrap().text_ellipsis().child(seq::file_name(f)))
                    .child(div().text_xs().text_color(theme::muted_text()).child(megabytes(bytes)))
                    .child(
                        div()
                            .id(("seq-file-remove", i))
                            .px_1()
                            .rounded_sm()
                            .cursor_pointer()
                            .text_color(theme::muted_text())
                            .hover(|s| s.bg(theme::hover()))
                            .child("×")
                            .on_click(cx.listener(move |this, _, _, cx| {
                                if i < this.files.len() {
                                    this.files.remove(i);
                                }
                                cx.notify();
                            })),
                    ),
            );
        }
        files = files.child(
            div()
                .id("seq-add-files")
                .text_xs()
                .text_color(theme::accent())
                .cursor_pointer()
                .hover(|s| s.underline())
                .child(if self.files.is_empty() { "Choose files…" } else { "Add files…" })
                .on_click(cx.listener(|this, _, _, cx| this.add_files(cx))),
        );
        let groups = if self.files.is_empty() { 0 } else { reads::group_files(&self.files).len() };
        let mut d = div()
            .flex()
            .flex_col()
            .gap_2()
            .child(row("Files", files.into_any_element()))
            .child(row(
                "",
                note("Sanger traces (.ab1), FASTQ or FASTA (gzipped or not), SAM or unaligned BAM. R1 and R2 files pair up.".into())
                    .into_any_element(),
            ));
        if groups > 1 {
            d = d.child(row("", note(format!("These files make {groups} runs; each aligns as its own task.")).into_any_element()));
        }
        d = d.child(row(
            "Name",
            div().px_2().py_1().rounded_md().border_1().border_color(theme::border()).bg(theme::app_bg()).text_sm().child(self.name.clone()).into_any_element(),
        ));
        if sanger {
            d = d.child(row("Platform", note("Sanger: traces are quality-trimmed, then aligned one by one.".into()).into_any_element()));
        } else {
            let platforms = vec![(None, "Guess from the reads".to_string()), (Some(Platform::Illumina), "Illumina".into()), (Some(Platform::Nanopore), "Nanopore".into())];
            d = d
                .child(row("Platform", self.chips("seq-platform", platforms, self.platform, |v, p| v.platform = p, cx).into_any_element()))
                .child(row(
                    "Depth target",
                    self.chips(
                        "seq-depth",
                        DEPTHS.iter().map(|&t| (t, t.map_or("All reads".to_string(), |t| format!("{t:.0}×")))).collect(),
                        self.depth,
                        |v, t| v.depth = t,
                        cx,
                    )
                    .into_any_element(),
                ))
                .child(row(
                    "",
                    note("Reads beyond the target are left out at random, evenly along the sequence; calls rarely need more.".into())
                        .into_any_element(),
                ));
        }
        if total > 0 {
            let big = total > seq::WARN_BYTES;
            d = d.child(row(
                "Saved size",
                div()
                    .text_xs()
                    .text_color(if big { theme::error() } else { theme::muted_text() })
                    .child(if big {
                        format!(
                            "About {} of reads will be kept in the .edna file. That's large: saving and opening it will be slower. \
                             A lower depth target makes it smaller.",
                            megabytes(total)
                        )
                    } else {
                        format!("About {} of reads will be kept in the .edna file.", megabytes(total))
                    })
                    .into_any_element(),
            ));
        }
        d
    }
}

impl Render for ImportView {
    fn render(&mut self, _window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let manager = tasks::manager(cx);
        let (status, title, progress, ahead) = {
            let m = manager.read(cx);
            match m.task(self.id) {
                Some(t) => (t.status.clone(), t.title.clone(), t.progress.clone(), m.ahead("align")),
                None => (TaskStatus::Cancelled, String::new(), None, 0),
            }
        };
        let id = self.id;
        let button = |bid: &'static str, text: String, primary: bool| {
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
        let dismiss = |text: &str, primary: bool| {
            button("dismiss", text.into(), primary).on_click(move |_, _, cx| tasks::manager(cx).update(cx, |m, cx| m.dismiss(id, cx)))
        };
        let mut footer = div().flex().flex_row().items_center().gap_2();
        let body: AnyElement = match &status {
            TaskStatus::Draft => {
                footer = footer
                    .child(div().flex_1().text_xs().text_color(theme::muted_text()).child(if ahead > 0 {
                        format!("{ahead} alignment{} ahead; this one will wait its turn.", if ahead == 1 { "" } else { "s" })
                    } else {
                        "Aligning uses every core; it runs in the background.".to_string()
                    }))
                    .child(button("cancel", "Cancel".into(), false).on_click(|_, _, cx| tasks::manager(cx).update(cx, |m, cx| m.background(cx))))
                    .child(button("run", "Align".into(), true).on_click(cx.listener(|this, _, _, cx| this.run(cx))));
                self.form(cx).into_any_element()
            }
            TaskStatus::Queued | TaskStatus::Running | TaskStatus::Cancelling => {
                let cancelling = status == TaskStatus::Cancelling;
                footer = footer.child(div().flex_1()).when(!cancelling, |f| {
                    f.child(button("cancel", "Cancel".into(), false).on_click(move |_, _, cx| tasks::manager(cx).update(cx, |m, cx| m.cancel(id, cx))))
                });
                footer = footer.child(button("background", "Background".into(), false).on_click(|_, _, cx| tasks::manager(cx).update(cx, |m, cx| m.background(cx))));
                let line = match &status {
                    TaskStatus::Queued => format!("Queued behind {ahead} alignment{}", if ahead == 1 { "" } else { "s" }),
                    TaskStatus::Cancelling => "Cancelling…".into(),
                    _ => progress.unwrap_or_else(|| "Running…".into()),
                };
                div().flex().flex_col().gap_2().child(div().text_sm().child(line)).child(self.log(cx, true)).into_any_element()
            }
            TaskStatus::Done => {
                footer = footer.child(div().flex_1()).child(dismiss("Close", true));
                let mut d = div().flex().flex_col().gap_2();
                d = match &self.adopted {
                    Some((name, summary)) => d
                        .child(div().text_sm().font_weight(FontWeight::SEMIBOLD).child(format!("Added “{name}” to the Sequencing pane")))
                        .child(div().text_sm().text_color(theme::muted_text()).child(summary.clone())),
                    None => d.child(div().text_sm().child("Finished.")),
                };
                d.child(self.log(cx, false)).into_any_element()
            }
            TaskStatus::Failed(why) => {
                footer = footer.child(div().flex_1()).child(dismiss("Dismiss", false));
                div()
                    .flex()
                    .flex_col()
                    .gap_2()
                    .child(div().text_sm().text_color(theme::error()).child(format!("The alignment failed: {why}")))
                    .child(self.log(cx, true))
                    .into_any_element()
            }
            TaskStatus::Cancelled => {
                footer = footer.child(div().flex_1()).child(dismiss("Dismiss", false));
                div().flex().flex_col().gap_2().child(div().text_sm().child("Cancelled.")).child(self.log(cx, true)).into_any_element()
            }
        };
        let heading = match &self.mode {
            Mode::Import => "Import Sequencing Data",
            Mode::Realign { .. } => "Re-align Run",
        };
        div()
            .id("seq-import-dialog")
            .w(px(720.0))
            .max_w(gpui::relative(0.95))
            .max_h(gpui::relative(0.92))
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
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_3()
                    .px_4()
                    .py_3()
                    .border_b_1()
                    .border_color(theme::border())
                    .child(div().text_base().font_weight(FontWeight::SEMIBOLD).child(heading))
                    .child(div().flex_1().min_w_0().overflow_hidden().whitespace_nowrap().text_ellipsis().text_sm().text_color(theme::muted_text()).child(title))
                    .child(div().text_xs().text_color(theme::muted_text()).child(status.label())),
            )
            .child(
                div()
                    .id("seq-import-body")
                    .flex_1()
                    .min_h_0()
                    .overflow_y_scroll()
                    .px_4()
                    .py_3()
                    .child(body)
                    .children(self.error.clone().map(|e| div().pt_2().text_sm().text_color(theme::error()).child(e))),
            )
            .child(div().px_4().py_3().border_t_1().border_color(theme::border()).child(footer))
    }
}

/// "Illumina · 12,345 of 13,000 reads mapped · 480× mean depth · 100% covered".
pub fn summary(run: &Run) -> String {
    use crate::editor::thousands;
    let s = &run.stats;
    if run.platform == Platform::Sanger {
        return format!(
            "Sanger · {} of {} trace{} aligned · {:.0}% covered",
            s.mapped,
            s.reads,
            if s.reads == 1 { "" } else { "s" },
            100.0 * s.covered
        );
    }
    let used = if s.used < s.reads { format!(" (used {})", thousands(s.used)) } else { String::new() };
    format!(
        "{} · {} of {} reads mapped{used} · {:.0}× mean depth · {:.1}% covered",
        run.platform.name(),
        thousands(s.mapped),
        thousands(s.reads),
        s.mean_depth,
        100.0 * s.covered
    )
}

/// What a file will take in the .edna: compressed inputs about their size, plain text
/// about a third.
fn embedded_size(path: &std::path::Path, bytes: u64) -> u64 {
    let name = seq::file_name(path).to_ascii_lowercase();
    if name.ends_with(".gz") || name.ends_with(".bam") || name.ends_with(".ab1") || name.ends_with(".abi") {
        bytes
    } else {
        bytes / 3
    }
}

fn guess_platform(files: &[PathBuf]) -> Option<Platform> {
    let name = files.first().map(|f| seq::file_name(f).to_ascii_lowercase())?;
    if ["nanopore", "ont", "minion", "promethion", "flongle"].iter().any(|k| name.contains(k)) {
        Some(Platform::Nanopore)
    } else {
        None
    }
}
