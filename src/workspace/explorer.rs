//! The explorer's file management: right-click menus on entries and on the empty
//! space, inline rename and new file/folder rows, F2 and Delete, and dragging entries
//! onto folders to move them (or onto the editor to open them).

use std::path::{Path, PathBuf};

use gpui::{
    actions, anchored, deferred, div, prelude::*, px, AnyElement, ClipboardItem, Context, Entity, KeyBinding, MouseButton,
    MouseDownEvent, Pixels, Point, PromptLevel, SharedString, Subscription, Window,
};

use super::{TabContent, TreeEntry, Workspace};
use crate::ellipsis::ellipsized;
use crate::files;
use crate::model::{self, Document};
use crate::text_input::{InputEvent, TextInput};
use crate::theme;

actions!(explorer, [RenameEntry, DeleteEntry]);

pub fn bind_keys(cx: &mut gpui::App) {
    cx.bind_keys([
        KeyBinding::new("f2", RenameEntry, Some("Explorer")),
        KeyBinding::new("delete", DeleteEntry, Some("Explorer")),
    ]);
    if cfg!(target_os = "macos") {
        cx.bind_keys([KeyBinding::new("cmd-backspace", DeleteEntry, Some("Explorer"))]);
    }
}

/// What a right-click landed on.
#[derive(Clone)]
pub(super) enum Target {
    /// The space below the entries: acts on the root folder.
    Empty,
    Entry { path: PathBuf, is_dir: bool },
}

pub(super) struct TreeMenu {
    position: Point<Pixels>,
    target: Target,
}

#[derive(Clone, PartialEq)]
pub(super) enum EditKind {
    Rename(PathBuf),
    /// A new file or folder, named in a row at the top of this folder.
    NewFile(PathBuf),
    NewFolder(PathBuf),
}

/// A name being typed into the tree.
pub(super) struct TreeEdit {
    pub(super) kind: EditKind,
    input: Entity<TextInput>,
    _sub: Subscription,
}

/// A tree entry being dragged.
#[derive(Clone)]
pub(crate) struct DraggedEntry {
    pub(crate) path: PathBuf,
    name: SharedString,
    pub(crate) is_dir: bool,
}

impl Render for DraggedEntry {
    fn render(&mut self, _: &mut Window, _: &mut Context<Self>) -> impl IntoElement {
        div()
            .flex()
            .flex_row()
            .gap_1()
            .px_2()
            .py(px(2.0))
            .rounded_md()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::accent())
            .shadow_md()
            .text_sm()
            .text_color(theme::text())
            .child(div().text_color(theme::muted_text()).child(if self.is_dir { "▸" } else { "≋" }))
            .child(self.name.clone())
    }
}

type MenuAction = Box<dyn Fn(&mut Workspace, &mut Window, &mut Context<Workspace>)>;

/// The folder a drop on `entry` lands in: the folder itself, or a file's folder.
fn drop_dir(path: &Path, is_dir: bool) -> PathBuf {
    if is_dir { path.to_path_buf() } else { path.parent().map(Path::to_path_buf).unwrap_or_default() }
}

impl Workspace {
    /// The pending "new file/folder" row's folder, if one is being named.
    pub(super) fn pending_new_in(&self) -> Option<(&Path, bool)> {
        match &self.tree_edit.as_ref()?.kind {
            EditKind::NewFile(dir) => Some((dir, false)),
            EditKind::NewFolder(dir) => Some((dir, true)),
            EditKind::Rename(_) => None,
        }
    }

    // ----- rows --------------------------------------------------------------------

    pub(super) fn tree_row(&self, ix: usize, e: &TreeEntry, active: bool, expanded: bool, focused: bool, cx: &mut Context<Self>) -> AnyElement {
        let name = files::display_name(&e.path);
        let icon = if e.is_dir { if expanded && !e.pending { "▾" } else { "▸" } } else { "≋" };
        // Full width: a list row is laid out on its own and would otherwise shrink to
        // its contents, leaving the rename field (which fills the leftover space) none.
        let row = div()
            .id(ix)
            .w_full()
            .flex()
            .flex_row()
            .items_center()
            .gap_1()
            .h(px(24.0))
            .pl(px(10.0 + e.depth as f32 * 14.0))
            .pr_2()
            .text_sm()
            .child(div().w(px(14.0)).flex_none().text_color(theme::muted_text()).child(icon));

        let editing = self.tree_edit.as_ref().filter(|t| match &t.kind {
            EditKind::Rename(p) => !e.pending && *p == e.path,
            _ => e.pending,
        });
        if let Some(edit) = editing {
            return row
                .child(
                    div()
                        .flex_1()
                        .min_w_0()
                        // Inside the row's 24 px, so the list doesn't cut the field's border off.
                        .h(px(22.0))
                        .on_mouse_down_out(cx.listener(|this, _, window, cx| this.commit_edit(window, cx)))
                        .child(edit.input.clone()),
                )
                .into_any_element();
        }

        let selected = self.selected.as_deref() == Some(e.path.as_path());
        let path = e.path.clone();
        let is_dir = e.is_dir;
        let target = drop_dir(&e.path, e.is_dir);
        let drag = DraggedEntry { path: e.path.clone(), name: name.clone().into(), is_dir };
        row.cursor_pointer()
            .when(active, |d| d.bg(theme::active()).text_color(theme::accent()))
            .when(selected && !active, |d| d.bg(theme::hover()))
            .when(selected && focused, |d| d.border_1().border_color(theme::accent().opacity(0.6)))
            .hover(|s| s.bg(theme::hover()))
            .child(div().min_w_0().child(ellipsized(name)))
            .on_drag(drag, |d, _, _, cx| cx.new(|_| d.clone()))
            .drag_over::<DraggedEntry>(move |s, _, _, _| if is_dir { s.bg(theme::accent().opacity(0.22)) } else { s })
            .on_drop(cx.listener(move |this, d: &DraggedEntry, window, cx| this.move_entry(&d.path, &target, window, cx)))
            .on_mouse_down(
                MouseButton::Right,
                cx.listener({
                    let path = path.clone();
                    move |this, ev: &MouseDownEvent, window, cx| {
                        cx.stop_propagation();
                        this.open_tree_menu(ev.position, Target::Entry { path: path.clone(), is_dir }, window, cx);
                    }
                }),
            )
            .on_click(cx.listener(move |this, _, window, cx| {
                this.selected = Some(path.clone());
                this.tree_menu = None;
                if is_dir {
                    if !this.expanded.remove(&path) {
                        this.expanded.insert(path.clone());
                    }
                    window.focus(&this.tree_focus);
                    cx.notify();
                } else {
                    this.open(&path, window, cx);
                }
            }))
            .into_any_element()
    }

    /// The tree's frame: takes focus, the empty-space right-click, drops onto the root.
    pub(super) fn tree_area(&self, list: impl IntoElement, cx: &mut Context<Self>) -> impl IntoElement {
        let root = self.root.clone();
        div()
            .id("tree-area")
            .flex_1()
            .min_h_0()
            .flex()
            .flex_col()
            .track_focus(&self.tree_focus)
            .key_context("Explorer")
            .on_action(cx.listener(|this, _: &RenameEntry, window, cx| {
                match (&this.tree_edit, this.selected.clone()) {
                    (None, Some(path)) => this.begin_rename(path, window, cx),
                    _ => cx.propagate(),
                }
            }))
            .on_action(cx.listener(|this, _: &DeleteEntry, window, cx| {
                match (&this.tree_edit, this.selected.clone()) {
                    (None, Some(path)) => this.delete_entry(path, window, cx),
                    _ => cx.propagate(), // the key goes on to the name being typed
                }
            }))
            .on_mouse_down(
                MouseButton::Left,
                cx.listener(|this, _, window, cx| {
                    window.focus(&this.tree_focus);
                    this.selected = None;
                    cx.notify();
                }),
            )
            .on_mouse_down(
                MouseButton::Right,
                cx.listener(|this, ev: &MouseDownEvent, window, cx| this.open_tree_menu(ev.position, Target::Empty, window, cx)),
            )
            .drag_over::<DraggedEntry>(|s, _, _, _| s.bg(theme::accent().opacity(0.08)))
            .on_drop(cx.listener(move |this, d: &DraggedEntry, window, cx| this.move_entry(&d.path, &root, window, cx)))
            .child(list)
    }

    /// Open a file dragged out of the tree onto the editor area.
    pub(super) fn drop_on_editor(&mut self, d: &DraggedEntry, window: &mut Window, cx: &mut Context<Self>) {
        if !d.is_dir {
            self.open(&d.path, window, cx);
        }
    }

    // ----- context menu ------------------------------------------------------------

    fn open_tree_menu(&mut self, position: Point<Pixels>, target: Target, window: &mut Window, cx: &mut Context<Self>) {
        if self.tree_edit.is_some() {
            self.commit_edit(window, cx);
        }
        self.selected = match &target {
            Target::Entry { path, .. } => Some(path.clone()),
            Target::Empty => None,
        };
        self.tree_menu = Some(TreeMenu { position, target });
        window.focus(&self.tree_focus);
        cx.notify();
    }

    pub(super) fn render_tree_menu(&self, cx: &mut Context<Self>) -> Option<impl IntoElement> {
        let menu = self.tree_menu.as_ref()?;
        let k = |mac: &'static str, other: &'static str| if cfg!(target_os = "macos") { mac } else { other };
        let item = |id: &'static str, label: &'static str, keys: &'static str, run: MenuAction| {
            div()
                .id(id)
                .flex()
                .flex_row()
                .items_center()
                .gap_4()
                .px_3()
                .py(px(3.0))
                .rounded_sm()
                .cursor_pointer()
                .hover(|s| s.bg(theme::hover()))
                .child(div().flex_1().child(label))
                .child(div().text_xs().text_color(theme::muted_text()).child(keys))
                .on_click(cx.listener(move |this, _, window, cx| {
                    this.tree_menu = None;
                    run(this, window, cx);
                    cx.notify();
                }))
        };
        let separator = || div().h(px(1.0)).my_1().bg(theme::border());

        let root = self.root.clone();
        let (dir, entry) = match &menu.target {
            Target::Empty => (root.clone(), None),
            Target::Entry { path, is_dir } => (drop_dir(path, *is_dir), Some((path.clone(), *is_dir))),
        };
        let mut list = div()
            .id("tree-menu")
            .occlude()
            .min_w(px(210.0))
            .p_1()
            .rounded_md()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::border())
            .shadow_lg()
            .text_sm()
            .text_color(theme::text())
            .on_mouse_down_out(cx.listener(|this, _, _, cx| {
                this.tree_menu = None;
                cx.notify();
            }));

        if let Some((path, false)) = &entry {
            let p = path.clone();
            list = list.child(item("tm-open", "Open", "", Box::new(move |this, w, cx| this.open(&p, w, cx)))).child(separator());
        }
        // New entries go in the folder clicked, or beside the file clicked.
        let d = dir.clone();
        list = list.child(item("tm-new-file", "New File…", "", Box::new(move |this, w, cx| this.begin_new(d.clone(), false, w, cx))));
        let d = dir.clone();
        list = list.child(item("tm-new-folder", "New Folder…", "", Box::new(move |this, w, cx| this.begin_new(d.clone(), true, w, cx))));

        if let Some((path, is_dir)) = &entry {
            let p = path.clone();
            list = list.child(separator()).child(item("tm-rename", "Rename…", "F2", Box::new(move |this, w, cx| this.begin_rename(p.clone(), w, cx))));
            let p = path.clone();
            list = list.child(item("tm-duplicate", "Duplicate", "", Box::new(move |this, w, cx| this.duplicate_entry(&p, w, cx))));
            let p = path.clone();
            let delete_label = if files::HAS_TRASH { "Move to Trash" } else { "Delete…" };
            list = list.child(item("tm-delete", delete_label, k("⌘⌫", "Delete"), Box::new(move |this, w, cx| this.delete_entry(p.clone(), w, cx))));
            if *is_dir {
                let p = path.clone();
                list = list
                    .child(separator())
                    .child(item("tm-root", "Open as Root Folder", "", Box::new(move |this, w, cx| this.set_root(p.clone(), w, cx))));
            }
        }

        let target_path = entry.as_ref().map(|(p, _)| p.clone()).unwrap_or_else(|| root.clone());
        let p = target_path.clone();
        list = list.child(separator()).child(item(
            "tm-copy-path",
            "Copy Path",
            "",
            Box::new(move |_, _, cx| cx.write_to_clipboard(ClipboardItem::new_string(p.display().to_string()))),
        ));
        if entry.is_some() {
            let p = target_path.clone();
            let r = root.clone();
            list = list.child(item(
                "tm-copy-rel",
                "Copy Relative Path",
                "",
                Box::new(move |_, _, cx| {
                    let rel = p.strip_prefix(&r).unwrap_or(&p);
                    cx.write_to_clipboard(ClipboardItem::new_string(rel.display().to_string()))
                }),
            ));
        }
        let p = target_path;
        list = list.child(item("tm-reveal", reveal_label(), "", Box::new(move |_, _, cx| cx.reveal_path(&p))));
        if entry.is_none() {
            list = list.child(separator()).child(item(
                "tm-collapse",
                "Collapse All",
                "",
                Box::new(|this, _, _| {
                    this.expanded.clear();
                    this.expanded.insert(this.root.clone());
                }),
            ));
        }
        Some(deferred(anchored().position(menu.position).snap_to_window_with_margin(px(8.0)).child(list)).with_priority(1))
    }

    // ----- naming ------------------------------------------------------------------

    fn start_edit(&mut self, kind: EditKind, text: String, select: std::ops::Range<usize>, window: &mut Window, cx: &mut Context<Self>) {
        let placeholder = if matches!(kind, EditKind::NewFolder(_)) { "folder name" } else { "name.edna" };
        let input = cx.new(|cx| TextInput::new(text, placeholder, cx).fill_height());
        let _sub = cx.subscribe_in(&input, window, |this, _, ev: &InputEvent, window, cx| {
            if matches!(ev, InputEvent::Submit) {
                this.commit_edit(window, cx);
            }
        });
        input.update(cx, |i, cx| i.focus_selecting(select, window, cx));
        self.tree_edit = Some(TreeEdit { kind, input, _sub });
        cx.notify();
    }

    fn begin_new(&mut self, dir: PathBuf, folder: bool, window: &mut Window, cx: &mut Context<Self>) {
        self.expanded.insert(dir.clone());
        let kind = if folder { EditKind::NewFolder(dir) } else { EditKind::NewFile(dir) };
        self.start_edit(kind, String::new(), 0..0, window, cx);
    }

    fn begin_rename(&mut self, path: PathBuf, window: &mut Window, cx: &mut Context<Self>) {
        let name = files::display_name(&path);
        // Select the name without its extension, so typing keeps the format.
        let stem_end = if path.is_dir() { name.len() } else { name.rfind('.').filter(|&i| i > 0).unwrap_or(name.len()) };
        self.selected = Some(path.clone());
        self.start_edit(EditKind::Rename(path), name, 0..stem_end, window, cx);
    }

    pub(super) fn cancel_edit(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if self.tree_edit.take().is_some() {
            window.focus(&self.tree_focus);
            cx.notify();
        }
    }

    /// Act on the typed name. A bad name leaves the row open with a notice.
    fn commit_edit(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(edit) = self.tree_edit.take() else { return };
        let name = edit.input.read(cx).text().trim().to_string();
        let result = match &edit.kind {
            _ if name.is_empty() => {
                window.focus(&self.tree_focus);
                cx.notify();
                return;
            }
            EditKind::Rename(path) => self.rename_entry(path, &name, cx),
            EditKind::NewFolder(dir) => files::new_folder(dir, &name),
            EditKind::NewFile(dir) => new_sequence_file(dir, &name),
        };
        match result {
            Ok(path) => {
                window.focus(&self.tree_focus);
                self.selected = Some(path.clone());
                if matches!(edit.kind, EditKind::NewFile(_)) {
                    self.open(&path, window, cx);
                }
            }
            Err(e) => {
                self.set_notice(format!("{e:#}"), cx);
                // Keep the row open to fix the name, unless the click went elsewhere.
                let refocus = edit.input.read(cx).is_focused(window);
                if refocus {
                    self.tree_edit = Some(edit);
                }
            }
        }
        cx.notify();
    }

    fn rename_entry(&mut self, path: &Path, name: &str, cx: &mut Context<Self>) -> anyhow::Result<PathBuf> {
        let mut name = name.to_string();
        if !path.is_dir() {
            // "pUC19" from "pUC19.gb": keep the extension rather than lose the file.
            if Path::new(&name).extension().is_none() {
                if let Some(ext) = path.extension() {
                    name = format!("{name}.{}", ext.to_string_lossy());
                }
            }
            if !model::is_sequence_file(Path::new(&name)) {
                anyhow::bail!("{name} needs a sequence file extension (.edna, .gb, .fa, …) to stay in the explorer");
            }
        }
        let to = files::rename(path, &name)?;
        self.follow_move(path, &to, cx);
        Ok(to)
    }

    // ----- moves, copies, deletes --------------------------------------------------

    fn move_entry(&mut self, src: &Path, dir: &Path, _window: &mut Window, cx: &mut Context<Self>) {
        if src.parent() == Some(dir) || src == dir {
            return;
        }
        match files::move_into(src, dir) {
            Ok(to) => {
                self.follow_move(src, &to, cx);
                self.expanded.insert(dir.to_path_buf());
                self.selected = Some(to);
            }
            Err(e) => self.set_notice(format!("{e:#}"), cx),
        }
        cx.notify();
    }

    /// Point open tabs, expanded folders and the selection at `from`'s new place.
    fn follow_move(&mut self, from: &Path, to: &Path, cx: &mut Context<Self>) {
        for tab in &mut self.tabs {
            match &tab.content {
                TabContent::Editor(ed, _) => {
                    let new = files::retarget(&ed.read(cx).doc.path, from, to);
                    if let Some(new) = new {
                        ed.update(cx, |ed, cx| {
                            ed.doc.path = new;
                            cx.notify();
                        });
                    }
                }
                // A tool tab has no file to follow.
                TabContent::Tool(..) => {}
                TabContent::Failed(_) => {
                    if let Some(new) = files::retarget(&tab.path, from, to) {
                        tab.path = new;
                    }
                }
            }
        }
        self.expanded = self.expanded.drain().map(|p| files::retarget(&p, from, to).unwrap_or(p)).collect();
        if let Some(sel) = &self.selected {
            self.selected = Some(files::retarget(sel, from, to).unwrap_or_else(|| sel.clone()));
        }
    }

    fn duplicate_entry(&mut self, path: &Path, _window: &mut Window, cx: &mut Context<Self>) {
        match files::duplicate(path) {
            Ok(to) => self.selected = Some(to),
            Err(e) => self.set_notice(format!("{e:#}"), cx),
        }
    }

    /// Move to the trash after asking; where there's no trash (or it fails), offer to
    /// delete for good.
    fn delete_entry(&mut self, path: PathBuf, window: &mut Window, cx: &mut Context<Self>) {
        if path == self.root {
            return;
        }
        let name = files::display_name(&path);
        let unsaved = self
            .tabs
            .iter()
            .filter(|t| matches!(&t.content, TabContent::Editor(ed, _) if ed.read(cx).doc.dirty && ed.read(cx).doc.path.starts_with(&path)))
            .count();
        let what = if path.is_dir() { format!("the folder {name} and everything in it") } else { name.clone() };
        let note = match unsaved {
            0 => String::new(),
            1 => " An open tab with unsaved changes stays open.".into(),
            n => format!(" {n} open tabs with unsaved changes stay open."),
        };
        let (msg, detail, answers): (String, String, &[&str]) = if files::HAS_TRASH {
            (format!("Move {what} to the trash?"), format!("You can restore it from the trash.{note}"), &["Move to Trash", "Cancel"])
        } else {
            (format!("Delete {what}?"), format!("This can't be undone.{note}"), &["Delete", "Cancel"])
        };
        let answer = window.prompt(PromptLevel::Warning, &msg, Some(&detail), answers, cx);
        cx.spawn_in(window, async move |this, cx| {
            if answer.await != Ok(0) {
                return;
            }
            let trashed = if files::HAS_TRASH { Some(files::trash(&path)) } else { None };
            let fallback = match trashed {
                Some(Ok(())) => None,
                Some(Err(e)) => Some(format!("Couldn't move {name} to the trash: {e:#}")),
                None => {
                    let r = files::remove(&path);
                    this.update(cx, |ws, cx| ws.after_delete(&path, r, cx)).ok();
                    return;
                }
            };
            match fallback {
                None => {
                    this.update(cx, |ws, cx| ws.after_delete(&path, Ok(()), cx)).ok();
                }
                Some(why) => {
                    let Ok(answer) = this.update_in(cx, |_, window, cx| {
                        window.prompt(PromptLevel::Critical, &why, Some("Delete it permanently instead?"), &["Delete", "Cancel"], cx)
                    }) else {
                        return;
                    };
                    if answer.await == Ok(0) {
                        let r = files::remove(&path);
                        this.update(cx, |ws, cx| ws.after_delete(&path, r, cx)).ok();
                    }
                }
            }
        })
        .detach();
    }

    /// Close the clean tabs of deleted files; ones with unsaved changes stay, so their
    /// work can still be saved somewhere.
    fn after_delete(&mut self, path: &Path, result: anyhow::Result<()>, cx: &mut Context<Self>) {
        if let Err(e) = result {
            self.set_notice(format!("{e:#}"), cx);
            return;
        }
        self.expanded.retain(|p| !p.starts_with(path));
        if self.selected.as_deref().is_some_and(|s| s.starts_with(path)) {
            self.selected = None;
        }
        let gone = |t: &super::Tab| match &t.content {
            TabContent::Editor(ed, _) => {
                let doc = &ed.read(cx).doc;
                !doc.dirty && doc.path.starts_with(path)
            }
            TabContent::Tool(..) => false,
            TabContent::Failed(_) => t.path.starts_with(path),
        };
        let active_path = self.active.map(|a| self.tabs[a].path(cx));
        let before = self.tabs.len();
        let keep: Vec<bool> = self.tabs.iter().map(|t| !gone(t)).collect();
        if keep.iter().all(|&k| k) {
            cx.notify();
            return;
        }
        // Tasks tied to a closed editor go with it, as when its tab is closed.
        let manager = crate::tasks::manager(cx);
        for (tab, _) in self.tabs.iter().zip(&keep).filter(|(_, k)| !**k) {
            if let TabContent::Editor(ed, _) = &tab.content {
                let weak = ed.downgrade();
                let ids: Vec<_> = manager.read(cx).tasks().iter().filter(|t| t.editor == weak).map(|t| t.id).collect();
                manager.update(cx, |m, cx| ids.into_iter().for_each(|id| m.dismiss(id, cx)));
            }
        }
        let mut it = keep.iter();
        self.tabs.retain(|_| *it.next().unwrap());
        if self.tabs.len() != before {
            self.active = active_path
                .and_then(|p| self.tabs.iter().position(|t| t.path(cx) == p))
                .or_else(|| (!self.tabs.is_empty()).then(|| self.tabs.len() - 1));
        }
        cx.notify();
    }
}

/// Create an empty sequence file named `name` in `dir`, `.edna` unless the name says
/// another sequence format.
fn new_sequence_file(dir: &Path, name: &str) -> anyhow::Result<PathBuf> {
    files::check_name(name)?;
    let name = if model::is_sequence_file(Path::new(name)) { name.to_string() } else { format!("{name}.{}", crate::edna::EXTENSION) };
    let path = dir.join(&name);
    if path.symlink_metadata().is_ok() {
        anyhow::bail!("{name} already exists");
    }
    let mut doc = Document::new_untitled(&path);
    doc.untitled = false;
    let bytes = doc.serialize()?;
    model::write_atomic(&path, &bytes)?;
    Ok(path)
}

fn reveal_label() -> &'static str {
    if cfg!(target_os = "macos") {
        "Reveal in Finder"
    } else if cfg!(windows) {
        "Reveal in File Explorer"
    } else {
        "Reveal in File Manager"
    }
}
