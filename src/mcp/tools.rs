//! The MCP tools: reading and changing the documents open in Edict, and running
//! plugins on them.
//!
//! Positions are 1-based with both ends included, as GenBank and the app's own
//! labels count them; the model's are 0-based and half-open, and every conversion is
//! in this file.
//!
//! What a call may do is the user's choice ([`permissions`]). A change is first
//! planned ([`Change`]) against the document as it is; then it is refused, described
//! without being made (Read only), handed to the user to approve ([`approval`]), or
//! made. Made changes go through the editor, so they are undo steps, respect locks,
//! and are logged as "User (Model)".

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use gpui::{App, AppContext as _, Context, Entity, Window};
use serde_json::{json, Map, Value};

use super::permissions::{self, Kind, Permission};
use super::{approval, Call};
use crate::editor::{thousands, SeqEditor, Selection};
use crate::model::{self, Document, Feature, FeatureRecord};
use crate::plugins::dialog::{PluginView, Region, Subject, Target};
use crate::plugins::{self, manifest::Action, Plugin};
use crate::settings;
use crate::tasks::{self, TaskId, TaskStatus};
use crate::workspace::Workspace;

/// The most bases one `get_sequence` call returns.
const MAX_BASES: usize = 200_000;

type Out = Result<String, String>;

// ----- the list ----------------------------------------------------------------------

/// The tools as `tools/list` describes them.
pub fn list() -> Value {
    let document = json!({
        "type": "string",
        "description": "The document's path, as list_documents gives it, or its file name. Defaults to the file in the front tab."
    });
    let model = json!({
        "type": "string",
        "description": "The name of the model making this change, such as \"Claude Opus 5.5\". It is recorded in the file's history next to the user's name."
    });
    let segments = json!({
        "type": "array",
        "description": "The feature's pieces in order, each [start, end], 1-based and inclusive. A feature through the origin of a circular sequence is two pieces: [start, length] and [1, end].",
        "items": { "type": "array", "items": { "type": "integer" }, "minItems": 2, "maxItems": 2 },
        "minItems": 1
    });
    let qualifiers = json!({
        "type": "object",
        "description": "GenBank qualifiers, such as {\"gene\": \"lacZ\", \"note\": \"...\"}; null for a qualifier without a value. The label is set from label.",
        "additionalProperties": { "type": ["string", "null"] }
    });
    let strand = json!({ "type": "integer", "enum": [1, -1, 0], "description": "1 forward, -1 reverse, 0 none." });
    let read = json!({ "readOnlyHint": true });
    let write = json!({ "readOnlyHint": false, "destructiveHint": false });
    json!([
        {
            "name": "list_documents",
            "description": "List the sequence files open in Edict: path, length, topology, whether it has unsaved changes or is locked, its feature count and which is in front.",
            "inputSchema": { "type": "object", "properties": {} },
            "annotations": read,
        },
        {
            "name": "open_document",
            "description": "Open a sequence file (GenBank, FASTA, SnapGene, .edna and the other formats Edict reads) in a new tab, without bringing it to the front.",
            "inputSchema": { "type": "object", "properties": {
                "path": { "type": "string", "description": "Absolute, or relative to the workspace folder." }
            }, "required": ["path"] },
            "annotations": read,
        },
        {
            "name": "get_sequence",
            "description": "Read a document's bases, all of them or a range. At most 200,000 bases a call.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "start": { "type": "integer", "description": "First base, 1-based. Defaults to 1." },
                "end": { "type": "integer", "description": "Last base, inclusive. Defaults to the last base. Before start on a circular sequence, the range runs through the origin." }
            } },
            "annotations": read,
        },
        {
            "name": "list_features",
            "description": "List a document's features: index (to pass to edit_feature and remove_feature), type, label, strand, segments (1-based, inclusive) and qualifiers.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "start": { "type": "integer", "description": "Only features overlapping this range: its first base." },
                "end": { "type": "integer", "description": "Only features overlapping this range: its last base." }
            } },
            "annotations": read,
        },
        {
            "name": "get_selection",
            "description": "What the user has selected in a document, or where the cursor is.",
            "inputSchema": { "type": "object", "properties": { "document": document } },
            "annotations": read,
        },
        {
            "name": "insert_bases",
            "description": "Insert bases (IUPAC codes) so that they start at a position. Features spanning the point grow; ones after it move along.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "position": { "type": "integer", "description": "Where the first new base goes, 1-based: 1 puts them before the first base, length + 1 after the last." },
                "bases": { "type": "string" },
                "model": model
            }, "required": ["position", "bases", "model"] },
            "annotations": write,
        },
        {
            "name": "delete_bases",
            "description": "Delete a range of bases. Features shrink; ones left with no bases are removed.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "start": { "type": "integer", "description": "First base deleted, 1-based." },
                "end": { "type": "integer", "description": "Last base deleted, inclusive. Before start on a circular sequence, the range runs through the origin." },
                "model": model
            }, "required": ["start", "end", "model"] },
            "annotations": write,
        },
        {
            "name": "replace_bases",
            "description": "Replace a range of bases with others (IUPAC codes), as one change. The range does not run through the origin.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "start": { "type": "integer", "description": "First base replaced, 1-based." },
                "end": { "type": "integer", "description": "Last base replaced, inclusive." },
                "bases": { "type": "string", "description": "The new bases; empty deletes the range." },
                "model": model
            }, "required": ["start", "end", "bases", "model"] },
            "annotations": write,
        },
        {
            "name": "add_feature",
            "description": "Add a feature. A CDS gets its /translation worked out from the bases.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "type": { "type": "string", "description": "The GenBank feature key: CDS, gene, promoter, misc_feature, primer_bind, ..." },
                "label": { "type": "string" },
                "strand": strand,
                "segments": segments,
                "qualifiers": qualifiers,
                "model": model
            }, "required": ["type", "label", "strand", "segments", "model"] },
            "annotations": write,
        },
        {
            "name": "edit_feature",
            "description": "Change a feature: only the fields given change. Qualifiers given replace all the old ones.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "index": { "type": "integer", "description": "The feature's index, from list_features." },
                "type": { "type": "string" },
                "label": { "type": "string" },
                "strand": strand,
                "segments": segments,
                "qualifiers": qualifiers,
                "model": model
            }, "required": ["index", "model"] },
            "annotations": write,
        },
        {
            "name": "remove_feature",
            "description": "Remove a feature. Its bases stay. The features after it move down one index.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "index": { "type": "integer", "description": "The feature's index, from list_features." },
                "model": model
            }, "required": ["index", "model"] },
            "annotations": write,
        },
        {
            "name": "set_topology",
            "description": "Make a sequence circular or linear.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "circular": { "type": "boolean" },
                "model": model
            }, "required": ["circular", "model"] },
            "annotations": write,
        },
        {
            "name": "list_plugins",
            "description": "List the plugins installed in Edict: their actions (what each runs on and gives back), their settings, whether they can run, and what the user lets agents do with each.",
            "inputSchema": { "type": "object", "properties": {} },
            "annotations": read,
        },
        {
            "name": "run_plugin",
            "description": "Run a plugin action on a document, as a task in Edict's queue, and wait for it to finish. A feature action (such as structure prediction) runs on one feature; a region action (such as annotation) on a range, or the whole sequence. Returns what it found; whether that is then added to the file depends on what the user allows (see list_plugins).",
            "inputSchema": { "type": "object", "properties": {
                "plugin": { "type": "string", "description": "The plugin's id, from list_plugins." },
                "action": { "type": "string", "description": "The action's id. May be left out when the plugin has one action." },
                "document": document,
                "feature_index": { "type": "integer", "description": "For a feature action: the feature's index, from list_features." },
                "start": { "type": "integer", "description": "For a region action: the first base, 1-based. Leave out start and end for the whole sequence." },
                "end": { "type": "integer", "description": "For a region action: the last base, inclusive." },
                "settings": { "type": "object", "description": "Setting values by key, from list_plugins. Settings left out take the user's last values, or their defaults." },
                "model": model
            }, "required": ["plugin", "model"] },
            "annotations": write,
        },
        {
            "name": "blast",
            "description": "Search NCBI BLAST with a document's bases, all of them or a range, as a task in Edict's queue, and wait for the results. The file is not changed. The user may have to approve the search before it is sent, and NCBI searches take from under a minute to many minutes. Returns the hits, best first, with where each matches in the document.",
            "inputSchema": { "type": "object", "properties": {
                "document": document,
                "start": { "type": "integer", "description": "First base, 1-based. Leave out start and end for the whole sequence." },
                "end": { "type": "integer", "description": "Last base, inclusive. Before start on a circular sequence, the range runs through the origin." },
                "program": { "type": "string", "enum": ["megablast", "dc-megablast", "blastn", "blastx", "tblastx"], "description": "Defaults to the user's last choice, else megablast. blastx searches proteins with the translated bases." },
                "database": { "type": "string", "description": "Nucleotide: core_nt, nt, refseq_select_rna, refseq_rna, pdbnt. Protein (blastx): clustered_nr, nr, refseq_select, refseq_protein, swissprot, pdb. Defaults to the user's last choice for the program." },
                "organisms": { "type": "string", "description": "Only these organisms: names or taxids, comma-separated." },
                "exclude_organisms": { "type": "string", "description": "Leave out these organisms: names or taxids, comma-separated." },
                "expect": { "type": "number", "description": "E-value threshold. Defaults to the user's, else 0.05." },
                "max_targets": { "type": "integer", "enum": [10, 50, 100, 250, 500, 1000, 5000], "description": "How many hits NCBI returns at most." },
                "max_hits": { "type": "integer", "description": "How many hits to report here. Default 25; the rest stay in Edict's results." },
                "model": model
            }, "required": ["model"] },
            "annotations": { "readOnlyHint": true, "openWorldHint": true },
        },
    ])
}

// ----- running a call ----------------------------------------------------------------

/// Run a tool call against the workspace, answering it now or, when it waits on a
/// plugin or on the user, later.
pub fn call(ws: &mut Workspace, call: Call, window: &mut Window, cx: &mut Context<Workspace>) {
    let Call { tool, args, reply } = call;
    let a = Args(&args);
    let shared = settings::shared();
    let refused = |what: &str| {
        Err(format!(
            "Denied: the user does not let agents {what}. They can change that in Edict's Settings → Agents."
        ))
    };
    let result: Out = match tool.as_str() {
        "run_plugin" => return run_plugin(ws, &a, reply, cx),
        t => match permissions::kind_of(t) {
            None => Err(format!("No tool called {t}")),
            Some(kind) => match permissions::get(&shared, t, kind) {
                Permission::Deny => refused(&describe_tool(t)),
                level if kind == Kind::Search => return blast(ws, &a, level, reply, cx),
                _ if kind == Kind::Read => read(ws, t, &a, window, cx),
                level => return edit(ws, t, &a, level, reply, cx),
            },
        },
    };
    reply.send(result).ok();
}

fn describe_tool(tool: &str) -> String {
    let what = permissions::TOOLS.iter().find(|t| t.0 == tool).map_or(tool, |t| t.2);
    let mut what = what.to_string();
    if let Some(first) = what.get(..1) {
        what.replace_range(..1, &first.to_lowercase());
    }
    what
}

fn read(ws: &mut Workspace, tool: &str, a: &Args, window: &mut Window, cx: &mut Context<Workspace>) -> Out {
    match tool {
        "list_documents" => list_documents(ws, cx),
        "open_document" => {
            let path = resolve_path(ws.root(), a.str("path")?.ok_or("path is required")?);
            let ed = ws.open_for_agent(&path, window, cx)?;
            Ok(pretty(&describe(ws.root(), &ed.read(cx).doc, false)))
        }
        "get_sequence" => {
            let ed = document(ws, a, cx)?;
            get_sequence(&ed.read(cx).doc, a)
        }
        "list_features" => {
            let ed = document(ws, a, cx)?;
            list_features(&ed.read(cx).doc, a)
        }
        "get_selection" => {
            let ed = document(ws, a, cx)?;
            let ed = ed.read(cx);
            let sel = ed.selection();
            let len = ed.doc.len();
            Ok(pretty(&if sel.is_empty() {
                json!({ "selected": false, "cursor": ed.cursor() + 1, "length": len })
            } else {
                json!({ "selected": true, "start": sel.start + 1, "end": sel.end, "length": len, "bases": sel.bp(len) })
            }))
        }
        "list_plugins" => Ok(list_plugins(cx)),
        other => Err(format!("No tool called {other}")),
    }
}

/// The name a change is logged under: "User (Model)".
fn author(a: &Args) -> Result<String, String> {
    let model = a.str("model")?.map(str::trim).filter(|m| !m.is_empty()).ok_or("model is required: the name of the model making the change")?;
    let user = model::author().unwrap_or_else(|| "Agent".into());
    Ok(format!("{user} ({model})"))
}

fn edit(ws: &mut Workspace, tool: &str, a: &Args, level: Permission, reply: super::Reply, cx: &mut Context<Workspace>) {
    let planned = (|| {
        let ed = document(ws, a, cx)?;
        let author = author(a)?;
        let doc = &ed.read(cx).doc;
        if doc.locked {
            return Err("The document is locked against editing; the user can unlock it in the Sequence Info pane.".to_string());
        }
        let change = plan(doc, tool, a)?;
        Ok((ed, author, change))
    })();
    let (ed, author, change) = match planned {
        Ok(p) => p,
        Err(e) => return drop(reply.send(Err(e))),
    };
    let doc_name = ed.read(cx).doc.name.clone();
    let what = change.describe();
    match level {
        Permission::ReadOnly => {
            reply.send(Ok(format!("Not applied: the user lets agents only try this, not do it (Read only). It would {what} in {doc_name}."))).ok();
        }
        Permission::Write => {
            reply.send(ed.update(cx, |ed, cx| change.apply(ed, &author, cx))).ok();
        }
        Permission::Ask => {
            let forward = ws.terminal_in_front(cx);
            approval::ask(approval::Request { editor: ed.downgrade(), author, tool: tool.to_string(), doc_name, what, change, reply }, forward, cx);
        }
        Permission::Deny | Permission::AskRun => unreachable!("an edit is never Deny or Ask run here"),
    }
}

// ----- changes -----------------------------------------------------------------------

/// A change to a document, planned against it as it was asked for, and checked
/// again when it is made: under Ask, the user may edit in between.
pub enum Change {
    /// Bases to put at a 0-based gap.
    Insert { pos: usize, bases: Vec<u8> },
    /// `[start, end)`, through the origin when `start > end`.
    Delete { start: usize, end: usize },
    Replace { start: usize, end: usize, bases: Vec<u8> },
    AddFeature(FeatureRecord),
    EditFeature { ix: usize, before: FeatureRecord, after: FeatureRecord, cuts: (bool, bool) },
    RemoveFeature { ix: usize, before: FeatureRecord },
    Topology(bool),
}

impl Change {
    /// What it does, to follow "It would" or "wants to".
    pub fn describe(&self) -> String {
        let span = |s: usize, e: usize| format!("{}–{}", thousands(s + 1), thousands(e));
        let bases = |b: &[u8]| {
            let shown = String::from_utf8_lossy(&b[..b.len().min(30)]).into_owned();
            if b.len() > 30 { format!("{shown}…") } else { shown }
        };
        let feature = |r: &FeatureRecord| {
            let at = r.extent().map(|(s, e)| format!(" at {}", span(s, e))).unwrap_or_default();
            format!("{} “{}”{at}", r.kind, r.label)
        };
        match self {
            Change::Insert { pos, bases: b } => format!("insert {} bp ({}) at {}", thousands(b.len()), bases(b), thousands(pos + 1)),
            Change::Delete { start, end } if start <= end => format!("delete bases {} ({} bp)", span(*start, *end), thousands(end - start)),
            Change::Delete { start, end } => format!("delete bases {} through the origin", span(*start, *end)),
            Change::Replace { start, end, bases: b } if b.is_empty() => format!("delete bases {} ({} bp)", span(*start, *end), thousands(end - start)),
            Change::Replace { start, end, bases: b } => {
                format!("replace bases {} ({} bp) with {} bp ({})", span(*start, *end), thousands(end - start), thousands(b.len()), bases(b))
            }
            Change::AddFeature(r) => format!("add {}", feature(r)),
            Change::EditFeature { ix, before, after, .. } => {
                let mut what = Vec::new();
                if before.kind != after.kind {
                    what.push(format!("type to {}", after.kind));
                }
                if before.label != after.label {
                    what.push(format!("label to “{}”", after.label));
                }
                if before.strand != after.strand {
                    what.push(format!("strand to {}", after.strand));
                }
                if before.segments != after.segments {
                    let at = after.extent().map(|(s, e)| span(s, e)).unwrap_or_default();
                    what.push(format!("location to {at}"));
                }
                if before.qualifiers.iter().filter(|q| q.0 != "label") .ne(after.qualifiers.iter().filter(|q| q.0 != "label")) {
                    what.push("qualifiers".into());
                }
                format!("change feature {ix} ({}): {}", feature(before), what.join(", "))
            }
            Change::RemoveFeature { ix, before } => format!("remove feature {ix} ({})", feature(before)),
            Change::Topology(c) => format!("make the sequence {}", if *c { "circular" } else { "linear" }),
        }
    }

    /// Make the change for `author`, checking first that it still fits the document,
    /// and select what changed.
    pub fn apply(self, ed: &mut SeqEditor, author: &str, cx: &mut Context<SeqEditor>) -> Out {
        if ed.doc.locked {
            return Err("The document is locked against editing.".into());
        }
        let what = self.describe();
        let len = ed.doc.len();
        let gone = || "The document has changed since this was asked for, so it no longer fits. Look again and retry.".to_string();
        let select = match self {
            Change::Insert { pos, bases } => {
                if pos > len {
                    return Err(gone());
                }
                blocked(ed.doc.insert_blocked(pos), cx)?;
                ed.agent_edit(author, |d| d.insert(pos, &bases));
                (pos, pos + bases.len())
            }
            Change::Delete { start, end } if start <= end => {
                if end > len {
                    return Err(gone());
                }
                blocked(ed.doc.delete_blocked(start, end), cx)?;
                ed.agent_edit(author, |d| d.delete(start, end));
                (start, start)
            }
            Change::Delete { start, end } => {
                if start > len || !ed.doc.circular {
                    return Err(gone());
                }
                blocked(ed.doc.delete_across_origin_blocked(start, end), cx)?;
                ed.agent_edit(author, |d| d.delete_across_origin(start, end));
                (0, 0)
            }
            Change::Replace { start, end, bases } => {
                if end > len {
                    return Err(gone());
                }
                blocked(ed.doc.delete_blocked(start, end).or_else(|| (!bases.is_empty()).then(|| ed.doc.insert_blocked(start)).flatten()), cx)?;
                let n = bases.len();
                if !ed.agent_edit(author, |d| d.apply_changes(vec![(start, end, bases)], Vec::new())) {
                    return Err("Nothing changed".into());
                }
                (start, start + n)
            }
            Change::AddFeature(record) => {
                if record.segments.iter().any(|g| g[1] > len) {
                    return Err(gone());
                }
                let at = record.extent().unwrap_or((0, 0));
                ed.agent_edit(author, |d| d.add_feature(record.to_feature()));
                at
            }
            Change::EditFeature { ix, before, after, cuts } => {
                let ix = find_feature(&ed.doc, ix, &before).ok_or_else(gone)?;
                if after.segments.iter().any(|g| g[1] > len) {
                    return Err(gone());
                }
                let at = after.extent().unwrap_or((0, 0));
                let mut feature = after.to_feature();
                // Keep whatever says the feature is cut short at an end.
                feature.set_cuts(cuts);
                ed.agent_edit(author, |d| d.replace_feature(ix, feature));
                at
            }
            Change::RemoveFeature { ix, before } => {
                let ix = find_feature(&ed.doc, ix, &before).ok_or_else(gone)?;
                let at = before.extent().map_or(0, |e| e.0);
                ed.agent_edit(author, |d| d.remove_feature(ix));
                (at, at)
            }
            Change::Topology(to) => {
                if ed.doc.circular == to {
                    return Ok(format!("Already {}", if to { "circular" } else { "linear" }));
                }
                blocked(ed.doc.topology_blocked(to), cx)?;
                ed.agent_edit(author, |d| d.set_circular(to));
                (0, 0)
            }
        };
        let len = ed.doc.len();
        ed.select(select.0.min(len), select.1.min(len), false, Some(format!("{author}: {what}").into()), cx);
        Ok(format!("Done: {what}. The sequence is now {} bp.", thousands(len)))
    }
}

/// Feature `ix` if it is still `before`, or wherever `before` has moved to.
fn find_feature(doc: &Document, ix: usize, before: &FeatureRecord) -> Option<usize> {
    let same = |f: &Feature| FeatureRecord::of(f) == *before;
    if doc.features.get(ix).is_some_and(same) {
        return Some(ix);
    }
    doc.features.iter().position(same)
}

/// Check a change against the document and plan it.
fn plan(doc: &Document, tool: &str, a: &Args) -> Result<Change, String> {
    let len = doc.len();
    Ok(match tool {
        "insert_bases" => {
            let pos = a.int("position")?.ok_or("position is required")?;
            if pos < 1 || pos > len + 1 {
                return Err(format!("position must be 1 to {} (the length plus one)", len + 1));
            }
            let bases = bases(a.str("bases")?.ok_or("bases is required")?)?;
            if bases.is_empty() {
                return Err("bases is empty".into());
            }
            blocked_doc(doc.insert_blocked(pos - 1))?;
            Change::Insert { pos: pos - 1, bases }
        }
        "delete_bases" => {
            let (start, end) = range(a, len, doc.circular)?;
            blocked_doc(if start <= end { doc.delete_blocked(start, end) } else { doc.delete_across_origin_blocked(start, end) })?;
            Change::Delete { start, end }
        }
        "replace_bases" => {
            let (start, end) = range(a, len, false)?;
            let bases = bases(a.str("bases")?.ok_or("bases is required")?)?;
            blocked_doc(doc.delete_blocked(start, end))?;
            Change::Replace { start, end, bases }
        }
        "add_feature" => {
            let kind = a.str("type")?.ok_or("type is required")?.trim().to_string();
            if kind.is_empty() {
                return Err("type is empty".into());
            }
            let label = a.str("label")?.ok_or("label is required")?.to_string();
            let strand = strand(a)?.ok_or("strand is required")?;
            let segments = segments(a, len)?.ok_or("segments is required")?;
            let mut qualifiers = qualifiers(a)?.unwrap_or_default();
            set_label(&mut qualifiers, &label);
            Change::AddFeature(FeatureRecord { kind, label, strand, segments: segments.iter().map(|&(s, e)| [s, e]).collect(), qualifiers })
        }
        "edit_feature" => {
            let ix = index(a, doc.features.len())?;
            let before = FeatureRecord::of(&doc.features[ix]);
            let mut after = before.clone();
            if let Some(k) = a.str("type")? {
                after.kind = k.trim().to_string();
            }
            if let Some(s) = strand(a)? {
                after.strand = s;
            }
            if let Some(segs) = segments(a, len)? {
                after.segments = segs.iter().map(|&(s, e)| [s, e]).collect();
            }
            if let Some(q) = qualifiers(a)? {
                after.qualifiers = q;
            }
            if let Some(l) = a.str("label")? {
                after.label = l.to_string();
            }
            let label = after.label.clone();
            set_label(&mut after.qualifiers, &label);
            if after == before {
                return Err("Nothing to change: the fields given are what the feature has".into());
            }
            Change::EditFeature { ix, before, after, cuts: doc.features[ix].cuts() }
        }
        "remove_feature" => {
            let ix = index(a, doc.features.len())?;
            Change::RemoveFeature { ix, before: FeatureRecord::of(&doc.features[ix]) }
        }
        "set_topology" => {
            let to = a.0.get("circular").and_then(Value::as_bool).ok_or("circular is required (true or false)")?;
            if to == doc.circular {
                return Err(format!("It is already {}", if to { "circular" } else { "linear" }));
            }
            blocked_doc(doc.topology_blocked(to))?;
            Change::Topology(to)
        }
        other => return Err(format!("No tool called {other}")),
    })
}

// ----- plugins -----------------------------------------------------------------------

fn installed(cx: &App) -> Vec<Arc<Plugin>> {
    cx.try_global::<plugins::Registry>().map(|r| r.plugins.clone()).unwrap_or_default()
}

fn plugin_permission(id: &str) -> Permission {
    permissions::get(&settings::shared(), &permissions::plugin_key(id), Kind::Plugin)
}

fn list_plugins(cx: &App) -> String {
    let out: Vec<Value> = installed(cx)
        .iter()
        .map(|p| {
            let level = plugin_permission(p.id());
            let actions: Vec<Value> = p
                .manifest
                .actions
                .iter()
                .filter(|a| !a.on_tool())
                .map(|a| {
                    json!({
                        "id": a.id,
                        "label": a.label.trim_end_matches('…'),
                        "runs_on": a.on,
                        "feature_types": a.kinds,
                        "gives": a.output,
                        "description": a.description,
                    })
                })
                .collect();
            let settings: Vec<Value> = p
                .manifest
                .settings
                .iter()
                .map(|s| {
                    json!({
                        "key": s.key,
                        "label": s.label,
                        "type": format!("{:?}", s.ty).to_lowercase(),
                        "choices": s.choices.iter().map(|c| c.value()).collect::<Vec<_>>(),
                        "min": s.min,
                        "max": s.max,
                        "default": s.default_text(),
                        "help": s.help,
                        "only_for_actions": s.actions,
                    })
                })
                .collect();
            json!({
                "id": p.id(),
                "name": p.manifest.name,
                "description": p.manifest.description,
                "allowed": match level {
                    Permission::Deny => "no: the user denies agents this plugin",
                    Permission::ReadOnly => "run only: its results come back but are not added to the file",
                    Permission::Ask | Permission::AskRun => "run, and the user decides whether to add the results",
                    Permission::Write => "run and add the results",
                },
                "can_run": p.resolve_env().is_ok(),
                "actions": actions,
                "settings": settings,
            })
        })
        .collect();
    if out.is_empty() {
        return "No plugins are installed.".into();
    }
    pretty(&Value::Array(out))
}

/// A plugin run an agent asked for, followed until there is an answer.
struct Watch {
    id: TaskId,
    view: Entity<PluginView>,
    level: Permission,
    name: String,
    /// The result, taken as soon as it is in: the task, which holds it, may go.
    report: Option<String>,
    shown: bool,
}

fn run_plugin(ws: &mut Workspace, a: &Args, reply: super::Reply, cx: &mut Context<Workspace>) {
    match start_plugin(ws, a, cx) {
        Err(e) => drop(reply.send(Err(e))),
        Ok(mut watch) => {
            cx.spawn(async move |this, cx| loop {
                cx.background_executor().timer(Duration::from_millis(300)).await;
                match this.update(cx, |ws, cx| poll(ws, &mut watch, cx)) {
                    Ok(None) => continue,
                    Ok(Some(answer)) => break drop(reply.send(answer)),
                    Err(_) => break drop(reply.send(Err("Edict is closing".into()))),
                }
            })
            .detach();
        }
    }
}

fn start_plugin(ws: &mut Workspace, a: &Args, cx: &mut Context<Workspace>) -> Result<Watch, String> {
    let pid = a.str("plugin")?.ok_or("plugin is required: an id from list_plugins")?;
    let plugin = installed(cx)
        .into_iter()
        .find(|p| p.id() == pid || p.manifest.name.eq_ignore_ascii_case(pid))
        .ok_or_else(|| format!("No plugin called {pid}; list_plugins shows what is installed"))?;
    let level = plugin_permission(plugin.id());
    if level == Permission::Deny {
        return Err(format!("Denied: the user does not let agents run {}. They can change that in Edict's Settings → Agents.", plugin.manifest.name));
    }
    let usable: Vec<&Action> = plugin.manifest.actions.iter().filter(|x| !x.on_tool()).collect();
    let action = match a.str("action")? {
        Some(id) => usable.iter().find(|x| x.id == id).copied().ok_or_else(|| format!("{} has no action {id}", plugin.manifest.name))?,
        None if usable.len() == 1 => usable[0],
        None => return Err(format!("{} has several actions; say which: {}", plugin.manifest.name, usable.iter().map(|x| x.id.as_str()).collect::<Vec<_>>().join(", "))),
    }
    .clone();
    let author = author(a)?;
    let ed = document(ws, a, cx)?;
    let values = plugin_values(&plugin, &action, a)?;
    let (subject, title) = {
        let doc = &ed.read(cx).doc;
        if doc.len() == 0 {
            return Err("The sequence is empty".into());
        }
        if action.on_region() {
            let sel = match (a.int("start")?, a.int("end")?) {
                (None, None) => Selection::default(),
                (Some(s), Some(e)) => {
                    let (start, end) = check_range(s, e, doc.len(), doc.circular)?;
                    Selection { start, end }
                }
                _ => return Err("Give both start and end, or neither for the whole sequence".into()),
            };
            let region = Region::of(doc, sel);
            let where_ = if region.whole { doc.name.clone() } else { format!("{} bp of {}", thousands(region.bases.len()), doc.name) };
            (Subject::Region(region), where_)
        } else {
            let ix = a.0.get("feature_index").and_then(Value::as_u64).ok_or("feature_index is required for this action: a feature's index from list_features")? as usize;
            let feature = doc.features.get(ix).cloned().ok_or_else(|| format!("There is no feature {ix}"))?;
            if !action.offered_for(&feature.kind) {
                return Err(format!("{} runs on {} features, not {}", action.label.trim_end_matches('…'), action.kinds.join(" or "), feature.kind));
            }
            let protein = Target::protein(&doc.seq, &feature)?;
            let title = feature.label.clone();
            (Subject::Feature(Target { feature_ix: ix, feature, protein, doc_name: doc.name.clone() }), title)
        }
    };
    let manager = tasks::manager(cx);
    let title = format!("{} · {title}", action.label.trim_end_matches('…'));
    let editor = ed.downgrade();
    let mut made: Option<Entity<PluginView>> = None;
    let id = manager.update(cx, |m, cx| {
        let front = m.foreground;
        let id = m.create(plugin.manifest.name.clone(), title, editor.clone(), |id, cx| {
            let view = cx.new(|cx| PluginView::new(id, editor, plugin.clone(), action.clone(), subject, cx));
            made = Some(view.clone());
            view.into()
        }, cx);
        // It joins the queue without covering the screen.
        m.foreground = front;
        id
    });
    let view = made.expect("the view was made");
    if let Err(e) = view.update(cx, |v, cx| v.start_for_agent(values, author, cx)) {
        manager.update(cx, |m, cx| m.dismiss(id, cx));
        return Err(e);
    }
    Ok(Watch { id, view, level, name: plugin.manifest.name.clone(), report: None, shown: false })
}

/// The values for the plugin's settings: the agent's, else the user's last ones,
/// else the defaults.
fn plugin_values(plugin: &Plugin, action: &Action, a: &Args) -> Result<Map<String, Value>, String> {
    let given = match a.0.get("settings") {
        None | Some(Value::Null) => Map::new(),
        Some(Value::Object(m)) => m.clone(),
        Some(_) => return Err("settings must be an object of key: value".into()),
    };
    let applicable: Vec<_> = plugin.manifest.settings.iter().filter(|s| s.applies_to(&action.id)).collect();
    if let Some(k) = given.keys().find(|k| !applicable.iter().any(|s| &s.key == *k)) {
        let keys: Vec<&str> = applicable.iter().map(|s| s.key.as_str()).collect();
        return Err(format!("{} has no setting {k} for this action; it has: {}", plugin.manifest.name, keys.join(", ")));
    }
    let saved = plugin.saved();
    let mut out = Map::new();
    for s in applicable {
        let text = match given.get(&s.key) {
            Some(Value::String(t)) => t.clone(),
            Some(Value::Null) | None => saved.get(&s.key).filter(|v| s.value(v).is_ok()).cloned().unwrap_or_else(|| s.default_text()),
            Some(v) => v.to_string(),
        };
        out.insert(s.key.clone(), s.value(&text).map_err(|e| format!("{}: {e}", s.key))?);
    }
    Ok(out)
}

/// Where a plugin run has got to: `Some` once there is an answer for the agent.
fn poll(ws: &mut Workspace, w: &mut Watch, cx: &mut Context<Workspace>) -> Option<Out> {
    let manager = tasks::manager(cx);
    let status = manager.read(cx).task(w.id).map(|t| t.status.clone());
    match status {
        None => Some(match (&w.report, w.view.read(cx).applied()) {
            (Some(r), Some(done)) => Ok(format!("{r}\n\nThe user approved it: {done}.")),
            (Some(r), None) => Ok(format!("{r}\n\nThe user closed the results without adding them to the file.")),
            (None, _) => Err(format!("The user stopped the {} run in Edict.", w.name)),
        }),
        Some(TaskStatus::Failed(e)) => Some(Err(format!("{} failed: {e}", w.name))),
        Some(TaskStatus::Cancelled) => Some(Err(format!("The {} run was cancelled in Edict.", w.name))),
        Some(TaskStatus::Done) => {
            if w.report.is_none() {
                w.report = Some(w.view.update(cx, |v, cx| v.agent_report(cx)).map(|r| pretty(&r)).unwrap_or_default());
            }
            let report = w.report.clone().unwrap_or_default();
            match w.level {
                Permission::ReadOnly => {
                    // From here the results are the user's to add, as theirs.
                    w.view.update(cx, |v, _| v.hand_to_user());
                    Some(Ok(format!(
                        "{report}\n\nNot added to the file: the user lets agents run this plugin but not apply its results (Read only). The results wait in Edict's task list for the user."
                    )))
                }
                Permission::Write => Some(w.view.update(cx, |v, cx| v.apply_for_agent(cx)).map(|done| format!("{report}\n\nApplied: {done}."))),
                Permission::Ask => {
                    if let Some(done) = w.view.read(cx).applied() {
                        return Some(Ok(format!("{report}\n\nThe user approved it: {done}.")));
                    }
                    if !w.shown {
                        w.shown = true;
                        // Up front if the user is at the terminal; otherwise it waits,
                        // marked new, in the task list.
                        if ws.terminal_in_front(cx) {
                            manager.update(cx, |m, cx| m.bring_forward(w.id, cx));
                        }
                    }
                    None
                }
                Permission::Deny | Permission::AskRun => Some(Err("Denied".into())),
            }
        }
        Some(_) => None,
    }
}

// ----- BLAST -------------------------------------------------------------------------

/// Search NCBI for an agent: sent straight away when allowed, else once the user
/// presses Run in the search's dialog. The reply comes when the results are in.
fn blast(ws: &mut Workspace, a: &Args, level: Permission, reply: super::Reply, cx: &mut Context<Workspace>) {
    match start_blast(ws, a, level, cx) {
        Err(e) => drop(reply.send(Err(e))),
        Ok(mut watch) => {
            cx.spawn(async move |_, cx| loop {
                cx.background_executor().timer(Duration::from_millis(500)).await;
                match cx.update(|cx| poll_blast(&mut watch, cx)) {
                    Ok(None) => continue,
                    Ok(Some(answer)) => break drop(reply.send(answer)),
                    Err(_) => break drop(reply.send(Err("Edict is closing".into()))),
                }
            })
            .detach();
        }
    }
}

struct BlastWatch {
    id: TaskId,
    /// Where the searched bases start in the document (0-based), and its length.
    start: usize,
    len: usize,
    max_hits: usize,
    sent: bool,
}

fn start_blast(ws: &mut Workspace, a: &Args, level: Permission, cx: &mut Context<Workspace>) -> Result<BlastWatch, String> {
    use crate::blast::{dialog::BlastView, Options, Program, MAX_TARGETS};
    let model = a.str("model")?.map(str::trim).filter(|m| !m.is_empty()).ok_or("model is required: the name of the model asking")?.to_string();
    if settings::shared().email.is_none_or(|e| e.trim().is_empty()) {
        return Err("NCBI asks for a contact email with each search, and the user hasn't given one. They can add it in Edict's Settings → Keys.".into());
    }
    let ed = document(ws, a, cx)?;
    let region = {
        let doc = &ed.read(cx).doc;
        let len = doc.len();
        if len == 0 {
            return Err("The sequence is empty".into());
        }
        let (start, end) = match (a.int("start")?, a.int("end")?) {
            (None, None) => (0, len),
            (Some(s), Some(e)) => check_range(s, e, len, doc.circular)?,
            _ => return Err("Give both start and end, or neither for the whole sequence".into()),
        };
        crate::blast::dialog::Region { start, end, bases: Selection { start, end }.bases(&doc.seq), doc_name: doc.name.clone(), version: doc.version }
    };

    let mut options = Options::from_map(&settings::shared().blast);
    options.title.clear();
    if let Some(p) = a.str("program")? {
        options.set_program(Program::from_id(p).ok_or_else(|| format!("No BLAST program {p}: use megablast, dc-megablast, blastn, blastx or tblastx"))?);
    }
    if let Some(db) = a.str("database")? {
        let known = options.program.databases();
        if !known.iter().any(|(id, _)| *id == db) {
            let ids: Vec<&str> = known.iter().map(|(id, _)| *id).collect();
            return Err(format!("{} searches these databases: {}", options.program.id(), ids.join(", ")));
        }
        options.database = db.to_string();
    }
    if let Some(o) = a.str("organisms")? {
        options.organisms = o.to_string();
    }
    if let Some(o) = a.str("exclude_organisms")? {
        options.exclude_organisms = o.to_string();
    }
    match a.0.get("expect") {
        None | Some(Value::Null) => {}
        Some(Value::Number(n)) => options.expect = n.to_string(),
        Some(Value::String(s)) => options.expect = s.clone(),
        Some(_) => return Err("expect must be a number".into()),
    }
    if let Some(n) = a.int("max_targets")? {
        let n = u32::try_from(n).ok().filter(|n| MAX_TARGETS.contains(n)).ok_or("max_targets must be 10, 50, 100, 250, 500, 1000 or 5000")?;
        options.max_targets = n;
    }
    if let Some(p) = options.problem() {
        return Err(p);
    }
    let max_hits = a.int("max_hits")?.unwrap_or(25).max(1);

    let (start, len) = (region.start, ed.read(cx).doc.len());
    let who = model.clone();
    let title = format!("{model} wants to BLAST {}", region.describe());
    let editor = ed.downgrade();
    let manager = tasks::manager(cx);
    let mut made: Option<Entity<BlastView>> = None;
    let make = |id, cx: &mut Context<tasks::TaskManager>| {
        let view = cx.new(|cx| BlastView::for_agent(id, editor.clone(), region, options, who, cx));
        made = Some(view.clone());
        view.into()
    };
    let id = if level == Permission::AskRun {
        // The user decides: up front if they're at the terminal, else in the task list.
        let forward = ws.terminal_in_front(cx);
        manager.update(cx, |m, cx| m.waiting("BLAST", title, ed.downgrade(), make, forward, cx))
    } else {
        let id = manager.update(cx, |m, cx| {
            let front = m.foreground;
            let id = m.create("BLAST", title, ed.downgrade(), make, cx);
            m.foreground = front;
            id
        });
        let view = made.expect("the view was made");
        if let Err(e) = view.update(cx, |v, cx| v.start_for_agent(cx)) {
            manager.update(cx, |m, cx| m.dismiss(id, cx));
            return Err(e);
        }
        id
    };
    Ok(BlastWatch { id, start, len, max_hits, sent: false })
}

fn poll_blast(w: &mut BlastWatch, cx: &mut App) -> Option<Out> {
    let manager = tasks::manager(cx);
    let m = manager.read(cx);
    let Some(task) = m.task(w.id) else {
        return Some(Err(if w.sent { "The user stopped the search in Edict." } else { "The user declined the search." }.into()));
    };
    match &task.status {
        TaskStatus::Draft | TaskStatus::Waiting => None,
        TaskStatus::Queued | TaskStatus::Running | TaskStatus::Cancelling => {
            w.sent = true;
            None
        }
        TaskStatus::Failed(e) => Some(Err(format!("The BLAST search failed: {e}"))),
        TaskStatus::Cancelled => Some(Err("The BLAST search was cancelled in Edict.".into())),
        TaskStatus::Done => {
            let res = task.output.clone().and_then(|o| o.downcast::<crate::blast::BlastResults>().ok());
            Some(res.map(|r| pretty(&blast_report(&r, w))).ok_or_else(|| "The search finished without results".to_string()))
        }
    }
}

/// The hits for the agent, best first, with where each matches in the document.
fn blast_report(r: &crate::blast::BlastResults, w: &BlastWatch) -> Value {
    // Query positions are 1-based within the bases sent; the document's may wrap.
    let in_doc = |q: usize| (w.start + q - 1) % w.len.max(1) + 1;
    let hits: Vec<Value> = r
        .hits
        .iter()
        .take(w.max_hits)
        .map(|h| {
            let best = h.hsps.iter().min_by(|a, b| a.evalue.total_cmp(&b.evalue));
            let mut v = json!({
                "accession": h.accession_version(),
                "title": h.title(),
                "organism": h.first().and_then(|d| d.sciname.clone()),
                "taxid": h.first().and_then(|d| d.taxid),
                "subject_length": h.len,
                "matches": h.hsps.len(),
            });
            if let Some(p) = best {
                let (qs, qe) = p.query_span();
                v["best"] = json!({
                    "evalue": p.evalue,
                    "bit_score": p.bit_score,
                    "identity_percent": (p.identity_pct() * 10.0).round() / 10.0,
                    "align_length": p.align_len,
                    "gaps": p.gaps,
                    "strand": p.strand(),
                    "document_start": in_doc(qs),
                    "document_end": in_doc(qe),
                    "subject_start": p.hit_from,
                    "subject_end": p.hit_to,
                });
            }
            v
        })
        .collect();
    json!({
        "rid": r.rid,
        "report": r.report_url(),
        "program": r.program,
        "database": r.database,
        "query_length": r.query_len,
        "hits_found": r.hits.len(),
        "hits": hits,
        "message": r.message,
        "note": "The full results stay in Edict's task list, where the user can turn matches into features.",
    })
}

// ----- reading -----------------------------------------------------------------------

fn list_documents(ws: &Workspace, cx: &Context<Workspace>) -> Out {
    let docs: Vec<Value> = ws.agent_documents().iter().map(|(ed, front)| describe(ws.root(), &ed.read(cx).doc, *front)).collect();
    if docs.is_empty() {
        return Ok("No sequence files are open. Use open_document to open one.".into());
    }
    Ok(pretty(&Value::Array(docs)))
}

fn describe(root: &Path, doc: &Document, front: bool) -> Value {
    json!({
        "document": shown_path(root, &doc.path),
        "name": doc.name,
        "length": doc.len(),
        "topology": if doc.circular { "circular" } else { "linear" },
        "unsaved_changes": doc.dirty,
        "locked": doc.locked,
        "features": doc.features.len(),
        "front": front,
    })
}

fn get_sequence(doc: &Document, a: &Args) -> Out {
    let len = doc.len();
    if len == 0 {
        return Ok(pretty(&json!({ "length": 0, "bases": "" })));
    }
    let start = a.int("start")?.unwrap_or(1);
    let end = a.int("end")?.unwrap_or(len);
    let (s, e) = check_range(start, end, len, doc.circular)?;
    let bases: Vec<u8> = if s <= e { doc.seq[s..e].to_vec() } else { [&doc.seq[s..], &doc.seq[..e]].concat() };
    if bases.len() > MAX_BASES {
        return Err(format!("That is {} bases; ask for at most {} at a time with start and end", thousands(bases.len()), thousands(MAX_BASES)));
    }
    Ok(pretty(&json!({
        "length": len,
        "topology": if doc.circular { "circular" } else { "linear" },
        "start": start,
        "end": end,
        "bases": String::from_utf8_lossy(&bases),
    })))
}

/// A feature as the tools show it: 1-based inclusive segments, qualifiers by name.
pub fn feature_json(ix: Option<usize>, r: &FeatureRecord) -> Value {
    let mut q = Map::new();
    for (k, v) in r.qualifiers.iter().filter(|(k, _)| k != "label" && k != "translation") {
        q.insert(k.clone(), v.clone().map_or(Value::Null, Value::String));
    }
    let mut v = json!({
        "type": r.kind,
        "label": r.label,
        "strand": r.strand,
        "segments": r.segments.iter().map(|g| [g[0] + 1, g[1]]).collect::<Vec<_>>(),
        "qualifiers": q,
    });
    if let Some(ix) = ix {
        v["index"] = json!(ix);
    }
    v
}

fn list_features(doc: &Document, a: &Args) -> Out {
    let len = doc.len();
    let window = match (a.int("start")?, a.int("end")?) {
        (None, None) => None,
        (s, e) => Some(check_range(s.unwrap_or(1), e.unwrap_or(len), len, doc.circular)?),
    };
    let overlaps = |f: &Feature| match window {
        None => true,
        Some((s, e)) if s <= e => f.segments.iter().any(|&(a, b)| a < e && s < b),
        Some((s, e)) => f.segments.iter().any(|&(a, b)| b > s || a < e),
    };
    let out: Vec<Value> = doc
        .features
        .iter()
        .enumerate()
        .filter(|(_, f)| overlaps(f))
        .map(|(ix, f)| {
            let mut v = feature_json(Some(ix), &FeatureRecord::of(f));
            let (left, right) = f.cuts();
            if left || right {
                v["partial"] = json!({ "start": left, "end": right });
            }
            v
        })
        .collect();
    if out.is_empty() {
        return Ok("No features".into());
    }
    Ok(pretty(&Value::Array(out)))
}

// ----- arguments -------------------------------------------------------------------

struct Args<'a>(&'a Value);

impl Args<'_> {
    fn str(&self, key: &str) -> Result<Option<&str>, String> {
        match self.0.get(key) {
            None | Some(Value::Null) => Ok(None),
            Some(Value::String(s)) => Ok(Some(s)),
            Some(_) => Err(format!("{key} must be a string")),
        }
    }

    fn int(&self, key: &str) -> Result<Option<usize>, String> {
        match self.0.get(key) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => v.as_u64().map(|n| Some(n as usize)).ok_or_else(|| format!("{key} must be a whole number, 1 or more")),
        }
    }
}

/// The editor of the document named by `document`, or of the front tab.
fn document(ws: &Workspace, a: &Args, cx: &App) -> Result<Entity<SeqEditor>, String> {
    let docs = ws.agent_documents();
    let Some(name) = a.str("document")? else {
        if let Some((ed, _)) = docs.iter().find(|(_, front)| *front) {
            return Ok(ed.clone());
        }
        return match docs.as_slice() {
            [(only, _)] => Ok(only.clone()),
            [] => Err("No sequence files are open. Use open_document to open one.".into()),
            _ => Err("The front tab is not a sequence file; say which document (list_documents names them).".into()),
        };
    };
    let want = resolve_path(ws.root(), name);
    if let Some((ed, _)) = docs.iter().find(|(ed, _)| ed.read(cx).doc.path == want) {
        return Ok(ed.clone());
    }
    let by_name: Vec<_> = docs
        .iter()
        .filter(|(ed, _)| ed.read(cx).doc.path.file_name().is_some_and(|f| f.to_string_lossy() == name))
        .collect();
    match by_name.as_slice() {
        [(ed, _)] => Ok(ed.clone()),
        [] => Err(format!("{name} is not open; list_documents shows what is, and open_document opens a file")),
        _ => Err(format!("Several open files are called {name}; give the path")),
    }
}

fn resolve_path(root: &Path, p: &str) -> PathBuf {
    let p = Path::new(p);
    let full = if p.is_absolute() { p.to_path_buf() } else { root.join(p) };
    full.canonicalize().unwrap_or(full)
}

/// A path relative to the workspace folder when it is inside it.
fn shown_path(root: &Path, path: &Path) -> String {
    path.strip_prefix(root).unwrap_or(path).to_string_lossy().into_owned()
}

/// A 1-based inclusive range as a 0-based (start, end): half-open, or with `start >
/// end` when it runs through the origin of a circular sequence.
fn check_range(start: usize, end: usize, len: usize, circular: bool) -> Result<(usize, usize), String> {
    if start < 1 || start > len || end < 1 || end > len {
        return Err(format!("start and end must be 1 to {len}"));
    }
    if start > end && !circular {
        return Err("start is past end, and the sequence is linear: only a circular one has a range through the origin".into());
    }
    Ok((start - 1, end))
}

fn range(a: &Args, len: usize, circular: bool) -> Result<(usize, usize), String> {
    let start = a.int("start")?.ok_or("start is required")?;
    let end = a.int("end")?.ok_or("end is required")?;
    check_range(start, end, len, circular)
}

/// Bases from the agent: IUPAC codes, whitespace ignored, anything else refused.
fn bases(text: &str) -> Result<Vec<u8>, String> {
    let given: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let clean = model::sanitize_bases(&given);
    if clean.len() != given.len() {
        let bad: String = given.chars().filter(|c| !"ACGTURYKMSWBDHVNacgturykmswbdhvn".contains(*c)).take(5).collect();
        return Err(format!("Only IUPAC nucleotide codes can go in a sequence; found {bad:?}"));
    }
    Ok(clean)
}

fn strand(a: &Args) -> Result<Option<i8>, String> {
    match a.0.get("strand") {
        None | Some(Value::Null) => Ok(None),
        Some(v) => match v.as_i64() {
            Some(s @ (-1..=1)) => Ok(Some(s as i8)),
            _ => Err("strand must be 1, -1 or 0".into()),
        },
    }
}

/// Segments from the agent (1-based, inclusive) as 0-based half-open ones.
fn segments(a: &Args, len: usize) -> Result<Option<Vec<(usize, usize)>>, String> {
    let Some(v) = a.0.get("segments").filter(|v| !v.is_null()) else { return Ok(None) };
    let bad = || format!("segments must be a list of [start, end] pairs, 1-based, with 1 ≤ start ≤ end ≤ {len}");
    let list = v.as_array().filter(|l| !l.is_empty()).ok_or_else(bad)?;
    list.iter()
        .map(|p| {
            let p = p.as_array().filter(|p| p.len() == 2).ok_or_else(bad)?;
            let (s, e) = (p[0].as_u64().ok_or_else(bad)? as usize, p[1].as_u64().ok_or_else(bad)? as usize);
            if s < 1 || s > e || e > len {
                return Err(bad());
            }
            Ok((s - 1, e))
        })
        .collect::<Result<Vec<_>, _>>()
        .map(Some)
}

fn qualifiers(a: &Args) -> Result<Option<Vec<(String, Option<String>)>>, String> {
    let Some(v) = a.0.get("qualifiers").filter(|v| !v.is_null()) else { return Ok(None) };
    let map = v.as_object().ok_or("qualifiers must be an object of name: value")?;
    Ok(Some(
        map.iter()
            .map(|(k, v)| match v {
                Value::Null => (k.clone(), None),
                Value::String(s) => (k.clone(), Some(s.clone())),
                other => (k.clone(), Some(other.to_string())),
            })
            .collect(),
    ))
}

/// Make the `/label` qualifier say `label`: the first one, or a new one in front.
fn set_label(qualifiers: &mut Vec<(String, Option<String>)>, label: &str) {
    match qualifiers.iter_mut().find(|(k, _)| k == "label") {
        Some(q) => q.1 = Some(label.to_string()),
        None => qualifiers.insert(0, ("label".into(), Some(label.to_string()))),
    }
}

fn index(a: &Args, count: usize) -> Result<usize, String> {
    let ix = a.0.get("index").and_then(Value::as_u64).ok_or("index is required: a feature's index from list_features")? as usize;
    if ix >= count {
        return Err(format!("There is no feature {ix}: the document has {count}, indexed from 0"));
    }
    Ok(ix)
}

/// Refuse a change a running task's lock covers, naming the task.
fn blocked(lock: Option<u64>, cx: &App) -> Result<(), String> {
    let Some(id) = lock else { return Ok(()) };
    let what = tasks::manager(cx).read(cx).task(id).map_or_else(|| "a running task".to_string(), |t| format!("{}: {}", t.kind, t.title));
    Err(format!("Those bases are locked by {what} until it finishes"))
}

/// The same, where the task can't be named.
fn blocked_doc(lock: Option<u64>) -> Result<(), String> {
    match lock {
        Some(_) => Err("Those bases are locked by a running task until it finishes".into()),
        None => Ok(()),
    }
}

fn pretty(v: &Value) -> String {
    serde_json::to_string_pretty(v).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges_are_one_based_and_inclusive() {
        assert_eq!(check_range(1, 10, 100, false), Ok((0, 10)));
        assert_eq!(check_range(5, 5, 100, false), Ok((4, 5)));
        assert_eq!(check_range(90, 10, 100, true), Ok((89, 10)));
        assert!(check_range(90, 10, 100, false).is_err());
        assert!(check_range(0, 10, 100, false).is_err());
        assert!(check_range(1, 101, 100, false).is_err());
    }

    #[test]
    fn segments_and_bases_are_checked() {
        let v = json!({ "segments": [[1, 10], [20, 30]] });
        assert_eq!(segments(&Args(&v), 100), Ok(Some(vec![(0, 10), (19, 30)])));
        let v = json!({ "segments": [[10, 5]] });
        assert!(segments(&Args(&v), 100).is_err());
        assert_eq!(bases("acg T\nn"), Ok(b"acgTn".to_vec()));
        assert!(bases("ACGX").is_err());
    }

    #[test]
    fn the_label_qualifier_follows_the_label() {
        let mut q = vec![("gene".into(), Some("lacZ".into()))];
        set_label(&mut q, "lacZ-alpha");
        assert_eq!(q[0], ("label".into(), Some("lacZ-alpha".into())));
        set_label(&mut q, "other");
        assert_eq!(q.len(), 2);
        assert_eq!(q[0].1.as_deref(), Some("other"));
    }

    #[test]
    fn changes_are_planned_and_described_in_one_based_terms() {
        let doc = Document::from_parts(Path::new("/tmp/x.gb"), b"ACGTACGTAC", Vec::new(), false);
        let plan_of = |tool: &str, v: Value| plan(&doc, tool, &Args(&v));
        let c = plan_of("insert_bases", json!({ "position": 11, "bases": "gg" })).unwrap();
        assert_eq!(c.describe(), "insert 2 bp (gg) at 11");
        let c = plan_of("delete_bases", json!({ "start": 2, "end": 4 })).unwrap();
        assert_eq!(c.describe(), "delete bases 2–4 (3 bp)");
        assert!(plan_of("delete_bases", json!({ "start": 8, "end": 2 })).is_err(), "linear: no range through the origin");
        let c = plan_of("add_feature", json!({ "type": "misc_feature", "label": "x", "strand": 1, "segments": [[1, 4]] })).unwrap();
        assert_eq!(c.describe(), "add misc_feature “x” at 1–4");
        assert!(plan_of("set_topology", json!({ "circular": false })).is_err(), "already linear");
    }
}
