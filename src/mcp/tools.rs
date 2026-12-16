//! The MCP tools: reading and changing the documents open in Edict.
//!
//! Positions are 1-based with both ends included, as GenBank and the app's own
//! labels count them; the model's are 0-based and half-open, and every conversion is
//! in this file. Changes go through the editor ([`SeqEditor::agent_edit`]) so they
//! are undo steps, respect locks, and are logged as "User (Model)".

use std::path::{Path, PathBuf};

use gpui::{Context, Entity, Window};
use serde_json::{json, Map, Value};

use super::Call;
use crate::editor::{thousands, SeqEditor};
use crate::model::{self, Document, Feature, FeatureRecord};
use crate::tasks;
use crate::workspace::Workspace;

/// The most bases one `get_sequence` call returns.
const MAX_BASES: usize = 200_000;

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
    ])
}

// ----- running a call ----------------------------------------------------------------

type Out = Result<String, String>;

/// Run a tool call against the workspace.
pub fn call(ws: &mut Workspace, call: &Call, window: &mut Window, cx: &mut Context<Workspace>) -> Out {
    let a = Args(&call.args);
    match call.tool.as_str() {
        "list_documents" => list_documents(ws, cx),
        "open_document" => {
            let path = resolve_path(ws.root(), a.str("path")?.ok_or("path is required")?);
            let ed = ws.open_for_agent(&path, window, cx)?;
            Ok(pretty(&describe(ws.root(), &ed.read(cx).doc, false)))
        }
        "get_sequence" => {
            let ed = document(ws, &a, cx)?;
            get_sequence(&ed.read(cx).doc, &a)
        }
        "list_features" => {
            let ed = document(ws, &a, cx)?;
            list_features(&ed.read(cx).doc, &a)
        }
        "get_selection" => {
            let ed = document(ws, &a, cx)?;
            let ed = ed.read(cx);
            let sel = ed.selection();
            let len = ed.doc.len();
            Ok(pretty(&if sel.is_empty() {
                json!({ "selected": false, "cursor": ed.cursor() + 1, "length": len })
            } else {
                json!({ "selected": true, "start": sel.start + 1, "end": sel.end, "length": len, "bases": sel.bp(len) })
            }))
        }
        "insert_bases" | "delete_bases" | "replace_bases" | "add_feature" | "edit_feature" | "remove_feature" | "set_topology" => {
            let ed = document(ws, &a, cx)?;
            let model = a.str("model")?.map(str::trim).filter(|m| !m.is_empty()).ok_or("model is required: the name of the model making the change")?;
            let user = model::author().unwrap_or_else(|| "Agent".into());
            let author = format!("{user} ({model})");
            ed.update(cx, |ed, cx| write(ed, &call.tool, &a, &author, cx))
        }
        other => Err(format!("No tool called {other}")),
    }
}

fn write(ed: &mut SeqEditor, tool: &str, a: &Args, author: &str, cx: &mut Context<SeqEditor>) -> Out {
    if ed.doc.locked {
        return Err("The document is locked against editing; the user can unlock it in the Sequence Info pane.".into());
    }
    let len = ed.doc.len();
    let circular = ed.doc.circular;
    // Where to select afterwards, in 0-based half-open terms, and what to say.
    let (select, summary): ((usize, usize), String) = match tool {
        "insert_bases" => {
            let pos = a.int("position")?.ok_or("position is required")?;
            if pos < 1 || pos > len + 1 {
                return Err(format!("position must be 1 to {} (the length plus one)", len + 1));
            }
            let bases = bases(a.str("bases")?.ok_or("bases is required")?)?;
            if bases.is_empty() {
                return Err("bases is empty".into());
            }
            blocked(ed.doc.insert_blocked(pos - 1), cx)?;
            ed.agent_edit(author, |d| d.insert(pos - 1, &bases));
            ((pos - 1, pos - 1 + bases.len()), format!("inserted {} bp at {}", thousands(bases.len()), thousands(pos)))
        }
        "delete_bases" => {
            let (s, e) = range(a, len, circular)?;
            if s <= e {
                blocked(ed.doc.delete_blocked(s, e), cx)?;
                ed.agent_edit(author, |d| d.delete(s, e));
                ((s, s), format!("deleted {} bp, {}–{}", thousands(e - s), thousands(s + 1), thousands(e)))
            } else {
                blocked(ed.doc.delete_across_origin_blocked(s, e), cx)?;
                ed.agent_edit(author, |d| d.delete_across_origin(s, e));
                let n = len - s + e;
                ((0, 0), format!("deleted {} bp through the origin, {}–{}", thousands(n), thousands(s + 1), thousands(e)))
            }
        }
        "replace_bases" => {
            let (s, e) = range(a, len, false)?;
            let new = bases(a.str("bases")?.ok_or("bases is required")?)?;
            blocked(ed.doc.delete_blocked(s, e).or_else(|| (!new.is_empty()).then(|| ed.doc.insert_blocked(s)).flatten()), cx)?;
            let n = new.len();
            if !ed.agent_edit(author, |d| d.apply_changes(vec![(s, e, new)], Vec::new())) {
                return Err("Nothing changed".into());
            }
            ((s, s + n), format!("replaced {}–{} ({} bp) with {} bp", thousands(s + 1), thousands(e), thousands(e - s), thousands(n)))
        }
        "add_feature" => {
            let kind = a.str("type")?.ok_or("type is required")?.trim().to_string();
            let label = a.str("label")?.ok_or("label is required")?.to_string();
            let strand = strand(a)?.ok_or("strand is required")?;
            let segments = segments(a, len)?.ok_or("segments is required")?;
            if kind.is_empty() {
                return Err("type is empty".into());
            }
            let mut record = FeatureRecord { kind, label: label.clone(), strand, segments: segments.iter().map(|&(s, e)| [s, e]).collect(), qualifiers: Vec::new() };
            record.qualifiers = qualifiers(a)?.unwrap_or_default();
            set_label(&mut record.qualifiers, &label);
            let feature = record.to_feature();
            let ix = ed.doc.features.len();
            ed.agent_edit(author, |d| d.add_feature(feature));
            (extent(&segments), format!("added {} {label} (index {ix})", record.kind))
        }
        "edit_feature" => {
            let ix = index(a, ed.doc.features.len())?;
            let old = FeatureRecord::of(&ed.doc.features[ix]);
            let mut new = old.clone();
            if let Some(k) = a.str("type")? {
                new.kind = k.trim().to_string();
            }
            if let Some(s) = strand(a)? {
                new.strand = s;
            }
            if let Some(segs) = segments(a, len)? {
                new.segments = segs.iter().map(|&(s, e)| [s, e]).collect();
            }
            if let Some(q) = qualifiers(a)? {
                new.qualifiers = q;
            }
            if let Some(l) = a.str("label")? {
                new.label = l.to_string();
            }
            let label = new.label.clone();
            set_label(&mut new.qualifiers, &label);
            if new == old {
                return Err("Nothing to change: the fields given are what the feature has".into());
            }
            let segs: Vec<(usize, usize)> = new.segments.iter().map(|g| (g[0], g[1])).collect();
            let mut feature = new.to_feature();
            // Keep whatever says the feature is cut short at an end.
            feature.set_cuts(ed.doc.features[ix].cuts());
            ed.agent_edit(author, |d| d.replace_feature(ix, feature));
            (extent(&segs), format!("edited {} {label} (index {ix})", new.kind))
        }
        "remove_feature" => {
            let ix = index(a, ed.doc.features.len())?;
            let f = &ed.doc.features[ix];
            let what = format!("removed {} {} (index {ix})", f.kind, f.label);
            let at = f.segments.first().map_or(0, |s| s.0);
            ed.agent_edit(author, |d| d.remove_feature(ix));
            ((at, at), what)
        }
        "set_topology" => {
            let to = a.0.get("circular").and_then(Value::as_bool).ok_or("circular is required (true or false)")?;
            if to == circular {
                return Ok(format!("Already {}", if to { "circular" } else { "linear" }));
            }
            blocked(ed.doc.topology_blocked(to), cx)?;
            ed.agent_edit(author, |d| d.set_circular(to));
            ((0, 0), format!("made it {}", if to { "circular" } else { "linear" }))
        }
        _ => unreachable!(),
    };
    let (s, e) = select;
    let len = ed.doc.len();
    ed.select(s.min(len), e.min(len), false, Some(format!("{author} {summary}").into()), cx);
    Ok(format!("Done: {summary}. The sequence is now {} bp.", thousands(len)))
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
            let r = FeatureRecord::of(f);
            let mut q = Map::new();
            for (k, v) in r.qualifiers.iter().filter(|(k, _)| k != "label" && k != "translation") {
                q.insert(k.clone(), v.clone().map_or(Value::Null, Value::String));
            }
            let mut v = json!({
                "index": ix,
                "type": f.kind,
                "label": f.label,
                "strand": f.strand,
                "segments": f.segments.iter().map(|&(s, e)| [s + 1, e]).collect::<Vec<_>>(),
                "qualifiers": q,
            });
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
fn document(ws: &Workspace, a: &Args, cx: &Context<Workspace>) -> Result<Entity<SeqEditor>, String> {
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
    map.iter()
        .map(|(k, v)| match v {
            Value::Null => Ok((k.clone(), None)),
            Value::String(s) => Ok((k.clone(), Some(s.clone()))),
            other => Ok((k.clone(), Some(other.to_string()))),
        })
        .collect::<Result<Vec<_>, String>>()
        .map(Some)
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
fn blocked(lock: Option<u64>, cx: &Context<SeqEditor>) -> Result<(), String> {
    let Some(id) = lock else { return Ok(()) };
    let what = tasks::manager(cx).read(cx).task(id).map_or_else(|| "a running task".to_string(), |t| format!("{}: {}", t.kind, t.title));
    Err(format!("Those bases are locked by {what} until it finishes"))
}

fn extent(segments: &[(usize, usize)]) -> (usize, usize) {
    let s = segments.iter().map(|g| g.0).min().unwrap_or(0);
    let e = segments.iter().map(|g| g.1).max().unwrap_or(0);
    (s, e)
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
}
