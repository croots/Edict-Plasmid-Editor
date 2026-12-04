//! Runs inside a `.edna`, one directory each:
//!
//! ```text
//! sequencing/<id>/run.json        summary: name, platform, parameters, stats, variants
//!                                 with review state, the reference hash, trace names
//! sequencing/<id>/reference.txt   the bases the reads were aligned to
//! sequencing/<id>/reads.bam       reads and alignments (BGZF; for Sanger, the trimmed calls)
//! sequencing/<id>/traces/<n>.ab1  each Sanger trace, byte for byte
//! ```
//!
//! The pileup, coverage and span index aren't stored: they are rebuilt from the reads on
//! open. Storing the aligned reference means a run made before an edit still opens
//! (stale) and can be re-aligned.

use std::sync::Arc;

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};

use super::call::{CallParams, Variant};
use super::reads::{self, Read};
use super::{abif, pile, rebuild_traces, Platform, Run, RunData, SangerRead, Source, Stats, SpanIndex};

pub const DIR: &str = "sequencing/";
const RUN_FILE_VERSION: u32 = 1;

#[derive(Serialize, Deserialize)]
struct RunFile {
    version: u32,
    id: String,
    name: String,
    platform: Platform,
    created: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    author: Option<String>,
    revision: u64,
    ref_len: usize,
    circular: bool,
    params: CallParams,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    depth_target: Option<f64>,
    #[serde(default)]
    sources: Vec<Source>,
    stats: Stats,
    #[serde(default)]
    variants: Vec<Variant>,
    ref_hash: String,
    #[serde(default = "yes")]
    visible: bool,
    /// Sanger traces, in the order of the reads in `reads.bam`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    traces: Vec<TraceEntry>,
}

fn yes() -> bool {
    true
}

#[derive(Serialize, Deserialize)]
struct TraceEntry {
    /// The name it was imported under.
    name: String,
    /// Its entry, relative to the run's directory.
    file: String,
    trim: (usize, usize),
}

/// A run id is safe to use as a directory name.
pub fn valid_id(id: &str) -> bool {
    !id.is_empty() && id.len() <= 64 && id.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
}

fn dir(id: &str) -> String {
    format!("{DIR}{id}/")
}

/// The entries for one run. Entries whose bytes are already compressed are flagged, so
/// the archive can store rather than deflate them.
pub fn write_run(run: &Run) -> Result<Vec<(String, Vec<u8>, bool)>> {
    if !valid_id(&run.id) {
        bail!("run \"{}\" has an unusable id", run.name);
    }
    let d = dir(&run.id);
    let mut out = Vec::new();
    let mut traces = Vec::new();
    if let Some(data) = &run.data {
        for (i, t) in data.traces.iter().enumerate() {
            let file = format!("traces/{i}.ab1");
            traces.push(TraceEntry { name: t.file.clone(), file: file.clone(), trim: t.trim });
            out.push((format!("{d}{file}"), t.raw.as_ref().clone(), false));
        }
        let reference = data.reference.as_ref().clone();
        let mut bam = reads::Bgzf::new(Vec::new());
        reads::write_bam_header(&mut bam, "reference", reference.len())?;
        for (r, hs) in data.reads.iter().zip(&data.hits) {
            reads::write_bam_read(&mut bam, r, hs)?;
        }
        out.push((format!("{d}reads.bam"), bam.finish()?, true));
        out.push((format!("{d}reference.txt"), reference, false));
    }
    let file = RunFile {
        version: RUN_FILE_VERSION,
        id: run.id.clone(),
        name: run.name.clone(),
        platform: run.platform,
        created: run.created,
        author: run.author.clone(),
        revision: run.revision,
        ref_len: run.ref_len,
        circular: run.circular,
        params: run.params.clone(),
        depth_target: run.depth_target,
        sources: run.sources.clone(),
        stats: run.stats.clone(),
        variants: run.variants.clone(),
        ref_hash: run.ref_hash.clone(),
        visible: run.visible,
        traces,
    };
    out.insert(0, (format!("{d}run.json"), serde_json::to_vec_pretty(&file)?, false));
    Ok(out)
}

/// Every run under `sequencing/`, with the entries each one used. A run that can't be
/// read is reported and its entries left unclaimed, so they are kept on the next save.
pub struct Loaded {
    pub runs: Vec<Run>,
    pub claimed: Vec<String>,
    pub warnings: Vec<String>,
}

pub fn read_runs(entries: &[(String, Vec<u8>)]) -> Loaded {
    let mut out = Loaded { runs: Vec::new(), claimed: Vec::new(), warnings: Vec::new() };
    let mut ids: Vec<&str> = entries
        .iter()
        .filter_map(|(n, _)| n.strip_prefix(DIR)?.strip_suffix("/run.json"))
        .filter(|id| valid_id(id))
        .collect();
    ids.sort();
    ids.dedup();
    for id in ids {
        let d = dir(id);
        let get = |rel: &str| entries.iter().find(|(n, _)| n.strip_prefix(&d) == Some(rel)).map(|(_, b)| b.as_slice());
        match read_run(id, &get) {
            Ok(run) => {
                out.claimed.extend(entries.iter().filter(|(n, _)| n.starts_with(&d)).map(|(n, _)| n.clone()));
                out.runs.push(run);
            }
            Err(e) => out.warnings.push(format!("a sequencing run couldn't be read and was kept as is: {e:#}")),
        }
    }
    out
}

fn read_run<'a>(id: &str, get: &dyn Fn(&str) -> Option<&'a [u8]>) -> Result<Run> {
    let f: RunFile = serde_json::from_slice(get("run.json").context("missing run.json")?).context("reading run.json")?;
    if f.version > RUN_FILE_VERSION {
        bail!("\"{}\" was saved by a newer version", f.name);
    }
    if f.id != id {
        bail!("\"{}\" is filed under the wrong id", f.name);
    }
    let data = match (get("reference.txt"), get("reads.bam")) {
        (Some(reference), Some(bam)) => Some(Arc::new(load_data(&f, reference, bam, get)?)),
        (None, None) => None,
        _ => bail!("\"{}\" is missing its reads or reference", f.name),
    };
    let coverage = Arc::new(data.as_ref().map(|d| d.pileup.coverage()).unwrap_or_default());
    Ok(Run {
        id: f.id,
        name: f.name,
        platform: f.platform,
        created: f.created,
        author: f.author,
        revision: f.revision,
        ref_len: f.ref_len,
        circular: f.circular,
        params: f.params,
        depth_target: f.depth_target,
        sources: f.sources,
        stats: f.stats,
        variants: f.variants,
        coverage,
        data,
        ref_hash: f.ref_hash,
        visible: f.visible,
    })
}

fn load_data<'a>(f: &RunFile, reference: &[u8], bam: &[u8], get: &dyn Fn(&str) -> Option<&'a [u8]>) -> Result<RunData> {
    if reference.len() != f.ref_len {
        bail!("\"{}\": its reference is {} bases, expected {}", f.name, reference.len(), f.ref_len);
    }
    let records = reads::read_aligned_bam(bam).with_context(|| format!("\"{}\": reading reads.bam", f.name))?;
    let len = reference.len();
    let in_range = |hs: &[super::Hit]| hs.iter().all(|h| h.ref_start < len && h.ref_end <= if f.circular { 2 * len } else { len });
    if records.iter().any(|(_, hs)| !in_range(hs)) {
        bail!("\"{}\": reads.bam has alignments outside the reference", f.name);
    }
    if f.platform == Platform::Sanger {
        if records.len() != f.traces.len() {
            bail!("\"{}\": {} traces but {} reads", f.name, f.traces.len(), records.len());
        }
        let mut traces = Vec::new();
        for (t, (_, hits)) in f.traces.iter().zip(records) {
            let raw = Arc::new(get(&t.file).with_context(|| format!("\"{}\": missing trace {}", f.name, t.name))?.to_vec());
            let mut trace = abif::read(&raw).with_context(|| format!("\"{}\": reading trace {}", f.name, t.name))?;
            if !trace.bases.is_empty() && !trace.has_quals() {
                trace.quals = trace.estimate_quals();
            }
            if t.trim.0 > t.trim.1 || t.trim.1 > trace.bases.len() {
                bail!("\"{}\": trace {} has a bad trim", f.name, t.name);
            }
            traces.push(SangerRead { file: t.name.clone(), raw, trace, trim: t.trim, hit: hits.into_iter().next() });
        }
        let (data, _, _) = rebuild_traces(traces, reference, f.circular, &f.params, f.stats.seconds)?;
        return Ok(data);
    }
    let (reads, hits): (Vec<Read>, Vec<_>) = records.into_iter().unzip();
    let (pileup, _) = pile(reference, f.circular, &reads, &hits);
    let spans = SpanIndex::new(len, &hits);
    Ok(RunData { reference: Arc::new(reference.to_vec()), reads, hits, traces: Vec::new(), pileup, spans })
}
