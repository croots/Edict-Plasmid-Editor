//! Sequencing data: reads (Sanger, Illumina, nanopore), alignment against the document's
//! sequence, pileups and variant calls. The plan is in docs/sequencing-plan.md.
//!
//! A [`Run`] is one import: a set of Sanger traces, or one FASTQ/BAM (or an R1/R2 pair).
//! Its summary (stats, coverage, variants with review state) is always in memory; the
//! reads, alignments and pileup ([`RunData`]) can be dropped and loaded again from the
//! saved `.edna`.

pub mod abif;
pub mod align;
pub mod call;
pub mod effect;
pub mod export;
pub mod pileup;
pub mod reads;
pub mod store;
pub mod trim;

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};

use abif::Trace;
pub use align::Platform;
use align::{Aligner, Hit};
use call::{AlignedTrace, CallParams, Variant};
use pileup::{Pileup, SpanIndex};
use reads::Read;

/// Reads below this MAPQ are left out of the pileup.
pub const MIN_MAPQ: u8 = 5;
/// The default depth target for the import form.
pub const DEFAULT_DEPTH: f64 = 500.0;
/// Embedded reads above this size get a warning.
pub const WARN_BYTES: u64 = 50 * 1024 * 1024;

impl Platform {
    pub fn name(self) -> &'static str {
        match self {
            Platform::Sanger => "Sanger",
            Platform::Illumina => "Illumina",
            Platform::Nanopore => "Nanopore",
        }
    }
    pub fn short(self) -> &'static str {
        match self {
            Platform::Sanger => "SNG",
            Platform::Illumina => "ILM",
            Platform::Nanopore => "ONT",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Source {
    pub name: String,
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Stats {
    /// Reads (or traces) in the files.
    pub reads: usize,
    /// Reads aligned after the depth target.
    pub used: usize,
    pub mapped: usize,
    pub mean_depth: f64,
    /// Fraction of the reference with at least one read.
    pub covered: f64,
    /// Seconds the alignment took.
    pub seconds: f64,
}

/// One Sanger trace of a run.
#[derive(Clone, Debug)]
pub struct SangerRead {
    pub file: String,
    /// The `.ab1` file, byte for byte.
    pub raw: Arc<Vec<u8>>,
    pub trace: Trace,
    /// The calls kept after Mott trimming.
    pub trim: (usize, usize),
    /// Alignment of `trace.bases[trim.0..trim.1]`.
    pub hit: Option<Hit>,
}

/// Reads, alignments and the pileup of a run: what the detail views and re-calling need.
pub struct RunData {
    /// The normalised bases the reads were aligned to.
    pub reference: Arc<Vec<u8>>,
    pub reads: Vec<Read>,
    pub hits: Vec<Vec<Hit>>,
    pub traces: Vec<SangerRead>,
    pub pileup: Pileup,
    pub spans: SpanIndex,
}

impl RunData {
    pub fn aligned_traces(&self) -> Vec<AlignedTrace<'_>> {
        self.traces.iter().filter_map(|t| Some(AlignedTrace { trace: &t.trace, trim: t.trim, hit: t.hit.as_ref()? })).collect()
    }
}

#[derive(Clone)]
pub struct Run {
    pub id: String,
    pub name: String,
    pub platform: Platform,
    /// Unix seconds.
    pub created: u64,
    pub author: Option<String>,
    /// The document revision the reads were aligned against.
    pub revision: u64,
    pub ref_len: usize,
    pub circular: bool,
    pub params: CallParams,
    /// `None` aligned every read.
    pub depth_target: Option<f64>,
    pub sources: Vec<Source>,
    pub stats: Stats,
    pub variants: Vec<Variant>,
    /// Depth per reference position.
    pub coverage: Arc<Vec<u32>>,
    pub data: Option<Arc<RunData>>,
    /// SHA-256 of the normalised reference the reads were aligned against. The run is
    /// stale while the sequence hashes differently; undoing an edit makes it fresh again.
    pub ref_hash: String,
    /// Marks its variants in the sequence and map views.
    pub visible: bool,
}

/// What the import form asks for.
#[derive(Clone, Debug)]
pub struct Import {
    pub files: Vec<PathBuf>,
    pub name: String,
    /// `None` guesses from the reads.
    pub platform: Option<Platform>,
    pub depth_target: Option<f64>,
    pub params: Option<CallParams>,
}

pub fn now() -> u64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)
}

pub fn new_id() -> String {
    use std::sync::atomic::AtomicU64;
    static N: AtomicU64 = AtomicU64::new(0);
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    format!("{:x}{:02x}", (nanos / 1000) as u64 & 0xffff_ffff_ffff, N.fetch_add(1, Ordering::Relaxed) & 0xff)
}

/// The hash a run records of its reference: case and line breaks don't matter.
pub fn ref_hash(reference: &[u8]) -> String {
    sha256(&align::normalize(reference))
}

pub fn sha256(bytes: &[u8]) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

fn sha256_file(path: &Path) -> Result<(u64, String)> {
    use sha2::Digest;
    use std::io::Read as _;
    let mut f = std::fs::File::open(path)?;
    let mut h = sha2::Sha256::new();
    let mut buf = vec![0u8; 1 << 16];
    let mut n = 0u64;
    loop {
        let k = f.read(&mut buf)?;
        if k == 0 {
            break;
        }
        n += k as u64;
        h.update(&buf[..k]);
    }
    Ok((n, h.finalize().iter().map(|b| format!("{b:02x}")).collect()))
}

/// A size estimate for embedding: about 0.4 bytes per base and quality for BAM.
pub fn embed_estimate(total_bases: u64) -> u64 {
    total_bases * 2 / 5 + 4096
}

fn threads() -> usize {
    std::thread::available_parallelism().map_or(4, |n| n.get())
}

/// Logs progress, checks for cancellation.
pub struct Progress<'a> {
    pub log: &'a dyn Fn(String),
    pub cancel: &'a AtomicBool,
}

impl Progress<'_> {
    fn check(&self) -> Result<()> {
        if self.cancel.load(Ordering::Relaxed) {
            bail!("cancelled");
        }
        Ok(())
    }
}

/// Load reads or traces from `import.files`, align them to `reference` and call variants.
pub fn analyse(import: &Import, reference: &[u8], circular: bool, revision: u64, p: &Progress) -> Result<Run> {
    if import.files.is_empty() {
        bail!("no files");
    }
    let mut sources = Vec::new();
    for f in &import.files {
        let (bytes, sha) = sha256_file(f).with_context(|| format!("can't read {}", f.display()))?;
        sources.push(Source { name: file_name(f), bytes, sha256: sha });
    }
    let formats: Vec<_> = import.files.iter().map(|f| reads::sniff_path(f)).collect::<Result<_>>()?;
    let sanger = formats.iter().all(|f| *f == Some(reads::Format::Abif));
    if !sanger && formats.contains(&Some(reads::Format::Abif)) {
        bail!("mix of Sanger traces and read files: import them separately");
    }
    let mut run = if sanger {
        let mut traces = Vec::new();
        for f in &import.files {
            let raw = std::fs::read(f)?;
            let trace = abif::read(&raw).with_context(|| format!("can't read {}", f.display()))?;
            traces.push((file_name(f), Arc::new(raw), trace));
        }
        (p.log)(format!("{} trace{}", traces.len(), if traces.len() == 1 { "" } else { "s" }));
        let params = import.params.clone().unwrap_or_else(|| CallParams::for_platform(Platform::Sanger));
        let (data, variants, stats) = align_traces(traces, reference, circular, &params, p)?;
        new_run(import, Platform::Sanger, params, data, variants, stats, reference, circular, revision)
    } else {
        let mut all: Vec<Read> = Vec::new();
        let cancel = || p.cancel.load(Ordering::Relaxed);
        for (i, f) in import.files.iter().enumerate() {
            let mut r = reads::read_path(f, &cancel)?;
            // Separate R1/R2 files: mark mates by file order.
            if import.files.len() == 2 {
                for x in &mut r {
                    if x.mate == 0 {
                        x.mate = i as u8 + 1;
                    }
                }
            }
            (p.log)(format!("{}: {} reads", file_name(f), crate::editor::thousands(r.len())));
            all.extend(r);
            p.check()?;
        }
        if all.is_empty() {
            bail!("no reads in {}", sources.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(", "));
        }
        let header = reads::first_header(&import.files[0]);
        let platform = import.platform.unwrap_or_else(|| reads::guess_platform_from_header(&header, &all));
        let params = import.params.clone().unwrap_or_else(|| CallParams::for_platform(platform));
        let total = all.len();
        let expected = reads::expected_depth(&all, reference.len());
        let all = match import.depth_target {
            Some(t) if expected > t => {
                let kept = reads::subsample(all, reference.len(), t);
                (p.log)(format!(
                    "depth target {t:.0}×: kept {} of {} reads (≈{expected:.0}× before)",
                    crate::editor::thousands(kept.len()),
                    crate::editor::thousands(total)
                ));
                kept
            }
            _ => all,
        };
        let (data, variants, mut stats) = align_reads(all, platform, reference, circular, &params, p)?;
        stats.reads = total;
        new_run(import, platform, params, data, variants, stats, reference, circular, revision)
    };
    run.sources = sources;
    Ok(run)
}

#[allow(clippy::too_many_arguments)]
fn new_run(
    import: &Import,
    platform: Platform,
    params: CallParams,
    data: RunData,
    variants: Vec<Variant>,
    stats: Stats,
    reference: &[u8],
    circular: bool,
    revision: u64,
) -> Run {
    let name = if import.name.trim().is_empty() { default_name(&import.files) } else { import.name.trim().to_string() };
    Run {
        id: new_id(),
        name,
        platform,
        created: now(),
        author: crate::model::author(),
        revision,
        ref_len: reference.len(),
        circular,
        params,
        depth_target: import.depth_target,
        sources: Vec::new(),
        stats,
        variants,
        coverage: Arc::new(data.pileup.coverage()),
        data: Some(Arc::new(data)),
        ref_hash: ref_hash(reference),
        visible: true,
    }
}

/// Whether a file is sequencing data (traces or reads) rather than a sequence to open.
/// FASTA is left out: it is far more often a sequence.
pub fn is_reads_file(p: &Path) -> bool {
    let n = file_name(p).to_ascii_lowercase();
    let n = n.strip_suffix(".gz").unwrap_or(&n);
    [".ab1", ".abi", ".fastq", ".fq", ".bam", ".sam"].iter().any(|e| n.ends_with(e))
}

pub fn file_name(p: &Path) -> String {
    p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

/// A run name from its files: the common stem, without extensions and read suffixes.
pub fn default_name(files: &[PathBuf]) -> String {
    let stem = |p: &PathBuf| {
        let mut s = file_name(p);
        for ext in [".gz", ".fastq", ".fq", ".fasta", ".fa", ".bam", ".sam", ".ab1", ".abi"] {
            if let Some(t) = s.strip_suffix(ext) {
                s = t.to_string();
            }
        }
        for suf in ["_R1", "_R2", "_1", "_2", "_R1_001", "_R2_001"] {
            if let Some(t) = s.strip_suffix(suf) {
                s = t.to_string();
            }
        }
        s
    };
    match files {
        [] => "Run".into(),
        [one] => stem(one),
        [a, b] if stem(a) == stem(b) => stem(a),
        _ => format!("{} +{}", stem(&files[0]), files.len() - 1),
    }
}

/// Align reads and call. `stats.reads` is set to the number aligned; callers override it.
pub fn align_reads(
    reads: Vec<Read>,
    platform: Platform,
    reference: &[u8],
    circular: bool,
    params: &CallParams,
    p: &Progress,
) -> Result<(RunData, Vec<Variant>, Stats)> {
    let t = std::time::Instant::now();
    let aligner = Aligner::new(reference, circular, platform);
    (p.log)(format!("aligning {} {} reads on {} threads", crate::editor::thousands(reads.len()), platform.name(), threads()));
    let seqs: Vec<&[u8]> = reads.iter().map(|r| r.seq.as_slice()).collect();
    let hits = aligner.align_all(&seqs, threads(), p.cancel).context("cancelled")?;
    let seconds = t.elapsed().as_secs_f64();
    let (pileup, mapped) = pile(reference, circular, &reads, &hits);
    let stats = summarise(&pileup, reads.len(), mapped, seconds);
    (p.log)(format!(
        "{} of {} reads mapped ({:.1}%), mean depth {:.0}×, {:.1}% covered, in {seconds:.1} s",
        crate::editor::thousands(mapped),
        crate::editor::thousands(reads.len()),
        100.0 * mapped as f64 / reads.len().max(1) as f64,
        stats.mean_depth,
        100.0 * stats.covered
    ));
    let variants = call::call_pileup(reference, &pileup, platform, params);
    let spans = SpanIndex::new(reference.len(), &hits);
    Ok((RunData { reference: Arc::new(align::normalize(reference)), reads, hits, traces: Vec::new(), pileup, spans }, variants, stats))
}

fn summarise(pileup: &Pileup, reads: usize, mapped: usize, seconds: f64) -> Stats {
    let len = pileup.len.max(1);
    let cov = pileup.coverage();
    Stats {
        reads,
        used: reads,
        mapped,
        mean_depth: cov.iter().map(|&d| d as f64).sum::<f64>() / len as f64,
        covered: cov.iter().filter(|&&d| d > 0).count() as f64 / len as f64,
        seconds,
    }
}

/// Build the pileup of `reads` from their hits (primary and supplementary, MAPQ ≥ `MIN_MAPQ`).
pub fn pile(reference: &[u8], circular: bool, reads: &[Read], hits: &[Vec<Hit>]) -> (Pileup, usize) {
    let reference = align::normalize(reference);
    let mut pileup = Pileup::new(reference.len(), circular);
    let mut mapped = 0;
    for (r, hs) in reads.iter().zip(hits) {
        mapped += !hs.is_empty() as usize;
        for h in hs.iter().filter(|h| h.mapq >= MIN_MAPQ) {
            pileup.add(&reference, &r.seq, &r.qual, h);
        }
    }
    (pileup, mapped)
}

/// Trim, align and call Sanger traces.
pub fn align_traces(
    traces: Vec<(String, Arc<Vec<u8>>, Trace)>,
    reference: &[u8],
    circular: bool,
    params: &CallParams,
    p: &Progress,
) -> Result<(RunData, Vec<Variant>, Stats)> {
    let t = std::time::Instant::now();
    let aligner = Aligner::new(reference, circular, Platform::Sanger);
    let mut out = Vec::new();
    for (file, raw, mut trace) in traces {
        p.check()?;
        if !trace.bases.is_empty() && !trace.has_quals() {
            (p.log)(format!("{file}: no quality values in the file; estimating them from the peaks"));
            trace.quals = trace.estimate_quals();
        }
        let trim = trim::mott(&trace.quals, trim::MOTT_CUTOFF);
        let (trim, hit) = if trim.1 - trim.0 < 20 {
            (trim, None)
        } else {
            let hit = aligner.align(&trace.bases[trim.0..trim.1]).into_iter().next();
            (trim, hit)
        };
        match &hit {
            Some(h) => (p.log)(format!(
                "{file}: {} calls, {} kept after trimming, aligned {} at {}–{}",
                trace.bases.len(),
                trim.1 - trim.0,
                if h.reverse { "reverse" } else { "forward" },
                crate::editor::thousands(h.ref_start + 1),
                crate::editor::thousands((h.ref_end - 1) % reference.len() + 1)
            )),
            None => (p.log)(format!("{file}: doesn't align ({} calls, {} kept after trimming)", trace.bases.len(), trim.1 - trim.0)),
        }
        out.push(SangerRead { file, raw, trace, trim, hit });
    }
    rebuild_traces(out, reference, circular, params, t.elapsed().as_secs_f64())
}

/// Pileup and calls from already-aligned traces.
pub fn rebuild_traces(
    traces: Vec<SangerRead>,
    reference: &[u8],
    circular: bool,
    params: &CallParams,
    seconds: f64,
) -> Result<(RunData, Vec<Variant>, Stats)> {
    let norm = align::normalize(reference);
    let mut pileup = Pileup::new(reference.len(), circular);
    let mut hits = Vec::new();
    let mut reads = Vec::new();
    for t in &traces {
        let read = Read {
            name: t.file.clone(),
            seq: t.trace.bases[t.trim.0..t.trim.1].to_vec(),
            qual: t.trace.quals[t.trim.0..t.trim.1].to_vec(),
            mate: 0,
        };
        if let Some(h) = &t.hit {
            pileup.add(&norm, &read.seq, &read.qual, h);
        }
        hits.push(t.hit.clone().into_iter().collect::<Vec<_>>());
        reads.push(read);
    }
    let mapped = traces.iter().filter(|t| t.hit.is_some()).count();
    let stats = summarise(&pileup, traces.len(), mapped, seconds);
    let spans = SpanIndex::new(reference.len(), &hits);
    let data = RunData { reference: Arc::new(norm.clone()), reads, hits, traces, pileup, spans };
    let variants = call::call_traces(&norm, &data.aligned_traces(), params);
    Ok((data, variants, stats))
}

impl Run {
    /// Variants to show: everything but held-back ones unless `held`.
    pub fn shown(&self, held: bool) -> impl Iterator<Item = (usize, &Variant)> {
        self.variants.iter().enumerate().filter(move |(_, v)| held || !v.held())
    }

    /// Whether `hash` (from [`ref_hash`]) isn't the sequence the run was aligned to.
    pub fn stale(&self, hash: &str) -> bool {
        self.ref_hash != hash
    }

    /// Re-call from the stored pileup with new parameters, keeping review state for
    /// variants that are called again.
    pub fn recall(&mut self, reference: &[u8]) {
        let Some(data) = &self.data else { return };
        let norm = align::normalize(reference);
        let fresh = if self.platform == Platform::Sanger {
            call::call_traces(&norm, &data.aligned_traces(), &self.params)
        } else {
            call::call_pileup(&norm, &data.pileup, self.platform, &self.params)
        };
        self.variants = carry_review(&self.variants, fresh);
    }
}

/// Align a run's reads again, to `reference` as it is now, keeping its name, sources,
/// settings and the review of variants that are called again.
pub fn realign(old: &Run, reference: &[u8], circular: bool, revision: u64, p: &Progress) -> Result<Run> {
    let Some(data) = &old.data else { bail!("the run's reads aren't loaded") };
    let (data, variants, stats) = if old.platform == Platform::Sanger {
        let traces = data.traces.iter().map(|t| (t.file.clone(), t.raw.clone(), t.trace.clone())).collect();
        align_traces(traces, reference, circular, &old.params, p)?
    } else {
        let (d, v, mut s) = align_reads(data.reads.clone(), old.platform, reference, circular, &old.params, p)?;
        s.reads = old.stats.reads;
        (d, v, s)
    };
    let mut run = old.clone();
    run.revision = revision;
    run.ref_len = reference.len();
    run.circular = circular;
    run.stats = stats;
    run.variants = carry_review(&old.variants, variants);
    run.coverage = Arc::new(data.pileup.coverage());
    run.data = Some(Arc::new(data));
    run.ref_hash = ref_hash(reference);
    Ok(run)
}

/// Keep status and notes of old variants that match new ones exactly.
pub fn carry_review(old: &[Variant], mut fresh: Vec<Variant>) -> Vec<Variant> {
    for v in &mut fresh {
        if let Some(o) = old.iter().find(|o| o.pos == v.pos && o.reference == v.reference && o.alt == v.alt) {
            v.status = o.status;
            v.note = o.note.clone();
        }
    }
    fresh
}

#[cfg(test)]
pub(crate) mod tests;
