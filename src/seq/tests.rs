//! Pipeline tests: simulated runs end to end, and `#[ignore]`d checks of the real caller
//! against the public runs scripts/fetch-seq-testdata.sh downloads.

use super::call::{Kind, Level, Status};
use super::*;
use std::path::Path;

pub(crate) fn empty_run(len: usize) -> Run {
    Run {
        id: new_id(),
        name: "test".into(),
        platform: Platform::Illumina,
        created: 0,
        author: None,
        revision: 0,
        ref_len: len,
        circular: false,
        params: CallParams::for_platform(Platform::Illumina),
        depth_target: None,
        sources: Vec::new(),
        stats: Stats::default(),
        variants: Vec::new(),
        coverage: Arc::new(vec![0; len]),
        data: None,
        ref_hash: String::new(),
        visible: true,
    }
}

fn quiet() -> (impl Fn(String), AtomicBool) {
    (|s: String| eprintln!("  {s}"), AtomicBool::new(false))
}

#[test]
fn names_and_ids() {
    let p = |s: &str| PathBuf::from(s);
    assert_eq!(default_name(&[p("/x/clone7_R1.fastq.gz"), p("/x/clone7_R2.fastq.gz")]), "clone7");
    assert_eq!(default_name(&[p("a.ab1"), p("b.ab1"), p("c.ab1")]), "a +2");
    assert_ne!(new_id(), new_id());
    assert_eq!(sha256(b"abc"), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
}

#[test]
fn simulated_illumina_run_calls_planted_changes() {
    use align::simulate::{self, Rng};
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("samples/pUC19.gb");
    let doc = crate::model::Document::open(&path).unwrap();
    let reference = align::normalize(&doc.seq);
    let mut rng = Rng::new(7);
    let (sample, planted) = simulate::plant(&reference, 4, 2, false, &mut rng);
    let sim = simulate::illumina(&sample, doc.circular, 1500, 150, 0.003, &mut rng);
    let reads: Vec<Read> =
        sim.iter().enumerate().map(|(i, r)| Read { name: format!("r{i}"), seq: r.seq.clone(), qual: vec![35; r.seq.len()], mate: 0 }).collect();
    let (log, cancel) = quiet();
    let pr = Progress { log: &log, cancel: &cancel };
    let params = CallParams::for_platform(Platform::Illumina);
    let (data, variants, stats) = align_reads(reads, Platform::Illumina, &reference, doc.circular, &params, &pr).unwrap();
    assert!(stats.covered > 0.99, "{stats:?}");
    eprintln!("planted {planted:?}");
    eprintln!("called {:?}", variants.iter().map(|v| v.change()).collect::<Vec<_>>());
    let calls: Vec<_> = variants.iter().filter(|v| v.level == Level::Mutation && v.kind != Kind::Gap).collect();
    assert_eq!(calls.len(), planted.len());
    for c in &planted {
        assert!(calls.iter().any(|v| v.pos == c.pos && v.reference == c.reference && v.alt == c.alt), "{c:?}");
    }
    // Re-calling keeps review state.
    let mut run = empty_run(reference.len());
    run.variants = variants;
    run.variants[0].status = Status::Accepted;
    run.data = Some(Arc::new(data));
    run.params.call_af = 0.75;
    run.recall(&reference);
    assert_eq!(run.variants[0].status, Status::Accepted);
    // Export: VCF has one row per call.
    let text = export::vcf(&run, "pUC19", &reference, &export::chosen(&run));
    assert_eq!(text.lines().filter(|l| !l.starts_with('#')).count(), 1);
}

// ---- Real data ------------------------------------------------------------------------

fn data(rel: &str) -> Option<PathBuf> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("samples/sequencing").join(rel);
    p.exists().then_some(p)
}

fn real(files: &[&str], reference: &str, platform: Option<Platform>) -> Option<Run> {
    let files: Vec<PathBuf> = files.iter().map(|f| data(f)).collect::<Option<_>>()?;
    let path = if reference.starts_with("sequencing/") {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("samples").join(reference)
    } else {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("samples").join(reference)
    };
    let doc = crate::model::Document::open(&path).unwrap();
    let (log, cancel) = quiet();
    let pr = Progress { log: &log, cancel: &cancel };
    let import = Import { files, name: String::new(), platform, depth_target: Some(DEFAULT_DEPTH), params: None };
    let run = analyse(&import, &doc.seq, doc.circular, 0, &pr).unwrap();
    for v in &run.variants {
        eprintln!(
            "  {:>7} {:<10} {:<18} {:?} af {:.2} depth {} {}",
            v.pos + 1,
            v.kind_name(),
            v.change(),
            v.level,
            v.af(),
            v.depth,
            call::flags::names(v.flags).join(",")
        );
    }
    Some(run)
}

fn has(run: &Run, pos1: usize, r: &[u8], a: &[u8]) -> bool {
    run.variants.iter().any(|v| v.pos + 1 == pos1 && v.reference == r && v.alt == a && !v.held())
}

const LAMBDA_SNVS: [(usize, u8, u8); 4] = [(37_589, b'C', b'T'), (37_742, b'C', b'T'), (43_082, b'G', b'A'), (45_352, b'G', b'A')];

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_calls_illumina_lambda_and_puc19() {
    let Some(run) = real(&["illumina/SRR23602553_pUC19_lambda_T4.fastq.gz"], "lambda_phage.gb", None) else {
        return eprintln!("skipped: no data");
    };
    assert_eq!(run.platform, Platform::Illumina);
    for (p, f, t) in LAMBDA_SNVS {
        assert!(has(&run, p, &[f], &[t]), "{p}");
    }
    let shown: Vec<_> = run.shown(false).map(|(_, v)| v).filter(|v| v.level == Level::Mutation).collect();
    assert_eq!(shown.len(), 6, "{:?}", shown.iter().map(|v| v.change()).collect::<Vec<_>>());
    let run = real(&["illumina/SRR23602553_pUC19_lambda_T4.fastq.gz"], "pUC19.gb", None).unwrap();
    assert!(run.shown(false).all(|(_, v)| v.level != Level::Mutation));
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_calls_nanopore_lambda() {
    let Some(run) = real(&["nanopore/SRR7853499_lambda_2k.fastq.gz"], "lambda_phage.gb", None) else {
        return eprintln!("skipped: no data");
    };
    assert_eq!(run.platform, Platform::Nanopore);
    for (p, f, t) in LAMBDA_SNVS {
        assert!(has(&run, p, &[f], &[t]), "{p}");
    }
    let snvs = run.shown(false).filter(|(_, v)| v.kind == Kind::Snv && v.level == Level::Mutation).count();
    assert_eq!(snvs, 4);
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_calls_nanopore_control_strand() {
    let Some(run) = real(&["nanopore/SRR37543653_lambda_DCS.fastq.gz"], "lambda_phage.gb", None) else {
        return eprintln!("skipped: no data");
    };
    let snvs: Vec<_> = run.shown(false).filter(|(_, v)| v.kind == Kind::Snv && v.level == Level::Mutation).collect();
    assert_eq!(snvs.len(), 1);
    assert!(has(&run, 45_352, b"G", b"A"));
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_calls_evolved_lambda() {
    let Some(run) = real(
        &["illumina/SRR17327625_lambda_evolved_R1.fastq.gz", "illumina/SRR17327625_lambda_evolved_R2.fastq.gz"],
        "lambda_phage.gb",
        None,
    ) else {
        return eprintln!("skipped: no data");
    };
    for (p, f, t) in [(18_503, b'C', b'T'), (18_734, b'T', b'C'), (18_823, b'G', b'A'), (20_661, b'A', b'G'), (21_714, b'G', b'A')] {
        assert!(has(&run, p, &[f], &[t]), "{p}");
    }
    let gap = run.variants.iter().find(|v| v.kind == Kind::Gap && v.end() - v.pos > 5000).expect("deletion gap");
    eprintln!("gap {}..{}", gap.pos + 1, gap.end());
    assert!((gap.pos as isize + 1 - 21_738).abs() < 30 && (gap.end() as isize - 27_723).abs() < 30);
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_calls_sanger() {
    for (ab1, fa) in [("sanger/sage.ab1", "sequencing/sanger/sage.ref.fa"), ("sanger/indigo_het_indel.ab1", "sequencing/sanger/indigo_het_indel.ref.fa")] {
        let Some(run) = real(&[ab1], fa, None) else {
            return eprintln!("skipped: no data");
        };
        eprintln!("{ab1}: {:?}", run.stats);
        assert_eq!(run.platform, Platform::Sanger);
        assert_eq!(run.stats.mapped, 1);
    }
}

// ---- Saving in .edna -------------------------------------------------------------------

/// Write `run`, read it back, and check what must survive.
fn roundtrip(run: &Run) -> Run {
    let entries: Vec<(String, Vec<u8>)> = store::write_run(run).unwrap().into_iter().map(|(n, b, _)| (n, b)).collect();
    let loaded = store::read_runs(&entries);
    assert!(loaded.warnings.is_empty(), "{:?}", loaded.warnings);
    assert_eq!(loaded.claimed.len(), entries.len());
    let [back]: [Run; 1] = loaded.runs.try_into().ok().unwrap();
    assert_eq!(back.id, run.id);
    assert_eq!(back.name, run.name);
    assert_eq!(back.platform, run.platform);
    assert_eq!(back.params, run.params);
    assert_eq!(back.stats, run.stats);
    assert_eq!(back.variants, run.variants);
    assert_eq!(back.ref_hash, run.ref_hash);
    assert_eq!(back.coverage, run.coverage);
    let (a, b) = (run.data.as_ref().unwrap(), back.data.as_ref().unwrap());
    assert_eq!(a.reference, b.reference);
    assert_eq!(a.hits, b.hits);
    assert_eq!(a.reads.len(), b.reads.len());
    for (x, y) in a.reads.iter().zip(&b.reads) {
        assert_eq!((&x.name, &x.seq, &x.qual, x.mate), (&y.name, &y.seq, &y.qual, y.mate));
    }
    assert_eq!(a.traces.len(), b.traces.len());
    for (x, y) in a.traces.iter().zip(&b.traces) {
        assert_eq!((&x.file, &x.raw, x.trim, &x.hit), (&y.file, &y.raw, y.trim, &y.hit));
    }
    back
}

#[test]
fn runs_survive_a_save() {
    use align::simulate::{self, Rng};
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("samples/pUC19.gb");
    let mut doc = crate::model::Document::open(&path).unwrap();
    let reference = align::normalize(&doc.seq);
    let mut rng = Rng::new(11);
    let (sample, _) = simulate::plant(&reference, 3, 1, false, &mut rng);
    let sim = simulate::illumina(&sample, doc.circular, 600, 150, 0.003, &mut rng);
    let reads: Vec<Read> = sim
        .iter()
        .enumerate()
        .map(|(i, r)| Read { name: format!("r{i}"), seq: r.seq.clone(), qual: vec![30 + (i % 9) as u8; r.seq.len()], mate: (i % 3) as u8 })
        .collect();
    let (log, cancel) = quiet();
    let pr = Progress { log: &log, cancel: &cancel };
    let params = CallParams::for_platform(Platform::Illumina);
    let (data, variants, stats) = align_reads(reads, Platform::Illumina, &reference, doc.circular, &params, &pr).unwrap();
    let mut run = empty_run(reference.len());
    run.circular = doc.circular;
    run.variants = variants;
    run.variants[0].status = Status::Rejected;
    run.stats = stats;
    run.coverage = Arc::new(data.pileup.coverage());
    run.ref_hash = ref_hash(&reference);
    run.data = Some(Arc::new(data));
    roundtrip(&run);

    // Through a whole .edna, alongside the sequence.
    doc.add_run(run.clone());
    let dir = std::env::temp_dir().join(format!("edict-store-{}", new_id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("p.edna");
    std::fs::write(&file, doc.serialize_as(crate::model::Format::Native).unwrap()).unwrap();
    let back = crate::model::Document::open(&file).unwrap();
    std::fs::remove_dir_all(&dir).ok();
    assert!(back.warnings.is_empty(), "{:?}", back.warnings);
    assert_eq!(back.runs.len(), 1);
    assert_eq!(back.runs[0].variants, run.variants);
    assert!(!back.runs[0].stale(&back.ref_hash()));

    // A damaged run is kept byte for byte, not dropped.
    let mut entries: Vec<(String, Vec<u8>)> = store::write_run(&run).unwrap().into_iter().map(|(n, b, _)| (n, b)).collect();
    entries.retain(|(n, _)| !n.ends_with("reads.bam"));
    let loaded = store::read_runs(&entries);
    assert!(loaded.runs.is_empty() && loaded.claimed.is_empty());
    assert_eq!(loaded.warnings.len(), 1);
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_sanger_survives_a_save() {
    let Some(mut run) = real(&["sanger/sage.ab1", "sanger/indigo_het_indel.ab1"], "sequencing/sanger/sage.ref.fa", Some(Platform::Sanger)) else {
        return eprintln!("skipped: no data");
    };
    if let Some(v) = run.variants.first_mut() {
        v.status = Status::Accepted;
    }
    let back = roundtrip(&run);
    assert_eq!(back.data.unwrap().traces.len(), 2);
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_reads_survive_a_save() {
    let Some(run) = real(&["illumina/SRR23602553_pUC19_lambda_T4.fastq.gz"], "lambda_phage.gb", None) else {
        return eprintln!("skipped: no data");
    };
    let t = std::time::Instant::now();
    let bytes: u64 = store::write_run(&run).unwrap().iter().map(|e| e.1.len() as u64).sum();
    eprintln!("wrote {bytes} bytes in {:.2} s", t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    roundtrip(&run);
    eprintln!("round trip in {:.2} s", t.elapsed().as_secs_f64());
}
