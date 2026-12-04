//! End-to-end aligner tests on reads simulated from the repo's sample references, with
//! planted mutations; plus `#[ignore]`d checks against the public runs that
//! scripts/fetch-seq-testdata.sh downloads.

use super::simulate::{self, Change, Rng, SimRead};
use super::*;
use std::collections::HashMap;
use std::path::Path;

fn sample(name: &str) -> (Vec<u8>, bool) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("samples").join(name);
    let doc = crate::model::Document::open(&path).unwrap();
    (normalize(&doc.seq), doc.circular)
}

/// Per-position counts (A C G T deletion) and insertions before each position.
struct Pile {
    len: usize,
    counts: Vec<[u32; 5]>,
    ins: Vec<HashMap<Vec<u8>, u32>>,
}

impl Pile {
    fn new(len: usize) -> Pile {
        Pile { len, counts: vec![[0; 5]; len], ins: vec![HashMap::new(); len] }
    }

    fn add(&mut self, read: &[u8], hit: &Hit) {
        let q = if hit.reverse { revcomp(read) } else { normalize(read) };
        let (mut r, mut i) = (hit.ref_start, 0);
        for &(op, n) in hit.cigar.ops() {
            let n = n as usize;
            match op {
                Op::Match | Op::Mismatch => {
                    for _ in 0..n {
                        if let Some(b) = b"ACGT".iter().position(|&c| c == q[i]) {
                            self.counts[r % self.len][b] += 1;
                        }
                        r += 1;
                        i += 1;
                    }
                }
                Op::Del => {
                    for _ in 0..n {
                        self.counts[r % self.len][4] += 1;
                        r += 1;
                    }
                }
                Op::Ins => {
                    *self.ins[r % self.len].entry(q[i..i + n].to_vec()).or_default() += 1;
                    i += n;
                }
                Op::SoftClip => i += n,
            }
        }
    }

    fn depth(&self, p: usize) -> u32 {
        self.counts[p].iter().sum()
    }

    /// Majority-rule differences from `reference` wherever depth is at least `min_depth`.
    fn changes(&self, reference: &[u8], min_depth: u32) -> Vec<Change> {
        let mut out: Vec<Change> = Vec::new();
        for p in 0..self.len {
            let d = self.depth(p);
            if d < min_depth {
                continue;
            }
            // Vote on whether there is an insertion, then on its sequence (errors inside an
            // insertion split the second vote, not the first).
            let with_ins: u32 = self.ins[p].values().sum();
            if let Some((s, _)) = self.ins[p].iter().max_by_key(|(s, &c)| (c, std::cmp::Reverse((*s).clone()))) {
                if with_ins * 2 > d {
                    out.push(Change { pos: p, reference: vec![], alt: s.clone() });
                }
            }
            let top = (0..5).max_by_key(|&b| self.counts[p][b]).unwrap();
            if top == 4 {
                match out.last_mut() {
                    Some(c) if c.alt.is_empty() && c.pos + c.reference.len() == p => c.reference.push(reference[p]),
                    _ => out.push(Change { pos: p, reference: vec![reference[p]], alt: vec![] }),
                }
            } else if b"ACGT"[top] != reference[p] {
                out.push(Change { pos: p, reference: vec![reference[p]], alt: vec![b"ACGT"[top]] });
            }
        }
        out
    }
}

struct Outcome {
    mapped: usize,
    total: usize,
    pile: Pile,
}

fn run(aligner: &Aligner, reads: &[SimRead]) -> Outcome {
    let seqs: Vec<&[u8]> = reads.iter().map(|r| r.seq.as_slice()).collect();
    let hits = aligner.align_all(&seqs, 8, &AtomicBool::new(false)).unwrap();
    let mut pile = Pile::new(aligner.len());
    let mut mapped = 0;
    for (read, hs) in reads.iter().zip(&hits) {
        if !hs.is_empty() {
            mapped += 1;
        }
        for h in hs {
            assert_eq!(h.cigar.query_len(), read.seq.len());
            assert!(h.ref_start < aligner.len());
            if h.mapq >= 5 {
                pile.add(&read.seq, h);
            }
        }
    }
    Outcome { mapped, total: reads.len(), pile }
}

fn show(c: &[Change]) -> String {
    c.iter()
        .map(|c| {
            format!("{}:{}>{}", c.pos, String::from_utf8_lossy(&c.reference), String::from_utf8_lossy(&c.alt))
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn check(name: &str, reference: &[u8], planted: &[Change], o: &Outcome, min_mapped: f64) {
    let rate = o.mapped as f64 / o.total as f64;
    assert!(rate >= min_mapped, "{name}: mapped {rate:.4}");
    let found = o.pile.changes(reference, 8);
    assert_eq!(show(&found), show(planted), "{name}");
}

#[test]
fn illumina_reads_on_puc19_recover_planted_changes() {
    let (seq, circular) = sample("pUC19.gb");
    assert!(circular);
    let mut rng = Rng::new(1);
    let (mutant, planted) = simulate::plant(&seq, 6, 4, true, &mut rng);
    let reads = simulate::illumina(&mutant, true, 900, 150, 0.003, &mut rng);
    // Plenty of reads must run across the origin for this to test anything.
    let across = reads.iter().filter(|r| r.start + 150 > mutant.len()).count();
    assert!(across > 20);
    let a = Aligner::new(&seq, true, Platform::Illumina);
    let o = run(&a, &reads);
    check("illumina pUC19", &seq, &planted, &o, 0.995);
}

#[test]
fn nanopore_reads_on_puc19_recover_planted_changes() {
    let (seq, _) = sample("pUC19.gb");
    let mut rng = Rng::new(2);
    let (mutant, planted) = simulate::plant(&seq, 6, 4, true, &mut rng);
    let reads = simulate::nanopore(&mutant, true, 120, 2000, 0.08, &mut rng);
    let a = Aligner::new(&seq, true, Platform::Nanopore);
    let o = run(&a, &reads);
    check("nanopore pUC19", &seq, &planted, &o, 0.98);
}

#[test]
fn illumina_reads_on_lambda_recover_planted_changes() {
    let (seq, circular) = sample("lambda_phage.gb");
    assert!(!circular);
    let mut rng = Rng::new(3);
    let (mutant, planted) = simulate::plant(&seq, 25, 15, false, &mut rng);
    let reads = simulate::illumina(&mutant, false, 10_000, 150, 0.003, &mut rng);
    let a = Aligner::new(&seq, false, Platform::Illumina);
    let o = run(&a, &reads);
    check("illumina lambda", &seq, &planted, &o, 0.995);
}

#[test]
fn nanopore_reads_on_lambda_recover_planted_changes() {
    let (seq, _) = sample("lambda_phage.gb");
    let mut rng = Rng::new(4);
    let (mutant, planted) = simulate::plant(&seq, 25, 15, false, &mut rng);
    let reads = simulate::nanopore(&mutant, false, 600, 4000, 0.08, &mut rng);
    let a = Aligner::new(&seq, false, Platform::Nanopore);
    let o = run(&a, &reads);
    check("nanopore lambda", &seq, &planted, &o, 0.98);
}

#[test]
fn a_read_across_a_large_deletion_splits() {
    let (seq, _) = sample("lambda_phage.gb");
    // The read: 1 kb before a 3 kb deletion and 1 kb after it.
    let read = [&seq[10_000..11_000], &seq[14_000..15_000]].concat();
    for platform in [Platform::Illumina, Platform::Nanopore] {
        let a = Aligner::new(&seq, false, platform);
        let hits = a.align(&read);
        assert_eq!(hits.len(), 2, "{platform:?}");
        let mut spans: Vec<_> = hits.iter().map(|h| (h.ref_start, h.ref_end)).collect();
        spans.sort();
        assert_eq!(spans, vec![(10_000, 11_000), (14_000, 15_000)], "{platform:?}");
        assert!(!hits[0].supplementary && hits[1].supplementary);
        assert!(hits.iter().all(|h| h.mapq >= 30));
    }
}

#[test]
fn a_reverse_read_wraps_the_origin() {
    let (seq, _) = sample("pUC19.gb");
    let len = seq.len();
    let frag = [&seq[len - 400..], &seq[..600]].concat();
    let a = Aligner::new(&seq, true, Platform::Nanopore);
    let hits = a.align(&revcomp(&frag));
    assert_eq!(hits.len(), 1);
    let h = &hits[0];
    assert!(h.reverse);
    assert_eq!((h.ref_start, h.ref_end), (len - 400, len + 600));
    assert_eq!(h.cigar.to_string(), "1000=");
    assert!(h.mapq >= 50);
}

#[test]
fn sanger_read_aligns_locally_on_either_strand() {
    let (seq, _) = sample("pUC19.gb");
    let len = seq.len();
    let mut frag = [&seq[len - 300..], &seq[..500]].concat();
    frag[350] = if frag[350] == b'A' { b'C' } else { b'A' }; // a point mutation at ref 50
    // Noisy ends, as untrimmed Sanger calls have.
    let mut rng = Rng::new(9);
    let junk = |rng: &mut Rng| (0..30).map(|_| rng.base()).collect::<Vec<u8>>();
    let read = [junk(&mut rng), revcomp(&frag), junk(&mut rng)].concat();
    let a = Aligner::new(&seq, true, Platform::Sanger);
    let hits = a.align(&read);
    assert_eq!(hits.len(), 1);
    let h = &hits[0];
    assert!(h.reverse);
    // A junk base can happen to match and extend the local alignment by a base or two.
    assert!((len - 303..=len - 300).contains(&h.ref_start), "{}", h.ref_start);
    assert!((len + 500..=len + 503).contains(&h.ref_end), "{}", h.ref_end);
    assert_eq!(h.cigar.edits(), 1);
}

#[test]
fn unrelated_reads_do_not_map() {
    let (seq, _) = sample("pUC19.gb");
    let mut rng = Rng::new(5);
    let a = Aligner::new(&seq, true, Platform::Illumina);
    let b = Aligner::new(&seq, true, Platform::Nanopore);
    for _ in 0..50 {
        let r: Vec<u8> = (0..150).map(|_| rng.base()).collect();
        assert!(a.align(&r).is_empty());
        let r: Vec<u8> = (0..3000).map(|_| rng.base()).collect();
        assert!(b.align(&r).is_empty());
    }
}

// ---- Real data (scripts/fetch-seq-testdata.sh) ----------------------------------------

fn fastq(rel: &str, limit: usize) -> Option<Vec<Vec<u8>>> {
    use std::io::BufRead;
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("samples/sequencing").join(rel);
    let file = std::fs::File::open(&path).ok()?;
    let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(file));
    let mut out = Vec::new();
    for (i, line) in r.lines().enumerate() {
        let line = line.ok()?;
        if i % 4 == 1 {
            out.push(line.into_bytes());
            if out.len() >= limit {
                break;
            }
        }
    }
    Some(out)
}

/// Align a real run and report coverage, mean depth and majority changes.
fn real(rel: &str, reference: &str, platform: Platform, limit: usize) -> Option<(f64, f64, Vec<Change>, f64)> {
    let reads = fastq(rel, limit)?;
    let (seq, circular) = sample(reference);
    let a = Aligner::new(&seq, circular, platform);
    let t = std::time::Instant::now();
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let hits = a.align_all(&reads, threads, &AtomicBool::new(false)).unwrap();
    eprintln!("{rel}: {} reads aligned in {:.2?}", reads.len(), t.elapsed());
    let mut pile = Pile::new(a.len());
    let mut mapped = 0;
    for (r, hs) in reads.iter().zip(&hits) {
        mapped += !hs.is_empty() as usize;
        for h in hs.iter().filter(|h| h.mapq >= 5) {
            pile.add(r, h);
        }
    }
    let covered = (0..a.len()).filter(|&p| pile.depth(p) > 0).count() as f64 / a.len() as f64;
    let mean = (0..a.len()).map(|p| pile.depth(p) as f64).sum::<f64>() / a.len() as f64;
    let changes = pile.changes(&seq, 10);
    Some((covered, mean, changes, mapped as f64 / reads.len() as f64))
}

fn has_snv(c: &[Change], pos1: usize, from: u8, to: u8) -> bool {
    c.iter().any(|c| c.pos + 1 == pos1 && c.reference == [from] && c.alt == [to])
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_nanopore_lambda() {
    let Some((cov, mean, ch, rate)) = real("nanopore/SRR7853499_lambda_2k.fastq.gz", "lambda_phage.gb", Platform::Nanopore, usize::MAX)
    else {
        return eprintln!("skipped: no data");
    };
    eprintln!("coverage {cov:.4}, mean depth {mean:.1}, mapped {rate:.3}, changes: {}", show(&ch));
    assert!(cov > 0.995);
    // minimap2 maps 80.05% of these 2,000 reads, at 302.8x counting deletions (samtools
    // depth -J). Old R9 calls: many homopolymer sites really are majority deletions, so
    // only the four SNVs are checked here; calling (not alignment) deals with the rest.
    assert!((rate - 0.8005).abs() < 0.01, "{rate}");
    assert!((mean - 302.8).abs() / 302.8 < 0.02, "{mean}");
    for (p, f, t) in [(37_589, b'C', b'T'), (37_742, b'C', b'T'), (43_082, b'G', b'A'), (45_352, b'G', b'A')] {
        assert!(has_snv(&ch, p, f, t), "{p}");
    }
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_illumina_lambda_and_puc19() {
    // The MiSeq run mixes pUC19, lambda and T4 reads; each reference sees only its own.
    let Some((cov, mean, ch, _)) = real("illumina/SRR23602553_pUC19_lambda_T4.fastq.gz", "lambda_phage.gb", Platform::Illumina, usize::MAX)
    else {
        return eprintln!("skipped: no data");
    };
    eprintln!("lambda: coverage {cov:.4}, mean depth {mean:.1}, changes: {}", show(&ch));
    assert!(cov > 0.995);
    assert!((mean - 84.0).abs() / 84.0 < 0.02, "{mean}");
    for (p, f, t) in [(37_589, b'C', b'T'), (37_742, b'C', b'T'), (43_082, b'G', b'A'), (45_352, b'G', b'A')] {
        assert!(has_snv(&ch, p, f, t), "{p}");
    }
    let (cov, mean, ch, _) =
        real("illumina/SRR23602553_pUC19_lambda_T4.fastq.gz", "pUC19.gb", Platform::Illumina, usize::MAX).unwrap();
    eprintln!("pUC19: coverage {cov:.4}, mean depth {mean:.1}, changes: {}", show(&ch));
    assert!(cov > 0.995);
    // minimap2 against pUC19 alone: 248.8x. (Against pUC19 and pBR322 together, reads in
    // their shared ori and bla split between them.)
    assert!((mean - 248.8).abs() / 248.8 < 0.02, "{mean}");
    assert!(ch.is_empty());
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_illumina_evolved_lambda() {
    let Some((cov, mean, ch, _)) =
        real("illumina/SRR17327625_lambda_evolved_R1.fastq.gz", "lambda_phage.gb", Platform::Illumina, usize::MAX)
    else {
        return eprintln!("skipped: no data");
    };
    eprintln!("coverage {cov:.4}, mean depth {mean:.1}, changes ({}): {}", ch.len(), show(&ch));
    // The 21,738-27,723 deletion leaves ~12% of lambda uncovered.
    assert!((cov - 0.877).abs() < 0.02, "{cov}");
    for (p, f, t) in [(18_503, b'C', b'T'), (18_734, b'T', b'C'), (18_823, b'G', b'A'), (20_661, b'A', b'G'), (21_714, b'G', b'A')] {
        assert!(has_snv(&ch, p, f, t), "{p}");
    }
}

#[test]
#[ignore = "needs scripts/fetch-seq-testdata.sh"]
fn real_nanopore_lambda_control_strand() {
    let Some((cov, mean, ch, rate)) =
        real("nanopore/SRR37543653_lambda_DCS.fastq.gz", "lambda_phage.gb", Platform::Nanopore, usize::MAX)
    else {
        return eprintln!("skipped: no data");
    };
    let snvs: Vec<_> = ch.iter().filter(|c| c.reference.len() == 1 && c.alt.len() == 1).cloned().collect();
    eprintln!("coverage {cov:.4}, mean depth {mean:.1}, mapped {rate:.3}, SNVs: {}", show(&snvs));
    // The DCS is the 3.6 kb at 45.0-48.5 kb: 7.4% of lambda. minimap2 maps 84.3% of reads.
    assert!((cov - 0.074).abs() < 0.01, "{cov}");
    assert!((rate - 0.843).abs() < 0.01, "{rate}");
    assert!(has_snv(&ch, 45_352, b'G', b'A'));
    assert_eq!(snvs.len(), 1);
}
