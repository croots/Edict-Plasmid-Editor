//! VCF 4.3 and consensus FASTA for a run's variants.

use std::fmt::Write as _;

use super::call::{flags, Kind, Level, Status, Variant};
use super::Run;

/// Variants to export: accepted and applied ones when any were reviewed, otherwise all
/// that aren't rejected or held back.
pub fn chosen(run: &Run) -> Vec<&Variant> {
    let reviewed = run.variants.iter().any(|v| matches!(v.status, Status::Accepted | Status::Applied));
    run.variants
        .iter()
        .filter(|v| v.kind != Kind::Gap)
        .filter(|v| if reviewed { matches!(v.status, Status::Accepted | Status::Applied) } else { v.status != Status::Rejected && !v.held() })
        .collect()
}

/// A VCF of `variants` against `reference` (named `chrom`). Indels carry the base before
/// them, as VCF requires; one at position 0 carries the base after.
pub fn vcf(run: &Run, chrom: &str, reference: &[u8], variants: &[&Variant]) -> String {
    let chrom: String = chrom.chars().map(|c| if c.is_whitespace() || c == ':' { '_' } else { c }).collect();
    let mut s = String::new();
    s.push_str("##fileformat=VCFv4.3\n");
    let _ = writeln!(s, "##source=Edict {}", env!("CARGO_PKG_VERSION"));
    let _ = writeln!(s, "##contig=<ID={chrom},length={}>", reference.len());
    let _ = writeln!(s, "##sample={},platform={}", run.name, run.platform.name());
    s.push_str("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n");
    s.push_str("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n");
    s.push_str("##INFO=<ID=MIXED,Number=0,Type=Flag,Description=\"Mixed or heterozygous call\">\n");
    s.push_str("##INFO=<ID=FLAGS,Number=.,Type=String,Description=\"Caller flags\">\n");
    s.push_str("##INFO=<ID=STATUS,Number=1,Type=String,Description=\"Review status\">\n");
    s.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    s.push_str("##FILTER=<ID=held,Description=\"Held back by the caller\">\n");
    s.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    let up = |b: &[u8]| String::from_utf8_lossy(&b.to_ascii_uppercase()).into_owned();
    for v in variants {
        let (pos, r, a) = if v.reference.len() == v.alt.len() && !v.reference.is_empty() {
            (v.pos, v.reference.clone(), v.alt.clone())
        } else if v.pos > 0 {
            let pad = reference[v.pos - 1];
            let mut r = vec![pad];
            r.extend_from_slice(&v.reference);
            let mut a = vec![pad];
            a.extend_from_slice(&v.alt);
            (v.pos - 1, r, a)
        } else {
            let pad = reference.get(v.end()).copied().unwrap_or(b'N');
            let mut r = v.reference.clone();
            r.push(pad);
            let mut a = v.alt.clone();
            a.push(pad);
            (v.pos, r, a)
        };
        let mut info = format!("DP={};AF={:.3}", v.depth, v.af());
        if v.level == Level::Mixed {
            info.push_str(";MIXED");
        }
        let f = flags::names(v.flags);
        if !f.is_empty() {
            let _ = write!(info, ";FLAGS={}", f.join(","));
        }
        let _ = write!(info, ";STATUS={:?}", v.status);
        let filter = if v.held() { "held" } else { "PASS" };
        let _ = writeln!(s, "{chrom}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}", pos + 1, up(&r), up(&a));
    }
    s
}

/// The reference with `variants` applied (right to left so positions hold). Mixed calls
/// use their IUPAC code when single-base; gaps become `N`s when `mask_gaps`.
pub fn consensus(reference: &[u8], variants: &[&Variant], gaps: &[&Variant], mask_gaps: bool) -> Vec<u8> {
    let mut seq = reference.to_vec();
    if mask_gaps {
        for g in gaps {
            for b in &mut seq[g.pos..g.end().min(reference.len())] {
                *b = b'N';
            }
        }
    }
    let mut vs: Vec<&&Variant> = variants.iter().filter(|v| v.kind != Kind::Gap).collect();
    vs.sort_by_key(|v| std::cmp::Reverse(v.pos));
    let mut last = usize::MAX;
    for v in vs {
        if v.end() > last {
            continue; // overlaps one already applied
        }
        seq.splice(v.pos..v.end(), v.alt.iter().copied());
        last = v.pos;
    }
    seq
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(pos: usize, r: &[u8], a: &[u8], kind: Kind) -> Variant {
        Variant { pos, reference: r.to_vec(), alt: a.to_vec(), kind, level: Level::Mutation, depth: 20, alt_count: 19, flags: 0, status: Status::Pending, note: String::new() }
    }

    #[test]
    fn vcf_pads_indels_and_consensus_applies() {
        let reference = b"ACGTACGTAC";
        let snv = v(2, b"G", b"T", Kind::Snv);
        let del = v(5, b"CG", b"", Kind::Deletion);
        let ins = v(0, b"", b"TT", Kind::Insertion);
        let gap = v(8, b"AC", b"", Kind::Gap);
        let run = super::super::tests::empty_run(reference.len());
        let text = vcf(&run, "my seq", reference, &[&ins, &snv, &del]);
        let rows: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(rows[0].starts_with("my_seq\t1\t.\tA\tTTA\t"), "{}", rows[0]);
        assert!(rows[1].starts_with("my_seq\t3\t.\tG\tT\t"));
        assert!(rows[2].starts_with("my_seq\t5\t.\tACG\tA\t"), "{}", rows[2]);
        assert_eq!(consensus(reference, &[&snv, &del, &ins], &[&gap], true), b"TTACTTATNN".to_vec());
    }
}
