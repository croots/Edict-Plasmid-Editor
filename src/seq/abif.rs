//! ABIF (`.ab1`) reader: the four processed dye traces and the basecaller's calls.
//!
//! An ABIF file is a big-endian flat directory of tagged entries. We read only what the
//! chromatogram and the caller need: `DATA9`–`DATA12` (processed traces), `FWO_1` (which
//! base each trace is), `PBAS2`/`PLOC2`/`PCON2` (edited calls, peak positions, qualities;
//! falling back to the unedited `…1` copies) and the sample name.

use anyhow::{bail, Context, Result};

/// A Sanger trace.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Trace {
    pub name: String,
    /// Trace intensities in A, C, G, T order, all the same length.
    pub channels: [Vec<i16>; 4],
    /// Called bases (upper case; N or IUPAC codes where the basecaller was unsure).
    pub bases: Vec<u8>,
    /// The scan (index into `channels`) of each call's peak.
    pub peaks: Vec<u32>,
    /// Phred quality of each call. Zero when the file has none.
    pub quals: Vec<u8>,
    /// Instrument model, if given (`MODL1`).
    pub model: String,
}

pub const MAGIC: &[u8; 4] = b"ABIF";

struct Entry {
    name: [u8; 4],
    number: i32,
    elem_size: usize,
    count: usize,
    data: (usize, usize),
}

fn be16(b: &[u8], at: usize) -> Result<i16> {
    Ok(i16::from_be_bytes(b.get(at..at + 2).context("truncated ABIF")?.try_into().unwrap()))
}

fn be32(b: &[u8], at: usize) -> Result<i32> {
    Ok(i32::from_be_bytes(b.get(at..at + 4).context("truncated ABIF")?.try_into().unwrap()))
}

fn entry(b: &[u8], at: usize) -> Result<Entry> {
    let name: [u8; 4] = b.get(at..at + 4).context("truncated ABIF")?.try_into().unwrap();
    let number = be32(b, at + 4)?;
    let elem_size = be16(b, at + 10)?.max(0) as usize;
    let count = be32(b, at + 12)?.max(0) as usize;
    let size = be32(b, at + 16)?.max(0) as usize;
    // Data of four bytes or fewer sits in the offset field itself.
    let offset = if size <= 4 { at + 20 } else { be32(b, at + 20)?.max(0) as usize };
    if offset.checked_add(size).is_none_or(|end| end > b.len()) {
        bail!("ABIF entry {} points past the end of the file", String::from_utf8_lossy(&name));
    }
    Ok(Entry { name, number, elem_size, count, data: (offset, size) })
}

/// Whether `bytes` start like an ABIF file.
pub fn sniff(bytes: &[u8]) -> bool {
    bytes.starts_with(MAGIC)
}

pub fn read(bytes: &[u8]) -> Result<Trace> {
    if !sniff(bytes) {
        bail!("not an ABIF file");
    }
    let root = entry(bytes, 6)?;
    let (dir, _) = root.data;
    if root.count > 100_000 {
        bail!("ABIF directory too large");
    }
    let mut entries = Vec::with_capacity(root.count);
    for i in 0..root.count {
        entries.push(entry(bytes, dir + i * 28)?);
    }
    let find = |name: &[u8; 4], number: i32| entries.iter().find(|e| &e.name == name && e.number == number);
    let raw = |e: &Entry| &bytes[e.data.0..e.data.0 + e.data.1];
    let shorts = |e: &Entry| -> Vec<i16> {
        raw(e).chunks_exact(2).take(e.count).map(|c| i16::from_be_bytes([c[0], c[1]])).collect()
    };
    let text = |e: &Entry| -> String {
        let r = raw(e);
        // pString (type 18) has a length byte first; plain char arrays don't.
        let r = if e.elem_size == 1 && !r.is_empty() && r[0] as usize == r.len() - 1 { &r[1..] } else { r };
        String::from_utf8_lossy(r).trim_end_matches('\0').trim().to_string()
    };

    let order = find(b"FWO_", 1).map(|e| raw(e).to_vec()).unwrap_or_else(|| b"GATC".to_vec());
    let mut channels: [Vec<i16>; 4] = Default::default();
    for (i, &base) in order.iter().take(4).enumerate() {
        let slot = match base.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => bail!("unexpected dye order {:?}", String::from_utf8_lossy(&order)),
        };
        let e = find(b"DATA", 9 + i as i32).context("ABIF file has no processed traces (DATA9-12)")?;
        channels[slot] = shorts(e);
    }
    let scans = channels.iter().map(Vec::len).min().unwrap_or(0);
    for c in &mut channels {
        c.truncate(scans);
    }
    let pick = |name: &[u8; 4]| find(name, 2).or_else(|| find(name, 1));
    let bases: Vec<u8> =
        pick(b"PBAS").map(|e| raw(e).iter().map(|b| b.to_ascii_uppercase()).collect()).unwrap_or_default();
    let peaks: Vec<u32> = pick(b"PLOC").map(|e| shorts(e).into_iter().map(|p| (p as u16) as u32).collect()).unwrap_or_default();
    let mut quals: Vec<u8> = pick(b"PCON").map(|e| raw(e).to_vec()).unwrap_or_default();
    if bases.is_empty() || peaks.len() < bases.len() {
        bail!("ABIF file has no base calls with peak positions");
    }
    quals.resize(bases.len(), 0);
    let mut peaks = peaks;
    peaks.truncate(bases.len());
    let name = find(b"SMPL", 1).map(text).unwrap_or_default();
    let model = find(b"MODL", 1).map(text).unwrap_or_default();
    Ok(Trace { name, channels, bases, peaks, quals, model })
}

impl Trace {
    /// The four intensities at call `i`'s peak, in A C G T order.
    pub fn at_peak(&self, i: usize) -> [i16; 4] {
        let p = self.peaks[i] as usize;
        std::array::from_fn(|c| self.channels[c].get(p).copied().unwrap_or(0))
    }

    /// The strongest other base at call `i`, and its peak height as a fraction of the
    /// called base's. A clean call is near 0; a 50:50 mix is near 1.
    pub fn secondary(&self, i: usize) -> Option<(u8, f32)> {
        let h = self.at_peak(i);
        let called = b"ACGT".iter().position(|&b| b == self.bases[i]).unwrap_or_else(|| (0..4).max_by_key(|&c| h[c]).unwrap());
        let primary = h[called].max(1) as f32;
        let (c, &v) = h.iter().enumerate().filter(|&(c, _)| c != called).max_by_key(|&(_, v)| *v)?;
        Some((b"ACGT"[c], (v.max(0) as f32 / primary).min(4.0)))
    }

    /// Whether the file carried per-call qualities (PCON).
    pub fn has_quals(&self) -> bool {
        self.quals.iter().any(|&q| q > 0)
    }

    /// Phred-like qualities for traces without PCON, from peak purity (how far the next
    /// channel sits below the called one) and peak height against its neighbours, so a
    /// fading or noisy tail scores low and Mott trimming can cut it.
    pub fn estimate_quals(&self) -> Vec<u8> {
        let n = self.bases.len();
        let heights: Vec<f32> = (0..n).map(|i| self.at_peak(i).iter().copied().max().unwrap_or(0).max(0) as f32).collect();
        (0..n)
            .map(|i| {
                if !b"ACGT".contains(&self.bases[i]) {
                    return 2;
                }
                let r = self.secondary(i).map_or(0.0, |s| s.1).max(0.003);
                let purity = -20.0 * r.log10();
                // Height against the median of the 21 calls around it.
                let (a, b) = (i.saturating_sub(10), (i + 11).min(n));
                let mut w: Vec<f32> = heights[a..b].to_vec();
                w.sort_by(|x, y| x.total_cmp(y));
                let med = w[w.len() / 2].max(1.0);
                let rel = (heights[i] / med).min(1.0);
                let q = purity * rel.sqrt() - if heights[i] < 50.0 { 10.0 } else { 0.0 };
                q.clamp(2.0, 50.0) as u8
            })
            .collect()
    }

    /// The same trace read from the other strand: channels complemented and reversed,
    /// calls reverse-complemented.
    #[cfg(test)]
    pub fn reverse_complement(&self) -> Trace {
        let scans = self.channels[0].len();
        let rev = |c: &Vec<i16>| c.iter().rev().copied().collect::<Vec<i16>>();
        Trace {
            name: self.name.clone(),
            channels: [rev(&self.channels[3]), rev(&self.channels[2]), rev(&self.channels[1]), rev(&self.channels[0])],
            bases: super::align::revcomp(&self.bases),
            peaks: self.peaks.iter().rev().map(|&p| (scans as u32).saturating_sub(1).saturating_sub(p)).collect(),
            quals: self.quals.iter().rev().copied().collect(),
            model: self.model.clone(),
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A minimal ABIF file: traces in `GATC` order and the given calls.
    pub fn build(channels: &[Vec<i16>; 4], bases: &[u8], peaks: &[u16], quals: &[u8]) -> Vec<u8> {
        let mut data: Vec<u8> = Vec::new();
        let mut dir: Vec<u8> = Vec::new();
        let mut add = |name: &[u8; 4], number: i32, etype: i16, esize: i16, count: usize, bytes: Vec<u8>| {
            dir.extend_from_slice(name);
            dir.extend_from_slice(&number.to_be_bytes());
            dir.extend_from_slice(&etype.to_be_bytes());
            dir.extend_from_slice(&esize.to_be_bytes());
            dir.extend_from_slice(&(count as i32).to_be_bytes());
            dir.extend_from_slice(&(bytes.len() as i32).to_be_bytes());
            if bytes.len() <= 4 {
                let mut inline = bytes.clone();
                inline.resize(4, 0);
                dir.extend_from_slice(&inline);
            } else {
                // Offset is fixed up below (data follows the 128-byte header).
                dir.extend_from_slice(&((128 + data.len()) as i32).to_be_bytes());
                data.extend_from_slice(&bytes);
            }
            dir.extend_from_slice(&0i32.to_be_bytes());
        };
        let be = |v: &[i16]| v.iter().flat_map(|x| x.to_be_bytes()).collect::<Vec<u8>>();
        // GATC: G=2, A=0, T=3, C=1.
        for (i, slot) in [2, 0, 3, 1].into_iter().enumerate() {
            add(b"DATA", 9 + i as i32, 4, 2, channels[slot].len(), be(&channels[slot]));
        }
        add(b"FWO_", 1, 2, 1, 4, b"GATC".to_vec());
        add(b"PBAS", 2, 2, 1, bases.len(), bases.to_vec());
        add(b"PLOC", 2, 4, 2, peaks.len(), peaks.iter().flat_map(|p| p.to_be_bytes()).collect());
        add(b"PCON", 2, 2, 1, quals.len(), quals.to_vec());
        add(b"SMPL", 1, 18, 1, 5, b"\x04test".to_vec());
        let n = dir.len() / 28;
        let mut out = Vec::new();
        out.extend_from_slice(b"ABIF");
        out.extend_from_slice(&101u16.to_be_bytes());
        out.extend_from_slice(b"tdir");
        out.extend_from_slice(&1i32.to_be_bytes());
        out.extend_from_slice(&1023i16.to_be_bytes());
        out.extend_from_slice(&28i16.to_be_bytes());
        out.extend_from_slice(&(n as i32).to_be_bytes());
        out.extend_from_slice(&(dir.len() as i32).to_be_bytes());
        out.extend_from_slice(&((128 + data.len()) as i32).to_be_bytes());
        out.extend_from_slice(&0i32.to_be_bytes());
        out.resize(128, 0);
        out.extend_from_slice(&data);
        out.extend_from_slice(&dir);
        out
    }

    /// Gaussian peaks for `bases`, every 12 scans; `mix` adds a second peak at a call.
    pub fn synthetic(bases: &[u8], mix: &[(usize, u8, f32)]) -> Vec<u8> {
        let spacing = 12usize;
        let scans = (bases.len() + 1) * spacing;
        let mut ch: [Vec<i16>; 4] = std::array::from_fn(|_| vec![0i16; scans]);
        let mut peak = |c: usize, centre: usize, h: f32| {
            for s in centre.saturating_sub(8)..(centre + 8).min(scans) {
                let d = s as f32 - centre as f32;
                ch[c][s] = ch[c][s].saturating_add((h * (-d * d / 8.0).exp()) as i16);
            }
        };
        let mut peaks = Vec::new();
        for (i, &b) in bases.iter().enumerate() {
            let centre = (i + 1) * spacing;
            peaks.push(centre as u16);
            peak(b"ACGT".iter().position(|&x| x == b).unwrap(), centre, 1000.0);
        }
        for &(i, b, f) in mix {
            peak(b"ACGT".iter().position(|&x| x == b).unwrap(), (i + 1) * spacing, 1000.0 * f);
        }
        let quals = vec![40u8; bases.len()];
        build(&ch, bases, &peaks, &quals)
    }

    #[test]
    fn reads_a_synthetic_file() {
        let bytes = synthetic(b"ACGTTGCA", &[(3, b'C', 0.5)]);
        let t = read(&bytes).unwrap();
        assert_eq!(t.bases, b"ACGTTGCA");
        assert_eq!(t.peaks[0], 12);
        assert_eq!(t.quals, vec![40; 8]);
        assert_eq!(t.name, "test");
        assert_eq!(t.at_peak(0)[0], 1000);
        let (b, f) = t.secondary(3).unwrap();
        assert_eq!(b, b'C');
        assert!((f - 0.5).abs() < 0.01);
        assert!(t.secondary(1).unwrap().1 < 0.01);
        let r = t.reverse_complement();
        assert_eq!(r.bases, b"TGCAACGT");
        assert_eq!(r.at_peak(0)[3], 1000, "last call A becomes the first call T");
    }

    #[test]
    fn rejects_garbage() {
        assert!(read(b"ABIF\0\x65").is_err());
        assert!(read(b"hello").is_err());
        let mut bytes = synthetic(b"ACGT", &[]);
        bytes.truncate(200);
        assert!(read(&bytes).is_err());
    }

    #[test]
    #[ignore = "needs scripts/fetch-seq-testdata.sh"]
    fn reads_the_public_traces() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("samples/sequencing/sanger");
        // (file, calls) as Biopython reports them.
        for (f, n) in [("sage.ab1", 1451), ("indigo_het_indel.ab1", 543), ("sangerseqR_heterozygous.ab1", 0), ("biopython_3730.ab1", 0)] {
            let Ok(bytes) = std::fs::read(dir.join(f)) else { return eprintln!("skipped: no data") };
            let t = read(&bytes).unwrap();
            eprintln!("{f}: {} calls, {} scans, name {:?}, model {:?}", t.bases.len(), t.channels[0].len(), t.name, t.model);
            if n > 0 {
                assert_eq!(t.bases.len(), n, "{f}");
            }
            assert!(t.peaks.iter().all(|&p| (p as usize) < t.channels[0].len()));
            assert!(t.peaks.windows(2).all(|w| w[0] <= w[1]));
        }
    }
}
