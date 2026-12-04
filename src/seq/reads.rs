//! Read input and output: FASTQ and FASTA (plain or gzipped), SAM and BAM in, BAM out.
//! Formats are recognised by content. BGZF and BAM are small enough formats to handle
//! here directly with flate2, so there is no htslib or noodles dependency.

use std::io::{BufRead, BufReader, Read as _, Write as _};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use super::align::cigar::{Cigar, Op};
use super::align::{revcomp, Hit, Platform};

/// One read as sequenced.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Read {
    pub name: String,
    /// Bases as written in the file (upper case).
    pub seq: Vec<u8>,
    /// Phred qualities, one per base, or empty when the file has none (FASTA).
    pub qual: Vec<u8>,
    /// 0 for an unpaired read, else 1 or 2.
    pub mate: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Abif,
    Fastq,
    Fasta,
    Sam,
    Bam,
}

fn is_gzip(b: &[u8]) -> bool {
    b.starts_with(&[0x1f, 0x8b])
}

/// Recognise a file from its first bytes (decompressed first if gzipped). `None` if it
/// isn't a format we read.
pub fn sniff(head: &[u8]) -> Option<Format> {
    if super::abif::sniff(head) {
        return Some(Format::Abif);
    }
    if is_gzip(head) {
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(head).take(4096).read_to_end(&mut out);
        if out.starts_with(b"BAM\x01") {
            return Some(Format::Bam);
        }
        return sniff_text(&out);
    }
    if head.starts_with(b"BAM\x01") {
        return Some(Format::Bam);
    }
    sniff_text(head)
}

fn sniff_text(b: &[u8]) -> Option<Format> {
    let b = b.trim_ascii_start();
    let sam_header = [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"];
    if sam_header.iter().any(|h| b.starts_with(*h)) {
        return Some(Format::Sam);
    }
    match b.first()? {
        b'@' => Some(Format::Fastq),
        b'>' => Some(Format::Fasta),
        _ => {
            // Headerless SAM: 11+ tab-separated fields with a numeric flag.
            let line = b.split(|&c| c == b'\n').next()?;
            let fields: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
            (fields.len() >= 11 && std::str::from_utf8(fields[1]).is_ok_and(|f| f.parse::<u16>().is_ok())).then_some(Format::Sam)
        }
    }
}

pub fn sniff_path(path: &Path) -> Result<Option<Format>> {
    let mut f = std::fs::File::open(path).with_context(|| format!("can't open {}", path.display()))?;
    let mut head = vec![0u8; 8192];
    let n = read_full(&mut f, &mut head)?;
    head.truncate(n);
    Ok(sniff(&head))
}

fn read_full(r: &mut impl std::io::Read, buf: &mut [u8]) -> Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

/// A reader over the file, gunzipping when needed.
fn open(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = std::fs::File::open(path).with_context(|| format!("can't open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = read_full(&mut f, &mut magic)?;
    drop(f);
    let f = std::fs::File::open(path)?;
    Ok(if n == 2 && is_gzip(&magic) {
        Box::new(BufReader::with_capacity(1 << 16, flate2::read::MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::with_capacity(1 << 16, f))
    })
}

/// Read all reads of a FASTQ, FASTA, SAM or BAM file. Secondary and supplementary SAM/BAM
/// records are skipped; reverse-strand records are turned back to the sequenced strand.
/// `cancel` is polled every few thousand reads.
pub fn read_path(path: &Path, cancel: &dyn Fn() -> bool) -> Result<Vec<Read>> {
    let format = sniff_path(path)?.with_context(|| format!("{} isn't a FASTQ, FASTA, SAM or BAM file", path.display()))?;
    let r = open(path)?;
    let reads = match format {
        Format::Fastq => fastq(r, cancel)?,
        Format::Fasta => fasta(r)?,
        Format::Sam => sam(r, cancel)?,
        Format::Bam => bam(r, cancel)?.into_iter().filter(|r| r.flag & 0x900 == 0).map(BamRecord::into_read).collect(),
        Format::Abif => bail!("{} is a Sanger trace", path.display()),
    };
    Ok(reads)
}

fn trim_eol(mut l: &[u8]) -> &[u8] {
    while let [rest @ .., b'\n' | b'\r'] = l {
        l = rest;
    }
    l
}

fn first_word(l: &[u8]) -> String {
    let w = l.split(|c| c.is_ascii_whitespace()).next().unwrap_or(&[]);
    String::from_utf8_lossy(w).into_owned()
}

/// The mate number from a `/1` `/2` suffix or a Casava `1:N:0` comment.
fn mate_of(header: &[u8]) -> u8 {
    let mut words = header.split(|c| c.is_ascii_whitespace());
    let name = words.next().unwrap_or(&[]);
    if name.ends_with(b"/1") {
        return 1;
    }
    if name.ends_with(b"/2") {
        return 2;
    }
    match words.next() {
        Some(c) if c.starts_with(b"1:") => 1,
        Some(c) if c.starts_with(b"2:") => 2,
        _ => 0,
    }
}

pub fn fastq(mut r: impl BufRead, cancel: &dyn Fn() -> bool) -> Result<Vec<Read>> {
    let mut out = Vec::new();
    let mut line = Vec::new();
    let mut header = Vec::new();
    loop {
        header.clear();
        if r.read_until(b'\n', &mut header)? == 0 {
            break;
        }
        let h = trim_eol(&header);
        if h.is_empty() {
            continue;
        }
        if h[0] != b'@' {
            bail!("FASTQ record {} doesn't start with '@'", out.len() + 1);
        }
        line.clear();
        r.read_until(b'\n', &mut line)?;
        let seq: Vec<u8> = trim_eol(&line).iter().map(|b| b.to_ascii_uppercase()).collect();
        line.clear();
        r.read_until(b'\n', &mut line)?;
        if !line.starts_with(b"+") {
            bail!("FASTQ record {} has no '+' line (multi-line FASTQ isn't supported)", out.len() + 1);
        }
        line.clear();
        r.read_until(b'\n', &mut line)?;
        let qual: Vec<u8> = trim_eol(&line).iter().map(|q| q.saturating_sub(33)).collect();
        if qual.len() != seq.len() {
            bail!("FASTQ record {} has {} bases but {} qualities", out.len() + 1, seq.len(), qual.len());
        }
        out.push(Read { name: first_word(&h[1..]), seq, qual, mate: mate_of(&h[1..]) });
        if out.len() % 8192 == 0 && cancel() {
            bail!("cancelled");
        }
    }
    Ok(out)
}

pub fn fasta(r: impl BufRead) -> Result<Vec<Read>> {
    let mut out: Vec<Read> = Vec::new();
    for line in r.split(b'\n') {
        let line = line?;
        let l = trim_eol(&line);
        if let Some(h) = l.strip_prefix(b">") {
            out.push(Read { name: first_word(h), mate: mate_of(h), ..Default::default() });
        } else if let Some(last) = out.last_mut() {
            last.seq.extend(l.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
        }
    }
    Ok(out)
}

fn flag_mate(flag: u16) -> u8 {
    if flag & 0x1 == 0 {
        0
    } else if flag & 0x40 != 0 {
        1
    } else if flag & 0x80 != 0 {
        2
    } else {
        0
    }
}

pub fn sam(r: impl BufRead, cancel: &dyn Fn() -> bool) -> Result<Vec<Read>> {
    let mut out = Vec::new();
    for (n, line) in r.split(b'\n').enumerate() {
        let line = line?;
        let l = trim_eol(&line);
        if l.is_empty() || l[0] == b'@' {
            continue;
        }
        let f: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
        if f.len() < 11 {
            bail!("SAM line {} has {} fields", n + 1, f.len());
        }
        let flag: u16 = std::str::from_utf8(f[1]).ok().and_then(|s| s.parse().ok()).context("bad SAM flag")?;
        if flag & 0x900 != 0 || f[9] == b"*" {
            continue;
        }
        let mut seq: Vec<u8> = f[9].iter().map(|b| b.to_ascii_uppercase()).collect();
        let mut qual: Vec<u8> = if f[10] == b"*" { Vec::new() } else { f[10].iter().map(|q| q.saturating_sub(33)).collect() };
        if flag & 0x10 != 0 {
            seq = revcomp(&seq);
            qual.reverse();
        }
        out.push(Read { name: String::from_utf8_lossy(f[0]).into_owned(), seq, qual, mate: flag_mate(flag) });
        if out.len() % 8192 == 0 && cancel() {
            bail!("cancelled");
        }
    }
    Ok(out)
}

// ---- BAM ---------------------------------------------------------------------------------

/// One BAM record, as far as Edict uses it.
#[derive(Clone, Debug, PartialEq)]
pub struct BamRecord {
    pub name: String,
    pub flag: u16,
    pub ref_id: i32,
    pub pos: i32,
    pub mapq: u8,
    pub cigar: Cigar,
    /// As stored: reverse-complemented when flag 0x10 is set.
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    /// The `AS` tag, if present.
    pub score: Option<i32>,
}

impl BamRecord {
    pub fn into_read(self) -> Read {
        let mate = flag_mate(self.flag);
        let (mut seq, mut qual) = (self.seq, self.qual);
        if self.flag & 0x10 != 0 {
            seq = revcomp(&seq);
            qual.reverse();
        }
        Read { name: self.name, seq, qual, mate }
    }
}

const SEQ_CODES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn take<'a>(b: &'a [u8], at: &mut usize, n: usize) -> Result<&'a [u8]> {
    let s = b.get(*at..*at + n).context("truncated BAM record")?;
    *at += n;
    Ok(s)
}

fn le32(b: &[u8]) -> i32 {
    i32::from_le_bytes(b[..4].try_into().unwrap())
}

/// The BAM header: its text and reference (name, length) list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BamHeader {
    pub text: String,
    pub refs: Vec<(String, u32)>,
}

pub fn bam(r: impl std::io::Read, cancel: &dyn Fn() -> bool) -> Result<Vec<BamRecord>> {
    Ok(bam_with_header(r, cancel)?.1)
}

pub fn bam_with_header(mut r: impl std::io::Read, cancel: &dyn Fn() -> bool) -> Result<(BamHeader, Vec<BamRecord>)> {
    let mut u32buf = [0u8; 4];
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic).context("empty BAM")?;
    if &magic != b"BAM\x01" {
        bail!("not a BAM file");
    }
    r.read_exact(&mut u32buf)?;
    let l_text = le32(&u32buf).max(0) as usize;
    if l_text > 1 << 28 {
        bail!("BAM header too large");
    }
    let mut text = vec![0u8; l_text];
    r.read_exact(&mut text)?;
    r.read_exact(&mut u32buf)?;
    let n_ref = le32(&u32buf).max(0) as usize;
    let mut refs = Vec::new();
    for _ in 0..n_ref.min(1 << 20) {
        r.read_exact(&mut u32buf)?;
        let l = le32(&u32buf).max(0) as usize;
        let mut name = vec![0u8; l.min(1 << 16)];
        r.read_exact(&mut name)?;
        r.read_exact(&mut u32buf)?;
        while name.last() == Some(&0) {
            name.pop();
        }
        refs.push((String::from_utf8_lossy(&name).into_owned(), le32(&u32buf) as u32));
    }
    let header = BamHeader { text: String::from_utf8_lossy(&text).trim_end_matches('\0').to_string(), refs };
    let mut out = Vec::new();
    let mut block = Vec::new();
    loop {
        match r.read(&mut u32buf[..1])? {
            0 => break,
            _ => r.read_exact(&mut u32buf[1..])?,
        }
        let size = le32(&u32buf);
        if !(32..1 << 28).contains(&size) {
            bail!("bad BAM record size {size}");
        }
        block.resize(size as usize, 0);
        r.read_exact(&mut block)?;
        out.push(record(&block)?);
        if out.len() % 8192 == 0 && cancel() {
            bail!("cancelled");
        }
    }
    Ok((header, out))
}

fn record(b: &[u8]) -> Result<BamRecord> {
    let ref_id = le32(&b[0..]);
    let pos = le32(&b[4..]);
    let l_name = b[8] as usize;
    let mapq = b[9];
    let n_cigar = u16::from_le_bytes([b[12], b[13]]) as usize;
    let flag = u16::from_le_bytes([b[14], b[15]]);
    let l_seq = le32(&b[16..]).max(0) as usize;
    let mut at = 32;
    let name = take(b, &mut at, l_name)?;
    let name = String::from_utf8_lossy(name.strip_suffix(&[0]).unwrap_or(name)).into_owned();
    let mut cigar = Cigar::default();
    for c in take(b, &mut at, n_cigar * 4)?.chunks_exact(4) {
        let v = u32::from_le_bytes(c.try_into().unwrap());
        let (len, op) = (v >> 4, v & 0xf);
        let op = match op {
            0 | 7 => Op::Match, // M is refined against the reference by the caller if needed
            8 => Op::Mismatch,
            1 => Op::Ins,
            2 | 3 => Op::Del,
            4 => Op::SoftClip,
            5 | 6 => continue, // hard clip, padding
            _ => bail!("bad CIGAR op {op}"),
        };
        cigar.push(op, len);
    }
    let packed = take(b, &mut at, l_seq.div_ceil(2))?;
    let seq: Vec<u8> = (0..l_seq).map(|i| SEQ_CODES[((packed[i / 2] >> (4 * (1 - i % 2))) & 0xf) as usize]).collect();
    let qual = take(b, &mut at, l_seq)?;
    let qual = if qual.first() == Some(&0xff) { Vec::new() } else { qual.to_vec() };
    let score = find_tag_i32(&b[at..], b"AS");
    Ok(BamRecord { name, flag, ref_id, pos, mapq, cigar, seq, qual, score })
}

fn find_tag_i32(mut t: &[u8], key: &[u8; 2]) -> Option<i32> {
    while t.len() >= 3 {
        let (k, ty) = ([t[0], t[1]], t[2]);
        t = &t[3..];
        let size = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => t.iter().position(|&c| c == 0)? + 1,
            b'B' => {
                let sub = *t.first()?;
                let n = u32::from_le_bytes(t.get(1..5)?.try_into().ok()?) as usize;
                let es = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                5 + n * es
            }
            _ => return None,
        };
        let v = t.get(..size)?;
        if &k == key {
            return Some(match ty {
                b'c' => v[0] as i8 as i32,
                b'C' => v[0] as i32,
                b's' => i16::from_le_bytes([v[0], v[1]]) as i32,
                b'S' => u16::from_le_bytes([v[0], v[1]]) as i32,
                b'i' | b'I' => i32::from_le_bytes(v.try_into().ok()?),
                _ => return None,
            });
        }
        t = &t[size..];
    }
    None
}

/// BGZF output: gzip members of at most 64 KiB each, then the standard empty EOF member.
pub struct Bgzf<W: std::io::Write> {
    out: W,
    buf: Vec<u8>,
    written: u64,
}

const BGZF_BLOCK: usize = 0xff00;
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

impl<W: std::io::Write> Bgzf<W> {
    pub fn new(out: W) -> Self {
        Bgzf { out, buf: Vec::with_capacity(BGZF_BLOCK), written: 0 }
    }

    fn flush_block(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let mut enc = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(6));
        enc.write_all(&self.buf)?;
        let data = enc.finish()?;
        let mut crc = flate2::Crc::new();
        crc.update(&self.buf);
        let bsize = (18 + data.len() + 8 - 1) as u16;
        let mut head = [0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0];
        head[16..18].copy_from_slice(&bsize.to_le_bytes());
        self.out.write_all(&head)?;
        self.out.write_all(&data)?;
        self.out.write_all(&crc.sum().to_le_bytes())?;
        self.out.write_all(&(self.buf.len() as u32).to_le_bytes())?;
        self.written += head.len() as u64 + data.len() as u64 + 8;
        self.buf.clear();
        Ok(())
    }

    pub fn finish(mut self) -> std::io::Result<W> {
        self.flush_block()?;
        self.out.write_all(&BGZF_EOF)?;
        self.written += BGZF_EOF.len() as u64;
        Ok(self.out)
    }
}

impl<W: std::io::Write> std::io::Write for Bgzf<W> {
    fn write(&mut self, mut data: &[u8]) -> std::io::Result<usize> {
        let n = data.len();
        while !data.is_empty() {
            let room = BGZF_BLOCK - self.buf.len();
            let k = room.min(data.len());
            self.buf.extend_from_slice(&data[..k]);
            data = &data[k..];
            if self.buf.len() == BGZF_BLOCK {
                self.flush_block()?;
            }
        }
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Write a BAM header with one reference.
pub fn write_bam_header(w: &mut impl std::io::Write, ref_name: &str, ref_len: usize) -> std::io::Result<()> {
    let text = format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{ref_name}\tLN:{ref_len}\n@PG\tID:edict\tPN:edict\n");
    w.write_all(b"BAM\x01")?;
    w.write_all(&(text.len() as i32).to_le_bytes())?;
    w.write_all(text.as_bytes())?;
    w.write_all(&1i32.to_le_bytes())?;
    let name = format!("{ref_name}\0");
    w.write_all(&(name.len() as i32).to_le_bytes())?;
    w.write_all(name.as_bytes())?;
    w.write_all(&(ref_len as i32).to_le_bytes())
}

fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as u16;
    }
    0
}

/// Write one read's records: unmapped if it has no hits, else its primary hit and
/// supplementary ones (all carrying the full sequence, soft-clipped).
pub fn write_bam_read(w: &mut impl std::io::Write, read: &Read, hits: &[Hit]) -> std::io::Result<()> {
    let paired = if read.mate > 0 { 0x1 | if read.mate == 1 { 0x40 } else { 0x80 } } else { 0 };
    if hits.is_empty() {
        return write_record(w, read, None, paired | 0x4);
    }
    for h in hits {
        let mut flag = paired;
        if h.reverse {
            flag |= 0x10;
        }
        if h.supplementary {
            flag |= 0x800;
        }
        write_record(w, read, Some(h), flag)?;
    }
    Ok(())
}

fn write_record(w: &mut impl std::io::Write, read: &Read, hit: Option<&Hit>, flag: u16) -> std::io::Result<()> {
    let rev = hit.is_some_and(|h| h.reverse);
    let seq = if rev { revcomp(&read.seq) } else { read.seq.clone() };
    let mut qual = read.qual.clone();
    if rev {
        qual.reverse();
    }
    let name = format!("{}\0", if read.name.is_empty() { "*" } else { &read.name });
    let cigar: Vec<u32> = hit
        .map(|h| {
            h.cigar
                .ops()
                .iter()
                .map(|&(op, n)| {
                    let code = match op {
                        Op::Match => 7,
                        Op::Mismatch => 8,
                        Op::Ins => 1,
                        Op::Del => 2,
                        Op::SoftClip => 4,
                    };
                    (n << 4) | code
                })
                .collect()
        })
        .unwrap_or_default();
    let (ref_id, pos, mapq) = hit.map_or((-1i32, -1i32, 255u8), |h| (0, h.ref_start as i32, h.mapq));
    let bin = hit.map_or(4680, |h| reg2bin(h.ref_start as i64, h.ref_end.max(h.ref_start + 1) as i64));
    let mut rec: Vec<u8> = Vec::with_capacity(64 + seq.len() * 2);
    rec.extend_from_slice(&ref_id.to_le_bytes());
    rec.extend_from_slice(&pos.to_le_bytes());
    rec.push(name.len().min(255) as u8);
    rec.push(mapq);
    rec.extend_from_slice(&bin.to_le_bytes());
    rec.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    rec.extend_from_slice(&flag.to_le_bytes());
    rec.extend_from_slice(&(seq.len() as i32).to_le_bytes());
    rec.extend_from_slice(&(-1i32).to_le_bytes());
    rec.extend_from_slice(&(-1i32).to_le_bytes());
    rec.extend_from_slice(&0i32.to_le_bytes());
    rec.extend_from_slice(&name.as_bytes()[..name.len().min(255)]);
    for c in cigar {
        rec.extend_from_slice(&c.to_le_bytes());
    }
    let code = |b: u8| SEQ_CODES.iter().position(|&c| c == b.to_ascii_uppercase()).unwrap_or(15) as u8;
    for pair in seq.chunks(2) {
        let hi = code(pair[0]);
        let lo = pair.get(1).map_or(0, |&b| code(b));
        rec.push((hi << 4) | lo);
    }
    if qual.len() == seq.len() {
        rec.extend_from_slice(&qual);
    } else {
        rec.extend(std::iter::repeat_n(0xffu8, seq.len()));
    }
    if let Some(h) = hit {
        rec.extend_from_slice(b"ASi");
        rec.extend_from_slice(&h.score.to_le_bytes());
    }
    w.write_all(&(rec.len() as i32).to_le_bytes())?;
    w.write_all(&rec)
}

/// Turn a BAM record written by `write_bam_read` back into a hit.
pub fn record_hit(r: &BamRecord) -> Option<Hit> {
    if r.flag & 0x4 != 0 || r.ref_id < 0 || r.pos < 0 {
        return None;
    }
    let ops = r.cigar.ops();
    let lead = ops.first().filter(|o| o.0 == Op::SoftClip).map_or(0, |o| o.1 as usize);
    let tail = ops.last().filter(|o| o.0 == Op::SoftClip && ops.len() > 1).map_or(0, |o| o.1 as usize);
    let qlen = r.cigar.query_len();
    Some(Hit {
        ref_start: r.pos as usize,
        ref_end: r.pos as usize + r.cigar.ref_len(),
        reverse: r.flag & 0x10 != 0,
        query_start: lead,
        query_end: qlen - tail,
        cigar: r.cigar.clone(),
        score: r.score.unwrap_or(0),
        mapq: r.mapq,
        supplementary: r.flag & 0x800 != 0,
    })
}

/// Read back reads and hits from a BAM written by `write_bam_read`.
pub fn read_aligned_bam(bytes: &[u8]) -> Result<Vec<(Read, Vec<Hit>)>> {
    let recs = bam(flate2::read::MultiGzDecoder::new(bytes), &|| false)?;
    let mut out: Vec<(Read, Vec<Hit>)> = Vec::new();
    for r in recs {
        let hit = record_hit(&r);
        if r.flag & 0x800 != 0 {
            if let (Some(last), Some(h)) = (out.last_mut(), hit) {
                last.1.push(h);
            }
            continue;
        }
        out.push((r.clone().into_read(), hit.into_iter().collect()));
    }
    Ok(out)
}

// ---- Platforms, pairs and depth -----------------------------------------------------------

/// Guess the platform from read names and lengths.
pub fn guess_platform(reads: &[Read]) -> Platform {
    let sample = &reads[..reads.len().min(2000)];
    if sample.is_empty() {
        return Platform::Illumina;
    }
    // ONT basecallers put runid=, ch= and start_time= in the comment; SRA drops them, but
    // keeps long, uneven lengths.
    let lens: Vec<usize> = sample.iter().map(|r| r.seq.len()).collect();
    let max = *lens.iter().max().unwrap();
    let mean = lens.iter().sum::<usize>() as f64 / lens.len() as f64;
    if max <= 400 && mean <= 320.0 {
        Platform::Illumina
    } else {
        Platform::Nanopore
    }
}

/// Like `guess_platform`, but also looks at the header text of the first record.
pub fn guess_platform_from_header(header: &str, reads: &[Read]) -> Platform {
    if header.contains("runid=") || header.contains("start_time=") || header.contains("flow_cell_id=") {
        return Platform::Nanopore;
    }
    guess_platform(reads)
}

/// The first FASTQ/FASTA header line of a file, for the platform guess.
pub fn first_header(path: &Path) -> String {
    open(path)
        .ok()
        .and_then(|mut r| {
            let mut l = String::new();
            r.read_line(&mut l).ok()?;
            Some(l)
        })
        .unwrap_or_default()
}

fn mate_stem(path: &Path) -> Option<(String, u8)> {
    let name = path.file_name()?.to_str()?;
    for (tag, mate) in [("_R1", 1), ("_R2", 2), ("_1.", 1), ("_2.", 2), (".R1.", 1), (".R2.", 2)] {
        if let Some(i) = name.rfind(tag) {
            let stem = format!("{}{}", &name[..i], &name[i + tag.len()..]);
            return Some((stem, mate));
        }
    }
    None
}

/// Group files for import: R1/R2 pairs become one group, `.ab1` traces one group
/// together, and every other file its own group.
pub fn group_files(paths: &[PathBuf]) -> Vec<Vec<PathBuf>> {
    let mut traces = Vec::new();
    let mut groups: Vec<Vec<PathBuf>> = Vec::new();
    let mut pending: Vec<(String, u8, PathBuf)> = Vec::new();
    for p in paths {
        if matches!(sniff_path(p), Ok(Some(Format::Abif))) {
            traces.push(p.clone());
            continue;
        }
        match mate_stem(p) {
            Some((stem, mate)) => {
                if let Some(i) = pending.iter().position(|(s, m, _)| *s == stem && *m != mate) {
                    let (_, m, other) = pending.remove(i);
                    groups.push(if m == 1 { vec![other, p.clone()] } else { vec![p.clone(), other] });
                } else {
                    pending.push((stem, mate, p.clone()));
                }
            }
            None => groups.push(vec![p.clone()]),
        }
    }
    groups.extend(pending.into_iter().map(|(_, _, p)| vec![p]));
    if !traces.is_empty() {
        groups.insert(0, traces);
    }
    groups
}

fn fnv(s: &[u8]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    // Finalise, so similar names spread over the whole range.
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^ (h >> 33)
}

/// The name two mates share.
pub fn pair_key(name: &str) -> &str {
    name.strip_suffix("/1").or_else(|| name.strip_suffix("/2")).unwrap_or(name)
}

/// Mean depth if every read aligned once.
pub fn expected_depth(reads: &[Read], ref_len: usize) -> f64 {
    reads.iter().map(|r| r.seq.len() as f64).sum::<f64>() / ref_len.max(1) as f64
}

/// Keep a deterministic random subset with about `target` mean depth over `ref_len`.
/// Mates are kept or dropped together.
pub fn subsample(reads: Vec<Read>, ref_len: usize, target: f64) -> Vec<Read> {
    let depth = expected_depth(&reads, ref_len);
    if depth <= target {
        return reads;
    }
    let keep = (target / depth).clamp(0.0, 1.0);
    let cut = (keep * u64::MAX as f64) as u64;
    reads.into_iter().filter(|r| fnv(pair_key(&r.name).as_bytes()) <= cut).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rd(name: &str, seq: &[u8]) -> Read {
        Read { name: name.into(), seq: seq.to_vec(), qual: vec![30; seq.len()], mate: 0 }
    }

    #[test]
    fn sniffs_formats() {
        assert_eq!(sniff(b"@r1\nACGT\n+\nIIII\n"), Some(Format::Fastq));
        assert_eq!(sniff(b">r1\nACGT\n"), Some(Format::Fasta));
        assert_eq!(sniff(b"@HD\tVN:1.6\n"), Some(Format::Sam));
        assert_eq!(sniff(b"r\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"), Some(Format::Sam));
        assert_eq!(sniff(b"hello"), None);
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
        assert_eq!(sniff(&gz.finish().unwrap()), Some(Format::Fastq));
        let mut b = Bgzf::new(Vec::new());
        write_bam_header(&mut b, "ref", 100).unwrap();
        assert_eq!(sniff(&b.finish().unwrap()), Some(Format::Bam));
    }

    #[test]
    fn parses_fastq_and_fasta() {
        let fq = b"@a/1 x\nacgt\n+\nIIII\n@b 2:N:0:1\nGG\n+b\n#I\n";
        let r = fastq(&fq[..], &|| false).unwrap();
        assert_eq!(r.len(), 2);
        assert_eq!(r[0], Read { name: "a/1".into(), seq: b"ACGT".to_vec(), qual: vec![40; 4], mate: 1 });
        assert_eq!(r[1].qual, vec![2, 40]);
        assert_eq!(r[1].mate, 2);
        assert!(fastq(&b"@a\nAC\n+\nI\n"[..], &|| false).is_err());
        let fa = fasta(&b">x desc\nAC\ngt\n>y\nN\n"[..]).unwrap();
        assert_eq!(fa[0].seq, b"ACGT");
        assert_eq!(fa[1].seq, b"N");
    }

    #[test]
    fn parses_sam() {
        let s = b"@HD\tVN:1.6\nr1\t16\tref\t1\t60\t4M\t*\t0\t0\tAACC\tABCD\nr1\t2048\tref\t1\t60\t4M\t*\t0\t0\tAACC\t*\n";
        let r = sam(&s[..], &|| false).unwrap();
        assert_eq!(r.len(), 1);
        assert_eq!(r[0].seq, b"GGTT");
        assert_eq!(r[0].qual, vec![35, 34, 33, 32]);
    }

    #[test]
    fn bam_round_trips() {
        let reads = vec![
            Read { name: "fwd".into(), seq: b"ACGTACGTAC".to_vec(), qual: (0..10).collect(), mate: 1 },
            Read { name: "rev".into(), seq: b"GGGCCCAAAT".to_vec(), qual: vec![], mate: 0 },
            rd("unmapped", b"NNNN"),
        ];
        let mut c1 = Cigar::default();
        c1.push(Op::SoftClip, 2);
        c1.push(Op::Match, 5);
        c1.push(Op::Ins, 1);
        c1.push(Op::Mismatch, 1);
        c1.push(Op::Del, 3);
        c1.push(Op::Match, 1);
        let h1 = Hit { ref_start: 100, ref_end: 110, reverse: false, query_start: 2, query_end: 10, cigar: c1, score: 9, mapq: 60, supplementary: false };
        let mut c2 = Cigar::default();
        c2.push(Op::Match, 10);
        let h2 = Hit { ref_start: 5, ref_end: 15, reverse: true, query_start: 0, query_end: 10, cigar: c2.clone(), score: 20, mapq: 30, supplementary: false };
        let h3 = Hit { supplementary: true, ref_start: 50, ref_end: 60, mapq: 3, ..h2.clone() };
        let mut out = Bgzf::new(Vec::new());
        write_bam_header(&mut out, "pUC19", 2686).unwrap();
        write_bam_read(&mut out, &reads[0], std::slice::from_ref(&h1)).unwrap();
        write_bam_read(&mut out, &reads[1], &[h2.clone(), h3.clone()]).unwrap();
        write_bam_read(&mut out, &reads[2], &[]).unwrap();
        let bytes = out.finish().unwrap();
        let (header, recs) = bam_with_header(flate2::read::MultiGzDecoder::new(&bytes[..]), &|| false).unwrap();
        assert_eq!(header.refs, vec![("pUC19".to_string(), 2686)]);
        assert_eq!(recs.len(), 4);
        let back = read_aligned_bam(&bytes).unwrap();
        assert_eq!(back.len(), 3);
        assert_eq!(back[0].0, reads[0]);
        assert_eq!(back[0].1, vec![h1]);
        assert_eq!(back[1].0, reads[1]);
        assert_eq!(back[1].1, vec![h2, h3]);
        assert!(back[2].1.is_empty());
        assert_eq!(back[2].0.seq, b"NNNN");
    }

    #[test]
    fn bgzf_splits_blocks() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let mut b = Bgzf::new(Vec::new());
        b.write_all(&data).unwrap();
        let bytes = b.finish().unwrap();
        let mut back = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
    }

    #[test]
    fn subsampling_hits_the_target_and_keeps_mates() {
        let mut reads = Vec::new();
        for i in 0..4000 {
            reads.push(Read { name: format!("r{i}/1"), seq: vec![b'A'; 100], qual: vec![], mate: 1 });
            reads.push(Read { name: format!("r{i}/2"), seq: vec![b'A'; 100], qual: vec![], mate: 2 });
        }
        // 800 kb over 1 kb: 800x. Ask for 200x.
        let kept = subsample(reads, 1000, 200.0);
        let d = expected_depth(&kept, 1000);
        assert!((d - 200.0).abs() < 20.0, "{d}");
        assert_eq!(kept.iter().filter(|r| r.mate == 1).count(), kept.iter().filter(|r| r.mate == 2).count());
    }

    #[test]
    fn guesses_platforms_and_pairs() {
        let short: Vec<Read> = (0..100).map(|i| rd(&format!("r{i}"), &[b'A'; 151])).collect();
        assert_eq!(guess_platform(&short), Platform::Illumina);
        let long: Vec<Read> = (0..100).map(|i| rd(&format!("r{i}"), &vec![b'A'; 300 + i * 50])).collect();
        assert_eq!(guess_platform(&long), Platform::Nanopore);
        let p = |s: &str| PathBuf::from(s);
        let g = group_files(&[p("/nope/x_R2.fq.gz"), p("/nope/y.fq"), p("/nope/x_R1.fq.gz")]);
        assert_eq!(g, vec![vec![p("/nope/y.fq")], vec![p("/nope/x_R1.fq.gz"), p("/nope/x_R2.fq.gz")]]);
    }
}
