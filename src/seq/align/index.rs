//! (k, w) minimizers over canonical k-mers, and an index of a reference's minimizers.
//! A k-mer and its reverse complement share one canonical code, so one index covers both
//! strands; each entry remembers which strand its canonical form came from.

/// One minimizer: the hash of the canonical k-mer, where the k-mer starts, and whether the
/// canonical form is the reverse complement of the sequence as written there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    pub hash: u64,
    pub pos: u32,
    pub rev: bool,
}

#[inline]
fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Thomas Wang's invertible 64-bit integer hash (as minimap2 uses), so different k-mers never
/// collide and runs of low codes (poly-A) don't all win the minimum.
#[inline]
fn hash64(key: u64, mask: u64) -> u64 {
    let mut k = (!key).wrapping_add(key << 21) & mask;
    k ^= k >> 24;
    k = (k.wrapping_add(k << 3).wrapping_add(k << 8)) & mask;
    k ^= k >> 14;
    k = (k.wrapping_add(k << 2).wrapping_add(k << 4)) & mask;
    k ^= k >> 28;
    k = k.wrapping_add(k << 31) & mask;
    k
}

/// The minimizers of `seq`: in every window of `w` consecutive k-mers, the one with the
/// smallest hash (leftmost on ties), each reported once. Non-ACGT bases break k-mers.
/// Palindromic k-mers (equal to their reverse complement) are skipped: their strand is
/// undefined. `k` is at most 31.
pub fn minimizers(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
    assert!((1..=31).contains(&k) && w >= 1);
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k as u64 - 1);
    let mut out: Vec<Minimizer> = Vec::with_capacity(seq.len() * 2 / (w + 1) + 4);
    // The k-mers of the current N-free run, as (hash, pos, rev); u64::MAX marks a palindrome.
    let mut run: Vec<Minimizer> = Vec::new();
    let (mut fwd, mut rev, mut l) = (0u64, 0u64, 0usize);
    let flush = |run: &mut Vec<Minimizer>, out: &mut Vec<Minimizer>| {
        if run.is_empty() {
            return;
        }
        let windows = run.len().saturating_sub(w) + 1;
        for s in 0..windows {
            let win = &run[s..(s + w).min(run.len())];
            let mut best = win[0];
            for m in &win[1..] {
                if m.hash < best.hash {
                    best = *m;
                }
            }
            if best.hash != u64::MAX && out.last().map_or(true, |p| p.pos != best.pos) {
                out.push(best);
            }
        }
        run.clear();
    };
    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = code(b) else {
            l = 0;
            flush(&mut run, &mut out);
            continue;
        };
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((3 - c) << shift);
        l += 1;
        if l >= k {
            let pos = (i + 1 - k) as u32;
            let m = if fwd < rev {
                Minimizer { hash: hash64(fwd, mask), pos, rev: false }
            } else if rev < fwd {
                Minimizer { hash: hash64(rev, mask), pos, rev: true }
            } else {
                Minimizer { hash: u64::MAX, pos, rev: false }
            };
            run.push(m);
        }
    }
    flush(&mut run, &mut out);
    out
}

/// A reference's minimizers sorted by hash, with repetitive ones removed.
pub struct Index {
    entries: Vec<Minimizer>,
}

impl Index {
    /// Index `seq`. For a circular sequence, k-mers that run across the origin are included
    /// too (positions stay below `seq.len()`). Minimizers seen more than `max_occ` times
    /// are dropped.
    pub fn new(seq: &[u8], circular: bool, k: usize, w: usize, max_occ: usize) -> Index {
        let mut mins = if circular && seq.len() > k + w {
            let mut text = seq.to_vec();
            text.extend_from_slice(&seq[..k + w - 1]);
            let mut m = minimizers(&text, k, w);
            m.retain(|m| (m.pos as usize) < seq.len());
            m.sort_by_key(|m| m.pos);
            m.dedup_by_key(|m| m.pos);
            m
        } else {
            minimizers(seq, k, w)
        };
        mins.sort_by_key(|m| (m.hash, m.pos));
        let mut entries = Vec::with_capacity(mins.len());
        let mut i = 0;
        while i < mins.len() {
            let mut j = i + 1;
            while j < mins.len() && mins[j].hash == mins[i].hash {
                j += 1;
            }
            if j - i <= max_occ {
                entries.extend_from_slice(&mins[i..j]);
            }
            i = j;
        }
        Index { entries }
    }

    /// The reference occurrences of minimizer `hash`.
    pub fn get(&self, hash: u64) -> &[Minimizer] {
        let a = self.entries.partition_point(|m| m.hash < hash);
        let b = a + self.entries[a..].partition_point(|m| m.hash == hash);
        &self.entries[a..b]
    }

    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.entries.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            })
            .collect()
    }

    fn sample() -> Vec<u8> {
        let mut x = 88172645463325252u64;
        (0..2000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    #[test]
    fn minimizers_are_strand_symmetric() {
        let s = sample();
        let (k, w) = (15, 10);
        let f = minimizers(&s, k, w);
        let r = minimizers(&revcomp(&s), k, w);
        // Every forward minimizer appears on the reverse strand at the mirrored position
        // with the opposite orientation (ties aside, which random sequence rarely has).
        let n = s.len() as u32;
        let mirrored: std::collections::HashSet<_> =
            r.iter().map(|m| (m.hash, n - k as u32 - m.pos, !m.rev)).collect();
        let shared = f.iter().filter(|m| mirrored.contains(&(m.hash, m.pos, m.rev))).count();
        assert!(shared * 100 >= f.len() * 98, "{shared} of {}", f.len());
        // Density close to 2/(w+1).
        let density = f.len() as f64 / s.len() as f64;
        assert!((density - 2.0 / 11.0).abs() < 0.04, "{density}");
    }

    #[test]
    fn n_breaks_kmers() {
        let mut s = sample();
        s[1000] = b'N';
        for m in minimizers(&s, 21, 11) {
            assert!(!(m.pos as usize <= 1000 && 1000 < m.pos as usize + 21));
        }
    }

    #[test]
    fn index_finds_and_drops_repeats() {
        let s = sample();
        let idx = Index::new(&s, false, 15, 10, 100);
        for m in minimizers(&s[500..700], 15, 10) {
            let hits = idx.get(m.hash);
            assert!(hits.iter().any(|h| h.pos == m.pos + 500 && h.rev == m.rev) || hits.is_empty());
        }
        let rep: Vec<u8> = s[..50].iter().cycle().take(50 * 200).copied().collect();
        let idx = Index::new(&rep, false, 15, 10, 100);
        assert_eq!(idx.len(), 0);
    }

    #[test]
    fn circular_index_covers_the_origin() {
        let s = sample();
        let lin = Index::new(&s, false, 15, 10, 100);
        let circ = Index::new(&s, true, 15, 10, 100);
        assert!(circ.len() > lin.len());
        let across = [&s[s.len() - 30..], &s[..30]].concat();
        let found = minimizers(&across, 15, 10).iter().filter(|m| !circ.get(m.hash).is_empty()).count();
        assert!(found >= 3);
    }
}
