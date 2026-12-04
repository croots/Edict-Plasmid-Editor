//! Run-length alignment operations, SAM-style: `=`/`X` consume both sequences, `I` and
//! `S` consume the read, `D` consumes the reference.

use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Op {
    Match,
    Mismatch,
    Ins,
    Del,
    SoftClip,
}

impl Op {
    pub fn char(self) -> char {
        match self {
            Op::Match => '=',
            Op::Mismatch => 'X',
            Op::Ins => 'I',
            Op::Del => 'D',
            Op::SoftClip => 'S',
        }
    }
    pub fn consumes_query(self) -> bool {
        !matches!(self, Op::Del)
    }
    pub fn consumes_ref(self) -> bool {
        matches!(self, Op::Match | Op::Mismatch | Op::Del)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cigar(Vec<(Op, u32)>);

impl Cigar {
    pub fn from_ops(ops: impl IntoIterator<Item = Op>) -> Cigar {
        let mut c = Cigar::default();
        for op in ops {
            c.push(op, 1);
        }
        c
    }

    pub fn push(&mut self, op: Op, n: u32) {
        if n == 0 {
            return;
        }
        match self.0.last_mut() {
            Some((o, m)) if *o == op => *m += n,
            _ => self.0.push((op, n)),
        }
    }

    pub fn append(&mut self, other: &Cigar) {
        for &(op, n) in &other.0 {
            self.push(op, n);
        }
    }

    pub fn reversed(&self) -> Cigar {
        Cigar(self.0.iter().rev().copied().collect())
    }

    pub fn ops(&self) -> &[(Op, u32)] {
        &self.0
    }

    pub fn query_len(&self) -> usize {
        self.0.iter().filter(|(o, _)| o.consumes_query()).map(|&(_, n)| n as usize).sum()
    }

    pub fn ref_len(&self) -> usize {
        self.0.iter().filter(|(o, _)| o.consumes_ref()).map(|&(_, n)| n as usize).sum()
    }

    /// Edit distance over the aligned part: mismatches plus inserted and deleted bases.
    #[cfg(test)]
    pub fn edits(&self) -> usize {
        self.0
            .iter()
            .filter(|(o, _)| matches!(o, Op::Mismatch | Op::Ins | Op::Del))
            .map(|&(_, n)| n as usize)
            .sum()
    }
}

impl fmt::Display for Cigar {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for &(op, n) in &self.0 {
            write!(f, "{}{}", n, op.char())?;
        }
        Ok(())
    }
}
