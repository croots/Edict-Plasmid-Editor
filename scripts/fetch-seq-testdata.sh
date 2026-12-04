#!/usr/bin/env bash
# Download the public sequencing runs used to develop and test the Sequencing pane into
# samples/sequencing/ (git-ignored). Large runs are cut to their first N reads as they
# stream, so nothing big lands on disk. Every run here was checked against the repo's
# own references (samples/lambda_phage.gb, samples/pUC19.gb); docs/sequencing-plan.md
# lists the variants each one should give.
#
# Usage: scripts/fetch-seq-testdata.sh [out-dir]
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
out="${1:-$root/samples/sequencing}"
mkdir -p "$out"/{illumina,nanopore,sanger}
ena=https://ftp.sra.ebi.ac.uk/vol1/fastq

# get URL DEST [READS]: download, keeping only the first READS reads if given.
get() {
    local url=$1 dest=$2 reads=${3:-}
    [ -s "$dest" ] && { echo "have $dest"; return; }
    echo "fetch $dest"
    if [ -n "$reads" ]; then
        # head closes the pipe early on purpose; don't let pipefail treat that as an error.
        { curl -sSL -m 600 "$url" || true; } | { gunzip -c 2>/dev/null || true; } | head -n $((reads * 4)) | gzip > "$dest.part"
    else
        curl -sSL -m 600 -o "$dest.part" "$url"
    fi
    mv "$dest.part" "$dest"
}

# Illumina MiSeq, 151 bp, a mix of pUC19 + lambda + T4 (TAPS control, no deamination).
# lambda 100% at ~84x, pUC19 100% at ~160x. GSM7061151.
get "$ena/SRR236/053/SRR23602553/SRR23602553.fastq.gz" "$out/illumina/SRR23602553_pUC19_lambda_T4.fastq.gz"

# Illumina HiSeq 4000 paired, lambda from an evolution experiment ("Leap frog dynamics"):
# ~28 real point mutations, many in the J (host-range) gene, and a ~6 kb deletion.
get "$ena/SRR173/025/SRR17327625/SRR17327625_1.fastq.gz" "$out/illumina/SRR17327625_lambda_evolved_R1.fastq.gz"
get "$ena/SRR173/025/SRR17327625/SRR17327625_2.fastq.gz" "$out/illumina/SRR17327625_lambda_evolved_R2.fastq.gz"

# Nanopore MinION, whole lambda gDNA, first 2,000 reads: 100% at ~260x.
get "$ena/SRR785/009/SRR7853499/SRR7853499_1.fastq.gz" "$out/nanopore/SRR7853499_lambda_2k.fastq.gz" 2000

# Nanopore MinION, ONT's DNA control strand (a 3.6 kb lambda fragment, 45.0-48.5 kb), ~330x.
get "$ena/SRR375/053/SRR37543653/SRR37543653_1.fastq.gz" "$out/nanopore/SRR37543653_lambda_DCS.fastq.gz"

# Nanopore whole-plasmid sequencing (Plasmidsaurus) of an E. coli plasmid, PRJNA1373182.
# No reference is published with it; useful for reads that start anywhere on a circle.
get "$ena/SRR362/086/SRR36294886/SRR36294886_1.fastq.gz" "$out/nanopore/SRR36294886_plasmidsaurus.fastq.gz"

# Sanger (ABI 3730). Indigo and Sage are GPL-3.0 (gear-genomics); each comes with its reference.
gh=https://raw.githubusercontent.com
get "$gh/gear-genomics/indigo/main/server/sample.abi" "$out/sanger/indigo_het_indel.ab1"
get "$gh/gear-genomics/indigo/main/server/sample.fa" "$out/sanger/indigo_het_indel.ref.fa"
get "$gh/gear-genomics/sage/main/server/sample.abi" "$out/sanger/sage.ab1"
get "$gh/gear-genomics/sage/main/server/sample.fa" "$out/sanger/sage.ref.fa"
# sangerseqR (GPL-2) heterozygous trace; Biopython (BSD-3) 3730 trace. No references.
get "$gh/jonathonthill/sangerseqR/master/inst/extdata/heterozygous.ab1" "$out/sanger/sangerseqR_heterozygous.ab1"
get "$gh/biopython/biopython/master/Tests/Abi/3730.ab1" "$out/sanger/biopython_3730.ab1"

echo "done: $out"
