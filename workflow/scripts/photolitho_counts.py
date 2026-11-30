# pylint: disable=undefined-variable
"""
photolitho_counts.py

One pass over a sample BAM that accumulates per-oligo, per-reference-position
error counts for the oligos of a photolithography design (see
photolitho_design.py). The resulting count matrices are the input for every
spatial / cycle analysis, so the BAM never has to be re-read.

counts.npz
  cov[o, p]       reads covering reference base p (deletions count as covered)
  mism[o, p]      substitutions at p
  dele[o, p]      deletions of p
  ins[o, g, b]    inserted bases b (A,C,G,T) in gap g, i.e. just before
                  reference base g (g = 0..L)
  n_reads[o], n_perfect[o], n_full[o]
                  primary reads, reads with NM == 0 spanning >= full_frac of
                  the reference, reads spanning >= full_frac of the reference

Only primary alignments with MAPQ >= min_mapq are used. The aligner is run
with --eqx; plain M operations are resolved against the reference sequence.
"""

import sys

import numpy as np
import pysam

sys.stderr = open(snakemake.log[0], "w")

BAM_CMATCH, BAM_CINS, BAM_CDEL, BAM_CREF_SKIP = 0, 1, 2, 3
BAM_CSOFT, BAM_CHARD, BAM_CPAD, BAM_CEQUAL, BAM_CDIFF = 4, 5, 6, 7, 8
CODE = np.full(256, -1, dtype=np.int8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i

min_mapq = int(snakemake.params.min_mapq)
full_frac = float(snakemake.params.full_frac)

design = np.load(snakemake.input.cycles, allow_pickle=False)
ref_id = design["ref_id"]
L = design["cycle_of"].shape[1]
n_ol = len(ref_id)
oid = {r: i for i, r in enumerate(ref_id)}

cov = np.zeros((n_ol, L), dtype=np.int32)
mism = np.zeros((n_ol, L), dtype=np.int32)
dele = np.zeros((n_ol, L), dtype=np.int32)
ins = np.zeros((n_ol, L + 1, 4), dtype=np.int32)
n_reads = np.zeros(n_ol, dtype=np.int32)
n_perfect = np.zeros(n_ol, dtype=np.int32)
n_full = np.zeros(n_ol, dtype=np.int32)

bam = pysam.AlignmentFile(snakemake.input.bam, "rb", threads=snakemake.threads)
tid2o = np.array([oid.get(name, -1) for name in bam.references], dtype=np.int64)

fa = pysam.FastaFile(snakemake.input.ref)
olen = np.array([fa.get_reference_length(str(r)) for r in ref_id])
refseq = {}  # lazily loaded, only needed for non-eqx M operations

n_total = n_used = n_unknown = 0
for read in bam.fetch(until_eof=True):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    n_total += 1
    if read.mapping_quality < min_mapq:
        continue
    o = tid2o[read.reference_id]
    if o < 0:
        n_unknown += 1
        continue
    n_used += 1
    rs, re_ = read.reference_start, read.reference_end
    if re_ > olen[o]:
        re_ = olen[o]
    cov[o, rs:re_] += 1
    n_reads[o] += 1
    span_ok = (re_ - rs) >= full_frac * olen[o]
    if span_ok:
        n_full[o] += 1
        if read.has_tag("NM") and read.get_tag("NM") == 0:
            n_perfect[o] += 1

    qseq = None
    r, q = rs, 0
    for op, ln in read.cigartuples:
        if op == BAM_CEQUAL:
            r += ln
            q += ln
        elif op == BAM_CDIFF:
            mism[o, r: r + ln] += 1
            r += ln
            q += ln
        elif op == BAM_CMATCH:
            if qseq is None:
                qseq = read.query_sequence.encode()
            name = read.reference_name
            if name not in refseq:
                refseq[name] = fa.fetch(name).upper().encode()
            a = np.frombuffer(qseq[q: q + ln], np.uint8)
            b = np.frombuffer(refseq[name][r: r + ln], np.uint8)
            n = min(len(a), len(b))
            mism[o, r: r + n] += (a[:n] != b[:n])
            r += ln
            q += ln
        elif op == BAM_CDEL:
            dele[o, r: r + ln] += 1
            r += ln
        elif op == BAM_CINS:
            if qseq is None:
                qseq = read.query_sequence.encode()
            if r < L + 1:
                codes = CODE[np.frombuffer(qseq[q: q + ln], np.uint8)]
                codes = codes[codes >= 0]
                if codes.size:
                    np.add.at(ins[o, r], codes, 1)
            q += ln
        elif op == BAM_CSOFT:
            q += ln
        elif op == BAM_CREF_SKIP:
            r += ln
bam.close()
fa.close()

print(
    f"primary reads: {n_total}; used (MAPQ>={min_mapq}, in design): {n_used}; "
    f"reference not in design: {n_unknown}",
    file=sys.stderr,
)

np.savez_compressed(
    snakemake.output.counts,
    cov=cov,
    mism=mism,
    dele=dele,
    ins=ins,
    n_reads=n_reads,
    n_perfect=n_perfect,
    n_full=n_full,
    ref_id=ref_id,
    n_primary=np.int64(n_total),
    n_used=np.int64(n_used),
)
