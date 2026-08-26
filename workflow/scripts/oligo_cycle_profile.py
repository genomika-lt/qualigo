# pylint: disable=undefined-variable
"""
oligo_cycle_profile.py

Aggregate a per-position profile across ALL references in an oligo-pool BAM and
map it onto synthesis cycles.

For each reference position 1..L we accumulate:
  depth              aligned depth (deletions counted as covered)
  aln_start          # alignments whose aligned block STARTS here
  aln_end            # alignments whose aligned block ENDS here
  mismatch_rate      X / (=+X)          per aligned base
  del_rate           D / (=+X+D)        per covered base
  ins_rate           I events / covered
  yield_apparent     depth[p] / depth[p+1]  (stepwise survival, 3'->5')

The designed oligo length L is inferred from the reference FASTA (modal length);
references of a different length are skipped from the meta-profile.

Outputs are written as MultiQC custom-content CSVs (one row per sample, columns
are synthesis cycles), plus a full per-position TSV for downstream use.
"""

import sys
from collections import Counter

import numpy as np
import pandas as pd
import pysam

# logging
sys.stderr = open(snakemake.log[0], "w")

# CIGAR opcodes
BAM_CMATCH, BAM_CINS, BAM_CDEL, BAM_CREF_SKIP = 0, 1, 2, 3
BAM_CSOFT_CLIP, BAM_CHARD_CLIP, BAM_CPAD = 4, 5, 6
BAM_CEQUAL, BAM_CDIFF = 7, 8


def infer_oligo_length(ref_len):
    """Modal reference length across the pool."""
    if not ref_len:
        raise ValueError("reference FASTA has no sequences")
    return Counter(ref_len.values()).most_common(1)[0][0]


def wanted(read, min_mapq, include_secondary, exclude_supplementary):
    if read.is_unmapped or read.is_qcfail or read.is_duplicate:
        return False
    if read.is_secondary and not include_secondary:
        return False
    if read.is_supplementary and exclude_supplementary:
        return False
    if read.mapping_quality < min_mapq:
        return False
    return True


def walk(read, L, min_aln, arr):
    """Add one alignment into the supplied 0-based accumulator arrays."""
    d, s, e, m, x, dl, ins, c5 = arr
    cig = read.cigartuples
    if cig is None:
        return False, False
    if (read.reference_length or 0) < min_aln:
        return False, False

    s[read.reference_start] += 1
    e[min(read.reference_end - 1, L - 1)] += 1

    lead = cig[0][1] if cig[0][0] in (BAM_CSOFT_CLIP, BAM_CHARD_CLIP) else 0
    c5[read.reference_start] += lead

    ref = read.reference_start
    has_eqx = False
    for op, ln in cig:
        if op in (BAM_CSOFT_CLIP, BAM_CHARD_CLIP, BAM_CPAD):
            continue
        if op == BAM_CINS:
            if 0 <= ref < L:
                ins[ref] += 1
            continue
        lo, hi = ref, min(ref + ln, L)
        if op in (BAM_CEQUAL, BAM_CDIFF, BAM_CMATCH):
            d[lo:hi] += 1
            if op == BAM_CDIFF:
                x[lo:hi] += 1
                has_eqx = True
            elif op == BAM_CEQUAL:
                m[lo:hi] += 1
                has_eqx = True
            else:
                m[lo:hi] += 1  # plain M treated as match; use --eqx for real rates
        elif op == BAM_CDEL:
            d[lo:hi] += 1
            dl[lo:hi] += 1
        ref += ln
    return True, has_eqx


def robust_outliers(vec, direction):
    """Indices flagged by a robust (MAD) z-score."""
    v = np.asarray(vec, dtype=float)
    ok = np.isfinite(v)
    if ok.sum() < 10:
        return np.array([], dtype=int)
    med = np.median(v[ok])
    mad = np.median(np.abs(v[ok] - med)) or 1e-12
    z = 0.6745 * (v - med) / mad
    thr = (z < -3.5) if direction == "low" else (z > 3.5)
    return np.where(ok & thr)[0]


def _cycle_frame(sample, cycle, values):
    """One-row MultiQC linegraph frame: index=sample, columns=cycle."""
    order = np.argsort(cycle)
    return pd.DataFrame(
        [np.asarray(values, dtype=float)[order]],
        index=[sample],
        columns=cycle[order],
    )


def oligo_cycle_profile(
    bam,
    ref,
    sample,
    synthesis,
    min_aln,
    min_mapq,
    per_ref_normalise,
    min_reads_per_ref,
    include_secondary,
    exclude_supplementary,
    outputs,
    threads,
):
    pysam.index(bam)

    fa = pysam.FastaFile(ref)
    ref_len = {r: fa.get_reference_length(r) for r in fa.references}
    fa.close()

    L = infer_oligo_length(ref_len)
    keep = [r for r, l in ref_len.items() if l == L]
    skipped = len(ref_len) - len(keep)
    sys.stderr.write(
        f"[info] inferred oligo length L={L}; {len(keep)} references kept, "
        f"{skipped} skipped for other lengths\n"
    )

    # accumulators, 0-based
    depth = np.zeros(L, dtype=np.float64)
    aln_start = np.zeros(L, dtype=np.float64)
    aln_end = np.zeros(L, dtype=np.float64)
    n_match = np.zeros(L, dtype=np.float64)
    n_mism = np.zeros(L, dtype=np.float64)
    n_del = np.zeros(L, dtype=np.float64)
    n_ins = np.zeros(L, dtype=np.float64)
    clip5_sum = np.zeros(L, dtype=np.float64)

    total_aln = 0
    total_refs_used = 0
    saw_eqx = False

    inp = pysam.AlignmentFile(bam, "rb", threads=threads)
    for rn in keep:
        d = np.zeros(L); s = np.zeros(L); e = np.zeros(L)
        m = np.zeros(L); x = np.zeros(L); dl = np.zeros(L)
        ins = np.zeros(L); c5 = np.zeros(L)
        arr = (d, s, e, m, x, dl, ins, c5)
        n = 0
        for read in inp.fetch(rn):
            if not wanted(read, min_mapq, include_secondary, exclude_supplementary):
                continue
            ok, eqx = walk(read, L, min_aln, arr)
            if ok:
                n += 1
                saw_eqx = saw_eqx or eqx
        if n < min_reads_per_ref:
            continue
        total_aln += n
        total_refs_used += 1

        scale = 1.0
        if per_ref_normalise:
            mx = d.max()
            scale = 1.0 / mx if mx > 0 else 0.0
        depth += d * scale
        aln_start += s * scale
        aln_end += e * scale
        clip5_sum += c5 * scale
        # error counts stay unnormalised: they are ratios, not abundances
        n_match += m
        n_mism += x
        n_del += dl
        n_ins += ins
    inp.close()

    sys.stderr.write(
        f"[info] counted {total_aln} alignments over {total_refs_used} references\n"
    )
    if not saw_eqx:
        sys.stderr.write(
            "[warn] CIGARs use M, not =/X - mismatch_rate will read as 0. "
            "Realign with minimap2 --eqx.\n"
        )

    pos = np.arange(1, L + 1)
    cycle = (L - pos + 1) if synthesis == "3to5" else pos

    aligned = n_match + n_mism
    covered = aligned + n_del
    with np.errstate(divide="ignore", invalid="ignore"):
        mism_rate = np.where(aligned > 0, n_mism / aligned, np.nan)
        del_rate = np.where(covered > 0, n_del / covered, np.nan)
        ins_rate = np.where(covered > 0, n_ins / covered, np.nan)
        yield_app = np.full(L, np.nan)
        if synthesis == "3to5":
            yield_app[:-1] = np.where(depth[1:] > 0, depth[:-1] / depth[1:], np.nan)
        else:
            yield_app[1:] = np.where(depth[:-1] > 0, depth[1:] / depth[:-1], np.nan)

    # ---- full per-position table (supplementary) ----
    pd.DataFrame(
        {
            "pos": pos,
            "cycle": cycle,
            "depth": depth.round(4),
            "aln_start": aln_start.round(4),
            "aln_end": aln_end.round(4),
            "match": n_match.astype(np.int64),
            "mismatch": n_mism.astype(np.int64),
            "del": n_del.astype(np.int64),
            "ins": n_ins.astype(np.int64),
            "mismatch_rate": mism_rate.round(5),
            "del_rate": del_rate.round(5),
            "ins_rate": ins_rate.round(5),
            "yield_apparent": yield_app.round(4),
        }
    ).to_csv(outputs["positions"], sep="\t", index=False)

    # ---- MultiQC linegraphs (index=sample, columns=cycle) ----
    _cycle_frame(sample, cycle, depth).round(4).to_csv(outputs["depth"])
    _cycle_frame(sample, cycle, yield_app).round(4).to_csv(outputs["survival"])
    _cycle_frame(sample, cycle, mism_rate).round(5).to_csv(outputs["mismatch"])
    _cycle_frame(sample, cycle, del_rate).round(5).to_csv(outputs["deletion"])
    _cycle_frame(sample, cycle, ins_rate).round(5).to_csv(outputs["insertion"])
    _cycle_frame(sample, cycle, aln_start).round(4).to_csv(outputs["termini"])

    # ---- outlier flagging (reported in log + summary table) ----
    trunc_hits = robust_outliers(yield_app, "low")
    del_hits = robust_outliers(del_rate, "high")
    term_vec = aln_start if synthesis == "3to5" else aln_end
    term_hits = robust_outliers(term_vec, "high")
    for label, hits in (
        ("stepwise survival (truncation)", trunc_hits),
        ("deletion rate (n-1 products)", del_hits),
        ("alignment 5'-termini pile-up", term_hits),
    ):
        if hits.size:
            sys.stderr.write(f"[flag] {label}: cycles {sorted(cycle[hits].tolist())}\n")

    fin_yield = yield_app[np.isfinite(yield_app)]
    pd.DataFrame(
        [
            {
                "sample": sample,
                "oligo_len": int(L),
                "n_refs_used": int(total_refs_used),
                "n_alignments": int(total_aln),
                "median_yield": round(float(np.median(fin_yield)), 4)
                if fin_yield.size
                else float("nan"),
                "mean_mismatch_rate": round(float(np.nanmean(mism_rate)), 5),
                "mean_del_rate": round(float(np.nanmean(del_rate)), 5),
                "mean_ins_rate": round(float(np.nanmean(ins_rate)), 5),
                "n_truncation_flags": int(trunc_hits.size),
                "n_deletion_flags": int(del_hits.size),
                "n_termini_flags": int(term_hits.size),
            }
        ]
    ).to_csv(outputs["metrics"], index=False)


oligo_cycle_profile(
    bam=snakemake.input.bam,
    ref=snakemake.input.ref,
    sample=snakemake.params.samples,
    synthesis=snakemake.params.synthesis,
    min_aln=int(snakemake.params.min_aln),
    min_mapq=int(snakemake.params.min_mapq),
    per_ref_normalise=bool(snakemake.params.per_ref_normalise),
    min_reads_per_ref=int(snakemake.params.min_reads_per_ref),
    include_secondary=bool(snakemake.params.include_secondary),
    exclude_supplementary=bool(snakemake.params.exclude_supplementary),
    outputs={
        "metrics": snakemake.output.metrics,
        "depth": snakemake.output.depth,
        "survival": snakemake.output.survival,
        "mismatch": snakemake.output.mismatch,
        "deletion": snakemake.output.deletion,
        "insertion": snakemake.output.insertion,
        "termini": snakemake.output.termini,
        "positions": snakemake.output.positions,
    },
    threads=snakemake.threads,
)
