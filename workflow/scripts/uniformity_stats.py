import sys
import pysam
import numpy as np
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")


def gini(arr):
    """Gini coefficient of a 1-D array of non-negative values."""
    arr = np.sort(np.asarray(arr, dtype=float))
    n = arr.size
    if n == 0:
        return float("nan")
    total = arr.sum()
    if total == 0:
        return 0.0
    idx = np.arange(1, n + 1)
    return float((2.0 * np.sum(idx * arr)) / (n * total) - (n + 1.0) / n)


def lorenz_points(arr, npts=101):
    """Lorenz curve interpolated onto a fixed grid of `npts` points (x in 0..1)."""
    arr = np.sort(np.asarray(arr, dtype=float))
    n = arr.size
    grid = np.linspace(0, 1, npts)
    if n == 0 or arr.sum() == 0:
        return grid, grid
    cum_ref = np.insert(np.arange(1, n + 1) / n, 0, 0)
    cum_val = np.insert(np.cumsum(arr) / arr.sum(), 0, 0)
    return grid, np.interp(grid, cum_ref, cum_val)


def uniformity_stats(
    bam, ref, samples, min_width_frac, max_nm,
    out_representation, out_metrics, out_lorenz, threads,
):

    pysam.index(bam)

    fa = pysam.FastaFile(ref)
    ref_len = {r: fa.get_reference_length(r) for r in fa.references}
    fa.close()

    # count high-confidence primary alignments per reference (zero-filled)
    counts = {r: 0 for r in ref_len}

    inp = pysam.AlignmentFile(bam, "rb", threads=threads)
    for read in inp.fetch():
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rn = read.reference_name
        if rn not in counts:
            continue
        width = read.reference_end - read.reference_start
        nm = read.get_tag("NM") if read.has_tag("NM") else 0
        rlen = ref_len[rn]
        if rlen and width >= min_width_frac * rlen and nm <= max_nm:
            counts[rn] += 1
    inp.close()

    s = pd.Series(counts, name="n_mapped").sort_index()
    s.index.name = "ref_id"

    # per-reference table (supplementary output)
    s.reset_index().assign(sample=samples).to_csv(out_representation, index=False)

    vals = s.values.astype(float)
    n_refs = int(vals.size)
    n_mapped = int(vals.sum())
    covered = int((vals > 0).sum())
    mean = float(np.mean(vals)) if n_refs else float("nan")
    cv = float(np.std(vals) / mean) if mean > 0 else float("nan")
    g = gini(vals)

    pd.DataFrame(
        [{
            "sample": samples,
            "n_refs": n_refs,
            "n_mapped": n_mapped,
            "gini": round(g, 4),
            "uniformity": round(1.0 - g, 4) if not np.isnan(g) else float("nan"),
            "cv": round(cv, 4) if not np.isnan(cv) else float("nan"),
            "pct_refs_covered": round(covered / n_refs * 100, 2) if n_refs else float("nan"),
        }]
    ).to_csv(out_metrics, index=False)

    # Lorenz curve on a fixed 0..100 grid (x = cumulative % of references)
    grid, curve = lorenz_points(vals, npts=101)
    cols = (grid * 100).round(0).astype(int)
    pd.DataFrame([curve * 100], index=[samples], columns=cols).to_csv(
        out_lorenz, header=True
    )


uniformity_stats(
    bam=snakemake.input.bam,
    ref=snakemake.input.ref,
    samples=snakemake.params.samples,
    min_width_frac=float(snakemake.params.min_width_frac),
    max_nm=int(snakemake.params.max_nm),
    out_representation=snakemake.output.representation,
    out_metrics=snakemake.output.metrics,
    out_lorenz=snakemake.output.lorenz,
    threads=snakemake.threads,
)
