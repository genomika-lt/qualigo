# pylint: disable=undefined-variable

import sys
import pysam
import numpy as np
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")


def truncation_stats(
    bam, ref, samples, lfrac_threshold, hist_bins, out_metrics, out_hist, threads,
):

    pysam.index(bam)

    fa = pysam.FastaFile(ref)
    ref_len = {r: fa.get_reference_length(r) for r in fa.references}
    fa.close()

    lfracs = []

    inp = pysam.AlignmentFile(bam, "rb", threads=threads)
    for read in inp.fetch():
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rn = read.reference_name
        rlen = ref_len.get(rn)
        if not rlen:
            continue
        width = read.reference_end - read.reference_start
        lfracs.append(width / rlen)
    inp.close()

    a = np.asarray(lfracs, dtype=float)
    n = int(a.size)

    pct_trunc = float((a < lfrac_threshold).mean() * 100) if n else float("nan")

    pd.DataFrame(
        [{
            "sample": samples,
            "n_reads": n,
            "pct_truncated": round(pct_trunc, 2),
            "median_lfrac": round(float(np.median(a)), 3) if n else float("nan"),
            "mean_lfrac": round(float(np.mean(a)), 3) if n else float("nan"),
        }]
    ).to_csv(out_metrics, index=False)

    # length-fraction distribution (0 .. 1.0; lfrac = ref_width/ref_len <= 1)
    bins = np.linspace(0, 1.0, int(hist_bins) + 1)
    hist, _ = np.histogram(a, bins=bins)
    centers = ((bins[:-1] + bins[1:]) / 2).round(3)
    pd.DataFrame([hist], index=[samples], columns=centers).to_csv(
        out_hist, header=True
    )


truncation_stats(
    bam=snakemake.input.bam,
    ref=snakemake.input.ref,
    samples=snakemake.params.samples,
    lfrac_threshold=float(snakemake.params.lfrac_threshold),
    hist_bins=int(snakemake.params.hist_bins),
    out_metrics=snakemake.output.metrics,
    out_hist=snakemake.output.hist,
    threads=snakemake.threads,
)
