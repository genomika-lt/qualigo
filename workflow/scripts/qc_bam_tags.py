# pylint: disable=undefined-variable

import sys
import pysam
import numpy as np
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")


def qc_bam_tags(bam, samples, qscore_pass, out_metrics, out_hist):

    qs = []
    st = []

    # check_sq=False: the BAM from dorado is unmapped (no @SQ header)
    with pysam.AlignmentFile(bam, "rb", check_sq=False) as bamfile:
        for read in bamfile:
            if read.has_tag("qs"):
                qs.append(float(read.get_tag("qs")))
            if read.has_tag("st"):
                st.append(read.get_tag("st"))

    qs = np.asarray(qs, dtype=float)
    n_reads = int(qs.size)

    mean_qs = float(np.mean(qs)) if n_reads else float("nan")
    median_qs = float(np.median(qs)) if n_reads else float("nan")
    pct_pass = float((qs >= qscore_pass).mean() * 100) if n_reads else float("nan")

    # run duration (minutes) from start-time tags, if present
    duration_min = float("nan")
    if st:
        ts = pd.to_datetime(pd.Series(st), errors="coerce").dropna()
        if not ts.empty:
            duration_min = (ts.max() - ts.min()).total_seconds() / 60.0

    metrics = pd.DataFrame(
        [{
            "sample": samples,
            "n_reads": n_reads,
            "mean_qs": round(mean_qs, 2),
            "median_qs": round(median_qs, 2),
            f"pct_q{int(qscore_pass)}": round(pct_pass, 2),
            "run_duration_min": round(duration_min, 1),
        }]
    )
    metrics.to_csv(out_metrics, index=False)

    # qscore distribution (integer bins 0..50) for a MultiQC linegraph
    bins = np.arange(0, 51, 1)
    hist, _ = np.histogram(qs, bins=bins)
    hist_df = pd.DataFrame([hist], index=[samples], columns=bins[:-1])
    hist_df.to_csv(out_hist, header=True)


qc_bam_tags(
    bam=snakemake.input[0],
    samples=snakemake.params.samples,
    qscore_pass=int(snakemake.params.qscore_pass),
    out_metrics=snakemake.output.metrics,
    out_hist=snakemake.output.hist,
)
