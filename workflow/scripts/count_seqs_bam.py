# pylint: disable=undefined-variable

import sys
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")

def count_seqs_bam(representation, samples, out):

    # per-reference counts already filtered by mapq_min / min_width_frac / max_nm
    # in uniformity_stats.py — reuse them so the counts histogram and the
    # uniformity/Gini/Lorenz metrics always agree on which reads were counted.
    rep = pd.read_csv(representation)
    ds = rep.set_index("ref_id")["n_mapped"]

    # calculate freq
    freq = ds.value_counts().sort_index()

    # fill in zeros
    rang = range(int(ds.min()), int(ds.max()) + 1)
    freq = freq.reindex(rang, fill_value=0)

    freq.rename_axis("count").reset_index(name="frequency").to_csv(
        out, index=False, header=False
    )


count_seqs_bam(
    representation = snakemake.input.representation,
    samples = snakemake.params.samples,
    out = snakemake.output[0],
)
