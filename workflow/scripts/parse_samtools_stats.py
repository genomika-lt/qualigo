# pylint: disable=undefined-variable

import pandas as pd
import sys

# logging
sys.stderr = open(snakemake.log[0], "w")


def parse_samtools_stats(inp, samples, out):
    
    mq_lines = []
    id_lines = []
    co_lines = []
    
    with open(inp, 'r') as f:
        for line in f:
            if line.startswith("MAPQ"):
                mq_lines.append(line)
            elif line.startswith("ID"):
                id_lines.append(line)
            elif line.startswith("COV"):
                co_lines.append(line)

    mq_df = pd.DataFrame(
        [x.strip().split('\t') for x in mq_lines],
        columns=["Type", "MAPQ", "Count"]
    )
    id_df = pd.DataFrame(
        [x.strip().split('\t') for x in id_lines],
        columns=["Type", "Length", "Num_Ins", "Num_Del"]
    )
    co_df = pd.DataFrame(
        [x.strip().split('\t') for x in co_lines],
        columns=["Type", "Range", "Depth", "Count"]
    )

    # MultiQC linegraph CSV: x-values as the header row, one data row per sample
    pd.DataFrame(
        [mq_df["Count"].values], index=[samples], columns=mq_df["MAPQ"].values
    ).to_csv(out[0], header=True)
    pd.DataFrame(
        [id_df["Num_Ins"].values], index=[samples], columns=id_df["Length"].values
    ).to_csv(out[1], header=True)
    pd.DataFrame(
        [id_df["Num_Del"].values], index=[samples], columns=id_df["Length"].values
    ).to_csv(out[2], header=True)
    pd.DataFrame(
        [co_df["Count"].values], index=[samples], columns=co_df["Depth"].values
    ).to_csv(out[3], header=True)


parse_samtools_stats(
    inp = snakemake.input[0],
    samples = snakemake.params.samples,
    out = snakemake.output
)
