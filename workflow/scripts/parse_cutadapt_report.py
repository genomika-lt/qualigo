# pylint: disable=undefined-variable

import re
import sys
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")


def _grab(text, pattern):
    m = re.search(pattern, text)
    return int(m.group(1).replace(",", "")) if m else None


def parse_cutadapt_report(inp, samples, out):

    with open(inp) as f:
        text = f.read()

    total = _grab(text, r"Total reads processed:\s*([\d,]+)")
    written = _grab(text, r"Reads written \(passing filters\):\s*([\d,]+)")
    with_adapter = _grab(text, r"Reads with adapters:\s*([\d,]+)")

    pct_written = round(written / total * 100, 2) if total and written else None

    pd.DataFrame(
        [{
            "sample": samples,
            "total_reads": total,
            "reads_with_adapter": with_adapter,
            "reads_written": written,
            "pct_written": pct_written,
        }]
    ).to_csv(out, index=False)


parse_cutadapt_report(
    inp=snakemake.input[0],
    samples=snakemake.params.samples,
    out=snakemake.output[0],
)
