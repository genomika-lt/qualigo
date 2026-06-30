# pylint: disable=undefined-variable

import sys
import json
import numpy as np
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")

DEFAULT_SAMPLE_RATE = 5000  # fallback only; real value is read from the report JSON


def _walk(obj):
    """Yield every dict in a nested JSON structure."""
    if isinstance(obj, dict):
        yield obj
        for v in obj.values():
            yield from _walk(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v)


def read_sample_rate(report_json, default=DEFAULT_SAMPLE_RATE):
    """Pull sample_rate from the SEQUENCING acquisition's config_summary."""
    if not report_json:
        return default
    with open(report_json) as f:
        data = json.load(f)
    first = None
    for d in _walk(data):
        if "sample_rate" in d:
            if first is None:
                first = d["sample_rate"]
            if str(d.get("purpose", "")).upper() == "SEQUENCING":
                return int(d["sample_rate"])
    return int(first) if first is not None else default


def parse_pore_activity(inp, sample, out, sample_rate):

    # Raw MinKNOW file is a DUTY-TIME table, not pore counts:
    #   Channel State, Experiment Time (minutes), State Time (samples)
    df = pd.read_csv(inp)
    state_col, time_col, value_col = df.columns[0], df.columns[1], df.columns[2]

    samples_per_min = sample_rate * 60  # samples per channel per minute

    def state_series(state_name):
        sub = df[df[state_col] == state_name].sort_values(time_col)
        # sample-time -> average number of channels in this state, keep minute axis
        return pd.Series(
            sub[value_col].to_numpy() / samples_per_min,
            index=sub[time_col].to_numpy(),
        )

    act = state_series("pore")    # available pores
    seq = state_series("strand")  # sequencing pores

    if act.shape != seq.shape or not act.index.equals(seq.index):
        raise ValueError("pore_act and pore_seq have different time axes")

    # Occupancy: of the usable pores (sequencing + available), the fraction that
    # are actively sequencing. Bounded 0-100%. Protect ONLY the denominator.
    # (To fold adapter-in-pore time into "in use", add the "adapter" series to
    #  both `seq` and `usable`; to express against ALL channels instead, divide
    #  by the report's channel_count.)
    usable = seq + act
    ratio = (seq / usable.replace(0, np.nan)) * 100.0

    def to_row(series):
        row = series.to_frame().T
        row.index = [sample]
        return row

    to_row(act).to_csv(out[0], header=True)
    to_row(seq).to_csv(out[1], header=True)
    to_row(ratio).to_csv(out[2], header=True)


parse_pore_activity(
    inp=snakemake.input.pore_activity,
    sample=snakemake.params.samples,
    out=snakemake.output,
    sample_rate=read_sample_rate(snakemake.input.get("report", None)),
)
