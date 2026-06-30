# pylint: disable=undefined-variable

import sys
import json
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")

# MinKNOW category for "pore available for sequencing".
AVAILABLE_KEY = "single_pore"


def _walk(obj):
    """Yield every dict in a nested JSON structure."""
    if isinstance(obj, dict):
        yield obj
        for v in obj.values():
            yield from _walk(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v)


def _seq_config(data):
    """config_summary of the SEQUENCING acquisition (falls back to first seen)."""
    first = None
    for d in _walk(data):
        if "sample_rate" in d and "channel_count" in d:
            if first is None:
                first = d
            if str(d.get("purpose", "")).upper() == "SEQUENCING":
                return d
    return first or {}


def _first_mux_scan(data):
    """Earliest entry of the first mux_scan_results array found."""
    for d in _walk(data):
        res = d.get("mux_scan_results")
        if isinstance(res, list) and res:
            return sorted(res, key=lambda r: float(r.get("mux_scan_timestamp", 0)))[0]
    return None


def parse_initial_pores(report, sample, out):

    with open(report) as f:
        data = json.load(f)

    cfg = _seq_config(data)
    channel_count = cfg.get("channel_count")
    sample_rate = cfg.get("sample_rate")

    scan = _first_mux_scan(data)
    counts = scan.get("counts", {}) if scan else {}
    timestamp = scan.get("mux_scan_timestamp") if scan else None

    available = int(counts.get(AVAILABLE_KEY, 0)) if counts else None
    # Mux-scan counts are PER WELL (each channel has up to 4 wells), so the
    # denominator is the total wells scanned -- NOT the physical channel_count.
    # On a Flongle (1 well/channel) these coincide; on MinION/GridION/PromethION
    # they differ ~4x, which is why channel_count produced >100% percentages.
    total_wells = sum(int(v) for v in counts.values()) if counts else None
    pct = (
        round(available / total_wells * 100, 2)
        if available is not None and total_wells
        else None
    )

    pd.DataFrame(
        [{
            "sample": sample,
            "initial_pores_available": available,
            "total_wells": total_wells,
            "pct_available": pct,
            "channel_count": channel_count,
            "first_scan_seconds": int(timestamp) if timestamp is not None else None,
            "sample_rate": sample_rate,
        }]
    ).to_csv(out, index=False)


parse_initial_pores(
    report=snakemake.input[0],
    sample=snakemake.params.samples,
    out=snakemake.output[0],
)
