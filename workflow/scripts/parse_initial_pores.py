# pylint: disable=undefined-variable

import sys
import json
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")

# MinKNOW category for "pore available for sequencing".
# This is what MinKNOW's run log calls "available for immediate sequencing";
# reserved_pore is deliberately excluded (reserve wells, not yet usable).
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


def _first(scope, key):
    """First dict inside `scope` that contains `key`, else None."""
    for d in _walk(scope):
        if key in d:
            return d
    return None


def sequencing_acquisition(data):
    """The SEQUENCING acquisition subtree.

    A MinKNOW run is split into acquisitions (calibration, then sequencing),
    each carrying its own config_summary / mux_scan_results. Every field must be
    read from the SAME subtree, or a report with more than one acquisition can
    silently report the calibration scan as the initial pore count.
    """
    acqs = [d for d in _walk(data) if "acquisition_run_info" in d]
    if not acqs:
        # single-acquisition report, or a shape we don't recognise
        return data

    for acq in acqs:
        cfg = _first(acq, "purpose")
        if cfg and str(cfg.get("purpose", "")).upper() == "SEQUENCING":
            return acq

    sys.stderr.write(
        "WARNING: no acquisition with purpose=SEQUENCING; using the first of "
        f"{len(acqs)}. Initial pores may reflect a non-sequencing phase.\n"
    )
    return acqs[0]


def _first_mux_scan(acq):
    """Earliest entry of this acquisition's mux_scan_results array."""
    holder = _first(acq, "mux_scan_results")
    res = (holder or {}).get("mux_scan_results")
    if not res:
        return None
    return sorted(res, key=lambda r: float(r.get("mux_scan_timestamp", 0)))[0]


def parse_initial_pores(report, sample, out):

    with open(report) as f:
        data = json.load(f)

    acq = sequencing_acquisition(data)

    cfg = _first(acq, "channel_count") or {}
    channel_count = cfg.get("channel_count")
    sample_rate = cfg.get("sample_rate")

    scan = _first_mux_scan(acq)
    counts = scan.get("counts", {}) if scan else {}
    timestamp = scan.get("mux_scan_timestamp") if scan else None

    available = int(counts.get(AVAILABLE_KEY, 0)) if counts else None
    # Mux-scan counts are PER WELL (each channel has up to 4 wells), so the
    # denominator is the total wells scanned -- NOT the physical channel_count.
    # This is also the denominator MinKNOW itself uses: its pore-scan chart sets
    # the y-axis maximum to total_pores == sum(counts).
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
