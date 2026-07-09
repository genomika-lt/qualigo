# pylint: disable=undefined-variable

import sys
import json
import pandas as pd

sys.stderr = open(snakemake.log[0], "w")


def _walk(obj):
    """Yield every dict in a nested JSON structure."""
    if isinstance(obj, dict):
        yield obj
        for v in obj.values():
            yield from _walk(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v)


def _find(data, key):
    """First dict containing `key`, preferring the SEQUENCING acquisition."""
    first = None
    for d in _walk(data):
        if key in d:
            if first is None:
                first = d
            if str(d.get("purpose", "")).upper() == "SEQUENCING":
                return d
    return first


def _label(style, fallback):
    return (style or {}).get("label", fallback)


def _state_groups(data):
    """raw state name -> grouped label, in MinKNOW's own display order."""
    info = _find(data, "channel_state_info")
    mapping, order = {}, []
    for grp in (info or {}).get("channel_state_info", {}).get("groups", []):
        label = _label(grp.get("style"), grp["name"])
        order.append(label)
        for st in grp.get("states", []):
            mapping[st["name"]] = label
    return mapping, order


def _scan_groups(data):
    """mux category name -> grouped label, in MinKNOW's own display order."""
    meta = _find(data, "mux_scan_metadata")
    mapping, order = {}, []
    for grp in (meta or {}).get("mux_scan_metadata", {}).get("category_groups", []):
        label = _label(grp.get("style"), grp["name"])
        order.append(label)
        for cat in grp.get("category", []):
            mapping[cat["name"]] = label
    return mapping, order


def _row_key(sample, minutes):
    # zero-padded: MultiQC sorts bargraph rows as strings
    return f"{sample} | {int(round(minutes)):05d} min"


def parse_pore_activity(data, sample):
    """duty_time buckets -> % of channel-time per grouped state.

    Reproduces the MinKNOW "Pore activity" chart. The duty_time table is
    per-CHANNEL: each channel is in exactly one state at any instant, so the
    per-bucket sum over all states is the total channel-time in that bucket.
    Sequencing includes adapter time, matching MinKNOW's own grouping.
    """
    dt = _find(data, "duty_time")
    dt = (dt or {}).get("duty_time")
    if isinstance(dt, list):
        dt = dt[0]
    if not dt:
        return pd.DataFrame()

    mapping, order = _state_groups(data)
    buckets = dt["bucket_ranges"]
    states = dt["channel_states"]

    rows = {}
    for i, rng in enumerate(buckets):
        start, end = float(rng.get("start", 0)), float(rng["end"])
        totals = {}
        for name, payload in states.items():
            val = float(payload["state_times"][i])
            group = mapping.get(name, "Unclassified")
            totals[group] = totals.get(group, 0.0) + val
        bucket_total = sum(totals.values())
        if not bucket_total:
            continue
        midpoint_min = (start + end) / 2.0 / 60.0
        rows[_row_key(sample, midpoint_min)] = {
            g: totals.get(g, 0.0) / bucket_total * 100.0 for g in order
        }

    return pd.DataFrame.from_dict(rows, orient="index").reindex(columns=order)


def parse_pore_scan(data, sample):
    """mux_scan_results -> % of wells per grouped category.

    Reproduces the MinKNOW "Pore scan" chart. Mux scan counts are per-WELL and
    cover every well on the flow cell, so the denominator (all wells scanned)
    is a fixed hardware constant. Valid on MinION/PromethION, where the
    per-channel duty_time table only ever sees the selected well.

    Note there is no "sequencing" category here: sequencing halts during a mux
    scan, so the scan reports what each well IS, not what it is DOING.
    """
    scans = None
    for d in _walk(data):
        if isinstance(d.get("mux_scan_results"), list) and d["mux_scan_results"]:
            scans = sorted(
                d["mux_scan_results"],
                key=lambda r: float(r.get("mux_scan_timestamp", 0)),
            )
            break
    if not scans:
        return pd.DataFrame()

    mapping, order = _scan_groups(data)

    rows = {}
    for scan in scans:
        counts = {k: float(v) for k, v in scan.get("counts", {}).items()}
        total_wells = sum(counts.values())
        if not total_wells:
            continue
        grouped = {}
        for name, val in counts.items():
            g = mapping.get(name, "Other")
            grouped[g] = grouped.get(g, 0.0) + val
        minutes = float(scan["mux_scan_timestamp"]) / 60.0
        rows[_row_key(sample, minutes)] = {
            g: grouped.get(g, 0.0) / total_wells * 100.0 for g in order
        }

    return pd.DataFrame.from_dict(rows, orient="index").reindex(columns=order)


def main(report, sample, out):
    with open(report) as f:
        data = json.load(f)

    parse_pore_activity(data, sample).to_csv(out[0], index_label="Sample")
    parse_pore_scan(data, sample).to_csv(out[1], index_label="Sample")


main(
    report=snakemake.input[0],
    sample=snakemake.params.samples,
    out=snakemake.output,
)
