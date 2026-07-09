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


def _first(scope, key):
    """First dict inside `scope` that contains `key`, else None."""
    for d in _walk(scope):
        if key in d:
            return d
    return None


def sequencing_acquisition(data):
    """The SEQUENCING acquisition subtree.

    A MinKNOW run is split into acquisitions (calibration, then sequencing),
    each carrying its own config_summary / duty_time / mux_scan_results. Every
    field must be read from the SAME subtree, or a report with more than one
    acquisition can silently mix calibration data into the sequencing plots.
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
        f"{len(acqs)}. Pore plots may reflect a non-sequencing phase.\n"
    )
    return acqs[0]


def _label(style, fallback):
    return (style or {}).get("label", fallback)


def _state_groups(acq):
    """raw channel state -> grouped label, in MinKNOW's own display order."""
    info = _first(acq, "channel_state_info")
    mapping, order = {}, []
    for grp in (info or {}).get("channel_state_info", {}).get("groups", []):
        label = _label(grp.get("style"), grp["name"])
        order.append(label)
        for st in grp.get("states", []):
            mapping[st["name"]] = label
    return mapping, order


def _scan_groups(acq):
    """mux category -> grouped label, in MinKNOW's own display order."""
    meta = _first(acq, "mux_scan_metadata")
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


def _frame(rows, columns):
    return pd.DataFrame.from_dict(rows, orient="index").reindex(columns=columns).fillna(0.0)


def parse_pore_activity(acq, sample):
    """duty_time buckets -> % of channel-time per grouped state.

    Reproduces the MinKNOW "Pore activity" chart. duty_time is per-CHANNEL:
    each channel occupies exactly one state at any instant, so the per-bucket
    sum over all states is the total channel-time in that bucket. Sequencing
    includes adapter time, matching MinKNOW's own grouping.
    """
    holder = _first(acq, "duty_time")
    dt = (holder or {}).get("duty_time")
    if isinstance(dt, list):
        dt = dt[0] if dt else None
    if not dt:
        return pd.DataFrame()

    mapping, order = _state_groups(acq)
    buckets = dt["bucket_ranges"]
    states = dt["channel_states"]

    rows, seen = {}, list(order)
    for i, rng in enumerate(buckets):
        start, end = float(rng.get("start", 0)), float(rng["end"])
        totals = {}
        for name, payload in states.items():
            val = float(payload["state_times"][i])
            group = mapping.get(name, "Unclassified")
            if group not in seen:
                seen.append(group)
            totals[group] = totals.get(group, 0.0) + val
        bucket_total = sum(totals.values())
        if not bucket_total:
            continue
        midpoint_min = (start + end) / 2.0 / 60.0
        rows[_row_key(sample, midpoint_min)] = {
            g: totals.get(g, 0.0) / bucket_total * 100.0 for g in seen
        }

    return _frame(rows, seen)


def parse_pore_scan(acq, sample):
    """mux_scan_results -> % of wells per grouped category.

    Reproduces the MinKNOW "Pore scan" chart. Mux scan counts are per-WELL and
    cover every well on the flow cell, so the denominator (all wells scanned)
    is a fixed hardware constant. Valid on MinION/PromethION, where the
    per-channel duty_time table only ever sees the selected well.

    There is no "sequencing" category here: sequencing halts during a mux scan,
    so a scan reports what each well IS, not what it is DOING.
    """
    holder = _first(acq, "mux_scan_results")
    scans = (holder or {}).get("mux_scan_results")
    if not scans:
        return pd.DataFrame()
    scans = sorted(scans, key=lambda r: float(r.get("mux_scan_timestamp", 0)))

    mapping, order = _scan_groups(acq)

    rows, seen = {}, list(order)
    for scan in scans:
        counts = {k: float(v) for k, v in scan.get("counts", {}).items()}
        total_wells = sum(counts.values())
        if not total_wells:
            continue
        grouped = {}
        for name, val in counts.items():
            g = mapping.get(name, "Other")
            if g not in seen:
                seen.append(g)
            grouped[g] = grouped.get(g, 0.0) + val
        minutes = float(scan["mux_scan_timestamp"]) / 60.0
        rows[_row_key(sample, minutes)] = {
            g: grouped.get(g, 0.0) / total_wells * 100.0 for g in seen
        }

    return _frame(rows, seen)


def main(report, sample, out):
    with open(report) as f:
        data = json.load(f)

    acq = sequencing_acquisition(data)

    parse_pore_activity(acq, sample).to_csv(out[0], index_label="Sample")
    parse_pore_scan(acq, sample).to_csv(out[1], index_label="Sample")


main(
    report=snakemake.input[0],
    sample=snakemake.params.samples,
    out=snakemake.output,
)
