import os
import glob
import json
import pandas as pd
from snakemake.utils import validate


def _resolve_path(path):
    candidates = [path]
    if not os.path.isabs(path):
        candidates.extend(
            [
                os.path.join(workflow.basedir, path),
                os.path.join(workflow.basedir, "..", path),
                os.path.join(workflow.basedir, "..", "..", path),
            ]
        )
    for candidate in candidates:
        if os.path.exists(candidate):
            return candidate
    return path


def _resolve_experiments_path(path):
    resolved = _resolve_path(path)
    if os.path.exists(resolved):
        return resolved
    raise FileNotFoundError(
        f"Could not find experiments sheet at any of: {path}, {os.path.join(workflow.basedir, path)}, {os.path.join(workflow.basedir, '..', path)}, {os.path.join(workflow.basedir, '..', '..', path)}"
    )


OUT = config["out_dir"]

reference_raw = _resolve_path(config["reference"])
reference = os.path.join(OUT, "reference/ref.fa")

# sniff the delimiter so both comma- and tab-separated sheets are accepted
samples = pd.read_csv(
    _resolve_experiments_path(config["experiments"]),
    sep=None,
    engine="python",
    dtype={"experiment_id": str, "sample_id": str, "run_dir": str},
)

validate(samples, schema="../schemas/experiments.schema.yaml")


wildcard_constraints:
    sample_id="|".join(samples["sample_id"]),
    experiment_id="|".join(samples["experiment_id"]),


def get_throughput_file(wildcards):
    try:
        run_dir = samples.loc[
            (samples["experiment_id"] == wildcards.experiment_id)
            & (samples["sample_id"] == wildcards.sample_id),
            "run_dir",
        ].values[0]
    except IndexError:
        raise KeyError(
            f"No entry found for experiment_id={wildcards.experiment_id}, sample_id={wildcards.sample_id}"
        )
    throughput_pattern = os.path.join(run_dir, "throughput_*.csv")
    throughput_files = glob.glob(throughput_pattern)
    if throughput_files:
        return throughput_files[0]
    else:
        raise FileNotFoundError(
            f"No throughput file found for {wildcards.experiment_id}, {wildcards.sample_id}"
        )


def get_report_file(wildcards):
    run_dir = samples.loc[
        (samples["experiment_id"] == wildcards.experiment_id)
        & (samples["sample_id"] == wildcards.sample_id),
        "run_dir",
    ].values[0]
    hits = glob.glob(os.path.join(run_dir, "report_*.json"))
    if hits:
        return hits[0]
    raise FileNotFoundError(
        f"No report_*.json for {wildcards.experiment_id}, {wildcards.sample_id}"
    )


def get_read_directory(wildcards):
    try:
        run_dir = samples.loc[
            (samples["experiment_id"] == wildcards.experiment_id)
            & (samples["sample_id"] == wildcards.sample_id),
            "run_dir",
        ].values[0]
    except IndexError:
        raise KeyError(
            f"No entry found for experiment_id={wildcards.experiment_id}, sample_id={wildcards.sample_id}"
        )
    if config["basecalling"]:
        input_dirs = [
            os.path.join(run_dir, "pod5_pass"),
            os.path.join(run_dir, "pod5"),
        ]
    else:
        input_dirs = [os.path.join(run_dir, "fastq_pass")]

    input_dir = next((path for path in input_dirs if os.path.exists(path)), None)
    if input_dir is None:
        raise ValueError(
            f"None of these directories exist for {wildcards.experiment_id}/{wildcards.sample_id}: {', '.join(input_dirs)}"
        )
    return input_dir


def _ez(pattern):
    """expand a pattern over the (experiment_id, sample_id) pairs (zip)."""
    return expand(
        pattern,
        zip,
        experiment_id=samples["experiment_id"],
        sample_id=samples["sample_id"],
    )


def uniformity_targets():
    """Representation uniformity (Gini/Lorenz) + truncation. Always produced."""
    t = []
    t += _ez(
        os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_representation.csv")
    )
    t += _ez(os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_uniformity.csv"))
    t += _ez(os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_lorenz.csv"))
    t += _ez(os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_truncation.csv"))
    t += _ez(os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_lfrac.csv"))
    t += _ez(os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_ref_dist.csv"))
    return t


def cycle_profile_targets():
    """Per-position synthesis-cycle meta-profile across the oligo pool."""
    t = []
    for suffix in (
        "cycle_metrics",
        "cycle_depth",
        "cycle_yield",
        "cycle_mismatch",
        "cycle_del",
        "cycle_ins",
        "cycle_termini",
    ):
        t += _ez(
            os.path.join(
                OUT, f"uniformity/{{experiment_id}}_{{sample_id}}_{suffix}.csv"
            )
        )
    return t


def readqc_targets():
    """Per-read qs/st QC from the basecalled uBAM. Only when basecalling=True."""
    if not config.get("basecalling", False):
        return []
    t = []
    t += _ez(os.path.join(OUT, "readqc/{experiment_id}_{sample_id}_qc_metrics.csv"))
    t += _ez(os.path.join(OUT, "readqc/{experiment_id}_{sample_id}_qs_hist.csv"))
    return t


_PHOTOLITHO_ALIASES = {
    "photolithography",
    "photolitography",
    "photolitho",
    "maskless",
    "dmd",
}


def synthesis_mode():
    """Top-level `synthesis` switch: 'standard' (default) or 'photolithography'.

    Not to be confused with `cycle.synthesis` (direction of the per-position
    cycle profile)."""
    mode = str(config.get("synthesis", "standard") or "standard").strip().lower()
    if mode in _PHOTOLITHO_ALIASES:
        return "photolithography"
    if mode in {"standard", "phosphoramidite", "column", "none", ""}:
        return "standard"
    raise ValueError(
        f"Unknown synthesis {mode!r}; expected 'standard' or 'photolithography'."
    )


def _first_glob(directory, pattern):
    hits = sorted(glob.glob(os.path.join(directory, pattern)))
    return hits[0] if hits else ""


def photolitho_config():
    """Resolved settings and design files of the photolithography module.

    Files that are optional and absent are returned as empty lists, so they
    can be used directly as (optional) rule inputs."""
    pl = config.get("photolithography", {}) or {}
    raw = str(pl.get("design_dir") or "").strip()
    ddir = _resolve_path(raw) if raw else ""
    if not raw or not os.path.isdir(ddir):
        raise ValueError(
            "synthesis: photolithography needs `photolithography.design_dir` "
            f"(a directory with masks/ and *positions_long.csv); got {ddir!r}"
        )

    def pick(key, pattern, required=False):
        path = _resolve_path(pl[key]) if pl.get(key) else _first_glob(ddir, pattern)
        if required and not path:
            raise FileNotFoundError(f"photolithography: no {pattern} in {ddir}")
        return path if path else []

    masks = pl.get("masks_dir", "masks")
    masks = masks if os.path.isabs(masks) else os.path.join(ddir, masks)
    if not os.path.isdir(masks):
        raise FileNotFoundError(f"photolithography: mask directory {masks} not found")
    manifest = _resolve_path(pl["qc_manifest"]) if pl.get("qc_manifest") else []
    return {
        "opts": pl,
        "positions": pick("positions", "*positions_long.csv", required=True),
        "settings": pick("settings", "*settings*.json"),
        "display": pick("display_script", "*Display_Script*.txt"),
        "layout": pick("layout", "layout.bmp"),
        "masks": masks,
        "manifest": manifest,
    }


def photolitho_targets():
    """Spatial / cycle analyses for photolithographic arrays (synthesis switch)."""
    if synthesis_mode() != "photolithography":
        return []
    t = []
    for name in (
        "summary.csv",
        "zones.csv",
        "edge_profile.csv",
        "cycle_rates.csv",
        "cycle_quadrant.csv",
        "cycle_zone.csv",
        "cycle_dispersion.csv",
        "hotspots.csv",
        "light.csv",
        "light_curve.csv",
        "base_bias.csv",
        "neighbour_matrix.csv",
        "purine_context.csv",
        "synth_index.csv",
        "qc_panel.csv",
        "spatial_mqc.png",
        "cycles_mqc.png",
        "light_mqc.png",
    ):
        t += _ez(
            os.path.join(OUT, f"photolitho/{{experiment_id}}_{{sample_id}}_pl_{name}")
        )
    return t


def decoding_samples_df():
    """Subset of the sample sheet that the optional decoding module runs on."""
    sel = config.get("decoding", {}).get("samples", []) or []
    if sel:
        return samples[samples["sample_id"].isin([str(x) for x in sel])]
    return samples


def _decoding_needs_trim():
    """True when the selected decoder consumes trimmed payloads rather than the
    raw fastq (rrs_codec takes the fastq directly and needs no cutadapt trim)."""
    dec = config.get("decoding", {})
    return dec.get("decoder", "twist_decoder") not in {"rrs_codec"}


def _ezd(pattern):
    d = decoding_samples_df()
    return expand(
        pattern,
        zip,
        experiment_id=d["experiment_id"],
        sample_id=d["sample_id"],
    )


def decoding_targets():
    """Optional codec module: trim/orient/extract payload, optionally decode."""
    if not config.get("decoding", {}).get("enabled", False):
        return []
    t = []
    if _decoding_needs_trim():
        t += _ezd(os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_payload.txt"))
        t += _ezd(
            os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_cutadapt_stats.csv")
        )
    if config["decoding"].get("run_decode", False):
        t += _ezd(os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_decoded"))
        t += _ezd(
            os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv")
        )
    return t


def multiqc_extra_inputs():
    """Extra CSVs (beyond the original qualigo set) fed into MultiQC."""
    t = (
        uniformity_targets()
        + cycle_profile_targets()
        + readqc_targets()
        + photolitho_targets()
    )
    if config.get("decoding", {}).get("enabled", False):
        if _decoding_needs_trim():
            t += _ezd(
                os.path.join(
                    OUT, "decoding/{experiment_id}_{sample_id}_cutadapt_stats.csv"
                )
            )
        if config["decoding"].get("run_decode", False):
            t += _ezd(
                os.path.join(
                    OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv"
                )
            )
    return t


def multiqc_sample_rename_clconfig():
    """MultiQC --cl-config payload that renames each filename-derived
    '{experiment_id}_{sample_id}' sample name (FastQC, samtools stats, nm_counts)
    down to just '{sample_id}', matching the custom-content sections."""
    mapping = {
        f"{exp}_{sid}": sid
        for exp, sid in zip(samples["experiment_id"], samples["sample_id"])
    }
    return json.dumps(
        {"sample_names_replace_exact": True, "sample_names_replace": mapping}
    )
