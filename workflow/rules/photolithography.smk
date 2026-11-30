# Photolithography (maskless DMD array) module.
#
# Loaded only when `synthesis: photolithography`. Joins the alignment reference
# to the array design (feature positions + one mask per synthesis cycle) and
# attributes every read error to the physical feature and synthesis cycle that
# produced it. See workflow/scripts/photolitho_*.py for the analyses.

_plc = photolitho_config()
_pl = _plc["opts"]
PL = os.path.join(OUT, "photolitho")
PLS = os.path.join(OUT, "photolitho", "{experiment_id}_{sample_id}_pl_")


rule photolitho_design:
    input:
        ref=reference,
        positions=_plc["positions"],
        masks=_plc["masks"],
        settings=_plc["settings"],
        display=_plc["display"],
        layout=_plc["layout"],
        manifest=_plc["manifest"],
    output:
        oligos=os.path.join(PL, "design/oligos.tsv.gz"),
        cycles=os.path.join(PL, "design/cycles.npz"),
        flow=os.path.join(PL, "design/flow.csv"),
        qc=os.path.join(PL, "design/design_qc.csv"),
    params:
        tile_px=_pl.get("tile_px", 30),
        edge_margin=_pl.get("edge_margin", 30),
        neighbour_radius=_pl.get("neighbour_radius", 2),
    log:
        "logs/photolitho_design.log",
    resources:
        mem_mb=4000,
    conda:
        "../envs/photolitho.yaml"
    script:
        "../scripts/photolitho_design.py"


rule photolitho_counts:
    input:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
        ref=reference,
        cycles=os.path.join(PL, "design/cycles.npz"),
    output:
        counts=f"{PLS}counts.npz",
    params:
        min_mapq=_pl.get("min_mapq", 1),
        full_frac=_pl.get("full_frac", 0.95),
    log:
        "logs/photolitho_counts_{experiment_id}_{sample_id}.log",
    threads: 4
    resources:
        mem_mb=4000,
    conda:
        "../envs/photolitho.yaml"
    script:
        "../scripts/photolitho_counts.py"


rule photolitho_analysis:
    input:
        oligos=os.path.join(PL, "design/oligos.tsv.gz"),
        cycles=os.path.join(PL, "design/cycles.npz"),
        counts=f"{PLS}counts.npz",
        ref=reference,
    output:
        summary=f"{PLS}summary.csv",
        oligos=f"{PLS}oligos.csv.gz",
        zones=f"{PLS}zones.csv",
        edge_profile=f"{PLS}edge_profile.csv",
        tiles=f"{PLS}tiles.csv.gz",
        cycles=f"{PLS}cycles.csv",
        cycle_rates=f"{PLS}cycle_rates.csv",
        cycle_quadrant=f"{PLS}cycle_quadrant.csv",
        cycle_zone=f"{PLS}cycle_zone.csv",
        cycle_dispersion=f"{PLS}cycle_dispersion.csv",
        cycle_region=f"{PLS}cycle_region.npz",
        hotspots=f"{PLS}hotspots.csv",
        light=f"{PLS}light.csv",
        light_curve=f"{PLS}light_curve.csv",
        base_bias=f"{PLS}base_bias.csv",
        neighbour_matrix=f"{PLS}neighbour_matrix.csv",
        purine_context=f"{PLS}purine_context.csv",
        synth_index=f"{PLS}synth_index.csv",
        qc_panel=f"{PLS}qc_panel.csv",
    params:
        samples=lambda wildcards: wildcards.sample_id,
        min_reads=_pl.get("min_reads", 3),
        region_px=_pl.get("region_px", 120),
        spike_z=_pl.get("spike_z", 5),
        hotspot_z=_pl.get("hotspot_z", 5),
        max_hotspots=_pl.get("max_hotspots", 100),
        permutations=_pl.get("permutations", 199),
    log:
        "logs/photolitho_analysis_{experiment_id}_{sample_id}.log",
    resources:
        mem_mb=8000,
    conda:
        "../envs/photolitho.yaml"
    script:
        "../scripts/photolitho_analysis.py"


rule photolitho_plots:
    input:
        design_qc=os.path.join(PL, "design/design_qc.csv"),
        tiles=f"{PLS}tiles.csv.gz",
        cycles=f"{PLS}cycles.csv",
        cycle_region=f"{PLS}cycle_region.npz",
        light=f"{PLS}light.csv",
        base_bias=f"{PLS}base_bias.csv",
        neighbour_matrix=f"{PLS}neighbour_matrix.csv",
        purine_context=f"{PLS}purine_context.csv",
        synth_index=f"{PLS}synth_index.csv",
    output:
        spatial=f"{PLS}spatial_mqc.png",
        cycles=f"{PLS}cycles_mqc.png",
        light=f"{PLS}light_mqc.png",
    params:
        samples=lambda wildcards: wildcards.sample_id,
        tile_px=_pl.get("tile_px", 30),
    log:
        "logs/photolitho_plots_{experiment_id}_{sample_id}.log",
    conda:
        "../envs/photolitho.yaml"
    script:
        "../scripts/photolitho_plots.py"
