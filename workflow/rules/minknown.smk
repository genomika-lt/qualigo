rule throughput:
    input:
        get_throughput_file,
    output:
        os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_throughput.csv"),
    log:
        "logs/throughput_{experiment_id}_{sample_id}.log",
    params:
        samples=lambda wildcards: wildcards.sample_id,
        id="Sample",
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/add_id_to_csv.py"


rule initial_pores:
    input:
        get_report_file,
    output:
        os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_initial_pores.csv"),
    log:
        "logs/initial_pores_{experiment_id}_{sample_id}.log",
    params:
        samples=lambda wildcards: wildcards.sample_id,
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/parse_initial_pores.py"


rule minknow_pores:
    input:
        get_report_file,
    output:
        os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_pore_activity.csv"),
        os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_pore_scan.csv"),
    log:
        "logs/minknow_pores_{experiment_id}_{sample_id}.log",
    params:
        samples=lambda wildcards: wildcards.sample_id,
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/parse_minknow_pores.py"
