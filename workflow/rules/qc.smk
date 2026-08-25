rule fastqc:
    input:
        OUT + "/fastqs/{experiment_id}_{sample_id}.fastq.gz",
    output:
        html=OUT + "/qc/fastqc/{experiment_id}_{sample_id}.html",
        zip=OUT + "/qc/fastqc/{experiment_id}_{sample_id}_fastqc.zip",
    log:
        "logs/fastqc_{experiment_id}_{sample_id}.log",
    conda:
        "../envs/fastqc.yaml"
    threads: 1
    resources:
        mem_mb=8000,
    shell:
        """
        outdir=$(dirname {output.zip})
        mkdir -p "$outdir"
        fastqc --quiet --memory {resources.mem_mb} --threads {threads} --outdir "$outdir" {input} >{log} 2>&1
        mv "$outdir/{wildcards.experiment_id}_{wildcards.sample_id}_fastqc.html" {output.html}
        """


rule multiqc:
    input:
        expand(
            OUT + "/minknow/{experiment_id}_{sample_id}_throughput.csv",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            OUT + "/minknow/{experiment_id}_{sample_id}_initial_pores.csv",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            OUT + "/minknow/{experiment_id}_{sample_id}_pore_activity.csv",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            OUT + "/minknow/{experiment_id}_{sample_id}_pore_scan.csv",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            OUT + "/qc/fastqc/{experiment_id}_{sample_id}_fastqc.zip",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            OUT + "/aligned/stats/{experiment_id}_{sample_id}.stats",
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        *multiqc_extra_inputs(),
        config="config/multiqc_config.yaml",
    output:
        OUT + "/qc/multiqc.html",
    params:
        rename=multiqc_sample_rename_clconfig(),
        out_dir=OUT,
    log:
        "logs/multiqc.log",
    conda:
        "../envs/multiqc.yaml"
    shell:
        """
        multiqc --force --config {input.config} \
            --cl-config '{params.rename}' \
            --filename multiqc.html --outdir {params.out_dir}/qc \
            {params.out_dir} >{log} 2>&1
        """
