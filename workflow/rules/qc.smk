rule fastqc:
    input:
        os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
    output:
        html=os.path.join(OUT, "qc/fastqc/{experiment_id}_{sample_id}.html"),
        zip=os.path.join(OUT, "qc/fastqc/{experiment_id}_{sample_id}_fastqc.zip"),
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
            os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_throughput.csv"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_initial_pores.csv"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_pore_activity.csv"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            os.path.join(OUT, "minknow/{experiment_id}_{sample_id}_pore_scan.csv"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            os.path.join(OUT, "qc/fastqc/{experiment_id}_{sample_id}_fastqc.zip"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        expand(
            os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}.stats"),
            zip,
            experiment_id=samples["experiment_id"],
            sample_id=samples["sample_id"],
        ),
        *multiqc_extra_inputs(),
        config="config/multiqc_config.yaml",
    output:
        os.path.join(OUT, "qc/multiqc.html"),
    params:
        rename=multiqc_sample_rename_clconfig(),
        outdir=lambda w, output: os.path.dirname(output[0]),
        scandir=lambda w, output: os.path.dirname(os.path.dirname(output[0])),
    log:
        "logs/multiqc.log",
    conda:
        "../envs/multiqc.yaml"
    shell:
        """
        multiqc --force --config {input.config} \
            --cl-config '{params.rename}' \
            --filename multiqc.html --outdir {params.outdir} \
            {params.scandir} >{log} 2>&1
        """
