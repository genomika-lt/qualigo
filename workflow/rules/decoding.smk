if config.get("decoding", {}).get("enabled", False):
    _dec = config["decoding"]

    rule codec_trim:
        input:
            os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
        output:
            fastq=os.path.join(
                OUT, "decoding/{experiment_id}_{sample_id}_oriented.fastq.gz"
            ),
            payload=os.path.join(
                OUT, "decoding/{experiment_id}_{sample_id}_payload.txt"
            ),
            report=os.path.join(
                OUT, "decoding/{experiment_id}_{sample_id}_cutadapt.txt"
            ),
        params:
            rd1_5p=_dec.get("rd1_5p", "GTCAGATGTGTATAAGAGACAG"),
            payload_len=_dec.get("payload_len", 151),
            min_length=_dec.get("min_length", 150),
            quality_cutoff=_dec.get("quality_cutoff", "8,8"),
            error_rate=_dec.get("error_rate", 0.25),
            overlap=_dec.get("overlap", 12),
            max_aer=_dec.get("max_aer", 0.1),
            sample_n=_dec.get("sample_n", 450000),
        log:
            "logs/codec_trim_{experiment_id}_{sample_id}.log",
        threads: config.get("threads", 4)
        conda:
            "../envs/codec.yaml"
        shell:
            """
            (
            set -euo pipefail

            cutadapt {input} \
                -g {params.rd1_5p} \
                --cores {threads} \
                --overlap {params.overlap} \
                --length {params.payload_len} \
                --revcomp \
                --quality-cutoff {params.quality_cutoff} \
                --error-rate {params.error_rate} \
                --minimum-length {params.min_length} \
                --max-aer {params.max_aer} \
                --discard-untrimmed \
                -o {output.fastq} \
                > {output.report}

            if [ "{params.sample_n}" -gt 0 ]; then
                seqkit sample -n {params.sample_n} --rand-seed 11 {output.fastq} \
                  | seqkit seq --seq --line-width 0 --out-file {output.payload}
            else
                seqkit seq --seq --line-width 0 {output.fastq} \
                  --out-file {output.payload}
            fi

            # Guard against silent empty output: if every read was discarded
            # (e.g. min_length too high for this design, or wrong primer), fail
            # loudly instead of handing the decoder an empty file.
            if [ ! -s {output.payload} ]; then
                echo "ERROR: no reads survived trimming for {wildcards.experiment_id}_{wildcards.sample_id}." >&2
                echo "Check decoding.rd1_5p, decoding.min_length and the read structure." >&2
                exit 1
            fi
            ) 2> {log}
            """

    rule codec_trim_stats:
        input:
            os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_cutadapt.txt"),
        output:
            os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_cutadapt_stats.csv"),
        params:
            samples=lambda wildcards: wildcards.sample_id,
        log:
            "logs/codec_trim_stats_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/pandas.yaml"
        script:
            "../scripts/parse_cutadapt_report.py"

    if _dec.get("run_decode", False):

        rule codec_decode:
            input:
                os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_payload.txt"),
            output:
                decoded=directory(
                    os.path.join(OUT, "decoding/{experiment_id}_{sample_id}_decoded")
                ),
                status=os.path.join(
                    OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv"
                ),
            params:
                image=_dec.get("twist_decoder_image", "twist_decoder"),
                subdir=_dec.get("decoded_subdir", "DS15"),
            log:
                "logs/codec_decode_{experiment_id}_{sample_id}.log",
            shell:
                """
                set -uo pipefail
                sample="{wildcards.sample_id}"
                mkdir -p {output.decoded}
                status=no

                if ! command -v docker >/dev/null 2>&1; then
                    echo "ERROR: docker not found on PATH; cannot run twist_decoder." > {log}
                else
                    workdir=$(mktemp -d)
                    cp {input} "$workdir/reads.txt"
                    if docker run --rm \
                        --user "$(id -u):$(id -g)" \
                        -v "$workdir":/data \
                        -v "$(pwd)/{output.decoded}":/output \
                        {params.image} /bin/bash -c "\
                            /usr/twist/bin/twist_import /data /data/imported; \
                            /usr/twist/bin/twist_cluster /data/imported /data/cluster; \
                            /usr/twist/bin/twist_cluster_merge /data/imported /data/cluster /data/merged; \
                            /usr/twist/bin/twist_decode /data/merged /data/decoded; \
                            cp -r /data/decoded/{params.subdir} /output" \
                        > {log} 2>&1; then
                        if [ -d "{output.decoded}/{params.subdir}" ] && \
                           [ -n "$(ls -A "{output.decoded}/{params.subdir}" 2>/dev/null)" ]; then
                            status=yes
                        fi
                    fi
                    rm -rf "$workdir" || true
                fi

                printf 'Sample,Decoded\n%s,%s\n' "$sample" "$status" > {output.status}
                echo "decode status for $sample: $status" >> {log}
                """
