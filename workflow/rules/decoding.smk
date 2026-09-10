if config.get("decoding", {}).get("enabled", False):
    _dec = config["decoding"]

    # The trimming recipe follows the selected decoder: adapter/action/length
    # differ between twist_decoder and runcodec, so they live in each decoder block.
    _decoder = _dec.get("decoder", "twist_decoder")
    _sel = _dec.get(_decoder, {}) or {}

    # Decoders that consume the fastq directly and need no cutadapt trimming.
    _NO_TRIM_DECODERS = {"rrs_codec"}

    _needs_trim = _decoder not in _NO_TRIM_DECODERS

    _max_length = int(_sel.get("max_length", 0) or 0)
    _length = int(_sel.get("length", 0) or 0)
    _maxlen_flag = f"--maximum-length {_max_length}" if _max_length > 0 else ""
    _length_flag = f"--length {_length}" if _length > 0 else ""
    _revcomp_flag = "--revcomp" if _dec.get("revcomp", True) else ""

if config.get("decoding", {}).get("enabled", False) and _needs_trim:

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
            adapter=_sel.get("adapter", "GTCAGATGTGTATAAGAGACAG"),
            action=_sel.get("action", "trim"),
            min_length=_sel.get("min_length", 1),
            maxlen_flag=_maxlen_flag,
            length_flag=_length_flag,
            revcomp_flag=_revcomp_flag,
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
                -g '{params.adapter}' \
                --action {params.action} \
                --cores {threads} \
                --overlap {params.overlap} \
                {params.length_flag} \
                {params.maxlen_flag} \
                {params.revcomp_flag} \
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
                echo "Check the selected decoder's adapter/min_length and the read structure." >&2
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


if config.get("decoding", {}).get("enabled", False) and _decoder == "runcodec":
    _runcodec_test = _dec.get("runcodec", {}) or {}

    rule runcodec_prepare_fasta:
        input:
            fasta=reference,
        output:
            sequences=os.path.join(OUT, "decoding/runcodec_fasta_test/inferred_dna.txt"),
        log:
            "logs/runcodec_prepare_fasta.log",
        script:
            "../scripts/fasta_to_sequences.py"

    rule runcodec_decode_fasta:
        input:
            sequences=os.path.join(OUT, "decoding/runcodec_fasta_test/inferred_dna.txt"),
        output:
            decoded=os.path.join(OUT, "decoding/runcodec_fasta_test/decoded.zip"),
        params:
            image=_runcodec_test.get("image", "runcodec"),
            platform_flag=(
                f"--platform {_runcodec_test.get('platform')}"
                if _runcodec_test.get("platform")
                else ""
            ),
            dnecso=_runcodec_test.get("dnecso", 28490),
            blocksize=_runcodec_test.get("blocksize", 94964),
            totalsize=_runcodec_test.get("totalsize", 94964),
            nblock=_runcodec_test.get("nblock", 1),
            nmin=_runcodec_test.get("Nmin", 7),
            parity=_runcodec_test.get("parity", 1),
        log:
            "logs/runcodec_decode_fasta.log",
        shell:
            """
            set -euo pipefail

            if ! command -v docker >/dev/null 2>&1; then
                echo "ERROR: docker not found on PATH; cannot run runcodec." > {log}
                exit 1
            fi

            workdir=$(mktemp -d)
            trap 'rm -rf "$workdir" || true' EXIT
            mkdir -p "$workdir/.cache/uv"
            cp "{input.sequences}" "$workdir/inferred_dna.txt"

            docker run --rm \
                --user 0:0 \
                {params.platform_flag} \
                -e HOME=/data \
                -e XDG_CACHE_HOME=/data/.cache \
                -e UV_CACHE_DIR=/data/.cache/uv \
                -v "$workdir":/data \
                {params.image} \
                decode /data/inferred_dna.txt /data/decoded.zip \
                --dnecso {params.dnecso} --blocksize {params.blocksize} \
                --totalsize {params.totalsize} --nblock {params.nblock} \
                --Nmin {params.nmin} --parity {params.parity} \
                > {log} 2>&1 || true

            if [ ! -s "$workdir/decoded.zip" ]; then
                echo "ERROR: runcodec did not produce a non-empty decoded file." >> {log}
                exit 1
            fi

            cp "$workdir/decoded.zip" "{output.decoded}"
            """


if config.get("decoding", {}).get("enabled", False):
    if _dec.get("run_decode", False):
        if _decoder == "twist_decoder":
            _twist = _dec.get("twist_decoder", {}) or {}

            rule codec_decode:
                input:
                    os.path.join(
                        OUT, "decoding/{experiment_id}_{sample_id}_payload.txt"
                    ),
                output:
                    decoded=directory(
                        os.path.join(
                            OUT, "decoding/{experiment_id}_{sample_id}_decoded"
                        )
                    ),
                    status=os.path.join(
                        OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv"
                    ),
                params:
                    image=_twist.get("image", "twist_decoder"),
                    subdir=_twist.get("decoded_subdir", "DS15"),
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

        elif _decoder == "runcodec":
            _runcodec = _dec.get("runcodec", {}) or {}

            rule codec_decode:
                input:
                    os.path.join(
                        OUT, "decoding/{experiment_id}_{sample_id}_payload.txt"
                    ),
                output:
                    decoded=directory(
                        os.path.join(
                            OUT, "decoding/{experiment_id}_{sample_id}_decoded"
                        )
                    ),
                    status=os.path.join(
                        OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv"
                    ),
                params:
                    image=_runcodec.get("image", "runcodec"),
                    platform_flag=(
                        f"--platform {_runcodec.get('platform')}"
                        if _runcodec.get("platform")
                        else ""
                    ),
                    sampled_sequencer=_runcodec.get("sampled_sequencer", 1.0),
                    run_clustering=str(_runcodec.get("run_clustering", True)).lower(),
                    consensus1_output=(
                        "cleaned_data.txt"
                        if _runcodec.get("run_clustering", True)
                        else "groups.json"
                    ),
                    consensus1_f=_runcodec.get("consensus1_f", 6),
                    consensus1_p=_runcodec.get("consensus1_p", 1),
                    clustering_n=_runcodec.get("clustering_n", 10),
                    leven_thres=_runcodec.get("leven_thres", 90),
                    consensus2_f=_runcodec.get("consensus2_f", 4),
                    consensus2_p=_runcodec.get("consensus2_p", 10),
                    dnecso=_runcodec.get("dnecso", 28490),
                    blocksize=_runcodec.get("blocksize", 94964),
                    totalsize=_runcodec.get("totalsize", 94964),
                    nblock=_runcodec.get("nblock", 1),
                    nmin=_runcodec.get("Nmin", 7),
                    parity=_runcodec.get("parity", 1),
                log:
                    "logs/codec_decode_{experiment_id}_{sample_id}.log",
                threads: config.get("threads", 4)
                shell:
                    """
                    set -uo pipefail
                    sample="{wildcards.sample_id}"
                    mkdir -p {output.decoded}
                    status=no

                    if ! command -v docker >/dev/null 2>&1; then
                        echo "ERROR: docker not found on PATH; cannot run runcodec." > {log}
                    else
                        workdir=$(mktemp -d)
                        mkdir -p "$workdir/.cache/uv"
                        cp {input} "$workdir/processed_sequences.txt"
                        if docker run --rm \
                            --user 0:0 \
                            {params.platform_flag} \
                            -e HOME=/data \
                            -e XDG_CACHE_HOME=/data/.cache \
                            -e UV_CACHE_DIR=/data/.cache/uv \
                            -e SAMPLED_SEQUENCER={params.sampled_sequencer} \
                            -v "$workdir":/data \
                            {params.image} \
                            consensus /data/processed_sequences.txt /data/{params.consensus1_output} \
                            -f {params.consensus1_f} -p {params.consensus1_p} \
                            > {log} 2>&1; then
                            clustering_ok=true
                            if [ "{params.run_clustering}" = "true" ]; then
                                if ! docker run --rm \
                                    --user 0:0 \
                                    {params.platform_flag} \
                                    -e HOME=/data \
                                    -e XDG_CACHE_HOME=/data/.cache \
                                    -e UV_CACHE_DIR=/data/.cache/uv \
                                    -e LEVEN_THRES={params.leven_thres} \
                                    -v "$workdir":/data \
                                    {params.image} \
                                    clustering /data/cleaned_data.txt /data/groups.json {params.clustering_n} \
                                    >> {log} 2>&1; then
                                    clustering_ok=false
                                fi
                            fi

                            if [ "$clustering_ok" = "true" ] && docker run --rm \
                                --user 0:0 \
                                {params.platform_flag} \
                                -e HOME=/data \
                                -e XDG_CACHE_HOME=/data/.cache \
                                -e UV_CACHE_DIR=/data/.cache/uv \
                                -v "$workdir":/data \
                                {params.image} \
                                consensus /data/groups.json /data/inferred_dna.txt \
                                -f {params.consensus2_f} -p {params.consensus2_p} \
                                >> {log} 2>&1 \
                           && docker run --rm \
                                  --user 0:0 \
                                {params.platform_flag} \
                              -e HOME=/data \
                              -e XDG_CACHE_HOME=/data/.cache \
                              -e UV_CACHE_DIR=/data/.cache/uv \
                                -v "$workdir":/data \
                                {params.image} \
                                decode /data/inferred_dna.txt /data/aip.zip \
                                --dnecso {params.dnecso} --blocksize {params.blocksize} \
                                --totalsize {params.totalsize} --nblock {params.nblock} \
                                --Nmin {params.nmin} --parity {params.parity} \
                                >> {log} 2>&1; then
                                cp "$workdir/cleaned_data.txt" "{output.decoded}/" 2>/dev/null || true
                                cp "$workdir/groups.json" "{output.decoded}/" 2>/dev/null || true
                                cp "$workdir/inferred_dna.txt" "{output.decoded}/" 2>/dev/null || true
                                cp "$workdir/aip.zip" "{output.decoded}/" 2>/dev/null || true
                                if [ -s "{output.decoded}/aip.zip" ]; then
                                    status=yes
                                fi
                            fi
                        fi
                        rm -rf "$workdir" || true
                    fi

                    printf 'Sample,Decoded\n%s,%s\n' "$sample" "$status" > {output.status}
                    echo "decode status for $sample: $status" >> {log}
                    """

        elif _decoder == "rrs_codec":
            _rrs = _dec.get("rrs_codec", {}) or {}

            rule codec_decode:
                input:
                    os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
                output:
                    decoded=directory(
                        os.path.join(
                            OUT, "decoding/{experiment_id}_{sample_id}_decoded"
                        )
                    ),
                    status=os.path.join(
                        OUT, "decoding/{experiment_id}_{sample_id}_decode_status.csv"
                    ),
                params:
                    image=_rrs.get("image", "rrs-codec"),
                    design=_rrs.get("design", "resources/oligos.design.json"),
                    vote=_rrs.get("vote", 1),
                    beam=_rrs.get("beam", 64),
                log:
                    "logs/codec_decode_{experiment_id}_{sample_id}.log",
                threads: config.get("threads", 4)
                shell:
                    """
                    set -uo pipefail
                    sample="{wildcards.sample_id}"
                    mkdir -p {output.decoded}
                    status=no

                    if ! command -v docker >/dev/null 2>&1; then
                        echo "ERROR: docker not found on PATH; cannot run rrs_codec." > {log}
                    elif [ ! -s "{params.design}" ]; then
                        echo "ERROR: design JSON not found: {params.design}" > {log}
                    else
                        workdir=$(mktemp -d)
                        cp {input} "$workdir/reads.fastq.gz"
                        cp "{params.design}" "$workdir/oligos.design.json"
                        if docker run --rm \
                                --user "$(id -u):$(id -g)" \
                                -v "$workdir":/data \
                                {params.image} \
                                rrs-tables /data/oligos.design.json --out /data/tables.txt \
                                > {log} 2>&1 \
                           && docker run --rm \
                                --user "$(id -u):$(id -g)" \
                                -v "$workdir":/data \
                                {params.image} \
                                beam_search /data/reads.fastq.gz /data/recovered.txt /data/tables.txt \
                                --vote {params.vote} --beam {params.beam} --threads {threads} \
                                >> {log} 2>&1 \
                           && docker run --rm \
                                --user "$(id -u):$(id -g)" \
                                -v "$workdir":/data \
                                {params.image} \
                                rrs-decode /data/recovered.txt \
                                --design /data/oligos.design.json --out /data/recovered.zip \
                                >> {log} 2>&1; then
                            cp "$workdir/tables.txt" "{output.decoded}/" 2>/dev/null || true
                            cp "$workdir/recovered.txt" "{output.decoded}/" 2>/dev/null || true
                            cp "$workdir/recovered.zip" "{output.decoded}/" 2>/dev/null || true
                            if [ -s "{output.decoded}/recovered.zip" ]; then
                                status=yes
                            fi
                        fi
                        rm -rf "$workdir" || true
                    fi

                    printf 'Sample,Decoded\n%s,%s\n' "$sample" "$status" > {output.status}
                    echo "decode status for $sample: $status" >> {log}
                    """

        else:
            raise ValueError(
                f"Unknown decoding.decoder {_decoder!r}; expected "
                "'twist_decoder', 'runcodec', or 'rrs_codec'."
            )
