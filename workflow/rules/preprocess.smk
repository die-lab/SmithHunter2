rule fastp:
    input:
        unpack(fastq_inputs),
    output:
        reads=OUT / "trimmed/{sample}.fastq.gz",
        json=OUT / "qc/{sample}.fastp.json",
        html=OUT / "qc/{sample}.fastp.html",
    params:
        args=fastp_args,
    log:
        OUT / "logs/fastp/{sample}.log",
    threads: min(4, THREADS)
    conda:
        "../envs/fastp.yaml"
    shell:
        "fastp {params.args} --thread {threads} --json {output.json} --html {output.html} "
        "> {log} 2>&1"


rule collapse:
    input:
        reads=expand(OUT / "trimmed/{sample}.fastq.gz", sample=SAMPLES),
        fastp=expand(OUT / "qc/{sample}.fastp.json", sample=SAMPLES),
    output:
        fasta=OUT / "collapsed/unique.fa",
        counts=OUT / "collapsed/counts.tsv.gz",
        libraries=OUT / "collapsed/libraries.tsv",
    params:
        samples=lambda wc, input: " ".join(f"{s}={p}" for s, p in zip(SAMPLES, input.reads)),
        # a library with almost no reads in the length window (untrimmed adapter, fastp
        # options dropping reads) stops the run instead of ending as an empty result
        check=f"--min-kept-fraction {MIN_KEPT_FRACTION} --on-low-kept {LOW_KEPT}",
    log:
        OUT / "logs/collapse.log",
    conda:
        "../envs/python.yaml"
    shell:
        "{SH} collapse --sample {params.samples} --min-length {GLOBAL_MIN} "
        "--max-length {GLOBAL_MAX} --fasta {output.fasta} --counts {output.counts} "
        "--libraries {output.libraries} --fastp {input.fastp} {params.check} > {log} 2>&1"
