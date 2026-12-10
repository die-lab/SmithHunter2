import re


wildcard_constraints:
    tset="[^/]+",


def bacterial_regions_args(name, ts):
    window = ts.get("window", [-200, 100])
    if len(window) != 2 or not int(window[0]) < 0 < int(window[1]):
        raise ValueError(f"config: target set {name!r}: window must be [-U, +D], e.g. [-200, 100]")
    if not (ts.get("genome") and ts.get("annotation")):
        raise ValueError(f"config: bacterial target set {name!r} needs genome + annotation (GFF3)")
    topology = ts.get("topology", "linear")
    if topology not in ("linear", "circular"):
        raise ValueError(f"config: target set {name!r}: topology must be linear or circular")
    args = ["--mode bacterial", f"--window={int(window[0])},{int(window[1])}",
            f"--genome {ts['genome']}", f"--annotation {ts['annotation']}",
            f"--topology {topology}"]
    if ts.get("circular_contigs"):
        args.append(f"--circular-contigs {','.join(ts['circular_contigs'])}")
    return " ".join(args)


def regions_args(wildcards):
    ts = TARGET_SETS[wildcards.tset]
    if set_mode(wildcards.tset) == "bacterial":
        return bacterial_regions_args(wildcards.tset, ts)
    wanted = ts.get("regions", ["three_prime_UTR"])
    args = [f"--regions {','.join(wanted)}"]
    if ts.get("genome"):
        args += [f"--genome {ts['genome']}", f"--annotation {ts['annotation']}"]
    elif ts.get("transcripts"):
        args.append(f"--transcripts {ts['transcripts']}")
        if ts.get("region_table"):
            args.append(f"--table {ts['region_table']}")
    else:
        raise ValueError(f"config: target set {wildcards.tset!r} needs genome + annotation "
                         "or transcripts")
    if ts.get("whole_transcript_if_no_utr"):
        args.append("--whole-if-missing")
    return " ".join(args)


def regions_inputs(wildcards):
    ts = TARGET_SETS[wildcards.tset]
    keys = ("genome", "annotation", "transcripts", "region_table")
    return [ts[k] for k in keys if ts.get(k)]


rule target_regions:
    input:
        regions_inputs,
    output:
        OUT / "targets/{tset}/regions.tsv",
    params:
        args=regions_args,
    log:
        OUT / "logs/targets/{tset}.regions.log",
    conda:
        "../envs/python.yaml"
    shell:
        "{SH} regions {params.args} --out {output} > {log} 2>&1"


rule decoys:
    input:
        CANDIDATES,
    output:
        OUT / "targets/decoys.fasta",
    params:
        n=TARGETS_CFG.get("decoys", 20),
        mode=TARGETS_CFG.get("decoy_mode", "shuffle"),
    log:
        OUT / "logs/targets/decoys.log",
    conda:
        "../envs/python.yaml"
    shell:
        "{SH} decoys --candidates {input} --n {params.n} --seed {SEED} --decoy-mode {params.mode} --out {output} "
        "> {log} 2>&1"


rule seed_sites:
    input:
        candidates=CANDIDATES,
        decoys=OUT / "targets/decoys.fasta",
        regions=OUT / "targets/{tset}/regions.tsv",
    output:
        sites=OUT / "targets/{tset}/sites.tsv",
        targets=OUT / "targets/{tset}/targets.tsv",
        fdr=OUT / "targets/{tset}/site_fdr.tsv",
    params:
        genomes=lambda wc: ",".join(genomes_of_set(wc.tset)),
        classes=",".join(TARGETS_CFG.get("site_classes", [])),
    log:
        OUT / "logs/targets/{tset}.sites.log",
    conda:
        "../envs/python.yaml"
    shell:
        "{SH} sites --candidates {input.candidates} --decoys {input.decoys} "
        "--regions {input.regions} --genomes {params.genomes} --seed {SEED} "
        "--classes '{params.classes}' --sites {output.sites} --targets {output.targets} "
        "--fdr {output.fdr} > {log} 2>&1"


def set_opt(tset, key, default=None):
    """A scoring option of a target set: its own value, else the global `targets` value."""
    ts = TARGET_SETS[tset]
    return ts[key] if key in ts else TARGETS_CFG.get(key, default)


def as_list(value):
    return [value] if isinstance(value, str) else list(value or [])


def predictors_arg(tset):
    """`--predictors ...` when the set or `targets` names predictors, else nothing: the default
    of the mode applies (ago: intarna + rnahybrid, bacterial: intarna only, cross-kingdom: both)."""
    value = set_opt(tset, "predictors")
    return "" if value is None else "--predictors '" + ",".join(as_list(value)) + "'"


def scoring_on(tset):
    """False only when the set or `targets` has `predictors: []` (seed sites only)."""
    value = set_opt(tset, "predictors")
    return value is None or bool(as_list(value))


def support_arg(tset):
    value = set_opt(tset, "support_from")
    return "" if value is None else "--support-from '" + ",".join(as_list(value)) + "'"


def only_sets(names):
    """Wildcard constraint: this rule serves exactly these target sets (rules of the two modes
    write files with the same names, e.g. targets_scored.tsv)."""
    return "|".join(re.escape(n) for n in names) or "(?!)"


def target_temperature_arg():
    # the organism's temperature: targets.temperature, else the one of the precursors
    temperature = TARGETS_CFG.get("temperature", (config.get("precursors") or {}).get("temperature"))
    return "" if temperature is None else f"--temperature {temperature}"


rule score_sites:
    wildcard_constraints:
        tset=only_sets(AGO_SETS),
    input:
        candidates=CANDIDATES,
        decoys=OUT / "targets/decoys.fasta",
        regions=OUT / "targets/{tset}/regions.tsv",
    output:
        sites=OUT / "targets/{tset}/sites_scored.tsv",
        targets=OUT / "targets/{tset}/targets_scored.tsv",
        curves=OUT / "targets/{tset}/fdr_curves.tsv",
        report=OUT / "targets/{tset}/predictor_report.tsv",
        prefilter_summary=OUT / "targets/{tset}/prefilter_summary.tsv",
    params:
        genomes=lambda wc: ",".join(genomes_of_set(wc.tset)),
        classes=",".join(TARGETS_CFG.get("site_classes", [])),
        predictors=lambda wc: predictors_arg(wc.tset),
        mode=lambda wc: set_mode(wc.tset),
        support=lambda wc: support_arg(wc.tset),
        keep_classes=lambda wc: ",".join(as_list(set_opt(wc.tset, "prefilter_keep_classes", []))),
        prefilter_by=lambda wc: set_opt(wc.tset, "prefilter_by", "rnahybrid"),
        rh_batch=lambda wc: set_opt(wc.tset, "rnahybrid_batch", 2000),
        ia_batch=lambda wc: set_opt(wc.tset, "intarna_batch", 50),
        weak="--score-weak-sites" if TARGETS_CFG.get("score_weak_sites", False) else "",
        temperature=target_temperature_arg(),
        calibrate=TARGETS_CFG.get("calibrate_samples", 1000),
        fdr=TARGETS_CFG.get("fdr", 0.05),
        prefilter=lambda wc: set_opt(wc.tset, "intarna_prefilter", 1.0),
        workdir=lambda wc: OUT / f"targets/{wc.tset}/work",
        reportdir=lambda wc: OUT / f"targets/{wc.tset}",
    threads: 8
    log:
        OUT / "logs/targets/{tset}.score.log",
    conda:
        "../envs/rna.yaml"
    shell:
        "{SH} score-sites --candidates {input.candidates} --decoys {input.decoys} "
        "--regions {input.regions} --genomes {params.genomes} --seed {SEED} "
        "--classes '{params.classes}' --mode {params.mode} {params.predictors} {params.support} "
        "{params.weak} {params.temperature} --calibrate-samples {params.calibrate} "
        "--fdr {params.fdr} --intarna-prefilter {params.prefilter} "
        "--prefilter-by {params.prefilter_by} --prefilter-keep-classes '{params.keep_classes}' "
        "--rnahybrid-batch {params.rh_batch} --intarna-batch {params.ia_batch} "
        "--workers {threads} --workdir {params.workdir} --report-dir {params.reportdir} "
        "--sites {output.sites} --targets {output.targets} --curves {output.curves} "
        "> {log} 2>&1"


# Bacterial mode (opt-in, `mode: bacterial`): IntaRNA of every candidate and decoy against the
# window around the start codon of every CDS; one q-value per best interaction of a window.
# Settings per target set (all optional): window, topology, circular_contigs, seed_bp, no_seed,
# acc_window, acc_length, temperature (default: targets.temperature).
def windows_params(wc):
    ts = TARGET_SETS[wc.tset]
    args = []
    temperature = ts.get("temperature", TARGETS_CFG.get("temperature",
                         (config.get("precursors") or {}).get("temperature")))
    if temperature is not None:
        args.append(f"--temperature {temperature}")
    if ts.get("no_seed"):
        args.append("--no-seed")
    else:
        args.append(f"--seed-bp {int(ts.get('seed_bp', 7))}")
    args.append(f"--acc-window {int(ts.get('acc_window', 150))}")
    args.append(f"--acc-length {int(ts.get('acc_length', 100))}")
    return " ".join(args)


rule score_windows:
    wildcard_constraints:
        tset=only_sets(BACTERIAL_SETS),
    input:
        candidates=CANDIDATES,
        decoys=OUT / "targets/decoys.fasta",
        regions=OUT / "targets/{tset}/regions.tsv",
    output:
        windows=OUT / "targets/{tset}/windows_scored.tsv",
        targets=OUT / "targets/{tset}/targets_scored.tsv",
        curves=OUT / "targets/{tset}/fdr_curves.tsv",
    params:
        genomes=lambda wc: ",".join(genomes_of_set(wc.tset)),
        opts=windows_params,
        fdr=TARGETS_CFG.get("fdr", 0.05),
        workdir=lambda wc: OUT / f"targets/{wc.tset}/work",
    threads: 8
    log:
        OUT / "logs/targets/{tset}.score_windows.log",
    conda:
        "../envs/rna.yaml"
    shell:
        "{SH} score-windows --candidates {input.candidates} --decoys {input.decoys} "
        "--regions {input.regions} --genomes {params.genomes} {params.opts} "
        "--fdr {params.fdr} --workers {threads} --workdir {params.workdir} "
        "--windows {output.windows} --targets {output.targets} --curves {output.curves} "
        "> {log} 2>&1"


rule targets:
    input:
        expand(OUT / "targets/{tset}/{f}.tsv", tset=AGO_SETS, f=["sites", "targets", "site_fdr"]),
        expand(OUT / "targets/{tset}/{f}.tsv", tset=[s for s in AGO_SETS if scoring_on(s)],
               f=["sites_scored", "targets_scored", "fdr_curves", "predictor_report",
                  "prefilter_summary"]),
        expand(OUT / "targets/{tset}/{f}.tsv", tset=BACTERIAL_SETS,
               f=["windows_scored", "targets_scored", "fdr_curves"]),
