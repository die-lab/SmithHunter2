# Per-candidate summary of modules A and B, and plots of module B. Run after `targets` (and
# `precursors`, when configured):
#   snakemake -s workflow/Snakefile --cores 2 --sdm conda summary
# Every module B output is optional: target sets and precursors that are not configured are
# left out of the table and the plots.

SUMMARY_SETS = [s for s in AGO_SETS] + list(BACTERIAL_SETS)
PRECURSORS_ON = (config.get("precursors") or {}).get("temperature") is not None


def summary_inputs(wildcards):
    files = []
    for s in AGO_SETS:
        files.append(OUT / f"targets/{s}/targets.tsv")
        if scoring_on(s):
            files += [OUT / f"targets/{s}/targets_scored.tsv", OUT / f"targets/{s}/fdr_curves.tsv"]
    for s in BACTERIAL_SETS:
        files += [OUT / f"targets/{s}/targets_scored.tsv", OUT / f"targets/{s}/fdr_curves.tsv"]
    if PRECURSORS_ON:
        files.append(OUT / "precursors/precursors.tsv")
    return files


def summary_sets(prefix):
    return " ".join(f"{prefix}{s}={OUT / 'targets' / s}" for s in SUMMARY_SETS)


rule candidate_summary:
    input:
        loci=OUT / "discovery/loci.tsv",
        candidates=CANDIDATES,
        module_b=summary_inputs,
    output:
        REPORT / "candidates_summary.tsv",
    params:
        sets=summary_sets("--target-set "),
        precursors=f"--precursors {OUT / 'precursors/precursors.tsv'}" if PRECURSORS_ON else "",
    log:
        OUT / "logs/report/candidate_summary.log",
    conda:
        "../envs/python.yaml"
    shell:
        "{SH} summary --loci {input.loci} --candidates {input.candidates} {params.sets} "
        "{params.precursors} --out {output} > {log} 2>&1"


rule plot_targets:
    input:
        summary=REPORT / "candidates_summary.tsv",
        module_b=summary_inputs,
        script=RSCRIPTS / "plot_targets.R",
    output:
        REPORT / "targets.pdf",
    params:
        sets=summary_sets(""),
        precursors=OUT / "precursors/precursors.tsv" if PRECURSORS_ON else "-",
    log:
        OUT / "logs/report/plot_targets.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {input.script} {output} {input.summary} {params.precursors} {params.sets} "
        "> {log} 2>&1"


rule summary:
    input:
        REPORT / "candidates_summary.tsv",
        REPORT / "targets.pdf",
