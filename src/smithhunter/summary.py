"""One row per candidate, joining module A (the locus) and module B (targets, precursor).

Module B ranks targets rather than calling them (see ``targets/ranking.py``), so for each
target set the summary lists the candidate's best-ranked genes next to the few calls the
decoy q-values make. Every module B input is optional: a candidate without them keeps
its module A columns and empty module B columns.

Target sets are given as ``NAME=DIR`` (``results/targets/NAME``). An ``ago`` set has
``targets.tsv`` (seed sites) and, when scored, ``targets_scored.tsv``; a bacterial set has
``targets_scored.tsv`` with one window per gene. Column names carry the set name:
``<set>_genes_with_sites``, ``<set>_genes_called``, ``<set>_best_q``,
``<set>_top_energy`` (genes with ``energy_rank`` <= ``top``, best first) and, in ``ago``
sets, ``<set>_top_sites`` (by ``site_rank``) and ``<set>_top_both`` (genes in the top of
both lists: the first list to read).
"""
from __future__ import annotations

import os

from .seqio import read_fasta, read_tsv, write_tsv

LOCUS_FIELDS = ["genome", "contig", "start", "end", "strand", "rep_sequence", "rep_length",
                "total_count", "samples_passing_rpm", "five_dominant_fraction", "isolation",
                "annotation_class", "annotation_names", "structural", "enrichment"]
PRECURSOR_FIELDS = [("window", "precursor_window"), ("mfe", "precursor_mfe"),
                    ("mfei", "precursor_mfei"), ("pvalue", "precursor_pvalue"),
                    ("single_hairpin", "precursor_single_hairpin"), ("arm", "precursor_arm")]


def candidate_ids(path: str) -> list[str]:
    return [name.split()[0] for name, _ in read_fasta(path)]


def _int(value) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def _float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def top_genes(rows: list[dict], column: str, top: int) -> list[str]:
    """Genes with rank <= top in ``column``, best first (a gene once, at its best rank)."""
    ranked = sorted(((_int(r.get(column)), r["gene"] or r["transcript"]) for r in rows
                     if r.get(column) not in (None, "") and 0 < _int(r.get(column)) <= top))
    seen, out = set(), []
    for _, gene in ranked:
        if gene not in seen:
            seen.add(gene)
            out.append(gene)
    return out


def set_columns(name: str, bacterial: bool) -> list[str]:
    cols = ["genes_with_sites", "genes_called", "best_q", "top_energy"]
    if not bacterial:
        cols += ["top_sites", "top_both"]
    return [f"{name}_{c}" for c in cols]


def summarise_set(name: str, directory: str, top: int) -> tuple[dict[str, dict], bool, bool]:
    """Columns of one target set per candidate, whether it is bacterial, whether scored."""
    scored_path = os.path.join(directory, "targets_scored.tsv")
    sites_path = os.path.join(directory, "targets.tsv")
    scored = read_tsv(scored_path) if os.path.exists(scored_path) else []
    seed = read_tsv(sites_path) if os.path.exists(sites_path) else []
    bacterial = bool(scored) and "windows_q_pass" in scored[0]
    out: dict[str, dict] = {}
    by_cand: dict[str, list[dict]] = {}
    for r in scored:
        by_cand.setdefault(r["candidate"], []).append(r)
    genes_with_sites: dict[str, set] = {}
    for r in seed:
        genes_with_sites.setdefault(r["candidate"], set()).add(r["gene"] or r["transcript"])
    for cid in set(by_cand) | set(genes_with_sites):
        rows = by_cand.get(cid, [])
        called = {r["gene"] or r["transcript"] for r in rows
                  if (_int(r.get("windows_q_pass")) if bacterial else _int(r.get("support"))) > 0}
        qs = [q for q in (_float(r.get("best_intarna_q" if bacterial else "best_q")) for r in rows)
              if q is not None]
        energy = top_genes(rows, "energy_rank", top)
        row = {f"{name}_genes_with_sites": len(genes_with_sites.get(cid, ())) if seed
               else len({r["gene"] or r["transcript"] for r in rows}),
               f"{name}_genes_called": len(called) if rows else "",
               f"{name}_best_q": min(qs) if qs else "",
               f"{name}_top_energy": ";".join(energy)}
        if not bacterial:
            sites = top_genes(rows, "site_rank", top)
            row[f"{name}_top_sites"] = ";".join(sites)
            row[f"{name}_top_both"] = ";".join(g for g in energy if g in set(sites))
        out[cid] = row
    return out, bacterial, bool(scored)


def best_precursors(path: str) -> dict[str, dict]:
    out = {}
    for r in read_tsv(path):
        if str(r.get("best")) in ("1", "True"):
            out[r["candidate"]] = {new: r.get(old, "") for old, new in PRECURSOR_FIELDS}
    return out


def summarise(loci_path: str, candidates_path: str, target_sets: list[tuple[str, str]],
              precursors_path: str = "", top: int = 10) -> tuple[list[dict], list[str]]:
    loci = {r["locus_id"]: r for r in read_tsv(loci_path)}
    ids = candidate_ids(candidates_path)
    columns = ["candidate"] + LOCUS_FIELDS
    per_set = []
    for name, directory in target_sets:
        values, bacterial, _ = summarise_set(name, directory, top)
        per_set.append(values)
        columns += set_columns(name, bacterial)
    precursors = {}
    if precursors_path and os.path.exists(precursors_path):
        precursors = best_precursors(precursors_path)
        columns += [new for _, new in PRECURSOR_FIELDS]
    rows = []
    for cid in ids:
        locus = loci.get(cid, {})
        row = {"candidate": cid, **{f: locus.get(f, "") for f in LOCUS_FIELDS}}
        for values in per_set:
            row.update(values.get(cid, {}))
        row.update(precursors.get(cid, {}))
        rows.append(row)
    return rows, columns


def run(loci_path: str, candidates_path: str, target_sets: list[str], precursors_path: str,
        out_path: str, top: int = 10) -> int:
    sets = []
    for item in target_sets:
        name, sep, directory = item.partition("=")
        if not sep or not name or not directory:
            raise ValueError(f"target set {item!r}: expected NAME=DIR")
        sets.append((name, directory))
    rows, columns = summarise(loci_path, candidates_path, sets, precursors_path, top)
    write_tsv(out_path, rows, columns)
    return len(rows)
