"""Ranks of the scored genes of each candidate.

Module B ranks targets; it does not call them. On real positive controls the site-level
q-values almost never reach the FDR on true targets (2 supported sites in 1.7M on the
miRNA reporter control) and the best energy ranks validated genes about as well as the
number of seed sites (reporter control: AUC 0.79 by energy, 0.80 by site count; miRNA
transfection control: about 0.67 for both). So every target table carries the rank of the gene by energy and, where it
applies, by site count: read the top of the ranking, with the site-count rank as the
baseline.
"""

from __future__ import annotations

from collections import defaultdict


def competition_ranks(values: list[float]) -> list[int]:
    """1 for the best (lowest) value; ties share the best rank of the group (1, 2, 2, 4)."""
    order = sorted(values)
    first = {}
    for i, v in enumerate(order, 1):
        first.setdefault(v, i)
    return [first[v] for v in values]


def add_ranks(rows: list[dict], energy_column: str, site_count: bool = True) -> None:
    """Rank the scored genes of each candidate (in place).

    ``energy_rank``: by ``energy_column``, the best energy of the gene (1 = strongest),
    ``site_rank`` (with ``site_count``): by the number of scored seed sites (1 = most sites), the
    baseline the energy has to beat. Percentiles are rank / genes * 100 among the genes
    of the candidate that have at least one scored site (genes without a site are not in
    the table), so a low percentile is a good one."""
    col = energy_column
    by_cand: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_cand[r["candidate"]].append(r)
    for group in by_cand.values():
        n = len(group)
        energies = [r[col] if r[col] not in ("", None) else float("inf") for r in group]
        for r, k in zip(group, competition_ranks(energies)):
            r["energy_rank"] = k if r[col] not in ("", None) else ""
            r["energy_percentile"] = round(100.0 * k / n, 2) if r[col] not in ("", None) else ""
        if site_count:
            for r, k in zip(group, competition_ranks([-r["scored_sites"] for r in group])):
                r["site_rank"] = k
                r["site_percentile"] = round(100.0 * k / n, 2)
        for r in group:
            r["genes_ranked"] = n
