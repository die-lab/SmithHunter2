"""How different the reads of a locus are from each other (report only, no filter).

``rep_fraction``: share of the locus reads that are the representative sequence.
``isoforms_eff``: effective number of distinct sequences, exp(Shannon entropy) of their
shares (1 = one sequence; a locus split evenly between k sequences gives k).
``length_iqr``: interquartile range of the read lengths in nt, weighted by reads.

A precisely processed small RNA has a high ``rep_fraction`` and few isoforms; degradation
fragments spread over many sequences and lengths. Sequencing errors and non-templated tails
count as distinct sequences, so deep loci have a floor of isoforms above 1. Reads shared with
another locus count with their weight (multimap ``fractional``).
"""
from __future__ import annotations

import math


def weighted_quantile(pairs: list[tuple[float, float]], q: float) -> float:
    """Smallest value whose cumulative weight reaches share ``q`` of (value, weight) pairs."""
    pairs = sorted(p for p in pairs if p[1] > 0)
    total = sum(w for _, w in pairs)
    if not pairs:
        return 0.0
    run = 0.0
    for value, w in pairs:
        run += w
        if run >= q * total - 1e-9:
            return value
    return pairs[-1][0]


def sequence_diversity(per_read: dict[str, float], sequences: dict[str, str]) -> dict[str, float]:
    """rep_fraction, isoforms_eff and length_iqr of reads {read id: weighted count}."""
    total = sum(w for w in per_read.values() if w > 0)
    if total <= 0:
        return {"rep_fraction": 0.0, "isoforms_eff": 0.0, "length_iqr": 0}
    shares = [w / total for w in per_read.values() if w > 0]
    entropy = -sum(p * math.log(p) for p in shares)
    lengths = [(len(sequences[r]), w) for r, w in per_read.items()]
    return {"rep_fraction": max(shares), "isoforms_eff": math.exp(entropy),
            "length_iqr": weighted_quantile(lengths, 0.75) - weighted_quantile(lengths, 0.25)}
