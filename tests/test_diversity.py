import math

from smithhunter.diversity import sequence_diversity, weighted_quantile


def test_one_sequence_is_one_isoform():
    d = sequence_diversity({"r1": 10.0}, {"r1": "A" * 22})
    assert d == {"rep_fraction": 1.0, "isoforms_eff": 1.0, "length_iqr": 0}


def test_even_split_gives_k_isoforms_and_length_spread():
    reads = {"a": 5.0, "b": 5.0, "c": 5.0, "d": 5.0}
    seqs = {"a": "A" * 20, "b": "A" * 21, "c": "A" * 22, "d": "A" * 23}
    d = sequence_diversity(reads, seqs)
    assert math.isclose(d["isoforms_eff"], 4.0)
    assert d["rep_fraction"] == 0.25
    assert d["length_iqr"] == 22 - 20


def test_dominant_sequence_with_a_tail_of_rare_variants():
    reads = {"rep": 90.0, **{f"v{i}": 1.0 for i in range(10)}}
    seqs = {r: "A" * 22 for r in reads}
    d = sequence_diversity(reads, seqs)
    assert d["rep_fraction"] == 0.9 and 1.7 < d["isoforms_eff"] < 1.8


def test_weighted_quantile_and_empty_locus():
    assert weighted_quantile([(20, 1), (30, 3)], 0.25) == 20
    assert weighted_quantile([(20, 1), (30, 3)], 0.5) == 30
    assert sequence_diversity({}, {})["isoforms_eff"] == 0.0
