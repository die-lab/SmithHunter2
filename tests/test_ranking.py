from smithhunter.targets.ranking import add_ranks, competition_ranks


def test_competition_ranks_share_the_best_rank_of_ties():
    assert competition_ranks([-5.0, -9.0, -5.0, 0.0]) == [2, 1, 2, 4]


def test_ranks_are_per_candidate_and_missing_energy_is_unranked():
    rows = [
        {"candidate": "a", "best_intarna_E": -20.0, "scored_sites": 1},
        {"candidate": "a", "best_intarna_E": -10.0, "scored_sites": 3},
        {"candidate": "a", "best_intarna_E": "", "scored_sites": 2},
        {"candidate": "b", "best_intarna_E": -1.0, "scored_sites": 1},
    ]
    add_ranks(rows, "best_intarna_E")
    a = rows[:3]
    assert [r["energy_rank"] for r in a] == [1, 2, ""]
    assert [r["energy_percentile"] for r in a] == [33.33, 66.67, ""]
    assert [r["site_rank"] for r in a] == [3, 1, 2]
    assert all(r["genes_ranked"] == 3 for r in a)
    assert rows[3]["energy_rank"] == 1 and rows[3]["genes_ranked"] == 1


def test_bacterial_tables_have_no_site_rank():
    rows = [{"candidate": "a", "best_intarna_E": -3.0, "scored_sites": 1}]
    add_ranks(rows, "best_intarna_E", site_count=False)
    assert "site_rank" not in rows[0] and rows[0]["energy_rank"] == 1
