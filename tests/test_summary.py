from smithhunter.seqio import read_tsv, write_tsv
from smithhunter.summary import run


def write(path, rows):
    write_tsv(str(path), rows, list(rows[0]))
    return str(path)


def test_summary_joins_module_a_ranks_calls_and_precursor(tmp_path):
    loci = write(tmp_path / "loci.tsv", [
        {"locus_id": "mito_00001", "genome": "mito", "contig": "c", "start": 10, "end": 40,
         "strand": "+", "rep_sequence": "ACGT", "total_count": 100, "pass": 1},
        {"locus_id": "mito_00002", "genome": "mito", "contig": "c", "start": 90, "end": 120,
         "strand": "-", "rep_sequence": "TTTT", "total_count": 50, "pass": 1}])
    fasta = tmp_path / "candidates.fasta"
    fasta.write_text(">mito_00001 mito|c:10-30(+)\nACGT\n>mito_00002 mito|c:90-110(-)\nTTTT\n")
    host = tmp_path / "host"
    host.mkdir()
    write(host / "targets.tsv", [
        {"candidate": "mito_00001", "transcript": "t1", "gene": "g1"},
        {"candidate": "mito_00001", "transcript": "t2", "gene": "g2"},
        {"candidate": "mito_00001", "transcript": "t3", "gene": "g3"}])
    write(host / "targets_scored.tsv", [
        {"candidate": "mito_00001", "transcript": "t1", "gene": "g1", "support": 1,
         "best_q": 0.01, "energy_rank": 1, "site_rank": 3},
        {"candidate": "mito_00001", "transcript": "t2", "gene": "g2", "support": 0,
         "best_q": 0.4, "energy_rank": 2, "site_rank": 1},
        {"candidate": "mito_00001", "transcript": "t3", "gene": "g3", "support": 0,
         "best_q": "", "energy_rank": 3, "site_rank": 2}])
    bact = tmp_path / "bact"
    bact.mkdir()
    write(bact / "targets_scored.tsv", [
        {"candidate": "mito_00002", "transcript": "b1", "gene": "b1", "best_intarna_q": 0.2,
         "windows_q_pass": 0, "energy_rank": 1}])
    prec = write(tmp_path / "precursors.tsv", [
        {"candidate": "mito_00001", "window": "3p", "mfe": -20, "mfei": 0.9, "pvalue": 0.01,
         "single_hairpin": 1, "arm": "5p", "best": 1},
        {"candidate": "mito_00001", "window": "5p", "mfe": -5, "mfei": 0.2, "pvalue": 0.5,
         "single_hairpin": 0, "arm": "NA", "best": 0}])
    out = tmp_path / "summary.tsv"
    n = run(loci, str(fasta), [f"host={host}", f"bact={bact}"], prec, str(out), top=2)
    rows = {r["candidate"]: r for r in read_tsv(str(out))}
    assert n == 2
    a = rows["mito_00001"]
    assert a["total_count"] == "100" and a["host_genes_with_sites"] == "3"
    assert a["host_genes_called"] == "1" and a["host_best_q"] == "0.01"
    assert a["host_top_energy"] == "g1;g2" and a["host_top_sites"] == "g2;g3"
    assert a["host_top_both"] == "g2"
    assert a["precursor_window"] == "3p" and a["precursor_pvalue"] == "0.01"
    assert a["bact_top_energy"] == ""
    b = rows["mito_00002"]
    assert b["bact_top_energy"] == "b1" and b["bact_genes_called"] == "0"
    assert b["host_genes_with_sites"] == "" and "bact_top_sites" not in b
