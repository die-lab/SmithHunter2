"""Guard against untrimmed libraries and the adapter panel (libcheck.py, collapse --fastp)."""

import gzip
import json
import random

import pytest

from smithhunter.cli import main
from smithhunter.libcheck import best_adapter, detect_adapters
from smithhunter.seqio import read_tsv

LINKER = "CTGTAGGCACCATCAAT"          # the adapter of SRP068726 (Plodia)
TRUSEQ = "TGGAATTCTCGGGTGCCAAGG"
QIASEQ = "AACTGTAGGCACCATCAAT"


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def untrimmed(rng, adapter, n, length=50):
    """Reads of a 22 nt insert followed by an adapter, cut at the sequencing length."""
    return [(rand_seq(rng, 22) + adapter + rand_seq(rng, length))[:length] for _ in range(n)]


def write_fastq(path, seqs):
    with gzip.open(path, "wt") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def write_fastp(path, reads):
    path.write_text(json.dumps({"read1_before_filtering": {"total_reads": reads},
                                "summary": {"fastp_version": "0.23.4"}}))


def run_collapse(tmp_path, seqs, raw=None, extra=()):
    fq = tmp_path / "s1.fq.gz"
    write_fastq(fq, seqs)
    args = ["collapse", "--sample", f"s1={fq}", "--min-length", "18", "--max-length", "34",
            "--fasta", str(tmp_path / "u.fa"), "--counts", str(tmp_path / "c.tsv.gz"),
            "--libraries", str(tmp_path / "lib.tsv")]
    if raw is not None:
        write_fastp(tmp_path / "s1.json", raw)
        args += ["--fastp", str(tmp_path / "s1.json")]
    main(args + list(extra))
    return read_tsv(str(tmp_path / "lib.tsv"))[0]


def test_detects_the_linker_of_an_untrimmed_library():
    rng = random.Random(1)
    reads = untrimmed(rng, LINKER, 950) + [rand_seq(rng, 50) for _ in range(50)]
    n, rows = detect_adapters(reads)
    assert n == 1000
    best = best_adapter(rows)
    assert best["sequence"] == LINKER and best["fraction"] == pytest.approx(0.95)


def test_prefers_the_longer_adapter_that_contains_another():
    rng = random.Random(2)
    _, rows = detect_adapters(untrimmed(rng, QIASEQ, 500))
    assert best_adapter(rows)["sequence"] == QIASEQ


def test_no_adapter_in_random_reads():
    rng = random.Random(3)
    _, rows = detect_adapters([rand_seq(rng, 50) for _ in range(2000)])
    assert best_adapter(rows) is None


def test_untrimmed_library_stops_the_run_and_names_the_adapter(tmp_path, capsys):
    rng = random.Random(4)
    with pytest.raises(SystemExit) as exc:
        run_collapse(tmp_path, untrimmed(rng, LINKER, 500), raw=500)
    assert "untrimmed library does not end as an empty result" in str(exc.value)
    err = capsys.readouterr().err
    assert "0 of 500 reads (0.0%)" in err
    assert "most common length 50 nt" in err
    assert f"trimming.adapter_r1: {LINKER}" in err


def test_warn_mode_goes_on_and_flags_the_sample(tmp_path, capsys):
    rng = random.Random(5)
    row = run_collapse(tmp_path, untrimmed(rng, LINKER, 300), raw=300,
                       extra=["--on-low-kept", "warn"])
    assert row["flag"] == "low_kept"
    assert row["kept_fraction"] == "0.0000"
    assert row["modal_length"] == "50"
    assert row["adapter_found"].startswith(LINKER)
    assert "WARNING" in capsys.readouterr().err


def test_trimmed_library_passes(tmp_path):
    rng = random.Random(6)
    seqs = [rand_seq(rng, rng.randint(19, 24)) for _ in range(300)] + untrimmed(rng, TRUSEQ, 20)
    row = run_collapse(tmp_path, seqs, raw=400)
    assert row["flag"] == "ok"
    assert row["raw_reads"] == "400"
    assert float(row["kept_fraction"]) == pytest.approx(0.75)


def test_fastp_dropping_reads_is_caught_against_the_raw_count(tmp_path, capsys):
    """--length_limit-like losses: few reads leave fastp, all of them in the window."""
    rng = random.Random(7)
    with pytest.raises(SystemExit):
        run_collapse(tmp_path, [rand_seq(rng, 21) for _ in range(30)], raw=10_000)
    assert "fastp removed most reads" in capsys.readouterr().err


def test_without_fastp_reports_the_trimmed_reads_are_the_reference(tmp_path):
    rng = random.Random(8)
    row = run_collapse(tmp_path, [rand_seq(rng, 21) for _ in range(30)])
    assert row["raw_reads"] == "30" and row["flag"] == "ok"


def test_adapter_in_a_minority_of_reads_is_still_named(tmp_path, capsys):
    """SRP424029-like: TruSeq in 41% of the reads, the rest are long inserts that never reach
    the adapter. The guard rests on the kept fraction; the panel only names the fix."""
    rng = random.Random(9)
    seqs = untrimmed(rng, TRUSEQ, 410) + [rand_seq(rng, 50) for _ in range(590)]
    with pytest.raises(SystemExit):
        run_collapse(tmp_path, seqs, raw=1000)
    err = capsys.readouterr().err
    assert "0 of 1000 reads (0.0%)" in err
    assert f"41% of the 1000 reads outside the window carry the 3' adapter {TRUSEQ}" in err


def test_flagged_control_libraries_are_refused_by_discover(tmp_path):
    """SRP301697-like: the control libraries are long-RNA libraries (0% in the window). Kept
    with trimming.low_kept: warn, they would make every enrichment ~0; discover refuses them."""
    from test_structural import inputs

    from smithhunter.loci import discover
    alignments, counts, libs, genomes, contigs = inputs(tmp_path)
    args = (alignments, counts, libs, genomes, contigs)
    groups = {"s1": "infected", "s2": "tet"}
    open(libs, "w").write("sample\treads_in\treads_kept\tflag\n"
                          "s1\t200\t101\tok\ns2\t200\t100\tok\n")
    discover(*args, min_rpm=5, groups=groups, control_group="tet")            # all ok: runs
    open(libs, "w").write("sample\treads_in\treads_kept\tflag\n"
                          "s1\t200\t101\tok\ns2\t200\t100\tlow_kept\n")
    with pytest.raises(ValueError, match="enrichment over the controls would be meaningless"):
        discover(*args, min_rpm=5, groups=groups, control_group="tet")
    # a whole non-control group flagged is refused too
    with pytest.raises(ValueError, match="group 'b': every sample"):
        discover(*args, min_rpm=5, groups={"s1": "a", "s2": "b"}, min_samples_scope="group")
    # without groups the per-sample flag is left to collapse (warn mode chosen by the user)
    discover(*args, min_rpm=5)
