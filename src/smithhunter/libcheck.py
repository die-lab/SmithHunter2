"""Library sanity checks: untrimmed adapters and libraries with no reads in the length window.

A library whose 3' adapter was not removed keeps its reads at full sequencing length, outside
the small RNA length window. Nothing maps, and the run ends cleanly with an empty
``loci.tsv`` that reads as "no small RNAs here". This happens when the adapter is not the one
in the config and fastp autodetection misses it (e.g. the old ``CTGTAGGCACCATCAAT`` linker),
or when an extra fastp option drops most reads (``--length_limit``).

``collapse`` therefore compares, for each sample, the reads kept in the length window with the
reads that entered fastp, and fails (or warns, ``trimming.low_kept: warn``) below
``trimming.min_kept_fraction``. It also looks for known 3' adapters in the reads outside the
window, so the error says which adapter to set. ``detect-adapter`` runs the same panel on raw
FASTQ files: an explicit step, run before configuring a study; nothing is changed for you.
"""

from __future__ import annotations

import json
from collections import Counter
from typing import Iterable

# Known small RNA 3' adapters (as they appear at the 3' end of the read). Names are the
# usual labels; detection only uses the sequence. Add an adapter here if a study uses
# another kit (the first PROBE bases must be unique to it).
ADAPTER_PANEL: list[tuple[str, str]] = [
    ("Illumina TruSeq small RNA (RA3) / NEXTflex", "TGGAATTCTCGGGTGCCAAGG"),
    ("Illumina universal / NEBNext small RNA", "AGATCGGAAGAGCACACGTCT"),
    ("QIAseq miRNA", "AACTGTAGGCACCATCAAT"),
    ("miRNA cloning linker 1 (early Illumina, 'v1.5')", "CTGTAGGCACCATCAAT"),
    ("Illumina small RNA v1.0", "TCGTATGCCGTCTTCTGCTTG"),
    ("Illumina small RNA v1.5 (ATCTCGTATG...)", "ATCTCGTATGCCGTCTTCTGCTTG"),
    ("BGISEQ / MGI small RNA", "AGTCGGAGGCCAAGCGGTCTTAGG"),
    ("poly(A) (SMARTer smRNA, polyadenylation kits)", "AAAAAAAAAAAAAAAAAAAA"),
]
PROBE = 10                 # adapter prefix searched in the read
DEFAULT_SAMPLE_READS = 200_000
DEFAULT_MIN_ADAPTER_FRACTION = 0.2
DEFAULT_MIN_KEPT_FRACTION = 0.05


def detect_adapters(sequences: Iterable[str], panel=ADAPTER_PANEL, probe: int = PROBE,
                    max_reads: int = DEFAULT_SAMPLE_READS) -> tuple[int, list[dict]]:
    """Count reads holding each adapter prefix. Returns (reads scanned, rows best first).

    A read counts for an adapter when the first ``probe`` bases of the adapter occur anywhere
    in it (a 10-mer occurs by chance in a 50 nt read with probability ~4e-5).
    """
    probes = [(name, seq, seq[:probe]) for name, seq in panel]
    hits = Counter()
    n = 0
    for seq in sequences:
        if n >= max_reads:
            break
        n += 1
        seq = seq.upper()
        for name, _, p in probes:
            if p in seq:
                hits[name] += 1
    rows = [{"adapter": name, "sequence": seq, "reads": hits[name],
             "fraction": hits[name] / n if n else 0.0} for name, seq, _ in probes]
    rows.sort(key=lambda r: -r["reads"])
    return n, rows


def best_adapter(rows: list[dict], min_fraction: float = DEFAULT_MIN_ADAPTER_FRACTION):
    """The adapter to use, or None if none reaches ``min_fraction``.

    When one panel adapter contains another (QIAseq contains the cloning linker), reads of the
    longer one also hit the shorter one; the longer adapter is chosen when it has at least 90%
    of the shorter one's reads, since trimming at the shorter one would leave bases on the read.
    """
    ok = [r for r in rows if r["fraction"] >= min_fraction]
    if not ok:
        return None
    top = max(ok, key=lambda r: r["reads"])
    for r in ok:
        if (r is not top and top["sequence"] in r["sequence"]
                and len(r["sequence"]) > len(top["sequence"]) and r["reads"] >= 0.9 * top["reads"]):
            top = r
    return top


def fastp_input_reads(path: str) -> int:
    """Reads (R1) that entered fastp, from its JSON report."""
    with open(path) as fh:
        return int(json.load(fh)["read1_before_filtering"]["total_reads"])


def modal_length(lengths: Counter) -> int | str:
    return max(lengths.items(), key=lambda kv: (kv[1], -kv[0]))[0] if lengths else "NA"


def check_libraries(stats: list[dict], diagnostics: dict, raw_reads: dict[str, int] | None,
                    min_length: int, max_length: int,
                    min_kept_fraction: float = DEFAULT_MIN_KEPT_FRACTION) -> list[str]:
    """Add check columns to ``stats`` (in place) and return a message per flagged sample.

    Columns: ``raw_reads`` (reads into fastp, or reads after trimming when no fastp report is
    given), ``kept_fraction`` (reads in the length window / raw_reads), ``modal_length``
    (most common length after trimming), ``adapter_found`` (panel adapter found in the reads
    outside the window, if any) and ``flag`` (``ok`` or ``low_kept``).
    """
    messages = []
    for row in stats:
        name = row["sample"]
        diag = diagnostics.get(name, {})
        raw = (raw_reads or {}).get(name, row["reads_in"])
        frac = row["reads_kept"] / raw if raw else 0.0
        row["raw_reads"] = raw
        row["kept_fraction"] = f"{frac:.4f}"
        row["modal_length"] = modal_length(diag.get("lengths", Counter()))
        outside = diag.get("outside", [])
        scanned, rows = detect_adapters(outside) if outside else (0, [])
        found = best_adapter(rows) if rows else None
        row["adapter_found"] = f"{found['sequence']} ({found['fraction']:.0%})" if found else ""
        row["flag"] = "ok" if frac >= min_kept_fraction else "low_kept"
        if row["flag"] == "ok":
            continue
        msg = (f"sample {name}: {row['reads_kept']} of {raw} reads ({frac:.1%}) are "
               f"{min_length}-{max_length} nt after trimming (minimum "
               f"{min_kept_fraction:.0%}); {row['reads_in']} reads left fastp, most common "
               f"length {row['modal_length']} nt.")
        if found:
            msg += (f" {found['fraction']:.0%} of the {scanned} reads outside the window carry "
                    f"the 3' adapter {found['sequence']} ({found['adapter']}): set "
                    f"trimming.adapter_r1: {found['sequence']}")
        elif row["reads_in"] < 0.5 * raw:
            msg += (" fastp removed most reads: check trimming.extra (e.g. --length_limit) and "
                    "the fastp report")
        else:
            msg += (" No known adapter found: run `python -m smithhunter detect-adapter` on the "
                    "raw FASTQ, check the fastp report, or set trimming.adapter_r1")
        messages.append(msg)
    return messages
