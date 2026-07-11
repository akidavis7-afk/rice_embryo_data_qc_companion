from __future__ import annotations

from collections import defaultdict

import pandas as pd


PRIMER_REQUIRED = {
    "assay_id",
    "primer_id",
    "direction",
    "target_gene",
    "sequence_5to3",
}


def normalize_sequence(sequence: str) -> str:
    return "".join(str(sequence).upper().split())


def gc_percent(sequence: str) -> float:
    sequence = normalize_sequence(sequence)
    if not sequence:
        return float("nan")
    return round(
        100.0 * sum(base in {"G", "C"} for base in sequence) / len(sequence),
        2,
    )


def wallace_tm(sequence: str) -> float:
    sequence = normalize_sequence(sequence)
    return float(
        2 * (sequence.count("A") + sequence.count("T"))
        + 4 * (sequence.count("G") + sequence.count("C"))
    )


def longest_homopolymer(sequence: str) -> int:
    sequence = normalize_sequence(sequence)
    if not sequence:
        return 0
    longest = current = 1
    for previous, current_base in zip(sequence, sequence[1:]):
        current = current + 1 if current_base == previous else 1
        longest = max(longest, current)
    return longest


def reverse_complement(sequence: str) -> str:
    sequence = normalize_sequence(sequence)
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def terminal_self_complementarity(sequence: str, k: int = 5) -> bool:
    sequence = normalize_sequence(sequence)
    if len(sequence) < k * 2:
        return False
    terminal = sequence[-k:]
    return reverse_complement(terminal) in sequence[:-k]


def audit_primers(
    primers: pd.DataFrame,
    min_length: int,
    max_length: int,
    min_gc: float,
    max_gc: float,
    max_homopolymer: int,
    max_pair_tm_spread: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    missing = PRIMER_REQUIRED.difference(primers.columns)
    if missing:
        raise ValueError(f"Primer table is missing columns: {sorted(missing)}")

    qc = primers.copy()
    qc["sequence"] = qc["sequence_5to3"].map(normalize_sequence)
    qc["valid_dna"] = qc["sequence"].map(
        lambda sequence: bool(sequence) and set(sequence) <= set("ACGTN")
    )
    qc["length_nt"] = qc["sequence"].str.len()
    qc["gc_percent"] = qc["sequence"].map(gc_percent)
    qc["tm_wallace_c"] = qc["sequence"].map(wallace_tm)
    qc["longest_homopolymer"] = qc["sequence"].map(longest_homopolymer)
    qc["three_prime_gc_clamp"] = qc["sequence"].str[-2:].map(
        lambda end: sum(base in {"G", "C"} for base in end)
    )
    qc["terminal_self_complementarity_flag"] = qc["sequence"].map(
        terminal_self_complementarity
    )

    sequence_groups: dict[str, list[str]] = defaultdict(list)
    for primer_id, sequence in zip(qc["primer_id"], qc["sequence"]):
        sequence_groups[sequence].append(primer_id)

    qc["duplicate_sequence"] = qc["sequence"].map(
        lambda sequence: len(sequence_groups[sequence]) > 1
    )
    qc["duplicate_with"] = qc.apply(
        lambda row: ";".join(
            primer_id
            for primer_id in sequence_groups[row["sequence"]]
            if primer_id != row["primer_id"]
        ),
        axis=1,
    )

    qc["length_ok"] = qc["length_nt"].between(min_length, max_length)
    qc["gc_ok"] = qc["gc_percent"].between(min_gc, max_gc)
    qc["homopolymer_ok"] = qc["longest_homopolymer"] <= max_homopolymer
    qc["screening_pass"] = (
        qc["valid_dna"]
        & qc["length_ok"]
        & qc["gc_ok"]
        & qc["homopolymer_ok"]
        & ~qc["terminal_self_complementarity_flag"]
    )

    pairs = (
        qc.groupby(["assay_id", "target_gene"], as_index=False)
        .agg(
            primer_count=("primer_id", "count"),
            primers=("primer_id", lambda values: ";".join(values)),
            min_tm_wallace_c=("tm_wallace_c", "min"),
            max_tm_wallace_c=("tm_wallace_c", "max"),
            all_primers_pass=("screening_pass", "all"),
            duplicate_sequence_present=("duplicate_sequence", "any"),
        )
    )
    pairs["tm_spread_c"] = (
        pairs["max_tm_wallace_c"] - pairs["min_tm_wallace_c"]
    ).round(2)
    pairs["pair_tm_ok"] = pairs["tm_spread_c"] <= max_pair_tm_spread
    pairs["pair_screening_pass"] = (
        (pairs["primer_count"] == 2)
        & pairs["all_primers_pass"]
        & pairs["pair_tm_ok"]
        & ~pairs["duplicate_sequence_present"]
    )
    return qc, pairs
