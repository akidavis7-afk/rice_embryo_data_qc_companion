import pandas as pd

from rice_embryo_qc.primer import audit_primers, gc_percent, reverse_complement


def test_sequence_helpers():
    assert gc_percent("ATGC") == 50.0
    assert reverse_complement("ATGCN") == "NGCAT"


def test_duplicate_primer_flag():
    primers = pd.DataFrame(
        [
            ["a", "a_F", "F", "g1", "ATGCGTACGTACGTACGTAC"],
            ["a", "a_R", "R", "g1", "CGTACGTACGTACGTACGTA"],
            ["b", "b_F", "F", "g2", "ATGCGTACGTACGTACGTAC"],
            ["b", "b_R", "R", "g2", "GCGTACGTACGTACGTACGA"],
        ],
        columns=[
            "assay_id",
            "primer_id",
            "direction",
            "target_gene",
            "sequence_5to3",
        ],
    )
    qc, pairs = audit_primers(
        primers,
        min_length=18,
        max_length=25,
        min_gc=20,
        max_gc=80,
        max_homopolymer=4,
        max_pair_tm_spread=10,
    )
    assert int(qc["duplicate_sequence"].sum()) == 2
    assert len(pairs) == 2
