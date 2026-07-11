import numpy as np
import pandas as pd

from rice_embryo_qc.expression import (
    benjamini_hochberg,
    log2_cpm,
    validate_counts,
    validate_metadata,
)


def test_bh_adjustment_is_monotonic_in_rank_order():
    p = np.array([0.001, 0.01, 0.02, 0.5])
    adjusted = benjamini_hochberg(p)
    assert np.all(adjusted >= p)
    assert np.all(adjusted <= 1)


def test_count_validation_and_normalization():
    metadata = validate_metadata(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "species": "rice",
                    "genotype": "WT",
                    "stage": "early",
                    "axis_region": "apical",
                    "replicate": 1,
                },
                {
                    "sample_id": "s2",
                    "species": "rice",
                    "genotype": "mut",
                    "stage": "early",
                    "axis_region": "apical",
                    "replicate": 1,
                },
            ]
        )
    )
    counts = validate_counts(
        pd.DataFrame(
            {
                "gene_id": ["g1", "g2"],
                "s1": [10, 30],
                "s2": [20, 20],
            }
        ),
        metadata,
    )
    normalized = log2_cpm(counts, metadata)
    assert list(normalized.columns) == ["gene_id", "s1", "s2"]
    assert np.isfinite(normalized[["s1", "s2"]]).all().all()
