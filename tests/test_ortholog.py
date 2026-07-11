import pandas as pd

from rice_embryo_qc.ortholog import audit_orthologs


def test_missing_species_is_reported():
    frame = pd.DataFrame(
        [
            ["og1", "rice", "r1", 90, 100],
            ["og1", "maize", "m1", 70, 90],
        ],
        columns=[
            "ortholog_group",
            "species",
            "gene_id",
            "identity_percent",
            "query_coverage_percent",
        ],
    )
    _, groups = audit_orthologs(
        frame,
        expected_species=["rice", "maize", "brachypodium"],
        min_identity_percent=50,
        min_query_coverage_percent=75,
    )
    assert groups.iloc[0]["missing_species"] == "brachypodium"
    assert not bool(groups.iloc[0]["group_pass"])
