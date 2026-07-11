from __future__ import annotations

import pandas as pd


ORTHOLOG_REQUIRED = {
    "ortholog_group",
    "species",
    "gene_id",
    "identity_percent",
    "query_coverage_percent",
}


def audit_orthologs(
    orthologs: pd.DataFrame,
    expected_species: list[str],
    min_identity_percent: float,
    min_query_coverage_percent: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    missing = ORTHOLOG_REQUIRED.difference(orthologs.columns)
    if missing:
        raise ValueError(f"Ortholog table is missing columns: {sorted(missing)}")

    clean = orthologs.copy()
    clean["identity_percent"] = pd.to_numeric(
        clean["identity_percent"],
        errors="raise",
    )
    clean["query_coverage_percent"] = pd.to_numeric(
        clean["query_coverage_percent"],
        errors="raise",
    )
    clean["duplicate_species_in_group"] = clean.duplicated(
        ["ortholog_group", "species"],
        keep=False,
    )
    clean["identity_ok"] = (
        clean["identity_percent"] >= min_identity_percent
    )
    clean["coverage_ok"] = (
        clean["query_coverage_percent"] >= min_query_coverage_percent
    )
    clean["record_pass"] = (
        clean["identity_ok"]
        & clean["coverage_ok"]
        & ~clean["duplicate_species_in_group"]
    )

    records = []
    expected = set(expected_species)
    for ortholog_group, group in clean.groupby("ortholog_group", sort=True):
        observed = set(group["species"])
        missing_species = sorted(expected.difference(observed))
        unexpected_species = sorted(observed.difference(expected))
        records.append(
            {
                "ortholog_group": ortholog_group,
                "record_count": len(group),
                "observed_species_count": len(observed),
                "missing_species": ";".join(missing_species),
                "unexpected_species": ";".join(unexpected_species),
                "duplicate_species_present": bool(
                    group["duplicate_species_in_group"].any()
                ),
                "minimum_identity_percent": round(
                    float(group["identity_percent"].min()),
                    2,
                ),
                "minimum_query_coverage_percent": round(
                    float(group["query_coverage_percent"].min()),
                    2,
                ),
                "group_pass": bool(
                    not missing_species
                    and not unexpected_species
                    and group["record_pass"].all()
                ),
            }
        )

    return clean, pd.DataFrame(records)
