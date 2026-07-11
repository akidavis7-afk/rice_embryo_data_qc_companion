from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


METADATA_REQUIRED = {
    "sample_id",
    "species",
    "genotype",
    "stage",
    "axis_region",
    "replicate",
}


def validate_metadata(metadata: pd.DataFrame) -> pd.DataFrame:
    missing = METADATA_REQUIRED.difference(metadata.columns)
    if missing:
        raise ValueError(f"Metadata is missing columns: {sorted(missing)}")
    if metadata.empty:
        raise ValueError("Metadata table is empty.")
    if metadata["sample_id"].isna().any():
        raise ValueError("sample_id contains missing values.")
    if metadata["sample_id"].duplicated().any():
        duplicates = metadata.loc[metadata["sample_id"].duplicated(), "sample_id"].tolist()
        raise ValueError(f"Duplicate sample_id values: {duplicates}")

    clean = metadata.copy()
    clean["sample_id"] = clean["sample_id"].astype(str)
    clean["replicate"] = clean["replicate"].astype(str)
    for column in ["species", "genotype", "stage", "axis_region"]:
        clean[column] = clean[column].astype(str).str.strip()
        if (clean[column] == "").any():
            raise ValueError(f"Metadata column '{column}' contains blank values.")
    return clean


def validate_counts(counts: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    required = {"gene_id", *metadata["sample_id"].tolist()}
    missing = required.difference(counts.columns)
    if missing:
        raise ValueError(f"Count matrix is missing columns: {sorted(missing)}")
    if counts["gene_id"].duplicated().any():
        raise ValueError("gene_id values must be unique.")

    clean = counts[["gene_id", *metadata["sample_id"].tolist()]].copy()
    sample_columns = metadata["sample_id"].tolist()

    for column in sample_columns:
        clean[column] = pd.to_numeric(clean[column], errors="raise")
    if (clean[sample_columns] < 0).any().any():
        raise ValueError("Count matrix contains negative values.")
    if clean[sample_columns].isna().any().any():
        raise ValueError("Count matrix contains missing values.")
    return clean


def sample_qc(counts: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    sample_columns = metadata["sample_id"].tolist()
    records = []
    for sample_id in sample_columns:
        values = counts[sample_id].to_numpy(dtype=float)
        records.append(
            {
                "sample_id": sample_id,
                "library_size": int(values.sum()),
                "detected_genes": int((values > 0).sum()),
                "zero_fraction": round(float((values == 0).mean()), 4),
                "max_gene_fraction": round(
                    float(values.max() / values.sum()) if values.sum() else 0.0,
                    4,
                ),
            }
        )
    return metadata.merge(pd.DataFrame(records), on="sample_id", how="left")


def log2_cpm(counts: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    sample_columns = metadata["sample_id"].tolist()
    matrix = counts[sample_columns].to_numpy(dtype=float)
    library_sizes = matrix.sum(axis=0)
    if (library_sizes <= 0).any():
        bad = [sample_columns[i] for i, value in enumerate(library_sizes) if value <= 0]
        raise ValueError(f"Samples with zero library size: {bad}")
    cpm = matrix / library_sizes * 1_000_000.0
    transformed = np.log2(cpm + 1.0)

    result = pd.DataFrame(transformed, columns=sample_columns)
    result.insert(0, "gene_id", counts["gene_id"].to_numpy())
    return result


def pca_scores(
    normalized: pd.DataFrame,
    metadata: pd.DataFrame,
    components: int = 3,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    sample_columns = metadata["sample_id"].tolist()
    matrix = normalized[sample_columns].to_numpy(dtype=float).T
    matrix = matrix - matrix.mean(axis=0, keepdims=True)

    u, singular_values, _ = np.linalg.svd(matrix, full_matrices=False)
    components = min(components, u.shape[1])
    scores = u[:, :components] * singular_values[:components]

    total_variance = float(np.sum(singular_values**2))
    ratios = (
        (singular_values[:components] ** 2) / total_variance
        if total_variance > 0
        else np.zeros(components)
    )

    score_frame = metadata.copy()
    for index in range(components):
        score_frame[f"PC{index + 1}"] = scores[:, index]

    variance_frame = pd.DataFrame(
        {
            "component": [f"PC{i + 1}" for i in range(components)],
            "explained_variance_ratio": ratios,
        }
    )
    return score_frame, variance_frame


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    p_values = np.asarray(p_values, dtype=float)
    result = np.full_like(p_values, np.nan, dtype=float)
    finite = np.isfinite(p_values)
    if not finite.any():
        return result

    finite_values = p_values[finite]
    order = np.argsort(finite_values)
    ranked = finite_values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)

    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    result[finite] = restored
    return result


def differential_markers(
    normalized: pd.DataFrame,
    metadata: pd.DataFrame,
    group_column: str,
    group_a: str,
    group_b: str,
    filters: dict[str, str] | None = None,
) -> pd.DataFrame:
    if group_column not in metadata.columns:
        raise ValueError(f"Unknown group column: {group_column}")

    selected = metadata.copy()
    for column, value in (filters or {}).items():
        if column not in selected.columns:
            raise ValueError(f"Unknown filter column: {column}")
        selected = selected.loc[selected[column] == value]

    a_samples = selected.loc[selected[group_column] == group_a, "sample_id"].tolist()
    b_samples = selected.loc[selected[group_column] == group_b, "sample_id"].tolist()
    if len(a_samples) < 2 or len(b_samples) < 2:
        raise ValueError("Each differential-expression group needs at least two samples.")

    a = normalized[a_samples].to_numpy(dtype=float)
    b = normalized[b_samples].to_numpy(dtype=float)
    statistic, p_value = ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")

    result = pd.DataFrame(
        {
            "gene_id": normalized["gene_id"],
            f"mean_{group_a}": a.mean(axis=1),
            f"mean_{group_b}": b.mean(axis=1),
            "log2_expression_difference": a.mean(axis=1) - b.mean(axis=1),
            "welch_t": statistic,
            "p_value": p_value,
        }
    )
    result["fdr_bh"] = benjamini_hochberg(result["p_value"].to_numpy())
    result["abs_difference"] = result["log2_expression_difference"].abs()
    return result.sort_values(
        ["fdr_bh", "abs_difference"],
        ascending=[True, False],
        na_position="last",
    ).reset_index(drop=True)


def replicate_qc(metadata: pd.DataFrame, minimum_replicates: int) -> pd.DataFrame:
    group_columns = ["species", "genotype", "stage", "axis_region"]
    summary = (
        metadata.groupby(group_columns, as_index=False)
        .agg(
            sample_count=("sample_id", "count"),
            samples=("sample_id", lambda values: ";".join(sorted(values))),
        )
        .sort_values(group_columns)
    )
    summary["meets_minimum_replicates"] = (
        summary["sample_count"] >= minimum_replicates
    )
    return summary
