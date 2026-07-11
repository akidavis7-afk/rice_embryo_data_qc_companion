from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_pca(
    scores: pd.DataFrame,
    variance: pd.DataFrame,
    output_path: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(9, 6))
    for label, group in scores.groupby("genotype", sort=True):
        ax.scatter(group["PC1"], group["PC2"], label=label, s=55)
        for _, row in group.iterrows():
            ax.annotate(
                f"{row['stage'][:3]}-{row['axis_region'][:3]}",
                (row["PC1"], row["PC2"]),
                fontsize=6,
                alpha=0.7,
            )

    pc1 = 100 * float(
        variance.loc[variance["component"] == "PC1", "explained_variance_ratio"].iloc[0]
    )
    pc2 = 100 * float(
        variance.loc[variance["component"] == "PC2", "explained_variance_ratio"].iloc[0]
    )
    ax.set_xlabel(f"PC1 ({pc1:.1f}%)")
    ax.set_ylabel(f"PC2 ({pc2:.1f}%)")
    ax.set_title("Synthetic rice embryo expression-matrix PCA")
    ax.legend()
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_marker_heatmap(
    normalized: pd.DataFrame,
    metadata: pd.DataFrame,
    marker_genes: list[str],
    output_path: Path,
) -> None:
    available = [
        gene for gene in marker_genes if gene in set(normalized["gene_id"])
    ]
    sample_order = (
        metadata.sort_values(
            ["genotype", "stage", "axis_region", "replicate"]
        )["sample_id"]
        .tolist()
    )
    matrix = (
        normalized.set_index("gene_id")
        .loc[available, sample_order]
        .to_numpy(dtype=float)
    )
    row_mean = matrix.mean(axis=1, keepdims=True)
    row_std = matrix.std(axis=1, keepdims=True)
    row_std[row_std == 0] = 1
    z = (matrix - row_mean) / row_std

    fig, ax = plt.subplots(figsize=(12, 5))
    image = ax.imshow(z, aspect="auto", interpolation="nearest")
    ax.set_yticks(np.arange(len(available)))
    ax.set_yticklabels(available)
    ax.set_xticks(np.arange(len(sample_order)))
    ax.set_xticklabels(sample_order, rotation=90, fontsize=6)
    ax.set_title("Illustrative marker-gene heatmap (row z-scores)")
    fig.colorbar(image, ax=ax, label="Row z-score")
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_volcano(
    differential: pd.DataFrame,
    output_path: Path,
) -> None:
    x = differential["log2_expression_difference"].to_numpy(dtype=float)
    fdr = differential["fdr_bh"].fillna(1.0).clip(lower=1e-300)
    y = -np.log10(fdr.to_numpy(dtype=float))

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(x, y, s=18, alpha=0.65)
    ax.axvline(-1.0, linestyle="--", linewidth=1)
    ax.axvline(1.0, linestyle="--", linewidth=1)
    ax.axhline(-np.log10(0.05), linestyle="--", linewidth=1)

    for _, row in differential.head(8).iterrows():
        ax.annotate(
            row["gene_id"],
            (row["log2_expression_difference"], -np.log10(max(row["fdr_bh"], 1e-300))),
            fontsize=7,
        )

    ax.set_xlabel("Mean log2-expression difference")
    ax.set_ylabel("-log10(BH FDR)")
    ax.set_title("Synthetic mutant-versus-WT marker screen")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)
