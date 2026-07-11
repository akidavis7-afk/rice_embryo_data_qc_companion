from __future__ import annotations

from pathlib import Path

import pandas as pd
import yaml

from .expression import (
    differential_markers,
    log2_cpm,
    pca_scores,
    replicate_qc,
    sample_qc,
    validate_counts,
    validate_metadata,
)
from .ortholog import audit_orthologs
from .plots import plot_marker_heatmap, plot_pca, plot_volcano
from .primer import audit_primers


def load_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError("Configuration must be a YAML mapping.")
    return config


def write_report(
    output_path: Path,
    metadata: pd.DataFrame,
    sample_qc_frame: pd.DataFrame,
    replicate_frame: pd.DataFrame,
    differential: pd.DataFrame,
    primer_qc: pd.DataFrame,
    primer_pairs: pd.DataFrame,
    ortholog_groups: pd.DataFrame,
) -> None:
    significant = differential.loc[
        (differential["fdr_bh"] < 0.05)
        & (differential["abs_difference"] >= 1.0)
    ]

    lines = [
        "# Rice embryo data-QC companion report",
        "",
        "The bundled input is synthetic demonstration data.",
        "This project is a portfolio companion, not a reproduction of a published study.",
        "",
        "## Summary",
        "",
        f"- Samples checked: **{metadata['sample_id'].nunique()}**",
        f"- Species represented in expression metadata: **{metadata['species'].nunique()}**",
        f"- Replicate groups below the configured minimum: **{int((~replicate_frame['meets_minimum_replicates']).sum())}**",
        f"- Marker-screen hits at FDR < 0.05 and |difference| >= 1: **{len(significant)}**",
        f"- Primer records requiring review: **{int((~primer_qc['screening_pass']).sum())}**",
        f"- Primer pairs requiring review: **{int((~primer_pairs['pair_screening_pass']).sum())}**",
        f"- Ortholog groups requiring review: **{int((~ortholog_groups['group_pass']).sum())}**",
        "",
        "## Sample QC",
        "",
        sample_qc_frame[
            [
                "sample_id",
                "genotype",
                "stage",
                "axis_region",
                "library_size",
                "detected_genes",
                "zero_fraction",
            ]
        ].to_markdown(index=False),
        "",
        "## Top marker-screen results",
        "",
        differential.head(15).to_markdown(index=False),
        "",
        "## Primer-pair screening",
        "",
        primer_pairs.to_markdown(index=False),
        "",
        "## Ortholog-group screening",
        "",
        ortholog_groups.to_markdown(index=False),
        "",
        "## Scientific caution",
        "",
        "The primer Tm values use the Wallace rule and are only rapid screening estimates.",
        "Differential results use a simple Welch test on synthetic log2-CPM values.",
        "A real analysis should preserve biological-replicate structure, batch effects,",
        "experimental design, multiple-testing plans, reference-genome versions, and",
        "assay-specific primer-design constraints.",
        "",
    ]
    output_path.write_text("\n".join(lines), encoding="utf-8")


def run_pipeline(
    counts_path: Path,
    metadata_path: Path,
    primers_path: Path,
    orthologs_path: Path,
    config_path: Path,
    output_dir: Path,
) -> None:
    config = load_config(config_path)
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata = validate_metadata(pd.read_csv(metadata_path))
    counts = validate_counts(pd.read_csv(counts_path), metadata)
    primers = pd.read_csv(primers_path)
    orthologs = pd.read_csv(orthologs_path)

    sample_qc_frame = sample_qc(counts, metadata)
    replicate_frame = replicate_qc(
        metadata,
        int(config["metadata"]["minimum_replicates"]),
    )
    normalized = log2_cpm(counts, metadata)
    scores, variance = pca_scores(normalized, metadata)

    comparison = config["comparison"]
    differential = differential_markers(
        normalized,
        metadata,
        group_column=str(comparison["group_column"]),
        group_a=str(comparison["group_a"]),
        group_b=str(comparison["group_b"]),
        filters={
            str(key): str(value)
            for key, value in comparison.get("filters", {}).items()
        },
    )

    primer_config = config["primer_qc"]
    primer_qc_frame, primer_pairs = audit_primers(
        primers,
        min_length=int(primer_config["min_length"]),
        max_length=int(primer_config["max_length"]),
        min_gc=float(primer_config["min_gc_percent"]),
        max_gc=float(primer_config["max_gc_percent"]),
        max_homopolymer=int(primer_config["max_homopolymer"]),
        max_pair_tm_spread=float(primer_config["max_pair_tm_spread_c"]),
    )

    ortholog_config = config["ortholog_qc"]
    ortholog_records, ortholog_groups = audit_orthologs(
        orthologs,
        expected_species=list(ortholog_config["expected_species"]),
        min_identity_percent=float(
            ortholog_config["min_identity_percent"]
        ),
        min_query_coverage_percent=float(
            ortholog_config["min_query_coverage_percent"]
        ),
    )

    sample_qc_frame.to_csv(output_dir / "sample_qc.csv", index=False)
    replicate_frame.to_csv(output_dir / "replicate_qc.csv", index=False)
    normalized.to_csv(output_dir / "log2_cpm.csv", index=False)
    scores.to_csv(output_dir / "pca_scores.csv", index=False)
    variance.to_csv(output_dir / "pca_variance.csv", index=False)
    differential.to_csv(
        output_dir / "differential_marker_screen.csv",
        index=False,
    )
    primer_qc_frame.to_csv(output_dir / "primer_qc.csv", index=False)
    primer_pairs.to_csv(
        output_dir / "primer_pair_summary.csv",
        index=False,
    )
    ortholog_records.to_csv(
        output_dir / "ortholog_record_qc.csv",
        index=False,
    )
    ortholog_groups.to_csv(
        output_dir / "ortholog_group_qc.csv",
        index=False,
    )

    plot_pca(scores, variance, output_dir / "expression_pca.png")
    plot_marker_heatmap(
        normalized,
        metadata,
        list(config["plots"]["marker_genes"]),
        output_dir / "marker_heatmap.png",
    )
    plot_volcano(
        differential,
        output_dir / "differential_marker_volcano.png",
    )

    write_report(
        output_dir / "report.md",
        metadata,
        sample_qc_frame,
        replicate_frame,
        differential,
        primer_qc_frame,
        primer_pairs,
        ortholog_groups,
    )
