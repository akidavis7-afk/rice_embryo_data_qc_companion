from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


MARKER_GENES = [
    "OSH1",
    "OsWOX3A",
    "OsBBM1",
    "OsBBM3",
    "OsMPK6",
    "OsMADS29",
    "ACT1",
    "UBQ5",
]


def generate_demo_data(output_dir: Path, seed: int = 20260708) -> None:
    rng = np.random.default_rng(seed)
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata_rows = []
    for genotype in ["WT", "axis_mutant"]:
        for stage in ["early_embryo", "organogenesis"]:
            for axis_region in ["apical", "basal"]:
                for replicate in range(1, 4):
                    sample_id = (
                        f"{genotype}_{stage}_{axis_region}_R{replicate}"
                    )
                    metadata_rows.append(
                        {
                            "sample_id": sample_id,
                            "species": "Oryza_sativa",
                            "genotype": genotype,
                            "stage": stage,
                            "axis_region": axis_region,
                            "replicate": replicate,
                            "batch": "B1" if replicate < 3 else "B2",
                        }
                    )
    metadata = pd.DataFrame(metadata_rows)

    genes = MARKER_GENES + [f"LOC_Os_demo_{i:03d}" for i in range(1, 113)]
    counts = {"gene_id": genes}

    for _, sample in metadata.iterrows():
        base = rng.negative_binomial(n=12, p=0.13, size=len(genes)).astype(float)
        base += rng.poisson(8, size=len(genes))

        # Synthetic, illustrative patterns only.
        if sample["axis_region"] == "apical":
            base[genes.index("OSH1")] *= 7
            base[genes.index("OsWOX3A")] *= 3
        if sample["stage"] == "early_embryo":
            base[genes.index("OsBBM1")] *= 5
            base[genes.index("OsBBM3")] *= 4
        if sample["stage"] == "organogenesis":
            base[genes.index("OsMADS29")] *= 4
        if sample["genotype"] == "axis_mutant":
            base[genes.index("OSH1")] *= 0.25
            base[genes.index("OsWOX3A")] *= 0.45
            base[genes.index("OsMPK6")] *= 2.5
        if (
            sample["genotype"] == "axis_mutant"
            and sample["stage"] == "early_embryo"
            and sample["axis_region"] == "apical"
        ):
            base[8:18] *= 3.0

        counts[sample["sample_id"]] = np.maximum(
            np.round(base),
            0,
        ).astype(int)

    pd.DataFrame(counts).to_csv(
        output_dir / "demo_counts.csv",
        index=False,
    )
    metadata.to_csv(output_dir / "demo_metadata.csv", index=False)

    primers = pd.DataFrame(
        [
            ["OSH1_qPCR", "OSH1_F", "F", "OSH1", "AGTCCGATGCTGCTGATGTT"],
            ["OSH1_qPCR", "OSH1_R", "R", "OSH1", "TTGACGAGGAGCTTGGTGAT"],
            ["OsWOX3A_qPCR", "WOX3A_F", "F", "OsWOX3A", "CGTCTACGAGGAGGAGATGC"],
            ["OsWOX3A_qPCR", "WOX3A_R", "R", "OsWOX3A", "GGAAATTTTTTTGCCATGCA"],
            ["OsBBM1_qPCR", "BBM1_F", "F", "OsBBM1", "CAGGAGATCGAGGAGCTGAA"],
            ["OsBBM1_qPCR", "BBM1_R", "R", "OsBBM1", "TCCTTGCTCTTGATGGTGGT"],
            # Intentional duplicate sequence to demonstrate a review flag.
            ["OsBBM3_qPCR", "BBM3_F", "F", "OsBBM3", "CAGGAGATCGAGGAGCTGAA"],
            ["OsBBM3_qPCR", "BBM3_R", "R", "OsBBM3", "ATGCCGATCTCCACCTTGTA"],
        ],
        columns=[
            "assay_id",
            "primer_id",
            "direction",
            "target_gene",
            "sequence_5to3",
        ],
    )
    primers.to_csv(output_dir / "demo_primers.csv", index=False)

    species = [
        "Oryza_sativa",
        "Oryza_rufipogon",
        "Zea_mays",
        "Brachypodium_distachyon",
    ]
    ortholog_rows = []
    for group_index, marker in enumerate(
        ["OSH1", "OsWOX3A", "OsBBM1", "OsMPK6"],
        start=1,
    ):
        for species_index, species_name in enumerate(species):
            if marker == "OsBBM1" and species_name == "Brachypodium_distachyon":
                continue  # Intentional missing species demonstration.
            identity = 93 - 7 * species_index - group_index
            coverage = 98 - 3 * species_index
            if marker == "OsMPK6" and species_name == "Zea_mays":
                identity = 42
            ortholog_rows.append(
                {
                    "ortholog_group": f"OG_{group_index:03d}_{marker}",
                    "species": species_name,
                    "gene_id": f"{species_name}_{marker}",
                    "identity_percent": identity,
                    "query_coverage_percent": coverage,
                }
            )
    pd.DataFrame(ortholog_rows).to_csv(
        output_dir / "demo_orthologs.csv",
        index=False,
    )
