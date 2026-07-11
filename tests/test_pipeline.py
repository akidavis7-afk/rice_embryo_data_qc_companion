from pathlib import Path

from rice_embryo_qc.pipeline import run_pipeline
from rice_embryo_qc.synthetic import generate_demo_data


def test_demo_pipeline_outputs(tmp_path: Path):
    data_dir = tmp_path / "data"
    output_dir = tmp_path / "results"
    generate_demo_data(data_dir, seed=123)

    run_pipeline(
        data_dir / "demo_counts.csv",
        data_dir / "demo_metadata.csv",
        data_dir / "demo_primers.csv",
        data_dir / "demo_orthologs.csv",
        Path("configs/demo.yaml"),
        output_dir,
    )

    expected = [
        "sample_qc.csv",
        "replicate_qc.csv",
        "log2_cpm.csv",
        "pca_scores.csv",
        "differential_marker_screen.csv",
        "primer_qc.csv",
        "primer_pair_summary.csv",
        "ortholog_group_qc.csv",
        "expression_pca.png",
        "marker_heatmap.png",
        "differential_marker_volcano.png",
        "report.md",
    ]
    for filename in expected:
        assert (output_dir / filename).exists()
