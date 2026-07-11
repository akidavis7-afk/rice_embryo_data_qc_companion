from __future__ import annotations

import argparse
from pathlib import Path

from rice_embryo_qc.pipeline import run_pipeline
from rice_embryo_qc.synthetic import generate_demo_data


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Rice embryo expression-matrix, metadata, primer, and ortholog QC."
        )
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    generate = subparsers.add_parser(
        "generate-demo",
        help="Generate clearly labeled synthetic demonstration data.",
    )
    generate.add_argument(
        "--output-dir",
        type=Path,
        default=Path("data"),
    )

    analyze = subparsers.add_parser(
        "analyze",
        help="Run the QC and marker-screen workflow.",
    )
    analyze.add_argument("--counts", type=Path, required=True)
    analyze.add_argument("--metadata", type=Path, required=True)
    analyze.add_argument("--primers", type=Path, required=True)
    analyze.add_argument("--orthologs", type=Path, required=True)
    analyze.add_argument("--config", type=Path, required=True)
    analyze.add_argument("--output-dir", type=Path, required=True)

    demo = subparsers.add_parser(
        "demo",
        help="Generate synthetic data and run the complete workflow.",
    )
    demo.add_argument(
        "--config",
        type=Path,
        default=Path("configs/demo.yaml"),
    )
    demo.add_argument(
        "--data-dir",
        type=Path,
        default=Path("data"),
    )
    demo.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/demo"),
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if args.command == "generate-demo":
        generate_demo_data(args.output_dir)
        print(f"Synthetic data written to {args.output_dir}")
        return

    if args.command == "analyze":
        run_pipeline(
            args.counts,
            args.metadata,
            args.primers,
            args.orthologs,
            args.config,
            args.output_dir,
        )
        print(f"Analysis complete: {args.output_dir}")
        return

    if args.command == "demo":
        generate_demo_data(args.data_dir)
        run_pipeline(
            args.data_dir / "demo_counts.csv",
            args.data_dir / "demo_metadata.csv",
            args.data_dir / "demo_primers.csv",
            args.data_dir / "demo_orthologs.csv",
            args.config,
            args.output_dir,
        )
        print(f"Demo complete: {args.output_dir}")
        return

    parser.error("Unsupported command.")


if __name__ == "__main__":
    main()
