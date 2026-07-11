# Rice embryo data-QC companion

A small, reproducible portfolio workflow aligned with research on rice embryogenesis, mutant phenotypes, developmental-axis patterning, marker validation, and comparative grass genomics.

## Honest scope

The related recent paper is available only as an abstract in the information used to design this repository. Therefore, this is a **topic-aligned engineering demonstration**, not a reproduction of the paper and not a claim about the laboratory's internal bottlenecks.

All bundled expression, primer, ortholog, and metadata records are synthetic demonstrations.

## What it does

### Expression-matrix and sample metadata QC

- validates sample IDs and required metadata;
- verifies count-matrix/sample alignment;
- calculates library size, detected genes, zero fraction, and replicate coverage;
- performs log2-CPM normalization;
- creates a PCA summary;
- runs a simple, configurable mutant-versus-WT marker screen;
- creates a marker heatmap and volcano plot.

### Primer-inventory screening

- normalizes DNA sequences;
- checks allowed characters, length, GC percentage, and homopolymers;
- calculates a clearly labeled Wallace-rule screening Tm;
- flags exact duplicate sequences;
- checks primer-pair Tm spread;
- exports per-primer and per-assay review tables.

### Comparative ortholog-table QC

- validates identity and query-coverage values;
- flags missing species in an ortholog group;
- flags duplicate species entries;
- produces group-level pass/review summaries.

## Repository layout

```text
configs/demo.yaml
data/
src/rice_embryo_qc/
tests/
run.py
Dockerfile
```

## Local test using Windows CMD

Open Command Prompt in the project root and run:

```cmd
python -m pip install -r requirements.txt
python -m pip install -e .
python run.py demo --config configs/demo.yaml --data-dir data --output-dir results/demo
python -m pytest -q
```

Run generation and analysis separately:

```cmd
python run.py generate-demo --output-dir data
python run.py analyze --counts data/demo_counts.csv --metadata data/demo_metadata.csv --primers data/demo_primers.csv --orthologs data/demo_orthologs.csv --config configs/demo.yaml --output-dir results/demo
```

## Expected outputs

```text
results/demo/
├── sample_qc.csv
├── replicate_qc.csv
├── log2_cpm.csv
├── pca_scores.csv
├── pca_variance.csv
├── differential_marker_screen.csv
├── primer_qc.csv
├── primer_pair_summary.csv
├── ortholog_record_qc.csv
├── ortholog_group_qc.csv
├── expression_pca.png
├── marker_heatmap.png
├── differential_marker_volcano.png
└── report.md
```

## Docker

Build:

```cmd
docker build -t rice-embryo-qc .
```

Run from Windows CMD and save results to the local `results` folder:

```cmd
docker run --rm -v "%cd%\results:/app/results" rice-embryo-qc
```

## How this could become a real lab tool

The same structure can be adapted to actual laboratory exports by replacing the synthetic inputs with:

- count matrices and sample sheets from an RNA-seq pipeline;
- qPCR or genotyping-primer inventories;
- ortholog tables from BLAST, OrthoFinder, or a curated comparative-genomics workflow;
- versioned rice reference-genome and annotation identifiers.

## Scientific caution

The marker screen is deliberately lightweight and does not replace a design-aware RNA-seq model such as DESeq2 or edgeR. Wallace-rule Tm is only a quick screening estimate. Real primer design requires assay-specific thermodynamics, specificity searches, amplicon checks, and wet-lab validation.
