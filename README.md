# MSC Differentiation Project

This project identifies candidate gene-expression markers that distinguish early osteogenic and adipogenic differentiation in human mesenchymal stem/stromal cells (MSCs). It uses a microarray time course for discovery and an independent RNA-seq dataset to assess whether the direction of lineage-associated expression differences agrees across studies.

## Datasets

| GEO accession | Role in this project |
| --- | --- |
| [GSE80614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80614) | Discovery microarray time course. The bundled dataset contains 69 samples, including 48 from 0–24 hours used in the differential-expression models. |
| [GSE204847](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE204847) | Independent RNA-seq dataset from human adipose-derived mesenchymal progenitor cells. The comparison uses day-3 adipogenic and osteogenic samples from two donors. |

The GEO downloads are included in [`data/raw/`](data/raw/). The sample metadata, expression matrices, and probe annotation are in [`data/processed/`](data/processed/). See the [dataset notes](docs/dataset_notes.md) for the discovery study design.

## Browse the results

| Output | What it contains |
| --- | --- |
| [Final figures](results/figures/final/) | Study workflow, interaction time course, 3-hour and 6-hour volcano plots, and a heatmap for the top 20 candidates |
| [Presentation-ready table images](results/figures/final_tables/) | Dataset overview, differential-expression summaries, candidate rankings, and biological interpretation |
| [Differential-expression summary](results/tables/DE_summary.csv) | Numbers of probes tested and significant for each of the 28 contrasts |
| [Individual contrast tables](results/tables/differential_expression/) | Probe-level results for within-lineage changes, between-lineage differences, and interactions |
| [Ranked candidates](results/tables/prioritized_early_candidates.csv) | All 469 candidate gene symbols with their discovery and cross-dataset evidence |
| [Top 20 evidence table](results/tables/final/final_top20_evidence.csv) | Representative probes, early effects, donor-level agreement, and literature annotations |
| [Top 10 presentation table](results/tables/final/ppt_top10_candidates.csv) | A short candidate summary for slides |

The early interaction screen identified 525 candidate probes mapping to 469 annotated gene symbols. Of the 409 candidate genes matched across datasets, 229 showed directional agreement under the project's rule. This comparison uses 24-hour microarray data and day-3 RNA-seq data from different cell sources. It provides exploratory support for the candidates. Replication of the earliest responses and assessment of biomarker performance require further study.

## Setup

Use Python 3.12 and R with Bioconductor's `limma` package. The commands below use a macOS or Linux shell. Run the workflow from the repository root because the R scripts resolve paths from the working directory.

```bash
git clone https://github.com/3rishna/MSC_Differentiation_Project.git
cd MSC_Differentiation_Project
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Install `limma` once in your R environment. The [research log](docs/research_log.md#script-18--differential-expression-analysis) records `limma` 3.68.5 for the original analysis. [Bioconductor installation guide](https://bioconductor.org/install/)

```bash
Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org"); BiocManager::install("limma", ask = FALSE, update = FALSE)'
```

## Run the workflow

The clone includes the dataset snapshots and generated outputs. You can browse them without installing dependencies. Rerunning the scripts overwrites their corresponding generated files.

1. **Prepare and inspect the discovery data.** Scripts 02–16 create the sample metadata and expression matrix, run quality checks and PCA, filter and annotate probes, compare baseline groups, and prepare the experimental design. Script 01 is the GEO download helper. Use the bundled discovery snapshot for this workflow because the scripts expect its 69 samples.

   ```bash
   export MPLBACKEND=Agg
   (
     set -e
     for script in src/0[2-9]_*.py src/1[0-6]_*.py; do
       python "$script"
     done
   )
   ```

2. **Fit the differential-expression models.** The R scripts check the design matrix and fit `limma` models with separate adipogenic and osteogenic baselines. They export 28 contrasts with Benjamini–Hochberg adjusted p-values.

   ```bash
   Rscript src/17_limma_design.R && Rscript src/18_differential_expression.R
   ```

3. **Identify, compare, and report candidates.** Scripts 19–28 screen the 0.5–6-hour interaction results for effects in the same direction at consecutive time points with adjusted p-values below 0.05. They plot candidate trajectories, compare directions across datasets, rank genes, add literature context, and generate the final figures and tables. Script 21 uses the bundled RNA-seq file when present and downloads it otherwise.

   ```bash
   (
     set -e
     for script in src/19_*.py src/2[0-8]_*.py; do
       python "$script"
     done
   )
   ```

See [`src/`](src/) for the numbered scripts, [`results/`](results/) for all outputs, and the [research log](docs/research_log.md) for analysis decisions and limitations.
