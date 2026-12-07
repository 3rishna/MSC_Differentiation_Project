# Dataset Exploration — GSE80614

## 1. Dataset Information

**Dataset Accession:** GSE80614

**Dataset Title:** Gene expression analyses of the differentiating hMSC into Osteoblasts and Adipocytes.

**Database:** NCBI Gene Expression Omnibus (GEO)

**Organism:** Homo sapiens (Human)

**Experiment Type:** Expression profiling by array (Microarray)

**Publication Date:** March 15, 2017

**Dataset Link:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80614

## 2. Biological Background

Human Mesenchymal Stem/Stromal Cells (hMSCs) are multipotent cells capable of differentiating into several specialised cell types.

Two differentiation pathways are investigated in this project:

**Osteogenic Differentiation:** The process in which MSCs develop towards bone-forming cells called osteoblasts.

**Adipogenic Differentiation:** The process in which MSCs develop towards fat cells called adipocytes.

During differentiation, the activity of various genes changes. These changes can be studied by measuring gene expression at different time points.

## 3. Original Study Objective

The original researchers investigated gene-expression changes during osteogenic and adipogenic differentiation of human mesenchymal stromal cells.

Their study aimed to understand the molecular events and regulatory mechanisms involved in the early stages of differentiation.

## 4. Our Research Objective

To identify genes that show early expression changes associated with osteogenic or adipogenic differentiation and investigate whether these genes behave consistently in independent datasets.

Our research will focus on:

1. Identifying differentially expressed genes.
2. Comparing osteogenic and adipogenic expression patterns.
3. Investigating early differentiation time points.
4. Selecting potential early molecular markers.
5. Validating candidate genes using independent datasets.

## 5. Experimental Design

**Cell Type:** Human Mesenchymal Stromal Cells (hMSCs)

**Experimental Conditions:**
- Osteogenic induction
- Adipogenic induction
- Baseline (undifferentiated) samples

**Sample Collection:** Cells were collected at multiple time points during differentiation.

**Biological Replicates:** Three biological replicates were generated for each experimental time point, with six baseline samples in total.

**Total Samples:** 69

**Technology:** Microarray-based gene-expression profiling.

## 6. Differentiation Time Points

The dataset contains early and later differentiation measurements.

Time points to investigate include:

- 0 hours (baseline)
- 0.5 hours
- 1 hour
- 2 hours
- 3 hours
- 6 hours
- 12 hours
- 24 hours
- 48 hours
- 72 hours
- 96 hours

Additional later adipogenic samples are also present.

**Our initial focus:** The first 24 hours, followed by later measurements to investigate whether candidate changes persist.

## 7. Experimental Groups

### Group A — Osteogenic Samples

Cells cultured under osteogenic differentiation conditions.

**Sample naming convention:** OS

### Group B — Adipogenic Samples

Cells cultured under adipogenic differentiation conditions.

**Sample naming convention:** AD

### Group C — Baseline Samples

Samples collected before differentiation induction, representing the starting cell state.

**Important:** We must verify the exact sample identifiers and control assignments before performing statistical comparisons.

## 8. Dataset Technology

The dataset uses microarray technology to measure gene expression.

Microarrays contain probes designed to measure RNA-derived signals associated with genes.

The resulting expression matrix contains:

- Rows representing microarray probes.
- Columns representing biological samples.
- Numerical measurements representing gene-expression signals.

Probe annotations will be required to associate microarray measurements with gene symbols.

## 9. Planned Data Analysis

Our planned Python workflow:

1. Download expression data and sample metadata.
2. Examine the structure of the expression matrix.
3. Perform quality-control checks.
4. Confirm normalisation and transformation.
5. Perform differential gene-expression analysis.
6. Compare osteogenic and adipogenic pathways.
7. Identify early candidate marker genes.
8. Validate candidate genes in independent datasets.
9. Perform biological pathway interpretation.
10. Generate figures and prepare the research report.

## 10. Planned Statistical Comparisons

Our initial comparisons may include:

**Comparison 1:** Osteogenic cells at 24 hours versus corresponding baseline samples.

**Comparison 2:** Adipogenic cells at 24 hours versus corresponding baseline samples.

**Comparison 3:** Osteogenic versus adipogenic cells at matching time points.

**Comparison 4:** Earlier differentiation time points versus their respective baselines.

All comparisons will be finalised after verifying sample labels, controls, replicates, and experimental design.

## 11. Independent Validation

**Potential Validation Dataset:** GSE204847

**Purpose:** Investigate whether candidate markers identified in GSE80614 exhibit consistent lineage-associated expression patterns in independent human mesenchymal progenitor-cell experiments.

Differences in cell source, experimental conditions, technology, and time points must be considered.

## 12. Questions to Investigate

- Which genes change earliest during osteogenic differentiation?
- Which genes change earliest during adipogenic differentiation?
- Which genes distinguish the two differentiation pathways?
- Are these expression changes statistically significant?
- Do candidate genes show consistent behaviour across independent datasets?
- Which biological pathways are associated with the identified genes?

## 13. Important Research Notes

- Original downloaded files must remain unchanged.
- Every sample must be correctly classified before analysis.
- Gene-expression values must be checked before statistical analysis.
- Statistical significance does not automatically imply biological importance.
- Microarray probes and genes are not necessarily equivalent.
- Cross-dataset validation should consider differences between experimental studies.
- Computational findings identify candidate markers, not experimentally confirmed causal regulators.

## 14. Team Research Log

**Dataset:** GSE80614

**Current Phase:** Phase 2 — Dataset Exploration

**Tasks Completed:**
- Python 3.12 environment setup
- VS Code project setup
- Project directory standardisation
- Scientific Python library installation

**Next Task:** Investigate individual GSM sample identifiers, time points, and controls.

**Observations:** To be completed by the team.

**Questions/Problems:** To be completed by the team.