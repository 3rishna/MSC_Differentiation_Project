# MSC Differentiation Research Log

## Dataset
GSE80614

## Experiment
Early osteogenic and adipogenic differentiation of human MSCs.

## Script 01 — Download GEO Dataset
**Purpose:** Retrieve GSE80614 from NCBI GEO.

**Input:** GSE80614 accession number.

**Output:** GSE80614_family.soft.gz

**Samples retrieved:** 69

**Status:** Completed.

## Script 02 — Inspect Sample Metadata
**Purpose:** Identify the sample metadata fields.

**Input:** GSE80614_family.soft.gz

**Output:** Metadata fields and sample information.

**Status:** Not started.

**Status:** Completed initial metadata inspection.

**Findings:**
- GSE80614 contains 69 samples.
- Sample metadata was successfully accessed using GEOparse.
- The first sample is GSM2131663.
- Its title is AD_0hr-1.
- The sample characteristics contain donor information.
- Differentiation conditions, time points, and replicates
  must be extracted and verified using sample titles.

**Next task:** Inspect all 69 sample titles.

## Script 03 — Create Sample Metadata

**Purpose:** Extract sample identifiers and titles from GSE80614.

**Input:** data/raw/GSE80614_family.soft.gz

**Output:** data/processed/sample_metadata.csv

**Method:** GEOparse was used to read sample metadata.
pandas was used to organise the information into a CSV file.

**Validation:** Expected 69 samples, unique GSM identifiers,
and nonmissing sample names.

**Status:** Completed after successful execution.

## Script 04 — Expression Matrix Extraction

**Purpose:** Combine microarray expression values from
all 69 GSE80614 samples.

**Input:** data/raw/GSE80614_family.soft.gz

**Output:** data/processed/expression_matrix.csv

**Method:** GEOparse pivot_samples() aligned expression
measurements by their microarray probe identifiers.

**Expected dimensions:** 48,803 probes × 69 samples.

**Validation:** Matrix dimensions, unique identifiers,
and missing values were checked.

**Status:** To be updated after execution.

## Script 06: Sample Correlation Heatmap

**Purpose:** Assess similarity between samples using pairwise Pearson correlation.

**Input files:**
- data/processed/expression_matrix.csv
- data/processed/sample_metadata.csv

**Output files:**
- results/tables/sample_correlation_matrix.csv
- results/figures/sample_correlation_heatmap.png

**Method:**
- Loaded expression matrix and metadata
- Ordered samples by differentiation type, time, and replicate
- Calculated sample-to-sample Pearson correlation
- Saved correlation matrix and plotted heatmap

**Observation:**
To be filled after visual inspection of the heatmap.

## Script 07 — Principal Component Analysis

**Purpose:** Explore differences between samples and identify potential outliers.

**Input:**
- data/processed/expression_matrix.csv
- data/processed/sample_metadata.csv

**Method:**
- Selected 2,000 probes with the highest variance.
- Centred expression measurements by probe.
- Performed PCA using singular value decomposition.
- Visualised PC1 and PC2 by differentiation lineage.

**Outputs:**
- results/figures/pca_plot.png
- results/tables/pca_coordinates.csv

**Observations:** Pending interpretation.

**Status:** In progress.

## Script 08 — Early Differentiation PCA

**Purpose:** Investigate early gene-expression patterns
during osteogenic and adipogenic differentiation.

**Time window:** 0–24 hours.

**Samples:** 48 (24 adipogenic, 24 osteogenic).

**Method:**
- Selected samples collected within 24 hours.
- Selected the 2,000 most variable probes within the subset.
- Performed centred PCA.
- Visualised PC1 and PC2 by differentiation lineage.

**Outputs:**
- results/figures/early_pca_plot.png
- results/tables/early_pca_coordinates.csv

**Observations:** Pending interpretation.

**Status:** In progress.

## Script 09 — Time-Coloured Early PCA

**Purpose:** Investigate temporal gene-expression
patterns during the first 24 hours of differentiation.

**Input:**
results/tables/early_pca_coordinates.csv

**Method:**
- Used previously calculated PCA coordinates.
- Separated visualisations by differentiation lineage.
- Coloured samples according to collection time.
- Labelled the average PCA position of each time point.

**Output:**
results/figures/early_pca_by_time.png

**Observations:** Pending interpretation.

**Status:** In progress.

## Script 10 — Experimental Design Verification

**Purpose:** Verify the original experimental design,
baseline samples, treatment protocols, and preprocessing.

**Input:** data/raw/GSE80614_family.soft.gz

**Method:** Inspected GEO series and sample metadata
using GEOparse.

**Questions:**
- How were the baseline samples collected?
- What differentiation treatments were used?
- Were the expression measurements normalised?
- Which statistical comparisons are appropriate?

**Findings:** Pending review.

**Status:** In progress.

## Script 11 — Detection P-Value Analysis

**Purpose:** Assess microarray probe detection.

**Dataset:** GSE80614

**Threshold:** Detection p-value < 0.01

**Method:**
- Extracted detection p-values for 69 samples.
- Counted how many samples detected each probe.
- Calculated detection-frequency summaries.
- Preserved the original expression matrix.

**Output:**
results/tables/detection_summary.csv

**Results:** Pending execution.

**Filtering decision:** Not yet made.

## Script 12 — Probe Filtering

**Purpose:** Remove probes without detectable
expression in any sample.

**Input:**
- data/processed/expression_matrix.csv
- results/tables/detection_summary.csv

**Filtering criterion:**
Detection p-value < 0.01 in at least one sample.

**Original probe count:** 48,803

**Retained probes:** 15,962

**Excluded probes:** 32,841

**Output:**
data/processed/filtered_expression_matrix.csv

**Note:**
The original expression matrix was preserved.
This filter follows the original study's stated
detection criterion. Group-aware filtering may
be evaluated later.

**Status:** Pending execution.

## Script 13 — Platform Annotation Inspection

**Purpose:** Examine probe-to-gene annotation information.

**Platform:** GPL6947 (Illumina HumanHT-12 V3.0)

**Input:** data/raw/GSE80614_family.soft.gz

**Method:** Used GEOparse to inspect the platform
annotation table and its available columns.

**Findings:** Pending inspection.

**Status:** In progress.

## Script 14 — Probe-to-Gene Annotation

**Purpose:** Map retained Illumina probe identifiers
to gene annotations using GPL6947.

**Inputs:**
- data/raw/GSE80614_family.soft.gz
- data/processed/filtered_expression_matrix.csv

**Method:**
- Extracted platform annotation columns.
- Matched probe IDs using a left join.
- Checked annotation completeness.
- Preserved probes without gene symbols.

**Output:**
data/processed/probe_annotation.csv

**Retained probes:** 15,962

**Matched probes:** Pending execution.

**Unique annotated genes:** Pending execution.

**Status:** In progress.

**Matched probes:** 15,962
**Unmatched probes:** 0
**Probes without gene symbols:** 425
**Unique annotated gene symbols:** 11,875
**Status:** Completed.

## Script 15 — Baseline Comparison

**Purpose:** Investigate whether the AD-labelled and
OS-labelled undifferentiated baseline samples have
similar expression profiles.

**Inputs:**
- data/processed/filtered_expression_matrix.csv
- data/processed/sample_metadata.csv

**Method:**
- Identified six undifferentiated baseline samples.
- Calculated mean expression per probe in each group.
- Calculated Pearson correlation between group means.
- Visualised baseline expression agreement.

**Outputs:**
- results/figures/baseline_comparison.png
- results/tables/baseline_summary.csv

**Results:** Pending execution.

**Status:** In progress.

## Script 15 — Baseline Comparison

**Status:** Completed

**Input:** Filtered expression matrix and sample metadata.

**Samples:** Six undifferentiated baseline samples (three AD-labelled and three OS-labelled).

**Observations:**
- The baseline group means show strong overall agreement.
- Most probe-expression measurements lie near the identity line.
- Some individual probes differ between baseline groups.
- Overall similarity does not prove statistical equivalence.

**Baseline correlation:** [Insert calculated value]

**Median absolute difference:** [Insert calculated value]

**Decision:** Baseline pooling has not yet been justified. Separate baseline labels will be preserved until the statistical design is finalised.

## Script 16 — Experimental Design Preparation

**Purpose:** Prepare sample groups and preliminary
comparisons for differential-expression analysis.

**Input:**
data/processed/sample_metadata.csv

**Method:**
- Assigned experimental group labels.
- Identified six undifferentiated baseline samples.
- Verified three biological samples per time point.
- Prepared 21 preliminary early-differentiation comparisons.

**Outputs:**
- results/tables/experimental_design.csv
- results/tables/planned_comparisons.csv

**Important considerations:**
- AD and OS baseline labels remain separate.
- Replicate pairing has not been established.
- Final statistical contrasts require design approval.
- No statistical tests were performed.

**Status:** Pending execution.

## Script 16 — Experimental Design Preparation

**Status:** Completed

**Results:**
- 69 samples verified.
- 23 experimental groups identified.
- Three biological samples per group.
- Six undifferentiated baseline samples.
- 21 preliminary comparisons generated.

**Outputs:**
- results/tables/experimental_design.csv
- results/tables/planned_comparisons.csv

**Next stage:** Set up the limma statistical analysis environment and finalise the statistical contrasts.

**Important:** Baseline labels remain separate, and pairing across time points has not been established.

## Script 17 — limma Statistical Design

**Purpose:** Prepare and validate the statistical design
for early differentiation analysis.

**Inputs:**
- data/processed/filtered_expression_matrix.csv
- results/tables/experimental_design.csv

**Method:**
- Selected the 0–24-hour samples.
- Aligned sample identifiers with expression columns.
- Built a group-means design matrix using limma.
- Verified sample assignments and matrix rank.

**Expected results:**
- 15,962 probes
- 48 early samples
- 16 experimental groups
- 3 samples per group

**Output:**
results/tables/limma_design_matrix.csv

**Statistical assumptions:**
- Separate AD and OS baseline labels retained.
- Samples treated as independent.
- Pairing across time points not established.

**Status:** Completed after successful validation.

## Script 18 — Differential-Expression Analysis

**Purpose:** Identify expression changes during early
osteogenic and adipogenic differentiation.

**Statistical method:** limma 3.68.5

**Samples analysed:** 48
**Probes tested:** 15,962
**Experimental groups:** 16
**Contrasts:** 28

**Method:**
- Linear modelling using lmFit.
- Contrasts fitted using contrasts.fit.
- Empirical Bayes moderation using eBayes.
- Benjamini–Hochberg FDR correction.
- Separate AD and OS labelled baselines retained.
- Difference-in-differences contrasts included.

**Significance threshold:** Adjusted p-value < 0.05

**Output:**
- results/tables/DE_summary.csv
- results/tables/differential_expression/

**Interpretation note:**
Effect estimates describe differences on the VST
expression scale, not necessarily log2 fold changes.

**Results:** Pending execution.
**Status:** In progress.

## Script 19 — Early Candidate Marker Identification

**Status:** Completed by all four members.

**Results:**
- 525 candidate probes identified.
- 469 annotated candidate gene symbols.
- 269 probes showed greater osteogenic responses.
- 256 probes showed greater adipogenic responses.
- 16 probes first qualified at 0.5 hours.
- Candidates were prioritised using significant, directionally consistent interaction effects at consecutive early time points.

**Interpretation:** These are exploratory candidate markers from GSE80614. Independent validation is still required.

## Script 20 — Candidate Marker Trajectories

**Purpose:** Visualise early expression patterns for 10 representative candidate genes.

**Outputs:**
- results/figures/early_marker_trajectories.png
- results/tables/early_marker_trajectories.csv

**Status:** Pending execution.

## Script 21 — Independent Validation Dataset Inspection

**Status:** Completed by all four members.

**Purpose:** Download and inspect the independent RNA-seq dataset GSE204847 for cross-dataset validation of early molecular marker candidates identified from GSE80614.

**Input:**
- GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz

**Method:**
- Downloaded the processed RNA-seq expression dataset from NCBI GEO.
- Loaded the compressed TSV file using pandas.
- Inspected dataset dimensions, sample names, data types and missing values.
- Examined the first five records.
- Saved a preview of the expression matrix.

**Results:**
- Dataset: GSE204847
- Expression format: TPM (Transcripts Per Million)
- Total gene/feature rows: 25,807
- Total columns: 20
- Sample columns: 19
- Missing values: 0
- Numerical expression columns: 19
- Gene identifier column: 1
- Downloaded file size: 859,177 bytes

**Output:**
- data/raw/GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz
- results/tables/validation_dataset_preview.csv

**Observations:**
- The dataset contains gene-level expression measurements.
- Sample names encode donor, collection time and differentiation treatment.
- The dataset includes adipogenic and osteogenic differentiation conditions.
- The independent dataset uses a different measurement technology and later collection time than the discovery dataset.

**Conclusion:** The independent RNA-seq expression matrix was successfully downloaded and inspected, allowing further cross-dataset comparison.

**Limitations:** Different cell sources, sequencing technology and sampling times prevent direct validation of the earliest 0.5–6-hour responses.

---

## Script 22 — Cross-Dataset Candidate Comparison

**Status:** Completed by all four members.

**Purpose:** Evaluate whether early candidate genes identified from GSE80614 exhibit consistent adipogenic-versus-osteogenic expression differences in the independent dataset GSE204847.

**Inputs:**
- data/raw/GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz
- results/tables/early_candidate_genes.csv
- results/tables/differential_expression/AD_vs_OS_24h.csv

**Method:**
- Loaded 469 candidate gene symbols from the discovery analysis.
- Selected day-3 adipogenic (MDI) and osteogenic (Ost) samples from donors H48 and H63.
- Applied log2(TPM + 1) transformation to the validation expression data.
- Averaged transformed expression within each donor and treatment.
- Calculated adipogenic-minus-osteogenic expression differences separately for each donor.
- Compared these differences with the direct AD-versus-OS contrast at 24 hours in GSE80614.
- Matched gene symbols across datasets.
- Required agreement between both validation donors and all matched discovery probes for the reported supportive-direction flag.

**Results:**
- Discovery candidate gene symbols: 469
- Matched candidate gene symbols: 409
- Unmatched candidate gene symbols: 60
- Genes with consistent expression-difference directions: 229
- Matched genes without the supportive-direction flag: 180

**Examples of genes with supportive directional agreement:**
- ABL1
- ABTB2
- ADM
- ADPRHL2
- ADRA1B
- ALDH6A1
- ANKRD1
- ANKRD34A
- ANKRD46
- ARHGAP19
- ARHGAP24
- ARID5B
- ARL4A
- ARMCX6
- ARPC5L

**Outputs:**
- results/tables/cross_dataset_comparison.csv
- results/tables/cross_dataset_gene_summary.csv

**Observations:**
- A substantial subset of the discovery candidates showed directional agreement in the independent dataset.
- The comparison supports the investigation of conserved lineage-associated expression patterns across different MSC-related cell sources.
- Directional agreement does not establish equivalent effect magnitude, statistical replication or biomarker accuracy.

**Conclusion:** Exploratory cross-dataset comparison identified 229 gene symbols with supportive directional agreement between the discovery and validation datasets.

**Limitations:**
- Discovery measurements were obtained at 24 hours; validation measurements were obtained at day 3.
- The discovery dataset used microarrays, whereas the independent dataset used RNA-seq.
- The datasets involve different cell sources.
- Only two independent validation donors were included.
- Exact gene-symbol matching may miss renamed genes or aliases.
- Formal statistical replication and validation of early induction timing have not been established.

**Next step:** Generate cross-dataset comparison figures, review probe consistency and prioritise candidate genes for biological interpretation and final reporting.

## Script 23 — Cross-Dataset Comparison Visualisations

**Status:** Pending successful execution.

**Purpose:** Visualise candidate gene matching and donor-level expression-direction agreement across discovery and validation datasets.

**Inputs:**
- results/tables/early_candidate_genes.csv
- results/tables/cross_dataset_comparison.csv
- results/tables/cross_dataset_gene_summary.csv

**Methods:**
- Summarised discovery candidate genes, matched genes and directionally supported genes.
- Generated a horizontal bar chart of candidate counts.
- Compared AD-minus-OS expression differences between validation donors H48 and H63.
- Identified genes satisfying the previously defined directional-support rule.
- Retained one validation expression-difference record per gene for the donor comparison.

**Expected results:**
- Discovery candidate genes: 469
- Matched candidate genes: 409
- Directionally supported genes: 229
- Directional agreement among matched genes: 56.0%

**Outputs:**
- results/figures/cross_dataset_summary.png
- results/figures/validation_donor_agreement.png

**Limitations:**
- The figures provide descriptive evidence rather than formal statistical replication.
- The discovery and validation datasets differ in cell source, technology and collection time.
- Directional agreement does not establish early biomarker performance or predictive accuracy.

## Script 23 — Cross-Dataset Comparison Visualisations

**Status:** Completed by all four members.

**Purpose:** Visualise candidate gene matching and donor-level directional agreement.

**Results:**
- Discovery candidate genes: 469
- Matched genes: 409
- Unmatched genes: 60
- Genes with directional support: 229
- Matched genes without directional support: 180
- Directional support among matched genes: 56.0%

**Outputs:**
- results/figures/cross_dataset_summary.png
- results/figures/validation_donor_agreement.png

**Observations:**
- The candidate comparison chart summarised gene retention across the exploratory cross-dataset analysis.
- The donor agreement scatter plot showed broadly consistent expression-difference directions for many genes.
- The 229 supported genes satisfied the pre-defined directional-agreement rule.

**Limitations:**
- Different collection times and cell sources.
- Different gene-expression measurement technologies.
- Only two independent validation donors.
- Directional agreement is not statistical confirmation of biomarker performance.

**Conclusion:** The figures provide descriptive support for cross-dataset consistency, while early-time-point replication remains unestablished.

## Script 24 — Early Candidate Prioritisation

**Status:** Completed by all four members.

**Purpose:** Prioritise early molecular marker candidates using discovery timing, probe consistency and cross-dataset directional evidence.

**Inputs:**
- results/tables/early_candidate_genes.csv
- results/tables/cross_dataset_gene_summary.csv

**Method:**
- Combined early differentiation results with independent dataset comparisons.
- Evaluated probe-direction consistency.
- Classified candidate genes according to cross-dataset directional support.
- Ranked candidates by evidence category, earliest qualifying time point and confirming adjusted p-value.

**Results:**
- Total candidate genes: 469
- Directionally supported without conflicting early probes: 228
- Matched without full directional support: 180
- Not matched: 60
- Conflicting early-probe directions requiring review: 1

**Top six prioritised candidates:**
1. NR4A2
2. RASD1
3. CHMP1B
4. EGR2
5. JUN
6. KLF6

**Outputs:**
- results/tables/prioritized_early_candidates.csv
- results/tables/top_20_early_candidates.csv

**Limitations:** Rankings are exploratory. Cross-dataset directional agreement at different sampling times does not establish independent validation of early biomarker activity.

**Conclusion:** Candidate prioritisation identified a shortlist for biological interpretation and further validation.

## Script 25 — Biological Interpretation

**Status:** Pending successful execution.

**Purpose:** Interpret the top 20 early molecular marker candidates using published biological evidence.

**Input:**
- results/tables/top_20_early_candidates.csv

**Method:**
- Combined the prioritised candidates with curated literature findings.
- Recorded known biological functions and differentiation-related evidence.
- Distinguished mechanistic evidence from general cellular functions.
- Flagged genes requiring additional literature review.
- Preserved original discovery rankings and cross-dataset evidence categories.

**Expected results:**
- Candidate genes assessed: 20
- Genes with initial reviewed references: 6
- Genes requiring additional literature review: 14

**Output:**
- results/tables/biological_interpretation.csv

**Limitations:**
- Published findings may originate from different cell types, species or experimental conditions.
- General gene function does not establish lineage specificity.
- Literature support does not constitute independent validation of our candidate markers.

**Next step:** Complete literature screening and scientific quality checks before preparing the final research report.

## Script 25 — Biological Interpretation

**Status:** Completed by all four members.

**Results:**
- 20 prioritised candidate genes assessed.
- 6 genes received initial literature annotations.
- 14 genes require additional literature review.

**Output:**
- results/tables/biological_interpretation.csv

**Conclusion:** Initial biological evidence was organised for interpreting candidate genes. Further reference verification and literature review are required.

## Script 26 — Candidate Consistency Review

**Purpose:** Compare early interaction directions with direct AD-versus-OS differences at 24 hours in the discovery dataset and day 3 in the independent dataset.

**Output:**
- results/tables/final_candidate_consistency.csv

**Limitation:** This is a descriptive cross-time comparison, not formal validation of early biomarkers.

**Status:** Pending execution.

## Script 26 — Final Candidate Consistency Review

**Status:** Completed by all four members.

**Purpose:** Assess directional consistency between early differentiation responses, 24-hour discovery expression differences and day-3 independent dataset expression differences.

**Inputs:**
- results/tables/top_20_early_candidates.csv
- results/tables/cross_dataset_comparison.csv

**Method:**
- Selected the top 20 prioritised candidates.
- Compared early lineage-associated response directions with direct AD-versus-OS differences at 24 hours.
- Examined expression-difference directions in validation donors H48 and H63.
- Classified candidates according to directional agreement.

**Results:**
- Candidates reviewed: 20
- Candidates passing the predefined directional consistency check: 20
- Candidates with flagged disagreement: 0

**Output:**
- results/tables/final_candidate_consistency.csv

**Observations:**
- All 20 prioritised candidates satisfied the direction-consistency rule.
- Six candidates first qualified at 0.5 hours.
- The remaining 14 candidates first qualified at 1 hour.
- The results support further investigation of these early response-associated genes.

**Limitations:**
- Early interaction contrasts and later direct AD-versus-OS comparisons measure different quantities.
- The top 20 were already selected partly for cross-dataset directional agreement.
- Therefore, this check does not provide a separate independent validation result.
- The validation dataset contains day-3 measurements rather than early time points.

**Conclusion:** All 20 prioritised candidates passed the descriptive directional consistency review. They remain exploratory molecular marker candidates requiring further experimental validation.