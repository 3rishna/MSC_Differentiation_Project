
"""
MSC Differentiation Project
Script 27 — Final Figures and Tables

Generates:
1. 3h interaction volcano plot
2. 6h interaction volcano plot
3. Top-20 candidate heatmap
4. Research workflow diagram
5. Interaction time-course chart
6. Consolidated top-20 evidence table
7. Presentation-ready top-10 table

Run from the project folder:
    python src/27_generate_final_figures.py

Uses existing results from Scripts 1–26.
No additional Python packages required.

Important:
- VST differences are not assumed to be log2FC.
- Cross-dataset support is descriptive.
- The heatmap uses selected representative probes.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# --------------------------------------------------
# STEP 1 — Project paths
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent

PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
DE_DIR = TABLES / "differential_expression"

FINAL_FIGURES = ROOT / "results" / "figures" / "final"
FINAL_TABLES = TABLES / "final"

FINAL_FIGURES.mkdir(parents=True, exist_ok=True)
FINAL_TABLES.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.labelsize": 10,
    "figure.dpi": 120,
    "savefig.dpi": 300,
})

def save_figure(fig, filename):
    path = FINAL_FIGURES / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figure:", filename)

def load_csv(path, **kwargs):
    if not path.exists():
        raise FileNotFoundError(
            f"Required input not found: {path}"
        )
    return pd.read_csv(path, **kwargs)

# --------------------------------------------------
# STEP 2 — Load existing project results
# --------------------------------------------------

print("Loading project results...")

expression = load_csv(
    PROCESSED / "filtered_expression_matrix.csv",
    index_col=0
)

metadata = load_csv(
    TABLES / "experimental_design.csv"
)

top20 = load_csv(
    TABLES / "top_20_early_candidates.csv"
)

early_probes = load_csv(
    TABLES / "early_candidate_probes.csv"
)

gene_summary = load_csv(
    TABLES / "cross_dataset_gene_summary.csv"
)

cross_dataset = load_csv(
    TABLES / "cross_dataset_comparison.csv"
)

interpretation = load_csv(
    TABLES / "biological_interpretation.csv"
)

de_summary = load_csv(
    TABLES / "DE_summary.csv"
)

assert len(top20) == 20
assert top20["Symbol"].is_unique
assert expression.index.is_unique
assert metadata["GSM_ID"].is_unique

assert set(metadata["GSM_ID"]).issubset(
    set(expression.columns)
)

assert len(expression) == 15962

# --------------------------------------------------
# STEP 3 — Volcano plots
# --------------------------------------------------

print("\nGenerating volcano plots...")

def make_volcano(hours):

    filename = f"Interaction_{hours:g}h.csv"
    df = load_csv(DE_DIR / filename)

    required = {
        "Probe_ID", "Symbol",
        "Delta_VST", "adj.P.Val"
    }
    assert required.issubset(df.columns)

    df = df.copy()

    df["adj.P.Val"] = pd.to_numeric(
        df["adj.P.Val"], errors="raise"
    )

    df["Delta_VST"] = pd.to_numeric(
        df["Delta_VST"], errors="raise"
    )

    # Avoid log10(0) if an adjusted p-value
    # is numerically rounded to zero.
    df["Negative_Log10_FDR"] = -np.log10(
        df["adj.P.Val"].clip(lower=1e-300)
    )

    significant = df["adj.P.Val"] < 0.05

    positive = significant & (df["Delta_VST"] > 0)
    negative = significant & (df["Delta_VST"] < 0)
    other = ~significant

    fig, ax = plt.subplots(figsize=(10, 7))

    ax.scatter(
        df.loc[other, "Delta_VST"],
        df.loc[other, "Negative_Log10_FDR"],
        s=7, alpha=0.22, c="#A1A1AA",
        rasterized=True
    )

    ax.scatter(
        df.loc[positive, "Delta_VST"],
        df.loc[positive, "Negative_Log10_FDR"],
        s=11, alpha=0.65, c="#C96B50",
        label="Greater AD response",
        rasterized=True
    )

    ax.scatter(
        df.loc[negative, "Delta_VST"],
        df.loc[negative, "Negative_Log10_FDR"],
        s=11, alpha=0.65, c="#4776AD",
        label="Greater OS response",
        rasterized=True
    )

    ax.axhline(
        -np.log10(0.05),
        color="black", linestyle="--",
        linewidth=1
    )

    ax.axvline(
        0, color="#52525B",
        linestyle=":", linewidth=1
    )

    # Label a few of the strongest significant
    # annotated probes; avoid repeated symbols.
    annotations = (
        df.loc[significant]
        .dropna(subset=["Symbol"])
        .sort_values("adj.P.Val")
        .drop_duplicates(subset="Symbol")
        .head(8)
    )

    for _, row in annotations.iterrows():
        symbol = str(row["Symbol"]).strip()

        if symbol:
            ax.annotate(
                symbol,
                (
                    row["Delta_VST"],
                    row["Negative_Log10_FDR"]
                ),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=8
            )

    ax.set_xlabel(
        "Difference in baseline-adjusted VST response\n"
        "(AD response minus OS response)"
    )

    ax.set_ylabel("-log10(BH-adjusted p-value)")

    ax.set_title(
        f"Early Lineage-Associated Responses: {hours:g} Hours",
        fontweight="bold"
    )

    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.12)

    fig.tight_layout()

    save_figure(
        fig,
        f"volcano_interaction_{hours:g}h.png"
    )

    print(
        f"{hours:g}h significant probes:",
        int(significant.sum())
    )

make_volcano(3)
make_volcano(6)

# --------------------------------------------------
# STEP 4 — Select representative probes
# --------------------------------------------------

print("\nSelecting representative probes...")

selected_probes = []

for _, gene in top20.iterrows():

    symbol = gene["Symbol"]

    matching = early_probes[
        early_probes["Symbol"] == symbol
    ].sort_values(
        [
            "Earliest_Time_Hours",
            "FDR_Second",
            "Probe_ID"
        ]
    )

    if matching.empty:
        raise ValueError(
            f"No representative probe for {symbol}"
        )

    probe = matching.iloc[0]["Probe_ID"]

    if probe not in expression.index:
        raise ValueError(
            f"Probe missing from expression data: {probe}"
        )

    selected_probes.append(probe)

top20 = top20.copy()
top20["Representative_Probe"] = selected_probes

# --------------------------------------------------
# STEP 5 — Top-20 expression heatmap
# --------------------------------------------------

print("\nGenerating candidate heatmap...")

times = [0, 0.5, 1, 2, 3, 6, 12, 24]

lineages = [
    ("Adipogenic", "AD"),
    ("Osteogenic", "OS")
]

heatmap_rows = []
column_labels = []

for _, short_name in lineages:
    for time in times:
        column_labels.append(
            f"{short_name}\n{time:g}h"
        )

for _, gene in top20.iterrows():

    probe = gene["Representative_Probe"]
    values = []

    for lineage, _ in lineages:

        baseline_samples = metadata.loc[
            (metadata["Differentiation_Type"] == lineage)
            & (metadata["Time_Hours"] == 0),
            "GSM_ID"
        ].tolist()

        assert len(baseline_samples) == 3

        baseline = expression.loc[
            probe, baseline_samples
        ].mean()

        for time in times:

            sample_ids = metadata.loc[
                (metadata["Differentiation_Type"] == lineage)
                & (metadata["Time_Hours"] == time),
                "GSM_ID"
            ].tolist()

            assert len(sample_ids) == 3

            mean_value = expression.loc[
                probe, sample_ids
            ].mean()

            values.append(mean_value - baseline)

    heatmap_rows.append(values)

heatmap_data = np.array(
    heatmap_rows, dtype=float
)

assert heatmap_data.shape == (20, 16)
assert np.isfinite(heatmap_data).all()

# Shared scale retains comparable expression-change
# magnitudes across all genes.
max_abs = max(
    float(np.max(np.abs(heatmap_data))),
    1e-6
)

norm = TwoSlopeNorm(
    vmin=-max_abs,
    vcenter=0,
    vmax=max_abs
)

fig, ax = plt.subplots(figsize=(14, 10))

image = ax.imshow(
    heatmap_data,
    aspect="auto",
    cmap="RdBu_r",
    norm=norm
)

ax.set_xticks(np.arange(16))
ax.set_xticklabels(column_labels, fontsize=9)

ax.set_yticks(np.arange(20))

ax.set_yticklabels(
    [
        f"{row.Symbol}  ({row.Representative_Probe})"
        for row in top20.itertuples()
    ],
    fontsize=9
)

ax.axvline(7.5, color="black", linewidth=2)

ax.set_title(
    "Top 20 Early Candidate Genes\n"
    "Baseline-Adjusted Expression Trajectories",
    fontweight="bold",
    pad=20
)

ax.set_xlabel("Differentiation condition and time")

colorbar = fig.colorbar(
    image, ax=ax, fraction=0.03, pad=0.02
)

colorbar.set_label(
    "Mean change in VST expression from baseline"
)

ax.text(
    0.5, -0.12,
    "One representative microarray probe per gene; "
    "group means (n=3).",
    transform=ax.transAxes,
    ha="center",
    fontsize=9
)

fig.tight_layout()

save_figure(
    fig,
    "top20_candidate_heatmap.png"
)

# Also save exact heatmap values for reproducibility.
heatmap_table = pd.DataFrame(
    heatmap_data,
    columns=[
        f"{lineage}_{time:g}h"
        for lineage in ["AD", "OS"]
        for time in times
    ]
)

heatmap_table.insert(
    0, "Probe_ID",
    selected_probes
)

heatmap_table.insert(
    0, "Symbol",
    top20["Symbol"].tolist()
)

heatmap_table.to_csv(
    FINAL_TABLES / "top20_heatmap_values.csv",
    index=False
)

# --------------------------------------------------
# STEP 6 — Research methodology workflow
# --------------------------------------------------

print("\nGenerating methodology workflow...")

workflow = [
    (
        "PUBLIC DATA ACQUISITION",
        "GSE80614 microarray + GSE204847 RNA-seq"
    ),
    (
        "PREPROCESSING AND ANNOTATION",
        "16,962 detected probes retained in discovery data"
    ),
    (
        "EXPLORATORY QUALITY CONTROL",
        "Expression distributions, sample correlation, PCA"
    ),
    (
        "DIFFERENTIAL EXPRESSION",
        "limma | 48 early samples | 28 contrasts | BH FDR"
    ),
    (
        "EARLY CANDIDATE SCREENING",
        "525 probes | 469 annotated gene symbols"
    ),
    (
        "INDEPENDENT DIRECTIONAL COMPARISON",
        "409 genes matched | 229 with directional support"
    ),
    (
        "FINAL CANDIDATE PRIORITISATION",
        "228 in strongest evidence category | Top 20 reviewed"
    )
]

fig, ax = plt.subplots(figsize=(12, 12))

ax.set_xlim(0, 12)
ax.set_ylim(0, 12)
ax.axis("off")

y_positions = np.linspace(10.8, 1.1, len(workflow))

for i, ((heading, detail), y) in enumerate(
    zip(workflow, y_positions)
):

    box = FancyBboxPatch(
        (1.1, y - 0.43),
        9.8,
        0.90,
        boxstyle="round,pad=0.12,rounding_size=0.16",
        linewidth=1.2,
        edgecolor="#CBD5E1",
        facecolor=(
            "#E5F0F7"
            if i < 4 else "#E8F2E9"
        )
    )

    ax.add_patch(box)

    ax.text(
        6, y + 0.16,
        heading,
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        color="#183047"
    )

    ax.text(
        6, y - 0.14,
        detail,
        ha="center",
        va="center",
        fontsize=9,
        color="#334155"
    )

    if i < len(workflow) - 1:
        arrow = FancyArrowPatch(
            (6, y - 0.57),
            (6, y_positions[i + 1] + 0.59),
            arrowstyle="-|>",
            mutation_scale=16,
            linewidth=1.5,
            color="#64748B"
        )
        ax.add_patch(arrow)

ax.set_title(
    "MSC Differentiation Research Workflow",
    fontsize=17,
    fontweight="bold",
    pad=12
)

save_figure(
    fig,
    "research_methodology_workflow.png"
)

# --------------------------------------------------
# STEP 7 — Interaction time-course chart
# --------------------------------------------------

print("\nGenerating interaction time-course chart...")

time_points = [0.5, 1, 2, 3, 6, 12, 24]

counts = []

for time in time_points:

    comparison_name = f"Interaction_{time:g}h"

    row = de_summary.loc[
        de_summary["Comparison"] == comparison_name
    ]

    if len(row) != 1:
        raise ValueError(
            f"Missing or duplicate {comparison_name}"
        )

    count = int(
        row.iloc[0]["Significant_Probes_FDR05"]
    )

    counts.append(count)

fig, ax = plt.subplots(figsize=(10, 5.5))

ax.plot(
    time_points,
    counts,
    marker="o",
    linewidth=2.5,
    markersize=8,
    color="#327A9C"
)

for x, y in zip(time_points, counts):
    ax.annotate(
        f"{y:,}",
        (x, y),
        textcoords="offset points",
        xytext=(0, 9),
        ha="center",
        fontsize=9
    )

ax.set_xticks(time_points)

ax.set_xticklabels(
    [f"{t:g}h" for t in time_points]
)

ax.set_xlabel("Hours after differentiation induction")

ax.set_ylabel(
    "Significant interaction probes (BH FDR < 0.05)"
)

ax.set_title(
    "Progression of Lineage-Associated Responses",
    fontweight="bold"
)

ax.set_ylim(0, max(counts) * 1.18)
ax.grid(axis="y", alpha=0.2)

fig.tight_layout()

save_figure(
    fig,
    "early_interaction_timecourse.png"
)

# --------------------------------------------------
# STEP 8 — Consolidated evidence table
# --------------------------------------------------

print("\nBuilding final evidence table...")

# Keep the original ranked list and representative
# probe selection, preserving discovery evidence.
evidence = top20.copy()

# Add the literature-review data.
literature_columns = [
    "Symbol",
    "Biological_Context",
    "Evidence_Status",
    "Interpretation",
    "Reference_URL"
]

assert set(literature_columns).issubset(
    interpretation.columns
)

evidence = evidence.merge(
    interpretation[literature_columns],
    on="Symbol",
    how="left",
    validate="one_to_one"
)

# Add existing cross-dataset classification.
evidence = evidence.merge(
    gene_summary[
        [
            "Symbol",
            "Matched",
            "All_Probes_Supportive"
        ]
    ].rename(
        columns={
            "Matched": "Validation_Gene_Matched",
            "All_Probes_Supportive":
                "Validation_Directional_Support"
        }
    ),
    on="Symbol",
    how="left",
    validate="one_to_one"
)

# A gene may have multiple discovery probes.
# For the donor columns, the validation values
# are identical for each probe of that gene.
donor_records = (
    cross_dataset[
        [
            "Symbol",
            "H48_Difference",
            "H63_Difference"
        ]
    ]
    .drop_duplicates()
)

# Check that each gene has only one donor-value
# pair before merging.
assert donor_records["Symbol"].is_unique

evidence = evidence.merge(
    donor_records,
    on="Symbol",
    how="left",
    validate="one_to_one"
)

# Attach the early interaction statistics for
# the actual representative probe.
early_stats = early_probes[
    [
        "Probe_ID",
        "Delta_VST_First",
        "Delta_VST_Second",
        "FDR_First",
        "FDR_Second"
    ]
].rename(
    columns={
        "Probe_ID": "Representative_Probe",
        "Delta_VST_First": "Early_Delta_VST_First",
        "Delta_VST_Second": "Early_Delta_VST_Second",
        "FDR_First": "Early_FDR_First",
        "FDR_Second": "Early_FDR_Second"
    }
)

evidence = evidence.merge(
    early_stats,
    on="Representative_Probe",
    how="left",
    validate="many_to_one"
)

assert len(evidence) == 20

# Reorder columns for the technical report.
preferred_columns = [
    "Exploratory_Rank",
    "Symbol",
    "Earliest_Time_Hours",
    "Direction",
    "Representative_Probe",
    "Candidate_Probes",
    "Probe_IDs",
    "Early_Delta_VST_First",
    "Early_Delta_VST_Second",
    "Early_FDR_First",
    "Early_FDR_Second",
    "Evidence_Category",
    "Validation_Gene_Matched",
    "Validation_Directional_Support",
    "H48_Difference",
    "H63_Difference",
    "Biological_Context",
    "Evidence_Status",
    "Interpretation",
    "Reference_URL"
]

evidence = evidence[
    [
        col for col in preferred_columns
        if col in evidence.columns
    ]
]

full_table_path = (
    FINAL_TABLES / "final_top20_evidence.csv"
)

evidence.to_csv(
    full_table_path,
    index=False
)

# --------------------------------------------------
# STEP 9 — Presentation-ready top 10 table
# --------------------------------------------------

ppt_table = evidence.head(10)[
    [
        "Exploratory_Rank",
        "Symbol",
        "Earliest_Time_Hours",
        "Direction",
        "Evidence_Category"
    ]
].copy()

ppt_table["Direction"] = (
    ppt_table["Direction"].replace({
        "Greater_AD_response": "AD",
        "Greater_OS_response": "OS"
    })
)

ppt_table = ppt_table.rename(
    columns={
        "Exploratory_Rank": "Rank",
        "Symbol": "Gene",
        "Earliest_Time_Hours": "Earliest_Hours",
        "Direction": "Relative_Response",
        "Evidence_Category": "Evidence"
    }
)

ppt_table_path = (
    FINAL_TABLES / "ppt_top10_candidates.csv"
)

ppt_table.to_csv(
    ppt_table_path,
    index=False
)

# --------------------------------------------------
# STEP 10 — Final verification
# --------------------------------------------------

required_figures = [
    "volcano_interaction_3h.png",
    "volcano_interaction_6h.png",
    "top20_candidate_heatmap.png",
    "research_methodology_workflow.png",
    "early_interaction_timecourse.png"
]

required_tables = [
    "top20_heatmap_values.csv",
    "final_top20_evidence.csv",
    "ppt_top10_candidates.csv"
]

for filename in required_figures:
    assert (FINAL_FIGURES / filename).is_file()

for filename in required_tables:
    assert (FINAL_TABLES / filename).is_file()

print("\n=== FINAL PROJECT VISUALISATION SUMMARY ===")
print("Figures generated:", len(required_figures))
print("Tables generated:", len(required_tables))
print("Top candidate genes:", len(evidence))

print("\nOutput directories:")
print(FINAL_FIGURES)
print(FINAL_TABLES)

print("\nScript 27 completed successfully!")
