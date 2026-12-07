
"""
MSC Differentiation Project
Script 28 — Research Tables as PNG Images

Creates 8 high-resolution table images for
the technical report and PowerPoint.

Requirements:
pandas, numpy, matplotlib (already installed)

Run:
python src/28_generate_table_images.py
"""

from pathlib import Path
from textwrap import wrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==============================================
# 1. PROJECT PATHS
# ==============================================

ROOT = Path(__file__).resolve().parent.parent

PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
RAW = ROOT / "data" / "raw"

OUTPUT = ROOT / "results" / "figures" / "final_tables"
OUTPUT.mkdir(parents=True, exist_ok=True)

# ==============================================
# 2. TABLE STYLE
# ==============================================

NAVY = "#17324D"
LIGHT_BLUE = "#EAF1F7"
WHITE = "#FFFFFF"
TEXT = "#243548"
BORDER = "#D6E0E8"
MUTED = "#596A78"

def shorten_lines(value, width):
    """Wrap text so it fits a table cell."""
    if pd.isna(value):
        return "—"

    text = str(value)

    lines = []
    for part in text.split("\n"):
        lines.extend(
            wrap(
                part,
                width=width,
                break_long_words=False,
                break_on_hyphens=False
            ) or [""]
        )

    return "\n".join(lines)


def render_table(
    df,
    title,
    filename,
    widths,
    wrap_widths,
    footnote="",
    font_size=11
):
    """
    Save a formatted dataframe as a PNG.

    widths:
        Relative column widths, e.g. [2, 1, 1]

    wrap_widths:
        Maximum approximate characters per line.
    """

    df = df.copy().fillna("—")

    if len(widths) != len(df.columns):
        raise ValueError("Column width mismatch")

    if len(wrap_widths) != len(df.columns):
        raise ValueError("Text width mismatch")

    headers = list(df.columns)

    body = [
        [
            shorten_lines(row.iloc[j], wrap_widths[j])
            for j in range(len(headers))
        ]
        for _, row in df.iterrows()
    ]

    header_lines = [
        shorten_lines(h, wrap_widths[j])
        for j, h in enumerate(headers)
    ]

    rows = [header_lines] + body

    # Give multiline rows extra height.
    row_weights = []
    for row in rows:
        line_count = max(
            len(str(cell).split("\n"))
            for cell in row
        )
        row_weights.append(
            1.15 + 0.78 * (line_count - 1)
        )

    total_weight = sum(row_weights)

    figure_height = max(
        3.8,
        1.7 + total_weight * 0.49
    )

    fig, ax = plt.subplots(
        figsize=(13.5, figure_height)
    )

    fig.patch.set_facecolor(WHITE)
    ax.axis("off")

    fig.text(
        0.06, 0.965,
        title,
        fontsize=18,
        weight="bold",
        color=NAVY,
        va="top"
    )

    column_widths = (
        np.array(widths, dtype=float)
        / sum(widths)
    ).tolist()

    table = ax.table(
        cellText=body,
        colLabels=header_lines,
        colWidths=column_widths,
        cellLoc="left",
        colLoc="left",
        bbox=[0.02, 0.10, 0.96, 0.79]
    )

    table.auto_set_font_size(False)
    table.set_fontsize(font_size)

    for (row, col), cell in table.get_celld().items():

        cell.set_edgecolor(BORDER)
        cell.set_linewidth(0.6)

        cell.set_height(
            row_weights[row] / total_weight
        )

        cell.PAD = 0.04

        if row == 0:
            cell.set_facecolor(NAVY)
            cell.get_text().set_color(WHITE)
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor(
                WHITE if row % 2 == 0
                else LIGHT_BLUE
            )
            cell.get_text().set_color(TEXT)

        cell.get_text().set_va("center")
        cell.get_text().set_ha("left")

    if footnote:
        fig.text(
            0.06, 0.045,
            footnote,
            fontsize=9,
            color=MUTED,
            va="bottom"
        )

    path = OUTPUT / filename

    fig.savefig(
        path,
        dpi=300,
        facecolor=WHITE
    )

    plt.close(fig)

    print("Saved:", filename)


def load_csv(path, **kwargs):
    if not path.exists():
        raise FileNotFoundError(
            f"Missing required file: {path}"
        )
    return pd.read_csv(path, **kwargs)


def response_label(value):
    if value == "Greater_AD_response":
        return "Greater AD response"
    if value == "Greater_OS_response":
        return "Greater OS response"
    return str(value)


def time_label(value):
    return f"{float(value):g} h"


# ==============================================
# 3. LOAD EXISTING RESULTS
# ==============================================

print("Loading research data...")

metadata = load_csv(
    PROCESSED / "sample_metadata.csv"
)

expression = load_csv(
    PROCESSED / "filtered_expression_matrix.csv",
    index_col=0
)

de = load_csv(
    TABLES / "DE_summary.csv"
)

early_probes = load_csv(
    TABLES / "early_candidate_probes.csv"
)

early_genes = load_csv(
    TABLES / "early_candidate_genes.csv"
)

priority = load_csv(
    TABLES / "prioritized_early_candidates.csv"
)

cross_summary = load_csv(
    TABLES / "cross_dataset_gene_summary.csv"
)

biological = load_csv(
    TABLES / "biological_interpretation.csv"
)

validation_file = (
    RAW /
    "GSE204847_Day0_Day3_EarlyRNAseq_TPM_GEO.tsv.gz"
)

validation = pd.read_csv(
    validation_file,
    sep="\t",
    compression="gzip"
)

assert len(metadata) == 69
assert expression.shape == (15962, 69)
assert len(priority) == 469
assert len(biological) == 20

# ==============================================
# TABLE 1 — DATASET OVERVIEW
# ==============================================

dataset_table = pd.DataFrame([
    {
        "Feature": "GEO accession",
        "Discovery dataset": "GSE80614",
        "Validation dataset": "GSE204847"
    },
    {
        "Feature": "Cell source",
        "Discovery dataset": "Human bone marrow MSCs",
        "Validation dataset": "Human adipose-derived progenitors"
    },
    {
        "Feature": "Technology",
        "Discovery dataset": "Illumina microarray",
        "Validation dataset": "RNA-seq"
    },
    {
        "Feature": "Expression format",
        "Discovery dataset": "Processed VST expression",
        "Validation dataset": "TPM"
    },
    {
        "Feature": "Total samples",
        "Discovery dataset": str(len(metadata)),
        "Validation dataset": str(
            validation.shape[1] - 1
        )
    },
    {
        "Feature": "Expression features",
        "Discovery dataset": (
            f"{len(expression):,} retained probes"
        ),
        "Validation dataset": (
            f"{len(validation):,} feature rows"
        )
    },
    {
        "Feature": "Analysed time",
        "Discovery dataset": "0–24 h (early analysis)",
        "Validation dataset": "Day 3 comparison"
    },
    {
        "Feature": "Main purpose",
        "Discovery dataset": (
            "Early marker discovery"
        ),
        "Validation dataset": (
            "Exploratory directional comparison"
        )
    }
])

render_table(
    dataset_table,
    "Table 1. Discovery and Validation Datasets",
    "table01_dataset_overview.png",
    widths=[1.5, 2.7, 2.7],
    wrap_widths=[22, 35, 35],
    footnote=(
        "The datasets differ in cell source, technology "
        "and sampling time."
    )
)

# ==============================================
# TABLE 2 — DIFFERENTIAL EXPRESSION
# ==============================================

times = [0.5, 1, 2, 3, 6, 12, 24]

de_rows = []

for t in times:
    label = f"{t:g}h"

    def count(comparison):
        matches = de.loc[
            de["Comparison"] == comparison,
            "Significant_Probes_FDR05"
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Missing comparison: {comparison}"
            )
        return int(matches.iloc[0])

    de_rows.append({
        "Time": time_label(t),
        "AD vs baseline": count(
            f"AD_{label}_vs_AD_0h"
        ),
        "OS vs baseline": count(
            f"OS_{label}_vs_OS_0h"
        ),
        "AD vs OS": count(
            f"AD_vs_OS_{label}"
        ),
        "Interaction": count(
            f"Interaction_{label}"
        )
    })

de_table = pd.DataFrame(de_rows)

render_table(
    de_table,
    "Table 2. Significant Differential-Expression Probes",
    "table02_differential_expression.png",
    widths=[1, 1.7, 1.7, 1.4, 1.4],
    wrap_widths=[12, 20, 20, 16, 18],
    footnote=(
        "Counts represent microarray probes with "
        "BH-adjusted p < 0.05, not unique genes."
    )
)

# ==============================================
# TABLE 3 — EARLY CANDIDATE SUMMARY
# ==============================================

time_counts = (
    early_probes["Earliest_Time_Hours"]
    .value_counts()
)

candidate_rows = [
    ("Filtered discovery probes", len(expression)),
    ("Early candidate probes", len(early_probes)),
    ("Annotated candidate genes", len(early_genes)),
    (
        "Greater AD-response probes",
        int(
            (
                early_probes["Direction"]
                == "Greater_AD_response"
            ).sum()
        )
    ),
    (
        "Greater OS-response probes",
        int(
            (
                early_probes["Direction"]
                == "Greater_OS_response"
            ).sum()
        )
    ),
]

for t in [0.5, 1, 2, 3]:
    candidate_rows.append(
        (
            f"Earliest qualifying time: {t:g} h",
            int(time_counts.get(t, 0))
        )
    )

candidate_table = pd.DataFrame(
    candidate_rows,
    columns=["Discovery metric", "Count"]
)

render_table(
    candidate_table,
    "Table 3. Early Candidate Discovery Summary",
    "table03_candidate_summary.png",
    widths=[4, 1.3],
    wrap_widths=[46, 15],
    footnote=(
        "A candidate probe must have significant, "
        "directionally consistent interactions at "
        "two consecutive measured early time points."
    )
)

# ==============================================
# TABLE 4 — TOP 10 FOR PRESENTATION
# ==============================================

top10 = priority.head(10).copy()

top10_table = pd.DataFrame({
    "Rank": top10["Exploratory_Rank"],
    "Gene": top10["Symbol"],
    "First qualifying": (
        top10["Earliest_Time_Hours"].map(time_label)
    ),
    "Relative response": (
        top10["Direction"].map(response_label)
    ),
    "Cross-dataset evidence": (
        ["Directional support"] * len(top10)
    )
})

render_table(
    top10_table,
    "Table 4. Top 10 Prioritised Candidate Genes",
    "table04_top10_presentation.png",
    widths=[0.7, 1.2, 1.5, 2.2, 2.0],
    wrap_widths=[7, 14, 18, 24, 23],
    footnote=(
        "Ranking is exploratory. Directional support "
        "does not establish validated biomarker performance."
    ),
    font_size=10.5
)

# ==============================================
# TABLE 5 — TOP 20 FOR TECHNICAL REPORT
# ==============================================

top20 = priority.head(20).copy()

top20_table = pd.DataFrame({
    "Rank": top20["Exploratory_Rank"],
    "Gene": top20["Symbol"],
    "First qualifying": (
        top20["Earliest_Time_Hours"].map(time_label)
    ),
    "Relative response": (
        top20["Direction"].map(response_label)
    ),
    "Candidate probes": top20["Candidate_Probes"],
    "Evidence": (
        top20["Evidence_Category"].replace({
            "Cross_dataset_directional_support":
                "Directional support",
            "Matched_without_directional_support":
                "Matched; no full support",
            "Not_matched_in_validation":
                "Unmatched",
            "Review_conflicting_early_probes":
                "Probe conflict"
        })
    )
})

for start, end, filename, title in [
    (
        0, 10,
        "table05_top20_part1.png",
        "Table 5A. Prioritised Genes (Ranks 1–10)"
    ),
    (
        10, 20,
        "table05_top20_part2.png",
        "Table 5B. Prioritised Genes (Ranks 11–20)"
    )
]:
    render_table(
        top20_table.iloc[start:end],
        title,
        filename,
        widths=[0.6, 1.1, 1.4, 2, 1.2, 1.7],
        wrap_widths=[6, 14, 18, 23, 16, 22],
        footnote=(
            "First qualifying time is based on "
            "consecutive interaction significance; "
            "evidence categories are exploratory."
        ),
        font_size=10
    )

# ==============================================
# TABLE 6 — CROSS-DATASET SUMMARY
# ==============================================

total = len(priority)
matched = int(cross_summary["Matched"].sum())
supported = int(
    cross_summary["All_Probes_Supportive"].sum()
)

strongest = int(
    (
        priority["Evidence_Category"]
        == "Cross_dataset_directional_support"
    ).sum()
)

cross_table = pd.DataFrame([
    ("Discovery candidates", total),
    ("Matched in validation dataset", matched),
    ("Unmatched gene symbols", total - matched),
    ("Genes with directional support", supported),
    (
        "Matched without full directional support",
        matched - supported
    ),
    (
        "Strongest exploratory evidence category",
        strongest
    ),
    (
        "Directional agreement among matched",
        f"{supported / matched * 100:.1f}%"
    )
], columns=["Comparison metric", "Result"])

render_table(
    cross_table,
    "Table 6. Cross-Dataset Comparison Summary",
    "table06_cross_dataset_summary.png",
    widths=[4.5, 1.3],
    wrap_widths=[52, 18],
    footnote=(
        "Discovery: AD vs OS at 24 h. "
        "Validation: AD vs OS at day 3 in two donors. "
        "These are not matched early-time measurements."
    )
)

# ==============================================
# TABLE 7 — BIOLOGICAL INTERPRETATION
# ==============================================

reviewed = biological.loc[
    biological["Evidence_Status"]
    != "Literature review pending"
].copy()

biology_table = pd.DataFrame({
    "Gene": reviewed["Symbol"],
    "Biological context": (
        reviewed["Biological_Context"]
    ),
    "Evidence level": (
        reviewed["Evidence_Status"]
    ),
    "Interpretation": (
        reviewed["Interpretation"]
    )
})

render_table(
    biology_table,
    "Table 7. Initial Biological Interpretation",
    "table07_biological_interpretation.png",
    widths=[0.9, 2.0, 1.8, 3.8],
    wrap_widths=[12, 25, 22, 46],
    footnote=(
        "Only the six initially annotated genes are shown. "
        "Verify primary references before final submission; "
        "14 additional literature reviews remain pending."
    ),
    font_size=9.7
)

# ==============================================
# FINAL OUTPUT VERIFICATION
# ==============================================

required_files = [
    "table01_dataset_overview.png",
    "table02_differential_expression.png",
    "table03_candidate_summary.png",
    "table04_top10_presentation.png",
    "table05_top20_part1.png",
    "table05_top20_part2.png",
    "table06_cross_dataset_summary.png",
    "table07_biological_interpretation.png"
]

for filename in required_files:
    if not (OUTPUT / filename).is_file():
        raise RuntimeError(
            f"Failed to generate: {filename}"
        )

print("\n=== TABLE IMAGE GENERATION COMPLETE ===")
print("Tables generated:", len(required_files))
print("Output folder:", OUTPUT)
print("\nScript 28 completed successfully!")
