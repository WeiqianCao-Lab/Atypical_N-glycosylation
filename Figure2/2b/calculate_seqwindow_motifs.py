from __future__ import annotations

from collections import Counter
from math import comb
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BASE_DIR = Path(__file__).resolve().parent
INPUTS = {
    "Liver": BASE_DIR / "Liver-NXSTC-Atypical.xlsx",
    "Serum": BASE_DIR / "Serum-NXSTC-Atypical.xlsx",
}
BACKGROUND_FASTA = BASE_DIR / "Human-H.sapiens-SP-1808.fasta"

MAIN_MOTIFS = ["NXT", "NXS", "NXC", "NG"]
OUTPUT_XLSX = BASE_DIR / "SeqWindow_motif_7_9_counts_with_pvalues.xlsx"
OUTPUT_CSV = BASE_DIR / "SeqWindow_motif_7_9_counts_with_pvalues.csv"
OUTPUT_BINOMIAL_CSV = BASE_DIR / "SeqWindow_motif_7_9_counts_with_pvalues_stepwise_binomial.csv"
OUTPUT_ORIGINAL_CSV = BASE_DIR / "SeqWindow_motif_7_9_counts_with_pvalues_original_method.csv"
OUTPUT_PNG = BASE_DIR / "motif_butterfly_chart.png"
OUTPUT_SVG = BASE_DIR / "motif_butterfly_chart.svg"
OUTPUT_LIVER_PNG = BASE_DIR / "motif_liver_lollipop_chart.png"
OUTPUT_LIVER_SVG = BASE_DIR / "motif_liver_lollipop_chart.svg"
OUTPUT_PLASMA_PNG = BASE_DIR / "motif_plasma_lollipop_chart.png"
OUTPUT_PLASMA_SVG = BASE_DIR / "motif_plasma_lollipop_chart.svg"
PVALUE_PLOTS = {
    "stepwise_fisher": (
        BASE_DIR / "motif_pvalues_stepwise_fisher.png",
        BASE_DIR / "motif_pvalues_stepwise_fisher.svg",
    ),
    "stepwise_binomial": (
        BASE_DIR / "motif_pvalues_stepwise_binomial.png",
        BASE_DIR / "motif_pvalues_stepwise_binomial.svg",
    ),
    "original_fisher": (
        BASE_DIR / "motif_pvalues_original_fisher.png",
        BASE_DIR / "motif_pvalues_original_fisher.svg",
    ),
}


def classify_seqwindow(seqwindow: str) -> str | None:
    seq = str(seqwindow).strip().upper()
    if len(seq) < 9:
        return None

    return classify_tripeptide(seq[6:9])


def classify_tripeptide(tripeptide: str) -> str | None:
    motif_seq = str(tripeptide).strip().upper()
    if len(motif_seq) != 3:
        return None

    aa7, aa8, aa9 = motif_seq
    if aa7 != "N" or aa8 == "P":
        return None
    motif = f"NX{aa9}"
    if motif in {"NXT", "NXS", "NXC"}:
        return motif
    if aa8 == "G":
        return "NG"
    return motif


def read_motifs(path: Path, dataset: str) -> pd.DataFrame:
    df = pd.read_excel(path)
    if "SeqWindow" not in df.columns:
        raise ValueError(f"{path.name} does not contain a SeqWindow column")

    out = df.copy()
    out.insert(0, "Dataset", dataset)
    out["SeqWindow"] = out["SeqWindow"].astype(str).str.strip().str.upper()
    out["Motif_7_9"] = out["SeqWindow"].str.slice(6, 9)
    out["Motif"] = out["SeqWindow"].map(classify_seqwindow)
    out["Valid_motif"] = out["Motif"].notna()
    return out


def read_fasta_sequences(path: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current_id: str | None = None
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current_id = line[1:].split()[0]
                sequences[current_id] = []
            elif current_id is not None:
                sequences[current_id].append(line)
    return {seq_id: "".join(parts).upper() for seq_id, parts in sequences.items()}


def count_background_motifs(path: Path) -> tuple[Counter, int, pd.DataFrame]:
    rows = []
    counter: Counter = Counter()
    for protein_id, sequence in read_fasta_sequences(path).items():
        for index in range(0, max(0, len(sequence) - 2)):
            tripeptide = sequence[index : index + 3]
            motif = classify_tripeptide(tripeptide)
            if motif is None:
                continue
            counter[motif] += 1
            rows.append(
                {
                    "Background": path.name,
                    "Protein": protein_id,
                    "Start_1based": index + 1,
                    "Motif_3aa": tripeptide,
                    "Motif": motif,
                }
            )
    return counter, sum(counter.values()), pd.DataFrame(rows)


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    try:
        from scipy.stats import fisher_exact

        return float(fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue)
    except Exception:
        row1 = a + b
        row2 = c + d
        col1 = a + c
        total = row1 + row2

        def prob(x: int) -> float:
            return comb(col1, x) * comb(total - col1, row1 - x) / comb(total, row1)

        lower = max(0, row1 - (total - col1))
        upper = min(row1, col1)
        observed = prob(a)
        return min(1.0, sum(prob(x) for x in range(lower, upper + 1) if prob(x) <= observed + 1e-12))


def binomial_two_sided(k: int, n: int, p: float) -> float:
    if n <= 0:
        return np.nan
    try:
        from scipy.stats import binomtest

        return float(binomtest(k, n, p, alternative="two-sided").pvalue)
    except Exception:
        observed = comb(n, k) * p**k * (1 - p) ** (n - k)
        pvalue = 0.0
        for x in range(n + 1):
            probability = comb(n, x) * p**x * (1 - p) ** (n - x)
            if probability <= observed + 1e-12:
                pvalue += probability
        return min(1.0, pvalue)


def bh_adjust(pvalues: list[float]) -> list[float]:
    adjusted = np.full(len(pvalues), np.nan, dtype=float)
    valid = [(idx, pvalue) for idx, pvalue in enumerate(pvalues) if not pd.isna(pvalue)]
    n = len(valid)
    if n == 0:
        return adjusted.tolist()
    valid_indices = np.array([idx for idx, _ in valid])
    valid_pvalues = np.array([pvalue for _, pvalue in valid], dtype=float)
    order = np.argsort(valid_pvalues)
    running = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        original_rank = n - rank + 1
        running = min(running, valid_pvalues[idx] * n / original_rank)
        adjusted[valid_indices[idx]] = running
    return adjusted.tolist()


def p_label(pvalue: float) -> str:
    if pd.isna(pvalue):
        return "NA"
    if pvalue < 0.001:
        return "p<0.001"
    if pvalue < 0.01:
        return f"p={pvalue:.3f}"
    return f"p={pvalue:.2f}"


def make_count_table(
    extracted: pd.DataFrame,
    background_counts: Counter,
    background_total: int,
    test_method: str = "fisher",
) -> pd.DataFrame:
    if test_method not in {"fisher", "binomial"}:
        raise ValueError("test_method must be 'fisher' or 'binomial'")

    valid = extracted[extracted["Valid_motif"]].copy()
    totals = valid.groupby("Dataset").size().to_dict()
    counts = {
        dataset: Counter(group["Motif"])
        for dataset, group in valid.groupby("Dataset", sort=False)
    }

    motifs = set()
    for counter in counts.values():
        motifs.update(counter)
    motifs.update(background_counts)

    other_motifs = sorted(
        (motif for motif in motifs if motif not in MAIN_MOTIFS),
        key=lambda motif: (-(counts["Liver"][motif] + counts["Serum"][motif]), motif),
    )
    motif_order = [motif for motif in MAIN_MOTIFS if motif in motifs] + other_motifs

    rows = []
    remaining_background_total = background_total
    remaining_totals = totals.copy()
    for motif in motif_order:
        liver_count = counts["Liver"][motif]
        serum_count = counts["Serum"][motif]
        liver_total = remaining_totals["Liver"]
        serum_total = remaining_totals["Serum"]
        background_count = background_counts[motif]
        adjusted_background_total = remaining_background_total
        if test_method == "fisher":
            liver_vs_background_pvalue = fisher_two_sided(
                liver_count,
                liver_total - liver_count,
                background_count,
                adjusted_background_total - background_count,
            )
            serum_vs_background_pvalue = fisher_two_sided(
                serum_count,
                serum_total - serum_count,
                background_count,
                adjusted_background_total - background_count,
            )
        else:
            background_probability = background_count / adjusted_background_total
            liver_vs_background_pvalue = binomial_two_sided(
                liver_count,
                liver_total,
                background_probability,
            )
            serum_vs_background_pvalue = binomial_two_sided(
                serum_count,
                serum_total,
                background_probability,
            )
        rows.append(
            {
                "Motif": motif,
                "Liver_count": liver_count,
                "Liver_total": liver_total,
                "Liver_percent": liver_count / liver_total * 100 if liver_total else np.nan,
                "Serum_count": serum_count,
                "Serum_total": serum_total,
                "Serum_percent": serum_count / serum_total * 100 if serum_total else np.nan,
                "Background_count": background_count,
                "Background_total": adjusted_background_total,
                "Background_percent": background_count / adjusted_background_total * 100,
                f"pvalue_{test_method}_liver_vs_background": liver_vs_background_pvalue,
                f"pvalue_{test_method}_serum_vs_background": serum_vs_background_pvalue,
            }
        )
        remaining_totals["Liver"] -= liver_count
        remaining_totals["Serum"] -= serum_count
        remaining_background_total -= background_count

    table = pd.DataFrame(rows)
    liver_pvalue_col = f"pvalue_{test_method}_liver_vs_background"
    serum_pvalue_col = f"pvalue_{test_method}_serum_vs_background"
    table["pvalue_bh_liver_vs_background"] = bh_adjust(table[liver_pvalue_col].tolist())
    table["pvalue_bh_serum_vs_background"] = bh_adjust(table[serum_pvalue_col].tolist())
    table["significant_bh_0.05_liver_vs_background"] = table["pvalue_bh_liver_vs_background"] < 0.05
    table["significant_bh_0.05_serum_vs_background"] = table["pvalue_bh_serum_vs_background"] < 0.05
    return table


def make_original_count_table(extracted: pd.DataFrame, background_counts: Counter, background_total: int) -> pd.DataFrame:
    valid = extracted[extracted["Valid_motif"]].copy()
    totals = valid.groupby("Dataset").size().to_dict()
    counts = {
        dataset: Counter(group["Motif"])
        for dataset, group in valid.groupby("Dataset", sort=False)
    }

    motifs = set()
    for counter in counts.values():
        motifs.update(counter)
    motifs.update(background_counts)

    other_motifs = sorted(
        (motif for motif in motifs if motif not in MAIN_MOTIFS),
        key=lambda motif: (-(counts["Liver"][motif] + counts["Serum"][motif]), motif),
    )
    motif_order = [motif for motif in MAIN_MOTIFS if motif in motifs] + other_motifs

    rows = []
    for motif in motif_order:
        liver_count = counts["Liver"][motif]
        serum_count = counts["Serum"][motif]
        liver_total = totals["Liver"]
        serum_total = totals["Serum"]
        background_count = background_counts[motif]
        rows.append(
            {
                "Motif": motif,
                "Liver_count": liver_count,
                "Liver_total": liver_total,
                "Liver_percent": liver_count / liver_total * 100,
                "Serum_count": serum_count,
                "Serum_total": serum_total,
                "Serum_percent": serum_count / serum_total * 100,
                "Background_count": background_count,
                "Background_total": background_total,
                "Background_percent": background_count / background_total * 100,
                "pvalue_fisher_liver_vs_background": fisher_two_sided(
                    liver_count,
                    liver_total - liver_count,
                    background_count,
                    background_total - background_count,
                ),
                "pvalue_fisher_serum_vs_background": fisher_two_sided(
                    serum_count,
                    serum_total - serum_count,
                    background_count,
                    background_total - background_count,
                ),
            }
        )

    table = pd.DataFrame(rows)
    table["pvalue_bh_liver_vs_background"] = bh_adjust(table["pvalue_fisher_liver_vs_background"].tolist())
    table["pvalue_bh_serum_vs_background"] = bh_adjust(table["pvalue_fisher_serum_vs_background"].tolist())
    table["significant_bh_0.05_liver_vs_background"] = table["pvalue_bh_liver_vs_background"] < 0.05
    table["significant_bh_0.05_serum_vs_background"] = table["pvalue_bh_serum_vs_background"] < 0.05
    return table


def save_plot(table: pd.DataFrame) -> None:
    motifs = table["Motif"].tolist()
    y = np.arange(len(motifs))
    liver = table["Liver_percent"].to_numpy()
    serum = table["Serum_percent"].to_numpy()
    plot_liver = np.nan_to_num(liver, nan=0.0)
    plot_serum = np.nan_to_num(serum, nan=0.0)
    left_percent_limit = 40
    right_percent_limit = int(np.ceil((float(np.nanmax(liver)) + 5) / 10) * 10)

    fig, ax_pct = plt.subplots(figsize=(8.4, 0.38 * len(motifs) + 1.9), dpi=300, constrained_layout=True)
    ax_pct.axvline(0, color="#777777", linewidth=0.9)

    serum_pvalues = table["pvalue_fisher_serum_vs_background"].clip(lower=0, upper=1).to_numpy(dtype=float)
    liver_pvalues = table["pvalue_fisher_liver_vs_background"].clip(lower=0, upper=1).to_numpy(dtype=float)
    serum_scores = np.array([pvalue_score(pvalue) for pvalue in serum_pvalues])
    liver_scores = np.array([pvalue_score(pvalue) for pvalue in liver_pvalues])
    serum_sizes = 22 + np.nan_to_num(serum_scores, nan=0.0) * 12
    liver_sizes = 22 + np.nan_to_num(liver_scores, nan=0.0) * 12

    def label_gap(marker_size: float) -> float:
        return 2.0 + 0.09 * float(np.sqrt(max(marker_size, 0.0)))

    for yy, value in zip(y, plot_serum):
        ax_pct.hlines(
            yy,
            -value,
            0,
            color="#4C92D9",
            linewidth=2.2,
            alpha=0.72,
            zorder=2,
        )
    for yy, value in zip(y, plot_liver):
        ax_pct.hlines(
            yy,
            0,
            value,
            color="#EA7048",
            linewidth=2.2,
            alpha=0.72,
            zorder=2,
        )

    ax_pct.scatter(
        -plot_serum,
        y,
        s=serum_sizes,
        color="#4C92D9",
        edgecolor="white",
        linewidth=0.65,
        alpha=0.88,
        label="Plasma",
        zorder=4,
    )
    ax_pct.scatter(
        plot_liver,
        y,
        s=liver_sizes,
        color="#EA7048",
        edgecolor="white",
        linewidth=0.65,
        alpha=0.88,
        label="Liver",
        zorder=4,
    )

    for idx, row in table.iterrows():
        yy = y[idx]
        serum_label = "NA" if pd.isna(serum[idx]) else f"{serum[idx]:.1f}%"
        liver_label = "NA" if pd.isna(liver[idx]) else f"{liver[idx]:.1f}%"
        serum_label_x = -max(plot_serum[idx] + label_gap(serum_sizes[idx]), 6.8)
        liver_label_x = max(plot_liver[idx] + label_gap(liver_sizes[idx]), 6.8)
        ax_pct.text(
            serum_label_x,
            yy,
            serum_label,
            ha="right",
            va="center",
            color="#4C92D9",
            fontsize=9.5,
            fontweight="bold",
        )
        ax_pct.text(
            0,
            yy,
            row["Motif"],
            ha="center",
            va="center",
            fontsize=10.5,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 3.0, "alpha": 1.0},
            zorder=8,
        )
        ax_pct.text(
            liver_label_x,
            yy,
            liver_label,
            ha="left",
            va="center",
            color="#EA7048",
            fontsize=9.5,
            fontweight="bold",
        )

    ax_pct.set_ylim(-0.8, len(motifs) - 0.2)
    ax_pct.invert_yaxis()
    ax_pct.set_yticks([])

    ax_pct.set_xlim(-(left_percent_limit + 6), right_percent_limit + 6)
    percent_ticks = np.arange(-left_percent_limit, right_percent_limit + 1, 10)
    ax_pct.set_xticks(percent_ticks)
    ax_pct.set_xticklabels([f"{abs(int(tick))}%" for tick in percent_ticks], fontweight="bold", fontsize=10)
    ax_pct.xaxis.set_label_position("bottom")
    ax_pct.xaxis.tick_bottom()
    ax_pct.tick_params(axis="x", width=1.2, length=5)
    ax_pct.set_xlabel("Percentage (%)", fontsize=12, fontweight="bold", labelpad=10)
    ax_pct.grid(axis="x", color="#E0E0E0", linewidth=0.7)
    ax_pct.set_axisbelow(True)

    ax_pct.plot([-left_percent_limit, 0], [0, 0], transform=ax_pct.get_xaxis_transform(), clip_on=False, color="#4C92D9", linewidth=1.8)
    ax_pct.plot([0, right_percent_limit], [0, 0], transform=ax_pct.get_xaxis_transform(), clip_on=False, color="#EA7048", linewidth=1.8)

    ax_pct.text(-left_percent_limit / 2, -0.62, "Plasma", ha="center", va="center", color="#4C92D9", fontsize=13, fontweight="bold")
    ax_pct.text(right_percent_limit / 2, -0.62, "Liver", ha="center", va="center", color="#EA7048", fontsize=13, fontweight="bold")
    legend_sizes = [1, 3, 10]
    handles = [
        ax_pct.scatter([], [], s=22 + size * 12, color="#777777", edgecolor="white", linewidth=0.65)
        for size in legend_sizes
    ]
    labels = [f"-log10(p)={size}" for size in legend_sizes]
    ax_pct.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.10),
        ncol=3,
        frameon=False,
        prop={"size": 8.5, "weight": "bold"},
    )

    for spine in ["left", "right"]:
        ax_pct.spines[spine].set_visible(False)
    for spine in ["top", "bottom"]:
        ax_pct.spines[spine].set_visible(False)

    fig.savefig(OUTPUT_PNG, bbox_inches="tight")
    fig.savefig(OUTPUT_SVG, bbox_inches="tight")
    plt.close(fig)


@plt.rc_context({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "svg.fonttype": "none",
    "savefig.bbox": None,
})
def save_single_lollipop_plot(
    table: pd.DataFrame,
    label: str,
    percent_col: str,
    pvalue_col: str,
    adjusted_pvalue_col: str,
    color: str,
    output_png: Path,
    output_svg: Path,
    percent_limit: int,
    direction: str = "right",
) -> None:
    motifs = table["Motif"].tolist()
    y = np.arange(len(motifs))
    percent = table[percent_col].to_numpy()
    plot_percent = np.nan_to_num(percent, nan=0.0)
    pvalues = table[pvalue_col].clip(lower=0, upper=1).to_numpy(dtype=float)
    scores = np.array([pvalue_score(pvalue) for pvalue in pvalues])
    sizes = 22 + np.nan_to_num(scores, nan=0.0) * 12
    significant = table[adjusted_pvalue_col].to_numpy(dtype=float) < 0.05
    gray = "#999999"
    point_colors = np.where(significant, color, gray)
    sign = -1 if direction == "left" else 1
    signed_percent = plot_percent * sign

    height = (0.38 * len(motifs) + 1.75) * 0.8
    fig, ax = plt.subplots(figsize=(2.75, height), dpi=300)
    if direction == "left":
        fig.subplots_adjust(left=0.09, right=0.70, bottom=0.29, top=0.93)
        ax.yaxis.tick_right()
    else:
        fig.subplots_adjust(left=0.30, right=0.91, bottom=0.29, top=0.93)
    for yy, value, point_color in zip(y, signed_percent, point_colors):
        ax.hlines(
            yy,
            0,
            value,
            color=point_color,
            linewidth=2.2,
            alpha=0.72,
            zorder=2,
        )

    ax.scatter(
        signed_percent,
        y,
        s=sizes,
        color=point_colors,
        edgecolor="white",
        linewidth=0.65,
        alpha=0.88,
        clip_on=False,
        zorder=4,
    )

    for idx, value in enumerate(percent):
        value_label = "NA" if pd.isna(value) else f"{value:.1f}%"
        # Scatter sizes are in points squared; keep a physical gap to each circle.
        label_gap = float(np.sqrt(sizes[idx])) / 2 + 6
        label_ha = "right" if direction == "left" else "left"
        ax.annotate(
            value_label,
            xy=(signed_percent[idx], y[idx]),
            xytext=(sign * label_gap, 0),
            textcoords="offset points",
            ha=label_ha,
            va="center",
            color=point_colors[idx],
            fontsize=13.5,
            fontweight="bold",
        )

    ax.set_title(label, color=color, fontsize=17, fontweight="bold", pad=8)
    ax.set_yticks(y)
    ax.set_yticklabels(motifs, fontsize=14.5, fontweight="bold")
    ax.set_ylim(-0.8, len(motifs) - 0.2)
    ax.invert_yaxis()

    if direction == "left":
        ax.set_xlim(-percent_limit, 0)
        percent_ticks = np.arange(-percent_limit, 1, 10)
        axis_line = [-percent_limit, 0]
    else:
        ax.set_xlim(0, percent_limit)
        percent_ticks = np.arange(0, percent_limit + 1, 20)
        axis_line = [0, percent_limit]
    ax.set_xticks(percent_ticks)
    ax.set_xticklabels([f"{abs(int(tick))}%" for tick in percent_ticks], fontweight="bold", fontsize=14)
    ax.tick_params(axis="x", width=1.2, length=5)
    ax.tick_params(axis="y", length=0, pad=12)
    ax.set_xlabel("Percentage (%)", fontsize=16, fontweight="bold", labelpad=10)
    ax.grid(axis="x", color="#E0E0E0", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.plot(axis_line, [0, 0], transform=ax.get_xaxis_transform(), clip_on=False, color=color, linewidth=1.8)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for annotation in ax.texts:
        bounds = annotation.get_window_extent(renderer)
        if bounds.x0 < ax.bbox.x0 or bounds.x1 > ax.bbox.x1:
            offset_x, offset_y = annotation.get_position()
            annotation.set_position((-offset_x, offset_y))
            annotation.set_ha("left" if direction == "left" else "right")
            annotation.set_bbox({"facecolor": "white", "edgecolor": "none", "pad": 0.5})
            annotation.set_zorder(5)

    legend_sizes = [1, 3, 10]
    handles = [
        ax.scatter([], [], s=22 + size * 12, color="#777777", edgecolor="white", linewidth=0.65)
        for size in legend_sizes
    ]
    labels = [str(size) for size in legend_sizes]
    fig.legend(
        handles,
        labels,
        title="-log10(p)",
        title_fontproperties={"size": 12.5, "weight": "bold"},
        loc="lower center",
        bbox_to_anchor=(0.5, 0.115),
        ncol=3,
        handlelength=1.0,
        handletextpad=0.5,
        columnspacing=1.0,
        frameon=False,
        prop={"size": 12.5, "weight": "bold"},
    )
    significance_handles = [
        ax.scatter([], [], s=70, color=legend_color, edgecolor="white", linewidth=0.65)
        for legend_color in (color, gray)
    ]
    fig.legend(
        significance_handles,
        ["BH p < 0.05", "BH p >= 0.05"],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        ncol=1,
        frameon=False,
        prop={"size": 12.5, "weight": "bold"},
    )

    for spine in ["left", "right", "top", "bottom"]:
        ax.spines[spine].set_visible(False)

    fig.savefig(output_png)
    fig.savefig(output_svg)
    plt.close(fig)


def pvalue_score(pvalue: float) -> float:
    if pd.isna(pvalue):
        return np.nan
    return min(-np.log10(max(float(pvalue), 1e-300)), 20.0)


def save_pvalue_plot(
    table: pd.DataFrame,
    output_png: Path,
    output_svg: Path,
    title: str,
    pvalue_prefix: str,
) -> None:
    motifs = table["Motif"].tolist()
    serum_col = f"pvalue_{pvalue_prefix}_serum_vs_background"
    liver_col = f"pvalue_{pvalue_prefix}_liver_vs_background"
    values = table[[serum_col, liver_col]].to_numpy(dtype=float)
    scores = np.vectorize(pvalue_score)(values)
    masked_scores = np.ma.masked_invalid(scores)

    fig, ax = plt.subplots(figsize=(5.8, 0.38 * len(motifs) + 1.7), dpi=300, constrained_layout=True)
    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad("#F3F3F3")
    image = ax.imshow(masked_scores, aspect="auto", cmap=cmap, vmin=0, vmax=20)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Plasma vs bg", "Liver vs bg"], fontsize=9, fontweight="bold")
    ax.set_yticks(np.arange(len(motifs)))
    ax.set_yticklabels(motifs, fontsize=9, fontweight="bold")
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)

    for row_idx, motif in enumerate(motifs):
        for col_idx, pvalue in enumerate(values[row_idx]):
            label = p_label(pvalue)
            color = "white" if not pd.isna(pvalue) and pvalue_score(pvalue) >= 8 else "#222222"
            ax.text(col_idx, row_idx, label, ha="center", va="center", fontsize=8, color=color)

    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="both", length=0)
    ax.set_xticks(np.arange(-0.5, 2, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(motifs), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)

    cbar = fig.colorbar(image, ax=ax, fraction=0.05, pad=0.04)
    cbar.set_label("-log10(p), capped at 20", fontsize=8)
    cbar.ax.tick_params(labelsize=8)

    fig.savefig(output_png, bbox_inches="tight")
    fig.savefig(output_svg, bbox_inches="tight")
    plt.close(fig)


def write_csv_with_fallback(df: pd.DataFrame, path: Path) -> Path:
    try:
        df.to_csv(path, index=False)
        return path
    except PermissionError:
        fallback = path.with_name(f"{path.stem}_updated{path.suffix}")
        df.to_csv(fallback, index=False)
        return fallback


def write_workbook_with_fallback(
    path: Path,
    table: pd.DataFrame,
    binomial_table: pd.DataFrame,
    original_table: pd.DataFrame,
    background_table: pd.DataFrame,
    background_sites: pd.DataFrame,
    extracted: pd.DataFrame,
) -> Path:
    output_path = path
    try:
        with pd.ExcelWriter(output_path) as writer:
            table.to_excel(writer, sheet_name="motif_counts_pvalues", index=False)
            binomial_table.to_excel(writer, sheet_name="stepwise_binomial_pvalues", index=False)
            original_table.to_excel(writer, sheet_name="original_method_pvalues", index=False)
            background_table.to_excel(writer, sheet_name="background_counts", index=False)
            background_sites.to_excel(writer, sheet_name="background_sites", index=False)
            extracted.to_excel(writer, sheet_name="extracted_seqwindows", index=False)
    except PermissionError:
        output_path = path.with_name(f"{path.stem}_updated{path.suffix}")
        with pd.ExcelWriter(output_path) as writer:
            table.to_excel(writer, sheet_name="motif_counts_pvalues", index=False)
            binomial_table.to_excel(writer, sheet_name="stepwise_binomial_pvalues", index=False)
            original_table.to_excel(writer, sheet_name="original_method_pvalues", index=False)
            background_table.to_excel(writer, sheet_name="background_counts", index=False)
            background_sites.to_excel(writer, sheet_name="background_sites", index=False)
            extracted.to_excel(writer, sheet_name="extracted_seqwindows", index=False)
    return output_path


def main() -> None:
    extracted = pd.concat(
        [read_motifs(path, dataset) for dataset, path in INPUTS.items()],
        ignore_index=True,
    )
    background_counts, background_total, background_sites = count_background_motifs(BACKGROUND_FASTA)
    table = make_count_table(extracted, background_counts, background_total, test_method="fisher")
    binomial_table = make_count_table(extracted, background_counts, background_total, test_method="binomial")
    original_table = make_original_count_table(extracted, background_counts, background_total)
    background_table = (
        pd.DataFrame(
            [
                {
                    "Motif": motif,
                    "Background_count": count,
                    "Background_total": background_total,
                    "Background_percent": count / background_total * 100,
                }
                for motif, count in sorted(background_counts.items())
            ]
        )
        .sort_values("Background_count", ascending=False)
        .reset_index(drop=True)
    )

    output_xlsx = write_workbook_with_fallback(
        OUTPUT_XLSX,
        table,
        binomial_table,
        original_table,
        background_table,
        background_sites,
        extracted,
    )

    output_csv = write_csv_with_fallback(table, OUTPUT_CSV)
    output_binomial_csv = write_csv_with_fallback(binomial_table, OUTPUT_BINOMIAL_CSV)
    output_original_csv = write_csv_with_fallback(original_table, OUTPUT_ORIGINAL_CSV)
    save_plot(original_table)
    save_single_lollipop_plot(
        original_table,
        "Liver",
        "Liver_percent",
        "pvalue_fisher_liver_vs_background",
        "pvalue_bh_liver_vs_background",
        "#EA7048",
        OUTPUT_LIVER_PNG,
        OUTPUT_LIVER_SVG,
        percent_limit=60,
    )
    save_single_lollipop_plot(
        original_table,
        "Plasma",
        "Serum_percent",
        "pvalue_fisher_serum_vs_background",
        "pvalue_bh_serum_vs_background",
        "#4C92D9",
        OUTPUT_PLASMA_PNG,
        OUTPUT_PLASMA_SVG,
        percent_limit=40,
        direction="left",
    )
    save_pvalue_plot(
        table,
        PVALUE_PLOTS["stepwise_fisher"][0],
        PVALUE_PLOTS["stepwise_fisher"][1],
        "Stepwise Fisher exact p values",
        "fisher",
    )
    save_pvalue_plot(
        binomial_table,
        PVALUE_PLOTS["stepwise_binomial"][0],
        PVALUE_PLOTS["stepwise_binomial"][1],
        "Stepwise exact binomial p values",
        "binomial",
    )
    save_pvalue_plot(
        original_table,
        PVALUE_PLOTS["original_fisher"][0],
        PVALUE_PLOTS["original_fisher"][1],
        "Original fixed-denominator Fisher p values",
        "fisher",
    )

    print(table.to_string(index=False))
    print(f"\nSaved: {output_xlsx}")
    print(f"Saved: {output_csv}")
    print(f"Saved: {output_binomial_csv}")
    print(f"Saved: {output_original_csv}")
    print(f"Saved: {OUTPUT_PNG}")
    print(f"Saved: {OUTPUT_SVG}")
    print(f"Saved: {OUTPUT_LIVER_PNG}")
    print(f"Saved: {OUTPUT_LIVER_SVG}")
    print(f"Saved: {OUTPUT_PLASMA_PNG}")
    print(f"Saved: {OUTPUT_PLASMA_SVG}")
    for png_path, svg_path in PVALUE_PLOTS.values():
        print(f"Saved: {png_path}")
        print(f"Saved: {svg_path}")


if __name__ == "__main__":
    main()
