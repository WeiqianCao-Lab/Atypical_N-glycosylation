from __future__ import annotations

from pathlib import Path
import csv
import math
import re
import xml.etree.ElementTree as ET

import matplotlib as mpl
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from scipy import stats


SOURCE = Path(r"C:\Users\IBS\Desktop\Figure-Data\Figure3\3e\Atypical-v2.xlsx")
OUTPUT_DIR = Path("outputs") / "atypical_v2_glycopeptide_boxplot"
FIGURE_BASE = OUTPUT_DIR / "glycopeptide_boxplot"
STATS_PATH = OUTPUT_DIR / "glycopeptide_statistics.csv"
SOURCE_DATA_PATH = OUTPUT_DIR / "glycopeptide_source_data.csv"
NOTES_PATH = OUTPUT_DIR / "analysis_notes.txt"

GROUPS = ("Normal", "Normal + AGP")
COLORS = {
    "Normal": "#58C89A",
    "Normal + AGP": "#EF8177",
}


def normalize_glycan(value: object) -> str:
    return re.sub(r"\s+", " ", str(value).strip())


def bh_adjust(p_values: list[float]) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted_ranked = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted_ranked = np.minimum.accumulate(adjusted_ranked[::-1])[::-1]
    adjusted_ranked = np.clip(adjusted_ranked, 0.0, 1.0)
    adjusted = np.empty_like(adjusted_ranked)
    adjusted[order] = adjusted_ranked
    return adjusted


def significance_label(q_value: float) -> str:
    if q_value < 0.0001:
        return "****"
    if q_value < 0.001:
        return "***"
    if q_value < 0.01:
        return "**"
    if q_value < 0.05:
        return "*"
    return "ns"


def load_data() -> list[dict[str, object]]:
    workbook = openpyxl.load_workbook(SOURCE, data_only=True, read_only=True)
    worksheet = workbook[workbook.sheetnames[0]]
    headers = [cell.value for cell in next(worksheet.iter_rows(min_row=1, max_row=1))]
    required = {
        "Peptide",
        "Proteins",
        "ProSites",
        "Glycan(H,N,A,F,pH)",
        "CWQ-Serum-AtypGP-Normal-1904-rep1",
        "CWQ-Serum-AtypGP-Normal-1904-rep2",
        "CWQ-Serum-AtypGP-Normal-1904-rep3",
        "CWQ-Serum-AtypGP-Normal-withAGP-1904-rep1",
        "CWQ-Serum-AtypGP-Normal-withAGP-1904-rep2",
        "CWQ-Serum-AtypGP-Normal-withAGP-1904-rep3",
    }
    missing = required.difference(headers)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    index = {name: headers.index(name) for name in required}

    normal_columns = [
        index[f"CWQ-Serum-AtypGP-Normal-1904-rep{i}"] for i in range(1, 4)
    ]
    agp_columns = [
        index[f"CWQ-Serum-AtypGP-Normal-withAGP-1904-rep{i}"] for i in range(1, 4)
    ]
    records: list[dict[str, object]] = []
    for row in worksheet.iter_rows(min_row=2, values_only=True):
        peptide = str(row[index["Peptide"]])
        protein = str(row[index["Proteins"]])
        site = str(row[index["ProSites"]])
        glycan = normalize_glycan(row[index["Glycan(H,N,A,F,pH)"]])
        normal = np.asarray([row[col] for col in normal_columns], dtype=float)
        with_agp = np.asarray([row[col] for col in agp_columns], dtype=float)
        if np.any(~np.isfinite(normal)) or np.any(~np.isfinite(with_agp)):
            raise ValueError(f"Non-finite value detected for {protein}_{site}_{glycan}")
        if np.any(normal <= 0) or np.any(with_agp <= 0):
            raise ValueError(f"Non-positive value prevents log2 transform for {protein}_{site}_{glycan}")
        records.append(
            {
                "peptide": peptide,
                "protein": protein,
                "site": site,
                "glycan": glycan,
                "label": f"{protein}_{site}_{glycan}",
                "Normal": normal,
                "Normal + AGP": with_agp,
            }
        )
    return records


def calculate_statistics(records: list[dict[str, object]]) -> list[dict[str, object]]:
    statistics: list[dict[str, object]] = []
    p_values: list[float] = []
    for record in records:
        normal_log2 = np.log2(np.asarray(record["Normal"], dtype=float))
        agp_log2 = np.log2(np.asarray(record["Normal + AGP"], dtype=float))
        test = stats.ttest_ind(normal_log2, agp_log2, equal_var=False, alternative="two-sided")
        p_value = float(test.pvalue)
        p_values.append(p_value)
        statistics.append(
            {
                "glycopeptide": record["label"],
                "peptide": record["peptide"],
                "protein": record["protein"],
                "site": record["site"],
                "glycan": record["glycan"],
                "n_normal": len(normal_log2),
                "n_normal_plus_agp": len(agp_log2),
                "mean_log2_normal": float(np.mean(normal_log2)),
                "mean_log2_normal_plus_agp": float(np.mean(agp_log2)),
                "log2_fc_agp_vs_normal": float(np.mean(agp_log2) - np.mean(normal_log2)),
                "geometric_mean_fold_change": float(2 ** (np.mean(agp_log2) - np.mean(normal_log2))),
                "welch_t_statistic": float(test.statistic),
                "p_value": p_value,
            }
        )
    q_values = bh_adjust(p_values)
    for result, q_value in zip(statistics, q_values):
        result["q_value_bh"] = float(q_value)
        result["significance"] = significance_label(float(q_value))
    return statistics


def write_tables(records: list[dict[str, object]], statistics: list[dict[str, object]]) -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    stats_fields = list(statistics[0].keys())
    with STATS_PATH.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=stats_fields)
        writer.writeheader()
        writer.writerows(statistics)

    source_fields = [
        "glycopeptide",
        "peptide",
        "protein",
        "site",
        "glycan",
        "group",
        "replicate",
        "intensity",
        "log2_intensity",
    ]
    with SOURCE_DATA_PATH.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=source_fields)
        writer.writeheader()
        for record in records:
            for group in GROUPS:
                for replicate, intensity in enumerate(np.asarray(record[group], dtype=float), start=1):
                    writer.writerow(
                        {
                            "glycopeptide": record["label"],
                            "peptide": record["peptide"],
                            "protein": record["protein"],
                            "site": record["site"],
                            "glycan": record["glycan"],
                            "group": group,
                            "replicate": replicate,
                            "intensity": intensity,
                            "log2_intensity": math.log2(intensity),
                        }
                    )


def style_boxplot(boxplot: dict[str, object], color: str) -> None:
    for box in boxplot["boxes"]:
        box.set_facecolor(color)
        box.set_edgecolor(color)
        box.set_alpha(0.42)
        box.set_linewidth(1.1)
    for whisker in boxplot["whiskers"]:
        whisker.set_color(color)
        whisker.set_linewidth(1.0)
    for cap in boxplot["caps"]:
        cap.set_color(color)
        cap.set_linewidth(1.0)
    for median in boxplot["medians"]:
        median.set_color("#222222")
        median.set_linewidth(1.25)


def draw_figure(records: list[dict[str, object]], statistics: list[dict[str, object]]) -> None:
    fm.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial"],
            "font.weight": "bold",
            "svg.fonttype": "none",
            "font.size": 11,
            "axes.labelsize": 12,
            "axes.labelweight": "bold",
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 10.2,
            "ytick.labelsize": 11,
            "legend.fontsize": 11,
        }
    )

    x = np.arange(len(records), dtype=float)
    offset = 0.18
    normal_positions = x - offset
    agp_positions = x + offset
    normal_data = [np.log2(np.asarray(record["Normal"], dtype=float)) for record in records]
    agp_data = [np.log2(np.asarray(record["Normal + AGP"], dtype=float)) for record in records]

    fig, ax = plt.subplots(figsize=(9.1, 6.4))
    normal_boxes = ax.boxplot(
        normal_data,
        positions=normal_positions,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        manage_ticks=False,
    )
    agp_boxes = ax.boxplot(
        agp_data,
        positions=agp_positions,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        manage_ticks=False,
    )
    style_boxplot(normal_boxes, COLORS["Normal"])
    style_boxplot(agp_boxes, COLORS["Normal + AGP"])

    point_jitter = np.asarray([-0.045, 0.0, 0.045])
    for idx, (normal_values, agp_values) in enumerate(zip(normal_data, agp_data)):
        ax.scatter(
            normal_positions[idx] + point_jitter,
            normal_values,
            s=25,
            color=COLORS["Normal"],
            edgecolor="white",
            linewidth=0.55,
            zorder=4,
        )
        ax.scatter(
            agp_positions[idx] + point_jitter,
            agp_values,
            s=25,
            color=COLORS["Normal + AGP"],
            edgecolor="white",
            linewidth=0.55,
            zorder=4,
        )

    all_values = np.concatenate([np.concatenate(normal_data), np.concatenate(agp_data)])
    value_min = float(np.min(all_values))
    value_max = float(np.max(all_values))
    value_span = value_max - value_min
    bracket_height = max(0.15, value_span * 0.018)
    text_gap = max(0.09, value_span * 0.012)
    annotation_tops: list[float] = []
    for idx, result in enumerate(statistics):
        local_max = max(float(np.max(normal_data[idx])), float(np.max(agp_data[idx])))
        bracket_y = local_max + max(0.28, value_span * 0.035)
        left = normal_positions[idx]
        right = agp_positions[idx]
        ax.plot(
            [left, left, right, right],
            [bracket_y, bracket_y + bracket_height, bracket_y + bracket_height, bracket_y],
            color="#252525",
            linewidth=0.75,
            clip_on=False,
        )
        ax.text(
            idx,
            bracket_y + bracket_height + text_gap,
            str(result["significance"]),
            ha="center",
            va="bottom",
            fontsize=11.2,
            fontweight="bold",
            color="#202020",
            clip_on=False,
        )
        annotation_tops.append(bracket_y + bracket_height + text_gap + 0.25)

    ax.set_xticks(x)
    ax.set_xticklabels(
        [str(record["label"]) for record in records],
        rotation=63,
        ha="right",
        rotation_mode="anchor",
        fontweight="bold",
    )
    ax.set_xlabel("Glycopeptide", fontweight="bold", labelpad=18)
    ax.set_ylabel("Log2 intensity", fontweight="bold")
    ax.set_xlim(-0.82, len(records) - 0.38)
    ax.set_ylim(value_min - max(0.4, value_span * 0.05), max(annotation_tops) + 0.25)
    ax.yaxis.grid(True, color="#E3E6E8", linewidth=0.65)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=4.5, width=0.9, pad=7)
    ax.tick_params(axis="y", length=3.5, width=0.8)
    for tick_label in ax.get_yticklabels():
        tick_label.set_fontweight("bold")
    ax.spines["left"].set_color("#222222")
    ax.spines["bottom"].set_color("#222222")

    handles = [
        mpl.lines.Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=6,
            markerfacecolor=COLORS[group],
            markeredgecolor="white",
            label=group,
        )
        for group in GROUPS
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 1.015),
        ncol=2,
        borderaxespad=0,
        handletextpad=0.4,
        columnspacing=1.4,
        frameon=False,
        prop={"family": "Arial", "size": 11, "weight": "bold"},
    )
    ax.text(
        1.0,
        1.01,
        "Welch t-test on log2 intensity; BH-adjusted q values",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=10.2,
        fontweight="bold",
        color="#555555",
    )

    fig.subplots_adjust(left=0.105, right=0.995, top=0.88, bottom=0.58)
    fig.savefig(FIGURE_BASE.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(FIGURE_BASE.with_suffix(".svg"), facecolor="white")
    plt.close(fig)


def verify_outputs(records: list[dict[str, object]], statistics: list[dict[str, object]]) -> None:
    png_path = FIGURE_BASE.with_suffix(".png")
    svg_path = FIGURE_BASE.with_suffix(".svg")
    for path in (png_path, svg_path, STATS_PATH, SOURCE_DATA_PATH):
        if not path.exists() or path.stat().st_size == 0:
            raise RuntimeError(f"Missing or empty output: {path}")
    svg_text = svg_path.read_text(encoding="utf-8")
    ET.fromstring(svg_text)
    if "Arial" not in svg_text:
        raise RuntimeError("Arial font declaration not found in SVG")
    if svg_text.count("<text") < len(records) + 5:
        raise RuntimeError("SVG text was not retained as editable text")
    if len(statistics) != len(records):
        raise RuntimeError("Statistics record count mismatch")
    if any(not (0 <= float(row["q_value_bh"]) <= 1) for row in statistics):
        raise RuntimeError("Invalid BH-adjusted q value")

    notes = (
        "Core conclusion: Each glycopeptide is compared between Normal and Normal + AGP.\n"
        "Figure archetype: quantitative grid (single grouped boxplot panel).\n"
        "Backend: Python only.\n"
        "Transform: log2 of positive raw intensity.\n"
        "Center/spread: box shows median and interquartile range; whiskers use the default 1.5 x IQR rule.\n"
        "Points: all three replicate values are shown.\n"
        "Test: independent two-sided Welch t-test for each glycopeptide on log2 intensity.\n"
        "Multiple-comparison correction: Benjamini-Hochberg across 10 glycopeptides.\n"
        "P-value display: ns q >= 0.05; * q < 0.05; ** q < 0.01; *** q < 0.001; **** q < 0.0001.\n"
        "n definition: three columns per condition in the source workbook; biological versus technical status is not specified.\n"
        "Reviewer risk: inferential claims are limited until replicate type and pairing are confirmed.\n"
    )
    NOTES_PATH.write_text(notes, encoding="utf-8")


def main() -> None:
    records = load_data()
    if len(records) != 10:
        raise ValueError(f"Expected 10 glycopeptides, found {len(records)}")
    statistics = calculate_statistics(records)
    write_tables(records, statistics)
    draw_figure(records, statistics)
    verify_outputs(records, statistics)
    for row in statistics:
        print(
            f"{row['glycopeptide']}\t"
            f"log2FC={row['log2_fc_agp_vs_normal']:.3f}\t"
            f"p={row['p_value']:.6g}\t"
            f"q={row['q_value_bh']:.6g}\t"
            f"{row['significance']}"
        )


if __name__ == "__main__":
    main()
