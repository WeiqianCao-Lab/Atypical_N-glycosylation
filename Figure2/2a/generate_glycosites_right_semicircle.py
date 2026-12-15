from pathlib import Path
import math

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Wedge
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
INPUT_XLSX = BASE_DIR / "Atypical-Statistics-main.xlsx"
OUTPUT_BASE = Path("glycosites_right_semicircle_ratio")


def as_fraction(value):
    value = float(value)
    return value / 100.0 if value > 1 else value


def main():
    df = pd.read_excel(INPUT_XLSX, sheet_name="Glycosites")
    df = df.rename(columns={df.columns[0]: "Sample"})
    df = df[["Sample", "Atypical Percentage", "Typical Percentage"]].dropna()

    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    atypical_color = "#F28C38"  # orange
    typical_color = "#4A90D9"   # blue
    outline_color = "#050505"
    label_color = "#000000"

    fig, ax = plt.subplots(figsize=(9.15, 9.9), subplot_kw={"aspect": "equal"})
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    outer_radius = 3.8
    ring_width = 0.1243125
    ring_gap = 0.0964375
    # Right semicircle: from bottom (270°) through right (0°) to top (90°/450°)
    start_angle = 270.0
    end_angle = 450.0
    total_angle = end_angle - start_angle  # 180°

    for i, row in df.iterrows():
        radius = outer_radius - i * (ring_width + ring_gap)
        atypical = as_fraction(row["Atypical Percentage"])
        typical = as_fraction(row["Typical Percentage"])
        if not math.isclose(atypical + typical, 1.0, rel_tol=0.0, abs_tol=0.01):
            typical = max(0.0, 1.0 - atypical)

        # Typical from bottom (270°), Atypical at top (450°)
        split_angle = start_angle + total_angle * typical

        # Typical portion (bottom)
        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                start_angle,
                split_angle,
                width=ring_width,
                facecolor=typical_color,
                edgecolor=outline_color,
                linewidth=0.75,
            )
        )
        # Atypical portion (top)
        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                split_angle,
                end_angle,
                width=ring_width,
                facecolor=atypical_color,
                edgecolor=outline_color,
                linewidth=0.75,
            )
        )

        # Sample name at the left side, bottom end of the diameter
        label_radius = radius - ring_width / 2.0
        y = -label_radius
        ax.text(
            -0.11,
            y,
            row["Sample"],
            color=label_color,
            ha="right",
            va="center",
            fontsize=14.5,
            fontweight="bold",
        )

        # Percentage label at the left side, top end (near Atypical arc)
        pct_label_radius = radius - ring_width / 2.0
        pct_y = pct_label_radius
        ax.text(
            -0.11,
            pct_y,
            "%.1f%%" % (atypical * 100.0),
            color=label_color,
            ha="right",
            va="center",
            fontsize=13.6,
            fontweight="bold",
        )

    ax.legend(
        handles=[
            Patch(facecolor=atypical_color, edgecolor="none", label="Atypical Percentage"),
            Patch(facecolor=typical_color, edgecolor="none", label="Typical Percentage"),
        ],
        loc="center left",
        bbox_to_anchor=(4.05, 0),
        bbox_transform=ax.transData,
        frameon=False,
        fontsize=14.8,
        handlelength=1.2,
        handleheight=1.2,
    )

    ax.text(
        2.35,
        -5.15,
        "Glycosites",
        ha="center",
        va="center",
        fontsize=22,
        fontweight="bold",
        color="#202020",
    )

    ax.set_xlim(-1.05, 5.35)
    ax.set_ylim(-5.45, 5.18)
    ax.axis("off")
    fig.tight_layout(pad=0.05)

    fig.savefig(OUTPUT_BASE.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(OUTPUT_BASE.with_suffix(".svg"), bbox_inches="tight")


if __name__ == "__main__":
    main()
