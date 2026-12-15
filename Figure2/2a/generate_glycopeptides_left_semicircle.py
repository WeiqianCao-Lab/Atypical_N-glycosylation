from pathlib import Path
import math

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Wedge
import pandas as pd


INPUT_XLSX = Path("Atypical-Statistics-main.xlsx")
OUTPUT_BASE = Path("glycopeptides_left_semicircle_ratio")


def as_fraction(value):
    value = float(value)
    return value / 100.0 if value > 1 else value


def main():
    df = pd.read_excel(INPUT_XLSX, sheet_name="Glycopeptides")
    df = df.rename(columns={df.columns[0]: "Sample"})
    df = df[["Sample", "Atypical Percentage", "Typical Percentage"]].dropna()

    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    atypical_color = "#66D4CF"
    typical_color = "#A565D9"
    outline_color = "#050505"
    label_color = "#000000"

    fig, ax = plt.subplots(figsize=(9.15, 9.9), subplot_kw={"aspect": "equal"})
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    outer_radius = 3.8
    ring_width = 0.14625
    ring_gap = 0.10375
    start_angle = 90.0
    end_angle = 270.0
    total_angle = end_angle - start_angle

    for i, row in df.iterrows():
        radius = outer_radius - i * (ring_width + ring_gap)
        atypical = as_fraction(row["Atypical Percentage"])
        typical = as_fraction(row["Typical Percentage"])
        if not math.isclose(atypical + typical, 1.0, rel_tol=0.0, abs_tol=0.01):
            typical = max(0.0, 1.0 - atypical)

        split_angle = start_angle + total_angle * atypical

        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                start_angle,
                split_angle,
                width=ring_width,
                facecolor=atypical_color,
                edgecolor=outline_color,
                linewidth=0.75,
            )
        )
        ax.add_patch(
            Wedge(
                (0, 0),
                radius,
                split_angle,
                end_angle,
                width=ring_width,
                facecolor=typical_color,
                edgecolor=outline_color,
                linewidth=0.75,
            )
        )

        # Show the sample name at the right-hand end of each semicircle, matching
        # the reference style while using a slight vertical offset to reduce overlap.
        label_radius = radius - ring_width / 2.0
        y = -label_radius
        ax.text(
            0.11,
            y,
            row["Sample"],
            color=label_color,
            ha="left",
            va="center",
            fontsize=12.5,
            fontweight="bold",
        )

        pct_label_radius = radius - ring_width / 2.0
        pct_y = pct_label_radius
        ax.text(
            0.11,
            pct_y,
            "%.1f%%" % (atypical * 100.0),
            color=label_color,
            ha="left",
            va="center",
            fontsize=11.6,
            fontweight="bold",
        )

    ax.legend(
        handles=[
            Patch(facecolor=atypical_color, edgecolor="none", label="Atypical Percentage"),
            Patch(facecolor=typical_color, edgecolor="none", label="Typical Percentage"),
        ],
        loc="center right",
        bbox_to_anchor=(-4.05, 0),
        bbox_transform=ax.transData,
        frameon=False,
        fontsize=12.8,
        handlelength=1.2,
        handleheight=1.2,
    )

    ax.text(
        -2.35,
        -5.15,
        "Glycopeptides",
        ha="center",
        va="center",
        fontsize=20,
        fontweight="bold",
        color="#202020",
    )

    ax.set_xlim(-5.35, 1.05)
    ax.set_ylim(-5.45, 5.18)
    ax.axis("off")
    fig.tight_layout(pad=0.05)

    fig.savefig(OUTPUT_BASE.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(OUTPUT_BASE.with_suffix(".svg"), bbox_inches="tight")


if __name__ == "__main__":
    main()
