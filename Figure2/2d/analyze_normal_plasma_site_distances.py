from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde


plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["font.size"] = 9
plt.rcParams["font.weight"] = "bold"
plt.rcParams["axes.labelweight"] = "bold"
plt.rcParams["axes.titleweight"] = "bold"
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
plt.rcParams["legend.frameon"] = False


PAIR_ORDER = ["Atypical-associated", "Typical-only"]
PAIR_COLORS = {
    "Atypical-associated": "#0F4D92",
    "Typical-only": "#767676",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Label normal-plasma glycopeptide-spectrum matches, expand protein/site "
            "annotations, calculate adjacent glycosylation-site distances, and plot "
            "their density distributions."
        )
    )
    parser.add_argument(
        "--atypical-csv",
        type=Path,
        default=Path(
            r"C:\Users\IBS\Desktop\Figure-Data\Figure2\2d\Normal-plasma-NGPs-Atypical.csv"
        ),
    )
    parser.add_argument(
        "--all-txt",
        type=Path,
        default=Path(
            r"C:\Users\IBS\Desktop\Figure-Data\Figure2\2d\Normol-plasma-NGP-All.txt"
        ),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs") / "adjacent_site_distance",
    )
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Regenerate figure files from the existing adjacent-pair TSV.",
    )
    return parser.parse_args()


def load_and_label(atypical_csv: Path, all_txt: Path) -> tuple[pd.DataFrame, dict[str, int]]:
    atypical = pd.read_csv(atypical_csv, usecols=["GlySpec"], dtype={"GlySpec": "string"})
    all_data = pd.read_csv(all_txt, sep="\t", dtype="string", keep_default_na=False)

    required = {"GlySpec", "Proteins", "ProSites"}
    missing = required.difference(all_data.columns)
    if missing:
        raise ValueError(f"Missing required columns in all-site file: {sorted(missing)}")

    atypical_specs = set(atypical["GlySpec"].dropna())
    all_data["Type"] = np.where(
        all_data["GlySpec"].isin(atypical_specs), "Atypical", "Canonical"
    )

    observed_atypical = set(all_data.loc[all_data["Type"] == "Atypical", "GlySpec"])
    unmatched = atypical_specs.difference(observed_atypical)
    if unmatched:
        raise ValueError(
            f"{len(unmatched)} atypical GlySpec identifiers were not found in the all-site file."
        )

    audit = {
        "all_rows": len(all_data),
        "atypical_rows": int((all_data["Type"] == "Atypical").sum()),
        "canonical_rows": int((all_data["Type"] == "Canonical").sum()),
        "unique_atypical_glyspec": len(atypical_specs),
    }
    return all_data, audit


def expand_protein_sites(all_data: pd.DataFrame) -> pd.DataFrame:
    extracted = all_data.loc[:, ["Type", "Proteins", "ProSites"]].copy()
    extracted["Proteins"] = extracted["Proteins"].str.split(";")
    extracted["ProSites"] = extracted["ProSites"].str.split(";")

    protein_counts = extracted["Proteins"].str.len()
    site_counts = extracted["ProSites"].str.len()
    mismatched = protein_counts.ne(site_counts)
    if mismatched.any():
        examples = extracted.loc[mismatched].head(3).to_dict("records")
        raise ValueError(
            f"Protein/ProSite split counts differ in {int(mismatched.sum())} rows; "
            f"examples: {examples}"
        )

    expanded = extracted.explode(["Proteins", "ProSites"], ignore_index=True)
    expanded["Proteins"] = expanded["Proteins"].str.strip()
    expanded["ProSites"] = pd.to_numeric(expanded["ProSites"], errors="raise").astype(int)
    if (expanded["ProSites"] <= 0).any():
        raise ValueError("All ProSites values must be positive integers.")
    return expanded


def collapse_to_unique_sites(expanded: pd.DataFrame) -> pd.DataFrame:
    def site_type(values: pd.Series) -> str:
        return "Atypical" if values.eq("Atypical").any() else "Canonical"

    sites = (
        expanded.groupby(["Proteins", "ProSites"], as_index=False, sort=True)["Type"]
        .agg(site_type)
        .sort_values(["Proteins", "ProSites"], kind="stable")
        .reset_index(drop=True)
    )
    return sites


def calculate_adjacent_pairs(sites: pd.DataFrame) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    for protein, group in sites.groupby("Proteins", sort=False):
        group = group.sort_values("ProSites", kind="stable").reset_index(drop=True)
        for i in range(len(group) - 1):
            left = group.iloc[i]
            right = group.iloc[i + 1]
            distance = int(right["ProSites"] - left["ProSites"])
            if distance <= 0:
                raise ValueError(f"Non-positive adjacent-site distance for {protein}: {distance}")
            pair_category = (
                "Atypical-associated"
                if "Atypical" in {left["Type"], right["Type"]}
                else "Typical-only"
            )
            records.append(
                {
                    "Protein": protein,
                    "Site_1": int(left["ProSites"]),
                    "Type_1": left["Type"],
                    "Site_2": int(right["ProSites"]),
                    "Type_2": right["Type"],
                    "Distance_aa": distance,
                    "Pair_category": pair_category,
                }
            )

    pairs = pd.DataFrame.from_records(records)
    missing_groups = set(PAIR_ORDER).difference(pairs["Pair_category"].unique())
    if missing_groups:
        raise ValueError(f"No adjacent pairs were found for: {sorted(missing_groups)}")
    return pairs


def summarize_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for category in PAIR_ORDER:
        distances = pairs.loc[pairs["Pair_category"] == category, "Distance_aa"]
        central_95 = np.quantile(distances.to_numpy(), [0.025, 0.975], method="nearest")
        rows.append(
            {
                "Pair_category": category,
                "n_pairs": len(distances),
                "median_distance_aa": float(distances.median()),
                "mean_distance_aa": float(distances.mean()),
                "sd_distance_aa": float(distances.std(ddof=1)),
                "min_distance_aa": int(distances.min()),
                "q1_distance_aa": float(distances.quantile(0.25)),
                "q3_distance_aa": float(distances.quantile(0.75)),
                "p2_5_distance_aa": int(central_95[0]),
                "p95_distance_aa": float(distances.quantile(0.95)),
                "p97_5_distance_aa": int(central_95[1]),
                "max_distance_aa": int(distances.max()),
            }
        )
    return pd.DataFrame(rows)


def summarize_all_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    distances = pairs["Distance_aa"]
    central_95 = np.quantile(distances.to_numpy(), [0.025, 0.975], method="nearest")
    return pd.DataFrame(
        [
            {
                "Pair_category": "All adjacent pairs",
                "n_pairs": len(distances),
                "median_distance_aa": float(distances.median()),
                "mean_distance_aa": float(distances.mean()),
                "sd_distance_aa": float(distances.std(ddof=1)),
                "min_distance_aa": int(distances.min()),
                "q1_distance_aa": float(distances.quantile(0.25)),
                "q3_distance_aa": float(distances.quantile(0.75)),
                "p2_5_distance_aa": int(central_95[0]),
                "p97_5_distance_aa": int(central_95[1]),
                "max_distance_aa": int(distances.max()),
            }
        ]
    )


def log_kde(distances: np.ndarray, log_grid: np.ndarray) -> np.ndarray:
    log_distances = np.log10(distances.astype(float))
    if len(np.unique(log_distances)) < 2:
        raise ValueError("KDE requires at least two distinct distance values.")
    return gaussian_kde(log_distances)(log_grid)


def plot_density(pairs: pd.DataFrame, output_dir: Path) -> list[Path]:
    all_distances = pairs["Distance_aa"].to_numpy(dtype=float)
    log_min = max(-0.08, np.log10(all_distances.min()) - 0.08)
    log_max = np.log10(all_distances.max()) + 0.08
    log_grid = np.linspace(log_min, log_max, 600)
    x_grid = np.power(10.0, log_grid)

    densities = {}
    for category in PAIR_ORDER:
        values = pairs.loc[pairs["Pair_category"] == category, "Distance_aa"].to_numpy()
        densities[category] = log_kde(values, log_grid)
    common_ymax = max(float(y.max()) for y in densities.values()) * 1.14

    width_in = 183 / 25.4
    height_in = 82 / 25.4
    fig, axes = plt.subplots(1, 2, figsize=(width_in, height_in), sharex=True, sharey=True)

    rng = np.random.default_rng(20260929)
    for panel, (ax, category) in enumerate(zip(axes, PAIR_ORDER)):
        color = PAIR_COLORS[category]
        values = pairs.loc[pairs["Pair_category"] == category, "Distance_aa"].to_numpy()
        median = float(np.median(values))
        range_low, range_high = np.quantile(values, [0.025, 0.975], method="nearest")
        density = densities[category]

        ax.plot(x_grid, density, color=color, linewidth=1.6)
        ax.fill_between(x_grid, density, color=color, alpha=0.20, linewidth=0)
        rug_y = rng.uniform(0.008 * common_ymax, 0.035 * common_ymax, len(values))
        ax.scatter(
            values,
            rug_y,
            marker="|",
            s=16,
            linewidths=0.45,
            color=color,
            alpha=0.35,
            clip_on=True,
        )
        ax.axvline(median, color=color, linestyle="--", linewidth=1.1)
        interval_y = common_ymax * 0.075
        cap_half_height = common_ymax * 0.013
        ax.plot(
            [range_low, range_high],
            [interval_y, interval_y],
            color=color,
            linewidth=1.25,
            solid_capstyle="butt",
            zorder=5,
        )
        ax.vlines(
            [range_low, range_high],
            interval_y - cap_half_height,
            interval_y + cap_half_height,
            color=color,
            linewidth=1.25,
            zorder=5,
        )
        ax.text(
            np.sqrt(range_low * range_high),
            common_ymax * 0.105,
            f"Central 95%: {range_low:g}\u2013{range_high:g} aa",
            color=color,
            ha="center",
            va="bottom",
            fontsize=7.5,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.78, "pad": 1.0},
            zorder=6,
        )
        midpoint = np.sqrt(np.power(10.0, log_min) * np.power(10.0, log_max))
        median_ha = "right" if median > midpoint else "left"
        median_x = median / 1.04 if median_ha == "right" else median * 1.04
        ax.text(
            median_x,
            common_ymax * 0.94,
            f"Median = {median:g} aa",
            color=color,
            ha=median_ha,
            va="top",
            fontsize=9,
            fontweight="bold",
        )
        ax.text(
            0.98,
            0.94,
            f"n = {len(values)} pairs",
            transform=ax.transAxes,
            ha="right",
            va="top",
            color="#4D4D4D",
            fontsize=8.5,
            fontweight="bold",
        )
        ax.set_xscale("log")
        ax.set_xlim(np.power(10.0, log_min), np.power(10.0, log_max))
        ax.set_ylim(0, common_ymax)
        ax.set_title(category, fontsize=10, fontweight="bold", pad=6)
        ax.set_xlabel("Adjacent-site distance (aa, log scale)", fontsize=9, fontweight="bold")
        ax.tick_params(axis="both", which="major", length=3, width=0.7)
        ax.tick_params(axis="x", which="minor", length=1.8, width=0.5)
        plt.setp(ax.get_xticklabels(), fontsize=8.5, fontweight="bold")
        plt.setp(ax.get_yticklabels(), fontsize=8.5, fontweight="bold")
        ax.text(
            -0.14,
            1.04,
            chr(ord("a") + panel),
            transform=ax.transAxes,
            fontsize=10,
            fontweight="bold",
            ha="left",
            va="bottom",
        )

    axes[0].set_ylabel("Density of log10(distance)", fontsize=9, fontweight="bold")
    fig.suptitle(
        "Intersite distances for adjacent glycosylation-site pairs in plasma proteins",
        fontsize=11,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout(w_pad=1.8)

    base = output_dir / "normal_plasma_adjacent_site_distance_density"
    outputs = [
        base.with_suffix(".svg"),
        base.with_suffix(".pdf"),
        base.with_suffix(".tiff"),
        base.with_suffix(".png"),
    ]
    fig.savefig(outputs[0], bbox_inches="tight")
    fig.savefig(outputs[1], bbox_inches="tight")
    fig.savefig(outputs[2], dpi=600, bbox_inches="tight")
    fig.savefig(outputs[3], dpi=300, bbox_inches="tight")
    plt.close(fig)
    return outputs


def plot_all_adjacent_density(pairs: pd.DataFrame, output_dir: Path) -> list[Path]:
    values = pairs["Distance_aa"].to_numpy(dtype=float)
    median = float(np.median(values))
    range_low, range_high = np.quantile(values, [0.025, 0.975], method="nearest")
    log_min = max(-0.08, np.log10(values.min()) - 0.08)
    log_max = np.log10(values.max()) + 0.08
    log_grid = np.linspace(log_min, log_max, 600)
    x_grid = np.power(10.0, log_grid)
    density = log_kde(values, log_grid)
    ymax = float(density.max()) * 1.16
    color = "#0F4D92"

    width_in = 89 / 25.4
    height_in = 78 / 25.4
    fig, ax = plt.subplots(figsize=(width_in, height_in))

    ax.plot(x_grid, density, color=color, linewidth=1.8)
    ax.fill_between(x_grid, density, color=color, alpha=0.20, linewidth=0)
    rng = np.random.default_rng(20260929)
    rug_y = rng.uniform(0.008 * ymax, 0.035 * ymax, len(values))
    ax.scatter(
        values,
        rug_y,
        marker="|",
        s=18,
        linewidths=0.5,
        color=color,
        alpha=0.38,
        clip_on=True,
    )

    ax.axvline(median, color=color, linestyle="--", linewidth=1.25)
    ax.text(
        0.04,
        0.94,
        f"Median = {median:g} aa",
        transform=ax.transAxes,
        color=color,
        ha="left",
        va="top",
        fontsize=9,
        fontweight="bold",
    )
    ax.text(
        0.04,
        0.865,
        f"n = {len(values)} pairs",
        transform=ax.transAxes,
        ha="left",
        va="top",
        color="#4D4D4D",
        fontsize=8.5,
        fontweight="bold",
    )

    interval_y = ymax * 0.075
    cap_half_height = ymax * 0.013
    ax.plot(
        [range_low, range_high],
        [interval_y, interval_y],
        color=color,
        linewidth=1.3,
        solid_capstyle="butt",
        zorder=5,
    )
    ax.vlines(
        [range_low, range_high],
        interval_y - cap_half_height,
        interval_y + cap_half_height,
        color=color,
        linewidth=1.3,
        zorder=5,
    )
    ax.text(
        np.sqrt(range_low * range_high),
        ymax * 0.105,
        f"Central 95%: {range_low:g}\u2013{range_high:g} aa",
        color=color,
        ha="center",
        va="bottom",
        fontsize=7.5,
        fontweight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.78, "pad": 1.0},
        zorder=6,
    )

    ax.set_xscale("log")
    ax.set_xlim(np.power(10.0, log_min), np.power(10.0, log_max))
    ax.set_ylim(0, ymax)
    ax.set_xlabel("Adjacent-site distance (aa, log scale)", fontsize=9, fontweight="bold")
    ax.set_ylabel("Density of log10(distance)", fontsize=9, fontweight="bold")
    ax.set_title(
        "Intersite distances for all adjacent\nglycosylation-site pairs in plasma proteins",
        fontsize=10,
        fontweight="bold",
        pad=10,
    )
    ax.tick_params(axis="both", which="major", length=3, width=0.8)
    ax.tick_params(axis="x", which="minor", length=1.8, width=0.5)
    plt.setp(ax.get_xticklabels(), fontsize=8.5, fontweight="bold")
    plt.setp(ax.get_yticklabels(), fontsize=8.5, fontweight="bold")
    fig.tight_layout()

    base = output_dir / "normal_plasma_all_adjacent_site_distance_density"
    outputs = [
        base.with_suffix(".svg"),
        base.with_suffix(".pdf"),
        base.with_suffix(".tiff"),
        base.with_suffix(".png"),
    ]
    fig.savefig(outputs[0], bbox_inches="tight")
    fig.savefig(outputs[1], bbox_inches="tight")
    fig.savefig(outputs[2], dpi=600, bbox_inches="tight")
    fig.savefig(outputs[3], dpi=300, bbox_inches="tight")
    plt.close(fig)
    return outputs


def plot_boxplot(pairs: pd.DataFrame, output_dir: Path) -> list[Path]:
    grouped_values = [
        pairs.loc[pairs["Pair_category"] == category, "Distance_aa"].to_numpy()
        for category in PAIR_ORDER
    ]

    width_in = 80 / 25.4
    height_in = 92 / 25.4
    fig, ax = plt.subplots(figsize=(width_in, height_in))

    boxplot = ax.boxplot(
        grouped_values,
        tick_labels=["Atypical-\nassociated", "Typical-\nonly"],
        patch_artist=True,
        widths=0.48,
        whis=1.5,
        showfliers=False,
        boxprops={"linewidth": 1.35, "edgecolor": "#272727"},
        whiskerprops={"linewidth": 1.25, "color": "#272727"},
        capprops={"linewidth": 1.25, "color": "#272727"},
        medianprops={"linewidth": 2.0, "color": "white"},
    )
    for patch, category in zip(boxplot["boxes"], PAIR_ORDER):
        patch.set_facecolor(PAIR_COLORS[category])
        patch.set_alpha(0.78)

    rng = np.random.default_rng(20260929)
    for position, (category, values) in enumerate(
        zip(PAIR_ORDER, grouped_values), start=1
    ):
        color = PAIR_COLORS[category]
        jitter = rng.uniform(-0.15, 0.15, len(values))
        ax.scatter(
            position + jitter,
            values,
            s=12,
            color=color,
            alpha=0.42,
            edgecolors="none",
            zorder=1,
        )
        median = float(np.median(values))
        ax.text(
            position,
            0.895,
            f"Median = {median:g} aa",
            transform=ax.get_xaxis_transform(),
            color=color,
            ha="center",
            va="top",
            fontsize=8,
            fontweight="bold",
            zorder=4,
        )
        ax.text(
            position,
            0.955,
            f"n = {len(values)} pairs",
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=8.5,
            fontweight="bold",
            color="#4D4D4D",
        )

    ax.set_yscale("log")
    ax.set_ylim(0.7, max(float(values.max()) for values in grouped_values) * 1.65)
    ax.set_ylabel("Adjacent-site distance (aa, log scale)", fontsize=9, fontweight="bold")
    ax.set_title(
        "Adjacent glycosylation-site distances\nin plasma proteins",
        fontsize=10,
        fontweight="bold",
        pad=12,
    )
    ax.grid(axis="y", which="major", color="#D9D9D9", linewidth=0.6, alpha=0.75)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", which="major", length=3, width=0.8)
    ax.tick_params(axis="y", which="minor", length=1.8, width=0.5)
    plt.setp(ax.get_xticklabels(), fontsize=8.5, fontweight="bold")
    plt.setp(ax.get_yticklabels(), fontsize=8.5, fontweight="bold")
    fig.text(
        0.5,
        0.012,
        "Boxes: interquartile range; whiskers: 1.5\u00d7IQR\nPoints: individual adjacent-site pairs",
        ha="center",
        va="bottom",
        fontsize=7,
        fontweight="bold",
        color="#4D4D4D",
    )
    fig.tight_layout(rect=(0, 0.10, 1, 1))

    base = output_dir / "normal_plasma_adjacent_site_distance_boxplot"
    outputs = [
        base.with_suffix(".svg"),
        base.with_suffix(".pdf"),
        base.with_suffix(".tiff"),
        base.with_suffix(".png"),
    ]
    fig.savefig(outputs[0], bbox_inches="tight")
    fig.savefig(outputs[1], bbox_inches="tight")
    fig.savefig(outputs[2], dpi=600, bbox_inches="tight")
    fig.savefig(outputs[3], dpi=300, bbox_inches="tight")
    plt.close(fig)
    return outputs


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    typed_path = args.output_dir / "Normol-plasma-NGP-All-with-Type.tsv"
    expanded_path = args.output_dir / "normal_plasma_Type_Proteins_ProSites_expanded.tsv"
    pairs_path = args.output_dir / "normal_plasma_adjacent_site_pairs.tsv"
    summary_path = args.output_dir / "normal_plasma_adjacent_site_distance_summary.csv"
    all_summary_path = args.output_dir / "normal_plasma_all_adjacent_site_distance_summary.csv"

    if args.plot_only:
        if not pairs_path.exists():
            raise FileNotFoundError(f"Existing adjacent-pair table not found: {pairs_path}")
        pairs = pd.read_csv(pairs_path, sep="\t")
        summary = summarize_pairs(pairs)
        all_summary = summarize_all_pairs(pairs)
        summary.to_csv(summary_path, index=False, lineterminator="\n")
        all_summary.to_csv(all_summary_path, index=False, lineterminator="\n")
        figure_paths = plot_density(pairs, args.output_dir)
        all_density_paths = plot_all_adjacent_density(pairs, args.output_dir)
        boxplot_paths = plot_boxplot(pairs, args.output_dir)
        print("Summary and figure files regenerated from the existing validated adjacent-pair table:")
        for path in [
            summary_path,
            all_summary_path,
            *figure_paths,
            *all_density_paths,
            *boxplot_paths,
        ]:
            print(f"  {path.resolve()}")
        return

    all_data, audit = load_and_label(args.atypical_csv, args.all_txt)
    expanded = expand_protein_sites(all_data)
    sites = collapse_to_unique_sites(expanded)
    pairs = calculate_adjacent_pairs(sites)
    summary = summarize_pairs(pairs)
    all_summary = summarize_all_pairs(pairs)

    all_data.to_csv(typed_path, sep="\t", index=False, lineterminator="\n")
    expanded.to_csv(expanded_path, sep="\t", index=False, lineterminator="\n")
    pairs.to_csv(pairs_path, sep="\t", index=False, lineterminator="\n")
    summary.to_csv(summary_path, index=False, lineterminator="\n")
    all_summary.to_csv(all_summary_path, index=False, lineterminator="\n")
    figure_paths = plot_density(pairs, args.output_dir)
    all_density_paths = plot_all_adjacent_density(pairs, args.output_dir)
    boxplot_paths = plot_boxplot(pairs, args.output_dir)

    print("Input audit:")
    for key, value in audit.items():
        print(f"  {key}: {value}")
    print(f"  expanded protein-site rows: {len(expanded)}")
    print(f"  unique protein sites: {len(sites)}")
    print(f"  proteins represented: {sites['Proteins'].nunique()}")
    print("\nAdjacent-pair summary:")
    print(summary.to_string(index=False))
    print("\nOutputs:")
    for path in [
        typed_path,
        expanded_path,
        pairs_path,
        summary_path,
        all_summary_path,
        *figure_paths,
        *all_density_paths,
        *boxplot_paths,
    ]:
        print(f"  {path.resolve()}")


if __name__ == "__main__":
    main()
