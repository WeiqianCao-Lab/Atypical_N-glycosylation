from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.stats import ttest_ind


GENOTYPES = ("WT", "N300Q", "N318Q")
COLORS = {
    "WT": "#343A40",
    "N300Q": "#2F6FBB",
    "N318Q": "#C44E52",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot first derivative ratio curves for WT, N300Q, and N318Q."
    )
    parser.add_argument("input", type=Path, help="Excel workbook containing First Derivative sheet")
    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=Path("Thermal stability/figures/first_derivative_ratio_WT_N300Q_N318Q"),
        help="Output path without file extension",
    )
    parser.add_argument("--sheet", default="First Derivative", help="Sheet name to read")
    return parser.parse_args()


def load_replicates(workbook: Path, sheet: str) -> dict[str, list[tuple[np.ndarray, np.ndarray, str]]]:
    raw = pd.read_excel(workbook, sheet_name=sheet, header=None)
    sample_names = raw.iloc[0].to_list()
    values = raw.iloc[2:].reset_index(drop=True)

    groups: dict[str, list[tuple[np.ndarray, np.ndarray, str]]] = {key: [] for key in GENOTYPES}
    for col in range(0, raw.shape[1], 2):
        sample = str(sample_names[col]).strip()
        genotype = sample.split("-")[0]
        if genotype not in groups:
            continue

        temp = pd.to_numeric(values.iloc[:, col], errors="coerce").to_numpy(dtype=float)
        signal = pd.to_numeric(values.iloc[:, col + 1], errors="coerce").to_numpy(dtype=float)
        mask = np.isfinite(temp) & np.isfinite(signal)
        groups[genotype].append((temp[mask], signal[mask], sample))

    missing = [key for key, reps in groups.items() if not reps]
    if missing:
        raise ValueError(f"Missing genotype columns: {', '.join(missing)}")
    return groups


def interpolate_group(
    replicates: list[tuple[np.ndarray, np.ndarray, str]], grid: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    curves = []
    for temp, signal, _sample in replicates:
        order = np.argsort(temp)
        curves.append(np.interp(grid, temp[order], signal[order]))
    array = np.vstack(curves)
    mean = array.mean(axis=0)
    sem = array.std(axis=0, ddof=1) / np.sqrt(array.shape[0]) if array.shape[0] > 1 else np.zeros_like(mean)
    return array, mean, sem


def configure_matplotlib() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 7,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.8,
            "axes.labelsize": 7.5,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.frameon": False,
            "legend.fontsize": 7,
        }
    )


def plot_curves(groups: dict[str, list[tuple[np.ndarray, np.ndarray, str]]], output_prefix: Path) -> None:
    configure_matplotlib()

    min_temp = max(rep[0].min() for reps in groups.values() for rep in reps)
    max_temp = min(rep[0].max() for reps in groups.values() for rep in reps)
    grid = np.linspace(min_temp, max_temp, 800)

    fig, ax = plt.subplots(figsize=(5.2, 3.9))
    fig.subplots_adjust(left=0.17, right=0.97, bottom=0.23, top=0.75)
    transition_values = {}
    replicate_rows = []
    for genotype in GENOTYPES:
        temperatures = []
        for x, y, sample in groups[genotype]:
            if not np.all(np.diff(x) > 0):
                raise ValueError(f'Non-increasing temperature values: {sample}')
            indices, _ = find_peaks(y, prominence=0.001)
            indices = [i for i in indices if 50 <= x[i] <= 75]
            value = float(x[indices[0]]) if indices else np.nan
            replicate_rows.append((sample, value))
            if np.isfinite(value):
                temperatures.append(value)
        transition_values[genotype] = temperatures

    peak_rows = []
    y_values_for_limits = []
    for genotype in GENOTYPES:
        color = COLORS[genotype]
        replicate_curves, mean, sem = interpolate_group(groups[genotype], grid)
        y_values_for_limits.extend([replicate_curves.min(), replicate_curves.max(), (mean - sem).min(), (mean + sem).max()])

        for curve in replicate_curves:
            ax.plot(grid, curve, color=color, lw=0.65, alpha=0.22)

        ax.fill_between(grid, mean - sem, mean + sem, color=color, alpha=0.13, lw=0)
        ax.plot(grid, mean, color=color, lw=1.7, label=genotype)

        # Ignore small baseline ripples when identifying the first major transition.
        peaks, _ = find_peaks(mean, prominence=0.001)
        if len(peaks) == 0:
            raise ValueError(f'No major transition peak found for {genotype}')
        peak_index = int(peaks[0])
        peak_temp = grid[peak_index]
        peak_signal = mean[peak_index]
        peak_rows.append((genotype, peak_temp, peak_signal))
        ax.plot(peak_temp, peak_signal, marker="o", ms=2.8, color=color, mec="white", mew=0.45)
        ax.axvline(peak_temp, color=color, lw=0.8, linestyle=(0, (7, 4)), alpha=0.8)
        offsets = {'WT': (-8, 12), 'N300Q': (-5, 14), 'N318Q': (16, -10)}
        dx, dy = offsets[genotype]
        ax.annotate(f'{peak_temp:.1f}' + '\N{DEGREE SIGN}C',
                    xy=(peak_temp, peak_signal), xytext=(dx, dy),
                    textcoords='offset points', color=color, fontsize=10.5,
                    ha='right' if genotype == 'WT' else 'left', va='bottom')

    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("d(F350/F330)/dT")
    ax.set_xlim(25, 100)
    y_min = min(y_values_for_limits)
    y_max = max(y_values_for_limits)
    y_margin = 0.08 * (y_max - y_min)
    ax.set_ylim(y_min - y_margin, y_max + y_margin)
    ax.set_xticks(np.arange(25, 101, 15))
    ax.axhline(0, color="#9AA0A6", lw=0.6, zorder=0)
    ax.tick_params(length=3, width=0.7, pad=2)
    ax.legend(loc="upper left", handlelength=1.8, borderaxespad=0.3)

    comparisons = []
    peak_positions = {g: t for g, t, _ in peak_rows}
    for row, (a, b) in enumerate([('WT', 'N318Q'), ('WT', 'N300Q'), ('N300Q', 'N318Q')]):
        result = ttest_ind(transition_values[a], transition_values[b], equal_var=False)
        p = float(result.pvalue)
        symbol = '****' if p < 0.0001 else '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
        comparisons.append((a, b, len(transition_values[a]), len(transition_values[b]), p))
        x1, x2 = sorted([peak_positions[a], peak_positions[b]])
        level = 1.08 + row * 0.17
        transform = ax.get_xaxis_transform()
        ax.plot([x1, x1, x2, x2], [level-0.025, level, level, level-0.025],
                color='#343A40', lw=0.7, transform=transform, clip_on=False)
        p_label = f'{p:.2e}' if p < 0.001 else f'{p:.4f}'
        ax.text((x1+x2)/2, level+0.015, f'{a} vs {b}: {symbol}, P = {p_label}',
                ha='center', va='bottom', fontsize=7, transform=transform)
    fig.text(0.17, 0.065, 'First transition: 50–75 °C; two-sided Welch t-test; unadjusted P.\n'
             'WT n=3; N300Q n=3; N318Q n=2 (one replicate: no resolved first peak).',
             fontsize=6.5, ha='left')

    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(comparisons, columns=['group_a', 'group_b', 'n_a', 'n_b', 'p_unadjusted']).to_csv(
        output_prefix.with_name(output_prefix.name + '_statistics.csv'), index=False)
    pd.DataFrame(replicate_rows, columns=['sample', 'first_transition_temperature_C']).to_csv(
        output_prefix.with_name(output_prefix.name + '_replicate_transitions.csv'), index=False)
    for ext, kwargs in {
        ".svg": {},
        ".pdf": {},
        ".png": {"dpi": 600},
        ".tiff": {"dpi": 600},
    }.items():
        fig.savefig(output_prefix.with_suffix(ext), bbox_inches="tight", **kwargs)

    pd.DataFrame(peak_rows, columns=["genotype", "peak_temperature_C", "peak_signal"]).to_csv(
        output_prefix.with_name(output_prefix.name + "_peaks.csv"), index=False
    )
    plt.close(fig)


def main() -> None:
    args = parse_args()
    groups = load_replicates(args.input, args.sheet)
    plot_curves(groups, args.output_prefix)


if __name__ == "__main__":
    main()
