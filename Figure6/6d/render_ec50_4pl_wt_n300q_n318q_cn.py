#!/usr/bin/env python3
"""Render the requested 4PL-style ADCC curve plot.

Groups:
- WT_ksy: black
- N300Q_ksy: blue
- N318Q_ksy: red

N300Q has a very low response; its 4PL curve is shown only as a visual trend,
not as an interpretable EC50/potency estimate.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


OUTDIR = Path("results_adcc_20260623")
INPUT = OUTDIR / "normalized_net_adcc_by_well.csv"
OUT_MAIN = OUTDIR / "ec50_4pl_fit_curves_cn.png"
OUT_NAMED = OUTDIR / "ec50_4pl_fit_curves_wt_n300q_n318q_cn.png"

GROUPS = ["WT_ksy", "N300Q_ksy", "N318Q_ksy"]
LABELS = {
    "WT_ksy": "WT",
    "N300Q_ksy": "N300Q",
    "N318Q_ksy": "N318Q",
}
COLORS = {
    "WT_ksy": "#000000",
    "N300Q_ksy": "#1F77B4",
    "N318Q_ksy": "#D62728",
}


def four_pl(conc: np.ndarray, bottom: float, top: float, log_ec50: float, hill: float) -> np.ndarray:
    ec50 = 10 ** log_ec50
    return bottom + (top - bottom) / (1.0 + (ec50 / conc) ** hill)


def fit_group_mean(sub: pd.DataFrame) -> tuple[np.ndarray, str]:
    sub = sub.sort_values("concentration_nM")
    x = sub["concentration_nM"].to_numpy(dtype=float)
    y = sub["mean"].to_numpy(dtype=float)

    bottom0 = float(np.nanmin(y))
    top0 = float(np.nanmax(y))
    half = bottom0 + (top0 - bottom0) / 2.0
    ec500 = float(x[int(np.argmin(np.abs(y - half)))])
    p0 = [bottom0, top0, np.log10(ec500), 1.0]

    bounds = (
        [-30.0, -5.0, np.log10(x.min()) - 2.0, 0.03],
        [40.0, 100.0, np.log10(x.max()) + 2.0, 6.0],
    )
    try:
        params, _ = curve_fit(four_pl, x, y, p0=p0, bounds=bounds, maxfev=30000)
        return params, "ok"
    except Exception:
        return np.array([bottom0, top0, np.log10(ec500), 1.0], dtype=float), "fallback_initial"


def main() -> None:
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Arial Unicode MS", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    df = pd.read_csv(INPUT)
    summary = (
        df[df["group"].isin(GROUPS)]
        .groupby(["group", "concentration_nM"], sort=False)["net_adcc_percent"]
        .agg(["mean", "std"])
        .reset_index()
    )

    xfit = np.logspace(
        np.log10(summary["concentration_nM"].min()),
        np.log10(summary["concentration_nM"].max()),
        400,
    )

    fig, ax = plt.subplots(figsize=(8.6, 5.2))

    for group in GROUPS:
        sub = summary[summary["group"] == group].sort_values("concentration_nM")
        color = COLORS[group]
        params, status = fit_group_mean(sub)

        ax.errorbar(
            sub["concentration_nM"],
            sub["mean"],
            yerr=sub["std"],
            marker="o",
            linestyle="none",
            capsize=3,
            markersize=6,
            color=color,
            markeredgecolor=color,
            ecolor=color,
            label=LABELS[group],
        )
        ax.plot(
            xfit,
            four_pl(xfit, *params),
            color=color,
            linewidth=2.4,
            linestyle="-" if status == "ok" else "--",
        )

    ax.set_xscale("log")
    ax.set_xlabel("抗体浓度 (nM)")
    ax.set_ylabel("净 ADCC (%总靶细胞裂解)")
    ax.set_title("4PL 拟合曲线")
    ax.axhline(0, color="#555555", linewidth=0.9)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_MAIN, dpi=300)
    fig.savefig(OUT_NAMED, dpi=300)
    plt.close(fig)

    print(OUT_MAIN.resolve())
    print(OUT_NAMED.resolve())


if __name__ == "__main__":
    main()
