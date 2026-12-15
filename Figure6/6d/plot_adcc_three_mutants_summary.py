"""Three-panel ADCC summary; technical-well inference only, one assay run."""

from pathlib import Path
import json
import itertools

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from render_ec50_4pl_wt_n300q_n318q_cn import fit_group_mean, four_pl


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results_adcc_20260623"
OUT = SOURCE / "three_mutant_summary"
GROUPS = ["WT_ksy", "N300Q_ksy", "N318Q_ksy"]
LABELS = ["WT", "N300Q", "N318Q"]
COLORS = ["#000000", "#1F77B4", "#D62728"]
MARKERS = ["o", "s", "^"]


def bracket(ax, x1, x2, y, label, height=1.2):
    ax.plot([x1, x1, x2, x2], [y, y + height, y + height, y],
            color="black", lw=0.65)
    ax.text((x1 + x2) / 2, y + height + 0.5, label,
            ha="center", va="bottom", fontsize=6.4)


def main():
    OUT.mkdir(exist_ok=True)
    raw = pd.read_csv(SOURCE / "normalized_net_adcc_by_well.csv")
    raw = raw[raw.group.isin(GROUPS)].copy()
    assert len(raw) == 72 and raw.net_adcc_percent.notna().all()
    assert (raw.groupby(["group", "concentration_nM"]).size() == 3).all()
    summary = raw.groupby(["group", "concentration_nM"]).net_adcc_percent.agg(
        mean="mean", std="std", count="count").reset_index()
    fits = pd.read_csv(SOURCE / "ec50_4pl_fit_by_replicate.csv")
    fits = fits[fits.group.isin(GROUPS)].copy()
    metrics = pd.read_csv(SOURCE / "curve_metrics_by_replicate.csv")
    metrics = metrics[metrics.group.isin(GROUPS)].copy()
    ep = pd.read_csv(SOURCE / "ec50_pairwise_log10_welch_holm.csv")
    ep = ep[(ep.group_1 == "WT_ksy") & (ep.group_2 == "N318Q_ksy")].iloc[0]
    mp = pd.read_csv(SOURCE / "pairwise_emax_welch_holm.csv")
    mp = mp[mp.group_1.isin(GROUPS) & mp.group_2.isin(GROUPS)].copy()
    # Retain the original multiplicity families to avoid changing reported P values.
    mp["correction_family"] = "15 Emax comparisons among six original groups"
    mp["inference_scope"] = "exploratory technical-well variation; not biological replication"

    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7,
        "svg.fonttype": "none", "pdf.fonttype": 42, "legend.frameon": False,
    })
    fig, axes = plt.subplots(1, 3, figsize=(9.1, 3.55),
                             gridspec_kw={"width_ratios": [1.65, 1, 1.25]})
    fig.subplots_adjust(left=.065, right=.98, bottom=.24, top=.84, wspace=.55)
    ax, bx, cx = axes
    grid = np.geomspace(raw.concentration_nM.min(), raw.concentration_nM.max(), 500)
    rows = []
    for i, group in enumerate(GROUPS):
        s = summary[summary.group == group].sort_values("concentration_nM")
        ax.errorbar(s.concentration_nM, s["mean"], yerr=s["std"],
                    color=COLORS[i], marker=MARKERS[i], ms=3.5, lw=.7,
                    capsize=2, linestyle="none", label=LABELS[i])
        if group != "N300Q_ksy":
            params, status = fit_group_mean(s)
            if status != "ok":
                raise RuntimeError(f"4PL fit failed for {group}")
            ax.plot(grid, four_pl(grid, *params), color=COLORS[i], lw=1.4)
        else:
            # Low-response data do not justify presenting an identifiable sigmoid.
            ax.plot(s.concentration_nM, s["mean"], color=COLORS[i], lw=.9, ls="--")
        vals = metrics[metrics.group == group].emax_percent.to_numpy()
        # Check the original Emax definition against the actual source wells.
        check = raw[raw.group == group].groupby("replicate").net_adcc_percent.max()
        np.testing.assert_allclose(vals, check.to_numpy())
        cx.errorbar(i, vals.mean(), yerr=vals.std(ddof=1), fmt="_", ms=14,
                    color=COLORS[i], capsize=3, lw=1)
        cx.scatter(i + np.array([-.09, 0, .09]), vals, color=COLORS[i],
                   marker=MARKERS[i], s=18, zorder=3)
        row = {"group": group, "emax_observed_mean_percent": vals.mean(),
               "emax_observed_sd_percent": vals.std(ddof=1),
               "technical_wells_per_concentration": 3, "assay_runs_available": 1}
        if group != "N300Q_ksy":
            f = fits[fits.group == group]
            logs = f.log10_ec50_nM.to_numpy()
            mean, sd = logs.mean(), logs.std(ddof=1)
            center = 10 ** mean
            bx.errorbar(i, center, yerr=[[center - 10 ** (mean - sd)],
                                        [10 ** (mean + sd) - center]],
                        fmt="_", ms=14, capsize=3, color=COLORS[i], lw=1)
            bx.scatter(i + np.array([-.09, 0, .09]), f.ec50_nM,
                       color=COLORS[i], marker=MARKERS[i], s=18, zorder=3)
            bx.text(i, .014, f"{center:.4f}", ha="center", va="top", fontsize=7)
            row.update(ec50_geometric_mean_nM=center,
                       ec50_log10_sd=sd, ec50_status="descriptive technical-column fits")
        else:
            bx.text(i, .018, "NE", ha="center", va="center", color=COLORS[i], weight="bold")
            row.update(ec50_geometric_mean_nM=np.nan, ec50_log10_sd=np.nan,
                       ec50_status="not reliably estimable: low response")
        rows.append(row)

    ax.set(xscale="log", xlabel="Antibody concentration (nM)",
           ylabel="Net ADCC (%)", ylim=(-5, 70), xlim=(1e-5, 400))
    ax.set_xticks([2e-5, 2e-3, .2, 20, 200])
    ax.set_xticklabels(["0.00002", "0.002", "0.2", "20", "200"], fontsize=6.5)
    ax.axhline(0, color=".7", lw=.6, zorder=0)
    ax.legend(loc="upper left", fontsize=7, handlelength=1.2, labelspacing=.35)
    bx.set(yscale="log", ylabel="EC50 (nM)", ylim=(.012, .034), xlim=(-.45, 2.45))
    bx.set_yticks([.015, .02, .03], labels=["0.015", "0.020", "0.030"])
    bx.minorticks_off()
    bx.plot([0, 0, 2, 2], [.0255, .0265, .0265, .0255], color="black", lw=.65)
    bx.text(1, .0272, f"P = {ep.p_holm:.5f}", ha="center", fontsize=6.7)
    cx.set(ylabel="Observed Emax (%)", ylim=(0, 102), xlim=(-.45, 2.45))
    cx.set_yticks([0, 20, 40, 60])
    for level, (g1, g2) in enumerate(itertools.combinations(GROUPS, 2)):
        match = mp[((mp.group_1 == g1) & (mp.group_2 == g2)) |
                   ((mp.group_1 == g2) & (mp.group_2 == g1))].iloc[0]
        p = match.p_holm
        bracket(cx, GROUPS.index(g1), GROUPS.index(g2), 69 + level * 11,
                f"P = {p:.3g}")
    for panel, title, letter in zip(axes, ["Concentration-response", "Potency", "Maximum killing"], "abc"):
        panel.set_title(title, pad=12)
        panel.text(-.19, 1.11, letter, transform=panel.transAxes, weight="bold", fontsize=10)
    for panel in [bx, cx]:
        panel.set_xticks(range(3), LABELS)
    fig.text(.065, .10, "One assay run; three technical wells per concentration. Mean +/- SD; EC50 summarized on log10 scale.", fontsize=7)
    fig.text(.065, .055, "P values: exploratory technical-well comparisons only. NE: EC50 not reliably estimable.", fontsize=7)
    stem = OUT / "adcc_wt_n300q_n318q_curve_ec50_emax"
    for ext in ["png", "svg", "pdf", "tiff"]:
        options = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(stem.with_suffix("." + ext), dpi=600 if ext == "tiff" else 300,
                    **options)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    outside = []
    for artist in fig.findobj(matplotlib.text.Text):
        if artist.get_visible() and artist.get_text():
            box = artist.get_window_extent(renderer)
            if box.x0 < 0 or box.y0 < 0 or box.x1 > fig.bbox.width or box.y1 > fig.bbox.height:
                outside.append(artist.get_text())
    if outside:
        raise RuntimeError(f"Text outside canvas: {outside}")
    plt.close(fig)
    raw.to_csv(OUT / "source_wells.csv", index=False, encoding="utf-8-sig")
    summary.to_csv(OUT / "source_curve_mean_sd.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(rows).to_csv(OUT / "endpoint_summary.csv", index=False, encoding="utf-8-sig")
    mp.to_csv(OUT / "emax_pairwise_original_holm.csv", index=False, encoding="utf-8-sig")
    ep.to_frame().T.to_csv(OUT / "ec50_pairwise_original_holm.csv", index=False, encoding="utf-8-sig")
    caption = """WT、N300Q 和 N318Q 曲妥珠单抗的 ADCC 浓度–效应曲线及 EC50 和 Emax。a，抗体浓度范围为 0.00002–200 nM，数据点表示每个条件 3 个技术复孔的均值 ± 标准差（SD）；WT 和 N318Q 采用四参数 Logistic（4PL）模型拟合，N300Q 的虚线仅连接实测均值。b，WT 和 N318Q 的 EC50，横线与误差线分别表示技术复孔列拟合值在 log10 尺度上的均值 ± SD，经反变换显示；N300Q 因响应幅度较低，EC50 无法可靠估计（NE）。c，Emax 定义为测试浓度范围内各技术复孔列的最大实测净 ADCC，显示均值 ± SD，并非 4PL 上平台参数。按此前实验方案，采用人外周血单个核细胞（PBMC）作为效应细胞、SK-BR-3 作为靶细胞，效靶比为 15:1，共孵育 4 h 后通过 LDH 释放检测杀伤；这些实验条件需与本次实际记录核对。现有数据为一次实验批次、每条件 3 个技术复孔，未提供可用于独立生物学统计的重复实验。为与既有分析一致，图中保留探索性的双侧 Welch t 检验及 Holm 校正 P 值：EC50 在 log10 尺度比较，沿用原始 Trastuzumab、WT 和 N318Q 三组间 3 次比较的校正；Emax 沿用原始六组间 15 次比较的校正。P 值以数值标注，仅反映本批次技术复孔层面的差异，不代表独立实验或供者层面的统计显著性。"""
    (OUT / "figure_legend_cn.md").write_text(caption + "\n", encoding="utf-8")
    qa = {"conclusion": "WT and N318Q show strong killing; N300Q shows low observed killing in this run.",
          "archetype": "quantitative grid; curve is the primary panel",
          "panels": {"a": "dose response", "b": "EC50, N300Q not estimable", "c": "observed Emax"},
          "backend": "Python/matplotlib", "text_editable_svg_pdf": True,
          "biological_inference_supported": False,
          "ec50_column_fits": "Descriptive alignment of technical columns, not independent biological curves",
          "shared_controls": "Common normalization controls; their uncertainty is not propagated in legacy P values",
          "assay_conditions": "PBMC/SK-BR-3 and 15:1 per earlier plan; verify actual run record",
          "exports": ["png", "svg", "pdf", "tiff"], "canvas_text_overflow": outside}
    (OUT / "qa_notes.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    print(pd.DataFrame(rows).to_string(index=False))
    print(stem.with_suffix(".png"))


if __name__ == "__main__":
    main()
