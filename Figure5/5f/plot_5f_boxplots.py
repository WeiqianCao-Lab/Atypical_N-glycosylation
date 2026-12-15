from pathlib import Path
import csv
import json
import numpy as np
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

SOURCE = Path(r'C:\Users\IBS\Desktop\Figure-Data\Figure5\5f\5f.xlsx')
OUT = Path(__file__).parent / '5f_boxplots'
OUT.mkdir(exist_ok=True)
font_manager.findfont('Arial', fallback_to_default=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 12,
                     'font.weight': 'bold', 'axes.labelweight': 'bold',
                     'axes.titleweight': 'bold',
                     'svg.fonttype': 'none', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 0.8})
# Compare the supplied sample-value distributions; no transformation or inference.
rows = list(openpyxl.load_workbook(SOURCE, data_only=True).active.values)
headers = rows[0]
groups = ['Normal', 'Orig', 'Meta']
colors = ['#A8B4BE', '#78A6C8', '#D99682']
prefix = 'sp|P0DOX5|IGG1_HUMAN;sp|P01857|IGHG1_HUMAN 317;198 '
panels, tidy, adjusted_p = [], [], {}
for composition in ['4  4  0  1  0', '3  4  0  1  0']:
    target = prefix + '[' + composition + ']'
    matches = [r for r in rows[1:] if r[headers.index('Glycopeptide')] == target]
    assert len(matches) == 1, (target, len(matches))
    h, n, a, f, ph = map(int, composition.split())
    label = f'IGG1_317_N{n}H{h}F{f}'
    adjusted_p[label] = [float(matches[0][headers.index(c)]) for c in
                         ['p_adjust_orig_vs_normal', 'p_adjust_meta_vs_normal']]
    values = []
    for group in groups:
        columns = [i for i, h in enumerate(headers) if isinstance(h, str) and f'-{group}-' in h]
        assert len(columns) == 10
        data = np.asarray([matches[0][i] for i in columns], dtype=float)
        assert np.isfinite(data).all()
        values.append(data)
        tidy.extend([label, group, headers[i], float(matches[0][i])] for i in columns)
    panels.append((label, values))

def draw(ax, label, values):
    boxes = ax.boxplot(values, patch_artist=True, widths=0.53, whis=1.5,
                       showfliers=False, medianprops={'color': '#252525', 'linewidth': 1.2},
                       boxprops={'linewidth': 0.9}, whiskerprops={'linewidth': 0.9},
                       capprops={'linewidth': 0.9})
    rng = np.random.default_rng(51)
    for i, (box, data, color) in enumerate(zip(boxes['boxes'], values, colors), 1):
        box.set(facecolor=color, alpha=0.65)
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(data)), data, s=19,
                   facecolors=color, edgecolors='#333333', linewidths=0.45, zorder=3)
    ax.set_xticks([1, 2, 3], [f'{g}\n(n={len(v)})' for g, v in zip(groups, values)])
    ax.set_title(label, fontsize=13, pad=12)
    ax.set_ylabel('Abundance (input values)')
    ax.set_xlim(0.5, 3.5)
    ax.set_ylim(-0.2, 1.3)
    ax.tick_params(direction='out', length=3)

def export(fig, stem):
    fig.canvas.draw()
    # Preserve the original box width in inches despite the wider canvas.
    reference = original_widths[len(fig.axes)]
    for ax, old_width in zip(fig.axes, reference):
        scale = old_width / ax.get_window_extent().width * fig.dpi / 100
        for patch in ax.patches:
            vertices = patch.get_path().vertices
            center = (vertices[:, 0].min() + vertices[:, 0].max()) / 2
            vertices[:, 0] = center + (vertices[:, 0] - center) * scale
        for line in ax.lines:
            x = np.asarray(line.get_xdata(), dtype=float)
            if len(x) and np.ptp(x) > 0:
                center = (x.min() + x.max()) / 2
                line.set_xdata(center + (x - center) * scale)
        for collection in ax.collections:
            offsets = collection.get_offsets()
            centers = np.rint(offsets[:, 0])
            offsets[:, 0] = centers + (offsets[:, 0] - centers) * scale
            collection.set_offsets(offsets)
        ax.set_ylim(-0.2, 1.88)
        for (left, right, height), p in zip([(1, 2, 1.34), (1, 3, 1.63)], adjusted_p[ax.get_title()]):
            stars = '****' if p < 0.0001 else '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
            ax.plot([left, left, right, right], [height, height + 0.045, height + 0.045, height],
                    color='#252525', linewidth=0.9, clip_on=False)
            ax.text((left + right) / 2, height + 0.055,
                    f'{stars}  (adj. P={p:.3g})', ha='center', va='bottom', fontsize=10,
                    fontweight='bold')
    fig.savefig(OUT / f'{stem}.png', dpi=600, facecolor='white')
    fig.savefig(OUT / f'{stem}.svg', facecolor='white')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        for obj in [ax.title, ax.yaxis.label, *ax.get_xticklabels(), *ax.get_yticklabels()]:
            bounds = obj.get_window_extent(renderer)
            assert bounds.x0 >= 0 and bounds.y0 >= 0
            assert bounds.x1 <= fig.bbox.width and bounds.y1 <= fig.bbox.height
    plt.close(fig)

original_widths = {}
with plt.rc_context({'font.size': 9, 'font.weight': 'normal',
                     'axes.labelweight': 'normal', 'axes.titleweight': 'normal'}):
    for count, width in [(1, 3.65), (2, 7.3)]:
        baseline, baseline_axes = plt.subplots(1, count, figsize=(width, 3.8), layout='constrained')
        baseline_axes = np.atleast_1d(baseline_axes)
        for ax, (label, values) in zip(baseline_axes, panels):
            draw(ax, label, values)
            ax.title.set_fontsize(10)
        baseline.canvas.draw()
        original_widths[count] = [ax.get_window_extent().width for ax in baseline_axes]
        plt.close(baseline)

for (label, values), code in zip(panels, ['4_4_0_1_0', '3_4_0_1_0']):
    fig, ax = plt.subplots(figsize=(3.65 * 1.25, 3.8 * 0.75), layout='constrained')
    draw(ax, label, values)
    export(fig, f'IGG1_317_{code}_boxplot')
fig, axes = plt.subplots(1, 2, figsize=(7.3 * 1.25, 3.8 * 0.75), layout='constrained')
for ax, (label, values) in zip(axes, panels):
    draw(ax, label, values)
export(fig, 'IGG1_317_combined_boxplots')
with (OUT / 'plot_source_data.csv').open('w', newline='', encoding='utf-8-sig') as f:
    writer = csv.writer(f)
    writer.writerow(['Glycopeptide_label', 'Group', 'Sample', 'Input_value'])
    writer.writerows(tidy)
(OUT / 'figure_notes.txt').write_text(
    'Boxes: 25th-75th percentiles; line: median; whiskers: most extreme values within 1.5 IQR.\n'
    'All 10 supplied sample values per group are shown as jittered points.\n'
    'Values are used as supplied, including negative values; no transformation or imputation.\n'
    'Significance annotations use supplied p_adjust_orig_vs_normal and p_adjust_meta_vs_normal.\n'
    'The source workbook does not specify the original test or correction method. No tests were recalculated.\n'
    'Normal-Orig and Normal-Meta only; no supplied Orig-Meta comparison.\n'
    'Stars: * P<0.05, ** P<0.01, *** P<0.001, **** P<0.0001; P values are adjusted.\n'
    'The biological/technical replicate status and original abundance units were not specified.\n'
    'Both panels use identical y-axis limits. SVG text is editable and uses Arial.\n', encoding='utf-8')
print(json.dumps({'output': str(OUT), 'sample_rows': len(tidy), 'files': [p.name for p in OUT.iterdir()]}, indent=2))
