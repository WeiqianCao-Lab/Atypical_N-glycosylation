"""Plot individual radius distributions and a shared large-particle detail."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_first_derivative_ratio import COLORS, GENOTYPES, configure_matplotlib, load_replicates


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path, default=Path('Thermal stability/figures/amplitude_radius_WT_N300Q_N318Q'))
    args = parser.parse_args()
    groups = load_replicates(args.input, 'First Derivative')
    configure_matplotlib()
    plt.rcParams.update({'font.size': 19, 'axes.labelsize': 19.5,
                         'xtick.labelsize': 19, 'ytick.labelsize': 19,
                         'font.weight': 'bold', 'axes.labelweight': 'bold',
                         'axes.titleweight': 'bold'})
    fig, ax = plt.subplots(figsize=(10.4, 7), constrained_layout=True)
    detail = ax.inset_axes([0.50, 0.37, 0.46, 0.34])
    palettes = {
        'WT': ('#363B40', '#737B83', '#A4ABB2'),
        'N300Q': ('#225A98', '#4486BE', '#7AAFD5'),
        'N318Q': ('#9F303D', '#C45864', '#DE9198'),
    }
    rows = []
    for group in GENOTYPES:
        reps = groups[group]
        radius = reps[0][0]
        if np.any(radius <= 0) or not np.all(np.diff(radius) > 0):
            raise ValueError('Radius must be positive and strictly increasing')
        if not all(np.array_equal(radius, rep[0]) for rep in reps):
            raise ValueError('Replicate radius grids differ')
        signals = np.stack([rep[1] for rep in reps])
        mean = signals.mean(axis=0)
        sem = signals.std(axis=0, ddof=1) / np.sqrt(len(reps))
        for j, (_, signal, sample) in enumerate(reps):
            for target in (ax, detail):
                target.plot(radius, signal, color=palettes[group][j], lw=2.2,
                            label=sample, solid_capstyle='round')
        for i, r in enumerate(radius):
            row = dict(genotype=group, radius_nm=r, mean=mean[i], sem=sem[i], n=len(reps))
            row.update({rep[2]: rep[1][i] for rep in reps})
            rows.append(row)
    ax.set_xscale('log')
    ax.set_xlim(radius.min(), radius.max())
    ax.set_xlabel('Radius (nm)')
    ax.set_ylabel('Amplitude (%)')
    ax.legend(loc='upper right', ncol=3, columnspacing=1.0, handlelength=1.7,
              fontsize=18.5)
    detail.set_xscale('log')
    detail.set_xlim(150, 1500)
    detail.set_ylim(-0.025, 0.55)
    detail.set_xticks([200, 500, 1000], labels=['200', '500', '1000'])
    detail.minorticks_off()
    detail.set_xlabel('Radius (nm)', fontsize=18.5)
    detail.set_ylabel('Amplitude (%)', fontsize=18.5)
    detail.set_title('Larger-particle signal', fontsize=19, loc='left', pad=8)
    detail.tick_params(labelsize=18, length=4, width=1.5)
    ax.tick_params(width=1.5, length=5, which='both')
    for target in (ax, detail):
        for spine in target.spines.values():
            spine.set_linewidth(1.8)
    ax.margins(y=0.06)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'svg', 'pdf', 'tiff'):
        fig.savefig(args.output.with_suffix('.'+ext), dpi=600, bbox_inches='tight')
    pd.DataFrame(rows).to_csv(args.output.with_name(args.output.name+'_source_data.csv'), index=False)
    plt.close(fig)


if __name__ == '__main__':
    main()
