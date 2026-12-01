"""Plot computed behavioural and thirteen-endpoint eye task differences.

This is a table-to-figure step; it does not select endpoints or refit models.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.stats import chi2

from .common import TASKS, fdr_bh

ENDPOINTS = (
    'Basic_MeanDuration', 'Basic_SDDuration', 'Basic_FixationRate', 'Basic_SaccadeRate',
    'Spatial_GroundAllocation', 'Spatial_FrontFacadeAllocation',
    'Spatial_SideFacadeAllocation', 'Spatial_DepthPreference',
    'Density_Nature', 'Density_Dynamic', 'Density_LandmarkAndSigns',
    'Density_Building', 'Density_Road',
)
LABELS = (
    'Mean fixation\nduration', 'SD of fixation\nduration', 'Fixation\nrate', 'Saccade\nrate',
    'Ground\nallocation', 'Front-facade\nallocation', 'Side-facade\nallocation',
    'Relative-depth\npreference', 'Fixation density\nNature', 'Fixation density\nDynamic',
    'Fixation density\nsign', 'Fixation density\nBuilding', 'Fixation density\nRoad',
)
COLORS = ('#F08787', '#FABB51', '#99CBBE', '#9CA6BE')
MARKERS = ('o', 's', '^', 'D')


def load_eye(folder: Path) -> pd.DataFrame:
    table = pd.read_csv(folder / 'TaskEffects_FDR13.csv')
    if len(table) != 13 or set(table.FeatureID) != set(ENDPOINTS):
        raise ValueError('The eye figure requires exactly the specified thirteen endpoints')
    table = table.set_index('FeatureID').loc[list(ENDPOINTS)].reset_index()
    if not np.isfinite(table[['Statistic', 'PValue', 'Q_BH13']].to_numpy()).all():
        raise ValueError('Incomplete eye inference: do not plot a reduced BH family')
    if (table.Statistic < 0).any() or not np.allclose(
            chi2.sf(table.Statistic, 3), table.PValue, rtol=1e-6, atol=1e-12):
        raise ValueError('Eye statistics and chi-square(3) probabilities disagree')
    if not np.allclose(fdr_bh(table.PValue), table.Q_BH13, atol=1e-12, rtol=1e-7):
        raise ValueError('Stored eye Q values do not equal BH across thirteen tests')
    return table


def load_behavior(folder: Path):
    means = pd.read_csv(folder / 'TaskMeans_ImageScores_Adjusted.csv')
    if len(means) != 4 or set(means.Task) != set(TASKS):
        raise ValueError('Expected one adjusted mean for each of four tasks')
    means = means.set_index('Task').loc[list(TASKS)].reset_index()
    omnibus = pd.read_csv(folder / 'Omnibus_ImageScores.csv')
    pairs = pd.read_csv(folder / 'TaskContrasts_ImageScores_BH6.csv')
    if len(omnibus) != 1 or len(pairs) != 6:
        raise ValueError('Expected one behavioural omnibus test and six posthoc tests')
    pcolumn = 'PValue' if 'PValue' in pairs else 'p.value'
    if not np.isfinite(pairs[[pcolumn, 'Q_BH6']].to_numpy()).all():
        raise ValueError('Incomplete behavioural pairwise inference')
    if not np.allclose(fdr_bh(pairs[pcolumn]), pairs.Q_BH6, atol=1e-12, rtol=1e-7):
        raise ValueError('Behavioural posthoc Q values do not equal BH6')
    t = omnibus.iloc[0]
    if t.DF != 3 or not np.isclose(chi2.sf(t.Statistic, 3), t.PValue, rtol=1e-6):
        raise ValueError('Behavioural omnibus statistic/probability mismatch')
    return means, t, pairs


def behavior_panel(ax, results):
    means, test, pairs = results
    y = means.emmean.to_numpy()
    low = means['asymp.LCL'].to_numpy()
    high = means['asymp.UCL'].to_numpy()
    if not np.isfinite(np.r_[y, low, high]).all() or np.any(low > y) or np.any(high < y):
        raise ValueError('Invalid adjusted-mean confidence intervals')
    for i, (c, m) in enumerate(zip(COLORS, MARKERS)):
        ax.errorbar(i, y[i], yerr=[[y[i]-low[i]], [high[i]-y[i]]],
                    fmt=m, ms=7, elinewidth=2, capsize=0, color=c)
    level = max(.32, float(high.max()) + .12)
    significant = pairs.loc[pairs.Q_BH6 < .05]
    for row in significant.itertuples(index=False):
        labels = str(row.contrast).split(' - ')
        if len(labels) != 2 or any(t not in TASKS for t in labels):
            raise ValueError(f'Unexpected task-pair label: {row.contrast}')
        ax.plot([TASKS.index(t) for t in labels], [level, level], color='black', lw=1)
        level += .10
    p_label = 'p < 0.001' if test.PValue < .001 else f'p = {test.PValue:.3f}'
    ax.text(.5, .045, f'χ²(3) = {test.Statistic:.2f}; {p_label}',
            transform=ax.transAxes, ha='center', va='bottom', fontsize=10)
    ax.set(xlim=(-.5, 3.5), ylim=(-1, max(1., level+.1)),
           xticks=range(4), yticks=[-1, -.5, 0, .5, 1], ylabel='Composite score')
    ax.set_xticklabels(TASKS, rotation=90)
    ax.legend([Line2D([], [], color='black', lw=1)], ['FDR q < 0.05'],
              loc='upper right', frameon=False, fontsize=9)


def eye_panel(ax, table):
    sig = table.Q_BH13.to_numpy() < .05
    bars = ax.bar(np.arange(13), table.Statistic,
                  color=np.where(sig, '#E47A31', '#8B9299'), width=.65)
    top = max(30., np.ceil(float(table.Statistic.max())*1.25/10)*10)
    ax.set(ylim=(0, top), xlim=(-.6, 12.6), xticks=np.arange(13), ylabel='χ²(3)')
    ax.set_xticklabels(LABELS, rotation=90, fontsize=10)
    for cut in (3.5, 7.5):
        ax.axvline(cut, ymin=.02, ymax=.85, color='#AAAAAA', lw=.6, ls=(0, (3, 3)))
    if sig.any():
        # Display boundary is specific to this complete BH13 family, not a universal chi-square cutoff.
        threshold = chi2.isf(.05*int(sig.sum())/13, 3)
        ax.axhline(threshold, color='#F20000', lw=1, ls=(0, (8, 6)), zorder=0)
        ax.text(.99, threshold/top+.02, 'q = 0.05', transform=ax.transAxes,
                ha='right', va='bottom', color='#F20000', fontsize=10)
    for b, s, value in zip(bars, sig, table.Statistic):
        if s:
            ax.text(b.get_x()+b.get_width()/2, value+top*.02, f'{value:.2f}',
                    ha='center', va='bottom', fontsize=9)
    ax.legend([Patch(color='#E47A31'), Patch(color='#8B9299')],
              ['FDR q < 0.05', 'FDR q ≥ 0.05'], loc='upper right',
              frameon=False, ncol=2, fontsize=9)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--behavior-dir', required=True, type=Path)
    p.add_argument('--eye-dir', required=True, type=Path)
    p.add_argument('--output-dir', required=True, type=Path)
    p.add_argument('--dpi', type=int, default=300)
    args = p.parse_args(argv)
    if args.dpi <= 0:
        p.error('--dpi must be positive')
    behavior = load_behavior(args.behavior_dir)
    eye = load_eye(args.eye_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.linewidth': 1.2, 'axes.grid': False,
                         'svg.fonttype': 'none', 'pdf.fonttype': 42})
    fig, ax = plt.subplots(figsize=(4, 5.4), layout='constrained')
    behavior_panel(ax, behavior)
    fig.savefig(args.output_dir/'Behavior_TaskEffects.png', dpi=args.dpi)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(12.5, 6.5), layout='constrained')
    eye_panel(ax, eye)
    fig.savefig(args.output_dir/'Eye_Density13_Overview.png', dpi=args.dpi)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), width_ratios=[1, 3.6],
                             layout='constrained')
    behavior_panel(axes[0], behavior)
    eye_panel(axes[1], eye)
    fig.savefig(args.output_dir/'Behavior_Eye_Density13_Combined.png', dpi=args.dpi)
    plt.close(fig)
    eye.to_csv(args.output_dir/'Eye_Density13_PlotData.csv', index=False)
    print(args.output_dir)


if __name__ == '__main__':
    main()
