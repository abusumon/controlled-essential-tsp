"""Figures for the extension experiments (landscape, RQ2 exceptions, ATSP or-opt vs asymmetry).

Writes PNG files (300 dpi) to figures/. Run from the repository root:  python analysis/figures_extensions.py
Reads results/landscape/landscape.csv, results/extensions/E17_random_median_gap.csv and
results/extensions/atsp_asymmetry.csv (the last two are written by analysis/extensions.py).
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, 'figures')
EXT = os.path.join(ROOT, 'results', 'extensions')
LAND = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')

MOVES = ['swap', 'ins', '2opt', 'oropt']
MOVE_LABEL = {'swap': 'swap', 'ins': 'insertion', '2opt': '2-opt', 'oropt': 'or-opt'}
COLOR = {'swap': '#257de0', 'ins': '#f47230', '2opt': '#00b894', 'oropt': '#f2a600'}  # fixed categorical order
MARKER = {'swap': 'o', 'ins': 's', '2opt': '^', 'oropt': 'D'}
DISTS = [('euc', 'Euclidean'), ('man', 'Manhattan'), ('explicit', 'ATSP (explicit)')]
INK, INK2 = '#191919', '#666666'

plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 11, 'legend.fontsize': 9,
                     'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight', 'figure.facecolor': 'white', 'axes.facecolor': 'white'})


def grid(ax):
    ax.grid(axis='y', color='#e6e6e6', linewidth=0.8); ax.set_axisbelow(True)


def fig_corrlen():
    L = pd.read_csv(LAND); L['cl'] = L.corr_len / L.n
    fig, ax = plt.subplots(figsize=(7.0, 3.8))
    rng = np.random.default_rng(1)
    width = 0.18; xt = []
    for gi, (d, dname) in enumerate(DISTS):
        for mi, m in enumerate(MOVES):
            x0 = gi + (mi - 1.5) * width
            y = L[(L.dist == d) & (L.move == m)].cl.values
            ax.boxplot([y], positions=[x0], widths=width * 0.8, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor='white', edgecolor=COLOR[m], linewidth=1.2),
                       medianprops=dict(color=COLOR[m], linewidth=2), whiskerprops=dict(color=COLOR[m]),
                       capprops=dict(color=COLOR[m]))
            ax.scatter(x0 + rng.uniform(-width * 0.25, width * 0.25, len(y)), y, s=10, color=COLOR[m],
                       marker=MARKER[m], alpha=0.7, linewidths=0, zorder=3,
                       label=MOVE_LABEL[m] if gi == 0 else None)
        xt.append(gi)
    for val, txt in [(0.25, 'n/4 (swap, theory)'), (0.5, 'n/2 (2-opt, theory)')]:
        ax.axhline(val, color=INK2, linestyle='--', linewidth=1)
        ax.text(len(DISTS) - 0.5, val, ' ' + txt, va='center', ha='left', color=INK2, fontsize=9)
    ax.set_xticks(xt); ax.set_xticklabels([n for _, n in DISTS]); ax.set_xlim(-0.5, len(DISTS) - 0.5)
    ax.set_ylabel('correlation length / n'); ax.set_ylim(0, None); grid(ax)
    ax.legend(title=None, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=4, markerscale=1.6)
    out = os.path.join(FIG, 'fig_landscape_corrlen.png'); fig.savefig(out); plt.close(fig); return out


def fig_exceptions():
    L = pd.read_csv(LAND); e = L[L.dist == 'euc']
    w = e.pivot_table(index='inst', columns='move', values='lo_mean'); n = e.groupby('inst').n.first()
    x = np.log(n.loc[w.index].values.astype(float)); y = np.log(w['swap'] / w['2opt']).values
    b, a = np.polyfit(x, y, 1); res = y - (a + b * x)
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.scatter(x, y, s=28, color=COLOR['swap'], edgecolor='white', linewidth=0.6, zorder=3)
    xx = np.linspace(x.min() - 0.1, x.max() + 0.1, 50)
    ax.plot(xx, a + b * xx, color=INK2, linewidth=1.5, label=f'least squares: slope {b:.2f}')
    off = {'pr226': (6, 6), 'p654': (6, 6), 'fl1400': (-8, 6), 'pr152': (6, -12)}
    for inst, (dx, dy) in off.items():
        i = list(w.index).index(inst)
        ax.scatter([x[i]], [y[i]], s=44, facecolor='none', edgecolor=INK, linewidth=1.2, zorder=4)
        ax.annotate(f'{inst} ({res[i]:+.2f})', (x[i], y[i]), xytext=(dx, dy), textcoords='offset points',
                    ha='right' if dx < 0 else 'left', fontsize=9, color=INK)
    ax.set_xlabel('log n'); ax.set_ylabel('log(mean swap local optimum /\nmean 2-opt local optimum)')
    ax.legend(frameon=False, loc='upper left'); grid(ax)
    out = os.path.join(FIG, 'fig_exceptions_residual.png'); fig.savefig(out); plt.close(fig)
    return out, b, dict(zip(w.index, res))


def fig_atsp():
    g = pd.read_csv(os.path.join(EXT, 'E17_random_median_gap.csv'), index_col=0)
    a = pd.read_csv(os.path.join(EXT, 'atsp_asymmetry.csv'))
    m = (g['C_2opt'] - g['C_oropt']).rename('adv').reset_index().merge(a, on='inst')
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    s = 20 + 280 * (m.n - m.n.min()) / (m.n.max() - m.n.min())
    ax.scatter(m.asym_eff, m.adv, s=s, color=COLOR['oropt'], edgecolor=INK2, linewidth=0.6, alpha=0.85, zorder=3)
    ax.axhline(0, color=INK2, linewidth=0.8)
    r = m[m.inst == 'p43'].iloc[0]
    ax.set_ylim(-45, None)
    ax.annotate(f'p43 (raw asymmetry {r.asym_raw:.2f}, effective {r.asym_eff:.3f})', (r.asym_eff, r.adv),
                xytext=(r.asym_eff - 0.004, -32), textcoords='data', va='center', ha='left', fontsize=9, color=INK,
                arrowprops=dict(arrowstyle='-', color=INK2, linewidth=0.8, shrinkA=1, shrinkB=5, relpos=(0.01, 1.0)))
    for nn in [50, 200, 400]:  # size legend
        ax.scatter([], [], s=20 + 280 * (nn - m.n.min()) / (m.n.max() - m.n.min()), color=COLOR['oropt'],
                   edgecolor=INK2, linewidth=0.6, label=f'n = {nn}')
    ax.legend(frameon=False, loc='upper left', labelspacing=1.2, borderpad=0.8)
    ax.set_xlabel('effective asymmetry'); ax.set_ylabel('or-opt advantage over 2-opt\n(median gap C_2opt − C_oropt, % points)')
    grid(ax)
    out = os.path.join(FIG, 'fig_atsp_oropt_vs_asym.png'); fig.savefig(out); plt.close(fig); return out


def fig_corrlen_theory():
    """Session 4: measured correlation length against the exact value for the symmetric part (Stadler 1995, Table 2;
    Whitley et al. 2008), from results/extensions/correlation_length_vs_theory.csv."""
    p = os.path.join(EXT, 'correlation_length_vs_theory.csv')
    if not os.path.exists(p):
        return None
    c = pd.read_csv(p)
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.8), sharex=True, sharey=True)
    mk = {'euc': 'o', 'man': 's', 'explicit': '^'}
    for ax, mv in zip(axes, ['swap', '2opt']):
        d = c[c.move == mv]
        for dist, dname in DISTS:
            e = d[d.dist == dist]
            ax.scatter(e.corr_len_theory, e.corr_len, s=24 if dist == 'man' else 18, marker=mk[dist],
                       color=COLOR[mv] if dist == 'euc' else 'none', edgecolor=COLOR[mv] if dist != 'explicit' else INK,
                       linewidth=0.9, label=dname, zorder=3)
        lim = [3, 1000]
        ax.plot(lim, lim, color=INK2, linestyle='--', linewidth=1, label='measured = theory')
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lim); ax.set_ylim(0.5, 1000)
        ax.set_title(MOVE_LABEL[mv], color=INK); ax.set_xlabel('theoretical correlation length'); grid(ax)
    axes[0].set_ylabel('measured correlation length')
    axes[1].legend(frameon=False, loc='lower right', fontsize=8)
    out = os.path.join(FIG, 'fig_corrlen_vs_theory.png'); fig.savefig(out); plt.close(fig); return out


def fig_landscape_replicate():
    """Session 4: per instance, the original local-optimum sample (results/landscape/landscape.csv) against each new sample
    in results/landscape_full/ (pairwise edge overlap and log of the swap/2-opt local-optimum ratio).
    landscape_lo_50_20.csv -> fig_landscape_replicate.png; landscape_lo_<X>.csv -> fig_landscape_replicate_<X>.png."""
    d = os.path.join(ROOT, 'results', 'landscape_full')
    files = sorted(f for f in os.listdir(d) if f.endswith('.csv') and f.startswith('landscape_lo_')) if os.path.isdir(d) else []
    outs = [_landscape_replicate_one(os.path.join(d, f)) for f in files]
    return ', '.join(o for o in outs if o) or None


def _landscape_replicate_one(path):
    stag = os.path.basename(path)[len('landscape_lo_'):-4]
    new = pd.read_csv(path); old = pd.read_csv(LAND)
    m = old.merge(new, on=['inst', 'dist', 'move'], suffixes=('_old', '_new'))
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.8))
    ax = axes[0]
    for mv in MOVES:
        d = m[m.move == mv]
        ax.scatter(d.pair_overlap_old, d.pair_overlap_new, s=14, color=COLOR[mv], marker=MARKER[mv], alpha=0.8, linewidths=0, label=MOVE_LABEL[mv])
    ax.plot([0, 1], [0, 1], color=INK2, linestyle='--', linewidth=1); ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8)
    ax.set_xlabel('pairwise overlap, original sample'); ax.set_ylabel('pairwise overlap, new sample'); grid(ax)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    ax = axes[1]
    for dist, dname in DISTS[:2]:
        w = {}
        for tag, D_ in [('old', old), ('new', new)]:
            p = D_[D_.dist == dist].pivot_table(index='inst', columns='move', values='lo_mean')
            if {'swap', '2opt'} <= set(p.columns):
                w[tag] = np.log(p['swap'] / p['2opt'])
        if len(w) < 2:
            continue
        j = pd.concat(w, axis=1).dropna()
        ax.scatter(j['old'], j['new'], s=18, marker='o' if dist == 'euc' else 's', color=COLOR['swap'] if dist == 'euc' else COLOR['ins'],
                   alpha=0.85, linewidths=0, label=dname)
        for inst in ['pr226', 'p654', 'fl1400', 'pr152']:
            if dist == 'euc' and inst in j.index:
                ax.annotate(inst, (j.loc[inst, 'old'], j.loc[inst, 'new']), xytext=(4, -10), textcoords='offset points', fontsize=8, color=INK)
    lo, hi = 0, 2.8
    ax.plot([lo, hi], [lo, hi], color=INK2, linestyle='--', linewidth=1); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel('log(swap LO / 2-opt LO), original'); ax.set_ylabel('log(swap LO / 2-opt LO), new'); grid(ax)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    name = 'fig_landscape_replicate.png' if stag == '50_20' else f'fig_landscape_replicate_{stag}.png'
    out = os.path.join(FIG, name); fig.savefig(out); plt.close(fig); return out


if __name__ == '__main__':
    os.makedirs(FIG, exist_ok=True)
    print(fig_corrlen_theory())
    print(fig_landscape_replicate())
    print(fig_corrlen())
    out, slope, res = fig_exceptions()
    print(out, f'slope={slope:.3f}', 'largest residuals:',
          ', '.join(f'{k} {v:+.2f}' for k, v in sorted(res.items(), key=lambda kv: -kv[1])[:5]))
    print(fig_atsp())
