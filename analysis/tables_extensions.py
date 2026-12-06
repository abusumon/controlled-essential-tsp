"""LaTeX tables for the extension experiments, generated from the CSVs written by analysis/extensions.py.

Writes manuscript/sections/ext_tables.tex. Run from the repository root:  python analysis/tables_extensions.py
Optional arguments: [csv_dir] [out_file] (defaults: results/extensions, manuscript/sections/ext_tables.tex).
No number is typed by hand: every value is read from a CSV.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'results', 'extensions')
OUTF = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, 'manuscript', 'sections', 'ext_tables.tex')
MOVES = ['swap', 'ins', '2opt', 'rev', 'oropt']
NAME = {'swap': 'Swap', 'ins': 'Ins.', '2opt': '2-opt', 'rev': 'Rev.', 'oropt': 'Or-opt'}
LONG = {'swap': 'Swap', 'ins': 'Insertion', '2opt': '2-opt', 'rev': 'Reversion', 'oropt': 'Or-opt'}


def tsp_sizes():
    s = {}
    for f in glob.glob(os.path.join(ROOT, 'inputs', '*.tsp')):
        s[os.path.basename(f)[:-4]] = sum(1 for l in open(f) if len(l.split()) == 3 and l.split()[0].isdigit())
    return s


def fmt(x, nd=1):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return '--'
    return f'{x:,.{nd}f}'.replace(',', '{,}')


def tex_inst(s):
    return s.replace('_', r'\_')


def table_e1r(sizes):
    g = pd.read_csv(os.path.join(EXT, 'E1R_median_gap.csv'), index_col=0)
    cols = [f'C_{m}' for m in MOVES if f'C_{m}' in g]
    g = g.loc[sorted(g.index, key=lambda i: sizes.get(i, 0)), cols]
    L = [r'\begin{table}[tp]', r'\centering\footnotesize\setlength{\tabcolsep}{4pt}',
         r'\caption{Median gap (\%) to the best-known tour of the five controlled moves under TSPLIB-rounded distances (E1R, 30 runs per instance and move). Bold: lowest median gap of the instance.}',
         r'\label{tab:ext-e1r-gap}', r'\begin{tabular}{@{}lr' + 'r' * len(cols) + r'@{}}', r'\toprule',
         'Instance & \\(n\\) & ' + ' & '.join(NAME[c[2:]] for c in cols) + r' \\', r'\midrule']
    for inst, row in g.iterrows():
        best = row.min()
        cells = [(r'\textbf{' + fmt(v) + '}') if v == best else fmt(v) for v in row.values]
        L.append(f'{tex_inst(inst)} & {sizes.get(inst, "")} & ' + ' & '.join(cells) + r' \\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    return L


def table_e17():
    g = pd.read_csv(os.path.join(EXT, 'E17_random_median_gap.csv'), index_col=0)
    asy = pd.read_csv(os.path.join(EXT, 'atsp_asymmetry.csv')).set_index('inst')
    g = g.loc[sorted(g.index, key=lambda i: (asy.n.get(i, 0), i))]
    pairs = [m for m in MOVES if f'C_{m}' in g and f'EM_{m}' in g]
    L = [r'\begin{table}[tp]', r'\centering\scriptsize\setlength{\tabcolsep}{3pt}',
         r'\caption{Median gap (\%) to the optimum on the 19 TSPLIB ATSP instances (E17, random start, 30 runs). C: controlled, EM: essential mutation. Bold: lowest median gap of the instance.}',
         r'\label{tab:ext-e17-gap}', r'\begin{tabular}{@{}lr' + 'rr' * len(pairs) + r'@{}}', r'\toprule',
         ' & & ' + ' & '.join(r'\multicolumn{2}{c}{' + LONG[m] + '}' for m in pairs) + r' \\',
         ''.join(r'\cmidrule(lr){' + f'{3 + 2 * k}-{4 + 2 * k}' + '}' for k in range(len(pairs))),
         'Instance & \\(n\\) & ' + ' & '.join('C & EM' for _ in pairs) + r' \\', r'\midrule']
    for inst, row in g.iterrows():
        vals = [row[f'{p}_{m}'] for m in pairs for p in ('C', 'EM')]
        best = np.nanmin(vals)
        cells = [(r'\textbf{' + fmt(v) + '}') if v == best else fmt(v) for v in vals]
        L.append(f'{tex_inst(inst)} & {int(asy.n.get(inst, 0))} & ' + ' & '.join(cells) + r' \\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    return L


def table_cvsem():
    c = pd.read_csv(os.path.join(EXT, 'C_vs_EM_counts_E1R_E17.csv'))
    L = [r'\begin{table}[tp]', r'\centering\footnotesize\setlength{\tabcolsep}{5pt}',
         r'\caption{Controlled versus EM per move: instances on which controlled mutation is better / tie / EM is better (paired Wilcoxon signed-rank test, Holm correction over instances, \(\alpha = 0.05\)); \(k\) is the number of instances with both variants finished; in the last row it counts instance--move pairs.}',
         r'\label{tab:ext-c-vs-em}', r'\begin{tabular}{@{}lcccc@{}}', r'\toprule',
         r' & \multicolumn{2}{c}{E1R (rounded Euclidean)} & \multicolumn{2}{c}{E17 (ATSP)} \\', r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}',
         r'Move & \(k\) & Ctrl. / tie / EM & \(k\) & Ctrl. / tie / EM \\', r'\midrule']
    for m in MOVES:
        cells = []
        for exp in ['E1R_euc', 'E17_atsp_random']:
            r = c[(c.exp == exp) & (c.move == m)]
            cells += ['--', '--'] if r.empty else [str(int(r.k.iloc[0])), f'{int(r.ctrl_better.iloc[0])} / {int(r.ties.iloc[0])} / {int(r.em_better.iloc[0])}']
        L.append(f'{LONG[m]} & ' + ' & '.join(cells) + r' \\')
    tot = []
    for exp in ['E1R_euc', 'E17_atsp_random']:
        r = c[c.exp == exp]
        tot += ['--', '--'] if r.empty else [str(int(r.k.sum())), f'{int(r.ctrl_better.sum())} / {int(r.ties.sum())} / {int(r.em_better.sum())}']
    L += [r'\midrule', 'All moves & ' + ' & '.join(tot) + r' \\', r'\bottomrule', r'\end{tabular}', r'\end{table}']
    return L


def table_e15():
    s = pd.read_csv(os.path.join(EXT, 'E15_summary.csv'))
    rows = [('E1R_euc', 'Random permutations'), ('E15_fcm_index', 'FCM, index order in clusters'),
            ('E15_fcm_relabel', 'FCM, cities relabelled at random'), ('E15_fcm_shuffle', 'FCM, shuffled in clusters')]
    mv = ['swap', 'ins', '2opt', 'oropt']
    L = [r'\begin{table}[tp]', r'\centering\footnotesize\setlength{\tabcolsep}{4pt}',
         r'\caption{Starting populations (E15, rounded Euclidean distances, \(n_c = 10\)): median gap (\%) to the best-known tour of the best starting tour and of the final tour, over all instances and runs. A superscript \(k\) marks a cell computed over only the \(k\) largest instances, which is not comparable with the other cells; -- = not run.}',
         r'\label{tab:ext-e15}', r'\begin{tabular}{@{}lr' + 'r' * len(mv) + r'@{}}', r'\toprule',
         r' & & \multicolumn{' + str(len(mv)) + r'}{c}{Final gap (\%)} \\', r'\cmidrule(lr){3-' + str(2 + len(mv)) + '}',
         r'Initial population & Start gap (\%) & ' + ' & '.join(LONG[m] for m in mv) + r' \\', r'\midrule']
    for exp, label in rows:
        d = s[s.exp == exp]
        if d.empty:
            L.append(f'{label} & -- & ' + ' & '.join('--' for _ in mv) + r' \\'); continue
        dc = d[d['var'].isin([f'C_{m}' for m in mv])]
        start = dc[dc.k == dc.k.max()].init_gap.median()  # same seeds -> same starts; use the moves finished on most instances
        cells = []
        for m in mv:
            r = d[d['var'] == f'C_{m}']
            if r.empty: cells.append('--'); continue
            k = int(r.k.iloc[0]); cells.append(fmt(r.final_gap.iloc[0]) + (f'\\textsuperscript{{{k}}}' if k < 30 else ''))
        L.append(f'{label} & {fmt(start)} & ' + ' & '.join(cells) + r' \\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    return L


def main():
    sizes = tsp_sizes()
    out = ['% Generated by analysis/tables_extensions.py from the CSVs in results/extensions/. Do not edit by hand.',
           '% Requires booktabs (loaded in main.tex).', '']
    for f in [lambda: table_e1r(sizes), table_e17, table_cvsem, table_e15]:
        out += f() + ['']
    os.makedirs(os.path.dirname(OUTF), exist_ok=True)
    open(OUTF, 'w', encoding='utf-8').write('\n'.join(out))
    print('wrote', OUTF)


if __name__ == '__main__':
    main()
