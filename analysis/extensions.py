"""Summaries and tests for the extension experiments (E1R, E15, E16, E17) and the landscape measures.

Writes CSV tables to results/extensions/. Run from the repository root:  python analysis/extensions.py
Needs numpy, pandas, scipy.
"""
import glob
import os

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, spearmanr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(ROOT, 'results', 'extensions')
os.makedirs(OUT, exist_ok=True)

# TSPLIB best-known values (EUC_2D, rounded distances) and ATSP optima
BKS = dict(eil51=426, berlin52=7542, st70=675, kroA100=21282, bier127=118282, ch150=6528, pr152=73682, rat195=2323,
           kroA200=29368, pr226=80369, a280=2579, pr299=48191, lin318=42029, pr439=107217, d493=35002, u574=36905,
           rat575=6773, p654=34643, u724=41910, rat783=8806, pr1002=259045, u1060=224094, vm1084=239297,
           pcb1173=56892, d1291=50801, rl1304=252948, rl1323=270199, nrw1379=56638, fl1400=20127, u1432=152970)
ATSP_OPT = dict(br17=39, ft53=6905, ft70=38673, ftv33=1286, ftv35=1473, ftv38=1530, ftv44=1613, ftv47=1776, ftv55=1608,
                ftv64=1839, ftv70=1950, ftv170=2755, kro124p=36230, p43=5620, rbg323=1326, rbg358=1163, rbg403=2465,
                rbg443=2720, ry48p=14422)


def load_exp(exp):
    rows = []
    for f in glob.glob(os.path.join(DATA, exp, '*', '*_runs.csv')):
        inst = os.path.basename(os.path.dirname(f))
        var = os.path.basename(f)[len(inst) + 1:-len('_runs.csv')]
        d = pd.read_csv(f)
        d['inst'], d['var'], d['exp'] = inst, var, exp
        rows.append(d)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def holm(p):
    p = np.asarray(p, float); m = len(p); order = np.argsort(p); adj = np.empty(m); run = 0
    for k, i in enumerate(order):
        run = max(run, (m - k) * p[i]); adj[i] = min(1.0, run)
    return adj


def paired(df, a, b, ref=None):
    """Per instance: median of a and b, Wilcoxon signed-rank on paired runs (same seeds), Holm-adjusted."""
    out = []
    for inst, g in df.groupby('inst'):
        A = g[g['var'] == a].sort_values('Run').Best.values; B = g[g['var'] == b].sort_values('Run').Best.values
        if len(A) == 0 or len(A) != len(B):
            continue
        try:
            p = wilcoxon(A, B).pvalue if np.any(A != B) else 1.0
        except ValueError:
            p = 1.0
        out.append(dict(inst=inst, n_runs=len(A), med_a=np.median(A), med_b=np.median(B), p=p))
    r = pd.DataFrame(out)
    if r.empty:
        return r
    r['p_holm'] = holm(r.p)
    r['result'] = np.where(r.p_holm >= 0.05, 'tie', np.where(r.med_a < r.med_b, a + ' better', b + ' better'))
    return r


def gap_table(df, ref):
    df = df[df.inst.isin(ref)].copy()
    df['gap'] = 100 * (df.Best / df.inst.map(ref) - 1)
    t = df.groupby(['inst', 'var']).gap.median().unstack()
    return t


def atsp_asymmetry():
    """Raw and effective asymmetry of each ATSP matrix (effective = potential part h_i - h_j removed)."""
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, 'inputs', 'atsp', '*.atsp'))):
        txt = open(f).read().split('EDGE_WEIGHT_SECTION')[1].split()
        n = int([l for l in open(f) if l.startswith('DIMENSION')][0].split(':')[1])
        D = np.array([float(x) for x in txt[:n * n]]).reshape(n, n); np.fill_diagonal(D, 0)
        S = (D + D.T) / 2; A = (D - D.T) / 2
        h = A.mean(axis=1); Aeff = A - (h[:, None] - h[None, :])
        rows.append(dict(inst=os.path.basename(f)[:-5], n=n, asym_raw=np.linalg.norm(A) / np.linalg.norm(S),
                         asym_eff=np.linalg.norm(Aeff) / np.linalg.norm(S)))
    return pd.DataFrame(rows)


def partial_spearman(x, y, z):
    """Partial Spearman correlation of x and y controlling for z (rank-residual method).

    Rank each variable, regress rank(x) and rank(y) on rank(z) by least squares, and correlate the residuals
    (Pearson). Two-sided p from t = r sqrt((k-3)/(1-r^2)) with k-3 degrees of freedom (one control variable)."""
    from scipy.stats import rankdata, t as tdist
    rx, ry, rz = (rankdata(np.asarray(v, float)) for v in (x, y, z))
    Z = np.column_stack([np.ones_like(rz), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1]); k = len(rx); df = k - 3
    p = float(2 * tdist.sf(abs(r) * np.sqrt(df / max(1e-12, 1 - r * r)), df)) if df > 0 else np.nan
    return r, p, k


def e1r_c_vs_em(e1r):
    """Session 2 addition: E1R controlled vs EM per move, one long table plus win/tie/loss counts per move.

    Same per-instance format as the E17 controlled-vs-EM tables (paired Wilcoxon, Holm over the instances that
    have both variants with equal run counts). win = controlled better, loss = EM better."""
    tabs, counts, lines = [], [], []
    for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
        r = paired(e1r, f'C_{m}', f'EM_{m}')
        if r.empty:
            lines.append(f'E1R controlled vs EM ({m}): not finished (no instance with both variants)')
            continue
        tabs.append(r.assign(move=m))
        w = int((r.result == f'C_{m} better').sum()); l = int((r.result == f'EM_{m} better').sum())
        t = int((r.result == 'tie').sum())
        counts.append(dict(move=m, k=len(r), wins=w, ties=t, losses=l))
        lines.append(f'E1R controlled vs EM ({m}): wins/ties/losses = {w}/{t}/{l} (k={len(r)} instances)')
    if tabs:
        pd.concat(tabs, ignore_index=True)[['move', 'inst', 'n_runs', 'med_a', 'med_b', 'p', 'p_holm', 'result']] \
            .to_csv(os.path.join(OUT, 'E1R_C_vs_EM_all_moves.csv'), index=False)
        pd.DataFrame(counts).to_csv(os.path.join(OUT, 'E1R_C_vs_EM_counts.csv'), index=False)
    return lines


def main():
    lines = []
    # E17 ATSP
    e17 = load_exp('E17_atsp_random')
    if not e17.empty:
        g = gap_table(e17, ATSP_OPT); g.to_csv(os.path.join(OUT, 'E17_random_median_gap.csv'))
        asy = atsp_asymmetry(); asy.to_csv(os.path.join(OUT, 'atsp_asymmetry.csv'), index=False)
        lines.append('E17 ATSP random start: median gap to optimum (%)\n' + g.round(1).to_string())
        for a, b in [('C_oropt', 'C_2opt'), ('C_ins', 'C_2opt'), ('C_oropt', 'C_ins')]:
            r = paired(e17, a, b); r.to_csv(os.path.join(OUT, f'E17_{a}_vs_{b}.csv'), index=False)
            if not r.empty: lines.append(f'E17 {a} vs {b}: ' + r.result.value_counts().to_dict().__str__())
        for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
            r = paired(e17, f'C_{m}', f'EM_{m}')
            if not r.empty:
                r.to_csv(os.path.join(OUT, f'E17_C_vs_EM_{m}.csv'), index=False)
                lines.append(f'E17 controlled vs EM ({m}): ' + str(r.result.value_counts().to_dict()))
        if 'C_oropt' in g and 'C_2opt' in g:
            adv = (g['C_2opt'] - g['C_oropt']).rename('oropt_advantage').reset_index()
            m = adv.merge(asy, on='inst')
            if len(m) > 3:
                for col in ['asym_raw', 'asym_eff', 'n']:
                    rho, p = spearmanr(m[col], m.oropt_advantage); lines.append(f'E17 or-opt advantage vs {col}: Spearman rho={rho:.2f} p={p:.3g} (k={len(m)})')
                mm = m.dropna(subset=['oropt_advantage', 'asym_eff', 'n'])
                if len(mm) > 3:
                    r_, p_, k_ = partial_spearman(mm.asym_eff, mm.oropt_advantage, mm.n)
                    lines.append(f'E17 or-opt advantage vs asym_eff, controlling for n: partial Spearman (rank residuals) rho={r_:.2f} p={p_:.3g} (k={k_})')
    e17k = load_exp('E17_atsp_kmd')
    if not e17k.empty:
        g = gap_table(e17k, ATSP_OPT); g.to_csv(os.path.join(OUT, 'E17_kmd_median_gap.csv'))
        lines.append('E17 ATSP k-medoids start: median gap (%)\n' + g.round(1).to_string())
    # E1R Euclidean integer distances
    e1r = load_exp('E1R_euc')
    if not e1r.empty:
        g = gap_table(e1r, BKS); g.to_csv(os.path.join(OUT, 'E1R_median_gap.csv'))
        cvars = [c for c in g.columns if c.startswith('C_')]
        win = g[cvars].idxmin(axis=1); lines.append('E1R winners: ' + str(win.value_counts().to_dict()))
        lines.append('E1R median gap (%)\n' + g.round(1).to_string())
        r = paired(e1r, 'C_oropt', 'C_2opt'); r.to_csv(os.path.join(OUT, 'E1R_C_oropt_vs_C_2opt.csv'), index=False)
        if not r.empty: lines.append('E1R C_oropt vs C_2opt: ' + str(r.result.value_counts().to_dict()))
        for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
            r = paired(e1r, f'C_{m}', f'EM_{m}')
            if not r.empty:
                r.to_csv(os.path.join(OUT, f'E1R_C_vs_EM_{m}.csv'), index=False)
                lines.append(f'E1R controlled vs EM ({m}): ' + str(r.result.value_counts().to_dict()))
        lines.extend(e1r_c_vs_em(e1r))
    # E15 supervisor clustering
    parts = []
    for exp in ['E15_fcm_index', 'E15_fcm_relabel', 'E15_fcm_shuffle', 'E15_fcm_centroid', 'E15_km_index']:
        d = load_exp(exp)
        if not d.empty: parts.append(d)
    if parts and not e1r.empty:
        d = pd.concat(parts + [e1r.assign(exp='E1R_euc')])
        d = d[d.inst.isin(BKS)]
        d['gap'] = 100 * (d.Best / d.inst.map(BKS) - 1)
        d['init_gap'] = 100 * (d.InitBest / d.inst.map(BKS) - 1)
        t = d.groupby(['exp', 'var']).agg(final_gap=('gap', 'median'), init_gap=('init_gap', 'median'), k=('inst', 'nunique'))
        t.to_csv(os.path.join(OUT, 'E15_summary.csv')); lines.append('E15 summary (median over instances and runs)\n' + t.round(1).to_string())
        for v in ['C_2opt', 'C_ins']:
            a = d[(d.exp == 'E15_fcm_index') & (d['var'] == v)].assign(var='index')
            b = d[(d.exp == 'E15_fcm_relabel') & (d['var'] == v)].assign(var='relabel')
            c = d[(d.exp == 'E1R_euc') & (d['var'] == v)].assign(var='random')
            for x, y, name in [(a, b, 'index_vs_relabel'), (a, c, 'index_vs_random'), (b, c, 'relabel_vs_random')]:
                r = paired(pd.concat([x, y]), x['var'].iloc[0] if len(x) else '', y['var'].iloc[0] if len(y) else '')
                if not r.empty:
                    r.to_csv(os.path.join(OUT, f'E15_{v}_{name}.csv'), index=False); lines.append(f'E15 {v} {name}: ' + str(r.result.value_counts().to_dict()))
    # E16 Manhattan: gap to the best tour found in any Manhattan run or landscape sample
    e16 = load_exp('E16_man_random')
    if not e16.empty:
        ref = e16.groupby('inst').Best.min().to_dict()
        for exp in ['E16_man_fcm_index']:
            d = load_exp(exp)
            if not d.empty:
                for i, v in d.groupby('inst').Best.min().items(): ref[i] = min(ref.get(i, np.inf), v)
        lf = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')
        if os.path.exists(lf):
            L = pd.read_csv(lf); L = L[L.dist == 'man']
            for i, v in L.groupby('inst').lo_min.min().items(): ref[i] = min(ref.get(i, np.inf), v)
        pd.Series(ref, name='best_found').to_csv(os.path.join(OUT, 'E16_reference_best_found.csv'))
        g = gap_table(e16, ref); g.to_csv(os.path.join(OUT, 'E16_median_gap_to_best_found.csv'))
        cvars = [c for c in g.columns if c.startswith('C_')]
        lines.append('E16 Manhattan winners: ' + str(g[cvars].idxmin(axis=1).value_counts().to_dict()))
        lines.append('E16 median gap to best found (%)\n' + g.round(1).to_string())
        for v in ['2opt', 'ins']:
            r = paired(e16, f'T_{v}', f'C_{v}')
            if not r.empty: r.to_csv(os.path.join(OUT, f'E16_T_vs_C_{v}.csv'), index=False); lines.append(f'E16 accept-ties vs strict ({v}): ' + str(r.result.value_counts().to_dict()))
    # Landscape
    lf = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')
    if os.path.exists(lf):
        L = pd.read_csv(lf); L['corr_len_over_n'] = L.corr_len / L.n
        t = L.pivot_table(index=['dist', 'move'], values=['corr_len_over_n', 'pair_overlap', 'fdc', 'overlap_best'], aggfunc='median')
        t.to_csv(os.path.join(OUT, 'landscape_summary.csv')); lines.append('Landscape medians by distance and move\n' + t.round(3).to_string())
        if not e1r.empty:
            g = gap_table(e1r, BKS); cv = [c for c in ['C_swap', 'C_ins', 'C_2opt', 'C_oropt'] if c in g]
            if cv:
                win = g[cv].idxmin(axis=1).str[2:].rename('winner').reset_index()
                Le = L[L.dist == 'euc']
                w = Le.pivot_table(index='inst', columns='move', values='pair_overlap').reset_index().merge(win, on='inst')
                w.to_csv(os.path.join(OUT, 'landscape_vs_E1R_winner.csv'), index=False)
    lines.extend(session3_extras())
    lines.extend(session4_extras())
    open(os.path.join(OUT, 'summary.txt'), 'w').write('\n\n'.join(lines))
    print('\n\n'.join(lines))


LKH_REF = os.path.join(ROOT, 'results', 'references', 'man_lkh3.csv')       # columns instance, best_length, ... (if LKH-3 was run)
LAND_OLD = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')
LAND_NEW = os.path.join(ROOT, 'results', 'landscape_full')                   # replicate / larger local-optimum samples (*.csv)


def session4_extras():
    """Session 4 additions (new files only).
    (a) Manhattan references: best tour found in this study (as before) and, if results/references/man_lkh3.csv exists, the LKH-3
        tour; median gap per instance and move against each, and a per-move summary (median and range over instances).
    (b) Landscape: the original local-optimum sample (results/landscape/landscape.csv) against each sample in results/landscape_full/."""
    lines = []
    e16 = load_exp('E16_man_random')
    bf = os.path.join(OUT, 'E16_reference_best_found.csv')
    if not e16.empty and os.path.exists(bf):
        ref = pd.read_csv(bf, index_col=0).iloc[:, 0].rename('best_found_in_study')
        R = ref.to_frame()
        if os.path.exists(LKH_REF):
            lk = pd.read_csv(LKH_REF).set_index('instance').best_length.rename('lkh3')
            R = R.join(lk, how='left')
            R['lkh3_le_best_found'] = R.lkh3 <= R.best_found_in_study
        R.index.name = 'inst'; R.to_csv(os.path.join(OUT, 'E16_references.csv'))
        rows = []
        for col in [c for c in ['lkh3', 'best_found_in_study'] if c in R]:
            g = gap_table(e16, R[col].dropna().to_dict())
            g.to_csv(os.path.join(OUT, f'E16_median_gap_to_{col}.csv'))
            for v in g.columns:
                s = g[v].dropna()
                rows.append(dict(reference=col, var=v, k=len(s), median=s.median(), min=s.min(), max=s.max()))
        if rows:
            t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'E16_gap_summary_by_move.csv'), index=False)
            lines.append('E16 Manhattan median gap per move (median and range over instances of the per-instance median)\n' + t.round(2).to_string(index=False))
        if 'lkh3' not in R:
            lines.append('E16: no LKH-3 references (results/references/man_lkh3.csv missing); gaps are to the best tour found in this study')
    # (b) landscape: old sample vs each new sample
    if os.path.exists(LAND_OLD) and os.path.isdir(LAND_NEW):
        old = pd.read_csv(LAND_OLD)
        cols = ['lo_mean', 'pair_overlap', 'overlap_best', 'fdc']
        summ, inst_rows, res_rows = [], [], []
        for f in sorted(glob.glob(os.path.join(LAND_NEW, '*.csv'))):
            tag = os.path.basename(f)[:-4]
            if tag.startswith('landscape_compare') or tag.startswith('landscape_residuals'):
                continue
            new = pd.read_csv(f)
            m = old.merge(new, on=['inst', 'dist', 'move'], suffixes=('_old', '_new'))
            if m.empty:
                continue
            for (dist, move), g in m.groupby(['dist', 'move']):
                row = dict(sample=tag, dist=dist, move=move, k=len(g), samples_old=int(g.samples_old.median()), samples_new=int(g.samples_new.median()),
                           sec_per_descent_new_median=g.desc_sec_new.median(), sec_per_descent_new_max=g.desc_sec_new.max())
                for c in cols:
                    row[f'{c}_old_median'] = g[f'{c}_old'].median(); row[f'{c}_new_median'] = g[f'{c}_new'].median()
                    row[f'{c}_rho_inst'] = spearmanr(g[f'{c}_old'], g[f'{c}_new'])[0] if len(g) > 3 else np.nan
                row['lo_mean_rel_diff_median_pct'] = float(np.median(100 * (g.lo_mean_new / g.lo_mean_old - 1)))
                summ.append(row)
            # swap / 2-opt local-optimum ratio and its residual against log n, old and new
            for dist in ['euc', 'man']:
                for which, D_ in [('old', old), ('new', new)]:
                    d = D_[D_.dist == dist]
                    w = d.pivot_table(index='inst', columns='move', values='lo_mean'); nn = d.groupby('inst').n.first()
                    if not {'swap', '2opt'} <= set(w.columns):
                        continue
                    w = w[['swap', '2opt']].dropna()   # instances with both moves only (a sample may be incomplete)
                    if len(w) < 5:
                        continue
                    x = np.log(nn.loc[w.index].values.astype(float)); y = np.log((w['swap'] / w['2opt']).values)
                    b, a = np.polyfit(x, y, 1); res = y - (a + b * x)
                    for i, inst in enumerate(w.index):
                        res_rows.append(dict(sample=tag, dist=dist, which=which, inst=inst, n=int(nn[inst]), log_ratio=y[i], slope=b,
                                             residual=res[i], rank=int((res > res[i]).sum()) + 1))
        if summ:
            t = pd.DataFrame(summ); t.to_csv(os.path.join(OUT, 'landscape_old_vs_new.csv'), index=False)
            lines.append('Landscape: old sample vs new sample(s)\n' + t[['sample', 'dist', 'move', 'k', 'samples_new', 'pair_overlap_old_median', 'pair_overlap_new_median',
                                                                        'fdc_old_median', 'fdc_new_median', 'lo_mean_rel_diff_median_pct']].round(3).to_string(index=False))
        if res_rows:
            t = pd.DataFrame(res_rows); t.to_csv(os.path.join(OUT, 'landscape_residuals_old_vs_new.csv'), index=False)
            for (tag, dist, which), g in t.groupby(['sample', 'dist', 'which']):
                top = g.sort_values('residual', ascending=False).head(5)
                lines.append(f'Landscape residuals {tag} {dist} {which}: slope {g.slope.iloc[0]:.3f}; top ' + ', '.join(f'{r.inst} {r.residual:+.2f}' for r in top.itertuples()))
    return lines


def _counts(r, a, b):
    """win/tie/loss of a against b from a paired() table."""
    return dict(k=len(r), a_better=int((r.result == f'{a} better').sum()), ties=int((r.result == 'tie').sum()),
                b_better=int((r.result == f'{b} better').sum()))


def session3_extras():
    """Session 3 additions (new files only; nothing above is changed). Every number quoted in the manuscript drafts
    (manuscript/sections/ext_*.tex) that is not already in another CSV is written here."""
    lines = []
    sizes = {}
    for f in glob.glob(os.path.join(ROOT, 'inputs', '*.tsp')):
        sizes[os.path.basename(f)[:-4]] = sum(1 for l in open(f) if len(l.split()) == 3 and l.split()[0].isdigit())
    e1r = load_exp('E1R_euc')
    # (1) E1R vs E1 winners, rule of the main paper: lowest mean Best among C_swap, C_ins, C_2opt, C_rev; 2-opt = reversion
    rows = []
    for inst in sorted(BKS, key=lambda i: sizes.get(i, 0)):
        m1, mr = {}, {}
        for v in ['C_swap', 'C_ins', 'C_2opt', 'C_rev']:
            f = glob.glob(os.path.join(DATA, 'E1_benchmark', f'{inst}_{v}_runs_*.csv'))
            if f: m1[v] = pd.read_csv(f[0]).Best.mean()
            g = e1r[(e1r.inst == inst) & (e1r['var'] == v)] if not e1r.empty else e1r
            if len(g): mr[v] = g.Best.mean()
        if len(m1) == 4 and len(mr) == 4:
            w1, wr = min(m1, key=m1.get), min(mr, key=mr.get)
            merge = lambda w: 'C_2opt/rev' if w in ('C_2opt', 'C_rev') else w
            rows.append(dict(inst=inst, n=sizes[inst], winner_E1=w1, winner_E1R=wr, same=merge(w1) == merge(wr)))
    if rows:
        t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'E1R_vs_E1_winners.csv'), index=False)
        lines.append(f'E1R vs E1 winner (lowest mean, 4 original moves, 2-opt = reversion): same on {int(t.same.sum())}/{len(t)}')
    # (2) E1R controlled vs EM: ratio of median gaps per instance and move, and a per-move summary
    if not e1r.empty:
        g = gap_table(e1r, BKS); rr = []
        for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
            if f'C_{m}' in g and f'EM_{m}' in g:
                for inst, row in g.iterrows():
                    if pd.notna(row[f'C_{m}']) and pd.notna(row[f'EM_{m}']):
                        rr.append(dict(move=m, inst=inst, n=sizes.get(inst), gap_C=row[f'C_{m}'], gap_EM=row[f'EM_{m}'],
                                       ratio_EM_over_C=row[f'EM_{m}'] / row[f'C_{m}'] if row[f'C_{m}'] > 0 else np.nan))
        if rr:
            t = pd.DataFrame(rr); t.to_csv(os.path.join(OUT, 'E1R_C_vs_EM_gap_ratio.csv'), index=False)
            s = t.groupby('move').agg(k=('inst', 'size'), n_min=('n', 'min'), n_max=('n', 'max'), ratio_min=('ratio_EM_over_C', 'min'),
                                      ratio_median=('ratio_EM_over_C', 'median'), ratio_max=('ratio_EM_over_C', 'max'))
            s.to_csv(os.path.join(OUT, 'E1R_C_vs_EM_gap_ratio_summary.csv'))
            lines.append('E1R EM/C median-gap ratio by move\n' + s.round(2).to_string())
    # (3) controlled vs EM counts for E1R and E17 side by side
    rows = []
    for exp in ['E1R_euc', 'E17_atsp_random']:
        d = e1r if exp == 'E1R_euc' else load_exp(exp)
        for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
            if d.empty: continue
            r = paired(d, f'C_{m}', f'EM_{m}')
            if not r.empty:
                c = _counts(r, f'C_{m}', f'EM_{m}'); rows.append(dict(exp=exp, move=m, k=c['k'], ctrl_better=c['a_better'],
                                                                     ties=c['ties'], em_better=c['b_better']))
    if rows: pd.DataFrame(rows).to_csv(os.path.join(OUT, 'C_vs_EM_counts_E1R_E17.csv'), index=False)
    # (4) E16 vs E1R winners (median gap, four controlled moves) and a paired test of the two winning moves where they differ
    mg = os.path.join(OUT, 'E16_median_gap_to_best_found.csv'); eg = os.path.join(OUT, 'E1R_median_gap.csv')
    e16 = load_exp('E16_man_random')
    if os.path.exists(mg) and os.path.exists(eg) and not e16.empty:
        M = pd.read_csv(mg, index_col=0); E = pd.read_csv(eg, index_col=0); C4o = ['C_swap', 'C_ins', 'C_2opt', 'C_oropt']
        full = M[[c for c in C4o if c in M]].dropna().index if all(c in M for c in C4o) else []
        rows = []
        for inst in full:
            wm, we = M.loc[inst, C4o].idxmin(), E.loc[inst, C4o].idxmin(); row = dict(inst=inst, n=sizes.get(inst), winner_man=wm, winner_euc=we, same=wm == we)
            if wm != we:
                row['p_man'] = paired(e16[e16.inst == inst], wm, we).p.iloc[0]; row['p_euc'] = paired(e1r[e1r.inst == inst], wm, we).p.iloc[0]
            rows.append(row)
        if rows:
            t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'E16_vs_E1R_winners.csv'), index=False)
            lines.append(f'E16 vs E1R winner (median gap, 4 moves): same on {int(t.same.sum())}/{len(t)}')
        # (5) accept-ties vs strict on Manhattan: counts
        rows = []
        for v in ['2opt', 'ins']:
            r = paired(e16, f'T_{v}', f'C_{v}')
            if not r.empty:
                c = _counts(r, f'T_{v}', f'C_{v}'); rows.append(dict(move=v, k=c['k'], ties_variant_better=c['a_better'], tie=c['ties'], strict_better=c['b_better'],
                                                                   median_rel_diff_pct=float(np.median(100 * (r.med_a / r.med_b - 1)))))
        if rows:
            t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'E16_T_vs_C_counts.csv'), index=False); lines.append('E16 accept ties vs strict\n' + t.to_string(index=False))
    # (6) clustering start: every pair of start types per move (paired by seed, Holm over instances)
    starts = {'index': 'E15_fcm_index', 'relabel': 'E15_fcm_relabel', 'shuffle': 'E15_fcm_shuffle',
              'centroid': 'E15_fcm_centroid', 'km_index': 'E15_km_index'}  # last two added in session 4
    D = {k: load_exp(v) for k, v in starts.items()}; D['random'] = e1r
    rows = []
    for v in ['C_swap', 'C_ins', 'C_2opt', 'C_oropt']:
        for a, b in [('index', 'relabel'), ('index', 'shuffle'), ('relabel', 'shuffle'), ('index', 'random'), ('relabel', 'random'), ('shuffle', 'random'),
                     ('index', 'centroid'), ('centroid', 'random'), ('index', 'km_index'), ('km_index', 'random')]:
            if D[a].empty or D[b].empty: continue
            x = D[a][D[a]['var'] == v].assign(var=a); y = D[b][D[b]['var'] == v].assign(var=b)
            if x.empty or y.empty: continue
            r = paired(pd.concat([x, y]), a, b)
            if not r.empty:
                c = _counts(r, a, b); rows.append(dict(move=v, a=a, b=b, k=c['k'], a_better=c['a_better'], ties=c['ties'], b_better=c['b_better'],
                                                     median_ratio_b_over_a=float(np.median(r.med_b / r.med_a))))
    if rows:
        t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'E15_pairs_counts.csv'), index=False); lines.append('E15 start-type pairs (paired Wilcoxon, Holm)\n' + t.to_string(index=False))
    # (7) Manhattan FCM start vs Manhattan random start
    mf = load_exp('E16_man_fcm_index')
    if not mf.empty and not e16.empty:
        rows = []
        for v in ['C_swap', 'C_ins', 'C_2opt', 'C_oropt']:
            x = mf[mf['var'] == v].assign(var='fcm_index'); y = e16[e16['var'] == v].assign(var='random')
            if x.empty or y.empty: continue
            r = paired(pd.concat([x, y]), 'fcm_index', 'random')
            if not r.empty:
                c = _counts(r, 'fcm_index', 'random'); rows.append(dict(move=v, k=c['k'], fcm_better=c['a_better'], ties=c['ties'], random_better=c['b_better']))
        if rows: pd.DataFrame(rows).to_csv(os.path.join(OUT, 'E16_fcm_vs_random_counts.csv'), index=False)
    # (8) landscape: log(mean swap LO / mean 2-opt LO) against log n, least squares, residual per instance
    lf = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')
    if os.path.exists(lf):
        L = pd.read_csv(lf); rows = []
        for dist in ['euc', 'man']:
            w = L[L.dist == dist].pivot_table(index='inst', columns='move', values='lo_mean'); nn = L[L.dist == dist].groupby('inst').n.first()
            x = np.log(nn.loc[w.index].values.astype(float)); y = np.log((w['swap'] / w['2opt']).values)
            b, a = np.polyfit(x, y, 1); res = y - (a + b * x)
            for i, inst in enumerate(w.index):
                rows.append(dict(dist=dist, inst=inst, n=int(nn[inst]), lo_swap=w.loc[inst, 'swap'], lo_2opt=w.loc[inst, '2opt'], log_n=x[i],
                                 log_ratio=y[i], slope=b, intercept=a, residual=res[i], rank_residual=int((res > res[i]).sum()) + 1))
        t = pd.DataFrame(rows); t.to_csv(os.path.join(OUT, 'landscape_lo_ratio_residuals.csv'), index=False)
        for dist in ['euc', 'man']:
            s = t[t.dist == dist].sort_values('residual', ascending=False)
            lines.append(f'Landscape {dist}: slope {s.slope.iloc[0]:.3f}; top residuals ' + ', '.join(f'{r.inst} {r.residual:+.2f}' for r in s.head(5).itertuples()))
    # (9) E17: or-opt advantage over 2-opt against asymmetry: Spearman and partial Spearman (controlling for n)
    gf = os.path.join(OUT, 'E17_random_median_gap.csv'); af = os.path.join(OUT, 'atsp_asymmetry.csv')
    if os.path.exists(gf) and os.path.exists(af):
        g = pd.read_csv(gf, index_col=0); asy = pd.read_csv(af)
        m = (g['C_2opt'] - g['C_oropt']).rename('adv').reset_index().merge(asy, on='inst').dropna()
        rows = []
        for col in ['asym_raw', 'asym_eff', 'n']:
            rho, p = spearmanr(m[col], m.adv); rows.append(dict(test=f'spearman adv~{col}', rho=rho, p=p, k=len(m)))
        for name, mm in [('all', m), ('without br17', m[m.inst != 'br17'])]:
            r_, p_, k_ = partial_spearman(mm.asym_eff, mm.adv, mm.n); rows.append(dict(test=f'partial spearman adv~asym_eff | n ({name})', rho=r_, p=p_, k=k_))
        pd.DataFrame(rows).to_csv(os.path.join(OUT, 'E17_asymmetry_correlations.csv'), index=False)
        m.to_csv(os.path.join(OUT, 'E17_oropt_advantage.csv'), index=False)
    # (10) or-opt vs 2-opt (and insertion vs 2-opt) counts, symmetric and ATSP
    rows = []
    for exp, d in [('E1R_euc', e1r), ('E17_atsp_random', load_exp('E17_atsp_random'))]:
        for a, b in [('C_oropt', 'C_2opt'), ('C_ins', 'C_2opt'), ('C_oropt', 'C_ins')]:
            if d.empty: continue
            r = paired(d, a, b)
            if not r.empty: c = _counts(r, a, b); rows.append(dict(exp=exp, a=a, b=b, k=c['k'], a_better=c['a_better'], ties=c['ties'], b_better=c['b_better']))
    if rows: pd.DataFrame(rows).to_csv(os.path.join(OUT, 'move_pairs_counts.csv'), index=False)
    # (11) per variant: median over instances of the per-instance median gap, and winner counts (lowest median gap)
    rows = []
    for name, f in [('E1R_euc', 'E1R_median_gap.csv'), ('E17_atsp_random', 'E17_random_median_gap.csv'), ('E16_man_random', 'E16_median_gap_to_best_found.csv')]:
        p = os.path.join(OUT, f)
        if not os.path.exists(p): continue
        g = pd.read_csv(p, index_col=0); cv = [c for c in g if c.startswith('C_')]; full = g[cv].dropna()
        is_min = full.eq(full.min(axis=1), axis=0); n_min = is_min.sum(axis=1)
        for c in g.columns:
            rows.append(dict(exp=name, var=c, k=int(g[c].notna().sum()), median_of_median_gaps=g[c].median(),
                             wins_strict_among_controlled=int((is_min[c] & (n_min == 1)).sum()) if c in cv else np.nan,
                             wins_shared_among_controlled=int((is_min[c] & (n_min > 1)).sum()) if c in cv else np.nan,
                             k_complete_controlled=len(full)))
    if rows: pd.DataFrame(rows).to_csv(os.path.join(OUT, 'gap_medians_by_variant.csv'), index=False)
    return lines


if __name__ == '__main__':
    main()
