"""Independent check of the Session 4 numbers (does NOT import or read analysis/extensions.py's logic).

Recomputes every number used in the Session 4 report directly from the raw data:
  data/<EXP>/<inst>/<inst>_<VAR>_runs.csv, results/landscape/landscape.csv, results/landscape_full/*.csv, inputs/*.tsp, logs/.
Writes results/extensions/verify_session4_values.csv (key, value) and then compares each value with the corresponding entry
in the CSVs written by analysis/extensions.py, printing every mismatch.

Statistics (own implementation): runs joined on Run (same seed), two-sided Wilcoxon signed-rank (scipy; p = 1 if all pairs are
equal), Holm step-down over the instances of one comparison, tie if p_Holm >= 0.05, otherwise the variant with the lower median wins.
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')
EXT = os.path.join(ROOT, 'results', 'extensions')
OUTF = os.path.join(EXT, 'verify_session4_values.csv')
SESSION_START = 'START 2026-12-05 02:09:21'
BKS = {'eil51': 426, 'berlin52': 7542, 'st70': 675, 'kroA100': 21282, 'bier127': 118282, 'ch150': 6528, 'pr152': 73682,
       'rat195': 2323, 'kroA200': 29368, 'pr226': 80369, 'a280': 2579, 'pr299': 48191, 'lin318': 42029, 'pr439': 107217,
       'd493': 35002, 'u574': 36905, 'rat575': 6773, 'p654': 34643, 'u724': 41910, 'rat783': 8806, 'pr1002': 259045,
       'u1060': 224094, 'vm1084': 239297, 'pcb1173': 56892, 'd1291': 50801, 'rl1304': 252948, 'rl1323': 270199,
       'nrw1379': 56638, 'fl1400': 20127, 'u1432': 152970}
C4 = ['C_swap', 'C_ins', 'C_2opt', 'C_oropt']
V = {}  # key -> value


def put(key, value):
    V[key] = value


def runs(exp, inst, var):
    f = os.path.join(DATA, exp, inst, f'{inst}_{var}_runs.csv')
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f)
    return d if len(d) == 30 else None


def insts(exp):
    return sorted(os.path.basename(p) for p in glob.glob(os.path.join(DATA, exp, '*')) if os.path.isdir(p))


def holm_adjust(p):
    p = np.asarray(p, float); m = len(p); idx = np.argsort(p); out = np.empty(m); prev = 0.0
    for rank, i in enumerate(idx):
        prev = max(prev, (m - rank) * p[i]); out[i] = min(prev, 1.0)
    return out


def compare(exp_a, var_a, exp_b, var_b, instances):
    """Paired comparison per instance, Holm over the instances that have both; returns DataFrame and (a_better, ties, b_better)."""
    rows = []
    for i in instances:
        a, b = runs(exp_a, i, var_a), runs(exp_b, i, var_b)
        if a is None or b is None:
            continue
        j = a[['Run', 'Best']].merge(b[['Run', 'Best']], on='Run', suffixes=('_a', '_b'))
        if len(j) != 30:
            continue
        diff = j.Best_a.values - j.Best_b.values
        p = 1.0 if np.all(diff == 0) else wilcoxon(j.Best_a.values, j.Best_b.values).pvalue
        rows.append(dict(inst=i, med_a=np.median(j.Best_a), med_b=np.median(j.Best_b), p=p))
    r = pd.DataFrame(rows)
    if r.empty:
        return r, (0, 0, 0)
    r['p_holm'] = holm_adjust(r.p.values)
    sig = r.p_holm < 0.05
    a_b = int((sig & (r.med_a < r.med_b)).sum()); b_b = int((sig & (r.med_b < r.med_a)).sum())
    return r, (a_b, int((~sig).sum()), b_b)


def sizes():
    s = {}
    for f in glob.glob(os.path.join(ROOT, 'inputs', '*.tsp')):
        s[os.path.basename(f)[:-4]] = sum(1 for l in open(f) if len(l.split()) == 3 and l.split()[0].isdigit())
    return s


def main():
    N = sizes(); I30 = sorted(BKS, key=lambda i: N[i])
    # ---------- jobs this session (log) ----------
    log = open(os.path.join(ROOT, 'logs', 'run_q2_progress.txt')).read().splitlines()
    k = max(i for i, l in enumerate(log) if l.startswith(SESSION_START))
    jl = [l for l in log[k + 1:] if re.match(r'\d\d:\d\d:\d\d \d+/\d+ ', l)]
    put('log.jobs', len(jl)); put('log.rc_nonzero', sum(' rc=0 ' not in l for l in jl))
    for exp in ['E15_fcm_index', 'E15_fcm_relabel', 'E16_man_fcm_index', 'E15_fcm_centroid', 'E15_km_index']:
        put(f'log.jobs.{exp}', sum(f' {exp} ' in l for l in jl))
    # ---------- completeness per experiment x variant ----------
    for exp, vs in [('E15_fcm_index', C4), ('E15_fcm_relabel', C4), ('E15_fcm_shuffle', C4), ('E15_fcm_centroid', C4), ('E15_km_index', C4),
                    ('E16_man_fcm_index', C4), ('E16_man_random', C4 + ['T_2opt', 'T_ins']),
                    ('E1R_euc', ['C_swap', 'C_ins', 'C_2opt', 'C_rev', 'C_oropt', 'EM_swap', 'EM_ins', 'EM_2opt', 'EM_rev', 'EM_oropt'])]:
        for v in vs:
            put(f'complete.{exp}.{v}', sum(runs(exp, i, v) is not None for i in I30))
    # ---------- E1R controlled vs EM ----------
    tot = [0, 0, 0]
    for m in ['swap', 'ins', '2opt', 'rev', 'oropt']:
        r, (w, t, l) = compare('E1R_euc', f'C_{m}', 'E1R_euc', f'EM_{m}', I30)
        put(f'E1R.CvsEM.{m}.k', len(r)); put(f'E1R.CvsEM.{m}.wins', w); put(f'E1R.CvsEM.{m}.ties', t); put(f'E1R.CvsEM.{m}.losses', l)
        tot = [tot[0] + w, tot[1] + t, tot[2] + l]
        if len(r):
            gc = 100 * (r.med_a / r.inst.map(BKS) - 1); ge = 100 * (r.med_b / r.inst.map(BKS) - 1)
            put(f'E1R.CvsEM.{m}.median_gap_ratio', float(np.median(ge / gc)))
            put(f'E1R.CvsEM.{m}.max_n_tie', int(r[r.p_holm >= 0.05].inst.map(N).max()) if (r.p_holm >= 0.05).any() else 0)
    put('E1R.CvsEM.all.wins', tot[0]); put('E1R.CvsEM.all.ties', tot[1]); put('E1R.CvsEM.all.losses', tot[2])
    # ---------- E16 tie variants vs strict (Manhattan), and Euclidean if present ----------
    for v in ['2opt', 'ins']:
        r, (w, t, l) = compare('E16_man_random', f'T_{v}', 'E16_man_random', f'C_{v}', I30)
        put(f'E16.T_vs_C.{v}.k', len(r)); put(f'E16.T_vs_C.{v}.T_better', w); put(f'E16.T_vs_C.{v}.ties', t); put(f'E16.T_vs_C.{v}.C_better', l)
        if len(r):
            put(f'E16.T_vs_C.{v}.median_rel_diff_pct', float(np.median(100 * (r.med_a / r.med_b - 1))))
        put(f'E1R.T_vs_C.{v}.k', sum(runs('E1R_euc', i, f'T_{v}') is not None for i in I30))
    # ---------- E15 start types ----------
    starts = {'index': 'E15_fcm_index', 'relabel': 'E15_fcm_relabel', 'shuffle': 'E15_fcm_shuffle', 'centroid': 'E15_fcm_centroid',
              'km_index': 'E15_km_index', 'random': 'E1R_euc'}
    pairs = [('index', 'relabel'), ('index', 'shuffle'), ('relabel', 'shuffle'), ('index', 'random'), ('relabel', 'random'),
             ('shuffle', 'random'), ('index', 'centroid'), ('centroid', 'random'), ('index', 'km_index'), ('km_index', 'random')]
    for v in C4:
        for a, b in pairs:
            r, (w, t, l) = compare(starts[a], v, starts[b], v, I30)
            if len(r):
                put(f'E15.{v}.{a}_vs_{b}.k', len(r)); put(f'E15.{v}.{a}_vs_{b}.a_better', w)
                put(f'E15.{v}.{a}_vs_{b}.ties', t); put(f'E15.{v}.{a}_vs_{b}.b_better', l)
        for s, exp in starts.items():
            g = [runs(exp, i, v) for i in I30]
            d = pd.concat([x.assign(inst=i) for x, i in zip(g, I30) if x is not None]) if any(x is not None for x in g) else None
            if d is not None:
                put(f'E15.{v}.{s}.k', d.inst.nunique())
                put(f'E15.{v}.{s}.final_gap_median', float(np.median(100 * (d.Best / d.inst.map(BKS) - 1))))
                put(f'E15.{v}.{s}.init_gap_median', float(np.median(100 * (d.InitBest / d.inst.map(BKS) - 1))))
    # ---------- E16 FCM start vs random start (Manhattan) ----------
    for v in C4:
        r, (w, t, l) = compare('E16_man_fcm_index', v, 'E16_man_random', v, I30)
        if len(r):
            put(f'E16.fcm_vs_random.{v}.k', len(r)); put(f'E16.fcm_vs_random.{v}.fcm_better', w)
            put(f'E16.fcm_vs_random.{v}.ties', t); put(f'E16.fcm_vs_random.{v}.random_better', l)
    # ---------- Manhattan reference (best found), gaps per move, winners vs Euclidean ----------
    L = pd.read_csv(os.path.join(ROOT, 'results', 'landscape', 'landscape.csv'))
    ref = {}
    for i in I30:
        cand = [x.Best.min() for exp in ['E16_man_random', 'E16_man_fcm_index'] for v in C4 + ['T_2opt', 'T_ins']
                for x in [runs(exp, i, v)] if x is not None]
        lm = L[(L.dist == 'man') & (L.inst == i)].lo_min
        ref[i] = min(cand + ([lm.min()] if len(lm) else []))
    # how much the FCM-start runs improved the best-found references (independent of the reference file)
    improved, rel = 0, []
    for i in I30:
        f_ = [x.Best.min() for v in C4 for x in [runs('E16_man_fcm_index', i, v)] if x is not None]
        o_ = [x.Best.min() for v in C4 + ['T_2opt', 'T_ins'] for x in [runs('E16_man_random', i, v)] if x is not None]
        lm = L[(L.dist == 'man') & (L.inst == i)].lo_min
        o_ = o_ + ([lm.min()] if len(lm) else [])
        if f_ and min(f_) < min(o_):
            improved += 1; rel.append(100 * (1 - min(f_) / min(o_)))
    put('E16.ref_improved_by_fcm.count', improved)
    put('E16.ref_improved_by_fcm.median_pct', float(np.median(rel)) if rel else 0.0)
    put('E16.ref_improved_by_fcm.max_pct', float(max(rel)) if rel else 0.0)
    lk = os.path.join(ROOT, 'results', 'references', 'man_lkh3.csv')
    put('E16.lkh3_available', int(os.path.exists(lk)))
    for v in C4 + ['T_2opt', 'T_ins']:
        g = [100 * (np.median(x.Best) / ref[i] - 1) for i in I30 for x in [runs('E16_man_random', i, v)] if x is not None]
        if g:
            put(f'E16.gap_best_found.{v}.median', float(np.median(g))); put(f'E16.gap_best_found.{v}.min', float(min(g)))
            put(f'E16.gap_best_found.{v}.max', float(max(g)))
    same, wm_counts = 0, {}
    for i in I30:
        mm = {v: np.median(x.Best) for v in C4 for x in [runs('E16_man_random', i, v)] if x is not None}
        me = {v: np.median(x.Best) for v in C4 for x in [runs('E1R_euc', i, v)] if x is not None}
        if len(mm) == 4 and len(me) == 4:
            wm, we = min(mm, key=mm.get), min(me, key=me.get)
            same += wm == we; wm_counts[wm] = wm_counts.get(wm, 0) + 1
    put('E16.winner_same_as_euc', same)
    for v in C4:
        put(f'E16.winner_count.{v}', wm_counts.get(v, 0))
    # ---------- landscape: old vs new sample ----------
    newf = sorted(glob.glob(os.path.join(ROOT, 'results', 'landscape_full', '*.csv')))
    for f in newf:
        tag = os.path.basename(f)[:-4]; new = pd.read_csv(f)
        put(f'land.{tag}.rows', len(new)); put(f'land.{tag}.descents_total', int(new.samples.sum()))
        put(f'land.{tag}.sec_per_descent_median', float(new.desc_sec.median()))
        put(f'land.{tag}.cpu_hours', float((new.desc_sec * new.samples).sum() / 3600))
        n_ = new.n.astype(float); put(f'land.{tag}.cpu_hours_if_1000_200', float((new.desc_sec * np.where(n_ <= 500, 1000, 200)).sum() / 3600))
        m = L.merge(new, on=['inst', 'dist', 'move'], suffixes=('_old', '_new'))
        from scipy.stats import spearmanr
        for (dist, move), g in m.groupby(['dist', 'move']):
            for c in ['pair_overlap', 'overlap_best', 'fdc']:
                put(f'land.{tag}.{dist}.{move}.{c}.old_median', float(g[f'{c}_old'].median()))
                put(f'land.{tag}.{dist}.{move}.{c}.new_median', float(g[f'{c}_new'].median()))
            for c in ['lo_mean', 'pair_overlap', 'overlap_best', 'fdc']:
                put(f'land.{tag}.{dist}.{move}.{c}.rho_inst', float(spearmanr(g[f'{c}_old'], g[f'{c}_new'])[0]))
            put(f'land.{tag}.{dist}.{move}.lo_mean_rel_diff_median_pct', float(np.median(100 * (g.lo_mean_new / g.lo_mean_old - 1))))
        for c in ['lo_mean', 'pair_overlap', 'overlap_best', 'fdc']:
            rr = [V[k] for k in V if k.startswith(f'land.{tag}.') and k.endswith(f'.{c}.rho_inst')]
            put(f'land.{tag}.{c}.rho_inst_min', float(min(rr))); put(f'land.{tag}.{c}.rho_inst_max', float(max(rr)))
        for dist in ['euc', 'man']:
            for which, D_ in [('old', L), ('new', new)]:
                d = D_[D_.dist == dist]
                w = d.pivot_table(index='inst', columns='move', values='lo_mean')
                if not {'swap', '2opt'} <= set(w.columns):
                    continue
                w = w[['swap', '2opt']].dropna()
                if len(w) < 5:
                    continue
                x = np.log(d.groupby('inst').n.first().loc[w.index].values.astype(float)); y = np.log(w['swap'] / w['2opt']).values
                A = np.vstack([x, np.ones_like(x)]).T; coef = np.linalg.lstsq(A, y, rcond=None)[0]; res = y - A @ coef
                order = list(w.index[np.argsort(-res)][:4])
                put(f'land.{tag}.{dist}.{which}.slope', float(coef[0])); put(f'land.{tag}.{dist}.{which}.top4', ','.join(order))
                for inst in ['p654', 'fl1400', 'pr226', 'pr152']:
                    if inst in w.index:
                        put(f'land.{tag}.{dist}.{which}.residual.{inst}', float(res[list(w.index).index(inst)]))
    # ---------- correlation length vs exact theory (swap r1 = 1-4/n; 2-opt r1 = 1 - 2(n-1)/(n(n-3))) ----------
    from scipy.stats import spearmanr
    T = L[L.move.isin(['swap', '2opt'])].copy(); nn = T.n.astype(float)
    r1 = np.where(T.move == 'swap', 1 - 4 / nn, 1 - 2 * (nn - 1) / (nn * (nn - 3)))
    T['ratio'] = T.corr_len / (-1 / np.log(r1))
    for (dist, move), g in T.groupby(['dist', 'move']):
        put(f'corrlen.{dist}.{move}.ratio_median', float(g.ratio.median()))
        put(f'corrlen.{dist}.{move}.ratio_min', float(g.ratio.min())); put(f'corrlen.{dist}.{move}.ratio_max', float(g.ratio.max()))
    A = []
    for f in sorted(glob.glob(os.path.join(ROOT, 'inputs', 'atsp', '*.atsp'))):
        txt = open(f).read().split('EDGE_WEIGHT_SECTION')[1].split()
        n_ = int([l for l in open(f) if l.startswith('DIMENSION')][0].split(':')[1])
        Dm = np.array([float(x) for x in txt[:n_ * n_]]).reshape(n_, n_); np.fill_diagonal(Dm, 0)
        S = (Dm + Dm.T) / 2; Aa = (Dm - Dm.T) / 2; h = Aa.mean(axis=1)
        A.append(dict(inst=os.path.basename(f)[:-5], raw=np.linalg.norm(Aa) / np.linalg.norm(S),
                      eff=np.linalg.norm(Aa - (h[:, None] - h[None, :])) / np.linalg.norm(S)))
    A = pd.DataFrame(A).merge(T[(T.dist == 'explicit') & (T.move == '2opt')][['inst', 'ratio']], on='inst')
    for c in ['eff', 'raw']:
        rho, p = spearmanr(A[c], A.ratio); put(f'corrlen.atsp2opt_vs_asym_{c}.rho', float(rho)); put(f'corrlen.atsp2opt_vs_asym_{c}.p', float(p))
    put('corrlen.atsp2opt.p43_ratio', float(A[A.inst == 'p43'].ratio.iloc[0]))
    out = pd.Series(V, name='value'); out.index.name = 'key'; out.to_csv(OUTF)
    print(f'wrote {len(V)} values to {OUTF}')
    return V


def check_against_extensions(V):
    """Compare with the files written by analysis/extensions.py (read only for this comparison)."""
    bad = []; n_checked = [0]

    def chk(key, other, tol=1e-6):
        n_checked[0] += 1
        if key not in V:
            bad.append(f'{key}: missing in independent check'); return
        a = V[key]
        try:
            ok = abs(float(a) - float(other)) <= tol * max(1.0, abs(float(other)))
        except (TypeError, ValueError):
            ok = str(a) == str(other)
        if not ok:
            bad.append(f'{key}: independent {a} vs extensions.py {other}')

    def rd(f):
        p = os.path.join(EXT, f); return pd.read_csv(p) if os.path.exists(p) else None
    c = rd('E1R_C_vs_EM_counts.csv')
    if c is not None:
        for r in c.itertuples():
            chk(f'E1R.CvsEM.{r.move}.k', r.k); chk(f'E1R.CvsEM.{r.move}.wins', r.wins); chk(f'E1R.CvsEM.{r.move}.ties', r.ties); chk(f'E1R.CvsEM.{r.move}.losses', r.losses)
    c = rd('E1R_C_vs_EM_gap_ratio_summary.csv')
    if c is not None:
        for r in c.itertuples():
            chk(f'E1R.CvsEM.{r.move}.median_gap_ratio', r.ratio_median)
    c = rd('E16_T_vs_C_counts.csv')
    if c is not None:
        for r in c.itertuples():
            chk(f'E16.T_vs_C.{r.move}.k', r.k); chk(f'E16.T_vs_C.{r.move}.T_better', r.ties_variant_better)
            chk(f'E16.T_vs_C.{r.move}.ties', r.tie); chk(f'E16.T_vs_C.{r.move}.C_better', r.strict_better)
            chk(f'E16.T_vs_C.{r.move}.median_rel_diff_pct', r.median_rel_diff_pct)
    c = rd('E15_pairs_counts.csv')
    if c is not None:
        for r in c.itertuples():
            base = f'E15.{r.move}.{r.a}_vs_{r.b}'
            chk(f'{base}.k', r.k); chk(f'{base}.a_better', r.a_better); chk(f'{base}.ties', r.ties); chk(f'{base}.b_better', r.b_better)
    c = rd('E15_summary.csv')
    if c is not None:
        name = {'E15_fcm_index': 'index', 'E15_fcm_relabel': 'relabel', 'E15_fcm_shuffle': 'shuffle', 'E15_fcm_centroid': 'centroid',
                'E15_km_index': 'km_index', 'E1R_euc': 'random'}
        for r in c.itertuples():
            if r.var in C4 and r.exp in name:
                chk(f'E15.{r.var}.{name[r.exp]}.k', r.k); chk(f'E15.{r.var}.{name[r.exp]}.final_gap_median', r.final_gap)
                chk(f'E15.{r.var}.{name[r.exp]}.init_gap_median', r.init_gap)
    c = rd('E16_fcm_vs_random_counts.csv')
    if c is not None:
        for r in c.itertuples():
            chk(f'E16.fcm_vs_random.{r.move}.k', r.k); chk(f'E16.fcm_vs_random.{r.move}.fcm_better', r.fcm_better)
            chk(f'E16.fcm_vs_random.{r.move}.ties', r.ties); chk(f'E16.fcm_vs_random.{r.move}.random_better', r.random_better)
    c = rd('E16_gap_summary_by_move.csv')
    if c is not None:
        for r in c[c.reference == 'best_found_in_study'].itertuples():
            chk(f'E16.gap_best_found.{r.var}.median', r.median, 1e-4); chk(f'E16.gap_best_found.{r.var}.min', r.min, 1e-4)
            chk(f'E16.gap_best_found.{r.var}.max', r.max, 1e-4)
    c = rd('E16_vs_E1R_winners.csv')
    if c is not None:
        chk('E16.winner_same_as_euc', int(c.same.sum()))
        for v in C4:
            chk(f'E16.winner_count.{v}', int((c.winner_man == v).sum()))
    c = rd('landscape_old_vs_new.csv')
    if c is not None:
        for r in c.itertuples():
            for col in ['pair_overlap', 'overlap_best', 'fdc']:
                chk(f'land.{r.sample}.{r.dist}.{r.move}.{col}.old_median', getattr(r, f'{col}_old_median'))
                chk(f'land.{r.sample}.{r.dist}.{r.move}.{col}.new_median', getattr(r, f'{col}_new_median'))
            for col in ['lo_mean', 'pair_overlap', 'overlap_best', 'fdc']:
                chk(f'land.{r.sample}.{r.dist}.{r.move}.{col}.rho_inst', getattr(r, f'{col}_rho_inst'))
            chk(f'land.{r.sample}.{r.dist}.{r.move}.lo_mean_rel_diff_median_pct', r.lo_mean_rel_diff_median_pct)
    c = rd('landscape_residuals_old_vs_new.csv')
    if c is not None:
        for (tag, dist, which), g in c.groupby(['sample', 'dist', 'which']):
            chk(f'land.{tag}.{dist}.{which}.slope', g.slope.iloc[0])
            chk(f'land.{tag}.{dist}.{which}.top4', ','.join(g.sort_values('residual', ascending=False).inst.head(4)))
    c = rd('correlation_length_vs_theory.csv')
    if c is not None:
        for (dist, move), g in c.groupby(['dist', 'move']):
            chk(f'corrlen.{dist}.{move}.ratio_median', g.ratio_measured_over_theory.median())
            chk(f'corrlen.{dist}.{move}.ratio_min', g.ratio_measured_over_theory.min())
            chk(f'corrlen.{dist}.{move}.ratio_max', g.ratio_measured_over_theory.max())
    print(f'compared with extensions.py outputs: {n_checked[0]} checks, {len(bad)} mismatch(es)')
    for b in bad:
        print('  MISMATCH', b)
    return bad


if __name__ == '__main__':
    vals = main()
    sys.exit(1 if check_against_extensions(vals) else 0)
