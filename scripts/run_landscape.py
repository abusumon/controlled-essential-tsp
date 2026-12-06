"""Landscape measures (src/landscape.cpp) for every instance and distance type.

Resumable: an (instance, distance) pair already in the CSV is skipped. ATSP first, then
Euclidean and Manhattan by increasing size.

Defaults reproduce the original run (results/landscape/landscape.csv: random walk plus 50 descents
for n <= 500 and 20 for n > 500). Options (added 2026-12-05):
  --descents N        descents (local-optimum samples) per instance and move for n <= 500 (default 50)
  --descents-large M  descents for n > 500 (default 20)
  --out PATH          output CSV (default results/landscape/landscape.csv)
  --no-walk           skip the random walk (correlation length is written as NaN)
  --workers K         run K (instance, distance) pairs in parallel (default 1, max 6). Each pair writes to
                      its own part file in .tmp/landscape_parts/; only the main process appends finished
                      pairs to --out, so rows are never interleaved. Results do not depend on K
                      (landscape.cpp reseeds the generator for every move).
  --cost-from CSV     earlier output with desc_sec, used only to start the longest pairs first
"""
import argparse
import concurrent.futures as cf
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, 'landscape.exe' if os.name == 'nt' else 'landscape')
OUT = os.path.join(ROOT, 'results', 'landscape', 'landscape.csv')


def size_tsp(p):
    return sum(1 for line in open(p) if len(line.split()) == 3 and line.split()[0].isdigit())


def done(inst, dist, out):
    if not os.path.exists(out):
        return False
    return any(line.startswith(f'{inst},{dist},') and ',oropt,' in line for line in open(out))


def run_one(job, no_walk, parts):
    base, inst, dist, s = job
    part = os.path.join(parts, f'{inst}_{dist}.csv')
    if os.path.exists(part):
        os.remove(part)  # stale part from an interrupted run (scratch file under .tmp)
    t0 = time.time()
    r = subprocess.run([EXE, base, dist, str(s), part] + (['--no-walk'] if no_walk else []),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return job, part, r.returncode, r.stdout, time.time() - t0


def est_cost(cost_csv):
    c = {}
    if cost_csv and os.path.exists(cost_csv):
        for line in list(open(cost_csv))[1:]:
            f = line.strip().split(',')
            c[(f[0], f[1])] = c.get((f[0], f[1]), 0.0) + float(f[15]) / max(1, int(f[7]))
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--descents', type=int, default=50)
    ap.add_argument('--descents-large', type=int, default=20)
    ap.add_argument('--out', default=OUT)
    ap.add_argument('--no-walk', action='store_true')
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--cost-from', default=None)
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    jobs = []
    adir = os.path.join(ROOT, 'inputs', 'atsp')
    for f in sorted(os.listdir(adir)):
        if f.endswith('.atsp'):
            jobs.append((os.path.join(adir, f[:-5]), f[:-5], 'explicit', a.descents))  # all ATSP instances have n <= 443
    tdir = os.path.join(ROOT, 'inputs')
    tsps = sorted((size_tsp(os.path.join(tdir, f)), f[:-4]) for f in os.listdir(tdir) if f.endswith('.tsp'))
    for dist in ['euc', 'man']:
        for n, i in tsps:
            jobs.append((os.path.join(tdir, i), i, dist, a.descents if n <= 500 else a.descents_large))
    if a.workers <= 1:
        for base, inst, dist, s in jobs:
            if done(inst, dist, out):
                continue
            t0 = time.time()
            print(inst, dist, s, flush=True)
            subprocess.run([EXE, base, dist, str(s), out] + (['--no-walk'] if a.no_walk else []), stdout=sys.stdout)
            print(f'  {inst} {dist} {time.time() - t0:.1f}s', flush=True)
        print('ALLDONE')
        return
    k = min(a.workers, 6)
    parts = os.path.join(ROOT, '.tmp', 'landscape_parts')
    os.makedirs(parts, exist_ok=True)
    todo = [j for j in jobs if not done(j[1], j[2], out)]
    cost = est_cost(a.cost_from)
    todo.sort(key=lambda j: -cost.get((j[1], j[2]), 0.0) * j[3])  # longest first
    print(f'{len(todo)} pairs to run, {len(jobs) - len(todo)} already in {out}, {k} workers', flush=True)
    fails, t_start = 0, time.time()
    with cf.ThreadPoolExecutor(max_workers=k) as ex:
        futs = [ex.submit(run_one, j, a.no_walk, parts) for j in todo]
        for nd, fu in enumerate(cf.as_completed(futs), 1):
            (base, inst, dist, s), part, rc, log, sec = fu.result()
            rows = [l for l in open(part)][1:] if os.path.exists(part) else []
            ok = rc == 0 and sum(',oropt,' in l for l in rows) == 1 and len(rows) == 4
            if ok:
                header = not os.path.exists(out)
                with open(out, 'a') as fo:
                    if header:
                        fo.write(open(part).readline())
                    fo.writelines(rows)
                os.remove(part)
            else:
                fails += 1
                print(log, flush=True)
            print(f'[{nd}/{len(todo)}] {inst} {dist} S={s} rc={rc} rows={len(rows)} {sec:.1f}s '
                  f'(elapsed {(time.time() - t_start) / 60:.1f} min){"" if ok else " FAILED"}', flush=True)
    print('ALLDONE' if fails == 0 else f'FINISHED WITH {fails} FAILURES')


if __name__ == '__main__':
    main()
