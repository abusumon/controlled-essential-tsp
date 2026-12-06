"""Run the extension experiments (E1R, E15, E16, E17) with q2ga, in priority order.

One job = one experiment x instance x variant (30 runs). Finished jobs are skipped,
so the script can be stopped and restarted at any time.
"""
import argparse
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, 'q2gab.exe' if os.name == 'nt' else 'q2ga')
TSP = os.path.join(ROOT, 'inputs')
ATSP = os.path.join(ROOT, 'inputs', 'atsp')
LOG = os.path.join(ROOT, 'logs', 'run_q2_progress.txt')

C4 = ['C_swap', 'C_ins', 'C_2opt', 'C_oropt']
C5 = C4 + ['C_rev']
EM5 = ['EM_swap', 'EM_ins', 'EM_2opt', 'EM_rev', 'EM_oropt']


def tsp_names():
    return sorted(f[:-4] for f in os.listdir(TSP) if f.endswith('.tsp'))


def atsp_names():
    return sorted(f[:-5] for f in os.listdir(ATSP) if f.endswith('.atsp'))


def size(folder, inst):
    p = os.path.join(folder, inst + '.tsp')
    if os.path.exists(p):
        return sum(1 for line in open(p) if len(line.split()) == 3 and line.split()[0].isdigit())
    for line in open(os.path.join(folder, inst + '.atsp')):
        if line.startswith('DIMENSION'):
            return int(line.split(':')[1])
    return 0


def jobs():
    J = []

    def add(exp, prio, inst, folder, variants, args):
        for v in variants:
            J.append(dict(exp=exp, prio=prio, inst=inst, folder=folder, var=v, args=args))

    # prio 0 = finished (night 1 and session 2; kept so the runner re-runs them first if a file is ever missing)
    for i in atsp_names():
        add('E17_atsp_random', 0, i, ATSP, C5 + EM5, [])
        add('E17_atsp_kmd', 0, i, ATSP, C5, ['--init', 'kmd', '--kspec', '10', '--within', 'index'])
    for i in tsp_names():
        add('E1R_euc', 0, i, TSP, C5, ['--dist', 'euc'])
        add('E15_fcm_index', 0, i, TSP, ['C_2opt', 'C_ins'], ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'index'])
        add('E15_fcm_relabel', 0, i, TSP, ['C_2opt', 'C_ins'], ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'relabel'])
        add('E16_man_random', 0, i, TSP, C4, ['--dist', 'man'])
        add('E15_fcm_index', 4, i, TSP, ['C_swap', 'C_oropt'], ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'index'])
        add('E15_fcm_relabel', 4, i, TSP, ['C_swap', 'C_oropt'], ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'relabel'])
        add('E15_fcm_shuffle', 3, i, TSP, C4, ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'shuffle'])
        add('E16_man_random', 2, i, TSP, ['T_2opt', 'T_ins'], ['--dist', 'man'])
        add('E16_man_fcm_index', 4, i, TSP, C4, ['--dist', 'man', '--init', 'fcm', '--kspec', '10', '--within', 'index'])
        add('E1R_euc', 1, i, TSP, EM5, ['--dist', 'euc'])
        # dropped 2026-11-30; re-enabled 2026-12-05 at prio 5 on request (definitions unchanged)
        add('E15_fcm_centroid', 5, i, TSP, C4, ['--dist', 'euc', '--init', 'fcm', '--kspec', '10', '--within', 'index', '--clorder', 'centroid'])
        add('E15_km_index', 5, i, TSP, C4, ['--dist', 'euc', '--init', 'km', '--kspec', '10', '--within', 'index'])
    for j in J:
        j['n'] = size(j['folder'], j['inst'])
        j['out'] = os.path.join(ROOT, 'data', j['exp'], j['inst'])
        j['done'] = os.path.exists(os.path.join(j['out'], f"{j['inst']}_{j['var']}_runs.csv"))
    J.sort(key=lambda j: (j['prio'], -j['n']))
    return J


def run(j, n_runs):
    os.makedirs(j['out'], exist_ok=True)
    cmd = [EXE, '--dir', j['folder'], '--out', j['out'], '--inst', j['inst'], '--runs', str(n_runs),
           '--variants', j['var']] + j['args']
    t0 = time.time()
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    return j, r.returncode, r.stderr, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--runs', type=int, default=30)
    ap.add_argument('--maxprio', type=int, default=99)
    ap.add_argument('--hours', type=float, default=0, help='stop starting new jobs after this many hours')
    ap.add_argument('--until', default='', help='stop starting new jobs after this local time, HH:MM (next occurrence)')
    a = ap.parse_args()
    J = [j for j in jobs() if not j['done'] and j['prio'] <= a.maxprio]
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    start = time.time()
    if a.until:
        hh, mm = map(int, a.until.split(':'))
        lt = time.localtime()
        target = time.mktime((lt.tm_year, lt.tm_mon, lt.tm_mday, hh, mm, 0, 0, 0, -1))
        if target <= start:
            target += 86400
        a.hours = (target - start) / 3600
    log = open(LOG, 'a', buffering=1)
    log.write(f"START {time.strftime('%Y-%m-%d %H:%M:%S')} jobs={len(J)} workers={a.workers}\n")
    done = 0
    with ThreadPoolExecutor(a.workers) as ex:
        pending = list(J)
        futs = {}

        def submit_next():
            while pending:
                if (a.hours and time.time() - start > a.hours * 3600) or os.path.exists(os.path.join(ROOT, 'logs', 'STOP')):
                    pending.clear()
                    return
                j = pending.pop(0)
                futs[ex.submit(run, j, a.runs)] = j
                return

        for _ in range(a.workers):
            submit_next()
        while futs:
            for f in as_completed(list(futs)):
                futs.pop(f)
                j, rc, err, sec = f.result()
                done += 1
                log.write(f"{time.strftime('%H:%M:%S')} {done}/{len(J)} {j['exp']} {j['inst']} {j['var']} rc={rc} {sec:.0f}s {err.strip()[:200]}\n")
                submit_next()
                break
    log.write(f"END {time.strftime('%Y-%m-%d %H:%M:%S')}\n")


if __name__ == '__main__':
    main()
