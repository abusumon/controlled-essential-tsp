"""Check that q2ga --dist float reproduces q1ga run for run (Best and ConvGen)."""
import csv, glob, os, sys
a, b = sys.argv[1], sys.argv[2]
bad = 0; n = 0
for f in sorted(glob.glob(os.path.join(a, '*_runs.csv'))):
    g = os.path.join(b, os.path.basename(f)); n += 1
    ra = [(r['Run'], r['Best'], r['ConvGen']) for r in csv.DictReader(open(f))]
    rb = [(r['Run'], r['Best'], r['ConvGen']) for r in csv.DictReader(open(g))]
    if ra != rb: bad += 1; print('DIFF', os.path.basename(f))
print(f'regression: {n} files compared, {bad} differ ->', 'PASS' if n and not bad else 'FAIL')
