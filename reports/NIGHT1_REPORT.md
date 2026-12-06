# Night 1 report: extension experiments (30 Nov 2026, 01:20–07:15)

All numbers come from `analysis/extensions.py` run on the raw `*_runs.csv` files. Every comparison is paired by seed (runs r = 1..30 share the seed 1 + r), Wilcoxon signed-rank per instance, Holm-corrected over instances, alpha = 0.05.

## What was built
- `src/q2ga.cpp`: q1ga plus `--dist float|euc|man` and ATSP (`.atsp`, explicit matrix), asymmetric gains for 2-opt/reversion, EM check of every reversed arc on ATSP, or-opt (segment of 2–3 cities moved without reversal), tie-accepting variants (`T_`), and the supervisor's clustering start (`--init fcm|km|kmd`, `--within index|relabel|shuffle`, `--clorder label|centroid`, unique population). `--dist float` reproduces q1ga/E1 run for run (checked on Linux and Windows).
- `tests/test_q2ga.cpp`: gain of every move equals the true tour-length change (float, euc, man, 3 ATSP instances; error 0 for integer distances), ATSP essential-arc checks, symmetric matrix through the ATSP path gives identical runs. All pass.
- `src/landscape.cpp` + `scripts/run_landscape.py`: random-walk correlation length; 50 (n <= 500) or 20 local optima per instance and move, with pairwise edge overlap, overlap with the best optimum, and FDC.
- `scripts/run_q2.py`: resumable runner (VS Code task "2 run extension experiments"). `inputs/atsp/`: 19 TSPLIB ATSP instances.

## What finished
| Experiment | Status |
|:--|:--|
| E17 ATSP, random start, 5 controlled + 5 EM moves | complete (19 instances) |
| E17 ATSP, k-medoids start, 5 controlled moves | complete |
| E1R Euclidean integer distances, 5 controlled moves | complete (30) |
| E15 FCM start (index order and relabelled), C_2opt and C_ins | complete (30) |
| E16 Manhattan, random start, 4 controlled moves | 14 of 30 instances (the largest), plus a few partial |
| Landscape: euc, man, ATSP | complete (79 instance-distance pairs x 4 moves) |
| Not started | E1R EM moves, E15 swap/or-opt/shuffle/centroid/k-means, E16 tie variants and FCM start |

## Findings
1. **Integer distances change nothing (gate passed).** E1R gives the same winning move as E1 on 30/30 instances (2-opt and reversion counted together).
2. **Or-opt test (H2).** Symmetric: or-opt vs 2-opt splits 13/17 (2-opt better on small instances, or-opt better from about 200 to 440 cities and on pr226/p654). ATSP: or-opt beats 2-opt on 17/19, tie 1, loses 1. Insertion also beats 2-opt on 16/19 ATSP instances. So the 2-opt advantage depends on free reversal.
3. **Effective asymmetry, not raw asymmetry, predicts or-opt's advantage.** Spearman rho with raw asymmetry 0.00; with effective asymmetry 0.54 (p = 0.016); with n 0.72. Controlling for n the partial rho is 0.36 (18 instances), so treat it as suggestive. p43 is the clean case: raw asymmetry 0.86 but effective 0.002 (almost all of it cancels around any tour), and there 2-opt ≈ or-opt.
4. **Landscape.** Correlation length / n: 2-opt 0.48, insertion 0.33, or-opt 0.33, swap 0.25 on Euclidean (swap and 2-opt sit close to the known theoretical values n/4 and n/2; check the insertion value against the literature before citing it); Manhattan identical. On ATSP 2-opt collapses to 0.16 while insertion/or-opt stay at 0.31; pairwise overlap of 2-opt local optima drops from 0.59 to 0.10.
5. **The three RQ2 exceptions are explained.** The ratio (mean swap local optimum) / (mean 2-opt local optimum) grows like n^0.36. The instances with the largest positive residuals from that trend are exactly p654 (+1.04), fl1400 (+1.04), pr226 (+0.61), then pr152 (+0.49, already a 2-opt instance). On these, swap's local optima are far worse than size alone predicts, so depth beats speed. The same order holds under Manhattan.
6. **Controlled vs EM on ATSP does not repeat RQ1 (H1 fails here).** Controlled is not dominant: swap 5–5 (9 ties), insertion 6–4, or-opt 9–0, 2-opt 1–9, reversion 2–13 (EM better). The losses are the reversal moves, whose landscape is rugged on ATSP. This is a limitation to report, and it fits finding 4.
7. **Supervisor's FCM start (H3).** Median final gap: FCM index order 19.8 % (2-opt) / 23.2 % (insertion); FCM relabelled 105.9 % / 51.2 %; random start 337 % / 263 %. Index beats relabelled on 22/30. The 8 ties are instances where index-order and relabelled starts are equally good (starting gap eil51 63 % vs 64 %, kroA100 139 % vs 140 %), i.e. where the file order gives no head start; relabelled still beats random on 27/30 and 30/30. So both the clustering and the file order help; part of the published gain is file order.
8. **Manhattan (partial).** On the 14 finished instances the winning move is the same as under Euclidean distance on 14/14.

## Caveats
- LKH-3 could not be built here (blocked by the permission system), so Manhattan gaps are to the best tour found in this study, not to an optimum.
- E1R EM variants were not run tonight, so RQ1 under integer Euclidean distances is not re-tested yet.
- The laptop was overloaded early in the night; per-run times are not comparable across experiments.

## Next
Restart VS Code task "2 run extension experiments (resumable)"; it skips finished jobs and continues with E16, the remaining E15 controls and the E1R EM variants. Then run `python analysis/extensions.py` (needs numpy, pandas, scipy).
