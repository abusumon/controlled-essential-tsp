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
7. **Supervisor's FCM start (H3).** Median final gap: FCM index order 19.8 % (2-opt) / 23.2 % (insertion); FCM relabelled 105.9 % / 51.2 %; random start 337 % / 263 %. Index beats relabelled on 22/30 (8 ties, on instances whose file order is already random, e.g. eil51, berlin52, kroA100); relabelled still beats random on 27/30 and 30/30. So both the clustering and the file order help; part of the published gain is file order.
8. **Manhattan (partial).** On the 14 finished instances the winning move is the same as under Euclidean distance on 14/14.

## Caveats
- LKH-3 could not be built here (blocked by the permission system), so Manhattan gaps are to the best tour found in this study, not to an optimum.
- E1R EM variants were not run tonight, so RQ1 under integer Euclidean distances is not re-tested yet.
- The laptop was overloaded early in the night; per-run times are not comparable across experiments.

## Next
Restart VS Code task "2 run extension experiments (resumable)"; it skips finished jobs and continues with E16, the remaining E15 controls and the E1R EM variants. Then run `python analysis/extensions.py` (needs numpy, pandas, scipy).

## Session 2 (30 Nov 2026, 14:45–17:12)

Runner: `run_q2.py --workers 6 --until 17:01`, new priority order (E16 controlled, then E1R EM, ...). 102 jobs, all rc=0. A first launch at 14:45 failed on every job with 0xC0000139 (DLL path, see Notes) and wrote no results. Numbers come from `analysis/extensions.py` (rerun at 17:15). The night-1 outputs are kept in `night1_snapshot/`. Every night-1 number above reproduces unchanged.

**Finished this session**
| Experiment | This session | Total now |
|:--|:--|:--|
| E16 Manhattan, random start, 4 controlled moves | 64 jobs | 120/120 (complete, 30 instances) |
| E1R Euclidean, 5 EM moves | 38 jobs | 7 instances complete (u1432, fl1400, nrw1379, rl1323, rl1304, d1291, pcb1173); vm1084 has EM_swap/ins/2opt only; the other 22 instances not finished |
| E15 swap/or-opt/shuffle/centroid/k-means, E16 tie variants and FCM start | 0 | not started |

**RQ1 under Euclidean integer distances (E1R, controlled vs EM)**, paired Wilcoxon, Holm over instances (`E1R_C_vs_EM_counts.csv`, `E1R_C_vs_EM_all_moves.csv`):
| Move | k | Controlled better / tie / EM better |
|:--|:--|:--|
| swap | 8 | 8 / 0 / 0 |
| insertion | 8 | 8 / 0 / 0 |
| 2-opt | 8 | 8 / 0 / 0 |
| reversion | 7 | 7 / 0 / 0 |
| or-opt | 7 | 7 / 0 / 0 |

Controlled is better in all 30 paired runs of every one of the 38 comparisons, so every p sits at the exact-test floor (raw 1.9e-9; largest Holm-adjusted 1.5e-8). The EM median gaps are about 1.6–3.2 times the controlled ones (e.g. u1432 swap 473 % vs 1511 %). So on the 8 largest instances RQ1 holds under TSPLIB-rounded distances for every move, including 2-opt and reversion, which lost to EM on ATSP. This covers n >= 1084 only; small and medium instances are not finished.

**Manhattan vs Euclidean winners (E16 complete, same four moves)**: the median-gap winner is the same on 29/30. Manhattan: swap 13, or-opt 9, 2-opt 8. Euclidean: swap 14, or-opt 8, 2-opt 8. The one difference is d493: or-opt wins under Manhattan, swap under Euclidean. Or-opt vs swap on d493 is a tie under both distances (p = 0.20 and 0.75), so the two winners are not significantly different.

**Changes from night 1**
- Manhattan agreement is 29/30 with all instances, not 14/14. The exception (d493) is a tie, see above.
- Partial Spearman of or-opt's ATSP advantage with effective asymmetry, controlling for n (rank residuals, now in the code): rho = 0.39, p = 0.11, k = 19. Night 1's 0.36 matches leaving out br17 (k = 18, rho = 0.355, p = 0.16), where both median gaps are 0 (2-opt reaches the optimum in 30/30 runs, or-opt in 26/30). Same conclusion either way: suggestive, not significant.
- E16 reference tours improved on berlin52 (9770 to 9710) and kroA100 (27686 to 27580). Neither was run under Manhattan last night; their reference came only from the landscape samples. No other night-1 table changed (checked against `night1_snapshot/`). Note: `summary.txt` now has two lines per move for E1R controlled vs EM, the existing value-count line and the new wins/ties/losses line.

**New figures** (`analysis/figures_extensions.py`): `figures/fig_landscape_corrlen.png`, `figures/fig_exceptions_residual.png` (slope 0.36; residuals p654 +1.04, fl1400 +1.04, pr226 +0.61, pr152 +0.49), `figures/fig_atsp_oropt_vs_asym.png`.

**Notes**
- Running q2gab.exe from Git Bash fails with 0xC0000139 unless `C:\msys64\ucrt64\bin` comes before Git's `/mingw64/bin` on PATH (older libstdc++). PowerShell / the VS Code task are not affected.
- numpy/pandas/scipy/matplotlib are now installed in MSYS2 Python via pacman. In this shell `python` points to another virtualenv; use `C:\msys64\ucrt64\bin\python.exe`.

**Left to run** (772 jobs): E1R EM on the remaining 22 instances plus vm1084 rev/or-opt (112). E1R EM is about 2.3x slower than controlled (u1432 rev 1465 s vs 630 s), but the remaining instances are all smaller. Then E15 swap/or-opt/shuffle (240), E16 tie variants and FCM start (180), E15 centroid and k-means (240).

## Session 3 (30 Nov 2026, 18:15–22:20)

Runner: `run_q2.py --workers 6 --until 22:15`, new priorities (1 E1R EM, 2 E16 tie variants, 3 E15 shuffled, 4 E15 swap/or-opt, 5 E16 FCM). E15_fcm_centroid and E15_km_index are commented out in `run_q2.py` ("dropped 2026-11-30"). 310 jobs, all rc=0. Numbers come from `analysis/extensions.py` (rerun at 22:21). The session-2 outputs are kept in `session2_snapshot/`. New CSVs from `session3_extras()` in `extensions.py` (existing outputs unchanged): `E1R_vs_E1_winners`, `E1R_C_vs_EM_gap_ratio(_summary)`, `C_vs_EM_counts_E1R_E17`, `E16_vs_E1R_winners`, `E16_T_vs_C_counts`, `E15_pairs_counts`, `landscape_lo_ratio_residuals`, `E17_asymmetry_correlations`, `E17_oropt_advantage`, `move_pairs_counts`, `gap_medians_by_variant`.

**Finished this session**
| Experiment | This session | Total now |
|:--|:--|:--|
| E1R Euclidean, 5 EM moves | 112 jobs | 150/150 (complete) |
| E16 Manhattan, T_2opt and T_ins | 60 | 60/60 (complete) |
| E15 FCM shuffled in clusters, 4 moves | 120 | 120/120 (complete) |
| E15 FCM index order, C_swap/C_oropt | 10 | 5 of 30 instances (fl1400, nrw1379, rl1304, rl1323, u1432) |
| E15 FCM relabelled, C_swap/C_oropt | 8 | 4 of 30 instances (fl1400, nrw1379, rl1323, u1432) |
| E16 Manhattan FCM index start | 0 | not started |

**RQ1 under rounded Euclidean distances, all 30 instances** (`E1R_C_vs_EM_counts.csv`): controlled 138 wins, 12 ties, 0 losses over 150 comparisons. Per move (wins / ties / losses): swap 24/6/0, insertion 27/3/0, 2-opt 30/0/0, reversion 29/1/0, or-opt 28/2/0. All 12 ties are on instances with n <= 150 (berlin52, bier127, ch150, eil51, kroA100, st70). The median ratio of the EM gap to the controlled gap is 1.88 (or-opt) to 2.11 (swap) per move (`E1R_C_vs_EM_gap_ratio_summary.csv`).

**Accepting ties on Manhattan** (`E16_T_vs_C_counts.csv`): no effect. T_2opt vs C_2opt is 1 better / 29 ties / 0 worse, and T_ins vs C_ins is the same; the one win is st70 for both. The median relative difference of the per-instance medians is +0.2 % for both moves (tie variant slightly longer, not significant).

**Shuffled-in-cluster control** (`E15_pairs_counts.csv`, `E15_summary.csv`): shuffled behaves like relabelled. They tie on 30/30 for 2-opt; for insertion they tie on 28 and relabelled is better on 2. Index order beats shuffled 23/7/0 (2-opt) and 24/6/0 (insertion). Shuffled beats random permutations: swap 30/0/0, insertion 29/1/0, 2-opt 27/3/0, or-opt 28/2/0. Median gaps for shuffled: start 383.0 %; final swap 80.6 %, insertion 53.1 %, 2-opt 102.7 %, or-opt 51.4 %. So the extra gain of index order comes from the file order, not from keeping some fixed order inside each cluster.

**Changes from or additions to earlier sessions**
- Night 1, finding 2 ("or-opt better from about 200 to 440 cities and on pr226/p654") understates the range. Or-opt beats 2-opt on all 13 instances from 195 to 783 cities, and 2-opt wins all 7 up to 152 cities and all 10 from 1002 cities, with no ties (`E1R_C_oropt_vs_C_2opt.csv`). Or-opt vs insertion: 18 better / 10 ties / 2 worse (`move_pairs_counts.csv`).
- Session 2's RQ1 result (38/0/0 on the 8 largest instances) holds. The full set adds 12 ties, all on small instances (n <= 150). E1 also had ties only on small instances, but only for swap and insertion; E1R also has ties for reversion (eil51) and or-opt (berlin52, eil51).
- Night 1, finding 7, explained the 8 index-vs-relabelled ties by "file order already random". That is not checked by any CSV. What the CSVs show is that the ties are on instances with n <= 200 (2-opt) or n <= 318 (insertion).
- E16 reference tours improved on eil51 (550 to 542) and st70 (862 to 856) through the tie-variant runs. The Manhattan winners are unchanged: 29/30 agree with Euclidean, and d493 is still the tie.
- On ATSP, or-opt alone has the lowest median gap among the controlled moves on 14 of 19 instances and shares it on br17 (`gap_medians_by_variant.csv`).

**Manuscript drafts** (`manuscript/sections/`): `ext_methods.tex`, `ext_results.tex`, `ext_tables.tex` (generated by `analysis/tables_extensions.py`), `ext_references.tex`, `ext_discussion_notes.md`. They compile under XeLaTeX in a minimal wrapper; the full main.tex cannot be built here (MiKTeX lacks geometry, booktabs, titlesec and others). Two `\todo{}` items remain: E15 swap/or-opt from the index-order and relabelled starts, and the Manhattan FCM start.

**Left in the queue** (222 jobs): E15 index/relabelled C_swap and C_oropt on the remaining instances (102), then E16_man_fcm_index (120).

## Session 4 (5 Dec 2026, 02:00–09:00)

The prompt for this session asked for a "Session 3" section and a snapshot in `session2_snapshot/`. Both already existed (from 30 Nov), so this section is "Session 4" and the snapshot went to the new folder `session3_snapshot/` (nothing was overwritten). All numbers below come from `results/extensions/verify_session4_values.csv`, written by the independent check `analysis/verify_session4.py`. That script recomputes everything from the raw `*_runs.csv`, landscape CSVs and input files, without using `extensions.py`. It agrees with every `extensions.py` output it can be compared with: 464 checks, 0 mismatches.

**Build and checks.** q2gab.exe, landscape.exe and test_q2ga.exe were rebuilt (MSYS2 UCRT64 g++ 16.2); `test_q2ga.exe` prints ALL TESTS PASSED. Regression: `q2gab --dist float` reproduces q1ga run for run (16 files, 3 runs each) and also reproduces the stored E1 results run for run (eil51 and st70, all 8 variants, 30 runs, Best and ConvGen identical).

**What ran**
| Experiment | Jobs this session | Status |
|:--|:--|:--|
| E15 FCM index order, C_swap/C_oropt | 50 | complete (30/30 instances, all 4 moves) |
| E15 FCM relabelled, C_swap/C_oropt | 52 | complete (30/30, all 4 moves) |
| E16 Manhattan, FCM index-order start, 4 moves | 120 | complete (30/30) |
| E15 FCM, clusters in nearest-centroid order (`E15_fcm_centroid`), 4 moves | 120 | complete (30/30) |
| E15 k-means start, index order (`E15_km_index`), 4 moves | 120 | complete (30/30) |

The runner was `run_q2.py --workers 5 --until 09:30`, from 02:09 to 08:48. It ran 462 jobs, all rc=0. **No jobs remain in `run_q2.py`.** E1R EM, the E16 tie variants and E15 shuffled were already complete before this session (priorities 1–3). `E15_fcm_centroid` and `E15_km_index` had been commented out ("dropped 2026-11-30"). They were re-enabled at priority 5 as this session's prompt asked, with their definitions unchanged.

**Results**
- **RQ1 under rounded Euclidean distances (E1R, all 30 instances; no new runs this session).** Controlled vs EM, wins / ties / losses: swap 24/6/0, insertion 27/3/0, 2-opt 30/0/0, reversion 29/1/0, or-opt 28/2/0, in total 138/12/0 over 150 comparisons. RQ1 holds on all 30 instances: there is no loss for any move. The ties are on instances with n <= 150 (swap), <= 70 (insertion), 51 (reversion) and <= 52 (or-opt). The median ratio of the EM gap to the controlled gap is 2.11 (swap), 1.98 (insertion), 2.04 (2-opt), 2.05 (reversion) and 1.88 (or-opt).
- **Accepting ties.** On Manhattan (E16), T_2opt vs C_2opt is 1 better / 29 ties / 0 worse, and T_ins vs C_ins is also 1/29/0. The median relative difference of the per-instance medians is +0.22 % (2-opt) and +0.15 % (insertion), i.e. the tie variant is slightly longer and the difference is not significant. On Euclidean there are no tie-variant jobs: none are defined in `run_q2.py`, so this was not run.
- **E15, FCM start (n_c = 10), all four moves, 30 instances**, paired Wilcoxon and Holm. Each cell is "first better / ties / second better".

  | Comparison | swap | insertion | 2-opt | or-opt |
  |:--|:--|:--|:--|:--|
  | index vs relabelled | 20/8/2 | 22/8/0 | 22/8/0 | 21/9/0 |
  | index vs shuffled | 23/7/0 | 24/6/0 | 23/7/0 | 24/6/0 |
  | relabelled vs shuffled | 2/28/0 | 2/28/0 | 0/30/0 | 2/28/0 |
  | index vs random | 30/0/0 | 30/0/0 | 28/2/0 | 28/2/0 |
  | shuffled vs random | 30/0/0 | 29/1/0 | 27/3/0 | 28/2/0 |
  | index vs centroid order | 0/1/29 | 0/2/28 | 0/14/16 | 0/2/28 |
  | centroid order vs random | 30/0/0 | 30/0/0 | 28/1/1 | 30/0/0 |
  | FCM index vs k-means index | 7/21/2 | 3/26/1 | 0/26/4 | 4/25/1 |
  | k-means index vs random | 30/0/0 | 28/2/0 | 27/3/0 | 27/3/0 |

  Median final gap (%) over all instances and runs, swap / insertion / 2-opt / or-opt:
  - random: 273.3 / 262.8 / 337.3 / 239.1
  - FCM index: 46.4 / 23.2 / 19.8 / 25.6
  - relabelled: 76.9 / 51.2 / 105.9 / 49.9
  - shuffled: 80.6 / 53.1 / 102.7 / 51.4
  - centroid order: 37.1 / 18.8 / 16.8 / 21.6
  - k-means index: 49.3 / 25.2 / 19.0 / 27.6

  Median gap (%) of the best starting tour: random 1594.2, FCM index 97.1, relabelled 393.0, shuffled 383.0, centroid order 85.6, k-means index 101.4.

  Readings:
  - The file-order effect now holds for all four moves.
  - Relabelled and shuffled are interchangeable: 28 to 30 ties per move.
  - Visiting the clusters in nearest-centroid order instead of label order improves the published start further, on 16 (2-opt) to 29 (swap) instances.
  - With the same index order, k-means and FCM mostly tie (21 to 26 of 30 per move).
- **E16, FCM start vs random start on Manhattan.** FCM is better on 30/0/0 (swap), 30/0/0 (insertion), 28/2/0 (2-opt) and 28/2/0 (or-opt).
- **Manhattan gaps.** LKH-3 references are not available (see caveats), so gaps are to the best tour found in this study. The FCM runs improved that reference on 5 instances (a280, kroA100, pr152, pr439, u574), by a median of 1.7 % and at most 3.5 %, so all Manhattan gaps moved slightly since Session 3. Median and range over instances of the per-instance median gap: swap 251.5 % (33.9 to 1416.6), insertion 240.5 % (16.4 to 1867.3), 2-opt 314.8 % (6.2 to 1386.4), or-opt 209.3 % (14.8 to 1439.9). The winning move per instance is unchanged: the same as under Euclidean distances on 29/30 (Manhattan: swap 13, or-opt 9, 2-opt 8, insertion 0).
- **Landscape: replicate sample.** The local-optimum sample was rerun with the same counts as before (50 descents, or 20 for n > 500; `--no-walk`; a different random state). That is 79 instance-distance pairs × 4 moves = 316 rows and 12,200 descents, in 1.12 CPU-hours (median 0.089 s per descent).
  - **Reproducible.** Mean local-optimum length: instance-level Spearman rho 0.998 to 1.00, median relative difference within ±0.53 % per distance and move. Pairwise overlap: rho 0.97 to 1.00, medians within 0.012. Overlap with the best optimum: rho 0.84 to 0.99.
  - **Not reproducible: FDC.** rho is 0.08 to 0.53, and medians move by up to about 0.10, so the FDC values in earlier sessions should not be interpreted at this sample size.
  - **Swap/2-opt local-optimum ratio.** The slope against log n is 0.356 (old) vs 0.358 (new) on Euclidean and 0.424 vs 0.424 on Manhattan. The same four instances have the largest residuals in both samples:
    - Euclidean, old: p654 +1.04, fl1400 +1.04, pr226 +0.61, pr152 +0.49.
    - Euclidean, new: fl1400 +1.04, p654 +1.03, pr226 +0.60, pr152 +0.50. Only the near-tied first two swap places.
    - Manhattan, new: p654 +0.97, fl1400 +0.74, pr226 +0.58, pr152 +0.37, the same order as before.
- **Correlation length vs exact theory.** See `correlation_length_refs.md`. The measured correlation length divided by the exact value for symmetric TSPs has median 0.999 (swap) and 0.992 (2-opt) on Euclidean and 0.995 / 0.985 on Manhattan, and lies in 0.93–1.08 on every symmetric instance. The exact values are r(1) = 1 − 4/n for swap and 1 − 2(n−1)/(n(n−3)) for 2-opt, from Stadler 1995 Table 2 and Whitley et al. 2008. On ATSP, swap matches (median 1.007) but 2-opt does not (median 0.34, range 0.011 to 1.01). The ATSP 2-opt ratio falls with effective asymmetry (Spearman rho = −0.68, p = 0.0014) more clearly than with raw asymmetry (rho = −0.48, p = 0.039); p43 is at 0.995. The literature supports n/4 (swap) and n/2 (2-opt) as exact for every symmetric instance. The insertion value n/3 has only a rule-of-thumb source (Merz & Freisleben 2001, p. 314), and none was found for or-opt.

**Hypotheses.** The extension plan that defines H1–H4 is not in the repository. Earlier sections use H1 = controlled beats EM (RQ1), H2 = the or-opt test (2-opt's strength needs free reversal) and H3 = the supervisor's FCM start.
- **H1:** supported for symmetric instances with rounded distances (138/12/0, no loss on any of the 30 instances). Not supported on ATSP (Night 1; no new data).
- **H2:** no new GA runs. The landscape evidence above, where 2-opt's correlation length on ATSP collapses with effective asymmetry, is consistent with it. The GA-level asymmetry correlation remains suggestive only (partial rho = 0.39, p = 0.11; Session 3).
- **H3:** supported and now complete for all four moves.
  - The FCM start beats random on 27–30 of 30 instances per move under Euclidean distances and on 28–30 under Manhattan.
  - Part of the published gain is file order (index beats relabelled or shuffled on 20–24 instances per move).
  - Centroid ordering adds a further gain, and k-means works about as well as FCM.
- **H4:** not defined anywhere in the repository; not assessed.

**Caveats**
- **LKH-3 not used.** The download from the official page failed. DNS resolves `webhotel4.ruc.dk` (130.225.220.230), but every TCP connection to it and to `akira.ruc.dk`, on ports 80 and 443, timed out after 21–30 s, while other sites were reachable (example.com HTTP 200). No unofficial mirror was used. `tools/LKH-3/` exists but is empty. `extensions.py` now reads `results/references/man_lkh3.csv` (columns instance, best_length, ...) if it is ever created, and reports gaps against both references. Manhattan gaps therefore remain gaps to the best tour found in this study, and that reference moved this session.
- **Reduced landscape sample.** The 1000/200-descent sample was not run: the measured times give 12.7 CPU-hours on one core (about 2.1 h on 6 cores), above the 4-hour limit. Cheaper options from the same timings: 200/50 descents for all pairs 3.0 h; 1000/200 for ATSP only 1.0 h; ATSP plus the four exception instances 2.4 h.
- **Run times are not comparable** across experiments or sessions: 5 GA workers plus 1 landscape process ran in parallel this session.
- **Files on C:.** Some background-task logs and downloaded PDFs were written to C: during this session.
- **Manuscript drafts are stale.** `manuscript/sections/ext_*.tex` still carry the two `\todo{}` items for E15 swap/or-opt and the Manhattan FCM start; they were not updated in this session.

**Files added or changed in this session**
- **Changed:**
  - `scripts/run_q2.py`: priorities; E16_man_fcm_index moved to prio 4; centroid and k-means re-enabled at prio 5.
  - `src/landscape.cpp`: new `--no-walk` flag; default output verified byte-identical in every measure.
  - `scripts/run_landscape.py`: new options `--descents`, `--descents-large`, `--out`, `--no-walk`; defaults unchanged.
  - `analysis/extensions.py`: E15 pairs extended to the centroid and k-means starts; new `session4_extras()` with Manhattan references and LKH-3 hook, gap summary, and landscape old-vs-new comparison.
  - `analysis/figures_extensions.py`: two new figures; existing figures byte-identical.
  - This report.
- **Rewritten by the analysis run** (old versions in `session3_snapshot/`): `E15_pairs_counts.csv`, `E15_summary.csv`, `E16_median_gap_to_best_found.csv`, `E16_reference_best_found.csv`, `gap_medians_by_variant.csv`, `summary.txt`. The other 41 CSVs are unchanged.
- **Added:**
  - Analysis code: `analysis/verify_session4.py`.
  - Analysis outputs in `results/extensions/`: `correlation_length_refs.md`, `correlation_length_vs_theory.csv`, `verify_session4_values.csv`, `E16_fcm_vs_random_counts.csv`, `E16_gap_summary_by_move.csv`, `E16_median_gap_to_best_found_in_study.csv`, `E16_references.csv`, `landscape_old_vs_new.csv`, `landscape_residuals_old_vs_new.csv`.
  - Snapshot: `results/extensions/session3_snapshot/` (47 files).
  - Landscape replicate: `results/landscape_full/landscape_lo_50_20.csv`.
  - Figures: `figures/fig_corrlen_vs_theory.png` and `figures/fig_landscape_replicate.png`.
  - GA runs: 462 new `*_runs.csv` (plus FR/DIAG/SUMMARY) under `data/E15_fcm_index`, `data/E15_fcm_relabel`, `data/E15_fcm_centroid`, `data/E15_km_index` and `data/E16_man_fcm_index`.
  - Logs: `logs/run_q2_console_session4.txt`, `logs/run_landscape_full_50_20.txt`, `logs/extensions_session4.txt`, `logs/figures_session4.txt`.
  - Other: `tools/LKH-3/` (empty), and `.tmp/` (temp files, caches and regression scratch; safe to delete).

## Session 4 addendum (5 Dec 2026, 10:10–12:00): full local-optimum sample

**What ran**
- `scripts/run_landscape.py --descents 1000 --descents-large 200 --no-walk --workers 6` wrote `results/landscape_full/landscape_lo_1000_200.csv`.
- **Size:** 79 (instance, distance) pairs × 4 moves = 316 rows. All 79 pairs exited rc=0, with no duplicates or missing values.
- **Time:** 99 min wall-clock on 6 workers (9.9 worker-hours in total). This is below the 12.7 h single-core estimate, which assumed the descents run one after another on one core.
- **New option `--workers K`** (at most 6):
  - Each pair writes to its own part file in `.tmp/landscape_parts/`, and only the main process appends finished pairs to the output.
  - The longest pairs start first; the order comes from `--cost-from` (the 50/20 timings).
  - Results do not depend on K, because `landscape.cpp` reseeds the generator for every move.
  - **Check:** before the run, 32 pairs computed with `--workers 6` at 50/20 matched `landscape_lo_50_20.csv` exactly in every column except `desc_sec`.

**Results** (from `landscape_old_vs_new.csv` and `landscape_residuals_old_vs_new.csv`; original = `results/landscape/landscape.csv`, 50/20 descents)
- **Reproduces at 1000/200 descents:**
  - Mean local-optimum length: instance rank correlation (rho) with the original is 0.998–1.000, and medians change by at most 0.4 %.
  - Pairwise edge overlap: rho 0.971–0.998, and medians move by at most 0.006.
  - Overlap with the best optimum: rho 0.870–0.991.
- **Swap/2-opt residuals** (see the session 4 section above):
  - Euclidean slope 0.358 (original 0.356). The top four are fl1400 +1.03, p654 +1.03, pr226 +0.61 and pr152 +0.50.
  - Manhattan slope 0.424 (original 0.424). The top four are p654, fl1400, pr226 and pr152, the same order as before.
  - The four exception instances are therefore not an artefact of the small sample.
- **FDC:**
  - Original vs 1000/200: rho is 0.09–0.79 by distance and move.
  - The two new samples against each other (50/20 vs 1000/200): rho is −0.00 to 0.71.
  - Medians across instances shift by up to 0.05 (original vs 1000/200) and up to 0.11 (50/20 vs 1000/200).
  - **Conclusion:** instance-level FDC from 50 (or 20) descents is not reliable. Whether the 1000/200 values are stable cannot be checked without a second large sample with another seed. The FDC medians across instances (0.20–0.57 over all three samples) are similar in size.
- **Speed:** median time per descent in this run was 0.001 s (ATSP) and 0.09–0.36 s (Euclidean and Manhattan, by move). The maximum was 3.5 s (rl1323, Euclidean insertion).

**Checks after the run**
- Snapshot of `results/extensions/` before the analysis: `results/extensions/session4_snapshot/` (56 files).
- `analysis/extensions.py`, `analysis/figures_extensions.py` and `analysis/verify_session4.py` all exited 0.
- The independent verification ran 604 checks against the `extensions.py` outputs, with 0 mismatches (728 values recomputed).
- **Rewritten by the analysis** (old versions in `session4_snapshot/`): `landscape_old_vs_new.csv` and `landscape_residuals_old_vs_new.csv` (rows added for the new sample; the 50/20 rows are unchanged), `summary.txt` and `verify_session4_values.csv`. All other files in `results/extensions/` are byte-identical.
- All existing figures are byte-identical.

**Files added or changed**
- **Changed:**
  - `scripts/run_landscape.py`: new options `--workers` and `--cost-from`; the default single-process path is unchanged.
  - `analysis/figures_extensions.py`: one replicate figure per sample; `landscape_lo_50_20.csv` still gives `fig_landscape_replicate.png`.
  - This report (this section appended; earlier sections unchanged).
- **Added:**
  - `results/landscape_full/landscape_lo_1000_200.csv`
  - `figures/fig_landscape_replicate_1000_200.png`
  - `results/extensions/session4_snapshot/`
  - Logs: `logs/run_landscape_full_1000_200.txt`, `logs/extensions_land1000.txt`, `logs/figures_land1000.txt` and `logs/verify_land1000.txt`.
