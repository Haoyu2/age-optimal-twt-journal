# Data manifest for the journal tables

Every table row is generated from a CSV in this directory by the named
script; the CSVs were produced by the named sweep driver on the named
machine and scheduler revision. Superseded rows are listed explicitly.

| Table | Generator | Data | Produced by | Where / build | Notes |
|---|---|---|---|---|---|
| tab:lb (lower bounds) | (hand-entered from lb_family.py and scratch/twt-lb-family.cc) | -- | `lb_family.py`; `./ns3 run twt-lb-family` | Mac, debug | N <= 512 / m <= 512 rows cross-checked C++ vs Python; N = 4096, m = 2048 Python only |
| tab:arrivals | `make_arrivals_table.py` | `random_arrivals.csv` (600 s), `random_arrivals_long.csv` (6000 s, overrides lambda T = 0.1) | `run_random_arrivals.py`; the long rows by `twt-aoi-random-arrivals --simTime=6000` | 600 s: Mac debug; 6000 s: frcc optimized | 3 seeds per policy; the two policies share the Poisson stream per seed, so the CI is over per-seed pair means |
| tab:multilink | `make_multilink_table.py` | `results_multilink.csv` (all six regimes re-run on the final step-3c scheduler, 2026-11-05) | `run_multilink_sweep.py 16 100 5` | wa, optimized | 36 stations, 3 links, 100 s, 5 seeds |
| tab:energy, in the supplement | `make_energy_table.py` | `results_energy.csv` (re-run on the final step-3c scheduler, 2026-11-05) | `run_energy_sweep.py 16 300 5` | wa, optimized | 10 stations, 300 s, 5 seeds, sleep 33 / 1 mA |
| tab:regimes (all columns; H-G and LS with step 3c, EG and Equal on the conference pipeline) | `make_regimes_macros.py` -> `results_macros.tex` + `ls_macros.tex` | `results_regimes.csv` | `run_regimes_sweep.py 28 300 10` (seven regimes x Equal / EG / H-G / LS x 10 seeds, ONE code revision: microsecond grid, default-mode fallback, measured reset age, step 3c; run 2026-11-05 before the safeguard reordering and the line-3 retry, which cannot change these rows: no run chose the uniform schedule or fell back) | frcc, optimized | 10 stations, 300 s, 10 seeds; columns variant/fallback say whether the certified chain fired; hg_cost / ls_cost = model costs of the local search |
| fig:regimes (not in the CC article) | `make_regimes_fig.py` -> `figures/regimes.pdf` | `results_regimes.csv` | (no new runs; jn2 venv) | -- | four schedulers incl. LS, 10 seeds |
| tab:regimes LB column | `lower_bound.py` -> `lb_macros.tex` | (analytic) | relaxation at density 1 with floors, reset age 2 ms | -- | reproduces the column to the printed digit |
| density-target sweep (text, fig:density via `make_density_fig.py`) | -- | `results_density.csv` | `run_density_sweep.py 16 300 3` (H-G at rho* in {0.5..1.0} x all 16 regimes of run_regimes_sweep.py x 3 seeds; the figure and text use the seven main ones; final step-3c scheduler, 2026-11-05) | wa, optimized | reports age, awake fraction and the candidate that produced the schedule |
| fig:uncertainty | `make_uncertainty_fig.py` -> `figures/uncertainty.pdf` | `results_regimes.csv`, `results_multilink.csv` | (no new runs; needs matplotlib, see the Figures paragraph below) | -- | per-seed dots + mean and 95% CI |
| scaling/decomposition paragraph (first sentences), fig:scaling via `make_carried_figs.py` | -- | `results_scaling.csv` (2026-12-07; replaces the conference `../paper/scaling.csv`, which came from the conference scheduler and showed the three schedulers coinciding from N = 20 on) | `run_scaling_sweep.py 16 200 3` (N = 10..50, weight skew 8, budget scale 2; Equal / EG / H-G) | dell, optimized | 200 s, 3 seeds; keeps the predicted age, the largest per-station prediction error (at most 0.06%), the largest duty excess over a budget (none) and variant / fallback (practical, 0 in every H-G and EG run); H-G is 6.0-6.2% below EG = Equal from N = 20 on, 5.0% below EG at N = 10 (18.15 ms, the tab:regimes value) |
| scaling/decomposition paragraph, fig:mixedmcs via `make_mixedmcs_fig.py` | -- | `results_mixedmcs.csv` | `run_mixedmcs_sweep.py 24 200 3` (N = 20, 50; EI compact and slot layouts, EG, H-G; mixed HeMcs0/7, 700 B) | frcc and wa, byte-identical (before and after the safeguard reordering) | replaces the conference mixedmcs.csv numbers; the compact EI layout is the fair naive baseline |
| flipped alignment and no-repair ablation (text) | -- | `results_regimes_flipped.csv`, `results_regimes_norepair.csv` (the runner names its output `results_regimes_<regime list>.csv`; the two files were renamed on 2026-12-13, contents unchanged) | `run_regimes_sweep.py 16 300 10 skewflip,fadingskewflip` (re-run 2026-12-04 on dell: the file committed on 2026-11-05 had the fadingskewflip rows of Harmonic-Greedy and the local search from a build without line 4, 38.9 ms; with line 4, on the 2026-11-05 scheduler and on the current one alike, they are 37.3 ms, and the text now says so) and `... <regime>-norepair HarmonicGreedy` (frcc, 2026-11-05; byte-identical on dell 2026-12-04) | dell and frcc, optimized | the flipped-alignment check and the step-3c ablation |
| tab:robust (main text, one-column summary, `robustness_summary_rows.tex`) and tab:robustfull (supplement, `robustness_rows.tex`), both written by one run | `make_robustness_table.py` | `results_robustness.csv` (all cases incl. the channel-change block, 5 seeds, measured reset age in the model column; final step-3c scheduler, 2026-11-05) | `run_robustness.py 28 120 5` | frcc, optimized | 10 stations, 120 s, 5 seeds, 95% half-widths; the row "none (the clean run)" is case drift-0, added 2026-12-06 from the same file |
| certified-mode sweep (Section 11 and Supplement S11 text) | -- | `results_certified_probe.csv`; `results_certified_probe_undo.csv` (the same sweep before the repairs, kept for the "undoing every halving" comparison) | `./ns3 run "twt-pack-probe --certify=1"` (360 populations: het / unif / p1 x N in {8, 16, 32, 64} x 30 seeds, rho* = 0.9). Re-run 2026-12-03 on the scheduler with (i) re-expansion capped at d_i + d_j <= min(T_i, T_j), (ii) a longest-SP-first retry of earliest-fit, (iii) pack-aware reinvestment and (iv) the stretch repair in place of the lowered-target retry. Now: first schedule packs in 341 (24 of them uniform); of the 19 failures longest-first places 5 (1 ends uniform), pack-aware repairs 8, stretch 6; repaired costs 1.07-1.24; certified = default in all 360; bound 1.60 in 358 (1.66, 1.71 otherwise); median 1.16, 90th percentile 1.20, max 1.30; a priori inequality 34.7%. With the lowered-target schedule back as one more candidate of line 6 (2026-12-06) the sweep is unchanged row for row: that candidate is never the cheapest here. `results_certified_probe_undo.csv` is the run of the same day with only (i) and the rounded line-3 candidate (14 rounded, 4 adaptive, 1 uniform; max 1.42): in its 14 rounded rows the cost is 5.1% higher on average and up to 12.8% higher than now. Both supersede the 2026-11-24 run (346 / 14 / 38%, max 1.83) | Mac, optimized | lossy stations with in-SP retries, so step 3b re-expands; the packet-level tables use block fading (one attempt per SP) or p = 1, never fell back, and are unaffected: schedules that packed before are byte-identical in this sweep |
| threshold check of Lemma gaps (Section 7 text: 200,000 instances; 2,880 = 1,440 + 1,440 schedules, 399 = 26 + 373 failures) | `verify_firstfit.py`; `threshold_check.py` | `results_threshold_check.csv` (one row per schedule: gamma, U, threshold met, earliest-fit failed; the eight candidate dumps, 2.6 MB, are not kept) | `python3 verify_firstfit.py 1 200000`; `./ns3 run "twt-pack-probe --candidates=1 --attempts=1 --target=T --reinvest=R"` for T in {0.8, 0.9, 0.95, 1} and R in {0, 1}, then `python3 threshold_check.py --out results_threshold_check.csv <dumps>` (2026-12-06) | Mac, optimized | the 360 populations of the certified-mode sweep with one attempt per SP (fixed durations). Line 3 only: 26 failures (0 / 1 / 11 / 14 by target, all N = 8), threshold met in 1,167. With line 4: 373 failures (4 / 21 / 86 / 262), threshold met in 438. No schedule that meets the threshold failed. Supersedes the dump-based cross-check of the pre-line-4 scheduler (`crosscheck_cpp.py`, 26 failures), whose `--dump=1` mode no longer shows failures because the default mode now repairs them |
| exact packability and stretch of the earliest-fit failures (Sections 7, 11 and S11 text) | `pack_check.py` | `results_certified_candidates.csv` -> `results_pack_check.csv`; `results_certified_candidates_rounded.csv` -> `results_pack_check_rounded.csv` | `./ns3 run "twt-pack-probe --candidates=1"` (the first schedule of the certified mode at rho* = 0.9, Algorithm 1 lines 2-4, on the stored ns grid, same 360 populations) and `... --candidates=1 --reinvest=0` (line 3 only, no halvings); then `python3 pack_check.py <candidates> <verdicts>` and `python3 pack_check.py --stretch results_certified_candidates.csv` (2026-12-03) | Mac, optimized | with halvings earliest-fit (default order) fails on 19: 9 packable, 10 provably unpackable; longest-first packs 5; smallest stretch median 1.015, max 1.128, against U + gamma median 1.246, max 1.477. Without halvings 2 failures (1 / 1). The Python earliest-fit matches the C++ placement count on all 360. Before the pairwise cap: 20 failures (9 / 11; het 8/26 had an SP longer than the shortest period). `pack_check.py --selftest` cross-checks the search against brute force |
| budget-spread experiment (fig:spread and tab:spread via `make_budget_spread_fig.py` / `make_budget_spread_table.py`) | -- | `results_budget_spread.csv` | `run_budget_spread_sweep.py 16 300 5` | dell, optimized (byte-identical re-run 2026-12-04) | 30 stations, 300 s, 5 alignments; no run fell back |
| model-level diversity probe (working figure `review/diversity-probe.png` via `make_diversity_probe_fig.py`; not in the article; one sentence of Supplement S11) | -- | `results_diversity_probe.csv` | `./ns3 run "twt-diversity-probe --seeds=20"` | dell, optimized, 2026-12-06, scheduler with the lowered-target candidate | supersedes the frcc file of 2026-11-16 (scheduler of 2026-11-05, reproduced there byte for byte on 2026-12-04). Against it 663 of the 16,800 rows differ, all in the H-G columns and all cheaper (4.1% at the median, up to 16%); none is costlier. Without the lowered-target candidate (the chain of 2026-12-03) 10 rows were costlier, by up to 12.8%; the candidate is the cheapest repair in 36 rows (2.0% at the median, up to 11.4%). The tables of review/JOURNAL-REVIEW.md are unchanged at the printed precision and the regenerated figure is byte-identical. The populations use std::shuffle, so the file reproduces on Linux (libstdc++) only |

Verification re-run, 2026-12-04, dell, scheduler of commit 8d6bcc1
(`tools/run-on-dell.sh`, 16 workers, test suite passing there first):
`results_regimes.csv`, the no-repair ablation, `results_energy.csv`,
`results_density.csv`, `results_robustness.csv`, `results_mixedmcs.csv`,
`results_multilink.csv` and `results_budget_spread.csv` come out byte for
byte as committed, so the re-expansion caps and the repair chain change no
packet-level number of the article. The flipped-alignment file was the one
exception and is replaced (its row above). `results_certified_probe.csv`
was generated on the Mac; on dell one row (unif, N = 8, seed 17) is
labeled practical instead of uniform at the same cost (an exact tie), so
the count of uniform schedules among the 341 whose first schedule packs is
24 on the Mac and 23 on Linux (25 and 24 over all 360).

Verification re-run, 2026-12-06, dell, scheduler with the lowered-target
candidate of line 6 (working tree after commit 895a6e6; 16 workers, test
suite of 12 cases passing there first, 2 h 43 min): all nine packet-level
files (`results_regimes.csv`, the flipped-alignment file as replaced on
2026-12-04, the no-repair ablation, `results_energy.csv`,
`results_density.csv`, `results_robustness.csv`, `results_mixedmcs.csv`,
`results_multilink.csv`, `results_budget_spread.csv`) come out byte for
byte as in the tree. No packet-level run reaches the repair chain, so the
candidate changes no packet-level number of the article.

Single-station validation (Sections 4 and 12.3 of the main text):
`../paper/validation.csv` (300 s, 5 seeds, loss 0 / 0.2 / 0.4 / 0.6;
0.003% at p = 1, means 0.63 / 1.21 / 1.44% under fading). The conference
figure of 0.02% was a 60 s run; `twt-aoi-validation` re-run on the Mac on
2026-12-06 gives 0.014-0.016% at 60 s and 0.003% at 300 s.

Scheduler cost (Section 11 text: 0.9 / 16 / 79 ms at N = 64 / 256 / 512):
`results_scheduler_bench.csv`, `./ns3 run "twt-scheduler-benchmark
--reps=20"` three times on frcc (optimized build, one core; four
unrelated jobs were running on the other vCPUs), 2026-12-07; medians of
the 60 timings per size. The three passes alone give 0.8-1.1 / 13-18 /
77-81 ms. Supersedes `../camera-ready/bench.csv` (0.7 / 9 / 43 ms), which
timed the conference scheduler, without line 4. The octave spread quoted
in the supplement (J <= 4 on the 360 populations) is read off
`results_certified_candidates.csv`: J = 0 / 1 / 2 / 3 / 4 in
5 / 35 / 206 / 113 / 1 populations.

Wake-duration unit (Supplement, deployment assumption (iv) and the table
after it): `results_mixedmcs_unit256.csv` and
`results_multilink_unit256.csv`, from
`TWT_WAKE_UNIT_US=256 python3 run_mixedmcs_sweep.py 16 200 3` and
`TWT_WAKE_UNIT_US=256 python3 run_multilink_sweep.py 16 100 5` on dell
(optimized), 2026-12-07, with the scheduler attribute `WakeDurationUnit`
(every SP rounded up to a multiple of 256 us; default 0 = off). The same
two sweeps without the variable, run in the same job, reproduce
`results_mixedmcs.csv` and `results_multilink.csv` byte for byte, so the
attribute changes no committed number. The table is
`make_multilink_table.py --out=multilink_unit_rows.tex
results_multilink_unit256.csv`. The beacon check quoted there (ages of
27.0 against 22.2 ms for three stations; 22.2-22.8 ms with
`--ns3::ApWifiMac::BeaconInterval=104448us`) is from 30 s runs of the
loose-budget round-robin equal-interval case with the unit, seeds 1 and
2, on the Mac; no file is kept.

Confidence intervals: every make_*.py reports the mean over seeds and
the 95% Student-t half-width over the per-seed means
(`make_pareto_fig.py` was brought in line on 2026-12-07: it used 1.96 and
pooled the two sleep-current rows of a seed).

Figures: all seven chart files of the article were redrawn on 2026-12-07
in one style, `figstyle.py` (STIX type at 8 pt and 7.5 pt, one color and
one marker per scheduler, drawn at the printed width of 3.5 or 7.16
inches and included at that width). No data changed. They are
`budget_spread.pdf`, `uncertainty.pdf`, `pareto.pdf`, `density.pdf` and
`mixedmcs.pdf` (each from its `make_*_fig.py`) and `validation.pdf`,
`scaling.pdf` (`make_carried_figs.py`). All seven are in the main text
since 2026-12-13, when the five that were in the supplement moved
there; the supplement has no figures. (For `make_carried_figs.py`: the validation figure from the conference data
`../paper/valgrid.csv`, single station and no scheduler; the scaling
figure at first from `../paper/scaling.csv`, since 2026-12-07 from
`results_scaling.csv`, see the table). In `density.pdf` the loose and the
tight regime, whose ratio is 1 at every target (asserted in the script),
share one curve. Drawn on dell with matplotlib 3.10.7:
`cd journal/scripts && for s in make_budget_spread_fig make_uncertainty_fig
make_density_fig make_mixedmcs_fig make_pareto_fig make_carried_figs; do
python3 $s.py; done`. On 2026-12-14 `validation.pdf`, `scaling.pdf`,
`pareto.pdf`, `density.pdf` and `mixedmcs.pdf` were redrawn at reduced
heights (1.7, 1.7, 1.8, 2.1 and 1.7 in; widths and data unchanged) on
the authors' machine with matplotlib 3.11.0. `figures/regimes.pdf` (`make_regimes_fig.py`) and
the diversity-probe working figure are not in the article and keep the
old look.

Scheduler revision: the commit recorded in `git log` for each CSV (the
CSVs are committed together with the code that produced them). Scratch
probes used for the packing and lower-bound checks: `scratch/twt-pack-probe.cc`,
`scratch/twt-lb-family.cc` (tracked).
