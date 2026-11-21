# PREREG-DRUM: is eastern chimpanzee drumming "alternation" more than arithmetic?

Pre-registration by MV2, Munim, Inc. (mv2@munimtech.com), 2026-11-21. Made with AI agents working
in MV2's name; no human expert has checked it yet. Licence: text CC BY 4.0, code Apache-2.0.

Written before any statistic of the inter-hit intervals was computed by us. What we had seen before
writing: the paper's text and reported statistics, the authors' R and Python code (Zenodo 15175482),
and the column names plus the first three rows of `drumming_long.csv` (one 4-hit Sonso bout).

## 1. The claim

Eleuteri, van der Werff, ..., Hobaiter & Ravignani (2025), "Chimpanzee drumming shows rhythmicity
and subspecies variation", Current Biology 35:2448-2456, doi 10.1016/j.cub.2025.04.019. Data and code:
https://zenodo.org/records/15175482 (CC BY 4.0). 371 buttress-drumming bouts, 47 adult males, 11
communities, 6 populations, 2 subspecies. Among the headline results: "eastern chimpanzees alternate
shorter and longer inter-hit intervals more often than western chimpanzees", supported by a Welch
t-test on per-bout lag-one autocorrelations of inter-hit intervals, t(337.27) = 5.732, p < 0.001
(`t.test(acf.east, acf.west)`, bouts as units). The paper adds that eastern chimpanzees "only
alternate shorter and longer inter-hit intervals in drumming bouts with three or four hits", and that
in bouts with five or more hits they "do not drum differently to random". Eastern bouts are short
(median 4 hits, mode 3); western bouts are longer (median 7, mode 5).

## 2. Why the statistic needs a different null (proved here, checked by unit tests)

Let a bout have n inter-hit intervals x_1..x_n, mean m, d_t = x_t - m, S = sum d_t^2 > 0. R's
`acf(x, lag.max = 1)$acf[2]` is r1 = sum_{t=1}^{n-1} d_t d_{t+1} / S.

- Lemma 1 (3 hits, n = 2): d_2 = -d_1, so r1 = -1/2 exactly, for any timing whatsoever.
- Lemma 2 (4 hits, n = 3): d_1 + d_3 = -d_2, so r1 = d_2 (d_1 + d_3) / S = -d_2^2 / S, which lies in
  [-2/3, 0]. A 4-hit bout can never have positive lag-one autocorrelation; three intervals in
  arithmetic progression (steady acceleration) give exactly 0.
- Lemma 3 (any n >= 2): if the n intervals of the bout are put in a uniformly random order,
  E[r1] = -1/n exactly. Proof: S is order-free; each of the n-1 adjacent products is the product of
  a uniformly random ordered pair of distinct deviations, whose mean is (0 - S) / (n (n - 1)).

So a negative mean r1, and a more negative mean in the subspecies with shorter bouts, is expected
with no alternation at all. The right null keeps each bout's own intervals and destroys only their
order. That null respects every level of nesting (bout, individual, community), because nothing
moves between bouts.

## 3. Data and units

`drumming_long.csv` from Zenodo 15175482 (the authors' cleaned table: travelling and resting
contexts, adult males, filters as in their `data_preprocessing.py`). A bout is the set of rows with
one `Drumming_bout` value, intervals `IBI_ms` ordered by `IBI_i`. Usable bout: at least 2 intervals,
all intervals > 0, not all equal. Informative bout: usable with n >= 3 (n = 2 bouts are constant
under every test below). Subspecies `Subspecies` (Eastern / Western), community `Pop_com_code`,
population `Population`, individual `Com_indiv_code`. File md5, row count and any integrity issue
(metadata conflicts within a bout, `N_hits` != n + 1, gaps in `IBI_i`) are printed, never repaired.

## 4. Tests (seed 20261121, numpy default_rng; draws consumed in the order listed)

- T0 reproduction (pipeline check): Welch t on r1 per usable bout, Eastern vs Western, also on bouts
  with >= 5 hits. REPRODUCED if | |t| - 5.732 | <= 0.01 and |df - 337.27| <= 0.5. Length-only
  prediction L = mean_E(-1/n) - mean_W(-1/n) over the same bouts; observed O = mean_E(r1) - mean_W(r1);
  share explained F = L / O. Corrected Welch t on e = r1 + 1/n.
- T1 (primary): within-bout permutation. For each subspecies separately, A = sum over usable bouts of
  r1; null: every bout's intervals independently permuted, B = 9999 (Eastern first, then Western).
  p_low = (1 + #{A* <= A}) / (B + 1), p_high likewise. Exact expectation E = sum(-1/n) reported with
  the null mean as a check. Also by hit-count stratum (3, 4, 5-6, 7+ hits) from the same draws.
  Secondary statistics from the same draws: sum of nPVI (alternation raises it; p_high) and the count
  of adjacent ratios r_k = x_k / (x_k + x_{k+1}) in the paper's isochrony bin (1/2.25, 1 - 1/2.25]
  (p_low and p_high).
- T2 (subspecies difference beyond community): D = mean of e over Eastern informative bouts minus
  mean over Western informative bouts. Exact relabelling of which communities are Eastern (all
  C(11, 4) = 330 if the counts are 4 and 7), p_two = #{|D*| >= |D|} / #relabellings (observed
  included). The same with populations (C(6, 3) = 20, smallest p 0.1; secondary, lattice-limited),
  and the raw-r1 difference under community relabelling (secondary).
- Calibration, R = 200 worlds each, every world built from the real bouts' own intervals, B = 999:
  C0 (no alternation anywhere): every bout randomly permuted. Reports T1-East size (share of worlds
  with p_low <= .05), T2 size, and the naive Welch false-alarm rate (share with p < .05) and mean t.
  C1(eps), eps = 0.10, 0.20, 0.30: each Eastern bout with n >= 3 is, with probability eps, arranged
  as a strict alternation (the smaller ceil(n/2) intervals in random order at positions 1, 3, 5, ...,
  the larger ones in random order between them), otherwise randomly permuted; Western bouts randomly
  permuted. Reports T1-East power and T2 power.

## 5. Verdicts (applied exactly as coded in drum_test.py)

T1-East: CALIBRATION_FAILED if C0 size > 0.10; else ALTERNATION_BEYOND_ARRANGEMENT if p_low <= .05;
else NO_ALTERNATION_WITH_POWER if power at eps 0.20 >= 0.8; else UNDERPOWERED. Flag
SMOOTHER_THAN_ARRANGEMENT if p_high <= .05 (adjacent intervals more alike than chance). The same
rules give a T1-West verdict.
T2: DIFFERENCE_BEYOND_COMMUNITY if p_two <= .05; else NO_DIFFERENCE_WITH_POWER if T2 power at eps
0.20 >= 0.8; else NO_DIFFERENCE_UNDERPOWERED.

## 6. Predictions (priors) and Brier score

Q1 T0 reproduced (.70). Q2 O < 0 and F >= 0.5 (.80). Q3 T1-East is not
ALTERNATION_BEYOND_ARRANGEMENT (.70). Q4 C0 size <= 0.10 (.95). Q5 naive Welch fires in >= 50% of C0
worlds (.75). Q6 T2 p_two > .05 (.70). Q7 T1-East power at eps 0.20 >= 0.8 (.60).

## 7. Readings fixed now

- NO_ALTERNATION_WITH_POWER with Q2 true: the reported eastern alternation is what bout length and
  the estimator produce; eastern drumming shows no alternation beyond any order of its own intervals.
- ALTERNATION_BEYOND_ARRANGEMENT: eastern alternation survives a null that keeps each bout's
  intervals; the conclusion stands, with an effect inflated by L.
- UNDERPOWERED: the public data cannot settle it; report L, F and power.
- T2 tests only the subspecies contrast in alternation beyond arrangement, with communities as units.
  Nothing here tests isochrony as a property of the interval distribution, tempo, nPVI as a
  variability measure, or pant-hoot timing; those results of the paper are not addressed.

## 8. Order of work

This file, drum_test.py and test_drum_test.py are committed together, with their unit tests run by
the publish lane, before the job runs. The job (gate.py) computes nothing until the public copies
on main match its own byte for byte (line endings normalised). Any later change is an AMENDMENT file;
this file is never edited.
