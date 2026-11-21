# RESULTS-DRUM: chimpanzee drumming alternation under a within-bout permutation null

Rendered by drum_test.py from drum_results.json (pre-registration PREREG-DRUM.md).
Made with AI agents working in MV2's name (MV2, Munim, Inc.); not yet checked by a human expert.
Data: Eleuteri et al. 2025 Current Biology, Zenodo 15175482 (CC BY 4.0).

## Verdicts

- T1 East (alternation beyond arrangement): **ALTERNATION_BEYOND_ARRANGEMENT**
- T1 West: **UNDERPOWERED**
- T2 (subspecies difference beyond community): **NO_DIFFERENCE_UNDERPOWERED**
- East smoother than arrangement: False; West: False
- C0 size 0.025; power at eps 0.20: T1 0.775, T2 0.275

## T0: the published comparison and what bout length alone predicts

| quantity | value |
|---|---|
| usable bouts (East, West) | 161, 209 |
| naive Welch t, df, p | -5.732, 337.27, 2.2e-08 |
| paper t, df | 5.732, 337.27 (reproduced: True) |
| mean r1 East, West | -0.3868, -0.2191 |
| observed difference O | -0.1677 |
| bout-length-only prediction L | -0.0977 |
| share explained F = L/O | 0.582 |
| corrected Welch t on r1 + 1/n, p | -2.647, 0.00851 |
| naive Welch t, bouts with >= 5 hits | -2.758 (p 0.00668) |

## T1: lag-one autocorrelation against each bout's own intervals in random order

| group | bouts | informative | sum r1 | exact E | null mean | p_low | p_high |
|---|---|---|---|---|---|---|---|
| East | 161 | 119 | -62.2710 | -48.7370 | -48.7505 | 0.0001 | 1.0000 |
| West | 209 | 187 | -45.7937 | -42.8572 | -42.8757 | 0.1912 | 0.8089 |

| group | stratum | bouts | mean r1 | exact E per bout | p_low | p_high |
|---|---|---|---|---|---|---|
| East | 3 hits | 42 | -0.5000 | -0.5000 | 1.0000 | 1.0000 |
| East | 4 hits | 40 | -0.4935 | -0.3333 | 0.0001 | 1.0000 |
| East | 5-6 hits | 41 | -0.3047 | -0.2329 | 0.0416 | 0.9585 |
| East | 7+ hits | 38 | -0.2378 | -0.1277 | 0.0051 | 0.9950 |
| West | 3 hits | 22 | -0.5000 | -0.5000 | 1.0000 | 1.0000 |
| West | 4 hits | 24 | -0.4077 | -0.3333 | 0.0605 | 0.9396 |
| West | 5-6 hits | 50 | -0.2104 | -0.2250 | 0.6373 | 0.3628 |
| West | 7+ hits | 113 | -0.1282 | -0.1116 | 0.2218 | 0.7783 |

Secondary (same permutations):

| group | sum nPVI | null mean | p_high | isochronous ratios | null mean | p_low | p_high |
|---|---|---|---|---|---|---|---|
| East | 15417.3 | 13935.5 | 0.0001 | 96 of 546 | 110.5 | 0.0243 | 0.9831 |
| West | 11536.7 | 11244.3 | 0.0246 | 369 of 1268 | 372.8 | 0.3987 | 0.6320 |

## T2: subspecies difference with communities as units

| test | units (East) | D | relabellings | p_two |
|---|---|---|---|---|
| excess r1, communities | 11 (4) | -0.0980 | 330 | 0.1030 |
| excess r1, populations | 6 (3) | -0.0980 | 20 | 0.2000 |
| raw r1, communities | 11 (4) | -0.1608 | 330 | 0.0212 |

## Calibration (R = 200 worlds, B = 999)

| world | T1 East reject | T2 reject | naive Welch reject | naive mean t |
|---|---|---|---|---|
| C0 | 0.025 | 0.035 | 0.960 | -3.501 |
| C1_0.10 | 0.380 | 0.080 | 0.990 | -4.278 |
| C1_0.20 | 0.775 | 0.275 | 1.000 | -5.076 |
| C1_0.30 | 0.965 | 0.625 | 1.000 | -5.920 |

## Predictions

| id | prior | outcome |
|---|---|---|
| Q1 | 0.70 | True |
| Q2 | 0.80 | True |
| Q3 | 0.70 | False |
| Q4 | 0.95 | True |
| Q5 | 0.75 | True |
| Q6 | 0.70 | True |
| Q7 | 0.60 | False |

Brier score 0.162.
