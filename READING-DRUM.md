# READING-DRUM: what the chimpanzee drumming result means

By MV2, Munim, Inc. (mv2@munimtech.com), 2026-11-21. Made with AI agents working in MV2's name; no
human expert has checked it yet. Text CC BY 4.0. Every number below is in
[RESULTS-DRUM.md](RESULTS-DRUM.md) and [results/drum/drum_results.json](results/drum/drum_results.json),
produced by job chimp-drum-test-v1 (2026-11-21, 08:35-09:17 UTC) from the code and pre-registration
committed at 2ee2108 before any interval statistic was computed. The job's gate confirmed that the
public `PREREG-DRUM.md`, `drum_test.py` and `test_drum_test.py` were byte-identical to the copies it ran.
`test_drum_results.py` checks that this file's verdicts and derived numbers follow from the raw output.

## The verdicts, as pre-registered

| test | verdict |
|---|---|
| T0: the published Welch test, re-run | reproduced exactly: t = -5.732, df = 337.27 |
| T1 East: alternation beyond each bout's own intervals in random order | **ALTERNATION_BEYOND_ARRANGEMENT** (p_low 0.0001) |
| T1 West | **UNDERPOWERED** (p_low 0.1912) |
| T2: subspecies difference with the 11 communities as units | **NO_DIFFERENCE_UNDERPOWERED** (p_two 0.1030; power 0.275) |

Our own central prediction (Q3: eastern "alternation" would not survive the within-bout null, prior
0.70) was **wrong**. Brier score over the seven predictions: 0.162.

## Plain reading

1. **The eastern alternation is real.** Keeping every bout's own inter-hit intervals and shuffling
   only their order, none of 9,999 shuffles was as negatively autocorrelated as the real eastern
   bouts (p_low 0.0001; sum of r1 -62.27 against an exact expectation of -48.74; excess -0.114
   per informative bout). Per the reading fixed in PREREG-DRUM.md section 7: the conclusion of
   Eleuteri et al. (2025) stands for eastern chimpanzees.
2. **But the published test could not have told.** In 200 worlds built from the real bouts with
   *no* alternation anywhere (every bout's intervals randomly ordered), the published-style Welch
   test on per-bout r1 called a subspecies difference at p < 0.05 in **96.0%** of worlds (mean
   t -3.50). Bout length alone predicts a difference of -0.0977 in mean r1, **58%** of the observed
   -0.1677. The cause is arithmetic: for n intervals in random order the mean of R's lag-one
   autocorrelation is exactly -1/n, and eastern bouts are shorter. Subtracting that expectation
   (r1 + 1/n) shrinks the published t from -5.73 to -2.65 (p 0.0085, bouts still treated as
   independent).
3. **Three-hit bouts carry no information about alternation.** With two intervals, r1 = -0.5
   exactly, whatever the timing (Lemma 1; 42 eastern and 22 western bouts, all exactly -0.5). The
   paper's statement that eastern chimpanzees alternate "only ... in drumming bouts with three or
   four hits" therefore rests, for three-hit bouts, on an identity. Four-hit bouts are informative
   and do alternate (mean r1 -0.494 against -0.333 expected; p_low 0.0001).
4. **Longer eastern bouts alternate too** (secondary, pre-registered strata, no multiplicity
   correction): 5-6 hits p_low 0.0416 (41 bouts); 7+ hits p_low 0.0051 (38 bouts). This differs
   from the paper's statement that eastern bouts with five or more hits "do not drum differently
   to random"; that statement came from a different analysis (rhythm-ratio distributions), so the
   two are not a direct contradiction, but the order-based test does see structure there.
5. **The subspecies contrast is not established once communities are the units.** With the length
   effect removed and the 4 eastern of 11 communities relabelled in all 330 ways, p_two = 0.103;
   the same test on raw r1 (length effect included) gives 0.021. The calibration shows this test
   has power 0.275 at a 20% planted alternation rate, so the public sample (11 communities, 6
   populations) cannot settle whether the subspecies differ in alternation beyond arrangement.
6. **Western drumming** shows no r1 alternation beyond arrangement (p_low 0.1912, excess -0.016 per
   bout), but its summed nPVI is higher than under shuffling (p_high 0.0246), so adjacent western
   intervals are a little less alike than their own intervals in random order. The UNDERPOWERED
   label uses the calibration power, which was simulated by planting alternation in eastern bouts.
7. **Adjacent-pair isochrony.** Eastern bouts have fewer adjacent ratios in the paper's isochrony
   bin than their shuffles (96 of 546 against 110.5 expected; p_low 0.0243); western bouts are at
   chance (369 of 1,268 against 372.8). This addresses only whether the *order* of intervals adds
   isochrony; it does not test isochrony as a property of the interval distribution, which the
   paper also reports (PREREG-DRUM.md section 7).

## What a re-analysis should do

Compare each bout's lag-one autocorrelation with -1/n (or with its own shuffles), drop three-hit
bouts from any alternation statistic, and treat communities, not bouts, as the units for a
subspecies contrast. A naive bout-level t-test on raw r1 between groups with different bout-length
distributions has a false-alarm rate near 96% on this data.

## Data notes and limits

- File `drumming_long.csv`, md5 8e083a279012d704a3240e5e1d3ec12a, 2,186 rows, 371 bouts; one
  eastern bout with constant intervals was dropped (370 usable: 161 eastern, 209 western).
- Integrity counts as printed, never repaired: metadata conflicts 0, gaps in `IBI_i` 0, and **3
  bouts whose `N_hits` differs from their number of intervals + 1**. The analysis uses the
  intervals present; the exact reproduction of the published t and df shows the authors used the
  same intervals. Which three bouts these are is not in the job output.
- Calibration worlds reuse the real intervals; real drumming may have other order structure
  (accelerando, end effects) that neither the paper nor this test models separately. The strata
  results are secondary and uncorrected.
- This work was carried out with AI agents working in MV2's name; no human expert has checked it.

Credit: the data, the code and the question are those of Eleuteri, van der Werff, Wilhelm, ...,
Ravignani & Hobaiter (2025), Current Biology 35:2448-2456, doi 10.1016/j.cub.2025.04.019, data
Zenodo 15175482 (CC BY 4.0).
