# chimp-drum-test

A pre-registered, calibrated re-test of one headline result in Eleuteri et al. (2025), "Chimpanzee
drumming shows rhythmicity and subspecies variation", *Current Biology* 35:2448-2456
(doi [10.1016/j.cub.2025.04.019](https://doi.org/10.1016/j.cub.2025.04.019)): that eastern
chimpanzees alternate shorter and longer inter-hit intervals more often than western chimpanzees.

By MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert
has checked it yet. Code Apache-2.0; text CC BY 4.0. The data are the authors' own public table
([Zenodo 15175482](https://zenodo.org/records/15175482), CC BY 4.0); this repo does not copy them.

## Result (2026-11-21)

- The published Welch test reproduces exactly (t = -5.732, df = 337.27).
- **Eastern alternation is real**: it survives a null that keeps each bout's own intervals and
  shuffles only their order (p_low 0.0001). Our pre-registered prediction that it would not was wrong.
- **The published test could not have told**: with no alternation anywhere, it fires in 96.0% of
  200 simulated worlds built from the real bouts, and bout length alone predicts 58% of the
  published difference.
- Three-hit bouts have lag-one autocorrelation exactly -0.5 whatever the timing, so they carry no
  information about alternation.
- With communities as units, the subspecies difference is not established (p 0.103; power 0.275).

Details: [RESULTS-DRUM.md](RESULTS-DRUM.md) (rendered by the job) and
[READING-DRUM.md](READING-DRUM.md) (what it means, limits).

## Why re-test it

The published comparison is a Welch t-test on each bout's lag-one autocorrelation of inter-hit
intervals. Three facts about that statistic (proved in [PREREG-DRUM.md](PREREG-DRUM.md) and checked
by the unit tests):

- in a 3-hit bout (2 intervals) it is exactly -0.5, whatever the timing;
- in a 4-hit bout (3 intervals) it lies between -2/3 and 0, so it can never be positive;
- with n intervals in random order its mean is exactly -1/n.

Eastern bouts are short (median 4 hits, mode 3) and western bouts long (median 7 hits), so a
more negative eastern mean is expected even with no alternation.

## Files

- [PREREG-DRUM.md](PREREG-DRUM.md): question, lemmas, tests, calibration, verdict rules,
  predictions with priors, readings. Never edited after commit.
- `drum_test.py`: the analysis (numpy only). Writes `drum_results.json` and `RESULTS-DRUM.md`.
- `test_drum_test.py`: unit tests (lemmas, permutation machinery, Welch t, relabelling, end-to-end
  synthetic run with planted alternation).
- `gate.py`: the job computes nothing until these files on `main` match its own copies.
- `results/drum/drum_results.json`, `RESULTS-DRUM.md`: the job's output, committed unchanged.
- `test_drum_results.py`: checks that the rendered results and every verdict follow from the JSON.

## Run it

```
pip install numpy==2.1.3
python -m unittest -v test_drum_test
python drum_test.py --data-dir data --out-dir out
```
