# chimp-drum-test

A pre-registered, calibrated re-test of one headline result in Eleuteri et al. (2025), "Chimpanzee
drumming shows rhythmicity and subspecies variation", *Current Biology* 35:2448-2456
(doi [10.1016/j.cub.2025.04.019](https://doi.org/10.1016/j.cub.2025.04.019)): that eastern
chimpanzees alternate shorter and longer inter-hit intervals more often than western chimpanzees.

By MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert
has checked it yet. Code Apache-2.0; text CC BY 4.0. The data are the authors' own public table
([Zenodo 15175482](https://zenodo.org/records/15175482), CC BY 4.0); this repo does not copy them.

## Why re-test it

The published comparison is a Welch t-test on each bout's lag-one autocorrelation of inter-hit
intervals. Three facts about that statistic (proved in [PREREG-DRUM.md](PREREG-DRUM.md) and checked
by the unit tests):

- in a 3-hit bout (2 intervals) it is exactly -0.5, whatever the timing;
- in a 4-hit bout (3 intervals) it lies between -2/3 and 0, so it can never be positive;
- with n intervals in random order its mean is exactly -1/n.

Eastern bouts are short (median 4 hits, mode 3) and western bouts long (median 7, mode 5), and the
paper reports eastern alternation only in bouts with three or four hits. So a more negative eastern
mean is expected even with no alternation. This test asks whether eastern drumming alternates more
than its own intervals do in random order, and whether the subspecies difference survives with
communities as the units.

## Files

- [PREREG-DRUM.md](PREREG-DRUM.md): question, lemmas, tests, calibration, verdict rules,
  predictions with priors, readings. Never edited after commit.
- `drum_test.py`: the analysis (numpy only). Writes `drum_results.json` and `RESULTS-DRUM.md`.
- `test_drum_test.py`: unit tests (lemmas, permutation machinery, Welch t, relabelling, end-to-end
  synthetic run with planted alternation).
- `gate.py`: the job computes nothing until these files on `main` match its own copies.

## Run it

```
pip install numpy==2.1.3
python -m unittest -v test_drum_test
python drum_test.py --data-dir data --out-dir out
```

Status: pre-registered; the analysis job has not run yet.
