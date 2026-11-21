# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name.
"""Unit tests for drum_test.py (no network, no data)."""
import csv
import json
import math
import os
import tempfile
import unittest
from itertools import permutations

import numpy as np

import drum_test as dt


class Lemmas(unittest.TestCase):
    def test_lemma1_two_intervals_always_minus_half(self):
        for x in ([1.0, 3.0], [5.0, 2.0], [100.0, 100.5], [0.2, 900.0]):
            self.assertAlmostEqual(dt.r1(x), -0.5, places=12)

    def test_lemma2_three_intervals_never_positive(self):
        rng = np.random.default_rng(1)
        for _ in range(500):
            x = rng.gamma(2.0, 100.0, size=3)
            r = dt.r1(x)
            d = x - x.mean()
            self.assertAlmostEqual(r, -d[1] ** 2 / float((d * d).sum()), places=12)
            self.assertLessEqual(r, 1e-12)
            self.assertGreaterEqual(r, -2.0 / 3.0 - 1e-12)
        self.assertAlmostEqual(dt.r1([300.0, 250.0, 200.0]), 0.0, places=12)
        self.assertAlmostEqual(dt.r1([1.0, 4.0, 1.0]), -2.0 / 3.0, places=12)

    def test_lemma3_exact_permutation_mean(self):
        for x in ([1.0, 2.0, 4.0, 8.0], [3.0, 1.0, 4.0, 1.5, 9.0], [2.0, 7.0, 1.0]):
            vals = [dt.r1(list(p)) for p in permutations(x)]
            self.assertAlmostEqual(float(np.mean(vals)), -1.0 / len(x), places=12)

    def test_r1_matches_textbook_formula(self):
        x = np.array([89.657, 523.0, 126.184, 300.0, 210.0])
        d = x - x.mean()
        expect = float((d[:-1] * d[1:]).sum() / (d * d).sum())
        self.assertAlmostEqual(dt.r1(x), expect, places=12)

    def test_rows_match_scalar(self):
        rng = np.random.default_rng(2)
        M = rng.gamma(2.0, 100.0, size=(7, 5))
        rows = dt.r1_rows(M)
        for i in range(7):
            self.assertAlmostEqual(rows[i], dt.r1(M[i]), places=12)
        P = rng.gamma(2.0, 100.0, size=(3, 4, 6))
        self.assertEqual(dt.r1_rows(P).shape, (3, 4))
        self.assertAlmostEqual(dt.r1_rows(P)[2, 1], dt.r1(P[2, 1]), places=12)


class OtherStats(unittest.TestCase):
    def test_npvi(self):
        self.assertAlmostEqual(float(dt.npvi_rows(np.array([[100.0, 200.0]]))[0]), 100.0 * 100.0 / 150.0)
        self.assertAlmostEqual(float(dt.npvi_rows(np.array([[100.0, 100.0, 100.0]]))[0]), 0.0)
        # two pairs: |100-200|/150 and |200-200|/200 -> mean (0.6667 + 0) / 2 * 100
        self.assertAlmostEqual(float(dt.npvi_rows(np.array([[100.0, 200.0, 200.0]]))[0]),
                               100.0 * (100.0 / 150.0) / 2.0)

    def test_iso(self):
        self.assertEqual(int(dt.iso_rows(np.array([[100.0, 100.0]]))[0]), 1)
        self.assertEqual(int(dt.iso_rows(np.array([[100.0, 300.0]]))[0]), 0)
        self.assertEqual(int(dt.iso_rows(np.array([[100.0, 100.0, 300.0, 300.0]]))[0]), 2)

    def test_permute_rows_keeps_multisets(self):
        rng = np.random.default_rng(3)
        M = np.arange(24, dtype=float).reshape(2, 3, 4)
        P = dt.permute_rows(M.copy(), rng)
        self.assertEqual(P.shape, M.shape)
        np.testing.assert_array_equal(np.sort(P, axis=-1), M)

    def test_alternate_row(self):
        rng = np.random.default_rng(4)
        for n in range(3, 12):
            x = rng.gamma(2.0, 100.0, size=n)
            y = dt.alternate_row(x, rng)
            np.testing.assert_allclose(np.sort(y), np.sort(x))
            self.assertLessEqual(float(y[0::2].max()), float(y[1::2].min()))
            self.assertEqual(len(y[0::2]), (n + 1) // 2)

    def test_t_distribution(self):
        self.assertAlmostEqual(dt.t_two_sided_p(1.0, 1.0), 0.5, places=9)
        self.assertAlmostEqual(dt.t_two_sided_p(2.228, 10.0), 0.05, delta=5e-4)
        self.assertAlmostEqual(dt.t_two_sided_p(0.0, 30.0), 1.0, places=9)
        self.assertAlmostEqual(dt.t_two_sided_p(1.962339, 1000.0), 0.05, delta=2e-4)

    def test_welch_hand_values(self):
        w = dt.welch([1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0, 8.0, 10.0])
        self.assertAlmostEqual(w["t"], -2.251437, delta=1e-4)
        self.assertAlmostEqual(w["df"], 5.52078, delta=1e-3)
        self.assertTrue(0.05 < w["p"] < 0.10)

    def test_p_values(self):
        null = np.array([1.0, 2.0, 3.0, 4.0])
        self.assertAlmostEqual(dt.p_low(null, 2.0), 3.0 / 5.0)
        self.assertAlmostEqual(dt.p_high(null, 2.0), 4.0 / 5.0)
        self.assertAlmostEqual(dt.p_low(null, 0.0), 1.0 / 5.0)


class Machinery(unittest.TestCase):
    def test_perm_sums_mean_and_constant_group(self):
        rng = np.random.default_rng(5)
        groups = {2: np.array([[1.0, 3.0], [2.0, 9.0]]), 4: np.array([[1.0, 2.0, 4.0, 8.0]])}
        null = dt.perm_sums(groups, rng, 3000, chunk=700)
        np.testing.assert_allclose(null[2]["r1"], -1.0)
        self.assertAlmostEqual(float(null[4]["r1"].mean()), -0.25, delta=0.02)
        self.assertEqual(len(null[4]["npvi"]), 3000)
        obs = dt.obs_sums(groups)
        self.assertAlmostEqual(obs[2]["r1"], -1.0)
        self.assertAlmostEqual(dt.agg(obs, [2, 4], "r1"), -1.0 + dt.r1([1.0, 2.0, 4.0, 8.0]))

    def test_relabel(self):
        vals = {"A": [1.0, 1.0], "B": [1.0], "C": [0.0], "D": [0.0, 0.0]}
        r = dt.relabel_test(vals, {"A", "B"})
        self.assertEqual(r["n_relabel"], 6)
        self.assertAlmostEqual(r["D"], 1.0)
        self.assertAlmostEqual(r["p_two"], 2.0 / 6.0)
        r2 = dt.relabel_test({"A": [1.0], "B": [2.0], "C": [3.0]}, {"A"})
        self.assertEqual(r2["n_relabel"], 3)

    def test_verdicts(self):
        self.assertEqual(dt.t1_verdict(0.2, 0.01, 1.0), "CALIBRATION_FAILED")
        self.assertEqual(dt.t1_verdict(0.05, 0.01, 0.1), "ALTERNATION_BEYOND_ARRANGEMENT")
        self.assertEqual(dt.t1_verdict(0.05, 0.5, 0.9), "NO_ALTERNATION_WITH_POWER")
        self.assertEqual(dt.t1_verdict(0.05, 0.5, 0.5), "UNDERPOWERED")
        self.assertEqual(dt.t2_verdict(0.03, 0.0), "DIFFERENCE_BEYOND_COMMUNITY")
        self.assertEqual(dt.t2_verdict(0.3, 0.9), "NO_DIFFERENCE_WITH_POWER")
        self.assertEqual(dt.t2_verdict(0.3, 0.5), "NO_DIFFERENCE_UNDERPOWERED")


def synthetic_bouts(seed=7, alternate_east=False):
    rng = np.random.default_rng(seed)
    bouts = []
    comms = [("E%d" % i, dt.EAST) for i in range(3)] + [("W%d" % i, dt.WEST) for i in range(4)]
    k = 0
    for com, sub in comms:
        for ind in range(2):
            for j in range(4):
                n = 2 + (j + ind) % 3 if sub == dt.EAST else 4 + (j + ind) % 5
                x = rng.gamma(4.0, 60.0, size=n)
                if alternate_east and sub == dt.EAST and n >= 3:
                    x = dt.alternate_row(x, rng)
                bouts.append({"id": str(k), "sub": sub, "pop": "P" + com, "com": com,
                              "ind": "%s-%d" % (com, ind), "x": list(x)})
                k += 1
    return bouts


class EndToEnd(unittest.TestCase):
    def test_run_and_render(self):
        res = dt.run(synthetic_bouts(), B=99, R=6, Bc=49, log=lambda s: None)
        text = dt.to_json(res)
        back = json.loads(text)
        self.assertIn(back["verdicts"]["t1_east"], ("CALIBRATION_FAILED", "ALTERNATION_BEYOND_ARRANGEMENT",
                                                    "NO_ALTERNATION_WITH_POWER", "UNDERPOWERED"))
        self.assertEqual(back["t2"]["community"]["n_relabel"], 35)
        self.assertEqual(back["t2"]["population"]["n_relabel"], 35)
        e = back["t1_east"]["r1"]
        self.assertAlmostEqual(e["null_mean"], e["exact_expected"], delta=6 * e["null_sd"] / math.sqrt(99) + 1e-9)
        self.assertEqual(set(back["predictions"]), set(dt.PRIORS))
        self.assertIn("C1_0.20", back["calibration"])
        md = dt.render(res)
        self.assertIn("## Verdicts", md)
        self.assertIn("| East |", md)

    def test_planted_alternation_detected(self):
        res = dt.run(synthetic_bouts(alternate_east=True), B=199, R=4, Bc=49, log=lambda s: None)
        self.assertLessEqual(res["t1_east"]["r1"]["p_low"], 0.05)

    def test_load_bouts_orders_and_flags(self):
        cols = ["Drumming_bout", "Subspecies", "Population", "Community", "Individual", "N_hits",
                "IBI_i", "IBI_ms", "Pop_com_code", "Com_indiv_code"]
        rows = [["1", "Eastern", "Budongo", "Sonso", "I1", "4", "2", "200", "Budongo (Sonso)", "Sonso (I1)"],
                ["1", "Eastern", "Budongo", "Sonso", "I1", "4", "1", "100", "Budongo (Sonso)", "Sonso (I1)"],
                ["1", "Eastern", "Budongo", "Sonso", "I1", "4", "3", "300", "Budongo (Sonso)", "Sonso (I1)"],
                ["2", "Western", "Tai", "North", "I2", "5", "1", "150", "Tai (North)", "North (I2)"],
                ["2", "Western", "Tai", "North", "I2", "5", "2", "160", "Tai (North)", "North (I2)"]]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.csv")
            with open(p, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(cols)
                w.writerows(rows)
            bouts, issues, n = dt.load_bouts(p)
        self.assertEqual(n, 5)
        self.assertEqual(len(bouts), 2)
        self.assertEqual(bouts[0]["x"], [100.0, 200.0, 300.0])
        self.assertEqual(bouts[0]["com"], "Budongo (Sonso)")
        self.assertEqual(issues["hits_mismatch"], 1)
        self.assertEqual(issues["meta_conflicts"], 0)
        self.assertEqual(issues["index_gaps"], 0)


if __name__ == "__main__":
    unittest.main()
