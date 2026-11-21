# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name.
"""Consistency checks for the committed result of job chimp-drum-test-v1.

Checks that RESULTS-DRUM.md is exactly what drum_test.render() makes from
results/drum/drum_results.json, and that every verdict, prediction outcome and
derived number in the JSON follows from its raw numbers by the rules of PREREG-DRUM.md.
"""
import json
import math
import os
import unittest
from math import comb

import drum_test as dt

HERE = os.path.dirname(os.path.abspath(__file__))
JSON_PATH = os.path.join(HERE, "results", "drum", "drum_results.json")
MD_PATH = os.path.join(HERE, "RESULTS-DRUM.md")


def load():
    with open(JSON_PATH, encoding="utf-8") as fh:
        return json.load(fh)


class ResultFileChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = load()

    def test_render_matches_markdown(self):
        with open(MD_PATH, encoding="utf-8") as fh:
            md = fh.read().replace("\r\n", "\n")
        self.assertEqual(dt.render(self.res), md)

    def test_full_run_settings(self):
        s = self.res["settings"]
        self.assertFalse(self.res["quick"])
        self.assertEqual(s["seed"], dt.SEED)
        self.assertEqual(s["B"], dt.B_MAIN)
        self.assertEqual(s["R"], dt.R_CAL)
        self.assertEqual(s["B_cal"], dt.B_CAL)
        self.assertEqual(self.res["data"]["md5"], "8e083a279012d704a3240e5e1d3ec12a")

    def test_t0_reproduction(self):
        n = self.res["t0"]["naive"]
        self.assertLessEqual(abs(abs(n["t"]) - 5.732), 0.01)
        self.assertLessEqual(abs(n["df"] - 337.27), 0.5)
        self.assertTrue(self.res["t0"]["reproduced"])

    def test_exact_expectation_from_hit_counts(self):
        for sub, key in (("Eastern", "t1_east"), ("Western", "t1_west")):
            counts = self.res["hits_by_subspecies"][sub]
            e = -sum(c / (int(h) - 1) for h, c in counts.items())
            self.assertAlmostEqual(e, self.res[key]["r1"]["exact_expected"], places=9)
            self.assertEqual(sum(counts.values()), self.res[key]["n_bouts"])
            inf = sum(c for h, c in counts.items() if int(h) - 1 >= 3)
            self.assertEqual(inf, self.res[key]["n_informative"])
            # permutation null mean sits on the exact expectation
            r = self.res[key]["r1"]
            self.assertLess(abs(r["null_mean"] - r["exact_expected"]), 4 * r["null_sd"] / math.sqrt(r["B"]) + 1e-9)

    def test_length_only_prediction(self):
        t0 = self.res["t0"]
        e = self.res["t1_east"]["r1"]["exact_expected"] / self.res["n_east"]
        w = self.res["t1_west"]["r1"]["exact_expected"] / self.res["n_west"]
        self.assertAlmostEqual(e - w, t0["length_only_diff_L"], places=9)
        self.assertAlmostEqual(t0["naive"]["mean_a"] - t0["naive"]["mean_b"], t0["observed_diff_O"], places=9)
        self.assertAlmostEqual(t0["length_only_diff_L"] / t0["observed_diff_O"], t0["share_explained_F"], places=9)

    def test_three_hit_stratum_is_an_identity(self):
        for key in ("t1_east", "t1_west"):
            s = self.res[key]["strata"]["3 hits"]
            self.assertAlmostEqual(s["mean_r1"], -0.5, places=9)
            self.assertEqual(s["null_sd"], 0.0)
            self.assertEqual(s["p_low"], 1.0)

    def test_relabelling_counts(self):
        t2 = self.res["t2"]
        self.assertEqual(t2["community"]["n_relabel"], comb(t2["community"]["n_units"], t2["community"]["k_east"]))
        self.assertEqual(t2["population"]["n_relabel"], comb(t2["population"]["n_units"], t2["population"]["k_east"]))

    def test_verdicts_follow_rules(self):
        v = self.res["verdicts"]
        cal = self.res["calibration"]
        size = cal["C0"]["t1_east_reject"]
        pow20 = cal["C1_0.20"]["t1_east_reject"]
        t2pow = cal["C1_0.20"]["t2_reject"]
        self.assertEqual(v["size_C0"], size)
        self.assertEqual(v["power_eps_0.20"], pow20)
        self.assertEqual(v["t1_east"], dt.t1_verdict(size, self.res["t1_east"]["r1"]["p_low"], pow20))
        self.assertEqual(v["t1_west"], dt.t1_verdict(size, self.res["t1_west"]["r1"]["p_low"], pow20))
        self.assertEqual(v["t2"], dt.t2_verdict(self.res["t2"]["community"]["p_two"], t2pow))
        self.assertEqual(v["east_smoother_than_arrangement"], self.res["t1_east"]["r1"]["p_high"] <= 0.05)
        self.assertEqual(v["west_smoother_than_arrangement"], self.res["t1_west"]["r1"]["p_high"] <= 0.05)

    def test_predictions_and_brier(self):
        r = self.res
        cal = r["calibration"]
        F = r["t0"]["share_explained_F"]
        outcomes = {"Q1": r["t0"]["reproduced"],
                    "Q2": r["t0"]["observed_diff_O"] < 0 and F >= 0.5,
                    "Q3": r["verdicts"]["t1_east"] != "ALTERNATION_BEYOND_ARRANGEMENT",
                    "Q4": cal["C0"]["t1_east_reject"] <= 0.10,
                    "Q5": cal["C0"]["naive_reject"] >= 0.5,
                    "Q6": r["t2"]["community"]["p_two"] > 0.05,
                    "Q7": cal["C1_0.20"]["t1_east_reject"] >= 0.8}
        for q, o in outcomes.items():
            self.assertEqual(r["predictions"][q]["outcome"], bool(o), q)
            self.assertEqual(r["predictions"][q]["prior"], dt.PRIORS[q])
        brier = sum((dt.PRIORS[q] - float(o)) ** 2 for q, o in outcomes.items()) / len(outcomes)
        self.assertAlmostEqual(brier, r["brier"], places=12)

    def test_p_values_are_permutation_shaped(self):
        for key in ("t1_east", "t1_west"):
            for stat in ("r1", "npvi", "iso"):
                s = self.res[key][stat]
                self.assertGreaterEqual(s["p_low"] + s["p_high"], 1.0 + 1.0 / (s["B"] + 1) - 1e-12)
                self.assertGreaterEqual(s["p_low"], 1.0 / (s["B"] + 1) - 1e-12)


if __name__ == "__main__":
    unittest.main()
