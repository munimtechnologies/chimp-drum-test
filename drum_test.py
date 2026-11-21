#!/usr/bin/env python3
# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name.
"""chimp-drum-test: does eastern chimpanzee drumming 'alternation' survive a within-bout
permutation null?  Implements PREREG-DRUM.md exactly.

Usage: python drum_test.py --data-dir /data/drum --out-dir /out
Outputs: drum_results.json and RESULTS-DRUM.md in --out-dir.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
import time
import urllib.request
from itertools import combinations

import numpy as np

DATA_URL = "https://zenodo.org/api/records/15175482/files/drumming_long.csv/content"
DATA_NAME = "drumming_long.csv"
SEED = 20261121
B_MAIN = 9999
R_CAL = 200
B_CAL = 999
EPS = (0.10, 0.20, 0.30)
ISO_LO = 1.0 / 2.25
ISO_HI = 1.0 - 1.0 / 2.25
PAPER_T = 5.732
PAPER_DF = 337.27
EAST = "Eastern"
WEST = "Western"
PRIORS = {"Q1": 0.70, "Q2": 0.80, "Q3": 0.70, "Q4": 0.95, "Q5": 0.75, "Q6": 0.70, "Q7": 0.60}
STRATA = ("3 hits", "4 hits", "5-6 hits", "7+ hits")


# ---------------------------------------------------------------- statistics on rows
def r1_rows(M):
    """R's acf lag-1 estimate for every row of M (last axis = intervals)."""
    M = np.asarray(M, dtype=float)
    d = M - M.mean(axis=-1, keepdims=True)
    s = (d * d).sum(axis=-1)
    num = (d[..., :-1] * d[..., 1:]).sum(axis=-1)
    return num / s


def r1(x):
    return float(r1_rows(np.asarray(x, dtype=float)[None, :])[0])


def npvi_rows(M):
    """nPVI = 100/(n-1) * sum |x_k - x_k+1| / ((x_k + x_k+1)/2)."""
    M = np.asarray(M, dtype=float)
    a = M[..., :-1]
    b = M[..., 1:]
    return 100.0 * (np.abs(a - b) / ((a + b) / 2.0)).mean(axis=-1)


def iso_rows(M):
    """Number of adjacent ratios x_k/(x_k+x_k+1) in the isochrony bin (1/2.25, 1-1/2.25]."""
    M = np.asarray(M, dtype=float)
    a = M[..., :-1]
    b = M[..., 1:]
    r = a / (a + b)
    return ((r > ISO_LO) & (r <= ISO_HI)).sum(axis=-1)


def permute_rows(M, rng):
    """Independent uniform random permutation of the last axis of every row."""
    idx = rng.random(M.shape).argsort(axis=-1)
    return np.take_along_axis(M, idx, axis=-1)


def alternate_row(x, rng):
    """Strict alternation: smaller ceil(n/2) values at positions 0,2,4..., larger between."""
    s = np.sort(np.asarray(x, dtype=float))
    n = len(s)
    k = (n + 1) // 2
    small = rng.permutation(s[:k])
    large = rng.permutation(s[k:])
    out = np.empty(n)
    out[0::2] = small
    out[1::2] = large
    return out


# ---------------------------------------------------------------- Student t (no scipy)
def _betacf(a, b, x, itmax=500, eps=3e-14):
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_two_sided_p(t, df):
    if not (math.isfinite(t) and math.isfinite(df)) or df <= 0:
        return float("nan")
    return _betai(df / 2.0, 0.5, df / (df + t * t))


def welch(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    na, nb = len(a), len(b)
    ma, mb = float(a.mean()), float(b.mean())
    va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
    qa, qb = va / na, vb / nb
    se2 = qa + qb
    if se2 <= 0:
        return {"t": float("nan"), "df": float("nan"), "p": float("nan"),
                "mean_a": ma, "mean_b": mb, "n_a": na, "n_b": nb}
    t = (ma - mb) / math.sqrt(se2)
    df = se2 * se2 / (qa * qa / (na - 1) + qb * qb / (nb - 1))
    return {"t": t, "df": df, "p": t_two_sided_p(t, df),
            "mean_a": ma, "mean_b": mb, "n_a": na, "n_b": nb}


# ---------------------------------------------------------------- data
def fetch_data(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    path = os.path.join(data_dir, DATA_NAME)
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        with urllib.request.urlopen(DATA_URL, timeout=120) as r:
            blob = r.read()
        with open(path, "wb") as fh:
            fh.write(blob)
    with open(path, "rb") as fh:
        blob = fh.read()
    return path, hashlib.md5(blob).hexdigest(), len(blob)


def load_bouts(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    by, order = {}, []
    for row in rows:
        key = row["Drumming_bout"].strip()
        if key not in by:
            by[key] = []
            order.append(key)
        by[key].append(row)
    issues = {"meta_conflicts": 0, "hits_mismatch": 0, "index_gaps": 0}
    bouts = []
    for key in order:
        rs = by[key]
        metas = sorted(set((r["Subspecies"].strip(), r["Population"].strip(),
                            r["Pop_com_code"].strip(), r["Com_indiv_code"].strip()) for r in rs))
        if len(metas) > 1:
            issues["meta_conflicts"] += 1
        sub, pop, com, ind = metas[0]
        rs = sorted(rs, key=lambda r: int(float(r["IBI_i"])))
        idx = [int(float(r["IBI_i"])) for r in rs]
        if idx != list(range(1, len(idx) + 1)):
            issues["index_gaps"] += 1
        x = [float(r["IBI_ms"]) for r in rs]
        try:
            nh = int(float(rs[0]["N_hits"]))
        except (ValueError, KeyError):
            nh = -1
        if nh != len(x) + 1:
            issues["hits_mismatch"] += 1
        bouts.append({"id": key, "sub": sub, "pop": pop, "com": com, "ind": ind, "x": x})
    return bouts, issues, len(rows)


def usable(bouts):
    keep = []
    dropped = {"short": 0, "nonpositive": 0, "constant": 0}
    for b in bouts:
        x = np.asarray(b["x"], dtype=float)
        if len(x) < 2:
            dropped["short"] += 1
            continue
        if float(x.min()) <= 0.0:
            dropped["nonpositive"] += 1
            continue
        if float(((x - x.mean()) ** 2).sum()) <= 1e-12 * float((x * x).sum()):
            dropped["constant"] += 1
            continue
        keep.append(dict(b, x=x))
    return keep, dropped


def make_groups(bouts):
    g = {}
    for b in bouts:
        g.setdefault(len(b["x"]), []).append(np.asarray(b["x"], dtype=float))
    return {n: np.vstack(v) for n, v in sorted(g.items())}


def stratum(n):
    hits = n + 1
    if hits == 3:
        return "3 hits"
    if hits == 4:
        return "4 hits"
    if hits <= 6:
        return "5-6 hits"
    return "7+ hits"


# ---------------------------------------------------------------- permutation machinery
def obs_sums(groups):
    return {n: {"r1": float(r1_rows(M).sum()), "npvi": float(npvi_rows(M).sum()),
                "iso": float(iso_rows(M).sum())} for n, M in groups.items()}


def perm_sums(groups, rng, B, chunk=1000):
    out = {n: {"r1": np.empty(B), "npvi": np.empty(B), "iso": np.empty(B)} for n in groups}
    done = 0
    while done < B:
        c = min(chunk, B - done)
        for n, M in groups.items():
            P = permute_rows(np.broadcast_to(M, (c,) + M.shape).copy(), rng)
            out[n]["r1"][done:done + c] = r1_rows(P).sum(axis=-1)
            out[n]["npvi"][done:done + c] = npvi_rows(P).sum(axis=-1)
            out[n]["iso"][done:done + c] = iso_rows(P).sum(axis=-1)
        done += c
    return out


def agg(per, lengths, stat):
    total = 0
    for n in lengths:
        total = total + per[n][stat]
    return total


def p_low(null, obs):
    null = np.asarray(null, dtype=float)
    tol = 1e-9 * max(1.0, abs(float(obs)))
    return (1 + int((null <= obs + tol).sum())) / (len(null) + 1)


def p_high(null, obs):
    null = np.asarray(null, dtype=float)
    tol = 1e-9 * max(1.0, abs(float(obs)))
    return (1 + int((null >= obs - tol).sum())) / (len(null) + 1)


def summarise(null, obs):
    null = np.asarray(null, dtype=float)
    return {"obs": float(obs), "null_mean": float(null.mean()), "null_sd": float(null.std(ddof=1)),
            "null_min": float(null.min()), "null_max": float(null.max()),
            "p_low": p_low(null, obs), "p_high": p_high(null, obs), "B": int(len(null))}


def t1(bouts_sub, rng, B):
    groups = make_groups(bouts_sub)
    obs = obs_sums(groups)
    null = perm_sums(groups, rng, B)
    lengths = list(groups)
    n_bouts = int(sum(len(M) for M in groups.values()))
    n_inf = int(sum(len(M) for n, M in groups.items() if n >= 3))
    res = {"n_bouts": n_bouts, "n_informative": n_inf,
           "n_ratios": int(sum(len(M) * (n - 1) for n, M in groups.items()))}
    for stat in ("r1", "npvi", "iso"):
        res[stat] = summarise(agg(null, lengths, stat), agg(obs, lengths, stat))
    exp_r1 = float(sum(-len(M) / n for n, M in groups.items()))
    res["r1"]["exact_expected"] = exp_r1
    res["r1"]["excess_per_informative_bout"] = (
        (res["r1"]["obs"] - exp_r1) / n_inf if n_inf else 0.0)
    res["strata"] = {}
    for name in STRATA:
        ls = [n for n in lengths if stratum(n) == name]
        if not ls:
            continue
        s = summarise(agg(null, ls, "r1"), agg(obs, ls, "r1"))
        s["n_bouts"] = int(sum(len(groups[n]) for n in ls))
        s["exact_expected"] = float(sum(-len(groups[n]) / n for n in ls))
        s["mean_r1"] = s["obs"] / s["n_bouts"]
        res["strata"][name] = s
    return res


def per_bout_r1(bouts):
    return np.array([r1(b["x"]) for b in bouts], dtype=float)


def e_by_unit(bouts, unit):
    out = {}
    for b in bouts:
        n = len(b["x"])
        if n >= 3:
            out.setdefault(b[unit], []).append(r1(b["x"]) + 1.0 / n)
    return out


def raw_by_unit(bouts, unit):
    out = {}
    for b in bouts:
        if len(b["x"]) >= 3:
            out.setdefault(b[unit], []).append(r1(b["x"]))
    return out


def relabel_test(vals_by_unit, east_units):
    units = sorted(u for u in vals_by_unit if len(vals_by_unit[u]) > 0)
    sums = np.array([float(np.sum(vals_by_unit[u])) for u in units])
    cnts = np.array([float(len(vals_by_unit[u])) for u in units])
    k = sum(1 for u in units if u in east_units)
    res = {"n_units": len(units), "k_east": k}
    if k == 0 or k == len(units):
        res.update({"D": 0.0, "p_two": 1.0, "n_relabel": 1})
        return res
    tot_s, tot_c = float(sums.sum()), float(cnts.sum())

    def diff(sel):
        sel = list(sel)
        s = float(sums[sel].sum())
        c = float(cnts[sel].sum())
        return s / c - (tot_s - s) / (tot_c - c)

    obs_sel = tuple(i for i, u in enumerate(units) if u in east_units)
    d_obs = diff(obs_sel)
    ds = [diff(sel) for sel in combinations(range(len(units)), k)]
    tol = 1e-12
    p = sum(1 for d in ds if abs(d) >= abs(d_obs) - tol) / len(ds)
    res.update({"D": d_obs, "p_two": p, "n_relabel": len(ds)})
    return res


# ---------------------------------------------------------------- calibration worlds
def world_bouts(bouts, rng, eps):
    out = []
    for b in bouts:
        x = np.asarray(b["x"], dtype=float)
        if eps > 0 and b["sub"] == EAST and len(x) >= 3 and rng.random() < eps:
            y = alternate_row(x, rng)
        else:
            y = rng.permutation(x)
        out.append(dict(b, x=y))
    return out


def eval_world(wb, rng, B, east_comms):
    east = [b for b in wb if b["sub"] == EAST]
    west = [b for b in wb if b["sub"] == WEST]
    g = make_groups(east)
    obs = obs_sums(g)
    null = perm_sums(g, rng, B)
    L = list(g)
    pl = p_low(agg(null, L, "r1"), agg(obs, L, "r1"))
    w = welch(per_bout_r1(east), per_bout_r1(west))
    t2 = relabel_test(e_by_unit(wb, "com"), east_comms)
    return {"t1_p_low": pl, "naive_p": w["p"], "naive_t": w["t"], "t2_p": t2["p_two"]}


def calibrate(bouts, rng, R, B, eps_list, east_comms, log):
    cal = {"R": R, "B": B}
    worlds = [("C0", 0.0)] + [("C1_%.2f" % e, e) for e in eps_list]
    for name, eps in worlds:
        rows = []
        t0 = time.time()
        for _ in range(R):
            wb = world_bouts(bouts, rng, eps)
            rows.append(eval_world(wb, rng, B, east_comms))
        pl = np.array([r["t1_p_low"] for r in rows])
        npv = np.array([r["naive_p"] for r in rows])
        nt = np.array([r["naive_t"] for r in rows])
        t2p = np.array([r["t2_p"] for r in rows])
        cal[name] = {"eps": eps,
                     "t1_east_reject": float((pl <= 0.05).mean()),
                     "t2_reject": float((t2p <= 0.05).mean()),
                     "naive_reject": float((npv < 0.05).mean()),
                     "naive_mean_t": float(nt.mean())}
        log("calibration %s: t1 %.3f t2 %.3f naive %.3f (%.0fs)" % (
            name, cal[name]["t1_east_reject"], cal[name]["t2_reject"],
            cal[name]["naive_reject"], time.time() - t0))
    return cal


# ---------------------------------------------------------------- verdicts
def t1_verdict(size, p_lo, power20):
    if size > 0.10:
        return "CALIBRATION_FAILED"
    if p_lo <= 0.05:
        return "ALTERNATION_BEYOND_ARRANGEMENT"
    if power20 >= 0.8:
        return "NO_ALTERNATION_WITH_POWER"
    return "UNDERPOWERED"


def t2_verdict(p_two, power20):
    if p_two <= 0.05:
        return "DIFFERENCE_BEYOND_COMMUNITY"
    if power20 >= 0.8:
        return "NO_DIFFERENCE_WITH_POWER"
    return "NO_DIFFERENCE_UNDERPOWERED"


def run(bouts_all, B=B_MAIN, R=R_CAL, Bc=B_CAL, seed=SEED, eps_list=EPS, log=print):
    rng = np.random.default_rng(seed)
    bouts, dropped = usable(bouts_all)
    east = [b for b in bouts if b["sub"] == EAST]
    west = [b for b in bouts if b["sub"] == WEST]
    east_comms = set(b["com"] for b in east)
    east_pops = set(b["pop"] for b in east)
    res = {"n_bouts_total": len(bouts_all), "n_usable": len(bouts), "dropped": dropped,
           "n_east": len(east), "n_west": len(west),
           "n_individuals": len(set(b["ind"] for b in bouts)),
           "communities": {}, "hits_by_subspecies": {}}
    for b in bouts:
        c = res["communities"].setdefault(b["com"], {"subspecies": b["sub"], "population": b["pop"],
                                                     "bouts": 0, "informative": 0})
        c["bouts"] += 1
        c["informative"] += int(len(b["x"]) >= 3)
        h = res["hits_by_subspecies"].setdefault(b["sub"], {})
        key = str(len(b["x"]) + 1)
        h[key] = h.get(key, 0) + 1
    for sub in res["hits_by_subspecies"]:
        res["hits_by_subspecies"][sub] = dict(sorted(res["hits_by_subspecies"][sub].items(),
                                                     key=lambda kv: int(kv[0])))
    # T0
    rE, rW = per_bout_r1(east), per_bout_r1(west)
    nE = np.array([len(b["x"]) for b in east], dtype=float)
    nW = np.array([len(b["x"]) for b in west], dtype=float)
    naive = welch(rE, rW)
    L = float(np.mean(-1.0 / nE) - np.mean(-1.0 / nW))
    O = float(rE.mean() - rW.mean())
    long_e = [b for b in east if len(b["x"]) >= 4]
    long_w = [b for b in west if len(b["x"]) >= 4]
    res["t0"] = {"naive": naive,
                 "reproduced": bool(abs(abs(naive["t"]) - PAPER_T) <= 0.01
                                    and abs(naive["df"] - PAPER_DF) <= 0.5),
                 "paper_t": PAPER_T, "paper_df": PAPER_DF,
                 "observed_diff_O": O, "length_only_diff_L": L,
                 "share_explained_F": (L / O) if O != 0 else float("nan"),
                 "corrected": welch(rE + 1.0 / nE, rW + 1.0 / nW),
                 "naive_5plus_hits": (welch(per_bout_r1(long_e), per_bout_r1(long_w))
                                      if len(long_e) > 1 and len(long_w) > 1 else None)}
    log("T0 naive t %.3f df %.2f; O %.4f L %.4f" % (naive["t"], naive["df"], O, L))
    # T1
    t_start = time.time()
    res["t1_east"] = t1(east, rng, B)
    res["t1_west"] = t1(west, rng, B)
    log("T1 east r1 obs %.4f exact E %.4f p_low %.4f (%.0fs)" % (
        res["t1_east"]["r1"]["obs"], res["t1_east"]["r1"]["exact_expected"],
        res["t1_east"]["r1"]["p_low"], time.time() - t_start))
    # T2
    res["t2"] = {"community": relabel_test(e_by_unit(bouts, "com"), east_comms),
                 "population": relabel_test(e_by_unit(bouts, "pop"), east_pops),
                 "community_raw_r1": relabel_test(raw_by_unit(bouts, "com"), east_comms)}
    # calibration
    cal = calibrate(bouts, rng, R, Bc, eps_list, east_comms, log)
    res["calibration"] = cal
    key20 = "C1_%.2f" % 0.20
    pow20 = cal[key20]["t1_east_reject"] if key20 in cal else 0.0
    t2pow20 = cal[key20]["t2_reject"] if key20 in cal else 0.0
    size = cal["C0"]["t1_east_reject"]
    v1 = t1_verdict(size, res["t1_east"]["r1"]["p_low"], pow20)
    v1w = t1_verdict(size, res["t1_west"]["r1"]["p_low"], pow20)
    v2 = t2_verdict(res["t2"]["community"]["p_two"], t2pow20)
    res["verdicts"] = {"t1_east": v1, "t1_west": v1w, "t2": v2,
                       "east_smoother_than_arrangement": bool(res["t1_east"]["r1"]["p_high"] <= 0.05),
                       "west_smoother_than_arrangement": bool(res["t1_west"]["r1"]["p_high"] <= 0.05),
                       "power_eps_0.20": pow20, "t2_power_eps_0.20": t2pow20, "size_C0": size}
    F = res["t0"]["share_explained_F"]
    outcomes = {"Q1": res["t0"]["reproduced"],
                "Q2": bool(O < 0 and math.isfinite(F) and F >= 0.5),
                "Q3": v1 != "ALTERNATION_BEYOND_ARRANGEMENT",
                "Q4": bool(size <= 0.10),
                "Q5": bool(cal["C0"]["naive_reject"] >= 0.5),
                "Q6": bool(res["t2"]["community"]["p_two"] > 0.05),
                "Q7": bool(pow20 >= 0.8)}
    res["predictions"] = {q: {"prior": PRIORS[q], "outcome": outcomes[q]} for q in PRIORS}
    res["brier"] = float(np.mean([(PRIORS[q] - float(outcomes[q])) ** 2 for q in PRIORS]))
    res["settings"] = {"seed": seed, "B": B, "R": R, "B_cal": Bc, "eps": list(eps_list),
                       "iso_bin": [ISO_LO, ISO_HI]}
    return res


# ---------------------------------------------------------------- output
def _np_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o).__name__)


def to_json(res):
    return json.dumps(res, indent=1, sort_keys=True, default=_np_default)


def render(res):
    v = res["verdicts"]
    t0 = res["t0"]
    L = ["# RESULTS-DRUM: chimpanzee drumming alternation under a within-bout permutation null", "",
         "Rendered by drum_test.py from drum_results.json (pre-registration PREREG-DRUM.md).",
         "Made with AI agents working in MV2's name (MV2, Munim, Inc.); not yet checked by a human expert.",
         "Data: Eleuteri et al. 2025 Current Biology, Zenodo 15175482 (CC BY 4.0).", "",
         "## Verdicts", "",
         "- T1 East (alternation beyond arrangement): **%s**" % v["t1_east"],
         "- T1 West: **%s**" % v["t1_west"],
         "- T2 (subspecies difference beyond community): **%s**" % v["t2"],
         "- East smoother than arrangement: %s; West: %s" % (
             v["east_smoother_than_arrangement"], v["west_smoother_than_arrangement"]),
         "- C0 size %.3f; power at eps 0.20: T1 %.3f, T2 %.3f" % (
             v["size_C0"], v["power_eps_0.20"], v["t2_power_eps_0.20"]), "",
         "## T0: the published comparison and what bout length alone predicts", "",
         "| quantity | value |", "|---|---|",
         "| usable bouts (East, West) | %d, %d |" % (res["n_east"], res["n_west"]),
         "| naive Welch t, df, p | %.3f, %.2f, %.3g |" % (t0["naive"]["t"], t0["naive"]["df"],
                                                       t0["naive"]["p"]),
         "| paper t, df | %.3f, %.2f (reproduced: %s) |" % (t0["paper_t"], t0["paper_df"],
                                                          t0["reproduced"]),
         "| mean r1 East, West | %.4f, %.4f |" % (t0["naive"]["mean_a"], t0["naive"]["mean_b"]),
         "| observed difference O | %.4f |" % t0["observed_diff_O"],
         "| bout-length-only prediction L | %.4f |" % t0["length_only_diff_L"],
         "| share explained F = L/O | %.3f |" % t0["share_explained_F"],
         "| corrected Welch t on r1 + 1/n, p | %.3f, %.3g |" % (t0["corrected"]["t"],
                                                              t0["corrected"]["p"])]
    if t0["naive_5plus_hits"]:
        L.append("| naive Welch t, bouts with >= 5 hits | %.3f (p %.3g) |" % (
            t0["naive_5plus_hits"]["t"], t0["naive_5plus_hits"]["p"]))
    L += ["", "## T1: lag-one autocorrelation against each bout's own intervals in random order", "",
          "| group | bouts | informative | sum r1 | exact E | null mean | p_low | p_high |",
          "|---|---|---|---|---|---|---|---|"]
    for name, key in (("East", "t1_east"), ("West", "t1_west")):
        t = res[key]
        L.append("| %s | %d | %d | %.4f | %.4f | %.4f | %.4f | %.4f |" % (
            name, t["n_bouts"], t["n_informative"], t["r1"]["obs"], t["r1"]["exact_expected"],
            t["r1"]["null_mean"], t["r1"]["p_low"], t["r1"]["p_high"]))
    L += ["", "| group | stratum | bouts | mean r1 | exact E per bout | p_low | p_high |",
          "|---|---|---|---|---|---|---|"]
    for name, key in (("East", "t1_east"), ("West", "t1_west")):
        for s_name in STRATA:
            s = res[key]["strata"].get(s_name)
            if s:
                L.append("| %s | %s | %d | %.4f | %.4f | %.4f | %.4f |" % (
                    name, s_name, s["n_bouts"], s["mean_r1"], s["exact_expected"] / s["n_bouts"],
                    s["p_low"], s["p_high"]))
    L += ["", "Secondary (same permutations):", "",
          "| group | sum nPVI | null mean | p_high | isochronous ratios | null mean | p_low | p_high |",
          "|---|---|---|---|---|---|---|---|"]
    for name, key in (("East", "t1_east"), ("West", "t1_west")):
        t = res[key]
        L.append("| %s | %.1f | %.1f | %.4f | %d of %d | %.1f | %.4f | %.4f |" % (
            name, t["npvi"]["obs"], t["npvi"]["null_mean"], t["npvi"]["p_high"],
            int(round(t["iso"]["obs"])), t["n_ratios"], t["iso"]["null_mean"],
            t["iso"]["p_low"], t["iso"]["p_high"]))
    t2 = res["t2"]
    L += ["", "## T2: subspecies difference with communities as units", "",
          "| test | units (East) | D | relabellings | p_two |", "|---|---|---|---|---|"]
    for name, key in (("excess r1, communities", "community"), ("excess r1, populations", "population"),
                      ("raw r1, communities", "community_raw_r1")):
        t = t2[key]
        L.append("| %s | %d (%d) | %.4f | %d | %.4f |" % (name, t["n_units"], t["k_east"], t["D"],
                                                        t["n_relabel"], t["p_two"]))
    cal = res["calibration"]
    L += ["", "## Calibration (R = %d worlds, B = %d)" % (cal["R"], cal["B"]), "",
          "| world | T1 East reject | T2 reject | naive Welch reject | naive mean t |",
          "|---|---|---|---|---|"]
    for k in sorted(k for k in cal if k.startswith("C")):
        c = cal[k]
        L.append("| %s | %.3f | %.3f | %.3f | %.3f |" % (k, c["t1_east_reject"], c["t2_reject"],
                                                       c["naive_reject"], c["naive_mean_t"]))
    L += ["", "## Predictions", "", "| id | prior | outcome |", "|---|---|---|"]
    for q in sorted(res["predictions"]):
        p = res["predictions"][q]
        L.append("| %s | %.2f | %s |" % (q, p["prior"], p["outcome"]))
    L += ["", "Brier score %.3f." % res["brier"], ""]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--quick", action="store_true", help="small B and R (smoke test only)")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    path, md5, size = fetch_data(a.data_dir)
    print("data %s md5 %s bytes %d" % (DATA_NAME, md5, size), flush=True)
    bouts, issues, n_rows = load_bouts(path)
    print("rows %d bouts %d issues %s" % (n_rows, len(bouts), json.dumps(issues)), flush=True)
    kw = {"B": 199, "R": 10, "Bc": 99} if a.quick else {}
    t0 = time.time()
    res = run(bouts, log=lambda s: print(s, flush=True), **kw)
    res["data"] = {"url": DATA_URL, "md5": md5, "bytes": size, "rows": n_rows, "issues": issues}
    res["quick"] = bool(a.quick)
    res["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(a.out_dir, "drum_results.json"), "w", encoding="utf-8") as fh:
        fh.write(to_json(res))
    with open(os.path.join(a.out_dir, "RESULTS-DRUM.md"), "w", encoding="utf-8") as fh:
        fh.write(render(res))
    print(json.dumps({"verdicts": res["verdicts"], "brier": res["brier"]}, default=_np_default),
          flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
