#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
"""POST-HOC diagnostic, v2 (2026-12-31). Expectations and the decision rule are in
findings/2026-12-31-cause-v1-failed.md, written before this version ran.

Job eruption-seasonality-strict-v1 found that the November-March excess in precisely dated
GVP eruption onsets is flat from 1800 to 1999 (RR 1.153, 1.163, 1.129) and gone in 2000-2025
(RR 0.974). v1 of this script never ran: a unit test held a hand-computed interval that was
wrong (the code was right). v2 also fixes the winter window. v1 used calendar months, but the
graded code (seasonality.py) uses a mean-year fraction window that leaves out 31 March in leap
years (3 onsets in 2000-2025, 1 each in 1900-49 and 1950-99), so v1's gate would have failed.
v2 uses the graded window by default and repeats the key checks with calendar months.

  G0  gate: our RR equals calib.summarize's RR on every era (graded window), and our calendar-month
      winter count equals calib's month counts.
  A1  models over 1800-2025: constant, linear trend in year, step at 2000, trend + step (AIC).
      Breakpoint scan 1900-2015 with a permutation p for the maximum.
  A2  cluster (by volcano) bootstrap: 95% CI for each era's RR; joint bootstrap for the
      2000-25 / 1800-1999 ratio; bootstrap of the 1800-1999 trend slope (the fade test).
  A3  evidence method: 'Observations: Reported' vs instrumental (satellite, seismic, ...).
  A4  same volcanoes: volcanoes with precise onsets in both periods.
  A5  composition: tropical vs extratropical, VEI 0-1 vs 2+, top-10 volcanoes removed.
  A6  25-year bins 1800-2025 and decades 1950-2025.
  A7  Kilauea (GVP 332010) alone.
  ORDER  MV2's question: does the drop survive in eyewitness-reported onsets only AND at the
      same volcanoes? A check passes when the 2000-25 / 1800-1999 ratio is <= 0.90 and fewer than
      5% of volcano-cluster joint-bootstrap resamples reach a ratio >= 1. SURVIVES only if both
      checks pass under both windows (graded fraction window and calendar months).
  PLOT era RR with cluster-bootstrap CIs and the 25-year/decade series (PNG + SVG).
Nothing here changes the graded v0.1.0 results.
"""
import argparse
import calendar
import json
import math
import os
import sys

import numpy as np

WIN_MONTHS = (11, 12, 1, 2, 3)
MEAN_YEAR = 365.25
WIN_START = 304.25 / MEAN_YEAR   # 1 November on a mean year (as in seasonality.py)
WIN_END = 90.25 / MEAN_YEAR      # 1 April on a mean year (as in seasonality.py)
WIN_DAYS = 151.25            # Nov 30 + Dec 31 + Jan 31 + Feb 28.25 + Mar 31
K_DAYS = 214.0 / WIN_DAYS    # rest-of-year days / winter days
P0 = WIN_DAYS / MEAN_YEAR    # winter share expected with no season
ERAS = [(1700, 1799), (1800, 1899), (1900, 1949), (1950, 1999), (2000, 2025)]
KILAUEA = 332010
WINDOW = {"mode": "fraction"}  # "fraction" = graded seasonality.py window; "month" = calendar Nov-Mar
PASS_RATIO = 0.90
PASS_SHARE = 0.05


def strict(e):
    return not e["mod"] and (e["day_unc"] is None or e["day_unc"] <= 15)


def year_fraction(d):
    n = 366 if calendar.isleap(d.year) else 365
    return (d.timetuple().tm_yday - 0.5) / n


def is_winter(e, mode=None):
    mode = mode or WINDOW["mode"]
    if mode == "month":
        return e["date"].month in WIN_MONTHS
    f = year_fraction(e["date"]) % 1.0
    return f >= WIN_START or f < WIN_END


def rr_from_counts(w, n):
    nw = n - w
    if w <= 0 or nw <= 0:
        return float("nan")
    return (w / nw) * K_DAYS


def poisson_ci(w, n, z=1.96):
    nw = n - w
    if w <= 0 or nw <= 0:
        return (float("nan"), float("nan"))
    rr = rr_from_counts(w, n)
    se = math.sqrt(1.0 / w + 1.0 / nw)
    return (rr * math.exp(-z * se), rr * math.exp(z * se))


def counts(sample):
    return sum(1 for e in sample if is_winter(e)), len(sample)


def method_class(method):
    m = (method or "").strip()
    if m == "Observations: Reported":
        return "reported"
    if m.startswith("Observations:"):
        return "instrumental"
    return "other"


def per_volcano(sample):
    by = {}
    for e in sample:
        c = by.setdefault(e["volcano"], [0, 0])
        c[0] += 1 if is_winter(e) else 0
        c[1] += 1
    return by


def cluster_boot_ci(sample, rng, B=2000):
    arr = np.array(list(per_volcano(sample).values()), dtype=float)
    if len(arr) < 2:
        return (float("nan"), float("nan"))
    idx = rng.integers(0, len(arr), size=(B, len(arr)))
    W = arr[idx, 0].sum(axis=1)
    N = arr[idx, 1].sum(axis=1)
    NW = N - W
    ok = (W > 0) & (NW > 0)
    rr = (W[ok] / NW[ok]) * K_DAYS
    return (float(np.percentile(rr, 2.5)), float(np.percentile(rr, 97.5)))


def joint_boot_ratio(pre, post, rng, B=4000):
    """Resample volcanoes jointly (each carries its pre and post counts).
    Returns (ratio, ci_lo, ci_hi, share of resamples with ratio >= 1)."""
    a, b = per_volcano(pre), per_volcano(post)
    vols = sorted(set(a) | set(b))
    M = np.array([a.get(v, [0, 0]) + b.get(v, [0, 0]) for v in vols], dtype=float)
    idx = rng.integers(0, len(M), size=(B, len(M)))
    S = M[idx].sum(axis=1)  # columns: w_pre, n_pre, w_post, n_post
    ok = (S[:, 0] > 0) & (S[:, 1] - S[:, 0] > 0) & (S[:, 2] > 0) & (S[:, 3] - S[:, 2] > 0)
    S = S[ok]
    ratio_b = (S[:, 2] / (S[:, 3] - S[:, 2])) / (S[:, 0] / (S[:, 1] - S[:, 0]))
    w1, n1 = counts(pre)
    w2, n2 = counts(post)
    ratio = rr_from_counts(w2, n2) / rr_from_counts(w1, n1)
    return (ratio, float(np.percentile(ratio_b, 2.5)), float(np.percentile(ratio_b, 97.5)),
            float(np.mean(ratio_b >= 1.0)))


def fit_logit(X, y, iters=100):
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1.0 / (1.0 + np.exp(-(X @ beta)))
        g = X.T @ (y - p)
        H = (X * (p * (1 - p))[:, None]).T @ X
        step = np.linalg.solve(H, g)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-10:
            break
    p = np.clip(1.0 / (1.0 + np.exp(-(X @ beta))), 1e-12, 1 - 1e-12)
    ll = float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
    return beta, ll


def binom_ll(k, n):
    if n <= 0:
        return 0.0
    out = 0.0
    if k > 0:
        out += k * math.log(k / n)
    if n - k > 0:
        out += (n - k) * math.log((n - k) / n)
    return out


def scan_llr(years, y, cuts):
    """LLR of a two-rate step at each cut (onsets with year >= cut are 'after') vs one rate."""
    order = np.argsort(years, kind="stable")
    ys = np.asarray(years)[order]
    yy = np.asarray(y, dtype=float)[order]
    cw = np.concatenate([[0.0], np.cumsum(yy)])
    n, k = len(yy), cw[-1]
    l0 = binom_ll(k, n)
    out = []
    for c in cuts:
        i = int(np.searchsorted(ys, c, side="left"))
        k1 = cw[i]
        out.append(binom_ll(k1, i) + binom_ll(k - k1, n - i) - l0)
    return np.array(out)


def models(sample, break_year=2000):
    years = np.array([e["date"].year for e in sample], dtype=float)
    y = np.array([1.0 if is_winter(e) else 0.0 for e in sample])
    t = (years - 1900.0) / 100.0
    step = (years >= break_year).astype(float)
    one = np.ones_like(t)
    res = {}
    for name, X in (("constant", np.column_stack([one])),
                    ("trend", np.column_stack([one, t])),
                    ("step2000", np.column_stack([one, step])),
                    ("trend+step2000", np.column_stack([one, t, step]))):
        beta, ll = fit_logit(X, y)
        res[name] = {"k": X.shape[1], "ll": ll, "aic": 2 * X.shape[1] - 2 * ll,
                     "beta": [float(b) for b in beta]}
    return res


def trend_slope_boot(sample, rng, B=1000):
    """Logit slope of winter share per century, with a volcano-cluster bootstrap CI."""
    years = np.array([e["date"].year for e in sample], dtype=float)
    y = np.array([1.0 if is_winter(e) else 0.0 for e in sample])
    vol = np.array([e["volcano"] for e in sample])
    t = (years - 1900.0) / 100.0
    X = np.column_stack([np.ones_like(t), t])
    beta, _ = fit_logit(X, y)
    uv = np.unique(vol)
    rows_by = {v: np.where(vol == v)[0] for v in uv}
    bs = []
    for _ in range(B):
        pick = rng.choice(uv, size=len(uv), replace=True)
        ii = np.concatenate([rows_by[v] for v in pick])
        if len(np.unique(y[ii])) < 2:
            continue
        b, _ = fit_logit(X[ii], y[ii])
        bs.append(b[1])
    bs = np.array(bs)
    return float(beta[1]), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), float(np.mean(bs <= 0))


def row(name, sample, rng=None):
    w, n = counts(sample)
    lo, hi = poisson_ci(w, n)
    r = {"name": name, "n": n, "W": w, "volcanoes": len(per_volcano(sample)),
         "RR": rr_from_counts(w, n), "ci_poisson": [lo, hi], "window": WINDOW["mode"]}
    if rng is not None and n >= 10:
        r["ci_cluster_boot"] = list(cluster_boot_ci(sample, rng))
    months = [0] * 12
    for e in sample:
        months[e["date"].month - 1] += 1
    r["months"] = months
    return r


def fmt(r):
    s = "%-46s n=%5d W=%5d volc=%4d RR=%.3f poisson95=[%.3f, %.3f]" % (
        r["name"], r["n"], r["W"], r["volcanoes"], r["RR"], r["ci_poisson"][0], r["ci_poisson"][1])
    if "ci_cluster_boot" in r:
        s += " boot95=[%.3f, %.3f]" % tuple(r["ci_cluster_boot"])
    return s


def _check(name, pre, post, rng):
    ratio, lo, hi, share = joint_boot_ratio(pre, post, rng)
    return {"name": name, "pre": row(name + " 1800-1999", pre, rng), "post": row(name + " 2000-2025", post, rng),
            "ratio": ratio, "boot95": [lo, hi], "share_ge_1": share,
            "pass": bool(ratio <= PASS_RATIO and share < PASS_SHARE)}


def order_check(st, rng):
    """MV2's question under the current WINDOW mode. st: strict onsets with 'mclass'."""
    def span(lo, hi, src):
        return [e for e in src if lo <= e["date"].year <= hi]
    pre_all, post_all = span(1800, 1999, st), span(2000, 2025, st)
    rep = [e for e in st if e["mclass"] == "reported"]
    pre_rep, post_rep = span(1800, 1999, rep), span(2000, 2025, rep)
    both = set(e["volcano"] for e in pre_all) & set(e["volcano"] for e in post_all)
    both_rep = set(e["volcano"] for e in pre_rep) & set(e["volcano"] for e in post_rep)
    res = {"window": WINDOW["mode"],
           "reported_only": _check("reported only", pre_rep, post_rep, rng),
           "same_volcanoes": _check("same volcanoes", [e for e in pre_all if e["volcano"] in both],
                                    [e for e in post_all if e["volcano"] in both], rng),
           "reported_same_volcanoes": _check("reported, same volcanoes",
                                             [e for e in pre_rep if e["volcano"] in both_rep],
                                             [e for e in post_rep if e["volcano"] in both_rep], rng)}
    res["same_volcanoes"]["n_volcanoes"] = len(both)
    res["reported_same_volcanoes"]["n_volcanoes"] = len(both_rep)
    res["survives"] = bool(res["reported_only"]["pass"] and res["same_volcanoes"]["pass"])
    return res


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        o = float(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def make_plot(out_dir, era_rows, bins, decades, log):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # plot is a convenience; results do not depend on it
        log("PLOT skipped: %r" % (e,))
        return
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
    xs = np.arange(len(era_rows))
    rr = [r["RR"] for r in era_rows]
    lo = [r.get("ci_cluster_boot", r["ci_poisson"])[0] for r in era_rows]
    hi = [r.get("ci_cluster_boot", r["ci_poisson"])[1] for r in era_rows]
    a1.errorbar(xs, rr, yerr=[np.array(rr) - np.array(lo), np.array(hi) - np.array(rr)], fmt="o",
                color="#2c7fb8", capsize=4, label="precisely dated onsets (95% volcano-bootstrap CI)")
    a1.axhline(1.0, color="#555", ls="--", lw=1, label="no season")
    a1.axhline(1.18, color="#c0392b", ls=":", lw=1.2, label="Mason et al. 2004 (up to +18%)")
    a1.set_xticks(xs)
    a1.set_xticklabels(["%s\nn=%d" % (r["name"].split()[1], r["n"]) for r in era_rows], fontsize=8)
    a1.set_ylabel("rate ratio, Nov-Mar vs rest of year")
    a1.set_title("By era")
    a1.legend(fontsize=7, loc="lower left")
    for series, col, lab in ((bins, "#2c7fb8", "25-year bins"), (decades, "#e67e22", "decades 1950-2025")):
        mid = [(r["lo"] + r["hi"]) / 2.0 for r in series]
        a2.plot(mid, [r["RR"] for r in series], "o-", color=col, label=lab)
        a2.fill_between(mid, [r["ci_poisson"][0] for r in series], [r["ci_poisson"][1] for r in series],
                        color=col, alpha=0.15)
    a2.axhline(1.0, color="#555", ls="--", lw=1)
    a2.axhline(1.18, color="#c0392b", ls=":", lw=1.2)
    a2.axvline(2000, color="#999", ls=":", lw=1)
    a2.set_xlabel("year (bin midpoint)")
    a2.set_title("Through time (bands: 95% Poisson CI)")
    a2.legend(fontsize=7)
    fig.suptitle("November-March excess in precisely dated GVP eruption onsets (post-hoc)", fontsize=11)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out_dir, "cause_plot.%s" % ext), dpi=150)
    log("PLOT wrote cause_plot.png and cause_plot.svg")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--seed", type=int, default=20261231)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    logf = open(os.path.join(a.out_dir, "cause.log"), "a")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    import seasonality as S  # fetched from the public repo in the job's setup step
    import calib as C

    WINDOW["mode"] = "fraction"
    rng = np.random.default_rng(a.seed)
    log("cause v2 POST-HOC diagnostic; decision rule written before the run (findings/2026-12-31-cause-v1-failed.md)")
    rows, meta = S.download_gvp(a.out_dir, log)
    if rows is None:
        log("REFUSED DATA-UNAVAILABLE")
        return 4
    log("DATA sha256 %s (strict-v1 used b7074b5da36e086a9b52c1991568c5dbcd05378885f8164091c02afbd74cb2e9)" % meta.get("sha256"))
    method_by_eruption = {}
    for r in rows:
        num = S.to_int(r.get("Eruption_Number"))
        if num is not None:
            method_by_eruption[num] = str(r.get("StartEvidenceMethod") or "").strip()
    allx = S.eruptions(rows)
    kil = [e for e in allx if e["volcano"] == KILAUEA and e["lon"] is not None]
    if kil and abs(kil[0]["lon"] + 155.3) > 1.0 and abs(kil[0]["lat"] + 155.3) < 1.0:
        for e in allx:
            e["lon"], e["lat"] = e["lat"], e["lon"]
    for e in allx:
        e["method"] = method_by_eruption.get(e["eruption"], "")
        e["mclass"] = method_class(e["method"])
    st = [e for e in allx if e["lat"] is not None and strict(e) and 1700 <= e["date"].year <= 2025]
    out = {"label": "POST-HOC DIAGNOSTIC v2; graded results unchanged", "data": meta, "gate": {}, "eras": [],
           "models": {}, "scan": {}, "step": {}, "fade": {}, "method": [], "same_volcanoes": [],
           "composition": [], "bins25": [], "decades": [], "kilauea": {}, "order": {}}

    def era(lo, hi, sample=None):
        src = st if sample is None else sample
        return [e for e in src if lo <= e["date"].year <= hi]

    # G0 gate (graded window) + calendar-month cross-check
    ok_all = True
    for i, (lo, hi) in enumerate(ERAS):
        smp = era(lo, hi)
        ours = rr_from_counts(*counts(smp))
        theirs_res = C.summarize("gate %d-%d" % (lo, hi), smp, 777000 + i)
        theirs = theirs_res["RR"]
        ok = abs(ours - theirs) < 1e-9
        wm_ours = sum(1 for e in smp if is_winter(e, "month"))
        wm_calib = sum(theirs_res["months"][k] for k in (0, 1, 2, 10, 11))
        ok_m = wm_ours == wm_calib
        leap31 = sum(1 for e in smp if e["date"].month == 3 and e["date"].day == 31 and calendar.isleap(e["date"].year))
        ok_all = ok_all and ok and ok_m
        out["gate"]["%d-%d" % (lo, hi)] = {"ours": ours, "calib": theirs, "ok": ok, "W_month_ours": wm_ours,
                                           "W_month_calib": wm_calib, "ok_month": ok_m, "leap_mar31": leap31}
        log("G0 %d-%d ours %.6f calib %.6f %s; calendar-month W ours %d calib %d %s; leap-year 31 Mar onsets %d"
            % (lo, hi, ours, theirs, "PASS" if ok else "FAIL", wm_ours, wm_calib, "PASS" if ok_m else "FAIL", leap31))
    out["gate"]["all_pass"] = ok_all
    log("G0 %s" % ("PASS" if ok_all else "FAIL (read results with care: definitions differ)"))

    # Eras with cluster-bootstrap CIs
    era_rows = []
    for lo, hi in ERAS:
        r = row("strict %d-%d" % (lo, hi), era(lo, hi), rng)
        era_rows.append(r)
        log("ERA " + fmt(r))
    out["eras"] = era_rows
    pre, post = era(1800, 1999), era(2000, 2025)
    r = row("strict 1800-1999", pre, rng)
    out["eras_pooled_1800_1999"] = r
    log("ERA " + fmt(r))
    # Contemporary event reporting (Smithsonian CSLP from 1968, SEAN from 1975, GVN Bulletin from 1990)
    # vs older records compiled from the literature
    out["eras_reporting"] = []
    for lo_, hi_ in ((1800, 1967), (1968, 1999), (1990, 1999)):
        r = row("strict %d-%d" % (lo_, hi_), era(lo_, hi_), rng)
        out["eras_reporting"].append(r)
        log("ERA " + fmt(r))

    # A1 models + scan
    smp = era(1800, 2025)
    out["models"]["1800-2025"] = models(smp)
    out["models"]["1700-2025"] = models(era(1700, 2025))
    for span, res in out["models"].items():
        for name, m in res.items():
            log("A1 %s %-15s ll=%.2f aic=%.2f beta=%s" % (span, name, m["ll"], m["aic"], ["%.4f" % b for b in m["beta"]]))
    cuts = list(range(1900, 2016))
    years = np.array([e["date"].year for e in smp])
    y = np.array([1.0 if is_winter(e) else 0.0 for e in smp])
    llr = scan_llr(years, y, cuts)
    best = int(np.argmax(llr))
    perm_max = []
    for _ in range(1000):
        perm_max.append(float(np.max(scan_llr(years, rng.permutation(y), cuts))))
    p_scan = (1 + sum(1 for v in perm_max if v >= llr[best])) / 1001.0
    out["scan"] = {"cuts": cuts, "llr": [float(v) for v in llr], "best_cut": cuts[best], "best_llr": float(llr[best]),
                   "llr_at_2000": float(llr[cuts.index(2000)]), "p_perm_max": p_scan,
                   "note": "onset-level permutation of the winter flag across years; ignores clustering"}
    log("A1 scan best cut %d llr %.3f (llr at 2000 %.3f); permutation p for the max over 1900-2015: %.4f"
        % (cuts[best], llr[best], llr[cuts.index(2000)], p_scan))

    # A2 step and fade
    ratio, lo, hi, p_ge1 = joint_boot_ratio(pre, post, rng)
    out["step"]["2000-25 vs 1800-1999"] = {"ratio": ratio, "boot95": [lo, hi], "share_ge_1": p_ge1}
    log("A2 step 2000-25/1800-1999 ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f" % (ratio, lo, hi, p_ge1))
    ratio, lo, hi, p_ge1 = joint_boot_ratio(era(1950, 1999), post, rng)
    out["step"]["2000-25 vs 1950-1999"] = {"ratio": ratio, "boot95": [lo, hi], "share_ge_1": p_ge1}
    log("A2 step 2000-25/1950-1999 ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f" % (ratio, lo, hi, p_ge1))
    ratio, lo, hi, p_ge1 = joint_boot_ratio(era(1800, 1899), era(1950, 1999), rng)
    out["step"]["1950-99 vs 1800-1899"] = {"ratio": ratio, "boot95": [lo, hi], "share_ge_1": p_ge1}
    log("A2 fade 1950-99/1800-1899 ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f" % (ratio, lo, hi, p_ge1))
    for span in ((1800, 1999), (1700, 1999)):
        b, blo, bhi, p_le0 = trend_slope_boot(era(*span), rng)
        out["fade"]["%d-%d" % span] = {"logit_slope_per_century": b, "boot95": [blo, bhi], "share_le_0": p_le0,
                                       "note": "eyewitness fade predicts a negative slope (excess shrinking toward 1999)"}
        log("A2 fade trend %d-%d logit slope/century %.4f boot95 [%.4f, %.4f] share<=0 %.3f" % (span + (b, blo, bhi, p_le0)))

    # A3 evidence method
    for lo_, hi_ in ((1800, 1949), (1950, 1999), (2000, 2025)):
        for cls in ("reported", "instrumental", "other"):
            smp_c = [e for e in era(lo_, hi_) if e["mclass"] == cls]
            if not smp_c:
                continue
            r = row("method %s %d-%d" % (cls, lo_, hi_), smp_c, rng)
            out["method"].append(r)
            log("A3 " + fmt(r))
    meth_counts = {}
    for e in post:
        meth_counts[e["method"] or "(blank)"] = meth_counts.get(e["method"] or "(blank)", 0) + 1
    out["method_counts_2000_2025"] = meth_counts
    log("A3 methods 2000-2025: %s" % json.dumps(meth_counts, sort_keys=True))

    # A4 same volcanoes
    for (alo, ahi) in ((1800, 1999), (1950, 1999)):
        a_s = era(alo, ahi)
        both = set(e["volcano"] for e in a_s) & set(e["volcano"] for e in post)
        ra = row("same volcanoes %d-%d (both with %d-%d)" % (alo, ahi, 2000, 2025), [e for e in a_s if e["volcano"] in both], rng)
        rb = row("same volcanoes 2000-2025 (both with %d-%d)" % (alo, ahi), [e for e in post if e["volcano"] in both], rng)
        ratio, lo, hi, p_ge1 = joint_boot_ratio([e for e in a_s if e["volcano"] in both], [e for e in post if e["volcano"] in both], rng)
        out["same_volcanoes"].append({"pre": ra, "post": rb, "n_volcanoes": len(both), "ratio": ratio, "boot95": [lo, hi], "share_ge_1": p_ge1})
        log("A4 " + fmt(ra))
        log("A4 " + fmt(rb))
        log("A4 ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f (volcanoes %d)" % (ratio, lo, hi, p_ge1, len(both)))

    # A5 composition
    for lo_, hi_ in ((1800, 1999), (2000, 2025)):
        e_ = era(lo_, hi_)
        groups = [("tropical |lat|<23.44", [e for e in e_ if abs(e["lat"]) < 23.44]),
                  ("extratropical", [e for e in e_ if abs(e["lat"]) >= 23.44]),
                  ("VEI 0-1", [e for e in e_ if e["vei"] is not None and e["vei"] <= 1]),
                  ("VEI 2+", [e for e in e_ if e["vei"] is not None and e["vei"] >= 2]),
                  ("VEI unknown", [e for e in e_ if e["vei"] is None])]
        top = sorted(per_volcano(e_).items(), key=lambda kv: -kv[1][1])[:10]
        topv = set(v for v, _ in top)
        groups.append(("without top-10 volcanoes", [e for e in e_ if e["volcano"] not in topv]))
        for g, smp_g in groups:
            if len(smp_g) < 10:
                continue
            r = row("%s %d-%d" % (g, lo_, hi_), smp_g, rng)
            out["composition"].append(r)
            log("A5 " + fmt(r))
        names = {}
        for e in e_:
            names[e["volcano"]] = e["name"]
        out["top10_%d_%d" % (lo_, hi_)] = [{"volcano": v, "name": names.get(v), "n": c[1], "W": c[0]} for v, c in top]
        log("A5 top-10 %d-%d: %s" % (lo_, hi_, "; ".join("%s %d/%d" % (names.get(v), c[0], c[1]) for v, c in top)))

    # A6 bins
    for lo_ in range(1800, 2000, 25):
        r = row("bin %d-%d" % (lo_, lo_ + 24), era(lo_, lo_ + 24))
        r["lo"], r["hi"] = lo_, lo_ + 24
        out["bins25"].append(r)
        log("A6 " + fmt(r))
    r = row("bin 2000-2025", post)
    r["lo"], r["hi"] = 2000, 2025
    out["bins25"].append(r)
    log("A6 " + fmt(r))
    for lo_ in range(1950, 2030, 10):
        hi_ = min(lo_ + 9, 2025)
        r = row("decade %d-%d" % (lo_, hi_), era(lo_, hi_))
        r["lo"], r["hi"] = lo_, hi_
        out["decades"].append(r)
        log("A6 " + fmt(r))

    # A7 Kilauea alone
    k = [e for e in st if e["volcano"] == KILAUEA]
    out["kilauea"] = {"onsets": [{"date": e["date"].isoformat(), "winter": is_winter(e), "method": e["method"]} for e in sorted(k, key=lambda e: e["date"])],
                      "eras": []}
    for lo_, hi_ in ERAS + [(1700, 1999)]:
        r = row("Kilauea %d-%d" % (lo_, hi_), era(lo_, hi_, k))
        out["kilauea"]["eras"].append(r)
        log("A7 " + fmt(r) if r["n"] else "A7 Kilauea %d-%d n=0" % (lo_, hi_))

    make_plot(a.out_dir, era_rows, out["bins25"], out["decades"], log)

    # ORDER: MV2's question, under both windows; then calendar-month era table as a sensitivity
    for mode in ("fraction", "month"):
        WINDOW["mode"] = mode
        oc = order_check(st, rng)
        out["order"][mode] = oc
        for key in ("reported_only", "same_volcanoes", "reported_same_volcanoes"):
            d = oc[key]
            log("ORDER %-8s %-24s pre n=%d RR=%.3f | post n=%d RR=%.3f | ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f %s"
                % (mode, key, d["pre"]["n"], d["pre"]["RR"], d["post"]["n"], d["post"]["RR"], d["ratio"],
                   d["boot95"][0], d["boot95"][1], d["share_ge_1"], "PASS" if d["pass"] else "no pass"))
        log("ORDER %s window: %s" % (mode, "SURVIVES" if oc["survives"] else "DOES NOT SURVIVE"))
        if mode == "month":
            out["eras_month_window"] = []
            for lo_, hi_ in ERAS + [(1800, 1999)]:
                r = row("month-window %d-%d" % (lo_, hi_), era(lo_, hi_))
                out["eras_month_window"].append(r)
                log("SENS " + fmt(r))
            ratio, lo, hi, p_ge1 = joint_boot_ratio(pre, post, rng)
            out["step"]["month window 2000-25 vs 1800-1999"] = {"ratio": ratio, "boot95": [lo, hi], "share_ge_1": p_ge1}
            log("SENS step (calendar months) 2000-25/1800-1999 ratio %.3f boot95 [%.3f, %.3f] share>=1 %.4f" % (ratio, lo, hi, p_ge1))
    WINDOW["mode"] = "fraction"
    verdict = "SURVIVES" if (out["order"]["fraction"]["survives"] and out["order"]["month"]["survives"]) else "DOES NOT SURVIVE"
    out["order"]["verdict"] = verdict
    out["order"]["rule"] = ("each check passes if ratio <= %.2f and joint-bootstrap share>=1 < %.2f; SURVIVES only if "
                            "reported_only and same_volcanoes pass under both windows" % (PASS_RATIO, PASS_SHARE))
    log("ORDER VERDICT: %s" % verdict)

    with open(os.path.join(a.out_dir, "cause_summary.json"), "w") as fh:
        json.dump(clean(out), fh, indent=1, default=str)
    log("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
