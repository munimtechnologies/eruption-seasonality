#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2027 MV2, Munim, Inc. (mv2@munimtech.com)
"""Prospective test P27 of the volcanic winter excess (rules: PREREG-2027.md).

Question: the strict-date November-March excess of eruption onsets (RR 1.146 in
1800-1999) was absent in 2000-2025 (RR 0.974). Does it stay absent ("stop") or come
back ("return") in onsets that no one had counted when the rules were written
(start date 2026-01-01 or later)?

Modes
  calibrate  Reproduce the frozen 1800-1999 and 2000-2025 strict counts from a fresh
             download and print the power table. This mode drops every onset dated
             2026-01-01 or later BEFORE counting, and prints nothing about them.
  grade      Score one pre-registered look (L1, L2, ...). It refuses to run before
             the look date.

Standard library only (no numpy), so it runs anywhere.
"""
import argparse
import calendar
import csv
import hashlib
import io
import json
import math
import os
import random
import sys
import time
import urllib.request
from datetime import date, datetime, timezone

VERSION = "0.1.0"
GVP_URL = ("https://webservices.volcano.si.edu/geoserver/GVP-VOTW/ows?service=WFS&version=1.0.0"
           "&request=GetFeature&typeName=GVP-VOTW:Smithsonian_VOTW_Holocene_Eruptions&outputFormat=csv")
PREREG_URL = "https://raw.githubusercontent.com/munimtechnologies/eruption-seasonality/main/PREREG-2027.md"
UA = "eruption-seasonality-p27/0.1 (research)"

# Winter window: identical to seasonality.py and analysis/cause.py (graded "fraction" window).
MEAN_YEAR = 365.25
WIN_START = 304.25 / MEAN_YEAR   # 1 November on a mean year
WIN_END = 90.25 / MEAN_YEAR      # 1 April on a mean year
WIN_MONTHS = (11, 12, 1, 2, 3)   # calendar-month cross-check window
K_DAYS = 214.0 / 151.25          # rest-of-year days / winter days

HOLDOUT_START = date(2026, 1, 1)

# Frozen (W, n) counts from results/cause-v2/cause_summary.json
# (GVP sha256 61e0c1daf0326b9c7433c1df3714b0a8f5bf8537b9afd2c758963c6fcf699f6c, 2026-12-31).
# "pre" = strict onsets 1800-1999 (the RETURN hypothesis), "post" = 2000-2025 (the STOP hypothesis).
FROZEN = {
    "primary": {"window": "fraction", "subset": "all", "pre": (1479, 3305), "post": (349, 856)},
    "reported": {"window": "fraction", "subset": "reported", "pre": (1450, 3237), "post": (325, 796)},
    "month": {"window": "month", "subset": "all", "pre": (1481, 3305), "post": (352, 856)},
}

BOUND_DECIDE = math.log(10.0)    # |LLR| for a decision (likelihood ratio 10)
BOUND_LEAN = math.log(3.0)       # |LLR| for a stated lean (likelihood ratio 3)
BOOT_SIDE = 0.95                 # share of volcano-bootstrap LLRs that must share the sign
SEED = 20270101
N_BOOT = 4000
N_POWER = 10000
POWER_N = (33, 66, 165, 330, 708)


# ---------------------------------------------------------------- parsing
def to_int(v):
    if v is None:
        return None
    s = str(v).strip()
    if s == "" or s.lower() in ("null", "none", "nan"):
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def onset_date(year, month, day):
    """Day missing/0 -> 15th; day past month end -> last day; None if unusable."""
    if year is None or month is None or not (1 <= month <= 12):
        return None
    if year < 1 or year > 9999:
        return None
    last = calendar.monthrange(year, month)[1]
    d = 15 if (day is None or day <= 0) else min(day, last)
    return date(year, month, d)


def year_fraction(d):
    n = 366 if calendar.isleap(d.year) else 365
    return (d.timetuple().tm_yday - 0.5) / n


def is_winter(d, window="fraction"):
    if window == "month":
        return d.month in WIN_MONTHS
    f = year_fraction(d)
    return f >= WIN_START or f < WIN_END


def method_class(method):
    m = (method or "").strip()
    if m == "Observations: Reported":
        return "reported"
    if m.startswith("Observations:"):
        return "instrumental"
    return "other"


def rows_from_csv(text):
    rd = csv.DictReader(io.StringIO(text))
    return [{(k.split(":")[-1] if k else k): v for k, v in r.items()} for r in rd]


def strict_onsets(rows):
    """Confirmed eruptions with an exact start: no year/day modifier, day uncertainty <= 15 d.
    Same rule as analysis/cause.py strict() applied to seasonality.py eruptions()."""
    out = []
    for r in rows:
        if str(r.get("Activity_Type", "")).strip() != "Confirmed Eruption":
            continue
        d = onset_date(to_int(r.get("StartDateYear")), to_int(r.get("StartDateMonth")),
                       to_int(r.get("StartDateDay")))
        if d is None:
            continue
        mod = (str(r.get("StartDateYearModifier") or "").strip()
               + str(r.get("StartDateDayModifier") or "").strip())
        unc = to_int(r.get("StartDateDayUncertainty"))
        if mod or (unc is not None and unc > 15):
            continue
        out.append({"volcano": to_int(r.get("Volcano_Number")),
                    "eruption": to_int(r.get("Eruption_Number")),
                    "name": str(r.get("Volcano_Name", "") or "").strip(),
                    "date": d,
                    "mclass": method_class(r.get("StartEvidenceMethod"))})
    return out


def calibration_sample(onsets):
    """Everything before the hold-out. Onsets on or after 2026-01-01 are removed here, first."""
    return [e for e in onsets if e["date"] < HOLDOUT_START]


def holdout_sample(onsets, end):
    return [e for e in onsets if HOLDOUT_START <= e["date"] <= end]


def subset(sample, which):
    if which == "reported":
        return [e for e in sample if e["mclass"] == "reported"]
    return list(sample)


# ---------------------------------------------------------------- statistics
def counts(sample, window="fraction"):
    return sum(1 for e in sample if is_winter(e["date"], window)), len(sample)


def rr(w, n):
    if w <= 0 or n - w <= 0:
        return float("nan")
    return (w / (n - w)) * K_DAYS


def poisson_ci(w, n, z=1.96):
    if w <= 0 or n - w <= 0:
        return (float("nan"), float("nan"))
    r = rr(w, n)
    se = math.sqrt(1.0 / w + 1.0 / (n - w))
    return (r * math.exp(-z * se), r * math.exp(z * se))


def probs(spec):
    """(p_return, p_stop): winter share of onsets under each hypothesis."""
    (w1, n1), (w0, n0) = spec["pre"], spec["post"]
    return w1 / n1, w0 / n0


def llr(w, n, p1, p0):
    """log L(return) - log L(stop) for W winter onsets out of n. Positive favours RETURN."""
    if n == 0:
        return 0.0
    return w * math.log(p1 / p0) + (n - w) * math.log((1.0 - p1) / (1.0 - p0))


def per_volcano(sample, window):
    by = {}
    for e in sample:
        c = by.setdefault(e["volcano"], [0, 0])
        c[0] += 1 if is_winter(e["date"], window) else 0
        c[1] += 1
    return list(by.values())


def percentile(xs, q):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    k = (len(xs) - 1) * q
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def volcano_boot(sample, window, p1, p0, rng, B=N_BOOT):
    """Resample volcanoes with replacement. Returns RR 95% interval, LLR 95% interval,
    share of resampled LLR > 0 and share < 0."""
    groups = per_volcano(sample, window)
    if len(groups) < 2:
        return None
    rrs, lls = [], []
    m = len(groups)
    for _ in range(B):
        w = n = 0
        for _ in range(m):
            g = groups[rng.randrange(m)]
            w += g[0]
            n += g[1]
        lls.append(llr(w, n, p1, p0))
        r = rr(w, n)
        if r == r:
            rrs.append(r)
    return {"rr95": [percentile(rrs, 0.025), percentile(rrs, 0.975)],
            "llr95": [percentile(lls, 0.025), percentile(lls, 0.975)],
            "share_pos": sum(1 for x in lls if x > 0) / B,
            "share_neg": sum(1 for x in lls if x < 0) / B}


def verdict(L, boot=None):
    side_ok_pos = boot is None or boot["share_pos"] >= BOOT_SIDE
    side_ok_neg = boot is None or boot["share_neg"] >= BOOT_SIDE
    if L >= BOUND_DECIDE and side_ok_pos:
        return "RETURN SUPPORTED"
    if L <= -BOUND_DECIDE and side_ok_neg:
        return "STOP SUPPORTED"
    if L >= BOUND_LEAN:
        return "UNDECIDED, leans RETURN"
    if L <= -BOUND_LEAN:
        return "UNDECIDED, leans STOP"
    return "UNDECIDED"


def analytic_power(n, p1, p0):
    """Normal approximation to the LLR after n independent onsets, under each hypothesis."""
    a, b = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))
    out = {}
    for name, p in (("if_return", p1), ("if_stop", p0)):
        mu = n * (p * a + (1 - p) * b)
        sd = math.sqrt(n * p * (1 - p)) * (a - b)
        phi = lambda x: 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))
        sign = 1.0 if name == "if_return" else -1.0
        out[name] = {"mean_llr": mu, "sd_llr": sd,
                     "p_right_sign": phi(sign * mu / sd) if sd > 0 else float("nan"),
                     "p_decide_right": 1.0 - phi((BOUND_DECIDE - sign * mu) / sd) if sd > 0 else float("nan")}
    return out


def simulated_power(n, p1, p0, rng, reps=N_POWER):
    a, b = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))
    res = {}
    for name, p, sign in (("if_return", p1, 1.0), ("if_stop", p0, -1.0)):
        right = lean = decide = wrong = 0
        for _ in range(reps):
            w = sum(1 for _ in range(n) if rng.random() < p)
            L = sign * (w * a + (n - w) * b)
            right += L > 0
            lean += L >= BOUND_LEAN
            decide += L >= BOUND_DECIDE
            wrong += L <= -BOUND_DECIDE
        res[name] = {"p_right_sign": right / reps, "p_lean_right": lean / reps,
                     "p_decide_right": decide / reps, "p_decide_wrong": wrong / reps}
    return res


# ---------------------------------------------------------------- looks
def look_def(k):
    """Look k: (earliest run date, last onset date included). L1 = 2026 onsets, run on/after
    2027-07-01; Lk (k >= 2) = onsets 2026-01-01 .. 31 Dec (2025+k), run on/after 1 Feb (2026+k)."""
    if k < 1:
        raise ValueError("looks start at 1")
    if k == 1:
        return date(2027, 7, 1), date(2026, 12, 31)
    return date(2026 + k, 2, 1), date(2025 + k, 12, 31)


def score(hold, rng):
    res = {}
    for key, spec in FROZEN.items():
        s = subset(hold, spec["subset"])
        w, n = counts(s, spec["window"])
        p1, p0 = probs(spec)
        L = llr(w, n, p1, p0)
        boot = volcano_boot(s, spec["window"], p1, p0, rng) if n >= 2 else None
        months = [0] * 12
        for e in s:
            months[e["date"].month - 1] += 1
        res[key] = {"window": spec["window"], "subset": spec["subset"], "n": n, "W": w,
                    "volcanoes": len(per_volcano(s, spec["window"])),
                    "RR": rr(w, n), "ci_poisson": list(poisson_ci(w, n)),
                    "p_return": p1, "p_stop": p0, "LLR": L, "boot": boot,
                    "verdict": verdict(L, boot), "months": months}
    return res


# ---------------------------------------------------------------- io
def http_get(url, timeout=300):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def load_rows(data_file, out_dir, log):
    if data_file:
        with open(data_file, "rb") as fh:
            body = fh.read()
        src = data_file
    else:
        body = None
        for attempt in range(3):
            try:
                body = http_get(GVP_URL)
                break
            except Exception as e:  # network trouble: retry
                log("DATA attempt %d failed: %r" % (attempt + 1, e))
                time.sleep(20)
        if body is None:
            raise SystemExit("DATA download failed")
        with open(os.path.join(out_dir, "gvp_holocene_eruptions_raw.csv"), "wb") as fh:
            fh.write(body)
        src = GVP_URL
    text = body.decode("utf-8-sig")
    rows = rows_from_csv(text)
    if len(rows) < 1000 or "StartDateMonth" not in rows[0]:
        raise SystemExit("DATA unexpected content (%d rows)" % len(rows))
    meta = {"source": src, "sha256": hashlib.sha256(body).hexdigest(), "bytes": len(body),
            "rows": len(rows), "read_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    log("DATA rows=%d bytes=%d sha256=%s read=%s source=%s" % (meta["rows"], meta["bytes"], meta["sha256"],
                                                              meta["read_utc"], src))
    return rows, meta


def clean(x):
    if isinstance(x, float) and x != x:
        return None
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    return x


def run_calibrate(args, log):
    rows, meta = load_rows(args.data_file, args.out_dir, log)
    cal = calibration_sample(strict_onsets(rows))   # hold-out removed before any count
    assert all(e["date"] < HOLDOUT_START for e in cal)
    summary = {"mode": "calibrate", "version": VERSION, "data": meta, "gate": {}, "power": {}}
    ok_all = True
    for key, spec in FROZEN.items():
        for era, lo, hi in (("pre", 1800, 1999), ("post", 2000, 2025)):
            s = subset([e for e in cal if lo <= e["date"].year <= hi], spec["subset"])
            got = counts(s, spec["window"])
            want = tuple(spec[era])
            ok = got == want
            ok_all = ok_all and ok
            summary["gate"]["%s_%s" % (key, era)] = {"got": list(got), "frozen": list(want), "ok": ok}
            log("GATE %-9s %-4s %d-%d got W=%d n=%d frozen W=%d n=%d %s" % (
                key, era, lo, hi, got[0], got[1], want[0], want[1], "PASS" if ok else "CHANGED"))
    summary["gate"]["all_pass"] = ok_all
    log("GATE %s" % ("PASS" if ok_all else "CHANGED (catalogue revised since 2026-12-31, or a parsing bug: read the rows)"))
    rng = random.Random(SEED)
    p1, p0 = probs(FROZEN["primary"])
    for n in POWER_N:
        an = analytic_power(n, p1, p0)
        sim = simulated_power(n, p1, p0, rng)
        summary["power"][str(n)] = {"analytic": an, "simulated": sim}
        log("POWER n=%4d analytic: right sign %.3f/%.3f, decide right %.4f/%.4f | simulated: right sign %.3f/%.3f, "
            "lean right %.3f/%.3f, decide right %.4f/%.4f, decide wrong %.4f/%.4f  (if return / if stop)" % (
                n, an["if_return"]["p_right_sign"], an["if_stop"]["p_right_sign"],
                an["if_return"]["p_decide_right"], an["if_stop"]["p_decide_right"],
                sim["if_return"]["p_right_sign"], sim["if_stop"]["p_right_sign"],
                sim["if_return"]["p_lean_right"], sim["if_stop"]["p_lean_right"],
                sim["if_return"]["p_decide_right"], sim["if_stop"]["p_decide_right"],
                sim["if_return"]["p_decide_wrong"], sim["if_stop"]["p_decide_wrong"]))
    with open(os.path.join(args.out_dir, "calib_summary.json"), "w") as fh:
        json.dump(clean(summary), fh, indent=1)
    return 0


def run_grade(args, log):
    run_date, end = look_def(args.look)
    today = datetime.now(timezone.utc).date()
    if today < run_date:
        log("NOT YET: look L%d may run on or after %s (today %s)" % (args.look, run_date, today))
        return 2
    try:
        pre = http_get(PREREG_URL, timeout=60)
        log("PREREG sha256 %s (%d bytes) from %s" % (hashlib.sha256(pre).hexdigest(), len(pre), PREREG_URL))
    except Exception as e:
        log("PREREG fetch failed: %r" % (e,))
    rows, meta = load_rows(args.data_file, args.out_dir, log)
    hold = holdout_sample(strict_onsets(rows), end)
    rng = random.Random(SEED + args.look)
    res = score(hold, rng)
    for key, r in res.items():
        b = r["boot"] or {}
        log("L%d %-9s n=%d W=%d volc=%d RR=%.3f poisson95=[%.3f, %.3f] LLR=%+.3f boot share>0 %s <0 %s -> %s" % (
            args.look, key, r["n"], r["W"], r["volcanoes"], r["RR"], r["ci_poisson"][0], r["ci_poisson"][1],
            r["LLR"], b.get("share_pos"), b.get("share_neg"), r["verdict"]))
    log("L%d PRIMARY VERDICT: %s" % (args.look, res["primary"]["verdict"]))
    out = {"mode": "grade", "version": VERSION, "look": args.look, "onsets_from": str(HOLDOUT_START),
           "onsets_to": str(end), "run_utc": meta["read_utc"], "data": meta, "results": res,
           "primary_verdict": res["primary"]["verdict"]}
    with open(os.path.join(args.out_dir, "grade_L%d.json" % args.look), "w") as fh:
        json.dump(clean(out), fh, indent=1)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("calibrate", "grade"))
    ap.add_argument("--look", type=int, default=1)
    ap.add_argument("--data-file", default=None)
    ap.add_argument("--out-dir", default="out")
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    logf = open(os.path.join(args.out_dir, "p27_%s.log" % args.mode), "a")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    log("P27 %s v%s" % (args.mode, VERSION))
    rc = run_calibrate(args, log) if args.mode == "calibrate" else run_grade(args, log)
    log("DONE rc=%d" % rc)
    logf.close()
    return rc


if __name__ == "__main__":
    sys.exit(main())
