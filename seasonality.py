#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
"""Out-of-sample test of the seasonality of volcanic eruption onsets
(Mason, Pyle, Dade and Jupp 2004, JGR 109, B04206) on eruptions that began 2000-2025.

The rules are in PREREG.md, written before any data from the tested period were read.
This script: (1) refuses to run unless PREREG.md is public, byte for byte, on GitHub main;
(2) downloads the GVP Holocene eruption list once and records its SHA-256; (3) computes the
graded statistics S1-S4 and the report-only checks; (4) writes everything to --out-dir.
"""
import argparse
import calendar
import csv
import hashlib
import io
import json
import math
import os
import re
import sys
import time
import urllib.request
from datetime import date, datetime, timezone

import numpy as np

VERSION = "0.1.0"
REPO = "munimtechnologies/eruption-seasonality"
GVP_BASE = "https://webservices.volcano.si.edu/geoserver/GVP-VOTW/ows"
GVP_LAYER = "GVP-VOTW:Smithsonian_VOTW_Holocene_Eruptions"
UA = "MV2-Munim-eruption-seasonality/0.1 (research; mv2@munimtech.com)"

MEAN_YEAR = 365.25
WIN_START = 304.25 / MEAN_YEAR   # 1 November on a mean year
WIN_END = 90.25 / MEAN_YEAR      # 1 April on a mean year
WIN_DAYS = 151.25
REST_DAYS = 214.0
P0 = WIN_DAYS / MEAN_YEAR        # 0.41410
RR_MASON = 1.18
N_ROT = 20000
SEED_ROT = 20261215
N_BOOT = 5000
SEED_BOOT = 20261216
N_POWER = 2000
SEED_POWER = 20261217

BOXES = {  # name: (lon_min, lon_max, lat_min, lat_max)
    "andes": (-82.0, -62.0, -56.0, 13.0),
    "central_america": (-93.0, -77.0, 7.0, 19.0),
    "kamchatka": (155.0, 168.0, 50.0, 62.0),
}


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
    """Date of an onset; day missing/0 -> 15th, day past month end -> last day. None if unusable."""
    if year is None or month is None or not (1 <= month <= 12):
        return None
    if year < 1 or year > 9999:
        return None  # BCE and odd years are outside every sample here
    last = calendar.monthrange(year, month)[1]
    d = 15 if (day is None or day <= 0) else min(day, last)
    return date(year, month, d)


def year_fraction(d):
    """(day_of_year - 0.5) / days_in_year, in [0, 1)."""
    n = 366 if calendar.isleap(d.year) else 365
    return (d.timetuple().tm_yday - 0.5) / n


def in_winter(f):
    f = np.asarray(f) % 1.0
    return (f >= WIN_START) | (f < WIN_END)


def parse_point(text):
    """Return (lon, lat) from WKT 'POINT (x y)' or similar; WFS 1.0.0 EPSG:4326 gives x=lon, y=lat."""
    if text is None:
        return None
    nums = re.findall(r"-?\d+(?:\.\d+)?(?:[eE]-?\d+)?", str(text))
    if len(nums) < 2:
        return None
    return float(nums[0]), float(nums[1])


def rows_from_csv(text):
    rd = csv.DictReader(io.StringIO(text))
    out = []
    for r in rd:
        r = {k.split(":")[-1] if k else k: v for k, v in r.items()}
        geo = None
        for k in ("GeoLocation", "the_geom", "geometry"):
            if r.get(k):
                geo = parse_point(r[k])
                break
        r["_lonlat"] = geo
        out.append(r)
    return out


def rows_from_json(text):
    js = json.loads(text)
    out = []
    for ft in js.get("features", []):
        r = dict(ft.get("properties") or {})
        g = ft.get("geometry") or {}
        c = g.get("coordinates")
        r["_lonlat"] = (float(c[0]), float(c[1])) if c and len(c) >= 2 else None
        out.append(r)
    return out


def eruptions(rows):
    """Eligible confirmed eruptions with a known start month."""
    out = []
    for r in rows:
        if str(r.get("Activity_Type", "")).strip() != "Confirmed Eruption":
            continue
        y = to_int(r.get("StartDateYear"))
        m = to_int(r.get("StartDateMonth"))
        d = onset_date(y, m, to_int(r.get("StartDateDay")))
        if d is None:
            continue
        ll = r.get("_lonlat")
        out.append({
            "volcano": to_int(r.get("Volcano_Number")),
            "eruption": to_int(r.get("Eruption_Number")),
            "name": str(r.get("Volcano_Name", "")).strip(),
            "date": d,
            "f": year_fraction(d),
            "vei": to_int(r.get("ExplosivityIndexMax")),
            "lon": ll[0] if ll else None,
            "lat": ll[1] if ll else None,
            "mod": (str(r.get("StartDateYearModifier") or "").strip() + str(r.get("StartDateDayModifier") or "").strip()),
            "day_unc": to_int(r.get("StartDateDayUncertainty")),
        })
    return out


# ---------------------------------------------------------------- statistics

def rate_ratio(w, n):
    if n - w <= 0:
        return float("inf") if w > 0 else float("nan")
    return (w / WIN_DAYS) / ((n - w) / REST_DAYS)


def rotation_null(f, vidx, n_volc, n_sim, seed, chunk=1000):
    """Winter counts when each volcano's onsets are rotated by one common uniform offset."""
    rng = np.random.default_rng(seed)
    f = np.asarray(f, dtype=float)
    vidx = np.asarray(vidx, dtype=int)
    out = np.empty(n_sim, dtype=np.int64)
    done = 0
    while done < n_sim:
        k = min(chunk, n_sim - done)
        u = rng.random((k, n_volc))
        fs = (f[None, :] + u[:, vidx]) % 1.0
        out[done:done + k] = in_winter(fs).sum(axis=1)
        done += k
    return out


def rayleigh(f):
    n = len(f)
    if n == 0:
        return {"n": 0}
    ang = 2.0 * math.pi * np.asarray(f, dtype=float)
    c, s = float(np.cos(ang).sum()), float(np.sin(ang).sum())
    rn = math.hypot(c, s)
    r = rn / n
    # Zar (1999) approximation
    p = math.exp(math.sqrt(1.0 + 4.0 * n + 4.0 * (n * n - rn * rn)) - (1.0 + 2.0 * n))
    mean_f = (math.atan2(s, c) / (2.0 * math.pi)) % 1.0
    doy = mean_f * MEAN_YEAR + 0.5
    md = date(2001, 1, 1).toordinal() + int(doy) - 1
    return {"n": n, "R": r, "Z": n * r * r, "p": min(1.0, p), "mean_fraction": mean_f,
            "mean_date": date.fromordinal(md).strftime("%d %b")}


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), in log space."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    lp, lq = math.log(p), math.log1p(-p)
    terms = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
             for i in range(k, n + 1)]
    m = max(terms)
    return min(1.0, math.exp(m) * sum(math.exp(t - m) for t in terms))


def index_volcanoes(sample):
    ids = sorted({e["volcano"] for e in sample}, key=lambda v: (v is None, v))
    pos = {v: i for i, v in enumerate(ids)}
    return np.array([pos[e["volcano"]] for e in sample], dtype=int), len(ids)


def bootstrap_rr(sample, n_boot, seed):
    vidx, nv = index_volcanoes(sample)
    win = in_winter([e["f"] for e in sample]).astype(int)
    w_v = np.bincount(vidx, weights=win, minlength=nv)
    n_v = np.bincount(vidx, minlength=nv).astype(float)
    rng = np.random.default_rng(seed)
    rrs = []
    for _ in range(n_boot):
        pick = rng.integers(0, nv, nv)
        w, n = w_v[pick].sum(), n_v[pick].sum()
        if n - w > 0:
            rrs.append((w / WIN_DAYS) / ((n - w) / REST_DAYS))
    rrs = np.sort(np.array(rrs))
    if len(rrs) == 0:
        return None, None
    return float(np.quantile(rrs, 0.025)), float(np.quantile(rrs, 0.975))


def test_sample(sample, n_sim=None, seed=SEED_ROT, boot=True):
    n_sim = n_sim or N_ROT
    n = len(sample)
    if n == 0:
        return {"n": 0}, None
    f = np.array([e["f"] for e in sample])
    w = int(in_winter(f).sum())
    w_month = sum(1 for e in sample if e["date"].month in (11, 12, 1, 2, 3))
    vidx, nv = index_volcanoes(sample)
    null = rotation_null(f, vidx, nv, n_sim, seed)
    p_rot = (1.0 + float((null >= w).sum())) / (1.0 + n_sim)
    res = {"n": n, "n_volcanoes": nv, "W": w, "W_by_month": w_month,
           "winter_fraction": w / n, "expected_fraction": P0,
           "RR": rate_ratio(w, n), "p_rotation": p_rot,
           "null_mean_W": float(null.mean()), "null_sd_W": float(null.std()),
           "W_crit_p05": int(np.quantile(null, 0.95)) + 1,
           "p_binomial": binom_sf(w, n, P0), "rayleigh": rayleigh(f)}
    if boot:
        lo, hi = bootstrap_rr(sample, N_BOOT, SEED_BOOT)
        res["RR_ci95"] = [lo, hi]
    return res, null


def power_s1(sample, null, n_cat=None, seed=SEED_POWER, rr=RR_MASON):
    """Share of synthetic catalogues with RR = rr in which S1 would say REPLICATED.
    Critical value from the real-data rotation null (the synthetic catalogues share its volcanoes)."""
    n_cat = n_cat or N_POWER
    p1 = rr * WIN_DAYS / (rr * WIN_DAYS + REST_DAYS)
    q = (p1 - P0) / (1.0 - P0)
    f = np.array([e["f"] for e in sample])
    vidx, nv = index_volcanoes(sample)
    n_sim = len(null)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_cat):
        fs = (f + rng.random(nv)[vidx]) % 1.0
        move = rng.random(len(f)) < q
        wf = (WIN_START + rng.random(len(f)) * (WIN_DAYS / MEAN_YEAR)) % 1.0
        fs = np.where(move, wf, fs)
        w = int(in_winter(fs).sum())
        p = (1.0 + float((null >= w).sum())) / (1.0 + n_sim)
        if p < 0.05 and rate_ratio(w, len(f)) > 1:
            hits += 1
    return {"rr": rr, "q_moved": q, "catalogues": n_cat, "power": hits / n_cat}


def in_boxes(e):
    if e["lon"] is None or e["lat"] is None:
        return False
    for lo0, lo1, la0, la1 in BOXES.values():
        if lo0 <= e["lon"] <= lo1 and la0 <= e["lat"] <= la1:
            return True
    return False


def grade_replication(res):
    if not res or res.get("n", 0) == 0:
        return "NO DATA"
    return "REPLICATED" if (res["p_rotation"] < 0.05 and res["RR"] > 1) else "NOT REPLICATED"


def grade_size(ci):
    lo, hi = ci if ci else (None, None)
    if lo is None:
        return "NO DATA"
    if hi < RR_MASON:
        return "18% EXCLUDED"
    if lo > 1.0:
        return "NO-EFFECT EXCLUDED"
    return "BOTH ALLOWED"


# ---------------------------------------------------------------- network

def http_get(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def check_prereg(local_path, wait_minutes, log):
    local = open(local_path, "rb").read()
    h_local = hashlib.sha256(local).hexdigest()
    raw = "https://raw.githubusercontent.com/%s/main/PREREG.md" % REPO
    api = "https://api.github.com/repos/%s/commits?path=PREREG.md&per_page=1" % REPO
    deadline = time.time() + wait_minutes * 60
    while True:
        try:
            pub = http_get(raw + "?t=%d" % int(time.time()), timeout=60)
            if hashlib.sha256(pub).hexdigest() == h_local:
                when = "?"
                try:
                    js = json.loads(http_get(api, timeout=60).decode("utf-8"))
                    when = js[0]["commit"]["committer"]["date"] + " " + js[0]["sha"][:12]
                except Exception as e:  # time is informative only
                    when = "unknown (%r)" % (e,)
                log("PREREG-PUBLIC sha256 %s commit %s" % (h_local, when))
                return True, when
            log("PREREG differs from public copy (public sha256 %s); waiting" % hashlib.sha256(pub).hexdigest())
        except Exception as e:
            log("PREREG not public yet (%r); waiting" % (e,))
        if time.time() > deadline:
            return False, None
        time.sleep(300)


def download_gvp(out_dir, log):
    tries = [("csv", GVP_BASE + "?service=WFS&version=1.0.0&request=GetFeature&typeName=%s&outputFormat=csv" % GVP_LAYER),
             ("json", GVP_BASE + "?service=WFS&version=1.0.0&request=GetFeature&typeName=%s&outputFormat=application/json" % GVP_LAYER)]
    for kind, url in tries:
        for attempt in range(3):
            try:
                body = http_get(url, timeout=300)
                text = body.decode("utf-8-sig")
                rows = rows_from_csv(text) if kind == "csv" else rows_from_json(text)
                if len(rows) < 1000 or "StartDateMonth" not in rows[0]:
                    raise ValueError("unexpected content: %d rows, keys %s" % (len(rows), list(rows[0])[:8] if rows else []))
                path = os.path.join(out_dir, "gvp_holocene_eruptions_raw.%s" % kind)
                with open(path, "wb") as fh:
                    fh.write(body)
                sha = hashlib.sha256(body).hexdigest()
                stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                log("DATA %s rows=%d bytes=%d sha256=%s downloaded=%s url=%s" % (kind, len(rows), len(body), sha, stamp, url))
                return rows, {"format": kind, "url": url, "sha256": sha, "bytes": len(body), "rows": len(rows), "downloaded_utc": stamp}
            except Exception as e:
                log("DATA %s attempt %d failed: %r" % (kind, attempt + 1, e))
                time.sleep(20)
    return None, None


# ---------------------------------------------------------------- main

def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def line(name, r):
    if not r or r.get("n", 0) == 0:
        return "%s n=0" % name
    ci = r.get("RR_ci95")
    return ("%s n=%d volcanoes=%d W=%d (by month %d) frac=%.4f (exp %.4f) RR=%.3f%s p_rot=%.4f p_binom=%.4f "
            "rayleigh R=%.4f p=%.4f mean=%s" % (
                name, r["n"], r["n_volcanoes"], r["W"], r["W_by_month"], r["winter_fraction"], P0, r["RR"],
                (" CI95=[%.3f, %.3f]" % tuple(ci)) if ci and ci[0] is not None else "",
                r["p_rotation"], r["p_binomial"], r["rayleigh"]["R"], r["rayleigh"]["p"], r["rayleigh"]["mean_date"]))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--prereg", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "PREREG.md"))
    ap.add_argument("--wait-minutes", type=float, default=120)
    ap.add_argument("--data-file", default=None, help="local CSV/JSON instead of downloading (tests only)")
    ap.add_argument("--skip-prereg-check", action="store_true", help="tests only; never in the graded run")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    logf = open(os.path.join(a.out_dir, "run.log"), "a")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    log("eruption-seasonality %s start %s" % (VERSION, datetime.now(timezone.utc).isoformat()))
    prereg_when = None
    if not a.skip_prereg_check:
        ok, prereg_when = check_prereg(a.prereg, a.wait_minutes, log)
        if not ok:
            log("REFUSED PREREG-NOT-PUBLIC: no analysis run")
            return 3
    if a.data_file:
        text = open(a.data_file, encoding="utf-8-sig").read()
        rows = rows_from_json(text) if a.data_file.endswith(".json") else rows_from_csv(text)
        meta = {"format": "local", "path": a.data_file, "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest()}
    else:
        rows, meta = download_gvp(a.out_dir, log)
        if rows is None:
            log("REFUSED DATA-UNAVAILABLE: no analysis run")
            return 4

    allx = eruptions(rows)
    # geometry order check: Kilauea (332010) must have longitude near -155.3
    swapped = False
    kil = [e for e in allx if e["volcano"] == 332010 and e["lon"] is not None]
    if kil and abs(kil[0]["lon"] + 155.3) > 1.0 and abs(kil[0]["lat"] + 155.3) < 1.0:
        swapped = True
        for e in allx:
            e["lon"], e["lat"] = e["lat"], e["lon"]
    log("GEO-CHECK kilauea=%s swapped=%s" % ((kil[0]["lon"], kil[0]["lat"]) if kil else None, swapped))

    T = [e for e in allx if 2000 <= e["date"].year <= 2025]
    C = [e for e in allx if 1700 <= e["date"].year <= 1999]
    log("SAMPLES eligible=%d T(2000-2025)=%d C(1700-1999)=%d" % (len(allx), len(T), len(C)))
    if len(T) < 50:
        log("REFUSED TOO-FEW-ONSETS in T (%d): check the download; no grade" % len(T))
        return 5

    out = {"version": VERSION, "prereg_commit": prereg_when, "data": meta, "geo_swapped": swapped,
           "window": "1 Nov - 31 Mar on a mean year (151.25 of 365.25 days)", "p0": P0, "graded": {}, "report_only": {}}

    s1, null_t = test_sample(T)
    out["graded"]["S1"] = dict(s1, grade=grade_replication(s1))
    out["graded"]["S2"] = {"RR_ci95": s1.get("RR_ci95"), "grade": grade_size(s1.get("RR_ci95"))}
    pac = [e for e in T if in_boxes(e)]
    s3 = test_sample(pac, seed=SEED_ROT + 3)[0] if pac else {"n": 0}
    out["graded"]["S3"] = dict(s3, grade=grade_replication(s3))
    small = [e for e in T if e["vei"] is not None and 0 <= e["vei"] <= 2]
    s4 = test_sample(small, seed=SEED_ROT + 4)[0] if small else {"n": 0}
    out["graded"]["S4"] = dict(s4, grade=grade_replication(s4))

    c0 = test_sample(C, seed=SEED_ROT + 10)[0] if C else {"n": 0}
    out["report_only"]["C0_calibration_1700_1999"] = dict(c0, sees_signal=grade_replication(c0) == "REPLICATED")
    north = [e for e in T if e["lat"] is not None and e["lat"] >= 0]
    south = [e for e in T if e["lat"] is not None and e["lat"] < 0]
    out["report_only"]["T_north"] = test_sample(north, seed=SEED_ROT + 11, boot=False)[0] if north else {"n": 0}
    out["report_only"]["T_south"] = test_sample(south, seed=SEED_ROT + 12, boot=False)[0] if south else {"n": 0}
    strict = [e for e in T if not e["mod"] and (e["day_unc"] is None or e["day_unc"] <= 15)]
    out["report_only"]["T_strict_dates"] = test_sample(strict, seed=SEED_ROT + 13, boot=False)[0] if strict else {"n": 0}
    out["report_only"]["power_S1_RR_1.18"] = power_s1(T, null_t)
    years = {}
    for e in T:
        years[e["date"].year] = years.get(e["date"].year, 0) + 1
    months = [0] * 12
    for e in T:
        months[e["date"].month - 1] += 1
    out["report_only"]["T_onsets_per_year"] = years
    out["report_only"]["T_onsets_per_month"] = months

    with open(os.path.join(a.out_dir, "seasonality_summary.json"), "w") as fh:
        json.dump(clean(out), fh, indent=1, default=str)
    with open(os.path.join(a.out_dir, "onsets_2000_2025.csv"), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["volcano_number", "eruption_number", "volcano_name", "onset_date", "year_fraction",
                     "winter", "vei", "lon", "lat", "pacific_box", "start_modifiers", "day_uncertainty"])
        for e in sorted(T, key=lambda e: (e["date"], e["volcano"] or 0)):
            wr.writerow([e["volcano"], e["eruption"], e["name"], e["date"].isoformat(), "%.6f" % e["f"],
                         int(bool(in_winter(e["f"]))), e["vei"], e["lon"], e["lat"], int(in_boxes(e)),
                         e["mod"], e["day_unc"]])

    log(line("S1 T", s1))
    log("S1 GRADE %s" % out["graded"]["S1"]["grade"])
    log("S2 GRADE %s CI95=%s" % (out["graded"]["S2"]["grade"], s1.get("RR_ci95")))
    log(line("S3 pacific", s3))
    log("S3 GRADE %s" % out["graded"]["S3"]["grade"])
    log(line("S4 vei0-2", s4))
    log("S4 GRADE %s" % out["graded"]["S4"]["grade"])
    log(line("C0 1700-1999", c0))
    log(line("T north", out["report_only"]["T_north"]))
    log(line("T south", out["report_only"]["T_south"]))
    log(line("T strict", out["report_only"]["T_strict_dates"]))
    log("POWER S1 at RR 1.18: %.3f" % out["report_only"]["power_S1_RR_1.18"]["power"])
    log("MONTHS T %s" % months)
    log("SUMMARY S1=%s S2=%s S3=%s S4=%s C0_sees_signal=%s" % (
        out["graded"]["S1"]["grade"], out["graded"]["S2"]["grade"], out["graded"]["S3"]["grade"],
        out["graded"]["S4"]["grade"], out["report_only"]["C0_calibration_1700_1999"]["sees_signal"]))
    log("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
