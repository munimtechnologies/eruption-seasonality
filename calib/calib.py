#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
"""POST-HOC, report-only diagnostics for eruption-seasonality v0.1.0.

Why: the pre-registered calibration check C0 (1700-1999, today's GVP catalogue) did NOT show the
northern-winter excess that Mason et al. (2004) reported; it showed a deficit (RR 0.834). This
script asks, without changing any graded result, where in the 1700-2025 record the seasonal shape
comes from: by hemisphere, by era, by eruption size, by date precision, by latitude band.
Nothing here is pre-registered; every number is exploratory and labelled so.
"""
import argparse
import json
import os
import sys

import numpy as np

import seasonality as S

ERAS = [(1700, 1799), (1800, 1899), (1900, 1949), (1950, 1999), (2000, 2025)]
EXPECTED_SHA = "8fc15b88d98b36392eb6aa4141505aae2bc90b4456cbd562260288b06a3b5619"
N_SIM = 5000


def months(sample):
    m = [0] * 12
    for e in sample:
        m[e["date"].month - 1] += 1
    return m


def summarize(name, sample, seed):
    if len(sample) < 20:
        return {"name": name, "n": len(sample), "note": "too few"}
    res, _ = S.test_sample(sample, n_sim=N_SIM, seed=seed, boot=False)
    r = res["rayleigh"]
    return {"name": name, "n": res["n"], "volcanoes": res["n_volcanoes"], "W": res["W"], "RR": res["RR"],
            "p_rotation_winter_excess": res["p_rotation"], "rayleigh_R": r["R"], "rayleigh_p": r["p"],
            "rayleigh_mean_date": r["mean_date"], "months": months(sample)}


def fmt(r):
    if "RR" not in r:
        return "%s n=%d (%s)" % (r["name"], r["n"], r.get("note", ""))
    return ("%s n=%d volc=%d RR=%.3f p_winter_excess=%.4f rayleigh R=%.4f p=%.4f mean=%s months=%s" % (
        r["name"], r["n"], r["volcanoes"], r["RR"], r["p_rotation_winter_excess"], r["rayleigh_R"],
        r["rayleigh_p"], r["rayleigh_mean_date"], r["months"]))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--data-file", default=None, help="tests only")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    logf = open(os.path.join(a.out_dir, "run.log"), "a")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    log("calib POST-HOC exploratory, not pre-registered")
    if a.data_file:
        rows = S.rows_from_csv(open(a.data_file, encoding="utf-8-sig").read())
        meta = {"format": "local"}
    else:
        rows, meta = S.download_gvp(a.out_dir, log)
        if rows is None:
            log("REFUSED DATA-UNAVAILABLE")
            return 4
        if meta["sha256"] != EXPECTED_SHA:
            log("DATA-CHANGED: sha256 %s differs from the graded run's %s; numbers below use the new file" % (
                meta["sha256"], EXPECTED_SHA))
        else:
            log("DATA-SAME-AS-GRADED-RUN sha256 matches")
    allx = S.eruptions(rows)
    kil = [e for e in allx if e["volcano"] == 332010 and e["lon"] is not None]
    if kil and abs(kil[0]["lon"] + 155.3) > 1.0 and abs(kil[0]["lat"] + 155.3) < 1.0:
        for e in allx:
            e["lon"], e["lat"] = e["lat"], e["lon"]

    out = {"label": "POST-HOC EXPLORATORY; graded results unchanged", "data": meta, "rows": []}
    seed = 777000

    def add(name, sample):
        nonlocal seed
        seed += 1
        r = summarize(name, sample, seed)
        out["rows"].append(r)
        log(fmt(r))

    def yr(e):
        return e["date"].year

    has_lat = [e for e in allx if e["lat"] is not None]
    # 1. each era, all volcanoes, then by hemisphere
    for lo, hi in ERAS:
        era = [e for e in has_lat if lo <= yr(e) <= hi]
        add("era %d-%d all" % (lo, hi), era)
        add("era %d-%d north" % (lo, hi), [e for e in era if e["lat"] >= 0])
        add("era %d-%d south" % (lo, hi), [e for e in era if e["lat"] < 0])
    # 2. Mason window 1700-1999 by hemisphere and size
    c = [e for e in has_lat if 1700 <= yr(e) <= 1999]
    add("C 1700-1999 north", [e for e in c if e["lat"] >= 0])
    add("C 1700-1999 south", [e for e in c if e["lat"] < 0])
    add("C 1700-1999 vei0-2", [e for e in c if e["vei"] is not None and 0 <= e["vei"] <= 2])
    add("C 1700-1999 vei3plus", [e for e in c if e["vei"] is not None and e["vei"] >= 3])
    add("C 1700-1999 vei unknown", [e for e in c if e["vei"] is None])
    # 3. date precision (modifier empty, uncertainty <= 15 d)
    add("C 1700-1999 strict dates", [e for e in c if not e["mod"] and (e["day_unc"] is None or e["day_unc"] <= 15)])
    # 4. latitude bands in the Mason window
    for lo, hi in [(-90, -30), (-30, 0), (0, 30), (30, 60), (60, 90)]:
        add("C 1700-1999 lat %d..%d" % (lo, hi), [e for e in c if lo <= e["lat"] < hi or (hi == 90 and e["lat"] == 90)])
    # 5. Pacific boxes in the Mason window
    add("C 1700-1999 pacific boxes", [e for e in c if S.in_boxes(e)])
    # 6. one onset per volcano per year (removes repeat-eruption clustering within a year)
    seen = set()
    uniq = []
    for e in sorted(c, key=lambda e: e["date"]):
        k = (e["volcano"], yr(e))
        if k not in seen:
            seen.add(k)
            uniq.append(e)
    add("C 1700-1999 one per volcano-year", uniq)

    with open(os.path.join(a.out_dir, "calib_summary.json"), "w") as fh:
        json.dump(S.clean(out), fh, indent=1, default=str)
    log("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
