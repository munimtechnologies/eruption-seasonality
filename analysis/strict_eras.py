#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
"""POST-HOC, report-only follow-up to analysis/calib.py (written 2026-12-31).

calib-v1 found that in today's GVP catalogue the 1700-1999 onsets with precise dates (no
modifier, day uncertainty <= 15 d) show a November-March excess (RR 1.133, rotation p 0.0004,
mean date 10 Feb), while the whole 1700-1999 sample shows a deficit with a large July pile of
imprecisely dated entries. This script asks, era by era and hemisphere by hemisphere, whether the
precisely dated winter excess persists after 1950 and after 2000, and describes the July pile.
Nothing here changes the graded v0.1.0 results.
"""
import argparse
import json
import os
import sys

import calib as C
import seasonality as S

ERAS = [(1700, 1799), (1800, 1899), (1900, 1949), (1950, 1999), (2000, 2025), (1700, 1999)]


def strict(e):
    return not e["mod"] and (e["day_unc"] is None or e["day_unc"] <= 15)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    logf = open(os.path.join(a.out_dir, "strict.log"), "a")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    log("strict_eras POST-HOC exploratory, not pre-registered")
    rows, meta = S.download_gvp(a.out_dir, log)
    if rows is None:
        log("REFUSED DATA-UNAVAILABLE")
        return 4
    log("DATA sha256 %s" % meta.get("sha256"))
    allx = S.eruptions(rows)
    kil = [e for e in allx if e["volcano"] == 332010 and e["lon"] is not None]
    if kil and abs(kil[0]["lon"] + 155.3) > 1.0 and abs(kil[0]["lat"] + 155.3) < 1.0:
        for e in allx:
            e["lon"], e["lat"] = e["lat"], e["lon"]
    has_lat = [e for e in allx if e["lat"] is not None]
    out = {"label": "POST-HOC EXPLORATORY; graded results unchanged", "data": meta, "rows": [], "july_pile": {}}
    seed = [888000]

    def add(name, sample):
        seed[0] += 1
        r = C.summarize(name, sample, seed[0])
        out["rows"].append(r)
        log(C.fmt(r))

    for lo, hi in ERAS:
        era = [e for e in has_lat if lo <= e["date"].year <= hi]
        st = [e for e in era if strict(e)]
        add("strict %d-%d all" % (lo, hi), st)
        add("strict %d-%d north" % (lo, hi), [e for e in st if e["lat"] >= 0])
        add("strict %d-%d south" % (lo, hi), [e for e in st if e["lat"] < 0])
        add("loose %d-%d all" % (lo, hi), [e for e in era if not strict(e)])
        seen, uniq = set(), []
        for e in sorted(st, key=lambda e: e["date"]):
            k = (e["volcano"], e["date"].year)
            if k not in seen:
                seen.add(k)
                uniq.append(e)
        add("strict %d-%d one per volcano-year" % (lo, hi), uniq)

    # Describe the July pile in 1700-1999
    c = [e for e in has_lat if 1700 <= e["date"].year <= 1999]
    jul = [e for e in c if e["date"].month == 7]
    by_day = {}
    for e in jul:
        by_day[e["date"].day] = by_day.get(e["date"].day, 0) + 1
    uncs = sorted(e["day_unc"] for e in jul if e["day_unc"] is not None)
    mods = {}
    for e in jul:
        mods[e["mod"] or "(none)"] = mods.get(e["mod"] or "(none)", 0) + 1
    out["july_pile"] = {
        "n_july_1700_1999": len(jul),
        "n_july_strict": sum(1 for e in jul if strict(e)),
        "july_by_day_top": sorted(by_day.items(), key=lambda kv: -kv[1])[:5],
        "day_uncertainty_quantiles": [uncs[int(q * (len(uncs) - 1))] for q in (0.1, 0.25, 0.5, 0.75, 0.9)] if uncs else [],
        "n_with_day_uncertainty": len(uncs),
        "modifiers": mods,
    }
    log("JULY %s" % json.dumps(out["july_pile"]))
    with open(os.path.join(a.out_dir, "strict_summary.json"), "w") as fh:
        json.dump(S.clean(out), fh, indent=1, default=str)
    log("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
