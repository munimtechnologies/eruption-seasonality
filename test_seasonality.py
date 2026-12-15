# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
"""Unit tests for seasonality.py on hand-built data (no network)."""
import csv
import json
import math
import os
import tempfile
import unittest
from datetime import date

import numpy as np

import seasonality as S


def fake_csv(path, rows):
    cols = ["FID", "Volcano_Number", "Volcano_Name", "Eruption_Number", "Activity_Type", "ExplosivityIndexMax",
            "StartDateYearModifier", "StartDateYear", "StartDateDayModifier", "StartDateMonth", "StartDateDay",
            "StartDateDayUncertainty", "GeoLocation"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for i, r in enumerate(rows):
            w.writerow(["e.%d" % i] + [r.get(c, "") for c in cols[1:]])


def synth_rows(n_volc, per_volc, winter_bias, seed, years=(2000, 2025), lon=-70.0, lat=-30.0):
    rng = np.random.default_rng(seed)
    rows, k = [], 0
    for v in range(n_volc):
        for _ in range(per_volc):
            if rng.random() < winter_bias:
                m = int(rng.choice([11, 12, 1, 2, 3]))
            else:
                m = int(rng.integers(1, 13))
            rows.append({"Volcano_Number": 100000 + v, "Volcano_Name": "V%d" % v, "Eruption_Number": 10000 + k,
                         "Activity_Type": "Confirmed Eruption", "ExplosivityIndexMax": int(rng.integers(0, 4)),
                         "StartDateYear": int(rng.integers(years[0], years[1] + 1)), "StartDateMonth": m,
                         "StartDateDay": int(rng.integers(0, 29)),
                         "GeoLocation": "POINT (%.3f %.3f)" % (lon, lat)})
            k += 1
    return rows


class TestBasics(unittest.TestCase):
    def test_window_fraction(self):
        self.assertAlmostEqual(S.P0, 151.25 / 365.25, places=12)
        f = (np.arange(200000) + 0.5) / 200000
        self.assertAlmostEqual(float(S.in_winter(f).mean()), S.P0, places=4)

    def test_month_edges(self):
        for y in (2001, 2004):
            for m in range(1, 13):
                for d in (1, 15, 28):
                    f = S.year_fraction(date(y, m, d))
                    self.assertEqual(bool(S.in_winter(f)), m in (11, 12, 1, 2, 3), (y, m, d))

    def test_onset_date(self):
        self.assertEqual(S.onset_date(2001, 2, 0), date(2001, 2, 15))
        self.assertEqual(S.onset_date(2001, 2, 31), date(2001, 2, 28))
        self.assertIsNone(S.onset_date(2001, 0, 5))
        self.assertIsNone(S.onset_date(-500, 3, 5))

    def test_rate_ratio(self):
        n = 1000
        w = round(n * S.P0)
        self.assertAlmostEqual(S.rate_ratio(w, n), 1.0, delta=0.01)
        p1 = 1.18 * 151.25 / (1.18 * 151.25 + 214.0)
        self.assertAlmostEqual(S.rate_ratio(p1 * n, n), 1.18, places=9)

    def test_point_and_binom(self):
        self.assertEqual(S.parse_point("POINT (-155.287 19.421)"), (-155.287, 19.421))
        self.assertAlmostEqual(S.binom_sf(0, 10, 0.3), 1.0)
        self.assertAlmostEqual(S.binom_sf(10, 10, 0.5), 0.5 ** 10, places=12)

    def test_rayleigh_uniform_vs_clustered(self):
        f = (np.arange(400) + 0.5) / 400
        self.assertGreater(S.rayleigh(f)["p"], 0.5)
        g = np.full(50, 0.02)
        r = S.rayleigh(g)
        self.assertLess(r["p"], 1e-6)
        self.assertEqual(r["mean_date"][-3:], "Jan")


class TestNull(unittest.TestCase):
    def test_rotation_null_mean(self):
        rng = np.random.default_rng(1)
        f = rng.random(300)
        vidx = rng.integers(0, 40, 300)
        null = S.rotation_null(f, vidx, 40, 4000, 7)
        self.assertAlmostEqual(null.mean(), 300 * S.P0, delta=3.0)

    def test_p_roughly_uniform_under_null(self):
        ps = []
        for s in range(40):
            rows = synth_rows(30, 8, 0.0, seed=100 + s)
            ev = S.eruptions(S.rows_from_csv(_csv_text(rows)))
            res, _ = S.test_sample(ev, n_sim=400, seed=s, boot=False)
            ps.append(res["p_rotation"])
        self.assertLess(sum(p < 0.05 for p in ps), 8)

    def test_detects_strong_winter(self):
        rows = synth_rows(40, 10, 0.6, seed=3)
        ev = S.eruptions(S.rows_from_csv(_csv_text(rows)))
        res, null = S.test_sample(ev, n_sim=2000, seed=1, boot=True)
        self.assertLess(res["p_rotation"], 0.01)
        self.assertGreater(res["RR"], 1.5)
        self.assertEqual(S.grade_replication(res), "REPLICATED")
        lo, hi = res["RR_ci95"]
        self.assertLess(lo, res["RR"])
        self.assertGreater(hi, res["RR"])
        pw = S.power_s1(ev, null, n_cat=50, seed=2, rr=3.0)
        self.assertGreater(pw["power"], 0.8)

    def test_grade_size(self):
        self.assertEqual(S.grade_size((0.9, 1.1)), "18% EXCLUDED")
        self.assertEqual(S.grade_size((1.05, 1.4)), "NO-EFFECT EXCLUDED")
        self.assertEqual(S.grade_size((0.95, 1.3)), "BOTH ALLOWED")


def _csv_text(rows):
    with tempfile.TemporaryDirectory(prefix="mv2-season-") as td:
        p = os.path.join(td, "x.csv")
        fake_csv(p, rows)
        with open(p) as fh:
            return fh.read()


class TestEndToEnd(unittest.TestCase):
    def test_main_local(self):
        rows = synth_rows(30, 6, 0.0, seed=11) + synth_rows(10, 6, 0.0, seed=12, years=(1800, 1990))
        rows.append({"Volcano_Number": 332010, "Volcano_Name": "Kilauea", "Eruption_Number": 1,
                     "Activity_Type": "Confirmed Eruption", "ExplosivityIndexMax": 0, "StartDateYear": 2018,
                     "StartDateMonth": 5, "StartDateDay": 3, "GeoLocation": "POINT (-155.287 19.421)"})
        rows.append({"Volcano_Number": 999, "Activity_Type": "Uncertain Eruption", "StartDateYear": 2010,
                     "StartDateMonth": 1, "StartDateDay": 1})
        with tempfile.TemporaryDirectory(prefix="mv2-season-") as td:
            data = os.path.join(td, "d.csv")
            fake_csv(data, rows)
            out = os.path.join(td, "out")
            old = (S.N_ROT, S.N_BOOT, S.N_POWER)
            S.N_ROT, S.N_BOOT, S.N_POWER = 500, 200, 20
            try:
                rc = S.main(["--out-dir", out, "--data-file", data, "--skip-prereg-check"])
            finally:
                S.N_ROT, S.N_BOOT, S.N_POWER = old
            self.assertEqual(rc, 0)
            js = json.load(open(os.path.join(out, "seasonality_summary.json")))
            self.assertEqual(js["graded"]["S1"]["n"], 181)
            self.assertFalse(js["geo_swapped"])
            for k in ("S1", "S2", "S3", "S4"):
                self.assertIn("grade", js["graded"][k])
            with open(os.path.join(out, "onsets_2000_2025.csv")) as fh:
                self.assertEqual(len(fh.read().strip().splitlines()), 182)


if __name__ == "__main__":
    unittest.main()
