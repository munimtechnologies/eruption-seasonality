# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 MV2, Munim, Inc. (mv2@munimtech.com)
import unittest
from datetime import date

import numpy as np

import cause as K


def ev(y, m, volcano=1, mod="", unc=None, d=15, mclass="reported"):
    return {"date": date(y, m, d), "volcano": volcano, "mod": mod, "day_unc": unc, "mclass": mclass}


class T(unittest.TestCase):
    def setUp(self):
        K.WINDOW["mode"] = "fraction"

    def tearDown(self):
        K.WINDOW["mode"] = "fraction"

    def test_rr_matches_strict_v1(self):
        # strict 1800-1899 all in strict-v1: W=414, n=922, RR=1.1530682631613196
        self.assertAlmostEqual(K.rr_from_counts(414, 922), 1.1530682631613196, places=9)
        self.assertAlmostEqual(K.rr_from_counts(349, 856), 0.9739481963258186, places=9)

    def test_no_season_gives_one(self):
        n = 365.25 * 4
        w = n * K.P0
        self.assertAlmostEqual(K.rr_from_counts(w, n), 1.0, places=9)

    def test_strict(self):
        self.assertTrue(K.strict(ev(1900, 1)))
        self.assertTrue(K.strict(ev(1900, 1, unc=15)))
        self.assertFalse(K.strict(ev(1900, 1, unc=16)))
        self.assertFalse(K.strict(ev(1900, 1, mod="?")))

    def test_winter(self):
        for mode in ("fraction", "month"):
            K.WINDOW["mode"] = mode
            self.assertEqual([m for m in range(1, 13) if K.is_winter(ev(1900, m))], [1, 2, 3, 11, 12])

    def test_window_edges(self):
        # The graded window (seasonality.py) leaves out 31 March in leap years only.
        self.assertFalse(K.is_winter(ev(2004, 3, d=31), "fraction"))
        self.assertTrue(K.is_winter(ev(2004, 3, d=31), "month"))
        self.assertTrue(K.is_winter(ev(2003, 3, d=31), "fraction"))
        self.assertTrue(K.is_winter(ev(2004, 3, d=30), "fraction"))
        for y in (2003, 2004):
            for mode in ("fraction", "month"):
                self.assertFalse(K.is_winter(ev(y, 10, d=31), mode))
                self.assertTrue(K.is_winter(ev(y, 11, d=1), mode))
                self.assertTrue(K.is_winter(ev(y, 12, d=31), mode))
                self.assertTrue(K.is_winter(ev(y, 1, d=1), mode))
                self.assertFalse(K.is_winter(ev(y, 4, d=1), mode))

    def test_method_class(self):
        self.assertEqual(K.method_class("Observations: Reported"), "reported")
        self.assertEqual(K.method_class("Observations: Satellite (infrared)"), "instrumental")
        self.assertEqual(K.method_class("Isotopic: 14C (calibrated)"), "other")
        self.assertEqual(K.method_class(""), "other")

    def test_poisson_ci_brackets(self):
        # RR * exp(+-1.96 * sqrt(1/414 + 1/508)). v1 of this test held 1.0288/1.2923, a hand-arithmetic slip.
        lo, hi = K.poisson_ci(414, 922)
        self.assertLess(lo, K.rr_from_counts(414, 922))
        self.assertGreater(hi, K.rr_from_counts(414, 922))
        self.assertAlmostEqual(lo, 1.0127, places=3)
        self.assertAlmostEqual(hi, 1.3128, places=3)
        lo, hi = K.poisson_ci(349, 856)
        self.assertAlmostEqual(lo, 0.8498, places=3)
        self.assertAlmostEqual(hi, 1.1162, places=3)

    def test_scan_finds_step(self):
        rng = np.random.default_rng(1)
        years = np.repeat(np.arange(1900, 2026), 20)
        p = np.where(years >= 2000, 0.40, 0.55)
        y = (rng.random(len(years)) < p).astype(float)
        cuts = list(range(1950, 2016))
        llr = K.scan_llr(years, y, cuts)
        self.assertTrue(abs(cuts[int(np.argmax(llr))] - 2000) <= 10)
        self.assertGreater(llr.max(), 5)

    def test_logit_trend_sign(self):
        rng = np.random.default_rng(2)
        t = rng.random(5000)
        p = 1 / (1 + np.exp(-(0.2 - 1.0 * t)))
        y = (rng.random(5000) < p).astype(float)
        beta, ll = K.fit_logit(np.column_stack([np.ones_like(t), t]), y)
        self.assertLess(beta[1], -0.5)
        self.assertLess(ll, 0)

    def test_models_prefer_step(self):
        rng = np.random.default_rng(3)
        smp = []
        for yr in range(1800, 2026):
            for i in range(15):
                p = 0.50 if yr < 2000 else 0.30
                m = 1 if rng.random() < p else 6
                smp.append(ev(yr, m, volcano=i))
        res = K.models(smp)
        self.assertLess(res["step2000"]["aic"], res["trend"]["aic"])

    def test_cluster_boot_and_joint(self):
        rng = np.random.default_rng(4)
        pre = [ev(1900, 1 if (i % 2) else 6, volcano=i % 40) for i in range(400)]
        post = [ev(2010, 1 if (i % 3 == 0) else 6, volcano=i % 40) for i in range(300)]
        lo, hi = K.cluster_boot_ci(pre, rng, B=500)
        rr = K.rr_from_counts(*K.counts(pre))
        self.assertLessEqual(lo, rr)
        self.assertGreaterEqual(hi, rr)
        ratio, blo, bhi, share = K.joint_boot_ratio(pre, post, rng, B=500)
        self.assertLess(ratio, 1)
        self.assertLessEqual(blo, ratio)
        self.assertGreaterEqual(bhi, ratio)
        self.assertGreaterEqual(share, 0.0)

    @staticmethod
    def _synthetic(post_cut):
        # 37 volcanoes x 20 onsets per period. Every volcano gets the same winter count
        # (12/20 before; post_cut*2/20 after), so the bootstrap ratio is the same in every resample.
        st = []
        for i in range(37 * 20):
            v = i % 37
            st.append(ev(1900, 1 if (7 * i) % 10 < 6 else 6, volcano=v))
            st.append(ev(2010, 1 if (7 * i) % 10 < post_cut else 6, volcano=v))
        st.append(ev(1950, 6, volcano=99, mclass="instrumental"))
        return st

    def test_order_check_drop(self):
        rng = np.random.default_rng(5)
        res = K.order_check(self._synthetic(3), rng)
        self.assertEqual(res["same_volcanoes"]["n_volcanoes"], 37)
        self.assertAlmostEqual(res["reported_only"]["ratio"], (6 / 14) / (12 / 8), places=9)
        self.assertEqual(res["reported_only"]["share_ge_1"], 0.0)
        self.assertTrue(res["reported_only"]["pass"])
        self.assertTrue(res["same_volcanoes"]["pass"])
        self.assertTrue(res["survives"])

    def test_order_check_no_drop(self):
        rng = np.random.default_rng(6)
        res = K.order_check(self._synthetic(6), rng)
        self.assertAlmostEqual(res["reported_only"]["ratio"], 1.0, places=9)
        self.assertFalse(res["reported_only"]["pass"])
        self.assertFalse(res["survives"])


if __name__ == "__main__":
    unittest.main()
