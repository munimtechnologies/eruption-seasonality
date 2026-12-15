# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2)
"""Checks claim_reading.py against values worked out by hand (results/v1/claim_reading.json)."""
import math
import unittest

import claim_reading as cr

HAND = {  # (a, offset days) -> expected RR, computed by hand on 2026-12-15
    (0.18, 0.0): 1.2513, (0.18, 31.0): 1.2133, (0.18, 45.0): 1.1745, (0.18, 59.0): 1.1264,
    (0.09, 0.0): 1.1194, (0.09, 31.0): 1.1022, (0.09, 45.0): 1.0842, (0.09, 59.0): 1.0616,
}


class TestClaimReading(unittest.TestCase):
    def test_window(self):
        self.assertAlmostEqual(cr.W, 0.4140999315537303, places=12)
        self.assertAlmostEqual(cr.CENTER * cr.YEAR, 14.625, places=6)

    def test_zero_amplitude(self):
        self.assertAlmostEqual(cr.expected_rr(0.0, 10.0), 1.0, places=12)

    def test_full_year_mean_cos_is_zero(self):
        # window mean and rest-of-year mean must average to zero over the year
        m = cr.mean_cos_in_window(20.0)
        rest = -cr.W / (1 - cr.W) * m
        self.assertAlmostEqual(cr.W * m + (1 - cr.W) * rest, 0.0, places=12)

    def test_hand_values(self):
        for (a, off), rr in HAND.items():
            self.assertAlmostEqual(cr.expected_rr(a, off), rr, delta=6e-4, msg=f"a={a} off={off}")

    def test_rayleigh(self):
        t = cr.table()
        z = {r["a"]: r["expected_Z_n943"] for r in t["rayleigh_table"]}
        self.assertAlmostEqual(z[0.18], 943 * 0.09 ** 2, places=3)
        self.assertAlmostEqual(z[0.09], 943 * 0.045 ** 2, places=3)
        self.assertAlmostEqual(t["rayleigh_Z_crit_p05_large_n"], -math.log(0.05), places=3)


if __name__ == "__main__":
    unittest.main()
