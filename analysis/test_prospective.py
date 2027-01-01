# SPDX-License-Identifier: Apache-2.0
# Copyright 2027 MV2, Munim, Inc. (mv2@munimtech.com)
"""Unit tests for prospective.py (P27). Synthetic data only; no network."""
import math
import os
import random
import sys
import unittest
from datetime import date

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prospective as P  # noqa: E402

HEADER = ("FID,Volcano_Number,Volcano_Name,Eruption_Number,Activity_Type,ExplosivityIndexMax,"
          "ExplosivityIndexModifier,ActivityArea,ActivityUnit,StartEvidenceMethod,StartDateYearModifier,"
          "StartDateYear,StartDateYearUncertainty,StartDateDayModifier,StartDateMonth,StartDateDay,"
          "StartDateDayUncertainty,EndDateYearModifier,EndDateYear,EndDateYearUncertainty,EndDateDayModifier,"
          "EndDateMonth,EndDateDay,EndDateDayUncertainty,GeoLocation")


def line(vn, en, atype, method, ymod, y, dmod, m, d, dunc):
    return ",".join(str(x) for x in (
        1, vn, "Test", en, atype, 2, "", "", "", method, ymod, y, "", dmod, m, d, dunc,
        "", "", "", "", "", "", "", '"POINT (10 20)"'))


class T(unittest.TestCase):
    def test_frozen_values_match_cause_v2(self):
        # RR values printed in results/cause-v2/cause_summary.json
        self.assertAlmostEqual(P.rr(349, 856), 0.9739481963258186, places=12)
        self.assertAlmostEqual(P.rr(1479, 3305), 1.146003095779059, places=12)
        self.assertAlmostEqual(P.rr(325, 796), 0.9762945026407677, places=12)
        self.assertAlmostEqual(P.rr(1450, 3237), 1.1480527408695491, places=12)
        self.assertAlmostEqual(P.rr(352, 856), 0.988167388167388, places=12)
        self.assertAlmostEqual(P.rr(1481, 3305), 1.1488110772799767, places=12)
        p1, p0 = P.probs(P.FROZEN["primary"])
        self.assertEqual((p1, p0), (1479 / 3305, 349 / 856))
        self.assertGreater(p1, p0)

    def test_poisson_ci_matches_cause_v2(self):
        lo, hi = P.poisson_ci(349, 856)
        self.assertAlmostEqual(lo, 0.8498270676515391, places=9)
        self.assertAlmostEqual(hi, 1.116197783329804, places=9)

    def test_window_edges(self):
        self.assertFalse(P.is_winter(date(2025, 10, 31)))
        self.assertTrue(P.is_winter(date(2025, 11, 1)))
        self.assertTrue(P.is_winter(date(2026, 3, 31)))
        self.assertFalse(P.is_winter(date(2026, 4, 1)))
        self.assertFalse(P.is_winter(date(2028, 10, 31)))
        self.assertTrue(P.is_winter(date(2028, 11, 1)))
        # graded-window quirk kept on purpose: leap-year 31 March is outside the fraction window
        self.assertFalse(P.is_winter(date(2028, 3, 31)))
        self.assertTrue(P.is_winter(date(2028, 3, 31), "month"))
        self.assertTrue(P.is_winter(date(2027, 1, 15), "month"))
        self.assertFalse(P.is_winter(date(2027, 7, 15), "month"))

    def test_llr_sign_and_zero(self):
        p1, p0 = P.probs(P.FROZEN["primary"])
        self.assertEqual(P.llr(0, 0, p1, p0), 0.0)
        self.assertGreater(P.llr(448, 1000, p1, p0), 0.0)   # winter share near p_return (0.4475)
        self.assertLess(P.llr(408, 1000, p1, p0), 0.0)      # winter share near p_stop (0.4077)
        a, b = math.log(p1 / p0), math.log((1 - p1) / (1 - p0))
        self.assertAlmostEqual(P.llr(3, 5, p1, p0), 3 * a + 2 * b, places=12)

    def test_strict_filter(self):
        rows = [
            line(1, 1, "Confirmed Eruption", "Observations: Reported", "", 2026, "", 1, 10, ""),   # keep
            line(1, 2, "Confirmed Eruption", "Observations: Reported", "", 2026, "", 7, 0, "15"),  # keep, day->15
            line(2, 3, "Confirmed Eruption", "Observations: Seismicity", "", 2026, "", 2, 31, ""),  # keep, Feb 28
            line(2, 4, "Confirmed Eruption", "Observations: Reported", "", 2026, "", 3, 5, "16"),  # drop: unc 16
            line(3, 5, "Confirmed Eruption", "Observations: Reported", "", 2026, "?", 3, 5, ""),   # drop: day mod
            line(3, 6, "Confirmed Eruption", "Observations: Reported", "?", 2026, "", 3, 5, ""),   # drop: year mod
            line(4, 7, "Uncertain Eruption", "Observations: Reported", "", 2026, "", 3, 5, ""),    # drop: type
            line(4, 8, "Confirmed Eruption", "Observations: Reported", "", 2026, "", "", 5, ""),   # drop: no month
        ]
        on = P.strict_onsets(P.rows_from_csv(HEADER + "\n" + "\n".join(rows) + "\n"))
        self.assertEqual([e["eruption"] for e in on], [1, 2, 3])
        self.assertEqual(on[1]["date"], date(2026, 7, 15))
        self.assertEqual(on[2]["date"], date(2026, 2, 28))
        self.assertEqual([e["mclass"] for e in on], ["reported", "reported", "instrumental"])

    def test_namespaced_header(self):
        hdr = ",".join("GVP-VOTW:" + h for h in HEADER.split(","))
        rows = [line(1, 1, "Confirmed Eruption", "Observations: Reported", "", 2020, "", 12, 1, "")]
        on = P.strict_onsets(P.rows_from_csv(hdr + "\n" + rows[0] + "\n"))
        self.assertEqual(len(on), 1)

    def test_calibration_never_sees_holdout(self):
        on = [{"volcano": 1, "date": date(2025, 12, 31), "mclass": "reported"},
              {"volcano": 1, "date": date(2026, 1, 1), "mclass": "reported"},
              {"volcano": 2, "date": date(2027, 5, 1), "mclass": "reported"}]
        cal = P.calibration_sample(on)
        self.assertEqual([e["date"] for e in cal], [date(2025, 12, 31)])
        hold = P.holdout_sample(on, date(2026, 12, 31))
        self.assertEqual([e["date"] for e in hold], [date(2026, 1, 1)])

    def test_look_dates(self):
        self.assertEqual(P.look_def(1), (date(2027, 7, 1), date(2026, 12, 31)))
        self.assertEqual(P.look_def(2), (date(2028, 2, 1), date(2027, 12, 31)))
        self.assertEqual(P.look_def(3), (date(2029, 2, 1), date(2028, 12, 31)))
        with self.assertRaises(ValueError):
            P.look_def(0)

    def test_verdict(self):
        self.assertEqual(P.verdict(2.4), "RETURN SUPPORTED")
        self.assertEqual(P.verdict(-2.4), "STOP SUPPORTED")
        self.assertEqual(P.verdict(1.2), "UNDECIDED, leans RETURN")
        self.assertEqual(P.verdict(-1.2), "UNDECIDED, leans STOP")
        self.assertEqual(P.verdict(0.5), "UNDECIDED")
        weak = {"share_pos": 0.90, "share_neg": 0.10}
        self.assertEqual(P.verdict(2.4, weak), "UNDECIDED, leans RETURN")

    def test_volcano_boot(self):
        # every volcano has the same 1-of-2 winter split -> every resample is identical
        s = []
        for v in range(10):
            s.append({"volcano": v, "date": date(2026, 1, 10), "mclass": "reported"})
            s.append({"volcano": v, "date": date(2026, 7, 10), "mclass": "reported"})
        p1, p0 = P.probs(P.FROZEN["primary"])
        b = P.volcano_boot(s, "fraction", p1, p0, random.Random(1), B=200)
        self.assertAlmostEqual(b["rr95"][0], P.rr(10, 20), places=12)
        self.assertAlmostEqual(b["rr95"][1], P.rr(10, 20), places=12)
        self.assertEqual(b["share_pos"], 1.0)  # winter share 0.5 > both hypotheses -> LLR > 0

    def test_power_small_n_is_weak(self):
        p1, p0 = P.probs(P.FROZEN["primary"])
        an = P.analytic_power(66, p1, p0)
        self.assertLess(an["if_return"]["p_right_sign"], 0.70)
        self.assertLess(an["if_return"]["p_decide_right"], 0.01)
        big = P.analytic_power(3000, p1, p0)  # by hand: mean 9.75, sd 4.43 -> 0.986
        self.assertGreater(big["if_return"]["p_right_sign"], 0.95)

    def test_score_runs(self):
        s = [{"volcano": 1, "date": date(2026, 1, 10), "mclass": "reported"},
             {"volcano": 2, "date": date(2026, 6, 10), "mclass": "instrumental"},
             {"volcano": 3, "date": date(2026, 12, 10), "mclass": "reported"}]
        res = P.score(s, random.Random(2))
        self.assertEqual((res["primary"]["W"], res["primary"]["n"]), (2, 3))
        self.assertEqual((res["reported"]["W"], res["reported"]["n"]), (2, 2))
        self.assertTrue(math.isnan(res["reported"]["RR"]))


if __name__ == "__main__":
    unittest.main()
