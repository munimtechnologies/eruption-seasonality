# SPDX-License-Identifier: Apache-2.0
import os
import tempfile
import unittest

import calib as K
import seasonality as S


def make_csv(rows):
    head = ("Volcano_Number,Volcano_Name,Eruption_Number,Activity_Type,StartDateYear,StartDateMonth,"
            "StartDateDay,ExplosivityIndexMax,GeoLocation,StartDateYearModifier,StartDateDayModifier,"
            "StartDateDayUncertainty\n")
    lines = [head]
    for v, y, m, d, vei, lon, lat in rows:
        lines.append("%d,V%d,%d,Confirmed Eruption,%d,%d,%d,%d,POINT (%s %s),,,\n" % (v, v, y, y, m, d, vei, lon, lat))
    return "".join(lines)


class TestCalib(unittest.TestCase):
    def test_main_local(self):
        rows = []
        for v in range(1, 40):
            for y in (1750, 1850, 1920, 1970, 2005, 2015):
                rows.append((v, y, (v + y) % 12 + 1, 10, 1, 10.0 if v % 2 else -10.0, 20.0 if v % 3 else -20.0))
        with tempfile.TemporaryDirectory(prefix="mv2-calib-test-") as tmp:
            data = os.path.join(tmp, "d.csv")
            with open(data, "w", encoding="utf-8") as fh:
                fh.write(make_csv(rows))
            out = os.path.join(tmp, "out")
            rc = K.main(["--out-dir", out, "--data-file", data])
            self.assertEqual(rc, 0)
            self.assertTrue(os.path.exists(os.path.join(out, "calib_summary.json")))

    def test_months(self):
        import datetime
        s = [{"date": datetime.date(2000, 3, 1)}, {"date": datetime.date(2001, 3, 9)}]
        m = K.months(s)
        self.assertEqual(m[2], 2)
        self.assertEqual(sum(m), 2)


if __name__ == "__main__":
    unittest.main()
