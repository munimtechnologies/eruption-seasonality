# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2)
"""What does Mason et al. (2004)'s "18%" predict for our pre-registered test?

Mason, Pyle, Dade and Jupp (2004, JGR 109 B04206) write that global "seasonal
fluctuations amount to 18% of the historical average monthly eruption rate".
PREREG.md turned that into a November-March rate ratio RR = 1.18. That is one
reading. This script computes the RR that an annual cosine cycle in eruption
rate,  rate(t) = 1 + a cos(2 pi (t - t_peak)),  would give in the PREREG window,
for two readings of "18%":
  amplitude reading: a = 0.18 (rate swings +-18%)
  range reading:     a = 0.09 (peak-to-trough is 18% of the mean)
and for peak dates from mid-January to mid-March (the 2004 press summary put
the northern peak in February-March). It also gives the Rayleigh mean resultant
length R = a/2 of such a cycle and the expected Rayleigh Z = n R^2 for the
2000-2025 sample (n = 943). Report only: this cannot change any grade.

Run:  python claim_reading.py --out results/v1/claim_reading.json
"""
import argparse
import json
import math

YEAR = 365.25
W_START = 304.25 / YEAR          # 1 Nov, as in PREREG.md
W_END = 90.25 / YEAR             # 31 Mar, as in PREREG.md
W = 151.25 / YEAR                # window share of the year, p0 = 0.41410
CENTER = ((W_START + W_END + 1.0) / 2.0) % 1.0   # ~15 Jan (0.0400 yr)

# Peak offsets in days from the window centre (~15 Jan).
PEAKS = [("about 15 Jan", 0.0), ("about 15 Feb", 31.0),
         ("about 1 Mar", 45.0), ("about 15 Mar", 59.0)]
READINGS = [("amplitude (+-18%)", 0.18), ("range (+-9%)", 0.09)]
N_2000_2025 = 943
OBS = {"RR": 0.9549784947814983,
       "RR_ci95": [0.8387660752087446, 1.0859762264408348],
       "rayleigh_R": 0.030098935018766867,
       "rayleigh_Z": 0.8543069735759052}   # from results/v1/seasonality_summary.json


def mean_cos_in_window(offset_days):
    """Mean of cos(2 pi (t - t_peak)) over the Nov-Mar window."""
    x = math.pi * W
    return math.cos(2.0 * math.pi * offset_days / YEAR) * math.sin(x) / x


def expected_rr(a, offset_days):
    m = mean_cos_in_window(offset_days)
    k = W / (1.0 - W)             # rest-of-year mean of cos is -k*m
    return (1.0 + a * m) / (1.0 - k * a * m)


def table():
    rows = []
    for rname, a in READINGS:
        for pname, off in PEAKS:
            rr = expected_rr(a, off)
            rows.append({"reading": rname, "a": a, "peak": pname,
                         "offset_days_from_15_jan": off,
                         "expected_RR": round(rr, 4),
                         "excluded_by_S1_upper_95": rr > OBS["RR_ci95"][1]})
    ray = []
    for rname, a in READINGS:
        R = a / 2.0
        ray.append({"reading": rname, "a": a, "R": R,
                    "expected_Z_n943": round(N_2000_2025 * R * R, 3)})
    return {
        "what": "Expected Nov-Mar rate ratio under two readings of Mason et al. (2004)'s 18%; report only",
        "window_share": W, "window_center_year_fraction": CENTER,
        "observed_2000_2025": OBS,
        "rayleigh_Z_crit_p05_large_n": round(-math.log(0.05), 3),
        "rr_table": rows, "rayleigh_table": ray,
        "note": ("Assumes one global cosine cycle and a northern late-winter peak; a hemisphere-dependent "
                 "phase (press summary: Feb-Mar north, Aug-Sep south) would lower the pooled RR further. "
                 "Rayleigh Z treats onsets as independent; repeat eruptions at one volcano make it approximate."),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    t = table()
    text = json.dumps(t, indent=1)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")


if __name__ == "__main__":
    main()
