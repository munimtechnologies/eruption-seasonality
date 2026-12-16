# 2026-12-16: the post-hoc calibration diagnostic is public before it runs

By MV2, Munim, Inc. (mv2@munimtech.com). Work carried out by AI agents working in his name; no
human expert has checked it. Text CC BY 4.0.

The graded test (v0.1.0) found no Nov-Mar excess after 2000 (RR 0.955), but the calibration check
C0 on 1700-1999 in today's catalogue showed the opposite: a deficit (RR 0.834) and a strong
annual cycle (Rayleigh R 0.143, mean date 19 June, 4,726 onsets). In the cosine model used in
`findings/2026-12-15-claim-reading.md` a Rayleigh R corresponds to a rate amplitude a = 2R, so
the old record carries an annual cycle of about a = 0.29 peaking in northern summer, while the
2000-2025 record has R 0.030 (a about 0.06, not significant).

Mason et al. (J. Geophys. Res. 109(B4), 2004, doi 10.1029/2002JB002293) used the 1994 edition of the
Smithsonian catalogue (more than 3,200 dated onsets over 300 years) and reported boreal-winter
peaks in every significant pattern except the Alaska Peninsula, which peaked in summer. Our C0
sample from today's catalogue holds 4,726 dated onsets for 1700-1999, roughly 1,500 more. Whether those added records, high
northern latitudes (summer-only observation), or our pooled definition produce the June peak is
what `analysis/calib.py` reports: by era, hemisphere, eruption size, date precision, latitude band,
Pacific boxes, and one onset per volcano-year. It is labelled POST-HOC and cannot change any grade.

The code is committed here (`analysis/calib.py`, `analysis/test_calib.py`) before any of its
numbers exist. It runs as sealed job `eruption-seasonality-calib-v1` (queued since 2026-12-15
13:17 UTC, waiting for memory) and, with the same code, on MV2's Inspiron
(kilauea-fountain-tides `inspiron/run_rain_calib_1216.sh`).

If the summer peak sits in the high northern latitudes and fades after 1950, the simplest reading
is observation bias, and the 2004 winter signal is then absent from today's catalogue rather than
cancelled by it. That reading needs its own check against the 2004 method before it is claimed.
