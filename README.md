# eruption-seasonality

Do volcanic eruptions still begin more often in the northern-hemisphere winter? This is a
pre-registered, out-of-sample test of Mason, Pyle, Dade and Jupp (2004), "Seasonality of volcanic
eruptions" (J. Geophys. Res. 109, B04206, https://doi.org/10.1029/2002JB002293). They found up to
18% more eruption onsets from November to March in the Smithsonian catalogue for 1700-1999. We test
the same claim on eruptions that began from 2000 to 2025, which their catalogue did not contain.

By MV2, Munim, Inc. (mv2@munimtech.com). The work is carried out by AI agents working in his name
and has not been checked by a human expert. Code Apache-2.0; text and derived tables CC BY 4.0.

## Status

- 2026-12-15: rules written and published in [PREREG.md](PREREG.md) before any eruption record
  from 2000-2025 was downloaded. The sealed job (`sealed-job.json`) refuses to analyse anything
  unless PREREG.md is public here byte for byte.
- 2026-12-15 (v0.1.0): graded, see [findings/2026-12-15-graded.md](findings/2026-12-15-graded.md) and
  `results/v1/`. S1 NOT REPLICATED (RR 0.955, CI 0.839-1.086), S2 "18% EXCLUDED", S3 and S4 NOT
  REPLICATED. The report-only calibration C0 on 1700-1999 did not show the published winter excess
  either (RR 0.834, a deficit), so the out-of-sample null must be read with that in mind.

## Files

- `PREREG.md`: question, data, statistic, null, graded predictions S1-S4, report-only checks.
- `seasonality.py`: downloads the GVP Holocene eruption list (WFS), freezes its SHA-256 and
  computes everything. Python 3.12, numpy.
- `test_seasonality.py`: unit tests on hand-built data (`python -m unittest -v test_seasonality`).

## Prior work searched (2026-12-15)

- Web search, "seasonality of volcanic eruptions out-of-sample test eruptions after 2000 Global
  Volcanism Program Mason 2004 replication": found the original paper and its press coverage, no
  re-test on post-2000 eruptions.
- Web search, "volcanic eruption onset seasonality annual cycle global catalogue reanalysis
  2015..2026": found Mason et al. 2004, the Etna reporting-bias test (Geophys. J. Int. 179, 655,
  2009), and ice-core timing work; no out-of-sample re-test.
- Closest related work: Jupp, Pyle, Mason and Dade (2004), J. Geophys. Res. 109, B02206,
  https://doi.org/10.1029/2003JB002584 (the statistical model); Christiansen et al. (2005,
  Earth Planet. Sci. Lett.), seasonal seismicity at western US volcanic centres
  (https://www.usgs.gov/publications/seasonal-seismicity-western-united-states-volcanic-centers); Bebbington (2010),
  trends and clustering in eruption onsets, https://doi.org/10.1029/2009JB006581.

## Data credit

Global Volcanism Program, Volcanoes of the World, Smithsonian Institution
(https://volcano.si.edu). The job records the download time and SHA-256 of the file it used.

## Related

Our five tests of Earth-tide timing of eruption and dike onsets:
https://github.com/munimtechnologies/kilauea-fountain-tides
