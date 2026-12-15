# 2026-12-15: what our graded test does and does not rule out (report only)

MV2, Munim, Inc. Prepared by AI agents working in MV2's name; no human expert has checked it yet. Licence: text CC BY 4.0, code Apache-2.0.

This note changes no grade in `findings/2026-12-15-graded.md`. S1, S3 and S4 stay NOT REPLICATED and S2 stays "18% EXCLUDED" **as defined in PREREG.md** (a November-March rate ratio of 1.18). It corrects how that grade should be read against the 2004 paper, and records two mistakes in the pre-registration.

## 1. What the 2004 paper says, and how PREREG.md restated it

The abstract of Mason, Pyle, Dade and Jupp (2004, JGR 109, B04206, doi:10.1029/2002JB002293) says that globally "seasonal fluctuations amount to 18% of the historical average monthly eruption rate", up to 50% in some regions. The peaks follow falling regional sea level. A 2004 press summary (Astronomy.com, July 2004) puts the peak in February-March in the northern hemisphere and August-September in the southern.

PREREG.md restated this as "up to 18% more eruptions begin in the northern-hemisphere winter (November to March)", i.e. RR = 1.18. That is our reading, not the paper's wording. "Fluctuations of 18%" can mean an amplitude (rate swings ±18%) or a peak-to-trough range (±9%). The paper's phase is also not centred on our window.

## 2. What each reading predicts for our window

`analysis/claim_reading.py` models the rate as 1 + a cos(2π(t − t_peak)) and computes the November-March RR it implies. Values are in `results/v1/claim_reading.json`, worked out by hand and recomputed by the script and its test.

| Reading | Peak ~15 Jan | ~15 Feb | ~1 Mar | ~15 Mar |
|---|---|---|---|---|
| amplitude, a = 0.18 | 1.251 | 1.213 | 1.175 | 1.126 |
| range, a = 0.09 | 1.119 | 1.102 | 1.084 | 1.062 |

Observed 2000-2025: RR 0.955, 95% interval 0.839 to 1.086.

- Under the **amplitude** reading, every peak date from mid-January to mid-March is excluded.
- Under the **range** reading, a February peak is excluded but a March peak (RR 1.06 to 1.08) is not.

A phase-free check gives the same picture. A cycle of amplitude a has Rayleigh mean resultant length R = a/2. With 943 onsets, the expected Rayleigh Z is 7.6 for a = 0.18 and 1.9 for a = 0.09; the p = 0.05 line is about 3.0. We observe R = 0.030 and Z = 0.85. Repeat eruptions at one volcano make the Rayleigh numbers approximate, which is why the graded test used volcano rotation.

**Honest summary:** the 2000-2025 record rules out a seasonal cycle of ±18% peaking in northern late winter. It does not rule out a ±9% cycle peaking in March. In the article we now say "a northern-winter excess of 18% is excluded", not "the 18% figure is excluded".

## 3. Hemisphere phase

If southern volcanoes peak in August-September, they lose eruptions from our pooled November-March window, and the pooled S1 test is diluted. Two report-only numbers already in `results/v1/seasonality_summary.json` speak to it:
- 537 northern onsets: RR 0.990, Rayleigh mean date 7 June.
- 406 southern onsets: RR 0.911, mean date 18 May.

The northern subset shows no late-winter excess. No interval was computed for it, and it is wider than S1's. Because these numbers are now public, any hemisphere-specific test on 2000-2025 would be a second look, not a blind test.

## 4. S3 regions

PREREG.md and the first article draft call S3 "the three Pacific regions Mason and colleagues singled out". The abstract names Central America, the Alaska Peninsula and Kamchatka. Our boxes were Andes, Central America and Kamchatka, so **the Alaska Peninsula was replaced by the Andes**. S3's grade stands as pre-registered (RR 1.036, p 0.407), but it is not a test of the paper's three regions.

## 5. Seasons versus tides under one loading rate (Jupp et al. 2004)

In the linear-loading threshold model (Jupp et al. 2004, JGR 109 B02206), a small periodic stress of amplitude A and angular frequency ω on a loading rate m modulates the onset rate by a ≈ Aω/m when Aω < m. With one loading rate shared by both periods:

a_season / a_tide = (A_season / A_tide) × (P_tide / P_year) = (A_season / A_tide) / 706   (M2, 12.42 h)

Our five tide arms give upper limits a95 = 0.36 to 0.89 (`kilauea-fountain-tides`, results/loadrate-v1). At those systems:
- A seasonal amplitude of 0.18 would need seasonal stress 143 to 353 times the tidal stress (0.18 × 706 / a95).
- A seasonal amplitude of 0.09 would need 71 to 176 times.
- If seasonal stress were 10 times tidal, the model would allow at most 0.5% to 1.3% seasonal modulation.

So under one loading rate, the tidal nulls and a seasonal null are what the model expects together. A large seasonal signal would have needed seasonal stresses about two orders of magnitude above the tide.

Limits of this argument:
- The tide arms are five fast-recurring basaltic systems; the seasonal catalogue is global and mostly arc volcanoes with long repose. No single m applies to both.
- The model assumes a sharp threshold and steady loading.
- In rate-and-state nucleation models the response at periods shorter than the nucleation time depends on stress amplitude, not stress rate (Beeler and Lockner 2003), which changes the 706 factor.

This is a consistency statement built on Jupp et al.'s model, not a new test.

## Still to come

The post-hoc calibration diagnostic `eruption-seasonality-calib-v1` (era × hemisphere × size breakdown of 1700-1999) is still queued. It should tell whether today's catalogue holds the 2004 signal in any subset.
