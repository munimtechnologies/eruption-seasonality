# Era by era: the precisely dated winter excess stops at 2000; it does not fade

MV2, Munim, Inc. Written 2026-12-31. POST-HOC and exploratory: the graded v0.1.0 results are unchanged.
Licence: text CC BY 4.0, code Apache-2.0. The work was carried out by AI agents working in MV2's name. No human expert has checked it yet.

> **Corrections (2026-12-31, later the same day; see `findings/2026-12-31-cause-v1-failed.md`).**
> 1. The 1800-1899 Poisson interval was a hand-arithmetic slip. It read 1.029-1.292; the correct value is **1.013-1.313**. Fixed below, in `plots/strict_era_rr.csv` and in the SVG.
> 2. RR here uses the graded window from `seasonality.py`, which leaves out onsets dated 31 March in leap years (3 in 2000-25). With calendar months, 2000-25 is RR 0.988, not 0.974. The drop ratio becomes 0.860 (z -1.94, p 0.053) instead of 0.850 (z -2.09, p 0.037). So the abrupt stop is borderline, even before clustering by volcano is counted.

## The question (MV2's order, 2026-12-31)
Does the November-March excess in precisely dated eruption onsets **fade steadily before 2000**? A steady fade would point to an
artefact of old eyewitness records. Or does it **stop abruptly**? That would point to something else.

## Data and method
- Job `eruption-seasonality-strict-v1` ran 2026-12-31 03:34-03:41 UTC on the Dell. Code: `analysis/strict_eras.py`.
  Outputs: `results/strict-v1/strict.log` and `strict_summary.json`.
- Data: the Smithsonian GVP Holocene eruptions table via WFS, downloaded 2026-12-31 03:38 UTC, 11,113 rows,
  sha256 `b7074b5da36e086a9b52c1991568c5dbcd05378885f8164091c02afbd74cb2e9`. The raw CSV is 2.18 MB, over the 2 MB repo limit, so only its hash is kept.
- "Strict" onsets: confirmed eruptions with no year or day modifier and a day uncertainty of at most 15 days.
- RR is the Nov-Mar onset rate per day divided by the rest-of-year rate per day: \(RR = \frac{W}{n-W}\cdot\frac{214}{151.25}\). RR 1 means no season.
- p is the rotation test for a winter excess, as before.
- The 95% intervals below are Poisson intervals worked out by hand from W and n (`plots/strict_era_rr.csv`). They ignore clustering by volcano.
  Cluster-bootstrap intervals come from the follow-up job below.

## Result

| era | n | RR (strict) | 95% CI (Poisson) | rotation p | RR, one onset per volcano-year | north | south |
|---|---|---|---|---|---|---|---|
| 1700-1799 | 232 | 0.981 | 0.755-1.275 | 0.58 | 0.947 | 0.881 | 1.324 |
| 1800-1899 | 922 | 1.153 | 1.013-1.313 | 0.026 | 1.158 | 1.031 | 1.303 |
| 1900-1949 | 984 | 1.163 | 1.026-1.319 | 0.005 | 1.162 | 1.229 | 1.087 |
| 1950-1999 | 1,399 | 1.129 | 1.016-1.255 | 0.009 | 1.145 | 1.114 | 1.148 |
| 2000-2025 | 856 | 0.974 | 0.850-1.116 | 0.66 | 0.982 | 1.002 | 0.937 |
| 1800-1999 pooled | 3,305 | 1.146 | 1.070-1.227 | | | | |

Plot: `plots/strict_era_rr.svg`. Values: `plots/strict_era_rr.csv`.

**Verdict: no steady fade. The excess holds flat from 1800 to 1999 and stops at 2000.**
- An old-eyewitness artefact predicts the excess is largest in the oldest records and shrinks toward the present. The data show the opposite.
  - The oldest era (1700s, n 232) has no excess: RR 0.98.
  - The three eras from 1800 to 1999 sit at 1.13-1.16. The 1950-99 vs 1800s ratio is 0.979 (z = -0.26).
  - Then 2000-2025 falls to 0.97.
- Size of the break: 2000-25 vs pooled 1800-1999 gives a ratio of 0.850 (z = -2.09, two-sided p ≈ 0.037), using Poisson errors that ignore clustering.
  With calendar-month windows it is 0.860 (z -1.94, p ≈ 0.053); see correction 2.
  The 2000-25 interval (0.850-1.116) does not include the 1800-1999 level (1.146) or Mason's 18%.
- The same pattern holds with one onset per volcano-year (1.158 / 1.162 / 1.145, then 0.982).
  It also holds in each hemisphere: both drop to about 1 after 2000, although the hemisphere eras are noisy.
- This agrees with Mason et al. (2004, JGR, doi 10.1029/2002JB002293). They reported the pattern in each of the 18th, 19th and 20th centuries and argued
  against a reporting bias. In today's catalogue we see it in the 19th and 20th centuries with precise dates and not in the 18th (n 232). The new part is that
  **it is absent in 2000-2025.**

So, per MV2's rule, this is **flagged as "something else"**, not filed as an old-eyewitness artefact.

## What "something else" could be (not yet tested)
1. **How onsets are recorded changed at 2000.** The Smithsonian/USGS Weekly Volcanic Activity Report began with the week of 1-7 November 2000
   (https://volcano.si.edu/projects/wvar20/). After that, onsets come from systematic weekly monitoring reports. Before it, many came from
   compiled literature (Simkin & Siebert's catalogue, the source Mason used). If the pre-2000 winter excess comes from how the compilation dated onsets
   (for example, first reports in the local dry season or the northern field season), it would stop at the switch. That matches the abrupt stop.
2. **Instrumental detection diluting the season.** This one is unlikely. In 2000-2025, about 943 of about 1,085 onsets with a known month are listed as
   "Observations: Reported". Only about 80 are satellite, seismic, hydroacoustic, aviation or photo detections (grep counts on the raw CSV). Diluting 1.146 with about 8% season-free onsets gives about 1.13, not 0.97.
3. **Different volcanoes erupting**: a change in which volcanoes or regions dominate each period.
4. **A date-default pile like the July 2 one.** Ruled out for January: only 16 onsets in 1700-1999 fall on 1 January, about the 14 expected for any one day.
5. **A real physical change.** The seasonal loading that Mason proposed (sea level, pressure, rain) did not stop in 2000, so this is the least likely explanation.

## Kilauea alone (MV2 asked about "the Kilauea data")
The era test is global: Kilauea is one of 415 volcanoes in the sample. Its own strict onsets, read from the same raw CSV (volcano 332010, by hand), are:

| era | strict onsets | Nov-Mar | RR |
|---|---|---|---|
| 1800-1899 | 4 | 2 | 1.41 |
| 1900-1949 | 11 | 6 | 1.70 |
| 1950-1999 | 20 | 13 | 2.63 |
| 2000-2025 | 5 | 2 | 0.94 |
| 1700-1999 | 35 | 21 | 2.12 (21 of 35 against 14.5 expected; one-sided normal-approximation p ≈ 0.02, not corrected for subset choice) |

- Kilauea alone is too small for an era test: 4, 11, 20 and 5 onsets.
- Its pre-2000 Nov-Mar share (60%) is not new. Farquharson & Amelung (2020, Nature 580:491) reported that about 60% of Kilauea's eruptions since 1790 began in the
  rainy season. Our Line R test found no rain timing in the 58 lava-fountain episodes of 2024-26.
- The excess does not grow weaker in older Kilauea records either; if anything it is largest in 1950-99. So Kilauea gives no support to the old-eyewitness reading.
- The GVP lists only 5 strict Kilauea onsets after 2000, because it merges the 2024-26 fountain episodes into one eruption.

## Follow-up job (filed today, before it runs): `eruption-seasonality-cause-v1` (code `analysis/cause.py`)
**Update:** v1 never ran its analysis (a unit test held the slip in correction 1). It is replaced by `eruption-seasonality-cause-v2`, which also fixes the window; see `findings/2026-12-31-cause-v1-failed.md`.

Expectations, written before the run:
- G0: our RR equals `calib.summarize` on every era. Expect PASS.
- A1: the step-at-2000 model beats a linear trend on AIC. Expect yes. The best breakpoint in the 1900-2015 scan falls in 1990-2010, **but the
  permutation p for the scan maximum is probably not below 0.05** (the 2000 step alone has LLR of about 2). Read the break as suggestive, not proven.
- A2:
  - The volcano-cluster bootstrap widens the intervals. Expect the 2000-25 / 1800-1999 ratio's 95% interval to reach close to 1, and the share of resamples at or above 1 to be 0.01-0.10.
  - The 1800-1999 logit trend slope interval includes 0. That means no fade.
- A3: "Reported" onsets alone in 2000-25 still give RR below 1.05, which rules out explanation 2.
  1968-1999 (contemporary reporting, before the weekly report) vs 1800-1967: if 1968-99 still shows about 1.13, the change is specific to 2000 and not to modern reporting in general.
- A4: the same volcanoes, active both before and after 2000, still drop. Expect yes, which would argue against explanation 3.
- A5: no single latitude band, VEI class or top-10 group carries the whole pre-2000 excess.
If A3 and A4 come out as expected, the leading explanation is the switch in how onsets were recorded in November 2000. The next step is to read the GVP
documentation on how pre-2000 onset dates were compiled, then pre-register a test on the 2027 onsets.
