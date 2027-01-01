# Pre-registration P27: does the volcanic winter excess stay gone? (prospective, onsets from 2026)

Written 2027-01-01, before any statistic on onsets dated 2026-01-01 or later was computed by this project.
Author: MV2, Munim, Inc. (mv2@munimtech.com). AI agents drafted this in MV2's name, and no human expert has
reviewed it. Text CC BY 4.0; code (`analysis/prospective.py`, `analysis/test_prospective.py`) Apache-2.0.

## Background

Mason, Pyle, Dade & Jupp (2004, JGR 109, B04206, doi:10.1029/2002JB002293) found up to 18% more eruption
onsets in November-March in the Smithsonian catalogue for 1700-1999. This repo tested that out of sample.
With strict-date GVP onsets (no year or day modifier, day uncertainty at most 15 days), the winter rate ratio
is RR 1.146 in 1800-1999 (n 3305) and 0.974 in 2000-2025 (n 856). The drop passed a volcano-clustered
robustness rule that was written before the check ran, in eyewitness-reported onsets and at the same 172
volcanoes (`findings/2027-01-01-cause-v2-graded.md`). That result is post-hoc, though. The data were seen
before 2000 was confirmed as the break, and 2000-2025 is not uniform: RR by decade is 1.021, 0.863 and 1.124
(2020-25, n 183).

Only data nobody has looked at can settle this. Onsets dated 2026-01-01 or later have never been counted by
any job in this project. Every earlier sample ended at 2025, and the job logs contain no statistic on later
onsets.

## Hypotheses (frozen; counts from `results/cause-v2/cause_summary.json`)

Each hypothesis is stated as the expected winter share of strict onsets, p = W/n:

- **STOP**: the excess stays gone. p0 = 349/856 = 0.40771 (RR 0.974, the 2000-2025 value).
- **RETURN**: the excess of 1800-1999 is back. p1 = 1479/3305 = 0.44750 (RR 1.146).

## Sample

Smithsonian GVP, Volcanoes of the World, layer `GVP-VOTW:Smithsonian_VOTW_Holocene_Eruptions`. It is
downloaded fresh at each look over WFS 1.0.0 as CSV, and the SHA-256 and time are recorded. The rules are
the same as in `seasonality.py` and `analysis/cause.py`:

- Activity_Type is "Confirmed Eruption".
- StartDateYear is an integer and StartDateMonth is 1-12.
- A missing or zero day becomes the 15th, and a day past the month's end becomes the last day.
- StartDateYearModifier and StartDateDayModifier are both empty.
- StartDateDayUncertainty is empty or at most 15.

**Hold-out**: start date on or after 2026-01-01 and on or before the look's end date.

**Winter**: the graded window, f = (day_of_year - 0.5)/days_in_year, winter if f >= 304.25/365.25 or
f < 90.25/365.25. As in every earlier grade, this keeps the known quirk that 31 March in leap years falls
outside the window.

## Statistic

The primary statistic is LLR = W ln(p1/p0) + (n - W) ln((1 - p1)/(1 - p0)), over all strict hold-out
onsets. A positive value favours RETURN. We also report RR, its Poisson 95% interval, and a volcano-cluster
bootstrap: 4,000 resamples of volcanoes, seed 20270101 + look number, giving RR and LLR intervals and the
share of resampled LLR above and below 0.

## Looks and decision rule

- **L1**: onsets 2026-01-01 to 2026-12-31, run on or after 2027-07-01. This is the 2027 test.
- **L2**: onsets 2026-01-01 to 2027-12-31, run on or after 2028-02-01.
- **Lk (k >= 3)**: onsets 2026-01-01 to 31 December of year 2025+k, run on or after 1 February of year 2026+k.

Every look recomputes the whole hold-out from a fresh download, so GVP's late additions and revisions are
included. Only the latest look counts.

- **STOP SUPPORTED** if LLR <= -ln 10 (-2.303) and at least 95% of the bootstrap LLRs are below 0.
- **RETURN SUPPORTED** if LLR >= +ln 10 and at least 95% of the bootstrap LLRs are above 0.
- Otherwise **UNDECIDED**. It is reported as "leans STOP" or "leans RETURN" when |LLR| >= ln 3 (1.099).

Repeated looks are allowed because of Ville's inequality. If one of the two hypotheses is true and onsets are
independent, the chance that the likelihood ratio ever reaches 10 in favour of the other is at most 1/10,
however often we look. Clustering by volcano weakens that guarantee, which is why the bootstrap condition is
added. The test ends at the first look that reaches a decision.

The following are reported and cannot change the verdict:

- Reported-only onsets (frozen p1 = 1450/3237, p0 = 325/796).
- The calendar-month Nov-Mar window (frozen p1 = 1481/3305, p0 = 352/856).
- The monthly counts.

## Power (please read before the result)

These figures use a normal approximation, computed by hand and to be checked by the calibration job
(`prospective.py calibrate`). They assume independent onsets; clustering by volcano makes them worse. Per
onset, the LLR has mean +0.00325 if RETURN is true and -0.00322 if STOP is true, with SD about 0.081. Strict
onsets arrived at 32.9 a year in 2000-2025 (856 in 26 years).

| onsets (about years) | P(LLR has the right sign) | P(decision reached, right way) |
|---|---|---|
| 33 (1, L1) | 0.59 | < 0.001 |
| 66 (2, L2) | 0.63 | 0.001 |
| 330 (10) | 0.77 | 0.20 |
| 708 (21) | 0.86 | 0.50 |

In plain words: L1 and L2 will almost certainly be UNDECIDED, and their sign is only a little better than a
coin toss. A decision is expected only after roughly one to two decades of onsets. We pre-register the test
anyway, because it is the only check of the "stop" that no hindsight can touch. It costs one small job a year.

## Forecast (MV2)

- At L1 and L2 the primary verdict is UNDECIDED (probability 0.99 or more, by the power table).
- The L2 primary LLR is below 0 (leans toward STOP) with probability 0.55.

## Calibration before any look

`prospective.py calibrate` downloads the catalogue and drops every onset dated 2026 or later before
counting. It then checks that it reproduces the frozen 1800-1999 and 2000-2025 counts for all three
statistics, and prints the simulated power. If the catalogue has changed since 2026-12-31 and the counts
differ, the job reports the difference. The frozen values are not changed.

## Integrity

- This file, `analysis/prospective.py` and `analysis/test_prospective.py` are committed before any look.
- At each look, the sealed job prints the SHA-256 of this file as fetched from the main branch, runs the unit
  tests, and its outputs are committed unchanged.
- Any change to these rules needs a dated note in `findings/`, committed before the affected look runs.
