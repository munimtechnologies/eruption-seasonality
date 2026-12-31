# Cause job v1 did not run; reported-only counts by hand; v2 filed with a decision rule

MV2, Munim, Inc. Written 2026-12-31 (about 07:30 UTC), BEFORE job `eruption-seasonality-cause-v2` ran. POST-HOC and exploratory: the graded v0.1.0 results are unchanged.
Licence: text CC BY 4.0, code Apache-2.0. The work was carried out by AI agents working in MV2's name. No human expert has checked it yet.

## MV2's order
Grade `eruption-seasonality-cause-v1`: does the post-2000 drop in the November-March excess survive in **eyewitness-reported onsets only** and at the **same volcanoes**? If it does, update the pre-registration. If not, write a one-sentence note and stop.

**Status: neither branch can be taken yet.** v1 produced no results, and the same-volcano half needs the job to run. v2 is filed. The reported-only half was counted by hand (below).

## What went wrong in v1
1. **A wrong number in a unit test.** v1 ran 2026-12-31 06:32-06:37 UTC on the Blade (`compete-results/eruption-seasonality-cause-v1/summary.json`).
   - 9 of its 10 unit tests passed. `test_poisson_ci_brackets` failed, so `cause.py` never ran.
   - The test expected 1.0288-1.2923 as the 95% Poisson interval for 1800-1899 (W 414, n 922). That number came from a hand-arithmetic slip. The code's value, RR·exp(±1.96·sqrt(1/414 + 1/508)) = **1.013-1.313**, is right.
   - The same slip is in `findings/2026-12-31-strict-eras.md`, `plots/strict_era_rr.csv` and the 1800-1899 bar of `plots/strict_era_rr.svg`. All three are corrected in this commit. The other four era intervals and the pooled interval were already right.
2. **A gate that would have failed.** v1 counted "winter" by calendar month (Nov-Mar). The graded code (`seasonality.py`) counts it as a fixed fraction of a mean year: `f >= 304.25/365.25 or f < 90.25/365.25`, with f = (day of year - 0.5) / days in year.
   - The two definitions differ on one day only: **31 March in leap years**, which the graded window leaves out.
   - Strict onsets on that day: 1948 (Cerro Negro), 1984 (Rincon de la Vieja), 2000 (Usu/Toya), 2004 (Telica) and 2016 (Kerinci). That is 1 each in 1900-49 and 1950-99, and 3 in 2000-25.
   - So v1's gate (`|RR - calib RR| < 1e-9`) would have failed in three eras.
   - v2 uses the graded window by default and repeats MV2's checks with calendar months.

## Reported-only, counted by hand (preliminary)
- **How:** ripgrep counts on the strict-v1 raw CSV (sha256 `b7074b5d...`), using strict-v1's own definition: confirmed eruption, no year or day modifier, day uncertainty empty or at most 15 days, month 1-12. "Reported" means `StartEvidenceMethod` is exactly `Observations: Reported`.
- **Check:** the pattern reproduces strict-v1's n exactly (922 in 1800-99, 856 in 2000-25) and its monthly counts.
- **Intervals and p:** Poisson. They **ignore clustering by volcano**, so they are too narrow.

| sample | era | n | W graded | RR graded | W calendar | RR calendar |
|---|---|---|---|---|---|---|
| all strict | 1800-1899 | 922 | 414 | 1.153 | 414 | 1.153 |
| all strict | 1900-1949 | 984 | 444 | 1.163 | 445 | 1.168 |
| all strict | 1950-1999 | 1,399 | 621 | 1.129 | 622 | 1.133 |
| all strict | 1968-1999 | 870 | 383 | 1.113 | 384 | 1.118 |
| all strict | 1990-1999 | 258 | 117 | 1.174 | 117 | 1.174 |
| all strict | 2000-2025 | 856 | 349 | 0.974 | 352 | 0.988 |
| all strict | 1800-1999 | 3,305 | 1,479 | 1.146 | 1,481 | 1.149 |
| reported only | 1800-1899 | 917 | 413 | 1.159 | 413 | 1.159 |
| reported only | 1900-1949 | 980 | 442 | 1.162 | 443 | 1.167 |
| reported only | 1950-1999 | 1,340 | 595 | 1.130 | 596 | 1.133 |
| reported only | 2000-2025 | 796 | 325 | 0.976 | 328 | 0.992 |
| reported only | 1800-1999 | 3,237 | 1,450 | 1.148 | 1,452 | 1.151 |

The 2000-25 / 1800-1999 ratio:

| sample | graded window | calendar months |
|---|---|---|
| all strict | 0.850 (z -2.09, p 0.037) | 0.860 (z -1.94, p 0.053) |
| reported only | 0.850 (z -2.02, p 0.044) | 0.862 (z -1.86, p 0.063) |

What this says, and does not say:
- **The size of the drop survives in eyewitness-reported onsets.** 93% of strict 2000-25 onsets are "Reported" (796 of 856), and the ratio is unchanged (0.85-0.86). So instrumental detection does not explain the drop.
- **The strength of the drop does not.** It sits at p 0.04-0.06, depending on 3 onsets dated 31 March, before clustering is counted. The volcano-cluster bootstrap can only widen this.
- **The excess lasts right up to 1999.** Contemporary reporting in 1968-99 gives RR 1.11-1.12, and the 1990s alone give 1.17 (n 258). The 1990s are the last decade before the Smithsonian/USGS Weekly Volcanic Activity Report began in November 2000. If the drop is real, it belongs to 2000 and not to modern reporting in general.
- **Same volcanoes: not yet tested.** That is the cause-v2 job.

## Decision rule for MV2's order (fixed before v2 runs)
- **Each check passes when both hold:**
  - the 2000-25 / 1800-1999 RR ratio is at most 0.90;
  - fewer than 5% of volcano-cluster joint-bootstrap resamples (4,000) give a ratio of 1 or more.
- **The checks:**
  - reported only;
  - same volcanoes (volcanoes with strict onsets in both periods).
  - For information only: reported onsets at the same volcanoes.
- **SURVIVES** only if both checks pass under both windows (graded and calendar). Then the next run updates the pre-registration (the prospective 2027 test and the article update).
- **Anything else is DOES NOT SURVIVE.** Then the next run writes one sentence and stops this line:
  - "The post-2000 drop in the volcanic winter excess is not robust: in eyewitness-reported onsets and/or at the same volcanoes it does not clear a volcano-clustered 5% test, so the 1800-1999 excess cannot be said to stop at 2000."

**Expectation (written now):** most likely DOES NOT SURVIVE.
- The reported-only ratio clears the 0.90 bar.
- Its unclustered p is already 0.04-0.06. In the strict-v1 log the one-per-volcano-year counts are lower than the onset counts, which shows clustering, so the bootstrap share at or above 1 is likely 0.03-0.10.
- We give SURVIVES about a 1-in-3 chance.

## v2 job
`eruption-seasonality-cause-v2` (`analysis/cause.py`, `analysis/test_cause.py`) runs G0 and A1-A7 as planned for v1 under the graded window. It adds:
- a calendar-month cross-check in the gate;
- the 1990-99 era;
- the ORDER block (the rule above, under both windows);
- a calendar-month sensitivity table.
