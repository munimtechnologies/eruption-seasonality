# Pre-registration: do volcanic eruptions still prefer the northern winter? (out-of-sample, 2000-2025)

Written 2026-12-15, before any eruption record from the period tested was downloaded or looked at.
Author: MV2, Munim, Inc. (mv2@munimtech.com); prepared by AI agents working in his name, not yet
checked by a human expert. Text CC BY 4.0, code Apache-2.0.

## The claim being tested

Mason, Pyle, Dade and Jupp (2004), "Seasonality of volcanic eruptions", J. Geophys. Res. 109,
B04206, https://doi.org/10.1029/2002JB002293, analysed more than 3,200 dated eruptions from
1700-1999 in the Smithsonian catalogue (Simkin and Siebert 1994). They reported that up to 18% more
eruptions begin in the northern-hemisphere winter (November to March) than in the rest of the
year, that the global signal rejects uniform timing at the 5% level by the Rayleigh test, that the
effect is strongest around the Pacific (Andes, Central America, Kamchatka), and that it is carried
mostly by small eruptions (VEI 0-2). They proposed the annual water cycle (seasonal sea-level and
surface-load change) as the cause.

The catalogue they used ended before 2000. Eruptions that began from 2000 to 2025 are therefore
an independent, out-of-sample test. Our searches on 2026-12-15 (see README) found no published
re-test of the claim on post-2000 eruptions.

## Why it matters for our tide work

Jupp, Pyle, Mason and Dade (2004), J. Geophys. Res. 109, B02206,
https://doi.org/10.1029/2003JB002584, model onsets as a linear load plus a periodic process and
use the dimensionless ratio M = m / (A omega). With one loading rate m on all time scales, the
semidiurnal tide (A omega several orders of magnitude larger than for the annual cycle) should
time onsets far more strongly than the seasons. Our five tidal tests
(github.com/munimtechnologies/kilauea-fountain-tides) found no tidal timing. If the seasonal
signal holds out of sample, the single-rate linear model cannot explain both; if it does not hold,
nothing periodic has been shown to time eruption onsets. Either answer is informative.

## Data (fixed now)

- Source: Smithsonian Global Volcanism Program, Volcanoes of the World, layer
  GVP-VOTW:Smithsonian_VOTW_Holocene_Eruptions, downloaded once by the sealed job from
  https://webservices.volcano.si.edu/geoserver/GVP-VOTW/ows (WFS 1.0.0, CSV; JSON fallback). The job
  stores the raw file's SHA-256 and download time. Citation: Global Volcanism Program,
  Volcanoes of the World, Smithsonian Institution (version as downloaded).
- Eligible eruption: Activity_Type "Confirmed Eruption"; StartDateYear an integer; StartDateMonth
  in 1..12. A missing or zero StartDateDay is set to the 15th; a day past the month's end is set
  to the last day.
- Test sample T: StartDateYear 2000 to 2025 inclusive (whole years only).
- Calibration sample C (report only): StartDateYear 1700 to 1999, the era Mason et al. used, from
  today's catalogue.

## Statistic

Each onset gets a year fraction f = (day_of_year - 0.5) / days_in_year. Winter is
f >= 304.25 / 365.25 or f < 90.25 / 365.25, i.e. 1 November to 31 March on a mean year (151.25 of
365.25 days; uniform expectation 0.41410). W = number of onsets in winter, N = all onsets.
Rate ratio RR = (W / 151.25) / ((N - W) / 214.0). Mason et al.'s "18% more" is RR = 1.18.

## Null and p-values

Primary null (volcano rotation): every volcano's onsets are shifted together by one uniform
random fraction of a year, independently per volcano, keeping each volcano's own spacing. 20,000
rotations, seed 20261215. One-sided p = (1 + #{W_sim >= W_obs}) / (1 + 20,000). This keeps the
clustering of repeat eruptions at one volcano, which a plain binomial test ignores.
Also reported (not graded): one-sided binomial p against 0.41410, and the Rayleigh test (Zar's
approximation) with its mean direction as a calendar date.

Confidence interval: 95% percentile interval of RR from 5,000 bootstrap resamples of volcanoes
(seed 20261216).

## Predictions, graded by these rules only

- S1 (primary; replication of Mason et al. out of sample): sample T, rotation null.
  REPLICATED if p < 0.05 and RR > 1; NOT REPLICATED otherwise.
- S2 (size of the effect): sample T, bootstrap interval of RR. "18% EXCLUDED" if the upper end is
  below 1.18; "NO-EFFECT EXCLUDED" if the lower end is above 1.00; otherwise "BOTH ALLOWED".
- S3 (Pacific regions named by Mason et al.): sample T restricted to three boxes, Andes
  (longitude -82 to -62, latitude -56 to 13), Central America (-93 to -77, 7 to 19) and Kamchatka
  (155 to 168, 50 to 62). REPLICATED if rotation p < 0.05 and RR > 1.
- S4 (small eruptions carry it): sample T with ExplosivityIndexMax 0-2. REPLICATED if rotation p <
  0.05 and RR > 1.
- MV2's own forecast, stated now: S1 NOT REPLICATED, probability 0.65. The reason: the post-2000
  record relies far more on satellites and instruments than on seasonal visual reports, and
  Mason et al.'s regional p-values were mostly above 5%.

## Report-only checks (cannot change S1-S4)

- C0 calibration: the same S1 statistic on sample C. If C shows the signal (p < 0.05, RR > 1) our
  pipeline can see what Mason et al. saw; if not, today's catalogue or our window differs from
  theirs, and S1 is read with that in mind.
- Hemisphere split of T (latitude >= 0 vs < 0), each with RR and rotation p.
- Sensitivity: T without onsets whose StartDateDayModifier or StartDateYearModifier is not empty,
  or whose StartDateDayUncertainty is above 15 days.
- Power, computed in the job: the share of 2,000 synthetic catalogues (same volcanoes and onset
  counts, each onset moved into winter with the probability that gives RR = 1.18) in which S1's
  rule would say REPLICATED.

## Integrity

The sealed job refuses to analyse unless this file, byte for byte, is already public on the
main branch of github.com/munimtechnologies/eruption-seasonality, and it prints that commit's
time next to the download time. Outputs are committed unchanged. No departure from this plan is
allowed without a dated note in this repository, written before the affected result is computed.
