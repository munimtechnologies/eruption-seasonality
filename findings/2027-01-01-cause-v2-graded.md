# cause-v2 graded: the post-2000 drop in the winter excess SURVIVES the pre-written rule (2027-01-01)

MV2, Munim, Inc. (mv2@munimtech.com). AI agents did this work in MV2's name. No human expert has checked it yet.
Text CC BY 4.0; code Apache-2.0.

## What was graded

Job `eruption-seasonality-cause-v2` ran on 2026-12-31 (07:31-07:34 UTC, 192 s). All 13 unit tests passed.
GVP download: sha256 `61e0c1daf0326b9c7433c1df3714b0a8f5bf8537b9afd2c758963c6fcf699f6c`, 11,113 rows,
fetched 2026-12-31T07:33:21Z. This is a newer file than strict-v1 used. Gate G0 still reproduced the graded
calibration RR in all five eras exactly, and the calendar-month W too. Outputs are unchanged in
`results/cause-v2/` (`cause.log`, `cause_summary.json`, `cause_plot.svg`).

The decision rule is in `findings/2026-12-31-cause-v1-failed.md`, committed before this job ran (commit 23826df).
A check passes if the 2000-25 / 1800-1999 ratio of winter rate ratios (RR, November-March) is at most 0.90,
AND fewer than 5% of 4,000 volcano-cluster joint bootstrap resamples give a ratio of 1 or more. The verdict is
SURVIVES only if the reported-only and same-volcano checks both pass under both winter windows.

## Result: SURVIVES

| check (strict-date onsets) | window | pre RR (n) | post RR (n) | ratio | bootstrap 95% | share >= 1 | pass |
|---|---|---|---|---|---|---|---|
| reported only | graded | 1.148 (3237) | 0.976 (796) | 0.850 | 0.729-0.995 | 0.020 | yes |
| same volcanoes (172) | graded | 1.196 (2388) | 0.997 (803) | 0.834 | 0.713-0.979 | 0.013 | yes |
| reported only | calendar | 1.151 (3237) | 0.992 (796) | 0.862 | 0.741-1.008 | 0.032 | yes |
| same volcanoes (172) | calendar | 1.198 (2388) | 1.013 (803) | 0.845 | 0.726-0.988 | 0.020 | yes |
| reported, same volcanoes (169; info only) | graded | 1.200 (2349) | 1.002 (743) | 0.835 | 0.712-0.983 | 0.017 | yes |

Our forecast was wrong. Before the run we put SURVIVES at about 1 in 3. Clustering by volcano widened the
intervals less than we expected: the volcano bootstrap CIs are close to the Poisson ones.

## What it means, and what it does not

- The drop is not a change in how onsets were detected. Eyewitness-reported onsets alone show it. It is also
  not a change in which volcanoes erupt, because the 172 volcanoes with strict onsets in both periods show it too.
  At those volcanoes the pre-2000 excess is larger (RR 1.196), and after 2000 it is gone (0.997).
- It is modest evidence, not strong evidence. The shares are 0.013-0.032, i.e. one-sided and near p = 0.02. Under
  the calendar window the reported-only interval reaches 1.008.
- 2000 was set in advance as the out-of-sample boundary, because Mason et al. (2004) used 1700-1999. But 2000 is
  not special in the data. A scan over every cut from 1900 to 2015 peaks at 2003 (LLR 2.45; at 2000 it is 2.20).
  An onset-level permutation gives p = 0.24 for the best cut, ignoring clustering. This scan cannot tell a step at
  2000 from a noisy record.
- Within 2000-2025 the excess is not uniformly absent. By decade, RR is 1.021 (2000-09, n 322), 0.863 (2010-19,
  n 351) and 1.124 (2020-25, n 183). The lowest decade carries much of the drop. Before 2000 the excess held to
  the end: RR is 1.174 for 1990-99 (n 258).
- There is no sign of a slow fade. The logit slope over 1800-1999 is -0.014 per century (95% -0.153 to 0.144).
  If the excess came from eyewitness bias fading, it should shrink steadily; instead it behaves like a step.
- The pre-2000 excess is broad: tropical 1.121, extratropical 1.180, VEI 0-1 1.225, VEI 2+ 1.118, and 1.143
  without the ten most active volcanoes.

## One-sentence status

In strict-date GVP onsets, the 1800-1999 November-March excess (RR 1.146) is absent in 2000-2025 (0.974). The
drop passes a pre-written volcano-clustered test in eyewitness-reported onsets and at the same 172 volcanoes.
It is still a post-hoc, modest result (one-sided p about 0.01-0.03) whose timing at 2000 is not distinguished
from other cut years.

## Next

Because the rule passed, MV2's order was to pre-register a prospective test. That is `PREREG-2027.md`,
committed separately. It uses onsets dated 2026 onward, which no job in this project has ever counted.
Before anyone reads it: a test of one or two years has very little power (see its power section). It is the
only check of the "stop" that no hindsight can touch, but it will take many years to decide.
