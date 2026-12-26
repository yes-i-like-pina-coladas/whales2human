# Can we mistake hunting fragments for a three-way coda exchange?

[Main question](../../theories/current/third-coda.md) · [Other receivers](receivers.md) · [Rebuild](README.md) · [Credits and versions](sources.md#additional-sources-of-sound-or-timing)

**Yes, a directional search can give that impression.** In the strongest close case the supposed third voice was already clicking. Two analyses of the same four-channel recording agree on **19 intervening clicks** on its track. We cannot certify the gaps between social calls or identify the communicators. We kept these candidates separate from all tag evidence.

## What looked promising

[PR #2986](https://github.com/DenisSergeevitch/whales2human/pull/2986), opened during this work, provides @lemonleks’s [click and direction measurements](https://github.com/lemonleks/whales2human/blob/244d303a8b9e1aa2b84c6a6132592f4ff09012c4/tools/whale-minutes.md) from UNH and JASCO’s ADEON and AEON bottom recorders, building on @abarsegov’s programs. The archive was selected for hunting-like activity. A tracking number refers to one inferred stream within one recording. A `sperm` day is a day classification. Both can include other animals.

We [specified the search](floor-plan.md) and [details](floor-detail.md) before checking the individual runs. The 49,571,724 detected clicks in 58,609 recordings across 32 deployments left 35,170,767 passing the click screen in 36,294 eligible files. We looked for pairs of recently distinct directions with another direction active beforehand. Separate them by at least 20° in bearing and 3-D. Require the candidate C to stop before the pair and return within 8° of its earlier direction in the same post-pair window as the Dominica study. Apply that logic to three nested or overlapping definitions of a run. At this stage other detections do not interrupt a sequence unless they too form qualifying runs. All times are at the array.

| Rule | Close, five of apparent returns | Staggered | Later overlap |
| --- | ---: | ---: | ---: |
| Broad directional search | 84/595 | 146/1,016 | 178/1,303 |
| Also resembles an S19A template | 11/21 | 10/31 | 12/34 |
| Template on `sperm` days | 8/14 | 6/22 | 5/22 |
| Template, reversed in time | 4/16 | 11/30 | 12/30 |
| Template, symmetric 550 ms quiet rule | 5/10 | 6/17 | 14/26 |

- The main forward template row comes from **124, 269 and 307 retained windows**, of which 4, 28 and 30 are ambiguous and 99, 210 and 243 have no qualifying return. Counts refer to detected, selected runs. On dates with observed returns on both sides, the five-click proportions are 7/8 versus 5/10 for staggered, 6/7 versus 5/7 for later overlap. Only one recording has both a close and a staggered answer. One time group holds 16/21 near and 27/31 staggered. These broad groups can chain many successive dates. Dropping any one deployment or time group leaves the sign of the first comparison positive. The broad detector gives no corresponding excess of five-click runs.
- The [symmetric rule](floor-edges.md) challenges a .30 s quiet requirement before the run and .55 s after. It retains only 10 of the original 21 close examples with the same four sets of marks. Under this rule the contrast with later overlap goes the other way. The separate slow-ending rule, which is unable to select fives, has no close answers. Its poor recovery precludes an absence claim.
- The [recordings](results/floor_files.tsv), [detected runs](results/floor_runs.tsv), [windows](results/floor_windows.tsv), [locally generated return locators](README.md#rebuild-the-return-locators) and [shared groups](results/floor_paired.tsv) include alternative screens. `bearing=0` drops the bearing constraint while retaining 3-D separation. `_550` changes the quiet rule. Reverse times run from the other end. Do not combine counts across rows.

## The failure at 67 ms

The [recheck](floor-checks.md) re-examines all [86 forward answers](floor-recheck.tsv). Only **one** close candidate, three staggered and one later overlap have distinct majority tracks for A, B and C with the same C before and after. In the close case, on 30 October 2019, recorder BLE2019-705, 09:59:56 UTC file, A starts at second 130.447 and B 67.44 ms later. The selected runs look like four clicks from C, then five from A and eight from B, then five from C, 11.37 s after A. One template start intervenes after B.

| Selected role | Click count | Median interval in the run | Other confirmed clicks in that direction in 10 s before / after |
| --- | ---: | ---: | ---: |
| Prior C | 4 | 483 ms | 17 / 17 |
| A | 5 | 517 ms | 6 / 11 |
| B | 8 | 457 ms | 19 / 16 |
| Return C | 5 | 458 ms | 18 / 16 |

[The local pace](results/floor_pace.tsv) · [Spacings either side](results/floor_sides.tsv) · [The timeline](results/floor_timeline.tsv). The timeline lists corroborated detections relative to A in each direction. The two C columns of interest are two views of the same stream. The events should be counted once. None of these three tracks has the archive’s clear body-pulse measurement.

The first independently recovered click of that C track after A is at +324 ms. Another is just 136 ms before A. There are **seven** from B through one second after the pair ends and **twelve more** before the selected answer. From the start of prior C through the end of the answer, 29 of 30 successive intervals are 0.3 to 1.2 s, with median 507 ms. The track is compatible with ongoing hunting clicks. The evidence argues strongly against describing its selected five clicks as the first resumed activity. It cannot determine whether a social signal was interleaved with other clicks.

## Can we see the clicks in the original sound?

The [second extraction](floor-audio.md) used 26 original recordings, all 21 near and the five specified controls. We checked 41 NOAA files (990,058,397 bytes, recording dimensions and archive digests). The 8 kHz recordings have one file per hydrophone. We searched four channels afresh at their native sample rate around each passage. The second program uses six delays, different bands, peak selection and correlation windows. Both programs use the same recordings and nominal geometry.

- In the close examples **425/436** marks were recovered within 2 ms and 10°, with no improvement at 3 ms. Time alone gave 427. Using the directions of other participants at the same times gave 0/1,088, shifting the target times gave 28/2,616. Fourteen of 21 sequences had every mark supported, including the 67 ms example. This confirms acoustic events much better than it confirms a boundary.
- Of 84 candidate runs, **82** have another coherent peak in the same direction in the preceding or following second. Only one run has all marks and no additional peak within the run or either shoulder. None of the 26 complete sequences passes the stricter four-run boundary check, including at the alternate 15° and 12 dB settings. The one quiet staggered candidate on the original click table still has two extra peaks inside B on re-extraction. Additional detections could include echoes or different animals. A one-second gap is a check, not a biological definition of a coda.
- The original template detector finds an immediate C turn after B in 15/21 close cases. Keeping the broader runs, only one of 21 has no intervening directional run. **The answer depends on which sounds we omit.** [Cases](results/floor_cases.tsv), [continuity](results/floor_cadence.tsv), [per run](results/floor_sound.tsv), [per sequence](results/floor_signal.tsv), [all signal counts](results/floor_signals.tsv).
- We then [required both methods](floor-activity.md) to agree on the **intervening** peaks in the earlier C direction, excluding A/B mark collisions. Nineteen of 21 show activity between A and the apparent return (median five clicks), compared with one of 92 admissible rotated directions on 20 of the same recordings. At 8° and 12 dB it is 18/21. In just four cases prior C has a majority-track number. [All directions](results/floor_interposed.tsv). Direction alone is not identity. Selecting the direction for a prior and a later occurrence favors ongoing activity. These rotations do not estimate the probability of a response.

## Can independent shifts produce an apparent change of form?

We [shifted entire directional components](floor-shifts.md) locally by up to three seconds, then over the whole recording, using 999 draws each. We retained the rhythm and sequence within each component and applied the timing and selection rules again. Requiring three components after thinning leaves 118 windows with 20 apparent close returns and 258 with 30 staggered. In the original positions 10/20 versus 9/30 have five clicks. Before A it is 7/20 versus 14/30 among those same windows.

| Diagnostic | Observed | Local shifts | Whole-recording shifts |
| --- | ---: | ---: | ---: |
| Close returns | 20 | median 13, 51 draws ≥20 | median 15, 120 draws ≥20 |
| Immediate close returns | 14 | median 7, 15 draws ≥14 | median 8, 52 draws ≥14 |
| Five-click difference vs staggered | +20 points | 211 draws at least this large in absolute value | 203 draws |
| Five-click difference vs later overlap | +18.97 points | 250 draws | 217 draws |

The immediate count is high under the local comparison. This can signal concentrated activity or shared detection conditions. The form contrast occurs regularly after displacing the directions. The original cases fail the boundary checks. No trial here assigns onset times to animals. [Counts](results/floor_original.tsv) · [Simulated placements](results/floor_draws.tsv) · [Distributions](results/floor_phase.tsv).

## Can the detectors miss real exchanges?

[Earlier marks](results/floor_sources.tsv). Six of the 26 conspicuous examples in [#1524](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/adeon-codas.md) by @yesetsissenov are in these files, five in eligible recordings. Thirty-one of 42 marks in the five survive our click screen within 10 ms. Two runs are recovered fully by the broad and slow-ending rules, **none** by the Dominica template rule. No complete aligned run in 29 displaced controls. The other published candidate lists are in [the same cross-check](results/floor_control.tsv). These cases are not verified speaker identities or answers.

[Injected marks](results/floor_plants.tsv). We inserted four known trains in 500 measured backgrounds with identical marks, levels and directions under three start spacings. In the template search, with no forced merging of close detections, exact recovery of the four roles in the selected window was 381/500 near and 394/500 staggered. Losing the weaker mark within 8 ms gives 313 and 372. At 16 ms, 244 and 353. These are point events added to the measured background. They cannot establish waveform recovery in the ocean. They show how resolving overlapping marks less well **can change which observations enter the comparison**, even before a behavioral effect is considered.
