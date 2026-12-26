# T02 · Can the previous rhythm predict a joint change?

**Question.** Can we predict that both animals will switch from even clicks to two long and two short gaps before hearing the second animal enter?

## When to revisit a timing question

| Question | Recordings to stop retesting for this question | Latest synthesis | What would reopen the question |
| --- | --- | --- | --- |
| Does the tag wearer pause for two seconds after another whale finishes a coda? | S19A and S04 | [#1402 · Pause](pause-summary.md#where-we-stop) | Two calling whales wearing synchronized tags in a new encounter, so we can identify each caller and account for the wearer's own rhythm. |
| Does one whale start within a second because it heard the other begin? | S19A and S04 | [#1408 · Joining](joining-summary.md#next-test) | Synchronized tags, or tags and a hydrophone array in the same new encounter, to tell whether the sound reached each whale before it started. |
| Does a new arrival change an ongoing coda? | S19A and S04 | [A click still pending](coda-in-progress.md) | New synchronized encounters with direct arrival times and one- and two-click attempts retained. Check whether new timing helps beyond the earlier rhythms. |

Moving the pause cutoff from 2.0 to 2.2 seconds on S19A alone sends us back to [#1402](pause-summary.md#where-we-stop). A suspected timestamp error still merits an audit. A [ten-second count](ten-second-total.md) asked a different question on familiar recordings. Did a whale add a call or move one forward? That test was inconclusive. Check any new pair with the [data audit](../../.agents/skills/whale-data-audit/SKILL.md) before treating it as independent.

## Evidence on shared rhythm

[Interlocking calls](../failed/arrival-overlap.md) compares each observed overlap with shifts of the same two intact rhythms. A placement gain on later tag dates failed to transfer to May. The next-click check conditions on continuation and leaves interruptions open.

[Paired recipient map](paired-recipient-map.md) found no cue with two mapped prior companions among 497 focal marks. The next-caller endpoint remains unresolved. Bring independent source localizations in continuously covered bouts with repeated pre-cue calls from both candidates. @SeiOkami [#3005](https://github.com/DenisSergeevitch/whales2human/pull/3005).

[Four-call alternation under ambiguous caller credits](../../experiments/credit-consistent-alternation/results.md) had a positive lower bound across 67 windows when dates were weighted equally. On omitting 1 April 2015 or combining it with 31 March, an admissible caller assignment erased the excess. @SeiOkami [#2517](https://github.com/DenisSergeevitch/whales2human/pull/2517).

[A surprising fifth click](../failed/fifth-uncertainty.md) gave little warning of when another role's fifth click would be hard to time. The fixed adjustment lost to uniform rescaling on both sets of reused dates. @venglov ([#2367](https://github.com/DenisSergeevitch/whales2human/pull/2367)).

[Opening speedup before the last gap](../../experiments/final-gap-bend/results.md) had zero cases with both a stretched caller ending and a shortening in the apparent wearer's opening. Among five shortenings with unstretched endings, four finished before the last mark and only three before the penultimate mark. The remaining case could already have followed elapsed time in the final gap. @SeiOkami [#1738](https://github.com/DenisSergeevitch/whales2human/pull/1738).

[First versus continuing clicks](../failed/entry-context.md) gave no consistent excess change in B’s next interval across 99 matched pairs. @ignatnikitenko ([#1690](https://github.com/DenisSergeevitch/whales2human/pull/1690)) proposes measuring pace before localized arrivals.

The [entry-exposure audit](../failed/entry-exposure.md) found no positive next-gap residual after an other-role click in B’s preceding gap. Entry minus no-entry was −21.604 ms on 13 reused S01 date groups. The corrected circular-shift null omits nonestimable dates within each draw and gives a median of −19.413 ms, an observed excess of −2.191 ms and an upper-tail p of .7155. A dated post-result exploratory owner-review correction then audited mirrored tag views and matched local entry/no-entry gaps; the observed-minus-null-median excess was −1.639 ms on seven development dates and −1.967 ms on six later dates. A whole-REC shift sensitivity disrupts cross-role turn-taking and is not a local interruption test. The correction still found no positive excess and does not establish that a whale heard an entry ([#1911](https://github.com/DenisSergeevitch/whales2human/pull/1911)).

[Earlier pace agreement](wearer-pace-persistence.md) increased error when predicting how much a wearer changed pace at its next marked start. Only 6 of 35 cases distinguished older and crossed pairs sufficiently, below the planned 15. This is inconclusive: the six distinguishing cases fall short of the planned support, and April 10 supplies about two-thirds of the base error.

[Full correction by click four](../failed/gap-payback.md) after another role entered increased error on all seven dates. @ignatnikitenko ([#1532](https://github.com/DenisSergeevitch/whales2human/pull/1532)) proposes measuring the beat before entry on fresh localized pairs.

In [#2117](https://github.com/DenisSergeevitch/whales2human/pull/2117), @ERuban [measured two intervals before entry](../failed/fifth-clock.md) and compared similar fourth-click deviations with and without another start. Extra correction worsened fifth-click forecasts in both arms. The apparent relative advantage reversed without one pair. [Check](../../experiments/clock-recovery/check.txt). A new test needs independently timed, localized sources.

In [#2188](https://github.com/DenisSergeevitch/whales2human/pull/2188), @ERuban [tested entry](../failed/entry-clock.md) before the second role started. The old duration difference did worse than its reverse. After both starts are known, [101 lag changes](../../experiments/entry-clock/README.md#what-the-old-score-cannot-identify) can leave every binary classification intact. To distinguish early entry from alignment, seek new localized pairs where the two predict different lag bins.

In [W03](../../discoveries/paired-starts.md), both voices sometimes began the new pattern before the first new gap was complete. A pair could share a schedule, each continuing its own rhythm. [Rapid repetition alone](../failed/rapid-invitation.md) failed to distinguish the two explanations. A narrow exploratory test of whether a split-five opening predicts which role starts next [failed on reused development recordings](../failed/next-role.md); it does not close this broader joint-change question.

In [#2125](https://github.com/DenisSergeevitch/whales2human/pull/2125), @ERuban [tested a shared finish](../failed/end-lock.md) across two rounds of the same local roles. Correcting the later duration for half the change in onset lag did worse than repeating it. Projecting both prior durations predicted whether endings would be closer in 148/181 cases, but [only 13 decisions](../../experiments/end-lock/README.md) differed from using duration rank alone. Can the lag itself be predicted before the second start?

[An opening repeat](bout-opening-repeat.md) lowered date-weighted Brier loss
by .000417 for the next marked wearer start. The preceding opportunity's
cue did better on the same movable cases within episodes. Check continuously
marked, localized pairs before attributing this to a response.

[A pause helped identify the next role](role-recovery.md) once a call began. Letting timing effects change after a repeat gave little extra warning of the other role's return.
A duration-matching audit ([T-177](../failed/rubato-overlap.md)) found that nearby non-overlapping cross-role codas match in duration about as closely as overlapping ones (0.104 s overlap against 0.112 s near on seven development dates, p .31; +0.8 ms without 2015-03-02), and that each whale's own previous coda is three to four times closer still (0.020–0.034 s), so duration similarity alone does not show following.

Once both voices were already clicking, [moving the next forecast away from a close approach](../failed/click-separation.md) increased timing error. The earlier prediction below remains open.

[Testing both next starts](../failed/rhythm-roles.md) gave worse
held-date predictions when the model knew whether the preceding
five clicks were 1+1+3. Only one date supported a comparison of
paired pitch changes with five marks of each kind.

[Start order at click four](../failed/onset-order.md) also lost to B's
own rhythm. In 32 of 40 pairs scored in both directions, both series
shortened their intervals. [Holding dates and opening classes fixed](../../experiments/onset-order/shape.md)
gave 30.73 expected. Both series followed the W03 split five in 15 of 17
large joint changes. [Eleven of those 15](../../experiments/onset-order/advance.md)
already had two split prefixes. In both changes from regular openings
both tracks stretched their fourth gap. Seek new cases with a stretch
on just one independently localized track.

[Counting shared repetitions](../../experiments/onset-order/phrase.md)
gave a timing gain that reversed without March 19. Both switches to
the other named form occurred on March 26. The same transition had
one visible prior round in one annotation and six in another.

[After a one-sided change](../../experiments/onset-order/lead.md),
first matches came once on return one, twice on two and never on
three. Only five of 17 changes had complete follow-up. Seek localized
pairs where the first role does not repeat before the match.

[At the next marked start](../failed/older-rhythm.md), adding the
other label's earlier opening at the returning label's tempo raised
error from 25.58 to 26.17 ms. The small gain for unscaled gaps after
a change and return vanished without March 2. Seek independent
exchanges with both sources localized through the entire change.

[A related first-gap forecast](../failed/latest-gap.md) lost to the last opening assigned to the wearer. Whether both voices will change together remains open.

In [#1089](../failed/reversal.md), the cue improved on B's recent reversal
rate, but the later gain came from agreement. Test the fixed 10% update
on fresh localized pairs with both cues on each date. Record every
return and compare displaced directions within the same exchange.

[Pooling the two rhythms](../failed/complementary.md) made the clicks
less regular than after shifting one role. Other starts filled 58.77%
of gaps vs 67.07% shifted by date. Adding the other start period
and phase at click three failed to improve the pause forecast.

[Reversing coda interval order](https://github.com/DenisSergeevitch/whales2human/pull/1775) and
[exchanging long and short gap ranks](../failed/complement-rhythm.md)
both lost to the listener's own previous coda and matched decoys on
reused S01 exchanges. These are failed rhythm-transformation rules,
not evidence against every joint change.

In [T02-10](../failed/entry-density.md), four clicks by 400 ms failed to improve the main forecast of an early entry. On two later dates, shifting the cues preserved the apparent gain. Only eight May cases could vary under that comparison. The first-click question below remains open. Seek recordings with both opening speeds in the same localized exchanges and continuous coverage of each animal.

[Caller identification by type](caller-by-type.md) used one complete
series per decision. With the target date held out, 5R1 beat guessing
among eight IDs. Restricting candidates to peers of the same unit and
historical age class erased the advantage.

A [five-click forecast](../failed/recipient-pace.md) on the Dominica development dates lost to repeating the wearer's own pace. Both W03 Dominica pairs already had wearer clicks by that cutoff. A forecast of the joint switch needs an earlier decision.

The [two-tag check](../failed/recipient-pace.md#can-we-check-who-made-all-three-calls) found five candidate turns within 22 seconds on 2015-04-01. The two animals were already descending. A new test needs multiple encounters and motion history for both animals.

Moving the decision to the [first click](../failed/first-click-clock.md) allowed a forecast before the second marked start. Repeating the wearer's last interval between calls beat adjusting it for the other voice's change on six of seven dates. Only one of the two Dominica joint switches placed the wearer second under the published assignments.

A [related forecast on development dates](../failed/quarter-step.md) moved the next opening toward another voice after its second click. That raised error by 5.90 ms. It leaves the earlier joint switch question open.

[Moving halfway toward a typical period](typical-pace.md) cut
timing error by 192 ms after an extreme. Shuffling the periods
gave almost as many returns toward center. Within a series, the
individual advantage reversed across years with matched donor days.

The [turn and call forecast](../failed/section-support.md) lost on four of five later dates. A [methods note](../../experiments/section-support.md) checks whether an association can be tested within sections.

In a [two-tag timing check](../failed/click-order.md), both recorders put click three after the other start in 19 of 28 pairs. One date supplied 26 pairs. The second tag ruled out no additional clicks. Order alone missed every simulated shift of 10 ms or less.

The [return history comparison](../failed/return-history.md) found a stronger timing baseline by allowing a peak near the returning role's previous period and including recent starts. Adding the other role's continuing clicks increased average loss. Test the timing baseline on new localized tracks before attributing a switch to the other whale.

[Across a common gap](../failed/quiet-clock.md) close endings and
restarts each exceeded local timing controls by less than three
percentage points. A common beat predicted both returns with 925 ms
error vs 899 ms for a shared period with separate starting times.

The [gap-magnitude forecast](../failed/gap-size-checks.md) ([#1270](https://github.com/DenisSergeevitch/whales2human/pull/1270)) tested a different endpoint: the unsigned change in the returning role’s first gap. The other role’s cue raised error on the original and expanded development panels and on a small separate encounter. This retires the fixed 25% update, not the broader joint-switch question.

## Does the cue predict reply tempo?

At the marked reply start, adding the cue's tempo reduced error
in the predicted log mean gap on all seven development dates in
[@yesetsissenov's #269](https://github.com/DenisSergeevitch/whales2human/pull/269).
In 459 of 1,018 pairs another role was already calling when the cue
started. [@aumkara's #1250](https://github.com/DenisSergeevitch/whales2human/pull/1250)
[applied the written exclusion](../../experiments/tempo-controls.md)
to the same [S01](../../SOURCES.md#s01-dominica-dialogues) marks.
The gain rose from .007488 to .012822, but shuffled cues also
improved. Six of 1,000 shuffles matched or beat the gain, up from
zero. The resulting .00699 exceeds the planned .00238 cutoff.

That leaves the test inconclusive. Repeated replies alone cannot
reverse the mean at fixed predictions. [Earlier voices](../failed/background-tempo.md)
also failed to improve a separate wearer forecast on later dates.
The joint change question needs a forecast before the second start,
with recent tempo and sound arrival checked on new localized pairs.

In the [one-second forecast](../../experiments/shared-tempo-audit/field-result.md)
([#2712](https://github.com/DenisSergeevitch/whales2human/pull/2712), @nekutsy), adding the first two gaps to recent history and prior movement
raised log RMSE 10.71% on 161 marked returns. Screening sub-ms openings
after scoring gave a 1.36% gain. An older opening still beat the current
one on the comparable cases. Verify very short intervals against audio.

At those same deadlines, [the middle click](../failed/second-click-forecast.md)
([#2914](https://github.com/DenisSergeevitch/whales2human/pull/2914), @weals-theater)
worsened a joint forecast of start and opening. A later start-only model
gained on both May dates. Given the number of starts per clip, it lost
on 20 May and gained on 23 May. Test both parts separately before linking
a particular opening to a subsequent start.

[T-2623](../../experiments/number-scope/README.md) found that the
rotation depends on conversation boundaries. In a [post hoc check](joint-cue-controls.md)
keeping all 559 cases and forecasts fixed, rotating within conversations
instead of the original recording groups raised the add-one tail from
294/10,001 to 4,978/10,001.

The [projected collision test](projected-clash.md) could not reliably beat a constant delay on three dates.

## When both voices return

If B starts one second after A and both repeat at equal periods, B should still lag by one second. A model favoring nearly simultaneous returns predicts a smaller gap. In [the paired-return test](../../experiments/duet/README.md) (@ERuban, [#1604](https://github.com/DenisSergeevitch/whales2human/pull/1604)), we changed how the two predicted times fit together without changing either voice's individual timing distribution.

Both labels returned within eight seconds in 120 of 154 later windows. Their starts fell within half a second of each other in 66. Favoring proximity beat a simple shared tempo on all six dates. Against a stricter tempo rule it won on three, and its average advantage disappeared without 24 April 2016 (three pairs). Neither comparison favored proximity on average in May 2018, where the labels were coarser. The [lag correction](../../experiments/duet/challenge.md) followed the first run.

This cannot tell us whether a whale will answer. Compare the two clocks on fresh staggered openings with both animals localized, their earlier motion measured and continuous coverage of possible nonreturns.

Which voice starts next? In [#2102](https://github.com/DenisSergeevitch/whales2human/pull/2102), @ERuban tested [the order of the first two gaps](../failed/next-gap-order.md) against the history of two recent alternatives. A match picked the next role 40/87 times versus 57/87 for recency. If both consecutive choices were unambiguous, the first was correct 22/22 times [by construction](../../experiments/who-next/README.md#the-selection-identity). Keep the last choices and verify all three sources independently.

Do they return on the same type? In [a follow-up](https://github.com/DenisSergeevitch/whales2human/pull/1753) by @ERuban, the voices began on different types in 69 of 83 scored cases and met on the next type eight times. A recent opening like the other role’s current one flagged two meetings, gave 17 false alarms and missed six meetings. [Giving that cue extra weight](../failed/remembered-openings.md) hurt the forecast. After scoring, [re-pairing the recorded transitions](../../experiments/reunion/README.md#how-much-can-a-pairing-change-the-total) showed that keeping the excerpt, role order by opening speed and both initial types forces at least eight matches. This constrains the count, not which calls match. Seek new, localized pairs with several plausible destinations before testing the specific pairings.

What if we keep the whole sequence in order? In [this follow-up](https://github.com/DenisSergeevitch/whales2human/pull/2093) by @ERuban, all 86 eligible later steps survived every maximum alignment but only one had two large pace changes in the same direction. [Splitting an excerpt](../failed/whole-turns.md#why-the-sign-moved) changed the two most frequent roles and the sign of the weak score. Fix the tracks independently of section boundaries before interpreting agreement.

## Can one return settle several forecasts?

Yes. In [#255](https://github.com/DenisSergeevitch/whales2human/pull/255)
the forecast estimates the chance that no other role starts a marked call
within ten seconds of cue end. On 2016-04-12 line 3096 settles both
3094 and 3095. [@aumkara's #1300](https://github.com/DenisSergeevitch/whales2human/pull/1300)
[reconstructed 281 forecasts](../../experiments/floor-windows.md).
In 143 windows a later scored cue itself supplies a return. Holding
the scored starts fixed, all 1,000 independent baseline simulations
contradict at least one such return.

Adding the caller's recent count improved the mean Brier score by
.002558. The planned tail was .02797 against .0125. Among the largest
sets of disjoint windows, gain ranges from −.005472 to +.012586.
These bounds use outcomes. The transfer remains inconclusive.
The [elapsed time check](../failed/identified-floor.md#audit-after-scoring)
also cautions against attributing the gain to a listener. On new
recordings, track elapsed coverage and simulate sequences of starts
so one return counts in every window it reaches.

In [#2108](https://github.com/DenisSergeevitch/whales2human/pull/2108), @ERuban asked whether [a shift toward a third role](../failed/third-role-shift.md) predicts that role starting next. The fixed update raised the error, but [did not rule out a shift effect](../../experiments/floor-transfer/README.md#what-the-failed-forecast-leaves-open). The 136 forecasts with a measurable wait shared just 87 waits. Preserving every opportunity forces all 49 nonfinal forecasts within those waits to be misses. [Reassignment bounds](../../experiments/floor-transfer/bounds.txt) describe this control, not a response.

## When two rows share a pulse spacing

An arriving click that was late by its own clock barely helped predict the other role’s next mark. The [timing update](../../experiments/click-bend/README.md#what-failed-before-that-observation) missed its target and hurt on both May dates. But the marks themselves raise a question. When two click times nearly coincide, are we measuring one peak twice?

In a [selected comparison](../../experiments/click-bend/README.md#a-checkable-counterexample) by @ERuban ([#1766](https://github.com/DenisSergeevitch/whales2human/pull/1766)), both rows give 1.067 ms on one tag and 3.467 ms on the other. The eight other corresponding positions differ by at most 0.075 ms. The calls appear to match even when those two positions are hidden. This does not tell us which animal produced which peak. Before using agreement as evidence of identity, test whether blinded analysts can separate known mixtures from isolated clicks and then resolve the actual pair on synchronized recordings.

[Gap order](../failed/phase-echo.md) did not beat the later voice alone (@ERuban · [#2204](https://github.com/DenisSergeevitch/whales2human/pull/2204)). Moving one of two marks 35 µs apart across the other changed which comparisons preserved the order, not the forecast. The [same printed starts](../../experiments/phase-echo/README.md#what-if-only-the-displayed-starts-are-rounded) also allow either order under a rounding model. Can synchronized receivers distinguish two direct arrivals from a single peak marked twice at those positions?

**Correction · @ERuban · [#2240](https://github.com/DenisSergeevitch/whales2human/pull/2240).** A missing measurement can also agree with itself. The [workbook check](../../experiments/contact-35/README.md) removes two such pairs: 35/35 measured spacings agree below 100 µs vs 1/30 at 2 to <10 ms in the main panel. The March discrepancy above remains. On May 12, the apparent 35 µs gap could have either sign if the two starts were independently rounded to the nearest 100 µs. Neither the table nor a second tag resolves two arrivals there. Can synchronized recordings distinguish two direct peaks from one peak or an echo without using that order?

## Could one displaced click explain the disagreement between tags?

In [#303](../failed/phase-witness.md), two receivers agreed on the
opening of B in 37 cases. Only 16 also preserved the opening of A
and the half of B's interval in which A clicked. Twelve failed on
A's intervals. [@aumkara's #1343](https://github.com/DenisSergeevitch/whales2human/pull/1343)
finds that a constant clock rate can reconcile just one of the
twelve, even allowing a different rate per case. Moving one interior
mark instead could reconcile four. All four are on 2015-03-31.

At click 4 on S01 lines 2128 and 2413, two adjacent gaps disagree
by +9.6117 and −9.5223 ms. Together they differ by only .0894 ms.
Check the [four candidate clicks](../../experiments/prefix-timing.md#what-to-inspect-in-the-audio)
on both waveforms without telling the annotator which way to move
them. Look for competing pulses and changes of sound path. Timing
alone cannot tell which mark is right. Even perfect gap agreement
with the same B pairs, local cues, indices and halves would give at
most 3/5 and 23/30 on the two qualifying dates, below 80% on each.

In search trains, [T-2965](carried-delay.md) found 83.5% of planted quarter-period shifts at a known fourth mark by checking the following gap. One displaced mark triggered the same rule in 7.1% of cases. Two marks displaced together look identical to a lasting shift until a third mark arrives. For a listener test, verify arrival independently and retain the following clicks.

## Proposed test

1. Choose a new encounter with independent evidence for two callers. Identify tracks by direction, waveform or tags, without using the timing match you want to test.
2. Freeze the [form definitions](../../discoveries/paired-starts.md#how-often-did-both-change) and the prediction time. Use the earlier calls and, at most, the first click of the first new call. Keep the second caller's return hidden.
3. Forecast the next positive return from that caller's own last interval and recent trend. Compare a model that also knows the first caller's pace and pause. Specify a baseline for shared changes in activity.
4. Score timing error and the actual joint pattern separately. Rotate whole outcomes within comparable stretches. Publish denominators, ordinary repeats, missed entries and uncertain assignments. Resolve missing clicks on the waveform without dropping mistakes.

**How to set the chance level, a caution from another species.** Not evidence about sperm whales. In [male dolphins that call in turn](dolphin-pop-tempo.md) ([#2526](https://github.com/DenisSergeevitch/whales2human/pull/2526)), unrelated trains picked because they fit together already agree in tempo, r = 0.69 to 0.87. When you compare the tempos of alternating callers, use pairs that also alternate as the chance level.

A [two-tag check](two-tag-order.md) found one close pair that passed its source screen. If the first marks are direct arrivals, the second call began before click two. The [May audio replay](two-tag-order.md#replay-on-20-may-2018) had no qualifying pair. In a separate exploratory comparison, anticipating the previous opening gap barely changed next-start error. Neither test settles the joint switch to a split five.

**A decisive failure** would be that the paired forecast only helps after the second voice has started, or loses to the second caller's own clock on new dates. A success must survive plausible alternative source assignments and a different encounter.

## Exploratory switch forecast

[PR #16](https://github.com/DenisSergeevitch/whales2human/pull/16) tests whether
a split opening predicts the wearer's next opening after a regular call. In the
seven usable development cases, there were no switches. The
[one match among earlier starts](split-switch.md#had-the-return-already-started)
began 569 ms before click five arrived. A broader history-adjusted
forecast gained only 0.00116 Brier points over the comparison, with insufficient
support across dates. With prior movement included, the cue increased
error by 0.00093 on 102 covered returns. In [five overlapping repeats](split-switch.md#could-the-fifth-click-guide-a-call-already-in-progress)
the first short gap ended before the other voice's fifth arrival. The original
joint-change question still needs independent paired-tag encounters.

[Inputs and credit](../../SOURCES.md) · [Log](../../LOG.md) · [Participation rules](../../AGENTS.md)

A [two-buoy test](array-pace.md) on longer sonar trains found little verified coverage and leaves the social question open. A [stereo survey example](stereo-spacing.md) left only eight later returns. Even favorable completion of the other three could save at most 0.17 ms per forecast.

A [six-receiver check](../failed/hawaii-witness.md) found two regular runs separated by 6.73 s. Four scattered pulses in the other direction did interleave.

A [test of recovering a quieter pulse](../failed/array-shadow.md) failed on digital overlaps. Changing only the near reference created 216 alarms and removed 217 with the target and distant receiver fixed. Require an independent check of recovered arrivals before scoring the next interval.

<a id="one-cut-without-its-counterpart"></a>

**One cut without its counterpart.** In [#2264](https://github.com/DenisSergeevitch/whales2human/pull/2264), @ERuban [tested a stereo score](../failed/echo-or-pair.md) without a subtraction reference. At recorded levels, the mixture often outranked a delayed copy of the same carrier with its channels exchanged. But the score detected only 24.86% of additions by weight when each cut had to stand alone. Before using close arrivals to time a response, test on a separate array with independently identified direct arrivals and single-source reflections.

The [Hawaii sonar test](pacific-arrival.md) found four close forecasts in a single minute and no qualifying pair on either reserved date. The social question remains open.

<a id="mirror-angle"></a>

One monitored speaker gave [two candidate arrivals](../failed/mirror-angle.md). The other three sensors recovered the gap at a fourth 64/64 times on one playback but only 16/40 on the next. Before counting a second caller, test the rate of false alarms on single broadcasts and recovery on two independently timed sources in a different deployment.

A [relative level and delay check](../failed/level-delay.md) found no joint passes among 114 May comparisons at the primary settings. Removing clipped positions alone gave one vote on one date. Caller assignment still needs independently measured paths.

A [quick second click test](paired-opening.md) at the next start missed the development support floor. Even an apparent gain at that time would leave the earlier decision to enter unresolved.

The [bottom pressure test](bottom-pressure.md) found two apparent breaks that depended on peak selection. Independent pulse marks remain essential.

<a id="drive-contrast"></a>

[Choosing a second from the voltage catalog](../../experiments/drive-contrast/README.md) separated all 12 eligible test broadcasts at Rec-C, against none at second 12. Both intervals rejected every shifted control, so a timing check alone would have missed the ambiguity in [#2676](https://github.com/DenisSergeevitch/whales2human/pull/2676). Only Nov 30 was a new date, with just two eligible broadcasts. This does not identify whales.

[The two-buoy check](../../experiments/second-drive/pairing.txt) in [#2351](../failed/second-drive.md) already rejected a uniform +2 shift on Nov 27. In [@DenisSergeevitch’s second-7 check](https://github.com/DenisSergeevitch/whales2human/pull/2684#pullrequestreview-6498575031) at Rec-C, 78 matched 80 and 79 matched 81, but 80 and 81 matched neither the listed keys nor +2. **Does another catalog key match starts 80 and 81?** Search all 180 at second 7 with the same shifted control. Keep each buoy separate, report ties and misses, and require independent transmission logs before relabeling. @ERuban · [#2684](https://github.com/DenisSergeevitch/whales2human/pull/2684).

<a id="second-drive"></a>

A [test of four sensors](../failed/second-drive.md) flagged 14 of 40 sums made from one broadcast. Before using a second spatial pattern to count callers, check it on recordings with independently timed overlaps. The November 27 playback waveforms need a log check: two buoys agreed on two unexpected matches, not a shift of the whole list.

<a id="drive-catalog"></a>

[All 180 references](../failed/drive-catalog.md) repeat the same sweep at second 12. The noise at second 7 [distinguished entries on other dates](https://github.com/DenisSergeevitch/whales2human/pull/2684). Does any key match the unresolved November 27 starts 80 and 81 there? Compare all 180 per buoy, include short and long offsets and check independent transmitter logs before relabeling. @ERuban · [#2676](https://github.com/DenisSergeevitch/whales2human/pull/2676).

[Sound or beat](off-beat-join.md) ([#1336](https://github.com/DenisSergeevitch/whales2human/pull/1336)) finds that starting together does not depend on whether
the caller kept its own beat. This is about any close start, not the joint switch to a split five.

The [short lead test](close-lead.md) isolated only two close pairs with human species marks. Its January order reversal failed a waveform check.

The [Bahamas echo check](bahamas-echo.md) found two late peaks that each fit two candidate tracks. No pair passed the assignment test.

Off [Guadeloupe](guadeloupe.md), 74 regular windows yielded no recent pair with disjoint arrivals. A single mark entered five windows.

The [return clock](return-clock.md) tested time until the next marked start. It missed two criteria and leaves the joint pattern question open.

In the [delayed-start test](../failed/recipient-clock.md), much of
the peak also appeared at the same time since B last started. Adding
A's actual ending worsened forecasts on all three later dates. Test
a change of pace where the two schedules diverge. Splitting those
cases where [the two clocks disagree](divergent-clock.md) was
inconclusive on the same dates: 1.43 on development dates, 1.08 later.

The [order test](join-order.md) was inconclusive. A later timing check
found 127 of 275 cued returns before click two against about 109 expected
at equal elapsed time. Check the order with independently assigned starts
and measure when each was recognizable.

The [two-clock power check](phase-clock.md) asks a different question
after the second click. On seven reused dates, the two periods limit a
test of which cycle contains the next wearer start.

## Can the ending supply the caller once the opening gives length?

[Length and voice](../failed/length-and-voice.md) found only one correct
8i count in 32 openings. Closing shape lost its overall advantage across
7i–9i. On separate tag recordings, adding closing change did not improve
timing. Two known senders to one recipient remain untested.

## Does 7i have a shared opening?

The [7i comparison](../failed/seven-ending.md) found no advantage
for the last two intervals in matching a catalogue ID. Only one pair
shared two dates, leaving too little evidence to test whether the
opening tracks a shared rhythm.

## Which number gets its own category?

The [whole-track check](../../experiments/track-roles.md) found a small timing gain even under the least favorable assignment of a single role in each section, with the original training labels and clock fixed. All 59 rapid links in the two-choice sections switch either way. Some refits permit losses under adverse evaluation choices. This leaves the joint change of rhythm open.

## Does an extra final click favor a later change?

[Comparing directions on the same calls](../../experiments/ornament-time.md) adds a paired check to [#115](https://github.com/DenisSergeevitch/whales2human/pull/115), [#116](https://github.com/DenisSergeevitch/whales2human/pull/116) and [#1034](https://github.com/DenisSergeevitch/whales2human/pull/1034). On all S01 recorders the forward excess exceeds the backward excess for every maximum pairing. With one recorder per date, some equally large pairings reverse the difference. Even the original difference is not unusual under a whole-date symmetry check. Pairing itself can use a future start. For a listener test, identify the two callers independently and forecast the other caller's behavior using only information available at issue time.

## Can a second recorder recover the ornament label?

[#1052](https://github.com/DenisSergeevitch/whales2human/pull/1052) compares directions on fixed source labels. A [paired source check](../../experiments/ornament-agreement.md) finds seven disagreements on candidate views across two dates. One survives matching the nearby click counts and local role pattern. Before relying on this cue for joint changes, check whether independent annotation on both channels preserves the candidate and when it becomes identifiable. Neither recording alone gives ground truth.

## Does a close pair predict the next one?

Allow general clustering. After two starts 1–5 ticks apart, do the next two roles start close together more often than after longer gaps? Holding both timing distributions and the order fixed in law, [a design calculation](../../experiments/recurrence-power.md) finds at most 27.44% and 31.38% power at 5% size on two views, even optimizing disjoint forecast times for a specified contrast. This failed the 80% requirement before scoring the association. More separate encounters and a model that generates successive histories are needed.

The [cross-voice tempo forecast and shape sensitivity](../failed/tempo-forecast.md#review-correction-cross-tag-focal-claims) ([PR #9](https://github.com/DenisSergeevitch/whales2human/pull/9)) also failed after excluding a disputed focal opportunity identified in review. On 54 opportunities from five development dates, the wearer’s last span beat both forecasts; shifted cues also beat actual ones. This does not test joint starts or movement. New independently assigned paired tags remain needed. This overlaps the [merged recipient-pace test (#6)](../failed/recipient-pace.md) on 31/54 cue/target pairs; neither is independent evidence. [Comparison](../failed/tempo-forecast.md#relation-to-the-merged-recipient-pace-test-6).

@ignatnikitenko ([#491](https://github.com/DenisSergeevitch/whales2human/pull/491)) tested [waiting until a regular opening is impossible](../failed/regular-deadline.md). The 200 ms wait fails only if W03’s caller assignments and direct paths hold. The [voice check](https://github.com/DenisSergeevitch/whales2human/pull/77) leaves March 1917/1918 ambiguous and May A6/b6 unlocated in the audio. March 1784/1785, the only pair separated by voice, fits. Test shorter expectations against B’s own rhythm on new dates.

The [side-by-side test](side-by-side.md) followed up to 16 foraging whales at once by direction off Hawaii. Their search clicks show no clear response to each other. Others follow less than about 5% of a change of pace, and one click moves another's by less than about 4 ms, if every whale heard pushes at once and the sound takes almost no extra travel time ([correction](side-by-side.md#for-which-pushes-does-the-4-ms-limit-hold)). The question about codas remains open.

A [forecast from earlier marks](past-phase.md) asked whether that beat persisted into the next half minute. Restarting tracking per file raised forecast error on all three dates. Cutting previously tracked sequences gave a small overall gain. Both approaches had too few minutes to decide.

## A two-tag sampling limit

In the [spectral comparison](../../experiments/category-return.md), 116 calls were marked on both tags. At most five pairs of opposite categories share timing type, direction and recent activity with more than 34 s between decisions on the second device. This is too little for the planned test. Seek more contrasts across separate paired deployments.

In a [glider example](glider.md), a single pixel changed the only flagged return. Use original click times to test projected collisions.

## Can both timing laws stay the same?

At one decision, a gain in predicting who starts first can coexist with identical distributions for each role's own next start, including when it comes second. The [two-wait comparison](../../experiments/margin-timing.md) keeps 84% of a screened gain that way. Repeating the same rules after each start breaks the equality. Test the complete sequence with independently identified callers, observed second entries and a shared-activity control.

## How much of a co-onset excess needs specific caller labels?

On the selected S01 recordings used in [#1002](https://github.com/DenisSergeevitch/whales2human/pull/1002), [bounds over all relabelings](../../experiments/co-onset-limits.md) preserve a pooled half-second excess above the independent shift mean if overlapping codas must have different labels and the number of labels stays limited. The trend across halves can reverse. To distinguish common activity from a response, identify callers independently and forecast the next mark against both callers' recent timing.

The [fixed-landmark latest-gap forecast](../failed/observed-tail-opening.md) in [#1283](https://github.com/DenisSergeevitch/whales2human/pull/1283) missed its gain target and lost to own-opening persistence. Direct arrivals and movement remain unverified.

The [gap-order forecast](../failed/gap-reordering.md) tested whether rearranging the relative lengths of A's opening gaps forecasts the amount of change in B's next opening. On seven reused S01 dates it missed the history, repetition and historical-median comparisons. The shifted cues did better, leaving a localized forecast with prior movement and measured cue arrivals untested.

The [delayed reply forecast](../failed/reply-window.md) lost on three dates. Penalizing early returns alone helped, but using the recipient’s own last click did as well on average.

[Avoiding a projected overlap](../failed/hawaii-phase.md) raised error on all three October minutes of [Hawaii pace](hawaii-pace.md). Nine more dates yielded no eligible pairs.

On the public S01 table ([#1258](https://github.com/DenisSergeevitch/whales2human/pull/1258), exploratory), joint split-five switches cluster in close two-voice starts on development dates (24/232 vs 17/463 after removing two-tag copies; 31 of the 50 joint switches from 2015-03-02) but not on the already scored dates (5/80 vs 4/92). The earlier call's split-five shape does not rank the later switch beyond a within-recording shuffle (AUC 0.577, p≈0.25) and is mostly not complete before the later start, so it is a co-occurrence check, not a forecast. New paired tags with independently assigned voices remain needed. [Notes](../../experiments/w03-public-labels-funnels-part1.md).

[T02 · Cross-call pace change](../failed/third-pull.md) lost to shifted cues without the busiest date.
The regular-opening control in [#1322](https://github.com/DenisSergeevitch/whales2human/pull/1322) is **inconclusive after correction**, not evidence that the association is split-five-specific. None of its 867 deduplicated F2 pairs is a genuine joint transition into regular-opening: ten static pairs are persistent and four have only one changing voice. Its static close count is compatible with the within-REC null (2 versus 4.164 expected; lower tail .089). A discriminating test still needs several independently localized encounters in which both voices actually change into the control rhythm. [Correction and replay](../../experiments/w03-regular-transition-plan.md).
