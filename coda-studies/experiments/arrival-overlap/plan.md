# Does an opening or a pair of interlocking rhythms predict a return?

T02 · local study, 2026-12-22 · for @yes-i-like-pina-coladas, analysis by Codex.
Base a740827. Written before calculating these scores. All observations exploratory.
Known results include #14, #398, #737, #794, #864, #865, #914, #979, #1061,
#1099, #1113, #1181 and pending #1182. No fresh confirmation sample.

## Views

Use pinned S19A annotations from Assayag et al. (2026), S06 v2 movement from
Jacobs et al. (2024), and S04 worksheets and mono audio from Gubnitsky et al.
(2025), Dominica Sperm Whale Project. SHA-256 from #794, translator/sensors.sha256,
inputs.sha256, may-audio.sha256 and sensor-shape.sha256. Do not redistribute data.
Local tag times, not absolute times. Assess printed labels. Focal is the
presumed tag wearer B, nonfocal pools other voices A. No assumption of identity,
attachment, silence, direct paths, audibility or sound perception from a label.

Training (2014 Apr 16/24/29, 2015 Mar 2/19/26/31): 106a 114b 119a 061b
078a 085a 090b. Later (2015 Apr 1/7/10, 2016 Apr 12/24, May 13):
091a 097a 100a 103a 115b 134a. Omit 133 for the clock dispute.
One view per date, not independent animals. For these tags stop at sensor
end or 30 s before #794's suspected release. Unshifted pressure, see #488.
May 20/23 2018: keep #794's 17 clips (exclude unlabelled, extra overlapping
views and 140b/27 and 143a/8), all clips of a day together. Drop conflicting
wearer marks on both tags (same date, count and all inter-click intervals
within 2 ms incl., all views), also test including them. This is retrospective
quality control. Only use complete positive gap sequences of at most 41 clicks.
Treat each tag as one stream and each May clip separately.

## Experiments

1. **Can we measure changes in travel time?** On S19A same-date tag pairs
match at least four clicks, equal counts, all gaps within 2 ms. Use a modal
rounded offset with at least five votes then unique links within 1.5 s of
that offset, count decoys at ±30 s. Use opposite wearer credits, excluding
double credits. For every two linked codas from opposite wearers starting
within 1.5 s on both tags take emission lag as mean of signed within-tag lags
and travel as half the difference (A's tag lag minus B's for A then B).
This assumes direct reciprocal paths, stable clocks and geometry, and
correct attribution. Count how often the second caller started before
the other's second click on its own tag with 2 ms and 10 ms margins.
Compare arrival and emission alignment only with independently verified
paths, at least 20 eligible pairs per date on four dates and ≥50 ms
within-date travel spread on each. Otherwise report the timing limitation.
Try the same linkage within cross-tag S04 clip pairs as a separate audit.

2. **Does a marked opening improve the forecast?** Fixed 200 ms clock,
last B start 1–8 s old, outcome a B start in (t,t+0.2]. Include final
opportunities if recorded. Compare a history model with B cycle, previous
period, own and other activity up to t and ordinary clicks including
any A click aged [0.2,0.8) s, to that model plus an A opening flag
in that band. No future inputs in that comparison given the annotations.
Check with B depth, speed and pitch at t−1 s on S19A. Fit fixed logistic
ridge with unpenalised intercept, summed loss plus half squared slopes,
training dates only. Test without movement on May, with and without on
later S19A. Negative controls: older opening [1.2,1.8) and mirrored future
opening 0.2–0.8 s ahead (diagnostic, never a live input). Also require
the third click by t in a delayed-cue check. Require positive coefficient,
mean gain ≥1 nat per 1000 clocks on later dates and May separately,
positive on both May dates and after leaving each later date out, beating
both controls on each panel. One nat is #864's practical threshold.
Failure retires this specific forecast. Sensor or annotation gaps limit
the interpretation. This is not a two-animal motion or real-time audio test.

3. **Do they fill each other's gaps?** For each B choose the closest
overlapping A start (tie by row) with ≥3 clicks each, shared time ≥100 ms
and no cross-click within 2 ms. Preserve both trains exactly. Shift A as
a whole within the same signed 100 ms onset-lag bin in 1 ms steps
(including observed position), keeping B fixed. Enforce the same overlap
and separation conditions. Require ≥25 positions. Use the same rule for
the observed and displaced trains. Take each click strictly inside the
other's gap, assign phase p in (0,1). Average 1−2|p−0.5| over both
directions (zero if empty). Higher means closer to gap centres.
Compare real score minus within-pair mean, equal weight per date.
Check 50 ms bins and retaining shared clicks. Check May audio for
local impulses at marked clicks versus displaced windows; impulses alone
cannot identify the source. Require ≥20 pairs per panel (training, later,
May), ≥4 dates in each S19A panel, both May dates and ≥0.05 excess in
each panel stable in direction on deletion of any one date. Use a whole-day
sign-flip diagnostic and bootstrap dates. If one panel misses the target
the proposed general pattern fails on this sample. Insufficient counts or
wide uncertainty preclude a population exclusion. No cutoff search.

4. **Does the joint timing add information?** Among the primary pairs
with a next annotated B start within 8 s of B onset and at least 200 ms
after both endings, predict log seconds between B starts. This is a
conditional retrospective comparison, not a forecast of whether a reply
occurs. Use previous B period, recent call counts, individual durations,
click counts, opening gaps, start difference and overlap duration.
Add only the centred score from (3). Fixed ridge, train-standardised
predictors, sum of squares plus 10 times squared slopes with free intercept.
Measure relative reduction in equal-date mean absolute log error versus
baseline and compare to repeating B's capped previous interval. Require
≥5% reduction in each test panel and a win over repetition, with the
same count floors as (3). Report exclusions and date influence.

Recount key outcomes independently. Keep changed assumptions and failed
comparisons visible. No outcome here suffices to prove meaning or cognition.

## Details locked before clock or overlap scores, after the linkage count

The reciprocal count gave 13 on 091 and one on 140. No other outcome yet.
Use 0.5 s age bins, capped previous period, scheduled-return flag, own and
other activity for 8 s, click counts at ages [0,.2), [.2,.8), [.8,2),
plus a nonfocal click indicator in the cue band. Older and future controls
are individual alternatives to the same baseline. Count recorded starts in
(t,t+.2], with mirrored cue in (t+.2,t+.8]. Cap prior period at 10 s,
default 10. As an additional diagnostic use any nonfocal click in the band
preceded by ≥0.6 s without another nonfocal click, without access to coda
boundaries. Still requires role marks. Pitch and movement controls use
depth at −1 s and prior 2 and 10 s speed. Unavailable movement is flagged.
For the overlap controls use floor bins, match only onset-anchored pairs
on the observed record, preserve that pairing under displacement.
Use clip bounds. Audio check uses peak absolute successive sample difference
within 2 ms vs the higher peak at ±25 ms. Displacements need not be silent.

## Publication note, 26 December 2026

Added after analysis. The [first plan on this branch](https://github.com/yes-i-like-pina-coladas/whales2human/blob/8d0530f69215c5de8619be369cc7bd295ac285f7/experiments/arrival-overlap/plan.md) preserves the text of local revision `6c5066321`. The publication branch consolidates later development. Dates and hashes describe local work, without independent registration.

The [joining guide](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/joining-summary.md) and [block shifts (#1253)](https://github.com/DenisSergeevitch/whales2human/pull/1253) already constrain claims about overlap in the same Dominica records. Here the comparison holds both internal rhythms fixed, ranks their placement within each overlapping pair and asks whether the later clicks were predictable before they occurred. Better performance than admissible shifts and the wearer's own pace on new encounters would distinguish a stable timing rule from a coincidence. The best-tenth count and next-click checks came after the primary score. The assignment limits in [interval following (#1513)](https://github.com/DenisSergeevitch/whales2human/pull/1513) also apply.
