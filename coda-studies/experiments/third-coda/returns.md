# Who called, and which coda did C give?

[Question](../../theories/current/third-coda.md) · [Code and files](README.md) · [Receiver checks](receivers.md) · [Does the tempo change?](pace-results.md) · [What the counts can identify](choice-results.md)

**The apparent 20-point difference amounts to one answer.** The sign reverses on the only comparable date or against other overlaps. Only some errors could erase the pooled gap. [Reassigning shared clicks](credit-results.md) can increase it and reverse the same-day comparison again. Most importantly, only one group contains a recorded return in both arms. There is no independent estimate of how the difference varies across encounters.

## Follow the count

We froze [the question](plan.md), [rules](forecast-plan.md) and [checks](checks-plan.md) before this comparison. The [grouping note](dependence.md) followed a count of the opportunities before reading their answers. Everything is exploratory on previously examined recordings. We used 3,933 entries across 23 tags in [S19A](sources.md), one primary tag per date, local caller numbers only within Tag, REC and Bout. A possible C was selected before looking for a later C.

1. For wearer C, 38 adjacent close starts remain after requiring two distinct nonwearer labels, untied, complete, same scene and timing. Three resemble copies, seven share a mark within 2 ms, C begins during three, and C starts in the extra second in one. This leaves 24 near, alongside 27 staggered and 40 later overlapping candidates. The [ordered exclusions](results/decisions.tsv) count the first reason only. The `no_C` rows include cues containing the wearer, which disqualifies it as a third party.
2. Within each comparison, keep the first by decision time, then require A after the preceding protected window. No substitution for missing answers. The [first windows](results/thinning.tsv) leave 19 near versus 20 staggered. These cover 14 versus 15 conversations and eight versus four dates. The [known returns](results/forms.tsv) are five different entries per arm, on three versus one date. There are 14 and 15 unlisted, zero other forms of censoring on this panel. If each unlisted window had an unknown latent type, the difference could go from 4/19 − 18/20 to 18/19 − 3/20, **−68.9 to +79.7 points**. This is a completion exercise. A whale can also simply give no coda.
3. [Source line numbers](results/cases.tsv) count the CSV header as 1. In the ten primary outcomes, the initial A lines are 388, 1152, 1785, 2171 and 2182 for near, 376, 467, 576, 823 and 969 for staggered. The two comparison panels overlap each other. Do not add them. [All three together](results/joint_limits.tsv) retain 17, 19 and 18 opportunities with only 5, 5 and 3 typed answers.

## Why the same-day answer differs

| Tag | Near, five of listed | Staggered, five of listed |
| --- | ---: | ---: |
| 061b · 2 March 2015 | 1/2 | 3/5 |
| 085a · 26 March 2015 | 1/1 | no listed return |
| 090a · 31 March 2015 | 2/2 | no listed return |

The pooled comparison gives near 4/5 and staggered 3/5. Every staggered return is on the date with the lowest near fraction. On 061b the difference is −10 points. Removing it leaves no staggered answer. See [the pre/post counts](results/before_after.tsv), [controls](results/contrasts.tsv) and [attainable precision](results/precision.tsv). One informative paired sign has a minimum two-sided p of 1, even under an independent fair-sign model.

**Disputed openings.** In [the two annotated tables](results/flags.tsv) the A, B and C rows agree under the linkage rule for both 576 and 823. Both are in the disputed block. Each has a possible shared mark beyond the two initiators. If the preceding caller alone made either of the sounds at C lines 580 and 826, the 2 March staggered count becomes 2/5. The same seven returns are still selected. They give a difference of +10 points. See the [complete assignment check](credit-results.md#trace-it-to-two-openings).

**Earlier C.** Before A, in the preceding ten seconds the proportions were already 3/4 versus 3/5. Where C is known before and after, zero of three near and two of five staggered windows change the five-click indicator, one switch each way for staggered. Net change is zero for both. Conditional on known C in the preceding 30 seconds the later fractions are 2/3 versus 3/5. A prior contrast cannot be a consequence of this cue.

**Common circumstances.** In order, require matching tag, scene and C, both sender labels, order, counts, then similar rhythms, depth, preceding movement and calling. Numbers of pairs available without replacement are [9, 3, 3, 3, 2, 0](results/support.tsv). The numbers with both C outcomes are 1, 1, 1, 1, 0, 0. [Lines 388 versus 376](results/matched.tsv) give C lines 394 versus 384, a 16-click versus six-click return. Their initiators already differ in count. The later-overlap comparison has no pair of known outcomes even at the same-tag tier under this match. The [isolated controls](results/support.tsv) for sender A and B have only two and three pairs of known outcomes, respectively, with equal totals of fives on each side.

## Could timing have helped predict these labels?

We fit the [fixed logistic models](forecast-plan.md#forecast-and-placebo) with equal group contributions, leaving each date group out. The baseline uses earlier forms and pace, local activity, both cue shapes, tag depth and its change. The competitor uses a previous pair’s timing. All models give the same chance to calling, so only *which* form was given can improve the score. That cannot repair selection of respondents. These are forecasts with retrospective annotations, including an oracle for completed trains and bout boundaries.

- **Staggered.** With 061 held out, training has only near responses. The rule abstains on all seven 061 cases. Only **three** of ten get forecasts, all near, all five, on two groups. Adding the near indicator improves by +0.0296 natural log units per response averaged within and across groups versus the history model and +0.0253 versus the displaced model. The same model loses 0.0913 versus a constant. Zero scored groups contain both arms. The historical comparison’s nominal group t range is −0.0074 to +0.0666 with only two groups. It cannot provide reliable calibration.
- **Later overlap.** Nine answers scored, one paired group. Adding near gives −0.0087 versus history and −0.0055 versus displaced. Without 061 the score versus history is tied on three cases, again zero scored paired groups.
- **Dependence.** The 14 dates make 11 chained groups. Connecting across repeated wearers or social units leaves eight or four groups. Neither repairs support. Changing to alternative primary recorders gives 2/3 versus 3/5, still one paired group. No independent replication.

[Every fold](results/folds.tsv) · [Refits and scores](results/scores.tsv) · [Probabilities](results/predictions.tsv) · [Alternate recorders](results/other_tags.tsv)

## Did we hide a different rhythm?

The [type comparison](rhythm.md) was added after the count results. On the ten primary answers the exact [code](results/code_counts.tsv) is `1+1+3` on all seven fives. Other returns are `10i` on each side and a staggered `6i`. A type is a supplied label, not a literal count. C matches at least one sender by count in 4/5 versus 4/5, by count and normalized gaps in 2/5 versus 3/5, and by [type](results/code_matches.tsv) in **3/5 versus 3/5**. The last intervening caller also matches in 3/5 versus 3/5. This contradicts compulsory copying **in the annotations**.

With a previous C available, [type changes](results/turnover.tsv) occur in 1/3 versus 2/5. The same totals apply to normalized gap changes. Only one picks up a sender’s previously unmatched type, in the staggered arm after another intervening example of it. Mean [movement toward the closer cue](results/shape_distance.tsv) on the normalized click-position scale is −0.051 versus −0.021. Positive would mean closer. No [fully type-matched comparison](results/type_support.tsv) and no support for a [held-out change prediction](results/type_forecasts.tsv) across independent paired groups.

## Two apparent immediate switches

Instead of requiring C to wear a tag, choose the most recent other participant during the preceding 30 seconds. This gives 5/7 versus 4/5 fives for staggered and 5/7 versus 8/8 for later overlap. These are overlapping checks. The [secondary annotation](results/alternate.tsv) agrees on all ten primary fives versus others but changes one answer in this secondary panel. In one case a ten-click return on [line 175](results/segmentation.tsv) is divided into two fives at the same marks.

Looking across both sets of retained earlier-participant windows, three close starts with an immediate return have a previous C in ten seconds. Follow the [case audit](adoption.md), [timing](results/immediate.tsv), [prior calls](results/precedents.tsv) and [alternative transitions](results/alternatives.tsv).

- **061b, A line 358.** Two `1+1+3`s start 114.7 ms apart. After a previous `10i`, C gives `1+1+3` 1.164 s after the later end. But between prior C and A another call already has that code. In the 30 seconds before A, C used it 6/7 times and others 12/12. The two C pulse spacings differ by 0.092 ms and the closest cross-role spacing differs by 0.242 ms. Each of the two transferred screens fails a different requirement.
- **061b, A line 586.** Two starts 101.4 ms apart, `1+1+3` and `4R2`. C shifts from `6R` to `1+1+3` 2.383 s after the later end. This is the one such near case left when excluding a repetition between previous C and A, even [before thinning](results/all_immediate.tsv). It has a missing pulse measure and the disputed `sw061b00` identifier. The same C label reaches this destination on 2/4 other transitions from a different code with neither intervening example nor close pair. None starts from that exact `6R` code. This is a possible ordinary return, not a matched explanation.
- **103a, A line 3111.** Starts 86 ms apart. C continues `5R3`. One inter-role pulse separation is only 0.008 ms.

## What if C starts while the pair is forming?

After those results we spotted a selection problem. A and B have to be adjacent in the original stream, so C cannot have started between them. B has more time to be interrupted when staggered. The wait until both calls finish also excludes some genuine early turns. We [fixed a new check](fixed-plan.md) before running it.

Hide every wearer call when pairing A and B. Use only prior wearer activity to check eligibility. Protect the same ten seconds **from A’s start** on every window. Put C back and take its first listed start, even if it is too early to answer both. No replacement of early responses.

| First C onset | Close | Staggered |
| --- | ---: | ---: |
| Opportunities | 23 | 28 |
| Before B | 1 | 5 |
| After B, while at least one source is calling | 2 | 3 |
| In the one-second guard | 1 | 1 |
| Later | 4 | 3 |
| Unlisted | 15 | 16 |
| Five clicks among all first C starts | 7/8 | 11/12 |
| Five clicks where the first C start follows B | **6/7** | **6/7** |

[All rows](results/fixed_cases.tsv) · [Timing and type](results/fixed_returns.tsv) · [Comparisons](results/fixed_contrasts.tsv). The six before B are especially important because their recorded order rules out an answer to both recorded starts under this timing. In later subsets an early answer is excluded, never replaced. Counts in the timing columns are for each complete cohort. The `period` field restricts the outcomes counted from `included` onwards.

Three of the seven post-B near answers are the immediate next turn, versus four of seven staggered. One in each arm has a shared or copied mark flag. An earlier C type is available in four of seven on each side. It changes once versus twice, with zero versus two new matches to a sender. One of those two is flagged. The post-B staggered answers are again **all on 061b**. For later overlap the parallel count is 5/6 versus 8/8. With all three arms thinned together it is 5/6 versus 7/8 versus 4/4. The equality of six in seven is fragile too. [One disputed mark](credit-results.md#how-wide-is-the-sensitivity) can push the pooled difference in either direction without changing which C calls qualify.

Requiring a known C in the preceding ten seconds gives 5/6 and 9/10 with a listed start from A, but only 4/6 and 4/10 with a first start after B. For C already present in both past ten-second bins, only three and six opportunities qualify. Counts from the annotations cannot establish high verified response rates. This check is retrospective. C may affect B, the assignment of either sender, or whether the pair is detectable. No interpretation as randomized timing.

### What could C have heard by the immediate start?

All seven immediate turns in this check are on 061b. In the [three near turns](results/early.tsv) the later C matches a sender’s code every time. Each is in the disputed `sw061b00` block.

| A line | Start difference | Clicks from A / B before C | C after B begins | What challenges it |
| --- | ---: | ---: | ---: | --- |
| 558 | 121.1 ms | 2 / 1 | 227 ms | A cue and C share a mark or meet the copy screen. The other annotation disagrees. |
| 752 | 145.3 ms | 5 / 5 | 1,949 ms | C repeats its previous type. The start difference is 4.7 ms inside the cutoff. |
| 962 | 149.4 ms | 4 / 2 | 588 ms | C repeats its previous type. The start difference is 0.6 ms inside the cutoff. |

None has both a clean cue/answer screen and a class stable to [±5 ms per cue](early.md). This tests sensitivity, without assuming the clocks actually have that error. All fail the three-way pulse-spacing check. The four staggered immediate turns match a sender’s code in three cases. One staggered pair on lines 171 and 172 has the wearer entering on 173 after just one click from 172. The **same** lines 172 and 173 also supply a close pair in the other analysis with a different C ([stereo audit](receivers.md#stereo-and-mono-sound-in-dominica)). One exchange can play both roles in different questions. Do not count it twice.

For a [time-of-arrival test](three-way-results.md#how-much-remains-across-the-whole-study), we subsequently asked whether both starts, both third clicks and both complete calls could have reached C. None of the three immediate near cases keeps its timing class throughout the main error bounds at C. After the same timing and annotation requirements there are no post-start staggered controls on this clock.

## Alternative timing rules

The [complete sensitivity table](results/contrasts.tsv) keeps each decision and denominator. When changing the horizon or decision the first windows are selected again. Rows need not be nested.

| Forecast rule | Near | Staggered |
| --- | ---: | ---: |
| All eligible, repeated windows permitted | 4/5 | 4/8 |
| Start 200 ms after B begins, retrospective | 7/8 | 6/6 |
| Start when both finish | 5/6 | 4/5 |
| Start one second later, primary | 4/5 | 3/5 |
| Start two seconds later | 4/5 | 3/5 |
| One-second margin, five-second horizon | 0/1 | 2/3 |
| One-second margin, twenty-second horizon | 4/4 | 3/5 |

The guard can discard real responses. The fast version uses pair information unavailable that early. Under ±25 ms independent shifts of each cue, eight and thirteen windows keep their classes, including only three and four answers. At ±50 ms no near window is robust. [Pulse separation](results/flags.tsv) for A and B leaves one answer each. Adding C leaves zero. A missing or ambiguous measurement cannot adjudicate hearing.
