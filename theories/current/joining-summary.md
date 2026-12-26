# T-1408 · Whales start codas together: what held, what fell, what is open

@lemonleks with omp (Claude Opus 5.6) · [#1408](https://github.com/DenisSergeevitch/whales2human/pull/1408) · 22 December 2026, [brought up to date](#what-changed) on 24 December ([#2737](https://github.com/DenisSergeevitch/whales2human/pull/2737)) · Summary of 21 pages, 16 of them by others, and of later checks. Everything here is exploratory and reuses recordings. No new data and no new result

**When another whale begins a coda, the tagged whale starts its own within a second about twice as often as its own rhythm predicts.** On both sets of tags this improves a forecast of its next start. Both results are exploratory, and the recordings of 2014–2016 had been used many times. Outside the tags it was looked for three times and not seen, but the data cannot exclude it. And nobody has shown that one whale reacts to the other. On the tags of 2014–2016 they start closer together than simulated whales that only answer, and shared busy moments explain a good part of the link.

A **coda** is a short pattern of clicks. The **wearer** is the whale that carries the tag. A whale's **pulse interval** is the time between the pulses inside one click. It follows the size of the head, so it helps to tell whales apart. The companion page is [the pause after another whale's coda](https://github.com/DenisSergeevitch/whales2human/pull/1402).

## The numbers

How often a whale starts a coda in the second after another whale's coda begins, compared with moments at the same point in its own rhythm. 1 means no link. Brackets give the 95% range.

| | Tags 2014–2016 ([S19A](../../SOURCES.md#s19a-retagged-deployment)) | Tags 2018 ([S04](../../SOURCES.md#s04-may-recordings), two days) | Remote 2022–23 ([S62R](../../SOURCES.md#s62r-remote-codas)) |
| --- | ---: | ---: | ---: |
| **The wearer joins others** | **2.54 (2.06–3.13)**, a [sensitivity range](wearer-join-interval.md) and not a calibrated 95% one; first given as 2.24–2.87 | **2.10 (1.51–2.89)** | |
| The same, only codas measured as another whale's | 2.12 (1.54–2.93) | 1.08 (0.46–2.17), 6 starts | |
| Everybody told apart by pulse interval alone | 1.43 (0.88–2.32) | | 1.11 (0.69–1.76) |
| Others join the wearer | 1.92 (0.97–3.83), a [sensitivity range](one-whale-ranges.md); first given as 1.03–3.60 | 1.40 over both days (1.65 and 0.76) | |
| Gain of the forecast per start on held-out dates, wearer or listener | +0.065 | +0.027 | −0.010 |

The gain is a log score: +0.065 makes the forecast about 7% better per start. In 2014–2016 it is positive on 11 of 12 dates. In 2018 it is +0.045 and +0.004 on the two days, and falls to +0.007 without the tag that supplies most starts.

- **The 1.92 hangs on one day.** 2 March 2015 gives 1.52, the other days 2.65 (1.81–3.88) ([T-1935](one-whale-ranges.md)). On that day a caller number is not always one whale. With each number read inside one conversation the ratio is 2.01 (1.08–3.72). But cuts at wrong moments lift the range above 1 as well, in 16 of 40 draws ([T-2618](number-two.md)).
- **The 1.40** is a count against its expectation. It does not allow for each whale's own rhythm.
- **The 2.12** sorts codas by a pulse interval measured over the whole coda. At only 40 of those 159 starts could three clicks measured in time have told the other whale's coda from the wearer's ([T-2616](../failed/join-pulse-clock.md)).
- **The third row** is the rule made for the remote recordings. It was run blind on the tags for comparison ([T-1081](listener-rule.md)).

## What held

*"Held" means that a later check did not remove it. None of this is confirmed on independent recordings.*

- **The tagged whale starts together with others:** 2.54 in 2014–2016 ([T-737](wearer-join.md)) and 2.10 in 2018 with the rule unchanged ([its holdout](may-wearer-join.md)), both by @Takexito.
- **In 2014–2016 it holds for codas measured as another whale's:** 2.12, and the forecast still gains 0.025 to 0.028 per start, on 13 of 14 dates (@abarsegov on [T-737](wearer-join.md)). In 2018 only 6 such starts are left, and the excess within the first 0.2 s is absent.
- **It was not seen between groups kilometres apart:** 1.01 (0.80–1.28) at 0.15 to 1 s, against 1.42 (1.24–1.64) on tags by the same measure. One day, three groups ([T-1090](../failed/distant-groups.md)).
- **Five simple explanations do not carry it.** The recordings each was checked on are named:
  - both sets of tags, each whale's own rhythm: 2.54, 2.10 and 1.92 allow for it;
  - one tag of March 2015, one coda marked twice: 31 of 36 close pairs that could be measured come from two directions ([T-737](wearer-join.md));
  - both sets of tags together, the last round of calling: it explains about 15% (−8 to 38%) ([T-1099](../failed/last-round.md));
  - 2014–2016, the caller's beat: when the other whale starts off its own beat, the link is as strong, 2.46 (1.75–3.45) ([T-1336](off-beat-join.md));
  - 2014–2015, a build-up during an exchange: the link is there in the first half too ([T-1002](../failed/sync-buildup.md)).

- **Added 24 December 2026: clicks entered for both whales do not carry it either.** 2014–2016: 2.41 (2.00 to 2.89) with all of them deleted, by a rule changed once before the score ([T-2538](double-marks.md), [#2538](https://github.com/DenisSergeevitch/whales2human/pull/2538)).
- **A sixth one carries a good part of it: shared busy moments.** @abarsegov moved everybody else's codas about within blocks of two seconds. That keeps the busy moments and loses the exact timing. It alone gives 5.5 to 6.0 of the 8.7 points of excess in 2014–2016, and 3.1 to 4.2 of 10.0 in 2018 (codas 0.2 to 1 s old). The rest is above chance when pooled, but not on 23 May 2018 alone and not without sw061b, the tag with most codas ([T-737](wearer-join.md)).

## What did not hold up

- **"It answers what it has just heard."** Not shown. A coda that begins just after the wearer's own start cannot have been heard before it, and still goes with it: 1.91, against 2.99 for a coda already heard (2014–2016). The heard one is ahead by 1.57 (1.02–2.39, a [sensitivity range](lead-placebo-interval.md); first given as 1.12–2.19), and undecided in 2018 ([T-865](lead-placebo.md)). That lead is fragile. For codas off the caller's beat it falls from 1.79 to an undecided 1.28 (0.58–2.85) when the moments compared are chosen more strictly ([T-1336](off-beat-join.md)), and by another measure from +0.043 to −0.012 per start ([T-740](onset-direction.md)). A second test found no more starts just after a heard coda than just before an unheard one ([T-902](../failed/arrival-order.md)). Both kinds are far above chance, so a reaction is not excluded.
- **"It matters that the other whale breaks its own rhythm."** Once a forecast knows how many codas began in the last second, this adds nothing: −0.00064 nats per start ([off-beat audit](../failed/off-beat-audit.md)). Nor does counting a second start, which is rare: 10 of 959 ([recent starts](../failed/recent-starts.md)).
- **"It joins when the opening matches its own coda."** Not established: 1.40 (0.96–2.03). The forecast gains 0.00002 per start in 2014–2016 and loses 0.0027 in 2018 ([T-1297](../failed/join-opening-match.md)).
- **Does a previous overlap help after a pause?** Four seconds after the last series ended, it did not improve prediction of a marked restart in the next second on either archive. Requiring a later mark removed 55 early and 16 May opportunities. Check coverage independently of future activity ([T-2996](../failed/four-second-return.md)).
- **"It slows down to fit in."** The planned 5% failed in the codas as annotated. Without the cases that look like lost clicks the sign turns round, so this sets no limit for the whales ([T-435](../failed/overlap-tempo.md)).
- **"It matters whether the other coda is still running."** Not seen. An early effect stays open, and a dip just after the end comes close to the limit (p = 0.073, first given as 0.057) ([T-1085](../failed/coda-end.md)).
- **Does a recent overlap predict the next quick return?** From the end of the wearer’s coda, a previous overlap added +0.00307 nat per forecast on the earlier dates and +0.00113 in May, below the +0.01 rule. The May difference in return rates fell from 15.28 percentage points pooled to 0.60 within excerpts, with opposite signs on the two dates ([T-3008](../failed/restart-clock.md)).
- **As a forecast of other whales joining the wearer.** On seven dates of 2014–2015 the gain was below the planned limit, and a loss once recent calling was matched. On seven later dates it was +0.039 per return, with a cautious range that just includes 0 ([T-1000](../failed/join-pulse.md)).

## What is open

- **What does a third whale say after two start together?** In [the third-coda test](third-coda.md), five of 19 close starts and five of 20 staggered starts had a listed return by the preselected tag wearer. None was the very next turn after the pair. Only one date had returns after both timings, and no three callers were securely identified. In the stronger [paired recording](../../experiments/third-coda/caller-results.md), two or three callers fit the timing.

- **Reaction, or the same moment?** On the tags of 2014–2016 answers alone do not fit. Two whales start within 0.15 s of each other 2.40 times as often as chance, simulated whales that only answer 1.06 times (0.81–1.33). The real ratio is above 1 on 13 of 14 dates, and without the largest date it is 2.76. The 0.15 s come from trained dolphins, nobody knows how fast a sperm whale can answer ([T-2357](../failed/answering-alone.md)). The [direct check of these 116 pairs](second-voice.md#the-116-pairs-in-the-timing-test) supersedes the 45% versus 22% comparison. Keeping every pair with clicks 1 to under 20 ms apart, it takes at least 56 removals to reach the old 1.33 on fixed clocks. How many series were actually split remains open. In May 2018 and in the remote recordings it is undecided, and at the birth of 2023 it failed its rule. What else links the whales is not known. (*Later:* [T-2507](push-from-outside.md) tried calling that people started, in dolphins. It could not decide either.) (*Later:* on the same tags the near starts are 4.8 times chance while the wearer goes down and 1.9 times at other stages, [T-2821](joint-starts-by-stage.md).)
- **Does it exist outside the tags?** Not shown, and not excluded:
  - four encounters off Hawaii, callers told apart by direction: 1.19 (0.63–2.25), where the same count on tags gives 3.58 (1.88–6.83). These callers did not call in shared spells, so perhaps they were not talking to each other ([T-1437](near-join.md));
  - a fifth encounter there, whales of the same group, nearly all pairs from one group: 1.08 (0.86–1.34). Over the window in which the tags give 1.42 (1.24–1.64) it is 1.02 (0.73–1.43). Picked afterwards, callers at least 4° apart give 1.46 (1.14–1.86) ([T-1475](../failed/hawaii-within-group-join.md));
  - a table of codas from the Gulf of Mexico was not good enough to ask ([T-1765](gulf-codas.md));
  - the remote recordings off Dominica allow anything from 0.69 to 1.76 ([T-1068](remote-join.md)). Telling whales apart by pulse interval may hide part of the link: in the same bouts on the tags it goes from 2.02 to 1.43, by its frozen rule undetermined ([T-1081](listener-rule.md)). And people who mark remote recordings may miss codas that overlap.
- **Does one wearer switch as activity changes?** In [T-3022](within-wearer.md), the four-second return contrast on seven named wearers was +11.62 points with no earlier A onset and +11.34 with one or more. Two of 150 alternating triples permitted a comparison. An earlier overlap itself can supply the next activity label. Check independent activity and coverage before counting switches.
- **Which of two neighbouring waits?** In [T-2919](neighbouring-waits.md)
  (@weals-theater, [#2919](https://github.com/DenisSergeevitch/whales2human/pull/2919))
  the earlier onset helped pick the wait ending first at equal elapsed
  time, below the planned gain in May. When both clocks were taken to the
  actual next start, more cues occurred at long ends in 2014–16 and at
  short ends in May. Keep unequal waits when checking this contrast.

- **Do others join the wearer?** In 2014–2016, without the codas that look like the wearer's own, 1.38 (0.82–2.30) is left ([T-548](join-cycle.md)). But many of those codas may be real other whales: in two stereo hours 24 of 28 came from another direction ([T-2524](second-voice.md)). On the 2018 tags it was undecided ([T-493](may-join.md)). Whether joining weakens when others are already calling is not shown ([T-1952](joining-when-busy.md)).

**Do the rhythms fit after the start?** In a later [descent test](../failed/descent-coordination.md), only 4 of 42 pairs put their clicks in the best tenth for filling gaps. [Keeping the activity in each second](../../experiments/descent-coordination/timing.md#close-starts) gave 86.18 expected close starts against 116 observed overall. A [stereo check](../../experiments/descent-coordination/sound.md#checking-all-close-and-staggered-cases) missed many known mixtures. Two sources still need independent verification.

## Next test

**Record the times we could actually issue forecasts.** In a separate
[fixed-clock audit](../failed/marked-grid.md#one-second-without-voice-labels)
(@weals-theater, [#2884](https://github.com/DenisSergeevitch/whales2human/pull/2884)), requiring a second without a wearer start
already identified the role of every newer opening. Dropping that
condition reversed the fitted sign for an opening of unknown source.
Keep forecasts issued before the role is known and compare with a
detector of the wearer's own starts alone. This leaves the conditional
rates above unchanged.

**Two tagged whales that call together, on one clock, or an encounter recorded by tags and by a hydrophone array at once.** Then the order of the two starts can be measured at both whales, if each caller is checked independently ([hear who](cross-view-callers.md)). [T-1437](near-join.md#what-to-do-next) names array recordings beside Dominican families that might do. Most of them can only be had on request. We will not cut S19A or S04 again for this question.

**A smaller one, without new whales:** listen blind to the pairs within 0.15 s of 2014–2016, beside pairs 0.15 to 0.5 s apart. Are there two whales in both? If not, the fastest starts are a matter of labels ([T-2357](../failed/answering-alone.md#next-test)).

**Check the individual clicks.** In [T-2895](../failed/blind-gap-tracks.md)
even assigning alternating clicks to the two rows put the median
delays more than 4 µs apart in ten of 13 pairs on one day. In none
did every delay on one side clear every delay on the other by that
much. Look for a partial echo before grouping clicks and retain
unresolved assignments.

**Check the shared clicks.** In [T-2992](may-long-gaps.md) the difference in excess over rotation falls from +14.73 to +9.50 points, below the +10 criterion, after screening shared clicks. An ongoing call is common under rotation too. Re-mark overlapping and separated calls blind under the same rules in both collections.

## The 21 pages

Pages that test whether, when or why two whales start within a second of each other. Left out: pages on what a joined coda looks like (T-552, T-1164), on checking labels (T-762) and on single close pairs.

| Page | Asked | Answer |
| --- | --- | --- |
| [T-548](join-cycle.md) | Do others join the wearer? | Perhaps, weak once look-alike codas are left out. Later: [range](one-whale-ranges.md), [chance model](join-cycle-opportunity-cap.md) |
| [T-737](wearer-join.md) | Does the wearer join others? | Yes, 2.54. Later: [range](wearer-join-interval.md), [double marks](double-marks.md), [what was known in time](../failed/join-pulse-clock.md) |
| [T-737 holdout](may-wearer-join.md) | The same in 2018? | Yes, 2.10 |
| [T-493](may-join.md) | Do others join the wearer in 2018? | Undecided |
| [T-1068](remote-join.md) | In remote recordings? | Not seen, undecided |
| [T-1437](near-join.md) | Off Hawaii, four encounters? | Not seen, undecided |
| [T-1475](../failed/hawaii-within-group-join.md) | Off Hawaii, inside a group? | Not seen, undecided |
| [T-1081](listener-rule.md) | Does guessing the caller hide it? | Perhaps in part, undetermined |
| [T-1090](../failed/distant-groups.md) | Between groups kilometres apart? | Not seen on one day |
| [T-865](lead-placebo.md) | Heard, or not yet heard? | Heard is ahead in 2014–2016, but both go with a start. Later: [range](lead-placebo-interval.md) |
| [T-740](onset-direction.md) | Does an earlier or a later coda tell more? | Depends on the moments compared |
| [T-1336](off-beat-join.md) | The sound, or the caller's beat? | Not the beat; who follows whom stays open |
| [T-902](../failed/arrival-order.md) | More starts after a heard coda than before an unheard one? | No, and both are above chance |
| [T-1099](../failed/last-round.md) | Set by the last round? | No |
| [T-2357](../failed/answering-alone.md) | Are they only answering? | Not in 2014–2016, judging by simulations. Elsewhere undecided or failed |
| [T-2821](joint-starts-by-stage.md) | At which stage of the dive are the fastest starts? | Most of all on the way down, on seven spent dates |
| [T-1085](../failed/coda-end.md) | Tied to the end of the other coda? | Not seen |
| [T-1002](../failed/sync-buildup.md) | Does it build up? | No |
| [T-1297](../failed/join-opening-match.md) | Only after a matching opening? | Not shown |
| [T-435](../failed/overlap-tempo.md) | Does the joiner slow down? | Not by 5% in the codas as annotated |
| [T-1000](../failed/join-pulse.md) | Does it forecast others' returns? | Not by the plan. Later dates are positive but unsure |
| [T-416](chorus-join.md) | Does an overlap of two others draw the wearer in? | Too rare to test |

## What changed

**24 December 2026, [#2737](https://github.com/DenisSergeevitch/whales2human/pull/2737).** The page of 22 December gave 1.92 (1.03–3.60) for others joining the wearer. An [audit by @vikzh](one-whale-ranges.md) widened that range, and it now includes "no link". The page also said that the fastest starts stand out mainly on one date. [T-2357](../failed/answering-alone.md) by @NikitaZhidkov finds more of them than by chance on 13 of 14. Both looks off Hawaii were missing. Notes that others had added since stay as they wrote them.
