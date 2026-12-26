# When C starts before either other coda finishes

[Question](../../theories/current/third-coda.md) · [Earlier selection](fixed-plan.md) · [Overlap plan](three-way-plan.md) · [Pulse plan](bracket-plan.md) · [Rebuild](README.md) · [Credits and versions](sources.md)

**A timing limit on the combined-sound idea.** Three apparent close-start cases on 2 March 2015 have a next C coda beginning while both other codas are still in progress. Under the local travel assumptions below, C begins **after both openings and before either ending** in all three. The [bounds with shared marks](credit-results.md#both-openings-before-c-and-both-endings-after-c) leave at least 191 ms after the later opening arrives. On the tightest example there are only 5.85 ms to spare before the first ending. This leaves room for a reaction to the starts, a change during the coda or simply continuing a conversation. Caller assignments and the timing at C remain uncertain.

We looked for these after seeing the [pace examples](pace-results.md) and [two-caller construction on 31 March](caller-results.md). All the data have been used. Here C is the label for the wearer of sw15_061b. We call starting times “close” at less than 150 ms with at least 100 ms shared on the recorder. The available [stereo clips](receivers.md#stereo-and-mono-sound-in-dominica) cover an earlier part of that day.

## Before removing nearby windows

We hid wearer calls, chose eligible pairs of other labels, then restored the first C beginning within ten seconds of A. The three-way column requires **B strictly before C and C strictly before the first ending**. “Unknown” includes no listed answer. The other column includes a first C at or after at least one ending, after B.

| Pair timing on tag | Eligible | Unknown | C by B | Other | Three-way |
| --- | ---: | ---: | ---: | ---: | ---: |
| Close starts | 29 | 20 | 1 | 5 | 3 |
| Staggered | 39 | 20 | 6 | 13 | 0 |
| Later overlap | 49 | 34 | 3 | 9 | 3 |

All six [examples](results/triple_cases.tsv) are immediate next turns on one date. Five have an eligible recent C and all five repeat its type code. On lines 1166 and 1169 one return becomes the next example’s prior. These are **not independent trials**. Among the 23 close starts retained against staggered, two have three-way overlap. Of the 21 retained against later overlap, one does. [All denominators](results/triple_flow.tsv). Staggered pairs cannot qualify by definition. Never use these rates as evidence for an effect of the pair.

## How many incoming clicks could precede C?

For a click on each train take the tag arrival of C minus the arrival of the incoming click, in ms. Allow 5 ms marking uncertainty on each and 5 ms more for their difference. Assume direct sound, 1450 m/s or faster, C within 10 m of its tag at emission, the hearing point within 20 m of the tag at reception, and negligible motion over the local travel time. The incoming click could reach C up to 20 m of travel earlier or later. C emitted up to 10 m of travel before its own arrival at the tag. Hence the true lead of that incoming click over C’s emission lies within the recorded gap **minus 35.69 to plus 28.80 ms**, rounded outward. This concerns arrival time. Actual detection and reaction time are unknown.

| Lines A / B → C in S19A | Start gap | C after B | Common span | Before C’s first click, A · B | Before C’s second click, A · B | First C click by which both can have finished arriving |
| --- | ---: | ---: | ---: | --- | --- | ---: |
| 421 / 422 → 423 | 109.2 ms | 400.9 ms | 288.9 ms | 2–3/5 · 2/4 | 4/5 · 3/4 | 3 |
| 558 / 559 → 560 | 121.1 ms | 227.3 ms | 383.0 ms | 2/6 · 1/5 | 4–6/6 · 2/5 | 4 |
| 962 / 963 → 964 | 149.4 ms | 588.1 ms | 93.8 ms | 4/5 · 2/5 | 5/5 · 3/5 | 3 |

Each interval runs from a count guaranteed by these bounds to a count not excluded. On the original marks, **even the first gap of C is over too early** for both completed incoming trains to have determined it. Requiring 100 ms of lead for processing, in row 962 just one or two of B’s clicks precede C’s first by that much. Both incoming codas could be available by C’s third click but that is only assured by its fourth. [Each C click and four assumed lags](results/triple_prefix.tsv). There is no assumption here about when a whale chooses the rest of its coda.

**C’s first and second clicks need separate conclusions.** Across [all tested assignments of shared marks](credit-results.md#can-c-have-waited-for-the-complete-sounds), C still starts too early to have received both complete patterns. If A alone made the shared sound at 421–423, C’s first mark moves to the original second and its second to the original third. Both complete rhythms can then arrive before C’s revised second click. No such change occurred at 558 or 962.

Apply the same uncertainty to both incoming signals, allowing each 20 m of travel in either direction between tag and ear. The [start gaps allowed at C](results/triple_ear.tsv) are 66.6–151.8 ms, 78.5–163.7 ms and 106.8–192.0 ms, respectively, rounded. **None is guaranteed under 150 ms there.** Relative timing at the two emitters is still another question.

**One interval is particularly interesting.** On lines 558–560, B's second click can arrive only after C starts but well before C's second click. The [first-interval follow-up](first-interval.md) checks this order, the disputed gap match, and how accurately averaging the two opening intervals could predict C’s next click.

## Could a reflection change this?

[Yes for some conclusions](sound-paths.md#can-one-reflected-path-account-for-the-early-cases). If any mark could instead be a flat-surface reflection, C still starts after both openings and before B has finished arriving on the local model. The same is no longer assured for A’s ending in two cases. Without assuming C is local we can [still exclude B’s ending](sound-paths.md#why-an-unknown-location-need-not-prevent-exclusion) as a trigger in all three. We can no longer guarantee the openings arrived early enough.

## Must there be three emitters?

For a single emitter and receiver moving more slowly than sound in a uniform medium, direct arrivals preserve emission order. Between any two emissions the first wavefront has moved farther than the source can move. A receiver cannot encounter the second front first. Thus **if the three trains are correctly grouped, with one source each and no overlapping or interleaved trains by one source, a common span requires three distinct callers**. That does not validate the underlying grouping.

- **421** lies outside the disputed block. C’s first mark is just 0.0228 ms from A’s third mark. Remove from every train all marks within 2 ms of another row anywhere on the same tag. A and C each lose one click, delaying the apparent C start by 254.3 ms. Three trains still overlap for 34.6 ms. On the *original* marks the minimum deletion to separate any two spans is two, leaving at least three clicks each. It takes one further deletion on the cleaned sets.
- **558** has a gap below 15 ms, a shared mark and a different A form in S01. At exact times at least two deletions are necessary. Allow 5 ms movement per mark and one suffices. Disregarding train boundaries, even two unrestricted streams require a within-stream gap of at most 0.0225 ms. A duplicate mark is a serious concern.
- **962** has fifteen marks, all clear of other rows within 10 ms. S01 agrees on all three. But this is the disputed `sw061b00` block. The near decision is only 0.6 ms inside the cutoff and can flip with 0.5 ms uncertainty per onset. Dropping A’s last mark is enough to fit two separated spans. With all marks, starts and counts retained, ensuring positive gaps of at least 15 ms requires at least two marks changing rows to let A finish before C. No such solution keeps each mark within 100 ms of the original position of that click number in its new train. Removing row boundaries entirely, two alternating streams can fit all marks with minimum spacing 133.85 ms. Of 850 reference trains from other date groups passing a 15 ms screen, 350 have a shorter minimum gap. This relaxation abandons coda structure.

After removing all cross-row marks within 10 ms and allowing ±5 ms per retained mark, the smallest possible common spans are **24.6, 256.3 and 83.8 ms**, respectively. These checks do not protect against additions, wrong onset, multipath, distorted intervals or incorrect splitting. No example passes the earlier [joint quality screen](checks-plan.md). The three later-overlap cases start at lines 582, 1166 and 1169.

[Cleaning and support](results/triple_support.tsv) · [Timing and minimum deletions](results/triple_margins.tsv) · [Reassignments](results/triple_swaps.tsv) · [No row boundaries](results/triple_spacing.tsv). The [separate verifier](verify_three.py) enumerates retained subsets and reassignments and solves the unrestricted spacing problem by graph coloring.

## Can one of the starters be C after all?

We [hid the two labels](bracket-plan.md) of adjacent overlapping calls. For each, compare the spacing of pulses **within clicks** with the last labeled wearer call before A and first after B. These are distinct from the gaps **between clicks** that define the rhythm. Require at least three readings per coda and both flanking medians within 0.10 ms of one another. A candidate is compatible if its median lies within 0.10 ms of **both**. The rule must reject both candidates when neither is the wearer. This checks consistency with the labels, which are fallible and may use related information.

| Label hidden | Overlaps | Measurable with anchors within 10 s | Unique choice agrees | Unique choice disagrees | Ambiguous | Rejects both |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One is wearer | 418 | 289 | 173 | 0 | 113 | 3 |
| Neither | 115 | 20 | 0 | 12 | 0 | 8 |
| One is wearer, close starts only | 111 | 75 | 52 | 0 | 23 | 0 |
| Neither, close starts only | 27 | 5 | 0 | 5 | 0 | 0 |

Forcing a choice when one is known to be the wearer gives 98.0% agreement averaged by date over all overlaps. Yet **all five** measurable close starts labeled neither look like one starter is C. Extending to 20 seconds gives six of six. With the ten-second rule the other date groups outside the pace examples provide no measurable neither cases. Stricter exclusions leave two measurable close neither cases and both give a unique match. The [predefined support and accuracy requirements](bracket-plan.md) fail.

All five [pace examples](pace-results.md#the-five-repeats) appear with a 20-second limit, each with a single compatible starter. On line 2182 the largest discrepancy for A from its flanking calls is 0.025 ms versus 0.208 ms for B. This agrees with a possible two-caller reading. Yet on lines 421 and 962 it picks A and B respectively, even though the three marked trains **overlap in time**. No reassignment is justified.

**A separate sound check.** Among 47 measurable overlapping pairs in earlier S07 clips from 2 March, 23 have similar median pulse spacing. Of those, 19 have median delays between the two microphones differing by more than 4 microseconds, including five of five close starts. An alternative frequency band gives 18 of 23. Removing marks within 10 ms of another row leaves four of four for close starts in either band. This extends [#2524](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/second-voice.md) with different inclusion rules on the same day. Direction can change with motion, echoes and contamination. The result cautions against merging sources on pulse spacing alone.

[Flow](results/bracket_flow.tsv) · [All presence and rejection rates](results/bracket_counts.tsv) · [Masked assignments](results/bracket_pairs.tsv) · [Stereo results](results/bracket_stereo.tsv) · [Individual direction checks](results/bracket_stereo_pairs.tsv)

**Next check on this date.** If continuous stereo becomes available, verify the first C click against A in the exchange 421–423, around 14,542 s from the start of tag 061b. For 962–964 around 17,433 s check whether the last mark of A belongs there and how precisely the two starts can be placed. Seek direct onsets and distinct arrival directions before reading C’s form. These are already examined cases. Only independent comparisons with similar histories and verified listeners could test whether the opening changes C’s choice.

## How much remains across the whole study?

After the six cases we [extended the timing test](delivery-plan.md) to **every wearer opportunity** on both clocks. The model stays the same. A close start now allows either arrival order at C, even exact simultaneity. Require every permitted ordering to give a gap strictly below 150 ms and shared span at least 100 ms. For staggered require the silence from A’s end to B’s start to stay between 150 and 500 ms. This keeps only examples that remain in their original class under the bounds. We never move a case into a new group or select a replacement.

| Ten seconds from A, selected for the staggered comparison | Close | Staggered |
| --- | ---: | ---: |
| Opportunities | 23 | 28 |
| First C listed | 8 | 12 |
| Both starts guaranteed to precede C’s first emission | 7 | 7 |
| Also timing class stable at C | 4 | 5 |
| Of those, immediate next turns | 0 | 2 |
| Of the 4 and 5, also pass earlier annotation screen | 3 | 0 |

All guarantees are conditional on correct groupings, local attachment and the stated propagation and error bounds. For the other six listed starts, at least one of the proposed incoming onsets would arrive **too late**. The first C in the close case, line 419, precedes the second arrival by at least 37 ms under these assumptions. That C could affect B. It is also the *previous* C in the example on line 421. Removing reuse changes which event is studied.

Require both **complete codas** to arrive first and the seven and seven become five and four, with one additional staggered case uncertain. Require a stable timing class as well and four remain in each. Of the original three immediate close returns, one would remain in the close class at a 10 m hearing radius and none at 20 m. At no tested radius with the marking allowance does the staggered control retain any post-start answer passing the annotation screen. Using the literal marks instead gives one such control. The three early overlaps on lines 421, 558 and 962 would keep their class for hearing radii strictly below 18.705 m, 10.0775 m and no nonnegative radius, respectively, under these worst-case bounds. A failure to guarantee timing is **uncertainty**, never evidence of a wrong class.

On the original **wait clock** five close and four staggered answers retain their class at 20 m. All are late enough for the complete rhythms. Four versus one pass the annotation screen. Only lines 388 and 376 contribute on a shared date. The [different numbers of incoming clicks](returns.md#why-the-same-day-answer-differs) remain a confound. No extra causal contrast is recovered by waiting.

[Every window](results/delivery_windows.tsv) · [Counts by cue and radius](results/delivery_counts.tsv) · [Shared dates](results/delivery_dates.tsv) · [Independent arrival enumeration](verify_delivery.py). In `delivery_counts`, `guaranteed`, `uncertain` and `ruled_out` partition the listed answers by chronology. `retained` additionally requires the original timing class throughout the uncertainty interval. `robust` requires the earlier [annotation screen](checks-plan.md) over those retained. `A_first` counts stable pairs that must retain their order. `class_margin_m` in the window table is the limiting radius for stability in metres under the specified error allowance. A negative value means that even at the tag the class is not secured. R = `marks` means no error or propagation allowance. R = 0 still includes local travel from C and marking allowances.
