# Where was the listener?

[Question and decision](../../theories/failed/descent-coordination.md) · [Receiver plan](listener-plan.md) · [Coverage output](results/listener.txt) · [Credits and versions](README.md) · [Search notes](archives.md)

**Zero events met the requirements for a behavioral test of a third whale.** Seeing close arrivals at a hydrophone or a third role in an annotation table is insufficient. We would need an independently chosen recipient C, two supported sources A and B, both direct arrivals at C, and continuous coverage of C before and after the cue. We did not fit a response to an unidentified listener or score missing coverage as silence.

## Three ways to find C

* Of the original 116 close starts, **27** have an earlier third role in the same recording within 30 seconds. Fifteen remain after excluding that label already calling through the later end plus one second. Four are descents and two of the fifteen have stereo crops. None supplies the required continuous sound evidence.
* Use the wearer as C instead. There are **22** consecutive near pairs from different nonwearer labels, 14 after the separation and duplicate checks, 12 with C available to respond and adequate depth coverage. Only one of these has a descending C. Zero have the necessary stereo sound. The wider comparison has 86 with depth and also no stereo coverage. The label definition and why these pairs do not enter the main 116 are in the [plan](listener-plan.md).
* On the [#2858](https://github.com/DenisSergeevitch/whales2human/pull/2858) clocks, **eight of the 42** descent events fall within three nominal tag deployments with prehistory and follow-up. Two are on 2 March 2015, six on 31 March. The nominal coverage holds at ±10 seconds of clock sensitivity. S19A has no 061a, 061c or 090c rows. S07 has just 061b stereo. The clock anchors have uncertainty on the order of seconds. They cannot establish order at 150 ms. [Sensor accounting](results/records.txt)

Role numbers can change across bouts. Sensors can register depth without continuous sound. Two channels from one tag and two cropped versions of the same exchange do not add animals. The C tests were therefore withheld, including the proposed next-coda-form contrast from [#2411](https://github.com/DenisSergeevitch/whales2human/issues/2411#issuecomment-8038424574).

## Could it fit at another position?

We can ask which relative travel times *would* make the two rhythms fit. Hold both recorded trains fixed. Assume direct, constant-speed paths. Let the relative arrival at C differ from the tag by a constant during each pair. The [continuous delay calculation](position.md) finds all values that would put the combined pattern in the best tenth. A separate 50 microsecond grid agreed at 226,221 eligible placements.

* Choose a different delay for each of the 42 pairs from ±13.79 ms, the outer limit at 10 m between callers and 1,450 m/s. A majority is possible, **23/42**, but exactly the same search on random placements allows **24.92** on average. A location chosen for a good fit is misleading.
* Require one common change in relative delay for each of the two short sequences with three tags deployed. No common change anywhere fits both 2 March pairs or more than two of the six 31 March pairs. The limits survive the alternative timing of the disputed click.
* Allow the relative delays to vary between pairs. If the tag is within 5 m of A, fitting both on 2 March requires at least 8.90 ms of variation and fitting four on 31 March requires more than 31.9 ms. We have no direct measurements of that variation at C. Changes to individual marks can also invalidate these bounds.

## The strongest two-tag examples

[Plan and geometric assumptions](paths-plan.md) · [Matches and bounds](results/paths.txt) · [Expanded search](results/enlarged.txt)

Comparing other views of the original pairs finds five cases with both calls matched and only two with reciprocal wearer assignments. Both occurred on **1 April 2015**. Each pair counts once. The two tags have descent labels and similar depths in the seconds leading up to each event. This supports a shared context. Assignment and path ambiguities remain.

| S19A lines at the two receivers | Depths in m | Relative starts in ms | Midpoint result |
| --- | ---: | ---: | --- |
| 2675/2676 and 2745/2746 | 123.6 / 123.3 | 27.8 / 27.2 | Misses at both |
| 2684/2685 and 2754/2755 | 156.7 / 154.2 | 64.7 / 60.4 | Misses at both |

The second case challenges one moving path. Reproducing the [#759](https://github.com/DenisSergeevitch/whales2human/pull/759) argument, even after dropping a mark per view and permitting a lag change of 12 ms/s, the pooled times need at least 2.027 ms of discrepancy in the model. The first case can fit much better. Neither tells us the caller's intention.

In a straight, constant-speed, static-source model, the difference between two travel distances to C is bounded by the source separation. If tags sit at the two emitters, the two local signed lags bracket the relative arrivals anywhere. If each tag is within r meters of its emitter, widen the interval on each side by 2r/c using c ≥ 1,450 m/s. Examine an extra 2 ms margin separately. For the first pair the midpoint rule cannot win even with r = 10 m and the extra margin. For the second, some winning offsets are already possible at 5 m. Both permit some at 20 m. This only tests relative arrival offsets with the selected trains fixed. It cannot locate a particular C.

## Other synchronized material

### Hawaiʻi, July and September 2017

An array gives a direct example of **why the listening position matters**. Starting from the [#2924](https://github.com/DenisSergeevitch/whales2human/pull/2924) screen, we reproduced 428 strict retained rows on the five development dates and one overlapping triple with a 1 ms separation rule. With other species' detection windows removed, 335 rows and three overlapping pairs remained. None of those pairs started within 150 ms. We checked four original six-channel 500 kHz FLAC minutes. The three complementary hydrophones were held out of the original timing selection. The recordings and candidate sets were already known.

On 19 July, a continuous search in the selected window using the complementary channels and withholding individual times recovers **5/5, 6/9 and 7/10** marks along three delay tracks for rows 429–431. The search also finds another cluster of three marks near the end. A separate catalog-time-aided 2 ms waveform comparison recovers 23/24 marks at 2–18 kHz. The results depend on waveform length and band. The triple overlaps a rough-toothed dolphin detection window and fails a stricter 2 ms track-separation screen. Three delay tracks do not establish three whales. Outside species co-detections, only 805/806 has support for both paths in the main waveform check. Its starts are 573 ms apart.

For 430/431, a 99 ms onset difference gives just **3 better placements out of 167** at the table position. Its longest silence is nevertheless 10.8% longer than the control average. Keeping those same marks and picking the arrival peaks separately at all six sensors changes the answer.

| Hydrophones | Strictly better placements out of 168 | Best tenth? |
| --- | --- | --- |
| 0, 1, 2 | 32, 31, 31 | No |
| 3, 4, 5 | 3, 3, 2 | Yes |

A roughly 7 ms difference in relative arrival is enough. Predicting arrivals from array geometry gives the same split. The continuous search misses an initial click, so this same pair no longer qualifies in that reconstruction. The example is a warning about observation geometry. There is no depth record for a candidate third listener.

[Plan](hawaii-plan.md) · [Roster](results/hawaii.txt) · [Original audio](results/hawaii_audio.txt) · [Withheld event times](results/hawaii_blind.txt) · [Receiver positions](results/hawaii_positions.txt) · [Band sensitivity](results/array_bands.txt) and [#2940](https://github.com/DenisSergeevitch/whales2human/pull/2940)

### Mauritius, 4 May 2023

In S130's optical and acoustic sparring records, two named tracks in scenes 3 and 8 give nine eligible two-second windows on one day. They are a different behavior from the descent codas. One of six and zero of three placements win, compared with expectations of 0.62 and 0.31. Apparent shortening of the longest gap by 10.7% and 11.7% versus cycling gaps shrinks to **0.16% and 1.68%** when the original rhythms stay intact.

On 247 linked marks our first short-window measurement reproduced both published delays within two samples only 16 times. Using longer windows, the original time convention and whitened correlation gives 197. A simple division into two clusters using delays did not exactly reproduce either named division in any of the nine windows, even on linked reference delays. This is a limit of our simplified reconstruction. We did not run the authors' full tracking procedure, review video, or treat the two tracks as three animals.

[Selection](array-plan.md) · [Window counts](results/mauritius.txt) · [Short-window comparison](results/array_audio.txt) · [Reconstruction check](results/array_check.txt)

### Dominica, 20 May 2018

For synchronized S04 excerpts `sw140a_Coda_15` and `sw140b_Coda_19`, we reproduced the [#749](https://github.com/DenisSergeevitch/whales2human/pull/749) baseline of 921 matched events and 29 trains. We tested the two fainter sequences discussed in [#2795](https://github.com/DenisSergeevitch/whales2human/pull/2795). They may include echolocation. Neither identities nor dive phase are established.

If two arrivals are differently filtered copies of each event, swapping adjacent events in one stream should disrupt a prediction based on convolution. The correct pairing won **18/23 and 14/25** adjacent comparisons. The second fell below the 70% goal. The earlier paths across tags matched in 48/48, later paths in 30/48. Five comparisons carry about 84% of the second series' mean margin. When choosing one of five nearby alternatives, performance was 13/45 and 13/50, close to the before-event controls. Shared energy is possible. The delayed-path explanation remains live and we cannot count a new speaker here.

[Plan](double-plan.md) · [Paired histories](results/double.txt) · [Separate link and waveform check](results/double_check.txt) · [Implementation review](double-review.md)

## What could the next listener study detect?

The [simulation](power.py) addresses a prospective design only. Choose C before A and B. Use independently identified and time-bounded direct arrivals. A close exposure has starts less than 150 ms apart and at least 100 ms of shared time at C. A staggered exposure has 150–500 ms between the end of one and arrival of the next. Match order, rhythms, durations, caller and listener histories, movement, dive phase, received levels, activity and noise. Include A alone and B alone as controls. Exclude ambiguous arrivals, a response already under way and incomplete windows.

At one second after the latest plausible end, predict C's next form in ten seconds. Score five clicks, another count or verified none with the probability of calling held equal across models. Compare log loss with C's own history and a time-displaced forecast. Require an advantage on independent groups against both, with no corresponding pre-cue advantage. The [full specifications](listener-plan.md) and [5,000-run results](results/power.txt) give the assumed heterogeneity and thresholds.

| Groups of ten matched pairs | Detection of a 20 percentage-point change among callers | False pass with centered null |
| ---: | ---: | ---: |
| 8 | 10.6% | 0.56% |
| 32 | 36.0% | 0.12% |
| 64 | 63.7% | 0% observed |
| 128 | 89.6% | 0% observed |

This assumes 50% call probability and 20% independent episode loss. At 128 groups it retains roughly 819 pairs. The simulated detection interval there is 88.8–90.5%. With 25% calling and 40% loss, detection falls to 39.0%. A common event changing both timing and C **only at the cue** also passes 89.7% of the time without a causal response. A pre-event control cannot remove that ambiguity. These are illustrative assumptions, neither a required sample size nor an animal result. The next investment is verified coverage and independent exposures.
