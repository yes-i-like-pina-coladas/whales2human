# A weak sound behind a loud click

[Main result](../../theories/failed/descent-coordination.md) · [Data and replay](README.md) · [Timing](timing.md) · [External checks](listener.md)

**A likely timing problem is worth independent annotation.** On S19A lines 137/136 the later part of a loud click predicts the signal at the listed third quiet mark. An entire multi-pulse transient just afterwards resembles both earlier quiet clicks. It is a candidate for where one click may have been marked. It does not establish a second animal, and substituting the candidate does not rescue the joint rhythm prediction.

## Find the example

Use the verified [DSWP stereo release](https://huggingface.co/datasets/orrp/DSWP/tree/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be) by Paradise et al., CC BY 4.0, [source S07](https://github.com/DenisSergeevitch/whales2human/blob/b0a7707034a45e5b70009126d512564daf532780/SOURCES.md#s07-wham-clips). All times here are on one recorder. Following [#748](https://github.com/DenisSergeevitch/whales2human/pull/748) and [#914](https://github.com/DenisSergeevitch/whales2human/pull/914), check the 219 stereo 120 kHz files 1204–1422 against tag 061b on 2 March 2015. The ordered join skips 1390 and covers S19A lines 2–219. These short excerpts cannot reveal silence between clips.

The two crops `1337.wav` and `1349.wav` share 151,829 identical stereo frames. They are the same observation. In `1349.wav` the weak row starts at 0.5 s. Look near **0.79415 s** for the listed time and **0.798617 s** for the candidate, sample 95,834 counting the first sample as zero. In `1337.wav` subtract 28.9 ms. [Raw sample audit](results/channels.txt)

1. **The listed time.** The third mark on 136 lies 9.3748 ms after the fourth mark of 137. A sperm whale click can contain several pulses. Around three internal spacings after the loud mark, another pulse is plausible. Fit the shift and amplitude of the other loud clicks from only −0.4 to +0.8 ms around the fourth peak, average the predictions, and test a separate 1 ms interval at the quiet label. Of its summed squared amplitude, **95.844%** is predicted. The earlier three clicks alone predict 94.381%. Using only the earlier coda 135 gives 75.816%. A separate raw PCM reader with cubic interpolation, aligning on one channel only, predicts 94.4% on the other with the earlier three donors. The 95.8% number is energy accounted for in one window. It is not a probability that the entry is wrong.
2. **Can a quieter click hide there?** At the original template levels a waveform residual test recovers 300/300 insertions into loud backgrounds while also triggering 17/300 times with no addition. At −36 dBFS only 45/300 are recovered. Calibration varies by stage. Similarity to the loud click does not exclude a hidden sound. [Prediction errors and injection results](results/residual.txt)
3. **Search history.** A scan after unmasking the old mark first suggested 304.933 ms after the quiet row began. That test and a joint short-template maximum near 301.82 ms failed. The individual spatial template peaks were earlier. We saw these times before designing the long comparison. A 14 ms template from each of the first two weak clicks, tested over 2–35 ms after the loud peak, selects **298.525 and 298.617 ms**. Subtracting the loud prediction explains just 1.64% of the energy at the latter. The search uses the residual of one channel given a 17-tap prediction from the other, trained on the four other loud clicks. Repeating on each channel separately gives 298.525 and 298.625 ms in this implementation. A separate [cross-channel check](results/cross_sensor.txt) sometimes lands one pulse later. [Initial search](results/hidden.txt) · [Short probes](results/replacement.txt) · [Long probes](results/chain.txt)
4. **Internal structure.** After subtracting the loud waveform, five consecutive peaks fall near 298.617, 301.775, 304.933, 308.083 and 311.250 ms. Their gaps run from 3.150 to 3.167 ms. The two early quiet clicks have published pulse spacings around 3.18 ms. Interchannel lag estimators give roughly −10 to −17 µs at the new peaks and near zero at the listed time. Using only one channel to select the peaks gives similar positions on the other. The loud subtraction matters. On the original signal the strongest post-peak sequence is a loud tail. Among 150 isolated loud windows, 84 meet the spacing check alone and zero meet spacing and direction together. The example motivated both tests. Do not convert zero hits here into a discovery probability.
5. **How hard is an echo to exclude?** For the residual, maximum absolute correlation with an earlier quiet click is 0.946 and 0.942 on the two channels. For the parent loud click it is 0.503 and 0.479. Allowing inversion and up to 4% dilation improves the parent to 0.877 and 0.870, near 2.2% stretch. This stretches a waveform mathematically. No physical path of that kind has been measured. Real reflections and changes of direction can distort the waveform in other ways. [Rival fits](results/chain_rivals.txt)

### Fit only the early pulses

We had already seen the whole example. The [prediction plan](prediction-plan.md) fixed a comparison in which the late samples do not enter the fit. Use −0.4 to +4.8 ms to choose the delay, stretch and signed gain of each template, then predict +5.0 to +13.6 ms. Average the two channels' values of one minus residual energy divided by observed energy. Each row has the same flexibility. The second version also learns a short filter on that prefix.

| Template at the candidate time | Scalar | With 17-tap filter |
| --- | ---: | ---: |
| Predicted parent, delayed and stretched | 0.234 | 0.164 |
| Earlier quiet click 1 | 0.496 | 0.531 |
| Earlier quiet click 2 | 0.680 | 0.646 |

Both weak references outperform the echo on this example and fail at the old label. But with a time provided, simply beating zero and the competing prediction also happens in **117/300** unmodified trials. [Full predictions](results/prediction.txt)

### Search without supplying the time

The [last diagnostic](search-plan.md) requires the spatial estimate, left channel and right channel to each clear separate control thresholds, locate within 0.35 ms of each other and then pass the prediction test at the spatially selected time. Each earlier reference separately finds the candidate, including with the recording excluded from the threshold estimates. This is a retrospective search with a selected pair of probes. It is not a blind human replication.

| What was added to 150 loud windows, two probe directions each | Three searches agree | Also beats the echo on later samples |
| --- | ---: | ---: |
| Nothing | 2/300 | 0/300 |
| Stretched inverted copy with altered channel delay | 56/300 | 0/300 |
| Same with a delayed component to change its spectrum | 66/300 | 3/300 |
| One earlier quiet click, sought using the other | 130/300 | 112/300 |

Any positive anywhere counts against a negative control. For known additions every detector must localize within 0.35 ms. This explains the different denominator convention from [the earlier location check](results/self_plants.txt), where 49/300 stretched copies fooled all three at the injected time. The new procedure misses **188/300** genuine insertions, finding 43/130 in descent windows and 24/70 in that same recording. Other neighboring template pairs give 116/300 and 103/300. The paired trials share 30 background calls on one day and a few donors. No field false-positive probability or whale identity follows. [Results by recording and phase](results/search.txt) · [Other donors](results/chain_plants.txt)

With the candidate substituted, the ordinary ±2 ms peak picker can still select a nearby loud pulse. A narrower search changes the local partition. The preplanned cross-call test remains unsuccessful. At the candidate time 112 of 160 allowed placements beat the real midpoint score, against 130 at the old time. Neither wins. [Score under each placement](results/change_case.txt)

## The other five-plus-three example

For 143/142 two local shape and lag estimates agree on the division. The two lag medians for the quieter group are about −7.29 and −5.21 µs, versus +1.56 and +2.08 µs for the loud group. A later [long-profile model](results/profiles.txt) assigns all eight marks correctly using only earlier reference calls and again with a tighter peak search. The original, shorter continuation model assigns every mark to one class. The later model gets 31/39 clear mixtures right, 30/39 with the local safeguards, and zero of four in the relevant recording under its original radius. This is a promising two-path candidate and a poor basis for counting animals. For 72/71, a five-plus-four pair, both original tests agree but 151 of 191 placements beat the midpoint score.

## Checking all close and staggered cases

The [original acoustic plan](audio-plan.md) and [later local plan](local-plan.md) distinguish grouping supplied click times from detecting events. The first grouping method uses waveform shape and interchannel delays on an unlabeled union of times. It must beat a single drifting path, separate median delays by over 4 µs by two estimators and leave at least three marks per group. The second infers group continuity from level-normalized single-channel comparisons to isolated calls within 30 seconds in the same recording. Require both to recover the full division and reject if a plausible drifting delayed copy remains. Cross-call references use catalog roles. The two methods share sound and neither identifies animals. The level comparison is useful but potentially circular.

| Check | Starts <150 ms | Starts 150–500 ms |
| --- | ---: | ---: |
| Distinct pair opportunities on the one stereo day | 17 | 23 |
| Exact local division under the first safeguards | 10 | 10 |
| Exact cross-call prediction where available | 5/14 | 6/15 |
| Level alone where available | 10/14 | 14/15 |
| Both original tests and copy screen, all pairs | 4/17 | 2/23 |
| Same requirement during descent | 1/3 | 1/6 |
| Revised local check only | 8/17 | 5/23 |
| Locate events and get entire division right | 3/17 | 1/23 |

This partly addresses the [#2357 challenge](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/failed/answering-alone.md#next-test) using automated checks. The nearest region already had diagnostics. None of the 80 rows serve as reference calls. Limiting to recording and stage combinations with both kinds of pairs leaves 4/13 and 2/12 under the original safeguards. A miss can be caused by abstention, severe overlap or the wrong label. [Pair details](results/staggered.txt) · [Original](results/field.txt) · [Revised](results/local-field.txt)

### Calibration and censoring

* The [first planted tests](results/plants.txt) used 94 donor pairings from 50 calls in five recordings on one day. Thirty-nine pairings qualified as clear. The required 80% correct on clear mixtures and at most 5% false for each negative family were fixed before testing. The combined method got 94/248 at native levels and 95/248 after equalizing. The native Monte Carlo interval conditional on these donors was 31.8–44.3%. Zero of 600 in each negative family passed the combined rule, partly by construction. The local test on its own often accepts echoes.
* After those results and before scoring the candidate waveforms, a [different local check](results/local-plants.txt) got 347/426 clear native mixtures, 81.5% with simulation interval 77.4–85.0%, and 328/426 equalized, 77.0% with interval 72.7–80.9%. It got just 32/53 and 65/113 in the two relevant recordings. Donors were reused. The [continuous detector](results/detection.txt) recovers 43/158 clear native partitions compared with 88 when given the marks in that simulation. It accepts 228/400 incomplete copies. These failures preclude a prevalence estimate.
* In [simulations on 257 real schedules](results/ascertainment.txt), 12 trials per pair, the unvalidated detector kept both onsets for only 25/384 close descent mixtures versus 263/792 in other phases with stage-specific donors. After filtering, the old ratio is 0.94 and the one-second ratio 0.84. Equalizing levels gives 2.70 and 1.65. Pooling donor stages gives 4.15 and 2.26. This demonstrates that differential detectability **can** change the contrast substantially. It does not measure annotation errors in the real data.

## What else could be a late pulse?

Among 114 stage-labeled pairs, [timing alerts](results/pulses.txt) for other-role marks within 0.35 ms of the first five multiples of the wearer's median valid internal pulse interval occur in 15 pairs versus 7.31 expected. Six of seven on 133a account for most of the excess. There is no matching stereo there.

* Of four close stereo cases with a mark up to 16 ms after a wearer mark, fractions of predicted energy are 0.832 at 43 after 42, 0.010 at 92 after 93, 0.958 at 136 after 137 and 0.981 at 189 after 190. [Tail scan](results/tails.txt) · [Independent refits](results/residual.txt)
* Outside the 34 original stereo rows, two of three timing alerts and zero of four comparisons exceed 80% predicted energy. On 17 usable May 2018 files with 399 rows from S04, one of two alerts and zero of nine others exceed it. In `sw140a_Coda_2.xls` row 18's fifth mark sits 6.57 ms after row 17's fourth and reaches 95.94%. The 2018 files supply no verified dive phase. [Other cases and exclusions](results/other_audio.txt)
* A stricter search on 11 S07 and 11 S04 cases produced no other different-time localization by the full rule. A relaxed cutoff produced three alternatives without changing the placement conclusion. [Transfer](results/transfer.txt) · [Relaxed comparisons](results/relaxed.txt)
* Starting with [#2887](https://github.com/DenisSergeevitch/whales2human/pull/2887) and [#2895](https://github.com/DenisSergeevitch/whales2human/pull/2895), 46 short-gap alerts rise to 55 when supplemented by directional evidence. Mask the three high-fit marks and require three marks remaining on each side. That leaves 44 and 54. The short-gap-only worst ratio then falls from 1.036 to 0.993 and the combined one from 1.224 to 1.203. These are conditional worst cases, not affirmative identifications. [Protection check](results/protection.txt)

**Actionable follow-up.** Have independent annotators screen time-scrambled examples from this recording and new days alongside calibrated mixtures, without supplied partitions, stage or placement scores. Ask first whether a waveform event exists, then whether it continues a distinct path, and finally whether a second synchronized recorder assigns it to a different source. Preserve disagreement and abstentions. Until then retain both timing alternatives.
