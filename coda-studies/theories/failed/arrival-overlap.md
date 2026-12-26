# Does one whale complete a rhythm with another?

**The strong gap-filling prediction failed.** In 441 overlapping pairs from 15 recording dates, only 56 (12.7%) were among the best tenth of nearby ways to place one call between the other's clicks. In 42 pairs with stereo evidence of two directions, only three met that standard. **Whether whales use the joint sound remains open.** They could attend to it without filling gaps or repeating what they hear.

T02 · 22 December 2026 · exploratory work for @yes-i-like-pina-coladas, analysis and checks by Codex. [Plan](../../experiments/arrival-overlap/plan.md) · [Reproduction and credits](../../experiments/arrival-overlap/README.md) · [Parent question](https://github.com/DenisSergeevitch/whales2human/blob/a74082777d5734dc411501388db429e3ce406e49/theories/current/shared-rhythm.md). All animal records were previously studied. The unassigned local draft has no PR number.

A coda is a series of clicks. Here B means the whale credited with wearing the recorder, and A can be any other annotated voice. A mark records a sound at a device. Caller identity, tag attachment, perception and complete coverage are uncertain. We used the [S19A annotations and S06 movement](../../experiments/arrival-overlap/README.md#required-files) with [S04 May audio and annotations plus S07 stereo checks](../../experiments/arrival-overlap/README.md#required-files). The forecast concerns a particular wearer role. It cannot verify a particular sender or intended recipient.

## Did the listener have time to hear the pattern?

For a pair of tagged animals, find a call attributed to each wearer and marked on both recorders. Work with the two intervals between the calls, one on each recorder. Clock offsets cancel. If the direct paths are reciprocal and stable and both calls are correctly assigned, the average interval estimates the time between emissions. Half the difference estimates one-way travel time. This extends [#1182](https://github.com/DenisSergeevitch/whales2human/pull/1182) with the specific screening and May check in the plan. It does not reproduce that PR's cohort.

Only 14 pairs were within 1.5 s on both tags. Thirteen came from 1 April 2015, one from 20 May 2018. Candidate travel times ranged from −0.20 to 2.55 ms. A negative value signals measurement or assumption error. Neither independent path verification nor the planned minimum of four dates with 20 pairs and 50 ms of within-date variation was met. There is no reliable test here of whether B tracks arrival instead of emission. Matching at either ±30 s decoy offset yielded zero links for the six accepted recording pairs. That checks correspondence, not who produced a sound.

On the receiving tag on 1 April, two pairs gave a more limited answer.

| S19A lines, tag 091b | B started after A's first mark | B started before A's second mark |
| --- | ---: | ---: |
| 2745 → 2746 | 27.2 ms | 72.89 ms |
| 2754 → 2755 | 60.4 ms | 34.61 ms |

Both survive a combined 10 ms uncertainty allowance. With those assignments and direct paths, B could not have used the completed first gap to initiate either of these starts. An earlier unmarked cue, a first click, a common trigger or anticipation is possible. No minimum reaction time was assumed. The other 12 pairs do not rule out waiting for click two. See [#759](https://github.com/DenisSergeevitch/whales2human/pull/759) on competing paths for 2754/2755. A constant clock offset cancels within each recorder. The [clock dispute](https://github.com/DenisSergeevitch/whales2human/blob/a74082777d5734dc411501388db429e3ce406e49/theories/current/coda-clock.md) still matters when linking acoustics to motion.

## Did the opening predict a start?

We trained on seven dates, tested on six later dates and transferred the same timing model to two May 2018 dates. The target was a marked start by the tag wearer B in the next 200 ms, on a fixed clock 1–8 seconds after its most recent start. The model knew B's cycle and previous period, recent call activity and ordinary clicks by both sides. The added flag was another voice's marked opening 200–800 ms before the decision. The baseline and augmented models were fitted to the same opportunities. A positive gain means lower binary log loss, in nats per 1,000 decisions. Reported gains weight dates equally.

| Panel | Clocks | Marked starts | Flags | Starts with flag | Gain | With B movement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Training | 15,893 | 634 | 1,118 | 99 | In sample | In sample |
| Later S19A | 3,397 | 120 | 157 | 21 | +0.796 | +0.802 |
| May 20 | 2,435 | 100 | 206 | 28 | +1.067 | Unavailable |
| May 23 | 2,125 | 69 | 91 | 9 | −0.346 | Unavailable |

On later dates the opening won on 6/6 without movement, 5/6 with movement. The date bootstrap range without movement was +0.344 to +1.535. Leaving each date out gave +0.437 to +0.914. The May mean was +0.360. Both panels missed the +1 target. May 23 failed on all 20 grid origins, moved in 10 ms steps. Those origins reuse the same data. As a stand-alone alarm the flag missed 99 and 132 starts on later and May dates respectively. The flag was present without a marked start 136 and 260 times.

| Extra information, separate comparisons | Later dates | May 2018 |
| --- | ---: | ---: |
| Opening 1 s older | +0.419 | +0.197 |
| Future opening, retrospective diagnostic | −0.387 | +0.262 |
| Require click three by the decision | +0.019 | +0.037 |
| Other-role click after a pause of at least 0.6 s | +1.082 | +0.517 |

**The data rarely separate a coda opening from a resumption of clicking.** With roles retained but boundaries erased, the pause rule chose exactly the same 157 windows on the six later dates. In May it missed 12 of 297 flags, all without a target, adding none. When the pause rule was already in the model, adding the opening gained −0.026 and −0.034 averaged over the 20 grid origins. This agrees with [#879](https://github.com/DenisSergeevitch/whales2human/pull/879). Both signals come from clicks selected by annotators. A pause in these records may contain unmarked sounds. This cannot tell us whether an animal recognizes an opening. The training sample had 142 disagreements, so the two fitted models can give different forecasts even when their test flags coincide.

## Do overlapping calls interlock?

For each eligible B coda take the nearest overlapping A coda. Require three clicks per train, 100 ms shared time and no two cross-train clicks within 2 ms. Of 1,158 B codas, 625 had no eligible overlap, 92 had only collisions and 441 were scored. One A coda was paired twice in May. Each comparison required at least 25 permitted positions. A click at the midpoint of a gap in the other train scores 1, and its score falls linearly toward 0 at either edge. Average the scores in both directions. Compare to moving A intact in 1 ms steps inside the same signed 100 ms start-lag bin. Every placement has to pass the same overlap and separation filters. This keeps both individual rhythms and approximate start lag intact. It tests *fine relative timing*, not whether overlap itself is common.

| Recordings | Pairs | Real minus displaced score, equal dates | Pair-weighted | Best tenth | Best tenth allowing ±2 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Training | 325 | +0.0146 | +0.0106 | 40 | 53 |
| Later | 49 | +0.0657 | +0.0268 | 9 | 9 |
| May | 67 | +0.0049 | −0.0069 | 7 | 7 |
| Stereo subset of training | 42 | +0.0018 | +0.0018 | 3 | 5 |

Only the later panel exceeded the planned +0.05. Its six dates all leaned positive, with an exploratory one-sided sign-flip tail of 1/64 assuming exchangeable signs. Two dates with only two pairs each contributed the largest gains. The date bootstrap ranges were −0.005 to +0.036 in training and +0.020 to +0.114 later. The May dates disagreed (−0.015 and +0.025). With a 10 ms cross-click exclusion the means were −0.001, +0.037 and −0.007. With a narrower 50 ms lag bin they were +0.010, +0.072 and −0.003. Including shared clicks gave −0.0003, +0.034 and +0.008. Results depend on which close clicks are observable and credited.

The **best-tenth** check was added after the main results. Count ties favourably. Only 69/441 (15.6%) pass even if the scorer grants the best permitted position within ±2 ms. This rejects the descriptive prediction that *most* recorded pairs nearly maximize midpoint placement. It gives no bound on a different encoding. The predeclared +0.05 test itself was insensitive to partial coordination. When simulations forced optimal placement on 25% of these pairs and placed the rest uniformly among permitted shifts, only 16.9%, 46.3% and 15.9% of 5,000 draws crossed +0.05 in the respective panels. These are illustrative mechanisms with independent simulated choices.

The stereo check reuses [#914](https://github.com/DenisSergeevitch/whales2human/pull/914) on one date. Of 49 pairs, 42 showed a channel-delay contrast above 4 microseconds, three similar delays, three ambiguous results and one missing measurement. Different directions can also arise from reflection or motion. In May, 319/348 nonwearer and 388/392 wearer click marks had a larger waveform transient than both flanks 25 ms away. These are marks on unique calls in scored pairs. Transients cannot verify the path or speaker.

## Does B adjust the very next click?

The [within-call study](../../experiments/arrival-overlap/within.md) was added after the other analyses. It extends [#91](https://github.com/DenisSergeevitch/whales2human/pull/91) by allowing either a delay or an advance. At B's second, third or fourth click, use the first opportunity where at least two A clicks have arrived and the latest is recent enough to estimate phase. Phase is elapsed time since the last A mark divided by A's last interval. Only prefix marks enter the predictors. Future A marks do not determine eligibility. The roles and quality screens remain retrospective.

This yielded 425 decisions and 423 next marks (312 training, 54 later, 57 May). Two decisions lacked a next mark. These are a separate sample from the 441 completed overlaps. Conditioning on continuation cannot test a decision to stop. A ridge regression with precise timing features improved over the coarse timing baseline by +0.73% later and −0.37% in May. It missed a synthetic adjustment of 0.10 log units times the sine of the phase and lost to simply repeating B's previous corresponding interval.

We then fitted a small correction to that repeated interval. It uses sine and cosine of phase plus a constant, estimated by minimizing absolute log error. Its largest phase-dependent change was about 0.48% of an interval, less than a millisecond for a 150 ms gap. We make no submillisecond measurement claim. The following gains are reductions in date-averaged absolute log error.

| Comparison | Later | May |
| --- | ---: | ---: |
| Against repeating the interval in B's prior coda | +4.68% | +4.14% |
| Against also allowing B's median timing change | +1.85% | +1.17% |
| Against the fitted constant alone | +1.40% | +0.72% |
| Against B's median change with the synthetic adjustment added | +29.89% | +23.79% |

The real values missed the planned 5% gain over both repeat and median. Excluding A clicks aged 10 ms or less gave +2.97% and +1.90% over the median. The synthetic result only checks sensitivity to a change exactly in the fitted family.

**Was the precise pairing important?** Shuffle the fitted corrections between calls on the same day at the same B click number. The fraction scoring as well as the true pairing was 0.052 later and 0.072 in May (9,999 replacements, plus-one adjustment). With cyclic rotations it was 0.081 and 0.057. Within May the rotation order follows the loaded clips, then time within each clip. Matching also on A click number through five left 39/54 and 54/57 exchangeable positions, with shuffle tails 0.353 and 0.227 and rotation tails 0.329 and 0.225. At the 10 ms cutoff May alone cleared the simpler shuffle and rotation thresholds. It failed after matching both positions. Call position and ordinary changes in B's own tempo remain plausible explanations. These post-hoc diagnostics are sensitive to small groups and dependence.

## Does the combined pattern predict a subsequent action?

There were 369 B returns with an observable next start by eight seconds, at least 200 ms after both calls ended. There were 71 missing or late returns and one too early. These tests condition on a recorded return. They cannot establish why a whale called or whether it responded.

| Test | Training | Later | May |
| --- | ---: | ---: | ---: |
| Returns | 278 | 37 | 54 |
| Reduction in absolute log timing error from adding interlocking | +0.46% | −1.49% | −0.63% |
| Reduction in first-gap error from joint features, exploratory | −2.21% | +4.28% | +9.84% |
| Closer to a familiar isolated coda than displaced shapes | +0.43% | −0.52% | +0.99% |
| Closer to the next B coda than displaced shapes | +0.48% | +1.06% | +0.12% |

* **Return time.** On later dates, absolute log error rose from 0.1950 to 0.1979. In May it rose from 0.1605 to 0.1615. The direction changed when individual dates were dropped. The planned 5% gain failed.
* **Next opening.** Joint features appeared to help in May. But copying B's first gap gave errors of 0.0696 and 0.0587 versus 0.1246 and 0.1229 for the joint model. Randomly substituting admissible alignments often worked as well (plus-one tails 0.755 and 0.164, 999 draws). When modelling only departures from repetition, relative gains were −2.52% and +10.10%, tails 0.364 and 0.436. The substitutions preserve the separate inputs, so joint features can be inconsistent with those inputs. These are stress tests.
* **Familiar shapes.** Of 441 pairs, 332 had enough isolated examples of the same combined count on training dates other than their own (269/35/28). Compare inner click positions after normalizing duration. The real alignment never cleared the 5% target in any panel.
* **Repetition.** Only one of 369 returns shared the combined click count. To allow different counts, resample each train by fractional click index after normalizing duration. On later dates the next B coda was 0.0190 from B's own shape versus 0.0611 from the combined shape, and in May 0.0125 versus 0.0539. Ordinary five-click repetition can explain this. It rules against the tested copying rule.
* **Listening from outside the pair.** When two nonwearer series already overlapped, only 3 of 185 eligible training clocks and 0 of 12 May clocks preceded a B start. No such clock appeared on the later test dates. We abstained before fitting. Multiple clocks can describe one event and two nonwearer labels need not be distinct animals.

## Where the inference stops

The strongest live alternatives are shared readiness, ordinary rhythmic persistence, selective annotation and genuine responses that do not alter the tested features. Animals may recur across these 15 dates. The estimated effects are exploratory and the many follow-ups increase the risk of a spurious improvement. A check on the same recordings cannot establish biological replication. Timing alone admits a shared trigger and a response with identical observed delays, as [#1113](https://github.com/DenisSergeevitch/whales2human/pull/1113) demonstrates. Neither intent nor semantic content was tested.

A decisive dataset would track **two independently localized callers and a third tagged listener**. Record continuous audio at the listener, both source paths, movement histories and noise. Preserve cases where a true opening and an ordinary post-pause click disagree. Compare similar calls that reach different listeners with different relative timing. Freeze the predicted movement or vocal response and validate it on new encounters. Distance and behavior can covary, so an arrival association alone would still require a credible common-cause control.
