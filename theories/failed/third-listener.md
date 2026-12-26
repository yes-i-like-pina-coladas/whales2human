# Does a third whale respond to two overlapping calls?

**No reliable response to the combination emerged.** In the social recordings a third voice returned at similar rates after overlapping and less overlapping openings. Movement predictions did not improve consistently. In a separate foraging encounter an apparent difference between two groups of events was also present before the sounds. The tests leave open whether the third whale perceived or used the combination.

T02 · exploratory work for @yes-i-like-pina-coladas, analysis and checks by Codex · 22 December 2026. [Plans, sources and replay](../../experiments/third-listener/README.md) · [Archive search](../../experiments/third-listener/archives.md) · [Parent question](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/theories/current/shared-rhythm.md).

## Three roles in a social exchange

A coda is a series of clicks. In [Sharma et al. (2024), S01](https://doi.org/10.1038/s41467-024-47221-8), A and B started consecutive codas within 1.5 s. Before seeing the outcome, we designated the most recent other local voice in the preceding 30 s as C. A role is a label within a recording. It is not a verified identity. This builds on [#51](https://github.com/DenisSergeevitch/whales2human/pull/51), which predicted any outside role from the start interval.

At 800 ms after B's start, use A and B marks only through 600 ms after B started. Require at least three clicks each and no cross-click within 2 ms. Did their observed prefixes overlap by at least 100 ms? We predicted whether C made the next clearly marked start within four seconds, conditional on one being marked. The comparison group can include shorter overlaps. Quicker returns are handled separately.

| Selection | ≥100 ms shared | Shorter or none |
| --- | ---: | ---: |
| Main sample | 20/52 (38.5%) | 14/33 (42.4%) |
| Exclude cross-clicks within 10 ms | 20/49 (40.8%) | 14/33 (42.4%) |
| C previously active within 10 s | 20/44 (45.5%) | 13/25 (52.0%) |
| Space decisions at least 10 s apart in each recording | 9/27 (33.3%) | 5/13 (38.5%) |

Of 850 candidate pairs, 3 tied and 554 lacked a unique recent C, 56 had another start by the decision (38 from C), 120 had short prefixes, 20 had collisions, 11 lacked a next mark in time and one had an ambiguous next mark. Missing marks do not imply silence. Nine recordings on four development dates contributed 85 forecasts. Eight source rows were used in more than one pair. **2 March 2015 supplied 79 of 85.** The five available later dates gave zero. Replacing the receiver on dates with another view yielded 1/8 versus 0/3 separately. Different receivers may describe the same encounter.

Across the four dates, held-out mean squared probability error fell from 0.18397 with history, lag and individual call features to 0.17469 with overlap and score availability. Adding fine alignment lowered it to 0.17020. On 2 March alone the corresponding errors were 0.28474, 0.29249 and 0.28539. The training sample for that test was six. In 49 scoreable overlaps on that date, cyclic rearrangements within recordings equaled or beat the true phase model 13.55% of the time (9,999 draws with plus-one correction). The headline date average gives a single example on 26 March the same weight as 79 on 2 March. The later data could not test transfer, so the numerical improvement is exploratory.

Could we have missed a quick response? A separate 200 ms decision requiring two marks of each train and known follow-up yielded 1/6 versus 0/14 C starts by 800 ms. A further 11 C starts had already occurred by 200 ms in the initial screen. This cannot rule out rapid responses.

## Movement recorded on a potential listener

We combined [S19A](https://doi.org/10.1080/09524622.2026.2684665) with [S06](https://doi.org/10.17632/msvscjgtfp.2) and assigned C to the tag wearer. Both other trains had to carry distinct local labels and explicit nonwearer credits. This is a separate outcome on overlapping source material. Given the wearer's recent depth, pitch and call history, individual A and B timing and their start delay, we forecast signed depth change over 10 seconds. We then added overlap and the availability of a fine timing score, followed by the score itself. The score compares midpoint placement with sliding A inside a 100 ms timing bin.

| Dates with usable cases | Overlap / other | Baseline error | With overlap | With precise timing |
| --- | ---: | ---: | ---: | ---: |
| Five development dates, leave one out | 44 / 29 | 1.426 m | 1.409 m | 1.457 m |
| Three later dates | 4 / 3 | 1.044 m | 1.051 m | 1.100 m |

Of 242 candidates, 1 tied, 22 had fast starts (15 wearer), 121 had short prefixes and 18 had collisions. There were 80 cases in 11 recordings. The training-date improvement of 1.21% missed 5%. The later forecast deteriorated by 0.68% with overlap, then 4.65% with precise timing. Shifting motion by +2 s reversed the latter to a 5.53% gain on just seven cases. Shifting by −2 s gave a 1.52% loss. A synthetic depth increase of 5 m after every overlap improved the overlap model by 33% and 15% respectively, but even this constructed signal was sensitive to leaving out a later date.

On the five dates with both conditions, the change in vertical speed after overlap relative to the comparison was −0.042 m/s (positive down). Leaving one date out ranged from −0.062 to +0.007. The corresponding contrast in the prior 10 s was −0.017 m/s. Absolute changes differed by −0.009 m/s after and +0.005 before. With decisions spaced by 10 s the post difference in magnitude was +0.001 m/s.

Attribution limits are severe. Zero eligible pairs were covered by the [S07 stereo block](https://github.com/DenisSergeevitch/whales2human/pull/914). Only 33/80 had measurable within-click pulse intervals for A and B and a recent wearer reference. Only 4 overlaps and 2 comparisons cleared the exploratory pairwise 0.30 ms separation check inspired by [#490](https://github.com/DenisSergeevitch/whales2human/pull/490). Relaxing to 0.15 ms yielded 7 and 5. None of the 11 additional movement examples on alternative tags cleared 0.30 ms. Angle, echoes and similar-sized animals can all affect this screen. It cannot certify three whales.

In the separate [2023 birth annotations](https://doi.org/10.1038/s41598-025-27438-3), assigning the next number above all still-active rows recreated **5,731 of 5,731** track labels, versus 1,470 of 3,840 in S01. This reproduces [#159](https://github.com/DenisSergeevitch/whales2human/pull/159). Track 3 can be predicted from ongoing sounds alone. We excluded this encounter from listener scoring.

## Three tagged foragers in Norway

Feeding buzzes accompany prey pursuit. They provide a separate test of behavior during overlapping sound production. They cannot establish social coda use. The [2005 tag tables](https://doi.org/10.17630/73a5ddb2-78b0-4e99-a56b-6fc6c48e8a7b) provide 39,783 s of common usable time after edge buffers. We rotated the three tags through the role of C within this one encounter. Published clocks allow nominal alignment. Whether the animals remained close or could hear one another is unknown.

From [Isojunno and Miller (2018)](https://doi.org/10.3389/fevo.2018.00200) we counted 29 nominal intersections of at least one second. A ±2 s offset still left 25 of those pairs overlapping at both shifts. All 25 had at least five click detections spanning 0.5 s per donor within the shared interval at all three alignments. This is an activity check at the sources. The relative arrival times at C were never measured.

Compare 24 close pairs with 0–10 s between trains. Exclude C already buzzing at the later ending or starting within two seconds. One overlap and two controls were excluded. Count C starting in the next 28 s and use an equally long window ending two seconds before the earlier source began.

| C start | Stable overlap | Close but separate | Difference |
| --- | ---: | ---: | ---: |
| Before the pair | 3/24 (12.5%) | 0/22 (0%) | +12.50 percentage points |
| After the pair | 4/24 (16.7%) | 1/22 (4.5%) | +12.12 percentage points |
| Change | +4.17 points | +4.55 points | −0.38 points |

The five post starts were distinct with individual click detections. By recipient a/b/c, post counts were 0/4, 2/13 and 2/7 against 0/8, 0/8 and 1/6. Two of 1,055 one-minute flags on tag a disagreed with the precise event list, with no disagreements on b/c. Removing pairs around those disputed minutes left 1/16 versus 0/19. Avoiding shared donor events and overlapping follow-up on the same C left 2/16 versus 0/17.

**The before-and-after contrast depends on who was eligible.** Keeping all cases gave +8.17 percentage points. Excluding active C buzzes at both window edges gave +9.09 points, with +4.55 and +13.64 at 15 and 60 s. In 9,999 circular offsets of C's series, the proportions equaling or beating the observed 30 s contrast were 0.581, 0.196 and 0.126 for the primary, all and symmetric samples. The middle 95% of the primary shifted contrasts spanned −17.4 to +17.8 points. This is a comparison distribution within a single encounter, not a population confidence interval.

## Transfer across two trios

On 1,983 baseline minutes in 2005, fit forecasts of C's next minute buzz-start flag and depth change. Score 464 opportunities on two recipients in [September 2019](https://doi.org/10.1016/j.marpolbul.2025.117742). Credit each donor's latest complete minute ending at least 30 s before C's decision. Compare a model using the sum of those flags plus histories with a model also allowing a separate effect when both are positive. Separate minute bins can be only partly coincident. The 255d depth signal was unreliable, so it only supplied acoustic flags. Device 255a duplicated a wearer and was excluded.

| C | Both marked / all | Brier error, sum → combined | Depth error, sum → combined |
| --- | ---: | ---: | ---: |
| 255b | 59/232 | 0.13142 → 0.13407 | 21.497 → 21.477 m |
| 255c | 41/232 | 0.08848 → 0.08845 | 23.125 → 23.133 m |

The 2 cm improvement on 255b had an exploratory rotation tail of 0.0095. The gain was only 0.094% against the required 5% and reversed at a 90 s guard. Neither response met the required improvement on both wearers. Omitting the last hour of 255d also failed. The timing check corrected a final-minute indexing error and two solvers agreed on the resulting predictions. This comparison uses start labels and published masks, not complete waveforms. The common environment, range and repeated dive phases remain uncontrolled.

## Decision

Retire the tested models as dependable predictors given these inputs. The general biological hypothesis is unresolved. The strongest next opportunity is the [2002 Gulf trio](../../experiments/third-listener/archives.md#best-archive-to-pursue), subject to access and confirmation of relevant calls. Measure the sound at C and reserve separate, previously unseen encounters before considering a listener claim. No progress-bar check is justified.
