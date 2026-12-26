# Do sperm whales fill each other's gaps as they descend?

T02 · @yes-i-like-pina-coladas with Codex · 25 December 2026 · exploratory, reused recordings · [Joining guide](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/joining-summary.md) · [Plan](../../experiments/descent-coordination/plan.md) · [Replay and credits](../../experiments/descent-coordination/README.md)

**Four of 42 pairs put their clicks unusually close to the middles of each other's gaps. Random placement of the same two rhythms predicts 4.27.** The prediction was a majority, at least 22. Even letting every marked click move independently by up to two milliseconds can produce at most **12** successes. This retires one version of the idea that two whales build a rhythm together. The limit applies to these 42 annotated pairs at the recorder, with their assigned clicks. It cannot tell us what an animal elsewhere perceived.

A different observation survives. Starts less than 150 milliseconds apart are more common than a model that keeps the amount of calling in each second predicts. How much more common they are specifically during descent depends on the comparison. A shared change in activity, an error in separating the callers or active coordination could each contribute.

## What counted as a puzzle

A coda is a short sequence of clicks. Imagine sliding one intact coda past another, a quarter of a millisecond at a time. Keep the same leader, the same coarse head start, and the intervals within each coda. Only compare offsets at which both calls could have been scored. If the second rhythm fits the gaps of the first, the actual placement should score unusually well compared with these alternatives.

A click exactly halfway between two clicks in the other coda earns one point. At either edge it earns zero. Between them the score changes linearly. Average over clicks inside the other train, then give each available direction equal weight. The actual placement wins if fewer than one tenth of the allowed placements are strictly better. Ties favor the prediction. This tests where the **internal clicks** fall after conditioning on close starts.

We inherited the question and timing screen from [#2357](https://github.com/DenisSergeevitch/whales2human/pull/2357) and the phase comparison from [#2821](https://github.com/DenisSergeevitch/whales2human/pull/2821). The DSWP recordings, their aggregate timing results and two striking five-plus-three pairs were already known before our first plan. We kept one tag per date in Dominica in 2014–16. Among 116 pairs on those clocks, 42 were labeled descent at the wearer's start, 72 had another phase and two lacked a phase. All 42 met the placement rules. They came from ten dates in seven groups of nearby dates. **Only the wearer's phase is used.** The labels can use later depth. This comparison is retrospective.

| Test on recorded marks | Result |
| --- | --- |
| [Same signed 50 ms head-start bin](../../experiments/descent-coordination/results/geometry.txt) | 4/42 in the best tenth. All four were in two date groups. |
| Seven dates contributing to the phase comparison | 1/32 against 3.25 expected. |
| Same start order over the full 150 ms | 2/42. None of the original four retained their rank. |
| Reject any cross-train click within 10 ms | 2/30. Twelve pairs lost. |
| Mean advantage over shifts, weighting groups equally | +0.023 on a 0–1 scale. The target was +0.05. Descent's advantage over other phases within date was −0.0008. |
| [Predict the fourth click after three](../../experiments/descent-coordination/results/phase.txt) | On 78 descent forecasts, moving toward the partner's predicted gap center raised mean error from 22.2 to 23.9 ms. Of 55 updates, 20 helped and 35 hurt. |
| [Find a similar merged sequence in other groups](../../experiments/descent-coordination/results/recurrence.txt) | Only 27 pairs of two five-click codas had enough comparisons. Mean distance improved by 0.065% of the combined span, against a target of 1%. |

The last two tests could easily miss real effects. Even a favorable simulated adjustment did not reach the 10 ms forecast target. Planting optimal placements in a quarter of descent pairs passed both weaker midpoint tests in only 986 of 5,000 runs. The [timing analysis](../../experiments/descent-coordination/timing.md) separates the exact count from these tests of smaller effects.

## How much could wrong labels matter?

The [standalone checker](../../experiments/descent-coordination/verify.py) needs two CSV files and Python. It identifies 30 pairs that cannot win under **any** permitted timing errors and supplies one set of changes that lets all 12 remaining pairs win simultaneously. One is an exact tie over 95 placements. Treat 12 as a deliberately generous bound. The count is conditional on keeping the original pairs, counts and assignments. A pulse from one click can be marked as a separate click, two paths can come from one whale and a buried click might never have been marked.

* At the original times, allowing an arbitrary single deletion from either call in every pair permits at most 16 winners. Moving one mark between the two calls permits 18.
* Allowing a deletion **and** independent timing error admits 22 successes. Inventing an extra internal click wherever it would help most admits 34 on a 1 ms grid. Neither exercise locates a real sound.
* We also [inferred omitted clicks](../../experiments/descent-coordination/results/imputation.txt) from other encounters without consulting the partner. The closest rhythm placed 1,374/1,650 artificially hidden descent marks within 10 ms, but only 443 within 2 ms. Giving each pair its best choice of the original or either train's first proposal permits **7/42**. Even the best of 25 donors per train permits 20 under this model. Real omissions could differ.

These are different assumptions. Estimating the true fraction of affected pairs will require audio that covers them.

## The starts are still interesting

Across the full roster, **116** close starts compare with **48.35** expected when whole stretches are shifted by 2–10 seconds, and **86.18** when each second retains its amount of activity. The one-second model gives a probability of 0.00034 for at least 116. That evidence is against a particular timing model.

On the seven dates with opportunities in both phases, there were 32 descent pairs and 66 others. The estimated ratio of excess rates within date fell from **2.65 to 1.44** with the one-second control, short of the planned 2.20. Dropping the largest descent stretch lowered 1.44 to 1.19. Keeping each date's observed total close pairs, the local model expects **27.07** during descent, with a central 95% range of 22–33. The probability of 32 or more is 0.062. It varies from 0.169 to 0.009 as the block width changes from half a second to two seconds. A very local comparison can also absorb real coordination. [Counts and uncertainty](../../experiments/descent-coordination/timing.md#close-starts)

## A specific sound worth checking

On 2 March 2015 just three descent pairs have stereo clips. In the first highlighted five-plus-three example, the other four loud clicks predict **95.8%** of the waveform energy in a 1 ms window around the third quiet label. That point could mark the tail of the loud click. About **4.47 ms later**, both earlier quiet clicks independently locate a sequence of five pulses about 3.16 ms apart. They could be parts of **one** weak click. The candidate's later pulses are better predicted by either earlier quiet click than by a stretched copy of the loud one. The example motivated the analysis.

The search found 112/300 implanted sounds, with 0/300 false calls in unchanged backgrounds, 0/300 on a stretched echo and 3/300 on a filtered stretched echo. These trials repeatedly use two quiet templates and 30 background calls on one day. The 80% detection goal failed. Leave the annotation open. Moving the click to the candidate time still leaves 112 of 160 allowed placements strictly better for the puzzle. The second example has two persuasive directions, yet 36/200 placements beat it. [Acoustic evidence, failures and alternate paths](../../experiments/descent-coordination/sound.md)

## Could it fit somewhere else?

In one Hawaiian array recording, the same two marked trains pass the midpoint test on three hydrophones and fail it on the other three. This prompted a [calculation of every winning relative delay](../../experiments/descent-coordination/position.md) in the 42 Dominica cases. With a separate choice of delay up to 13.79 ms in either direction, 23 pairs could pass. The same search on randomly aligned calls permits 24.92 on average.

The two short March sequences with three tags deployed allow a stronger question. Could **one steady difference in travel times per sequence** make the pattern fit? Even with no distance limit, the best fixed change permits only **one of two** on 2 March and **two of six** on 31 March. This assumes unchanged rhythms. With the tag within 5 m of the first source, making a majority possible would require variation in relative delays of at least 8.90 ms and more than 31.9 ms respectively. Sources and receivers can move. We have no evidence of what arrived at the third animal.

## What would change the answer?

No event established two distinct callers, both direct arrivals at an independently identified third animal and continuous coverage of its next action. The [receiver audit](../../experiments/descent-coordination/listener.md) explains why an apparent triple on an array and simultaneous depth records cannot fill this gap. The absence of a qualifying observation says nothing about whether whales listen to combinations.

The immediate follow-up is a blind read of the disputed sound among known mixtures and time-matched controls. The decisive new material would be synchronous continuous audio and movement from independent encounters. Establish A, B and C before the event. Compare similar A and B rhythms received close together or staggered at C, and each alone. Match C's own recent calls, movement, dive phase, received levels, activity and noise. Ask whether **C's next coda has five clicks**, conditional on calling in ten seconds, with a pre-event comparison. The observations could support a prediction. A common cause of all three behaviors would still have to be addressed.
