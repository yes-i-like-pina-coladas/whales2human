# Thirty clicks on two tags still allow two callers or three

[Scientific result](../../theories/current/third-coda.md) · [Why this exchange?](pace-results.md) · [Other two-tag calculations](clock-results.md) · [Reproduce](README.md#check-the-number-of-callers) · [Sources](sources.md#the-shared-dominica-dates)

**One sequence can have two very different explanations.** Suppose C is the wearer of 090a on 31 March 2015. The same six recorded codas could include two other whales starting together between C’s calls. Or C could be one of the two starters. I constructed both explanations with identical arrival times at the two receivers, identical marking errors and the actual measured depth traces. A third construction keeps all those observations and separates the emission times by more than a quarter second.

This is a counterexample to identifying the behavior **from this timing evidence** under explicit assumptions. It does not show which history occurred. It does not test whether whales perceive a combined sound. The constructions are hypothetical. They need only fit these times and depths, not the sound field, received levels, angle of arrival, pulse structure, individual identity evidence, tag posture or activity outside the excerpt.

On [2 March](three-way-results.md) the problem is different. Three coda spans overlap. That *can* exclude two emitters under intact-train assumptions. But the boundaries and the close-start timing have separate weaknesses. In both sets of examples [pulse spacing](three-way-results.md#can-one-of-the-starters-be-c-after-all) is insufficient to identify C.

## Which animal made which coda?

We use Assayag et al.’s [S19A marks](sources.md) on two DSWP recorders. Each train has five clicks. Read the six columns in order on 090a. Local numbers on different recorders need not refer to the same animal.

| Tag or possible history | x | Other | A | B | Other | y |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 090a line | 2180 | 2181 | 2182 | 2183 | 2184 | 2185 |
| Its labels | 1 | 2 | 3 | 2 | 2 | 1 |
| 090b line | 2467 | 2468 | 2469 | 2470 | 2471 | 2472 |
| Its labels | 2 | 3 | 2 | 3 | 2 | 2 |
| Three callers following a | C | V | U | V | V | C |
| Two callers following b | C | V | **C** | V | **C** | C |
| Another two-caller possibility | C | V | V | **C** | V | C |

C gives the first and last codas. U and V are outside callers. The b wearer is a separate silent receiver in these models. **Two callers still allow other animals nearby.** In the two-caller readings, x and y no longer have to be consecutive calls by C. The later coda is longer in each construction, but the proposed third-whale response disappears.

## What we fixed

The [calculation](two-or-three.md) came after seeing the labels, marks and apparent change in pace. We deliberately tried to construct the strongest rival. This is a feasibility proof for a model, with no frequency estimate.

1. Match the thirty listed positions one to one, including readings shared between trains. Preserve order **within** each train. Some close marks on b could actually be the same click assigned twice. The construction gives the record its most useful interpretation for the proposed comparison, with all thirty represented.
2. Keep the two recorders 50 m apart horizontally as an illustration. Use Jacobs et al.’s [S06 pressure traces](sources.md), interpolated at the correct local times, a local range of 5 m at a, straight paths at 1500 m/s and one fixed offset between the two tag clocks. Other sources are 5 m deep. Horizontal trajectories connect emission positions linearly. C stays at the depth of a. A tag at b need not be among the callers.
3. For each click keep the two **true arrival times** the same in every explanation. Their difference, after removing clock offset, fixes a **difference of path lengths**. Many positions have that difference. Move a proposed caller along this set and change emission time to recover both arrivals. Check that the ranges have a real solution. Require speed at most 5 m/s, at least 10 m of horizontal clearance between animals, and no two overlapping trains from one caller. We do not model acceleration or body orientation.
4. The primary construction uses one delay, −1449.6689 seconds, estimated from other marked calls with the [passage held out](results/pace_anchors.tsv). Split the remaining difference equally between the two readings of each mark. The largest adjustment is **3.0528 ms per recorder**. The allowed budget was 5 ms, an assumption about possible timing error. No score was fit to C’s later form.

### The same arrivals with different emissions

| Construction | B minus A at emission | At either recorder, after corrections | Largest speed bound | Minimum horizontal clearance |
| --- | ---: | ---: | ---: | ---: |
| U and V both 30 m from a | +93.6 ms | +93.6 ms | <1.33 m/s | 27.1 m |
| C made A, two callers following b | +76.9 ms | +93.6 ms | <1.33 m/s | 30.0 m |
| C made B, two callers | +110.3 ms | +93.6 ms | <1.33 m/s | 30.0 m |
| U at 300 m, V at 30 m | +273.6 ms | +93.6 ms | <1.33 m/s | 30.0 m |
| U at 30 m, V at 450 m | **−186.4 ms** | +93.6 ms | <1.33 m/s | 27.1 m |

The original gaps were 92.4 and 94.8 ms. All these fits give about 428 ms shared at each tag and about 244.17 ms longer for y than x. Each survives all 27 [combinations of distances and speeds](results/voice_feasible.tsv) under the constant-delay rule, including the four-train check omitting the two intervening sounds. One source fails the ban on overlapping codas. This conditional rejection assumes distinct intact trains to begin with. The distant cases depend on audibility that we cannot verify.

[Model checks](results/voice_models.tsv) · [Infeasible roots](results/voice_roots.tsv) · [Constructed positions](results/voice_locations.tsv) · [Required error](results/voice_budget.tsv). All positions are in an artificial frame relative to the tag baseline. Emission times are relative to the corrected x onset on a.

## Could a more precise clock solve it?

We challenged the above result by [keeping one physical clock offset but allowing the difference of paths to vary from coda to coda](precision-voices.md). Near and far assignments use the same timing corrections within each version.

- **Minimize the largest adjustment for each train.** At most **1.510425 ms** per mark is sufficient for the two- and three-caller histories. At the primary distances both fit under 2.37 m/s, as does the case with U 300 m away. That case needs 274.2 ms between emissions, compared with 94.2 ms when U is close. The distant V example fails the speed limit. These counts do not estimate the chance that the corrections are right.
- **Leave all twelve first marks exactly where they are.** The largest remaining adjustment is 3.0028 ms on a later mark. At a local range of 5 m the three-caller and two-caller b histories narrowly fail the speed screen at 5.11 m/s. At the specified 10 m alternative, they both pass with at most 3.47 m/s and over 21 m clearance. The case with U at 300 m also passes there, giving a gap of 272.4 ms. This construction keeps both original recorded start gaps. The two main histories each pass 13 of the 27 settings.
- **Leave every mark exact.** The direct-path motion bound fails even before asking about three callers. Between clicks three and four of B, the two recordings’ intervals differ by 4.3753 ms. Under the assumed common sound speed of at least 1450 m/s and a 5 m/s speed limit, at least **0.6627 ms** of error is needed on some mark if the clocks run at the same rate. Allowing 1000 parts per million on each still requires 0.6002 ms. With perfect marks and rates the speed limit would have to allow at least 12.69 m/s. This challenges the joint assumptions, which include correctly paired pulses, one moving source per train and direct arrivals. A wrong pulse, reflection, source switch or path change could break them.

The lower bound follows from geometry. A gap E at one source and T on one tag obey `v|T−E| ≤ V(T+E)` for sound speed v and motion bounded by V. In the time between clicks neither end of the path can move farther than its speed times the time available. Apply this inequality at each receiver, then allow for error at both ends of each measured interval. [Full argument](precision-voices.md#how-precise-could-these-correspondences-be) · [Per-train corrections](results/voice_corrections.tsv) · [Bounds](results/voice_motion_limit.tsv). The gap between the necessary error and the errors achieved by our constructions remains open.

## A test on another recorder

[Take four independently matched first clicks](third-clock.md). A receiver does **not** need the same clock origin as a. Suppose x and y are securely C’s calls, C is within 10 m of a, and the clocks, marks, direct paths and motion satisfy the bounds in the plan. Then for either initiator also to be C, both measured intervals connecting it to x and y have to fit. The allowable intervals below are rounded. The program uses the full values.

| Interval on another recorder | Required time | Observed on b |
| --- | ---: | ---: |
| x to y, check this first | 11.784–12.049 s | 11.914 s |
| x to A | 4.535–4.670 s | 4.601 s |
| A to y | 7.222–7.406 s | 7.313 s |
| x to B | 4.626–4.764 s | 4.696 s |
| B to y | 7.130–7.313 s | 7.219 s |

Neither initiator is excluded on b in **any of 81 settings**. Artificially moving both onset times by 150 ms in either direction excludes both in the primary test. A shift of 50 ms does not. Moving y by 200 ms breaks the x–y check and the procedure abstains. [Gaps](results/voice_windows.tsv) · [Diagnostic shifts](results/voice_trials.tsv)

Apply this to [block 090-02](receivers.md#three-tags-in-dominica) if audio on c becomes available. Do not select candidate pulses by whether they fit the table. Failure of the x–y check invalidates the comparison. A violation for each initiator could rule out the proposed two-caller readings under those assumptions. Passing leaves both possibilities open. Separate evidence is needed for A and B being distinct, for actual joint production, and for C responding to what it heard.

[Verification](verify_voices.py) uses a second parser and solves for the arrival times of emitted clicks at moving receivers. It checks 2,520 times on the published trajectories, including failed examples, with maximum numerical discrepancy below one nanosecond from rounding. This is solver agreement, **not** measurement precision. It checks the 180 interval bounds and 810 endpoints by linear programming. Both programs come from the same analyst. Independent recording evidence still matters.
