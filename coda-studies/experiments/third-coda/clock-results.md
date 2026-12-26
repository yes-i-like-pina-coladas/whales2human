# Two near starts, three tags and a limit on who could have called

[Main result](../../theories/current/third-coda.md) · [Clock check in seven files](README.md#check-the-physical-argument) · [Other tag measurements](receivers.md#three-tags-in-dominica) · [Two or three callers?](caller-results.md) · [Sources](sources.md)

**One specific assignment is incompatible with a close start under explicit timing and depth assumptions.** Suppose C wears 090a, and the whales carrying 090b and 090c made the two initiating codas. The shallow b tag would record its own wearer almost immediately. Sound from the deep c wearer would have to travel hundreds of metres. To arrive close together, **the deeper whale would have to start earlier**. This challenges an attractive interpretation of the two examples from 31 March 2015. The general question about C’s response remains open.

The lower bounds below come from the starts alone. No reply is required. The clock and source checks were developed after seeing these examples. They do not prove which whales made the sounds or that any listener heard them. The third instrument was well placed to check a depth assumption. Its audio is still unavailable here.

## Which roles are we testing?

A and B refer to initiators in their recorded order at 090a. Uppercase **C** is the returning role, assumed to be the wearer of 090a. Lowercase letters in **090a, 090b, 090c** distinguish recorders. The third tag 090c is on a different animal from the proposed responder. The two initiators have nonwearer labels at 090a. At 090b *neither* is labeled as the wearer. We deliberately challenge the possibility of a missed self-call there.

[Assayag et al.](sources.md#the-shared-dominica-dates) mark the pairs at lines 2171/2172 and 2182/2183. On 090b we use [Sharma et al.’s](sources.md#the-shared-dominica-dates) lines 2493/2494 and 2504/2505, found by [matching the click sequences](alignment.md). Their corresponding 090a lines are 2205/2206 and 2216/2217. The second pair also aligns in Assayag et al. Lines include the CSV header. Some **later clicks** on 090b are assigned to both trains, at indices 2 and 3 of the first five and 8 and 16 of the twenty, then 4 and 3 of the second pair. [None of these onsets](results/clock_disputes.tsv) shares another mark within 2 ms. A unique mark still might be late, on a reflection or from another source. [#488](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/coda-clock.md) and [the duplicate-call audit](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/experiments/second-view/README.md) are important precedents.

## One recorder is enough to test this assignment

Use the [two-start argument](depth-gap.md). Call the b wearer X and the c wearer Y, trying both orders for X and Y. At b, an observed arrival time equals the emission time plus propagation time, the unknown recorder offset and measurement error. **Subtract the two marks on the same tag.** The recorder offset disappears. No millisecond synchronization of tag clocks is required.

For a conservative illustration allow a 10 m local path from X to b, 10 m from Y to its own tag at production, 5 m depth error per tag, 5 ms marking error per onset and a further 5 ms error for the interval. Use speeds from 1450 through 1550 m/s. These are assumptions, not estimated confidence bounds. Use the shallowest depth of c and deepest of b in a ±30 s guard covering the [photo offsets](#how-much-clock-uncertainty-can-we-allow). Take the ordering most favorable to a close start.

| S19A line at 090a | Gap at 090a | Gap at 090b | Minimum c depth, maximum b depth | Minimum vertical distance after allowances | Minimum emission gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2171 | 37.3 ms | 37.8 ms | 517.68 m, 4.75 m | 492.93 m | **258.32 ms** |
| 2182 | 92.4 ms | 94.8 ms | 478.38 m, 13.50 m | 444.88 m | **170.32 ms** |

In metres and seconds, with G the absolute arrival gap on b and D this minimum vertical distance,

`emission(X) − emission(Y) ≥ D/1550 − 10/1450 − G − 0.015`.

For the second row, 287.02 ms of minimum travel from the deep animal, less 6.90 ms for a local path, 94.8 ms of arrival spacing and 15 ms of error, leaves 170.32 ms. Reversing the assignment increases the bounds to 333.92 and 359.92 ms. This reasoning does not fix a horizontal distance or require the two whales to be stationary. A direct arrival for the local sound, a bound on local travel time and trustworthy assignments of the marked onsets are essential. If the two initiators started within 150 ms, the local start and the other emission must fall within a second of the marked A under these allowances. Thus we can check depth at the corresponding instant without assuming a maximum ocean range.

[All bounds](results/depth_gap.tsv) · [Assumption grid](results/depth_alternates.tsv) · [Counts by guard](results/depth_grid.tsv) · [Independent optimization](verify_depth.py)

- With the original ±10 s guard the corresponding values are 276.61 and 194.88 ms. Centering the delay of each whole call instead of taking the first marks gives 258.32 and 173.32 ms at ±30 s.
- With ±30 s, the first case excludes this assignment in all 144 specified settings. The second excludes it in 46. These are sensitivity settings, **not probabilities**. At the primary values of the other quantities, an allowance over 15.16 ms per onset erases the second exclusion. The longest single displacement within the corresponding aligned trains is 8.62 ms for the first example, 6.03 ms for the second. These do not bound an entirely missed earlier onset.
- A missed local assignment at 090a in place of 090b gives minimum gaps of 257.60 and 173.24 ms on a at ±30 s. These two hypotheses both require 090c as a sender. Neither addresses the possibility that **two untagged animals** made the sounds.
- If only the deep whale is fixed and its emission still falls within the covered time, a close start needs the *other* sound to travel at least 167 m and 39 m respectively to b. These are necessary path lengths to the sensor, not the distance between the initiators.
- We first made a [weaker check using C](three-wearers.md). At ±30 s, elapsed times on the two recorders and the C mark give 240.00 and 156.54 ms in the less restrictive ordering under the same assumptions. With two more uncertain marks, that check is more fragile. [All settings](results/wearer_grid.tsv) and [bounds](results/wearer_bound.tsv) are preserved.

## How much clock uncertainty can we allow?

The nominal 090c clock is based on [@vectorvp’s #2858 photo fits](https://github.com/vectorvp/whales2human/blob/da87641174d7fea0db7761fa2a447f14473de4a8/theories/current/tag-names.md) extending [@AndreyBobrov’s #2023](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/dive-order.md). We [reran an alternative calculation](clock-audit.md) from Konrad et al.’s photo identifications and Jacobs et al.’s raw pressure series, accepting **all** whole-second origins between 04:00 and 17:30 with three distinct photographed tail events within five seconds of dive starts. Unmatched photographs were allowed. No fitting to the start times of the codas.

For 090a, b, c respectively the proposed identities 5560, 5151 and 6058 give three, four and eleven possible seconds and match 3, 3 and 5 events at the nominal times. No other photographed identity met the rule on any of these tags. On 090b and c together, the clock difference lies between −3345 and −3332 seconds, compared with nominal −3340. [Every interval](results/clock_options.tsv) and [all combinations](results/clock_support.tsv) are retained. The other dive thresholds and photo groupings preserve this b–c range. Giving each photo ten seconds instead of five expands it to −3355 through −3322. A ±30 s depth guard covers the largest deviation and a further three seconds. The offsets are still conditional on shared camera time, the assignments and the stability of the clocks.

Two matched dives alone admit aliases hours away. With depth guards of ±60 s the first bound is 222.81 ms and the second only 136.55 ms. In this grid the first exclusion is lost at ±300 s. These failures are important. A companion diving in step could also have been photographed.

[Internal time check](depth-record.md). At the first listed S429C detection of each of 221 occupied minutes on 090c, median absolute depth disagreement with S06 is 1.50 m at zero lag and 6.67 and 6.23 m at ±11.27 s. Both long shifts fare at least 4.45 m worse than zero on omission of each occupied hour. But **+1 s fits better** at 1.21 m. One point in the second ±30 s guard is 45.50 s from the nearest detection inside that guard. On a and b there are no listed detections in either guard. [Coverage](results/pressure_windows.tsv) and [minute errors](results/pressure_minutes.tsv) cannot independently confirm a pressure reading, identify a caller or settle subsecond alignment. The two records may share a pressure source.

## Why two matching start gaps still do not identify joint initiation

Now relax the assumption about the initiating whales. The [two-receiver construction](joint-clock.md) gives simultaneous emissions and either order of separated emissions for exactly the same six first-arrival times. Keep the two shallow tags 50 m apart horizontally, v = 1500 m/s and C’s own sound 5 m from tag a. Use measured vertical differences as illustrative static snapshots. One offset between the two tag clocks, −1449.697684 s, works for **both S01 examples** and for every row below.

| Example at 090a | Assumed B emission relative to A | A to 090a | B to 090a |
| --- | ---: | ---: | ---: |
| 37.3 ms | simultaneous | 30 m | 85.95 m |
| 37.3 ms | 250 ms later | 349.05 m | 30 m |
| 37.3 ms | 250 ms earlier | 30 m | 460.95 m |
| 92.4 ms | simultaneous | 30 m | 168.60 m |
| 92.4 ms | 250 ms later | 266.40 m | 30 m |
| 92.4 ms | 250 ms earlier | 30 m | 543.60 m |

[Reconstruction](results/joint_locations.tsv) · [Ranges and source gaps](results/joint_gaps.tsv) · [Allowed clock intersections](results/joint_clocks.tsv) · [Independent calculation](verify_geometry.py). Even the examples in which B starts 250 ms after A **finishes** fit timing alone, at longer ranges. The 600 checked geometries include multiple parameter choices and repeated annotations. They are hypothetical coordinates, not recovered positions. They test only the timing equations. They do not reproduce the whole acoustic field, establish audibility at the longer distances, or hold the whales stationary between examples.

**Arrival at C is a different question.** A hearing point within 20 m of a properly attached tag can shift a two-sound gap by at most 40/1450 s under the fixed direct-path model. For [all five main close returns](results/joint_arrivals.tsv), including the longest gap, that would retain a separation under 120 ms and at least 399 ms shared, taking the marked pulses and lengths as accurate. This is a useful reason to inspect the audio from 090a. The model cannot show that both direct paths were marked, that C heard them, or that its subsequent coda changed.
