# How to check the timing claim

[Result](../../theories/failed/descent-coordination.md) · [First plan](plan.md) · [Replay](README.md) · [Each pair](results/verify.txt) · [Audio](sound.md) · [Receivers](listener.md)

## Which calls count?

Reconstruct each S19A row from `TsTo` followed by the positive `ICI` columns, stopping at the first missing or nonpositive interval or the listed click count. Lines include the header as line 1. Use known `Focal` rows on the 14 tags named in [the plan](plan.md), one tag per date. A wearer is the table's focal role. Multiple other whales can be pooled by the complementary role. We cannot assign one whale to that entire stream.

Follow [#2357](https://github.com/DenisSergeevitch/whales2human/pull/2357). Before grouping, exclude an other-role row if **any** of its clicks lies within 1 ms inclusive of **any** wearer click on the tag. Also exclude it if starts differ by at most two seconds, counts and numbers of observed gaps are equal and all corresponding gaps match within 10 ms inclusive. Order the rest by start, breaking the stretch when the new start follows the latest preceding end by more than 30 s. Keep spans of at least 25 s with two or more calls per role. This yields 2,559 rows in 65 stretches. Take every opposite-role pair in a stretch with starts strictly less than 150 ms apart. No matching on the desired outcome.

Use [#1632](https://github.com/DenisSergeevitch/whales2human/pull/1632) `phase` at the wearer start in the half-open interval of the corresponding tag. The original stage can use later readings. Unknowns enter the total start count only. For groups, chain consecutive S06 dates up to three days apart before selecting subsets. This gives fewer analysis units than tags. Shared animals could still link groups.

| Date | Primary tag | Near | Descent | Another phase | Best tenth in descent |
| --- | --- | ---: | ---: | ---: | ---: |
| 2014-04-16 | 106a | 2 | 0 | 0 | 0 |
| 2014-04-24 | 114b | 0 | 0 | 0 | 0 |
| 2014-04-29 | 119a | 2 | 0 | 2 | 0 |
| 2015-03-02 | 061b | 51 | 9 | 42 | 0 |
| 2015-03-19 | 078a | 4 | 0 | 4 | 0 |
| 2015-03-26 | 085a | 16 | 2 | 14 | 0 |
| 2015-03-31 | 090a | 11 | 6 | 5 | 0 |
| 2015-04-01 | 091a | 4 | 2 | 2 | 0 |
| 2015-04-07 | 097a | 2 | 2 | 0 | 2 |
| 2015-04-10 | 100b | 7 | 5 | 2 | 1 |
| 2016-04-12 | 103a | 8 | 7 | 1 | 0 |
| 2016-04-24 | 115b | 1 | 1 | 0 | 1 |
| 2016-05-12 | 133a | 7 | 7 | 0 | 0 |
| 2016-05-13 | 134a | 1 | 1 | 0 | 0 |
| Total | | 116 | 42 | 72 | 4 |

The two first-date pairs have unknown phase. The four victories on three dates reduce to two linked groups. No victory has stereo or a reciprocal tag assignment. The encouraging example at 143/142 scores 0.800 but 36 of 200 alternatives are better. The five-plus-three pair at 137/136 scores 0.368, with 130 of 160 better. Removing both leaves 4 of 40. [Tag and deployment counts](results/records.txt) · [Per-pair scores and witnesses](results/roster_audit.txt)

## Close starts

The inherited exposure shifts the whole other-role stream in a stretch uniformly by 2–10 s either way, wrapping at stretch edges. Our primary control rotates all other-role starts in each fixed one-second clock block by a common uniform fraction of that block. That preserves the number present in every block and cyclic spacing within it. Keep the assigned stretches, phases, wearer times and eligibility fixed. Average block origins 0.0, 0.1, …, 0.9 s. [Clock choices](timing-plan.md) · [Rates](results/onset.txt)

Use the original seven dates with positive exposure in both arms, tags 061b, 085a, 090a, 091a, 100b, 103a and 134a. A date with zero **observed** other pairs can still contribute. If exposures are D and O and n is the date's total close pairs, solve for r such that the sum of n × rD/(rD+O) equals 32. This is the within-date ratio of excesses in [#2821](https://github.com/DenisSergeevitch/whales2human/pull/2821). Counting pairs allows multiple other starts per wearer.

| Control | Expected on all dates, 116 seen | Expected down / other on seven dates, 32 / 66 seen | Fitted r | With largest descent stretch removed |
| --- | ---: | ---: | ---: | ---: |
| Whole stretch, 2–10 s | 48.35 | 6.61 / 34.17 | 2.65 | 2.11 |
| Two-second blocks | 64.44 | 11.43 / 42.97 | 1.80 | 1.41 |
| **One-second blocks** | **86.18** | **17.95 / 54.53** | **1.44** | **1.19** |
| Half-second blocks | 98.62 | 22.82 / 59.86 | 1.24 | 1.11 |
| Whole stretch, up to 0.5 s | 94.29 | 20.92 / 57.99 | 1.32 | 1.09 |

The point ratio exceeds one in every row. The primary r falls short of 2.20. The one-second grouped percentile interval is 1.066–2.058 over 19,999 draws. This describes stability in **six** groups. Under independent symmetric group scores the one-sided sign-flip tail is 5/64. Do not treat the bootstrap as a calibrated population interval. Omitting any one group gives r between 1.30 and 1.66. Clipping partial blocks to stretch edges gives 1.44. The depth-only phase label, or keeping only starts at least 15 seconds from a phase boundary, also gives 1.44.

The [exact calculation](exact-plan.md) partitions each circular rotation at every point where a pair enters or leaves the 150 ms window. Sum interval lengths by the joint counts of down and other starts, convolve independent blocks, mix origins uniformly within each date and convolve dates. This is exact under this model of independent offsets and dates. The exchangeability assumptions are biological uncertainties. A separate [enumeration](results/exact_check.txt) reproduces the distributions.

* **Overall**, 116 versus 86.18 gives a one-sided upper tail 0.000341. For whole-stretch shifts within half a second it is 0.0207. With only a quarter second it is 0.0720. Dropping three pairs with highly predictable late pulses leaves 113 versus 85.35 under one-second rotations, upper tail 0.00078.
* **Specificity to descent** asks where the same number of near starts occurs. Condition the distribution on the recorded total for each of the seven dates before combining. Then 32 descents compare with 27.07, central 95% range 22–33, upper tail 0.0621. Conditioning matters. Comparing 32 only with 17.95 gives 0.000326 and ignores an excess outside descent too. Dropping the linked 31 March and 1 April dates gives 24 versus 21.47, tail 0.206. The conditional exponential tilt of the count law is 1.785 with central interval 0.865–3.679. It has a different definition from r.
* The conditional tail varies with fixed block origin from 0.039 to 0.089. The phase contrast is sensitive to what time scale the control retains. Condition too coarsely and common bursts look like coordination. Condition too finely and a real interaction can be removed.

[Exact output](results/exact.txt) · [Alternative clocks and exclusions](results/stress.txt) · [Pressure, posture, noise proxies and stage overlap](results/context.txt). The depth-band comparison has support in just three groups. The one-second r there is 1.48, falling to 0.93 on one omission. [Removing nonwearer entries and rebuilding exposures](results/fragility.txt) shows that four strategically chosen removals among the 32 can bring the old r below 2.20, 15 below 1. Nine can bring the new r below 1. These are vulnerability calculations, with no estimate of the number actually wrong.

## The exact placement limit

The [grid](shape-plan.md) preserves order of starts, the 50 ms magnitude bin starting at 0, 50 or 100 ms and the fractional offset modulo 0.25 ms. Each train is complete and has at least three marks. Require at least 100 ms overlap, no cross-train click within 2 ms and the original duplicate screens against all wearers. Require the actual offset and at least 25 eligible grid points. The actual offset belongs to the denominator. The similarity screen moves the **whole** other call. It does not impose a new activity model on both trains.

For a click t between x and y the score is `1 − |2t−x−y|/(y−x)`. Average within each direction then across available directions. Fewer than one tenth of the choices may beat the actual score by more than 10⁻¹⁰. Uniform placement predicts 4.274 successes by summing the empirical probabilities of a win on each grid, with ties. The [first independent recount](results/audit.txt) matched 114 labeled pairs, all 21,112 offsets and every nominal rank. A single common displacement of up to 2 ms within each original grid allows six winners. That is a different question from moving every click independently.

### Why 12 is an upper and a lower bound

The [small checker](verify.py) reconstructs the original selection exactly using integer time units of 10⁻¹⁶ s and rational arithmetic. The input precision is a representation convention. Field accuracy is far lower. Call membership, roles and the 42 original opportunities are fixed for the proof. Perturb each mark by any amount in [−e,e], also allowing other wearer marks to move, with e = 2 ms. Recheck eligibility. Losing a pair makes it a miss. Never replace a lost pair with a different one.

1. For a surviving recorded placement, marks in different calls cannot reverse their order. A reversal from more than 2 ms clearance to more than 2 ms on the other side would require over 4 ms of relative movement. If internal order might change the checker makes **no exclusion**. In pair 2839/2838 the first two marks on line 2838 are just 4.7 microseconds apart. We keep this possible split in the four recorded wins.
2. Consider all signed bins that intersect the possible starting offset. Within each, count only grid shifts guaranteed to stay in that bin throughout the intersection. Require more than 2 ms + 2e cross clearance, at least 100 ms + 2e overlap and more than 1 ms + 2e from other wearer marks. If a similar-shape collision could newly arise, skip that alternative. A possible shape match already within two seconds for every unshifted perturbation would disqualify the observed placement as well.
3. For each query still in the same gap under both offsets the unknown change u of `2t−x−y` is shared, with |u| ≤ 4e. The denominator can change by at most 2e. Minimize the weighted difference with that same u. Check both endpoints and the kinks of the two absolute values, then use the adverse extreme of the denominator. For a query entering or leaving a gap or changing gaps, bound the two terms separately. Add lower bounds. This relaxes the constraints and so can undercount strictly better shifts. It cannot certify too many.
4. A 50 ms bin contains at most 200 grid points. Twenty guaranteed improvements are enough to exclude a win. If a 4 ms collision interval stays inside the bin for every perturbation, remove at least 16 points from that maximum. At line 3189 the second-to-second alignment center is 35.7501 ms even before error. The possible centers are within 8 ms of that. **19 guaranteed better out of at most 184** settles this last exclusion. Use the least favorable bin. [Proof output](results/verify.txt)
5. Thirty pairs are excluded. Conversely, [the checker](verify.py) supplies one set of timing changes within bounds, reselects the stretches and verifies every original pair survives and 12 win simultaneously. No assumption of independent pairs enters this limit. Two winners change coarse bins. Line 1855 uses an exactly flat score over 95 placements by changing one interval to cancel the slope. A one-microsecond change in either direction removes that demonstration. This is the most permissive mathematical answer, well above the number we would expect to recover in practice.

The [earlier box bound](results/bounds.txt) stopped at 13. An independent [polygon calculation](rank_check.py) tightly constrains numerator and gap length jointly. [Counting lost grid points](results/limit.txt) resolved 3189. At 1 ms a [separate bound on slopes](results/gradient.txt) excluded 2276. The [final roster audit](results/roster_audit.txt) supersedes preliminary numerical counts in [subset](results/subset.txt) and [edits](results/edits.txt).

| Independent error per mark | Largest possible number winning | Minimum selected failures to discard to make a smaller majority |
| --- | ---: | ---: |
| 0 | 4 | 35 |
| 1 ms | 8 | 27 |
| 2 ms | 12 | 19 |

If only a subset represents two animals, no lower bound on its size follows from these calculations. For example, requiring the 24 short-gap alerts of [#2887](https://github.com/DenisSergeevitch/whales2human/pull/2887) as genuine and keeping all possible wins permits 12/30 under 2 ms errors. Requiring only alerts robust to timing changes after censoring pulse flags in both directions permits 12/20. Neither subset is established truth.

## Where the limit stops

[Edit rules](edits-plan.md) · [Discrete search](results/edits.txt) · [Joint changes](results/joint_edits.txt) · [Continuous intervals](results/continuous.txt) · [Boundary ties](results/ties.txt)

Each of the 42 uses two distinct rows. Give a pair its best edited **or original** placement, keeping every original opportunity in the denominator. At fixed times, deleting one internal or final click allows 14 winners, any one click allows 16, up to two allows 27. Reassigning one existing click allows 18. Each option changes the eligibility and score. We enumerated 390 possible single deletions, then independently recounted them with exact time ticks. With deletion and ±2 ms error combined, an upper bound of 26 and 22 compatible winning examples suffice to show the majority is possible under that more permissive assumption.

One hidden click halfway across any gap permits 15. Searching a 1 ms grid permits 34 with at least 20 ms left on each side, or 21 at an 80 ms minimum. Searching real-valued positions gives 36 and 22 under the numerical tie rule. Each includes one success dependent on very fine ties. Neither minimum is a known biological cutoff. The extra off-grid position for line 72 has a measured peak about 0.003 times the detection threshold. No correction follows from these searches.

A [different diagnostic](imputation-plan.md) asks what an omitted click might look like **without the partner**. Remove an internal click from each longer donor in turn and match the query's logarithmic gaps, using one vote per donor outside the held-out date group. Project the missing click's fractional position back into that gap of the query. In 7,875 artificial omissions in 2,583 calls, the nearest donor placed 4,475 within 10 ms, compared with 2,890 for halving the longest gap. Among 1,650 descent omissions the comparison was 1,374 to 1,269. Only 443 were within 2 ms. The same calls supply multiple correlated trials.

For the 38 nominal failures, only three of 76 first proposals across both roles produce a win. Giving the hypothesis its choice of which side to edit yields seven successes total. Offering the first five donors for each side yields twelve, the first 25 yield twenty. The same-role-only variant gives 7, 12 and 21. Uniformly choosing a side and one of 25 donors, even retaining the original four successes for free, gives an expectation of 5.8. The [model](results/imputation.txt) does not identify which real rows have omissions.

## Weaker versions and detectability

* [Score gain](results/geometry.txt) averages pairs within date, then dates within group, then groups equally. Descent gains 0.02294 over shifted rhythms, grouped percentile range −0.03016 to 0.07986. On the seven comparison dates it loses 0.02820. Five groups with eligible pairs in both phases give a difference of −0.00077. The 0.05 goal fails. On 5,000 simulations at each planting level, the weaker gain and phase criteria together passed 24 times with no planted optimization, 199 at 10%, 986 at 25%, 3,248 at 50% and all 5,000 at 100%. Weak or uncommon effects remain plausible.
* [Repeated shape](results/recurrence.txt) compares positions within the merged span with the three closest equal-count examples from other groups. There must be at least three examples from at least two other groups. Only 27 pairs qualify. Observed distance 0.03246 versus 0.03311 gives +0.000648, upper tail 0.2083 from 9,999 joint redraws. Even a [planted uniform target](results/ceiling.txt) in every pair only gained 0.00273 under the primary 50 ms control. With the wider control, the plant reaches 0.0135 and actual gain is 0.00075. This criterion was too ambitious for the narrow primary comparison.
* [Forecast](phase-plan.md) takes a quarter step from an own-rhythm prediction toward the projected gap center, using the other train only through 50 ms before the third click. It worsens error in all six groups with updates. The [maximum possible improvement](results/phase.txt) is only 5.67 ms for a planned 10 ms. With favorable planting, zero-margin gains are detectable. [Predicting the next start](results/cadence.txt) also fares worse on 47 scored descent cases, 1.070 versus 0.761 s capped absolute error. These tests are conditional on opportunities and assigned marks.
* [Count and coincidence checks](results/alternatives.txt) are exploratory. Each of the 42 contains at least one five-click label, versus 39.55 expected when intact count sequences are rotated within stage, role and stretch. Six pairs are three-plus-five versus 4.38 expected. The [longest merged gap](results/enlarged.txt) shortens by 3.36% against intact shifts and 6.18% against cyclic rearrangement, below 10%. These results generated no new held-out prediction.
