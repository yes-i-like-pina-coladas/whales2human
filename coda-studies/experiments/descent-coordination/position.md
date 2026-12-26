# Can another listening position rescue gap filling?

[Result](../../theories/failed/descent-coordination.md) · [Receiver audit](listener.md) · [Rule at the tag](timing.md#the-exact-placement-limit) · [Full replay](README.md)

**One constant change in relative arrival time cannot put both 2 March pairs or more than two of the six 31 March pairs in the best tenth.** Those are the two short sequences with nominal three-tag coverage. The limit holds even without specifying distance. Moving sources or a moving listener can change that verdict. Choosing a separate listening position after seeing each result can make a majority of random placements look successful too.

This is an exploratory follow-up. We had seen all the original ranks, two reciprocal recordings and an array example where the verdict differed across hydrophones. Here we keep the two marked trains in each pair and let their **relative delay** vary continuously. No call made by a third animal is scored. No position or movement was measured by this procedure.

## One change in relative delay

Call the wearer role A, the other B and the tag T. At T the start of B is d seconds after the start of A, with negative d if B arrives first. At a hypothetical C let it be d + s. A negative s brings B earlier relative to A. This calculation assumes direct paths, a common sound speed c, and constant travel times over each pair. The source of a click and the tag on the animal can be at different locations. The difference in emission times cancels.

For a fixed receiver X, the difference in travel times from B and A is (distance BX − distance AX) / c. Subtract the value at T from the value at C. The triangle inequality gives the following **outer limits** on s.

* With A and B at most D meters apart, |s| ≤ 2D/c. The same symmetric bound holds if T and C are within D of each other, even with no source separation bound.
* If T is within r meters of A, also s ≤ 2r/c. In particular at the exact location of A, T already gives B the largest possible relative delay, so another listener can only reduce it.
* We use 1,450 m/s for the widest bounds assuming at least this speed. This is a scenario. Neither tag placement nor individual ranges are known well enough to select one row.

## Giving the same freedom to random placements

[Plan](position-plan.md) · [Every pair and distance](results/position.txt) · [Code](position.py)

Keep the 42 annotated opportunities on the original dates. Only the two trains of interest have specified times at the hypothetical receiver. The two-train screen gives exactly the same 42 ranks at zero change as screening against other calls too. Let the leader and coarse bin change, reapply the signed 50 ms comparison at the new location and count a loss of eligibility as a failure. The first count below lets each pair try every delay in the bound. The comparison replaces the original delay by a uniform choice from its original eligible grid and lets it make the **same search**. Average the binary results over all choices within each case and sum. The last column requires one common s within consecutive same-recording, same-role sequences with at most five seconds between wearer starts. There are 32 such groups, six with multiple pairs.

| Symmetric example D | Maximum change either way | Possible wins out of 42 | Expected after the same search on random placements | Possible with a common change per group |
| ---: | ---: | ---: | ---: | ---: |
| 0 m | 0 ms | 4 | 4.27 | 4 |
| 2 m | 2.76 ms | 8 | 8.99 | 8 |
| 5 m | 6.90 ms | 13 | 15.64 | 12 |
| 10 m | 13.79 ms | 23 | 24.92 | 21 |
| 20 m | 27.59 ms | 38 | 38.35 | 34 |
| No distance limit | All admissible | 42 | 42.00 | 37 |

The first majority with a separate adjustment per pair requires at least 12.89 ms of freedom either way, equivalent to D of about 9.35 m under this symmetric bound. With r at most 5 m the first majority needs D of at least 13.93 m under the source separation model. With T exactly at A it needs D **above** 20.445 m, since the critical endpoint is open. None of these distances estimates the actual space between whales. Maximizing over the receiver after seeing each placement does not identify a pattern.

## The sequences where three tags were deployed

[Sequence plan](sequence-plan.md) · [Every signed interval and simulated count](results/sequence.txt) · [Variation plan](tolerance-plan.md) · [Sensitivity results](results/tolerance.txt)

We already knew these sequences, including their nearest possible winning shifts. In each, both labels are consistent within one recording. The same label need not mean the same animal. Timestamps on T alone allow this test. The original observation at T gives zero wins in each sequence.

| Date in 2015 | Pairs and time between first and last wearer start | Best with one fixed s, no distance limit | Random sequences permitting a majority under the same search |
| --- | --- | ---: | ---: |
| 2 March, tag 061b | 2 pairs in 14.902 s | 1 of 2 | 6,235/10,000 |
| 31 March, tag 090a | 6 pairs in 19.706 s | 2 of 6 | 447/10,000 |

For example, the first two pairs are both five-plus-three. For nonpositive changes the first pair needs at least 17.100 ms of advance. The second can win only with an advance of about 3.198 to 8.198 ms. No shared advance fits both. There is no shared positive change either. Moving the disputed click to the [later candidate](sound.md) preserves these conclusions. The March 31 result is common under the controls. Almost all random sequences (9,998/10,000) can fit at least two with one unconstrained delay. These calculations are about compatibility. They are not tests of a three-whale response.

**How fragile is the fixed-delay assumption?** Require both wins on 2 March and any four on 31 March. Let each pair have its own value of s. Minimize its range across those pairs or minimize the largest rate of change between observations. These minima can use different placements. Values below are rounded.

| Constraint | Minimum span on 2 March | Minimum rate on 2 March | Infimum span on 31 March | Infimum rate on 31 March |
| --- | ---: | ---: | ---: | ---: |
| No distance bounds | 1.755 ms | 0.118 ms/s | 11.130 ms | 2.198 ms/s |
| T within 5 m of A, no restriction on A–B separation | 8.902 ms | 0.597 ms/s | 31.900 ms | 4.334 ms/s |
| A and B within 10 m of each other | Impossible | Impossible | Impossible | Impossible |

The small unconstrained 2 March span comes from shifts around **+174 ms**. T near A rules them out. At r ≤ 5 m, a common shift plus independent rigid timing errors in each pair would need at least ±4.45 ms on 2 March and more than ±15.95 ms on 31 March. The latter span and rate are open limits. This holds internal gaps fixed. It differs from independent perturbations of each click at the recorder. Changing individual marks, changing the source assignment or letting the geometry vary within a coda can invalidate this calculation. Lag rates are not swimming speeds.

## Independent calculations

The signed lag is restricted to magnitude below 150 ms. In each signed 50 ms bin, the midpoint score is linear between collision, overlap, gap and midpoint boundaries. Split the real line at those boundaries. Compare each segment with every eligible segment translated by a multiple of 0.25 ms, splitting again where the strict improvement above 10⁻¹⁰ changes truth. Count better and eligible placements separately at isolated points and on open intervals using exact rational arithmetic. Keep at least 25 choices and fewer than a tenth better. These steps determine every winning interval. An independent 50 µs grid comparison using [the reciprocal-tag code](paths.py) agreed at 226,221 eligible offsets. The [small checker](verify.py) separately recomputed ranks at the observed delays and selected endpoints.

For the short sequences, [the first calculation](sequence.py) counts how many intervals intersect. For movement, propagate reachable intervals for each possible number of wins, expanding by the allowed rate times elapsed time, intersecting with the applicable bound and then with each new winning set. [The other calculation](tolerance.py) tries every required subset and interval choice, minimizing the largest pairwise gap in milliseconds or divided by elapsed time. The [argument for sufficiency](tolerance-plan.md) handles open endpoints. The two methods agree at the estimated boundaries and one nanosecond or nanosecond per second on either side. The stationary maxima also agree on a separate 50 µs grid. We checked 199 edge and interior evaluations with the direct rational rank calculation, including both timings of the disputed example. The investigation reused one analyst and the same annotated observations.

These checks explain **why measuring arrivals at C matters**. With little freedom the fixed-delay explanation fails, and with ample freedom even arbitrary placements can be made to pass. Neither outcome tells us what a particular whale actually heard or did.
