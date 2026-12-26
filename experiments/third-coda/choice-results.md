# Can we distinguish a changed coda from a different set of callers?

[Question](../../theories/current/third-coda.md) · [Observations](returns.md) · [Binary derivation](identification.md) · [Multiple codes](choice-plan.md) · [Both controls](joint-plan.md)

**Yes in principle, only with much better evidence.** The assumptions in the calculations below are deliberately stronger than those available for the recordings. A prediction, a preference among animals that called and a change of choice by the same C are three distinct targets. Only the first two are observable here, and even they concern uncertain labels. The following are mathematical examples and design checks. We performed no animal experiment.

## Why the same numbers can mean opposite things

Imagine ten equally likely opportunities under either timing. Five responses each time. The number of five-click calls goes from two to three. Perhaps one responder changed from another coda to five. Alternatively, one responder using another coda fell silent and a previously silent one gave five. **No one who would call in both conditions has to change.** A forecaster can improve by the same amount in either case.

[Three more constructions](results/worlds.tsv) exactly reproduce the proportions 4/19 five and 1/19 other versus 3/20 five and 2/20 other, pretending every unlisted is quiet. These are probability tables with a common denominator of 380, not 380 observations. Among those who would call either way the change can be +20 points, zero or even −100 points. The fraction who would call under both conditions could itself be [zero](results/bounds.tsv). In the actual data absence of a label is unresolved and the conditions were never randomized.

## What ten answers can detect

The [predeclared concern](plan.md#what-could-this-study-detect) was an absolute 20-point difference in the chance of a five-click form, checking 10 as well. A benefit or a cost could matter. Treating the five plus five as fully identified independent responses is already optimistic.

| Symmetric alternative against known 50% in both arms | Optimal detection at 5 + 5 | First equal size for 80% detection per this model |
| --- | ---: | ---: |
| 40% versus 60%, either direction | 9.07% | 97 per arm |
| 45% versus 55%, either direction | 5.99% | 392 per arm |

This [exact calculation](results/information.tsv) is the likelihood-ratio test for equal weights on the two directions with a randomized boundary for 5% size. It does not bound other behaviors or constitute a sample target for a field study. On the [actual pattern of opportunities](results/small_plants.tsv), with a null difference, group variation, extra 20% loss and 5% label errors, 3,173/5,000 draws give a raw absolute gap of at least 20 points. With a planted +20 points it is 3,345/5,000. Every draw fails the group support rule under both. No replacement of ten answers can supply the missing independent comparisons.

## Forecasting in a hypothetical matched sample

The [simulation](power-plan.md) uses ten sets per independent group, each set comprising near, staggered and later overlap. Calling is 60% ±10 points by group, 10% of windows lost independently with the entire affected set dropped, 5% form errors, and timing exchanged in 5% of sets. The decision requires both log-score comparisons, both incidence and before/after checks, and refitting without the largest group. The predictor uses the generating model’s known history probabilities. This is a favorable design calibration for a future simple learner, not power for a fitted animal study.

| Independent groups | Planted +20 | Planted −20 | +20 with sparse responses | +20 with higher loss and error |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 44.68% | 47.08% | 0.18% | 1.88% |
| 256 | 91.52% | 92.60% | 11.36% | 23.58% |
| 512 | 99.90% | 99.90% | 48.18% | 80.38% |

Of 5,000 [draws per scenario](results/future.tsv) at 256, passes for null, pre-existing difference and recruitment alone were 0, 1 and 0 respectively. The 95% Monte Carlo intervals for the two standard 20-point effects were 90.71–92.28% and 91.84–93.31%. At 90% ±5 points calling, 128 groups already give 94.40% and 95.32%. No standard size tested reaches 80% for 10 points. Real sample design requires development measurements of availability, assignment error, background rhythms, repeated whales and dependence.

**What would exclude a large predictive difference?** A failed detection is insufficient. We required all the specified incidence and change intervals to fit inside the target margin before and after the dominant group deletion. In the simulated symmetric model the measurement errors multiply a contrast by `(1−2f)(1−1.5s)`, or 0.8325 for the standard form flip f and timing swap s. A true 20 points can look like 16.65. With 512 groups and high calling, a real +20 is inside all the raw ±20 intervals in 1,116/5,000 trials. Using correspondingly narrower margins gives only 2/5,000. At zero effect in the standard case, 4,299/5,000 meet the adjusted containment test at 256. See the [post-simulation correction](errors.md) and [full results](results/error_bounds.tsv). These rely on known homogeneous independent error and comparable calling and loss. They cannot correct our observations.

## A sharp bound for any number of coda types

Suppose timing could be assigned independently of the opportunity’s potential responses. Fix C, history, the candidate forms, start of the response clock and horizon before assignment. For each timing measure **absolute fractions of all opportunities** by first verified coda code. Call the two lists a and b. Let A and B be their sums plus their respective unknown fractions, so verified quiet is excluded. Assume any verified code and quiet are correct. A missing value can be any code or quiet. There must be at least two codes.

The smallest and largest possible fractions of all opportunities where C would produce *different codes* under the two conditions are

    L = max(0, Σₖ max(aₖ, bₖ) − 1)
    U = min(A, B, A+B − maxₖ(aₖ+bₖ)).

For L, set all unknowns to quiet. Pair identical codes up to each minimum. Residual codes on the two sides are disjoint. Pair these with quiet where possible and the unavoidable remainder switches. Equivalently, for any set of codes S, a(S) plus b(outside S) can exceed one only through genuine switches. The best S includes the codes more common under a. These arguments give the same number.

For U, match as much mass as possible in a bipartite graph. Two different codes can connect, a quiet node cannot, and an unknown can connect to any non-quiet partner by taking a different code. The capacity of a cut is bounded below by the least of the three displayed terms. A subset of rows including two distinct codes or a wildcard reaches all B. Rows of a single code k reach B−bₖ. An empty subset costs A. These cuts attain the minimum by max flow. Unmatched mass can be completed arbitrarily. This proves sharpness for a fixed alphabet and no further restrictions on the coupling.

[Every small observed table](results/type_proof.tsv) with two or three codes, unknown and quiet up to five opportunities was checked, **162,853 tables**. We also [solved independent linear programs](test_choice.py) for larger alphabets. Substituting the literal primary label margins as if they were exact population probabilities gives [0–100%](results/type_limits.tsv) when unlisted is unresolved. Even if all unlisted were known quiet, the range is 0–15.26% of **all opportunities**. Neither is a confidence interval or a causal estimate. The sign of a net change **among callers under both timings** is a separate matter, covered by the [binary proof](identification.md).

### A useful feasibility target

For two response classes, equal probability q of calling and difference d in conditional probability of the chosen class, **L = max(0, q(1 + |d|) − 1)** with complete observation. For a 20-point difference, a positive forced fraction needs q above 5/6. If q is 90% and the two probabilities are 40% and 60%, at least 8% of *all* opportunities must change code under these assumptions. With only 60% calling, even perfect marginal knowledge allows zero switches. Unknown outcomes can only weaken this guarantee. Preselect likely responders using earlier behavior, measure actual coverage and keep every randomized trial. Do not select on later calling.

## An exact test allowing arbitrary recruitment

In a prospective study with proper independent random assignment, freeze a rule that guesses the timing arm **from C’s first form and pre-assignment context only**. A fixed partition of codes is sufficient. The rule must give the same guess for the same form and context under either arm. It can be established on other encounters. No access to actual timing, subsequent callers, or outcome-dependent tuning. Give one win for a verified correct guess, zero for all else including missing, quiet, late or disputed. Errors that can turn an unknown or wrong answer into a win require a bound.

With one independent fair coin per opportunity and no interference, if nobody who would call both ways changes form, each opportunity can win under at most one assignment. Conditional on potential outcomes, the win count is bounded above in distribution by Binomial(n, 1/2), even with timing-dependent calling and arbitrary missingness. The upper tail is an exact conservative test. With at most k genuine switchers use k + Binomial(n−k, 1/2) instead. Invert for [a lower limit](choice.py) and first subtract any justified deterministic ceiling on false wins. This controls the claim about assigned conditions only. Delivery, distinct callers, actual paths and equality of everything except intended timing still matter.

Test separately versus staggered and later overlap, requiring both to pass at .05 for a conjunction. Use .025 per comparison for simultaneous lower confidence limits. [Assignment checks](results/assignment_check.tsv) enumerate all small patterns including inflated scores. With independent pools, correctly oriented 20-point effects, 90% calling and perfect observation, the first [tested size](results/assignment_sizes.tsv) sustaining 80% joint power is 2,048 trials **per comparison**. At 5% missing it rises to 16,384. At 80% calling and 20 points even with no loss, correct prediction is only 48% of all trials and the bound can be zero. At 100% calling and no loss the first tested size is 256. These [synthetic examples](results/assignment_power.tsv) use powers of two, assume one opportunity per independent group and are **not a recommendation to expose animals**.

## A different answer from both alternatives on the same occasion

Separate successful tests can involve disjoint opportunities. Assume complete coverage and two codes F and O. In the following each three-letter sequence describes the potential reply under near, staggered and later overlap respectively.

| Hypothetical population | FFF | FFO | FOF | FOO | OOO | Same opportunity changes versus both |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Different opportunities | 2 | 2 | 2 | 0 | 4 | 0 |
| Same opportunities | 4 | 0 | 0 | 2 | 4 | 2 |

In both cases [the three F counts are 6, 4 and 4](results/joint_worlds.tsv). Even infinite data with these marginal rates could not tell the two worlds apart.

Let a, b and c denote unconditional verified code masses in the three arms. The sharp fraction guaranteed to reply under all three with a near code different from both controls is

    max(0, Σₖ max(0, aₖ−bₖ−cₖ) − (1−Σₖ bₖ) − (1−Σₖ cₖ)).

For each near code, shield as much mass as possible with the same code in either control, using disjoint positions until that near mass is exhausted. Each control can also shield any remaining positions with its quiet or unknown outcomes. Complete the control lists independently. Remaining exposed positions have no same-code or quiet option. Equivalently maximize a(S) + b(outside S) + c(outside S) − 2 with a floor at zero. This also proves a lower bound for every coupling. [1,155,759 small tables](results/joint_proof.tsv) agree, with [linear-program checks](test_choice.py) as above. The observed joint panel [forces zero](results/joint_limits.tsv) in this illustration.

For equally randomized three-arm trials guess near versus either control. Under no common switches at most two of three assignments can win. The exact [upper tail](results/joint_assignment.tsv) now uses 2/3. In a hypothetical fully calling and observed population, 80% versus 20% and 20% forces at least 40% to switch against both. In this strong example 128 independent trials are the first [tested size](results/joint_sizes.tsv) sustaining 80% power. A rare form at 30%, 5%, 5% forces at least 20% under complete response, but with 90% calling the guarantee vanishes. Whether a common change is identifiable depends on both the shape of the response distribution and coverage.

A legitimate intervention would require scientific, animal-welfare and regulatory oversight. None was conducted. Retain all assigned trials on one predeclared clock, even early responses and delivery failures. Distinguish a changed first response in that period from cognition, intent or a change in meaning.
