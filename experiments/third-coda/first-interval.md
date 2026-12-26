# Can C adjust the next click while making the coda?

[Early exchanges](three-way-results.md) · [Before either ending](credit-results.md#both-openings-before-c-and-both-endings-after-c) · [Midpoint plan](first-interval-plan.md) · [All fixed weights](first-weight.md) · [Sensitivity plan](weight-limits.md) · [Rebuild](#reproduce)

**There is time for a change in one particularly suggestive exchange. The recorded timing does not establish one.** C started after only one click from B, so B’s first interval could not yet be measured from the incoming clicks. B’s second click would arrive during C’s first interval with at least 194 ms to spare. The two gaps look almost identical. This match depends on who made a disputed click. Predicting C’s second click from a fixed mixture of both starters’ first intervals failed the proposed 10 ms improvement test.

This follow-up was prompted by six known cases, including the small mismatches on 558 and 582. I specified the midpoint comparison after seeing those and the [main results](returns.md). I specified a bound on all fixed mixtures after seeing the midpoint loss. These are exploratory diagnostics on previously examined observations. There are no independent validation dates for this lead.

A [subsequent path check](sound-paths.md#can-one-reflected-path-account-for-the-early-cases) shows why the direct-mark assumption matters here. If B’s second mark could be a surface reflection, its direct sound might have arrived earlier. The bound placing it after C’s opening at line 558 is then lost. The errors below still describe the marked intervals.

## Which interval was available in time?

A, B and C denote local roles on the recording. B is the later recorded starter of the pair. Numbers after letters in the text denote click positions. The following six [overlapping triples](results/triple_cases.tsv) come from 2 March 2015 before removing nearby windows. Only the first three in this table have starts less than 150 ms apart. Assume the grouping is correct and use the same [local arrival bounds](three-way-results.md#how-many-incoming-clicks-could-precede-c). The two time columns are **lower bounds**, rounded down to whole milliseconds. The first says how far B2 must be before or after C1. The second says how far B2 must be before C2. All entries use the original marks.

| A line | Timing at tag | B2 relative to C1 | Before C2 | C’s first gap minus B’s |
| --- | --- | ---: | ---: | ---: |
| 421 | Close | ≥121 ms before | ≥375 ms | +10.27 ms |
| 558 | Close | **≥124 ms after** | **≥194 ms** | **+2.72 ms** |
| 962 | Close | ≥98 ms before | ≥520 ms | −31.86 ms |
| 582 | Later overlap | ≥102 ms after | ≥119 ms | −0.85 ms |
| 1166 | Later overlap | ≥156 ms before | ≥409 ms | −4.08 ms |
| 1169 | Later overlap | ≥51 ms after | ≥148 ms | +42.50 ms |

In all six, A2 was marked earlier than B2, so the column for the most recent of both second arrivals gives the same bounds. These are timings of the incoming waves at a putative listener. They cannot establish detection, processing time or how far ahead C planned the sequence.

**Look closely at 558, 559 and 560.** At the recorder B2 is 152.9367 ms after C1 (the preliminary plan said about 154). On the local travel bounds, B2 would arrive 124.14–188.63 ms after C1 was emitted and 194.32–258.82 ms before C2 was emitted, rounded outwards. Only the first click of B could contribute to C’s opening. An influence of B's first gap on C's second click remains physically possible. Prediction from previous calls or the sound of one click is a different mechanism.

B’s first interval is 380.2367 ms. C’s is 382.9557 ms. Their difference of 2.719 ms is also the change in lag from B1 → C1 to B2 → C2. Two of A’s marks almost coincide with C2. If one of A’s marks alone is retained there, C’s first interval becomes 764.4333 ms and the mismatch becomes 384.1966 ms. Both placements preserve the order of B2 between C1 and C2. A second annotation differs on A and agrees on B and C under the original linkage rule. It is the same recording.

The even closer 0.8502 ms match in the **later-overlap control** on 582 is free of these disputes. B and C there have different codes, `4R2` and `1+1+3`. A close first interval is neither specific to joint starts nor sufficient for copying the full rhythm. Across [31 retained subsets](first-checks/intervals.txt), the order of B2 relative to C1 survives except in the 1169 case, where it can change if the opening of 1171 is dropped. B2 precedes C2 throughout. In the 1169 case the first two clicks of A need not both arrive before C2 if the second mark of A is withdrawn.

## Predicting the next click

Use the [common clock](fixed-plan.md). Hide C when pairing, restore the first C in ten seconds from A, and never replace it. Start a new clock at C1 if C first starts after B. Ask the question 200 ms into C's coda, conditional on C2 not yet appearing on the recorder. Require time for A2 and B2 to arrive at C by this point even with the stated errors. The choice of 200 ms followed inspection of the examples. The main illustration allows zero processing time. It is a forecast conditional on retrospective annotations.

Let a and b be the measured opening intervals of A and B. Compare a, b and their arithmetic mean as predictions of C’s measured first gap. Raise each prediction to the elapsed time if shorter. Score mean absolute error in milliseconds across the retained calls. Count a strict win only if the midpoint is closer than **both** other forecasts. Each panel thins its own windows. The near cases overlap and must never be added together.

| Panel and arm | Windows | C listed | C after B | Still waiting at 200 ms | Both inputs in time | Error A | Error B | Error mean | Strict wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Staggered panel, close | 23 | 8 | 7 | 6 | 6 | 130.97 | 72.02 | 103.09 | 0/6 |
| Staggered panel, staggered | 28 | 12 | 7 | 6 | 6 | 130.06 | 64.40 | 105.83 | 1/6 |
| Overlap panel, close | 21 | 7 | 6 | 5 | 5 | 120.77 | 80.05 | 108.70 | 0/5 |
| Overlap panel, later | 30 | 11 | 8 | 7 | 7 | 113.35 | 42.67 | 70.93 | 0/7 |

The 10 ms scale for a useful improvement is twice the assumed 5 ms marking allowance. It has no established biological significance. A directionally convincing result would need gains against both starters, C's own history when observed, both controls and multiple dates. Only one date had cases on both sides of either panel. These results cannot establish that B directs C. Even a small effect of A is compatible with them.

- **C’s history.** On the three close cases with a previous C in the same scene within ten seconds of A in the staggered panel, errors are 53.39 ms using C’s previous gap, 80.27 using B and 109.73 using the mean. On the two in the overlap panel these are 58.96, 104.47 and 127.06. Predicting the *earlier* C gap in the first subset, the mean even saves 10.07 ms versus B. These are too few cases to separate shared rhythms from individual adjustment.
- **Immediate replies.** The three immediate close cases in the staggered panel have only 14.16 ms mean error using B, but all are from one disputed block. The mean gives 68.30 ms. The two immediate close cases retained against later overlap reuse two of the three. On the same-date subset in the staggered panel, B gives 27.17 ms and the mean gives 73.79 ms.
- **Exclusions.** Leaving out the two noticed matches gives 85.88 vs 108.36 ms for B and mean on the five remaining close cases in the staggered panel, 99.38 vs 116.68 on four in the overlap panel. Removing any call with a contested opening mark within 2 ms gives the same close subsets. If C2 must still be ahead on the emission clock even with uncertainty, the first near row loses one case and gives 73.18 vs 105.66 ms.
- **Timing matters.** With 100 ms processing time required at the 200 ms landmark, the mean still loses to B on both near panels. At C’s onset with zero processing time the mean saves 9.55 and 11.59 ms over A and B on one set of six. In the other set of five it loses 9.93 ms to A. These are different selections. The first excludes 558, adds the 40.83 ms C gap on 394 and removes the elapsed-time floor. Do not select the better time in hindsight.

## Could any fixed weighting have worked?

Allow even a weight chosen on the very calls it predicts. For every number w between zero and one predict `max(200, w × a + (1 − w) × b)`. The absolute error for one response changes slope only when the unfloored prediction reaches 200 ms or the observed value. So the smallest possible mean error occurs at an endpoint or one of these crossings. [Exact rational calculation](first_weight.py) covers the continuum. An [independent calculation](verify_first.py) integrates the slopes and checks 100,001 evenly spaced weights.

| Close starts at 200 ms | Best fraction on A | Best error | Most saved vs B | Error if even allowed to choose separately for every example |
| --- | ---: | ---: | ---: | ---: |
| Selected against staggered | 6.48% | 70.51 ms | **1.51 ms** | 45.00 ms |
| Selected against later overlap | 0% | 80.05 ms | **0.00 ms** | 54.00 ms |

Thus **no fixed average of those two measured intervals could have saved 10 ms over each starter here**, even with hindsight. This is a finite-sample statement about this forecast, loss, landmark and selected recordings. At the onset landmark one panel could save 10.72 ms over the better input, while the other can save only 6.48 ms. A response that changes the weights by context or uses a different feature is outside the bound.

### Does the conclusion depend on the exact shared marks?

On the common clock the [joint assignment check](credit-results.md) preserves the selected rows and before/after status throughout the tested near versus staggered panel. For the seven post-B near cases, allow the contested marks on these rows to be missing independently and retain the original roster. Across all **32** subsets at 2 ms and **8,192** at 10 ms, the same six qualify at 200 ms. These are enlarged sets that cover all the proposed assignments, including some impossible combinations. They do not model omissions elsewhere.

At 2 ms only C2 on 560 can change the first two positions. Even the shortest possible C gap there exceeds both input gaps, so an increase adds the same amount of error to *every* weight. The best gain over B remains 1.51 ms. At 10 ms the second click of 2171 can also change. The most favorable possible gain increases to **3.35 ms**, still below 10. [All resulting first-two-click combinations](first-checks/limits.txt) · [Calculation](weight_limits.py) · [Independent check](verify_limits.py). These are bounds under specific mark changes. They cannot limit any actual whale's behavior.

## Reproduce

Use the [quick inputs](README.md#independent-count-with-python-alone). Review [sources and terms](sources.md) first. The first two comparisons use Python’s standard library. The last two checks require the [full Python environment](README.md#full-reconstruction), using the same two input files.

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --quick --references
T="$D/S19A/dswp-2014-2016-retagged-maor-2025.csv"
M=../behaviour-labels/deployments.csv
python3 -S first_interval.py "$T" "$M" | diff -u first-checks/intervals.txt -
python3 -S weight_limits.py "$T" "$M" | diff -u first-checks/limits.txt -
python3 verify_first.py "$D"
python3 verify_limits.py "$D"
```

In [the interval output](first-checks/intervals.txt), `CASE` lists 28 post-B answers counting reuse in the two panels. `FLOW` gives the successive counts, `MAE` the mean absolute errors and savings, `WEIGHT` the hindsight limits, `EARLY` the six cases and their retained subsets. In `EARLY`, positive bounds mean earlier arrival of the indicated sound than C's click. `NA` means unavailable. The `prior` error is given only for sets entirely covered by C history. `elapsed` and `lag` are milliseconds into C and processing time. In the [limits output](first-checks/limits.txt), `560.1.3` means that clicks 1 and 3 of 560 form the revised first interval. `gain_both` is the smaller saving over the two single forecasts. See [the plan](first-interval-plan.md) for all subsets and their use. All programs were written by the same analyst.
