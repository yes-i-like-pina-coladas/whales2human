# The next recording worth scoring

Proposed design, 26 December 2026. **No new observations or validation claims.** This proposal accompanies [#3324](https://github.com/DenisSergeevitch/whales2human/pull/3324). It applies the [timing screen](experiments/coda-in-progress/opportunity-plan.md) to a concrete use case. It does not reserve any data. Freeze the final protocol before inspecting future outcomes.

## Target the point where separate explanations diverge

Look for A and B starting within 150 ms. Let C be identified independently before the first onset. C starts before either partner’s first interval is complete. A normally has the earlier second click. On this occasion B’s second click arrives first. This change in order can pull an overlap forecast in the opposite direction from both separate forecasts.

**A constructed example** places C’s second click at time zero. It translates all four input times of the synthetic screen forward by 90 ms, leaving their relative distances unchanged. This allows a check on the reaction budget. No values here are measurements from a whale.

| Recorded role | Start | Expected second arrival | Actual second arrival |
| --- | ---: | ---: | ---: |
| A | −400 ms | −150 ms | −60 ms |
| B | −380 ms | −90 ms | −180 ms |
| C | −275 ms | Not used | 0 ms |

The partner starts are 20 ms apart. Both new intervals are completed after C begins and before C2 at the recorder. Under the [direct assumptions](experiments/coda-in-progress/clock-plan.md) C2 follows their joint completion by about 24 to 89 ms. At a hypothetical 100 ms reaction threshold, C2 is too soon for a reaction to the pair of completed intervals. A later click could change. Earlier effects of the two onsets or one partner remain possible.

The time windows overlap for 90 ms in expectation and 30 ms in fact. Changing only A or only B gives 120 ms of overlap. With half weight and an own forecast of 500 ms, the predictions are 470 ms jointly, 500 ms from C, 515 ms with either single change, and 530 ms with both changes added. This is a genuine difference between forecasts even before the ending is known. A reversal alone need not create that difference.

```sh
python3 -I -S experiments/coda-in-progress/separable.py --arrivals -150 -90 -60 -180 --base 500 --floor 76
```

## Keep the future hidden

1. **Find a new encounter first.** Use continuous passive recordings with a sensor at C and independent synchronized views of both sources. Verify coverage, source separation and first arrivals. Allow an unknown source. Before opening the outcome, group repeated individuals, units and linked dates conservatively. Never split the same encounter between development and evaluation.
2. **Freeze one comparison.** Use the [same earlier histories and last-mark endpoint](experiments/coda-in-progress/tail-time.md). Predict from the nearest isolated prior C and up to three prior first intervals per partner. Keep 150 ms windows and half weight fixed. Require both intervals to become available between C1 and C2, with less than 100 ms available to use both on C2 even at the upper time bound. Reject this interpretation if echoes, unsynchronized clocks or movement make that uncertain.
3. **Check the predictions at C2.** Record every opportunity, missing reference and rejection. Preselect verified reversals with more than 15 ms minimum distance from the joint forecast to every rival after the stated partner-time allowance. This conservative design goal combines ±5 ms target uncertainty and 5 ms extra separation. It applies to a hypothetical target centered on the joint forecast under each set of inputs. It cannot certify the eventual measured response. Select the earliest qualifying example per independent group without seeing any continuation.
4. **Read C’s ending once.** Use the last same-row mark from C2 to one second later. C2 counts if there is no later detected mark. Keep interrupted attempts and competing readings. Apply the same 136 ms guard relative to the later second arrival as the original rule. Require the joint prediction to reduce absolute error by at least 5 ms against the closest of the four rivals throughout ±5 ms uncertainty on the final mark and for every defensible assignment. Count a tie, lost follow-up or ambiguous result after selection as a non-win. Do not equate any of these with confirmed silence. Separately report how the comparison changes over the validated clock and arrival bounds.
5. **Challenge the behavior claim.** Compare against out-of-time cues, earlier changes in C, comparable pace, diving phase, activity, shared rhythm and alternative sources. Include controls in which the mark is too late to matter. A timing gain without the correct temporal order or with an equally good control remains descriptive. A predictive effect on new dates would still need exogenous variation to establish causation.

## A benchmark for independent evidence

One stringent question is whether such robust wins occur in **more than half** of eligible independent groups. This is a proposed performance target. A 50% success rate is not the chance accuracy of a five-way contest. A meaningful change in some contexts could fail this strong standard.

The [planning calculation](planning.py) uses the exact binomial upper tail at 0.025 on the stated binary endpoint. It includes a null benchmark and alternatives. It is conditional on the number of eligible independent groups. It gives no estimate of effort to find them and no power estimate for a biological effect in milliseconds. One group cannot settle this criterion, however many correlated clicks it contains. The existing six exchanges all come from one date and none passes the screen.

For example, with 40 independent eligible groups the rule requires at least 27 wins. If the true probability of such a win were 75%, this rule would pass in 89.68% of equal-sized studies. If 10% of selected groups independently lost follow-up and counted as non-wins, that would fall to 57.45%. The probabilities here are hypothetical. See the [complete calculation](checks/planning.txt).

Choose a fixed sample design before opening outcomes. The calculation illustrates why the count of informative, independent groups has to come first. If natural opportunities remain rare, a documented failure to find enough such groups is the valid result.
