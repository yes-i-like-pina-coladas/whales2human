# Does a change among callers imply a change of choice?

25 December 2026 · analytical check after observing the counts, independent of the acoustics. This distinction applies even to a randomized comparison with perfect identification of all three animals and complete follow-up. Those assumptions do **not** hold on the current recordings.

Let a unit be one eligible opportunity for a particular C with the **same prior circumstances**. In each of two possible timing conditions 0 and 1, Y is the next coda in a fixed window (F for five, O for other, ∅ for no call). Suppose the full marginal law in each condition is known. Write q for probability of calling, f for probability of a five (unconditional), o=q−f. Subscripts denote condition.

**What a common call forecast fixes.** If the two forecasts have the same q̂, their three probabilities are q̂p, q̂(1−p), 1−q̂ for the model's conditional five probability p. On F or O subtracting the two negative log likelihoods cancels −log q̂. On ∅ it gives zero. This removes any reward for forecasting whether C calls. It does not force the same opportunities to supply the calls in both conditions. Prediction and causal attribution are different questions.

## Constructive counterexamples

Imagine ten equally likely opportunities. In both of these worlds, staggered gives two F and three O, joint gives three F and two O. Five calls in each, the same history, the same positive predictive gain from knowing the timing, the same negative control behavior.

| Number of opportunities | World with a form change | World with only selection |
| --- | --- | --- |
| 2 | F in both conditions | F in both conditions |
| 2 | O in both conditions | O in both conditions |
| 1 | O when staggered, F when joint | O when staggered, quiet when joint |
| 1 | quiet in both | quiet when staggered, F when joint |
| 4 | quiet in both | quiet in both |

In the first world, one in five opportunities that would produce a coda either way switches form. In the second, **none** switches. Even perfect random assignment cannot distinguish these two worlds from these margins alone. The units could all be moments in the life of the same whale. The two tables can hold inside every observed stratum, so matching and a fixed q̂ do not remove the ambiguity. On observational data even the association could instead arise from a common trigger.

[The executable check](identification.py) also constructs examples with exactly the observed **annotation** proportions. That thought experiment artificially treats all unlisted returns as ∅ and independent random assignments, assumptions which deliberately give the data more information than they have. The examples are probability tables, not additional recordings.

## Sharp bounds when the margins really are known

Let a be the fraction of opportunities in which C would call both ways. By intersection bounds

    max(0, q₀ + q₁ − 1) ≤ a ≤ min(q₀, q₁).

For a fixed a > 0 the amount of F among these always-calling opportunities, expressed as a fraction of all opportunities, can be anywhere in

    Lⱼ = max(0, a − oⱼ)  to  Uⱼ = min(fⱼ, a).

At most qⱼ−a calls can be outside the intersection. This gives both endpoints. Within it the net change in five probability is between (L₁−U₀)/a and (U₁−L₀)/a. The endpoints are attainable. Choose the respective amounts inside the intersection, pair the two binary response lists arbitrarily there and assign remaining marginals to the corresponding one-condition callers. As a increases each Lⱼ/a increases weakly and Uⱼ/a decreases weakly. Thus the widest interval uses the smallest feasible a, or the right-hand limit at zero. A zero lower limit on a also permits **no shared callers at all**, in which case that causal contrast is undefined.

Even without knowing a, the minimum fraction of **all** opportunities required to switch directly between F and O is

    max(0, f₁ + o₀ − 1, f₀ + o₁ − 1).

Each bound counts unavoidable overlap of oppositely labeled sets. At minimum a, the two intervals for F can be chosen as close as possible, then as many F and O matched as possible within the intersection. Their remaining distance is the displayed maximum. This gives a constructive proof including zero. The program checks all 3×3 tables of totals 1 through 10 against these formulas. It does not give sampling intervals for estimated margins.

With equal calling probability q and a difference d in conditional probability of F, a **strictly positive** forced-switch bound requires q(1+|d|)>1. For 20 points the boundary is 5/6. With q=.90 and probabilities .40 vs .60, at least .08 of all opportunities must switch, and the net change among always-callers is .10 to .35. With q=.50 that conclusion vanishes. Stratification can tighten the bound if the margins are known within reliable pre-exposure strata. To claim it on finite data one needs a simultaneous lower confidence limit above zero with independent groups and defensible assignment.

## What to collect

A randomized, independently monitored contrast can identify the effect on **the whole distribution of first responses**, including no response and early responses. Holding the analysis window fixed on the common trial clock avoids giving a longer opportunity for a response to begin in one condition. To target what the same C would have chosen, report the bounds as well. If the joint target is the form alone, one promising setting is a pre-identified listener already very likely to call soon in either condition, chosen from prior information only. Do not select it by whether it actually answers, or drop early responses after treatment. Confirm the high response rate in each arm. Prespecify handling of carryover and loss. Any field intervention requires ethical, regulatory and specialist review. No intervention is proposed for unsupervised use.
