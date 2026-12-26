# Can the three tag wearers themselves be this trio?

25 December, after the [two-clock analysis](joint-clock.md). I have seen the start times at both tags and the depth windows. This idea was motivated by the striking separation. I expect the answer to be no for small timing errors, at least at the 37 ms pair. This is a post hoc, conditional physical bound on **one assignment**. It is not a new held-out prediction. The 090b labels actually give neither sender to the wearer. This checks what it would take for those labels to have missed an on-animal voice. Some calls are doubly marked on 090b. A bad first mark, the wrong voice on either tag, an incorrect depth clock, or a nondirect path may break this test.

## Assignment and timing

Let the tag on the presumed responder C be a = 090a, b = 090b on sender X, and c = 090c on sender Y. Check both X=A, Y=B and the reverse. All identities and attachments are assumptions. Use the same S01 matches for both candidates as in [the alignment check](alignment.md) and S19A for the second as a repeated measurement. Use first arrivals, and repeat with the b clock estimate based on median mark delays. No swapping recordings. For a trio of these **specific wearers**, can both sent onsets be less than 150 ms apart?

Write t(k,i) = s(i) + T(k,i) + offset(k) + error(k,i) for a marked first arrival of call i at k. s is its emission time and T its travel time. The absolute offsets cancel from

`D = [t(b,X) − t(b,C)] + [t(a,C) − t(a,Y)]`.

For direct paths and an error of at most ε per arrival, with total error in elapsed times from clock drift at most κ more, a lower bound is

`s(X) − s(Y) ≥ D + T(a,Y) − 2e/v_min − 4ε − κ`.

This uses only T(b,C) ≥ 0 and T(b,X), T(a,C) ≤ e/v_min for local sources. The range e is from source at emission to the attached sensor at its own direct arrival. Clock error here is an elapsed-time error over each exchange, not the offset aligning two tags. There is no assumption of stationary whales or equal ranges. Any local path ambiguity beyond the specified errors needs separate treatment.

Assume first that s(Y) is within 1 s of the first start marked on a in its clock. At nominal c clock offset −4789 s, compute minimum depth on c and maximum depth on a over a guard G around the same A, each on its own clock. Use all finite 10 Hz samples and require they be in [−5,1300] m. Print coverage. Allow depth error d on **each** tag, including interpolation, and a source up to e metres from c at production. Then `T(a,Y) ≥ max(0, min_c − max_a − 2d − e) / v_max`. Report the two guards separately. A guard of G covers errors up to G − 1 seconds in the nominal time alignment and depth indexing. The nominal #2858 clock is provisional.

Verify the 1 s premise rather than postulating it. Without using pressure, T(a,Y) ≥ 0. If |s(X)−s(Y)| < .150, then `s(Y) ≥ t(a,Y) + D − 2e/v_min − 3ε − κ − .150` in the a clock. This follows by eliminating the local source times using b's X-to-C and a's C mark. Also `s(Y) ≤ t(a,Y)+ε`. Check these limits around A with a conservative extra κ either side. Fail closed if outside ±1 s. The receiver a at Y arrival must also be covered. No other range bound.

## Checks fixed before scoring

1. Primary illustration v_min 1450, v_max 1550 m/s, e=10 m, d=5 m, ε=5 ms, κ=5 ms, G=10 s. Distinguish the assumed envelopes from measured confidence limits. Report D, depth difference, lower bound and break-even per-mark time error individually for both assignments. An impossible case means only incompatibility with these assumptions. Also list the necessary combined arrival/drift error or required depth difference to reach the boundary and how much the result changes using the other marks. A lower bound exactly 150 ms also excludes a strictly closer start.
2. Repeat each case for G ∈ {10,30,60,120,300,600} s, ε ∈ {0,2,5,10,15,25} ms, e ∈ {5,10,20} m, d ∈ {5,20} m, κ ∈ {5,20} ms, at both [1450,1550] and [1400,1600] m/s. Keep the weakest assignment per case, and the number of grid rows passing each exclusion, never treat grid fractions as probabilities. Check the first guard at which the primary settings no longer exclude the assignment in this grid. Use a time envelope broad enough to include the largest within-train discrepancy as a separate stress check.
3. Rebuild the first-mark primary test separately from the original CSV and pressure files using exact decimal differences, both assignments, a separate indexing calculation and a constrained maximization of slack under the near null by a linear program. Stress synthetic moving-source examples, sign of all four delays and clock invariance. The calculation cannot exclude an untagged initiator. It does not interpret a tag 500 m away as an independent listener, assuming the timing of the reply or intention from audio alone.
