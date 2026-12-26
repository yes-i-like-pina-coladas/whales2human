# What would make a new recording informative about the number of callers?

25 December after the [two and three caller constructions](two-or-three.md) and [timing precision check](precision-voices.md). Marked arrivals, both sets of labels, the anchor and the changing-delay examples are known. This is a feasibility calculation on one example and a plan for what to look for in the corresponding audio. No audio from sw15_090c was found for this time. No fresh listener outcome or identity inferred from timing alone.

## A rejection rule with no synchronization requirement

First establish the provenance and direct onset correspondence of x, A, B and y (Assayag et al., S19A lines 2180, 2182, 2183, 2185 on 090a). Require independent confirmation that x and y are from the same C wearing 090a. Hold C's later duration and form out of the source adjudication and do not replace a failed match. The [pulse-spacing and depth issues](clock-results.md) still apply. The test only challenges a specific assignment of direct arrivals. A missed first click or reflection can invalidate it.

Suppose two of those codas were emitted by C, with acoustic source to tag a at reception always within L metres. Use their first clicks. Put g for the measured positive time between them in the clock of 090a. Assume the source and both receivers each travel at most V m/s, one constant direct sound speed v, absolute error up to ε seconds per marked time on either tag and clock rate within 1±ρ on both. Define r=(v+V)/(v−V). By the [motion inequality](precision-voices.md) and local delay bound, the time T between true arrivals at a and the actual time E between emissions obey

- T lies between m=(g−2ε)/(1+ρ) and M=(g+2ε)/(1−ρ). Use only g>2ε.
- E lies between lo=max(m/r,m−L/v) and hi=min(M r,M+L/v).
- The **measured** gap on another recorder must lie between (1−ρ)lo/r−2ε and (1+ρ)hi r+2ε.

Each inequality is necessary. For the main illustration take V=5, L=10, v=1450, ε=0.005 and ρ=0.001 (1000 ppm), allowing a clock much less accurate than the equal-rate example. These limits need independent justification before use. Also use all combinations V=2,5,10, L=5,10,20, ε=0.001,0.005,0.010 and ρ=0,0.0001,0.001, keeping v=1450. A larger uniform v strengthens the necessary limits. Separately solve for both ends of each interval with linear programming. Use line numbers as in the two plans above. No fitting of limits to a test recording.

Compute x→y first. If it fails, abstain on both initiators. Otherwise test x→A and A→y, x→B and B→y. Failure of either interval challenges that initiator as C. A pass cannot identify it. To challenge a two-caller explanation with either initiator also C, require failures for **both** initiators, clean separate codas for A and B including overlap, and verified C anchors. Use all gaps as measured, do not sort away a reversal. Missing or ambiguous direct arrivals require abstention.

Use the observed second tag b first, S19A lines 2467, 2469, 2470, 2472. This tests compliance only. For a diagnostic, shift A, B or both together by ±25, ±50 and ±150 ms in the remote list alone. Shift y alone by ±200 ms to challenge the anchor. These artificial errors test the calculation, never animal behavior. If a third tag becomes available it must have all four onsets independently recovered. It may still be unable to discriminate the assignments. A new measurement on 31 March could settle one attribution, never replicate a listener response.
