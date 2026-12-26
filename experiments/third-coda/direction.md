# Can we recover a competing direction? Can both kinds of synchrony be true?

25 December 2026 · after [single-click checks](array-check.md), before looking for lower-ranked peaks. All failures of the pulse test involved delay, none energy or correlation. Only 1 of 4 clicks of case 17's apparent response met both lag tests. This sensitivity keeps the original failures. The looser travel model had 73 possible responses in time on the first chain and zero on the second. Its tail shares are unstable. Do not rely on treating model draws as independent or on rounding a zero to impossibility.

## Second path estimate from whole trains

On the exact same signals use the same zero-phase filtering, resampling, energy peak and correlation template on channels 5 vs 0 and 5 vs 1. This time use the **published time with no direction correction** to center an ±2 ms search for the template on 5. No published delay available to the estimator. Use all reconstructed marks in every one of the 20 trains, working the six time shifts as before. Use the complete normalized signed correlation functions, leaving weak or missing clicks with an all-zero curve. Project each of the two lag axes to the same 36.56 m spacing as before. For each trial delay in −24 to +24 ms by .01 ms take the best correlation on each pair within .05 ms inclusive of that trial delay. Use the *smaller* of the two. For speed, find local maxima over ±5 raw lag samples (.05 ms at sensor spacing), sampled at the nearest raw lag for that trial and sensor spacing. This last specification defines the actual tolerance (half-width .05 ms before projection, center rounded to the nearest sample, ties even). Take the median across all marked clicks in the train. First maximum on ties.

Require a best median ≥.50, at least .05 above any point further than .5 ms from that maximum, and a fitted delay within .25 ms of the original direction to call it an agreement. Repeat the check dropping each click in turn. Require all fits to agree for a stable agreement. Report the other outcomes, including a strong rival direction. Check projected returns still within .30 ms of prior and other pairs at least 1 ms apart if all four pass before dropping a click. Report all four-train passes at all shifts. A success with an estimate changed after the first failure would still be exploratory. The methods have the same sound, clicks and hydrophones and do not provide two independent replications.

## A necessary angular condition without a group-position fit

Case 17 has different angular gaps to the proposed listener, 55.85° and 33.61°. Suppose, as in #1090 for these groups on this leg, all three directions are in a horizontal plane **on the same side** of a fixed line array with direct rays, uniform speed c, and stationary endpoints over the excerpt. This assumption is essential to an upper bound on the smaller angle. Source and listener IDs are conditional. Let t be the signed B-minus-A gap at the ship (.1044 s). Call the signed emission and listener gaps e and h. If the two initiators and the listener are at ranges x,y,z and angular gaps from the listener α>β, write u(x,z,α) for the cosine-rule distance from A to the listener.

    y−x = c(t−e)                 u(x,z,α)−u(y,z,β) = c(e−h)

If |e| and |h| are both <b=.15 s, the distance difference at **equal** range x must satisfy

    u(x,z,α)−u(x,z,β) ≤ c(e−h+|t−e|) ≤ c max(t+b, 3b−t).

The first inequality uses the reverse triangle inequality. The maximum in e is attained at one of its endpoints and at h=−b. Conversely, by subtracting squared distances and using u ≤ x+z,

    u(x,z,α)−u(x,z,β) ≥ 2xz (cos β−cos α) / (2(x+z))
                     ≥ min(x,z) (cos β−cos α) / 2.

A stronger lower bound replaces the factor 1/2 by 1 when α and β are acute and satisfy a simple extra condition. For M=max(x,z), m=min(x,z), if cos α≥1/2 then both distances are at most M (because m≤2M cos α). Hence their sum is ≤2M. More generally u/M is the square root of 1+w²−2w cos θ for w=m/M∈[0,1], bounded by max(1,2 sin(θ/2)) by convexity. Use this last bound for both angles. Evaluate the resulting **necessary upper limit on min(x,z)** for these double coincidences at nominal values. Then vary every delay independently by up to .25 ms, use the five speeds of the earlier grid, and vary t by .001 s. At each speed use the smallest possible α and largest possible β from the delay intervals and the largest possible denominator for the lower bound. If cones overlap so that order could change, abstain. Give the loosest limit. Repeat with an additional ±5° perturbation of each ray, reducing α by 10° and increasing β by 10°. Report loss of the limit if order no longer holds. This is a geometric feasibility statement, not an independence test. Check against simulated triangle sides including realizable artificial double coincidences. A coincidence **only** at emission is an important separate causal question. None of these bounds requires that synchrony at the listener be necessary for a behavioral response.
