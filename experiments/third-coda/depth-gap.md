# Can we remove the dependence on C's reply?

25 December, after the [two-clock assignment bound](three-wearers.md). That check excluded b and c as the two synchronous producers under its primary illustration. At 15 ms per arrival, only the first exclusion remained. There is a simpler, stronger check *if both first marks at a shallow tag are genuinely the two direct arrivals*. I expect this to improve the bound. There are several marks shared between annotated trains, so this is not assured.

## Two marks at one sensor

Use the same two onset pairs within the 31 March encounter, and no new episodes. At a particular recorder k, let tX, tY be its observed times for X and Y. X is the wearer of k, Y the wearer of 090c. Try each recorded ordering of the source labels. The recorder can be 090b (the candidate with C on 090a) or 090a (if that assignment is also in doubt). The roles are hypotheses, not a relabeling of the observations. They differ from the assumption that a nonwearer role can be an untagged animal.

With the same notation and assumptions as before, the absolute clock offset at k cancels. No information about the form, timing or identity of C is needed. A lower bound in seconds is

`s(X) − s(Y) ≥ tX − tY + max(0, p_c_min − p_k_max − 2d − e)/v_max − e/v_min − 2ε − κ`.

The deepest feasible receiver and shallowest feasible deep caller help the synchrony hypothesis. Use G around the **observed** A on the tag under test. Align 090c to that reference with −4789 s for 090a or −3340 s for 090b from the same nominal camera clocks. Round both sample ranges outward at 10 Hz. Treat incomplete or invalid windows as unusable. For the centered b variant reconstruct both b starts from the a times and the median alignment delays, always the same pressure interval. Check the ±1 s premise using tX, the local path allowance, the timing errors and the 150 ms null. Use the same primary setting and all 144 alternatives per guard as before. Report weak and strong orderings separately. Show the largest per-mark error allowing exclusion and the first tested guard losing exclusion. If tag b were itself a long distance away from the animal to which it is assigned, that is failure of the local path assumption.

For a **different source X** of unknown location, under the near null the same inequality gives a necessary lower bound on travel time to the recording tag from X, hence on direct-path length at speed at least v_min. Replace the subtracted local term by the unknown delay, solve against .150 s, and truncate below at 0. For this range statement alone we need the extra assumption that the Y emission is within ±1 s of the local marked A in its time frame. An entirely distant X does not satisfy the local timing proof. Do not treat a path-length bound as a bound on separation between the two senders.

Repeat the direct check on the primary first marks with an independent linear program, reading only first starts, clock-aligned pressure and metadata, **without reading a reply row to compute the bound**. Test the statement on known synthetic moving sources, deliberate case swaps, local time-origin changes, the conditional assumptions and the inclusivity of the 150 ms boundary. Check publicly available evidence for the 090c clock before interpreting this as more than a conditional result. No credit for reusing the same two measurements.
