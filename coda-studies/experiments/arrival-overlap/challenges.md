# Final diagnostic checks after 10706e4

The 20 offsets gave mean opening gains of +0.496 and +0.131 falling
to −0.026 and −0.034 after adding a click after a pause. The joint
rhythm fit improved prediction of B's first gap by 4.28% and 9.84%
but lost to copying B's previous gap. Follow-ups are exploratory.

* Count actual disagreements of the 0.6 s flag and the onset flag.
Include the residual information diagnostic on the original clock.
* Test whether the apparent gains on first gaps need the correct
alignment. Anchor the target to repeating the previous log gap and
fit only the residual, with the same features and ridge. Compare the
gain over the separate feature model to 999 replacements, seed 22012.
For each replacement sample one of the eligible 1 ms relative shifts
uniformly per overlap. Recompute the three joint features, leaving all
individual rhythm features, onset lag, overlap duration, and outcomes
at their actual values. Refit on training only. This feature substitution
is a diagnostic and may create inconsistencies with unshifted summaries.
Require improvement over pure repetition and at least 5% over the separate
model and above 95% of draws on both evaluation panels. Check the original
unanchored model too. Treat date reuse and dependence as limitations.
* Measure whether the gap-centre test detects artificial interlocking.
For each actual pair sample a uniformly permitted shift, or force the
best alignment on a random 25% of pairs with independent selection.
Use 5000 draws per panel, seed 22013. Report mean and central 95% of
the date-weighted scores, and how often the nominal .05 target clears.
Simulated sensitivity is specific to these mechanisms. This is not a
claim that the spacing of real whale calls is randomly assigned.

## Deterministic limit after assessing sensitivity

The .05 threshold often misses a simulated 25% of optimally aligned pairs.
Independently count a stricter, falsifiable descriptive claim without relying
on that threshold or a random rest: in most scored overlaps, is the observed
fit in the best tenth of the permitted shifts? Count ties in favour of
assembly (strictly better positions fewer than 10% of the total). Include
a generous check granting the best alignment within 2 ms of the observation
before ranking. Also count this on #914's two-direction subset. The counts
give a sample ceiling for this explicit rule only. Conditions on candidate
shifts, correct timestamps and inferences about annotation remain. Rank
and tolerance chosen after looking at other results.
