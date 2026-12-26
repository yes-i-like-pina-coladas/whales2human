# Can measurement error make a large change look negligible?

25 December 2026 · after [first simulations](power-plan.md). The high-calling and high-loss simulations sometimes put the intervals inside ±.20 with a genuine .20 difference *before* measurement. The first intervals concern recorded labels. Keep them. Check the following additional qualification before reporting a rule-out.

## Error calculation

In these synthetic matched sets a form flip of probability f multiplies a binary difference by 1−2f. Exchanging the near label with a random one of two equal controls with probability s leaves a fraction 1−s of the original near probability in the recorded near arm, while s/2 of the recorded values in each control come from the original near arm. The multiplier is 1−1.5s, making the net multiplier

    r = (1−2f)(1−1.5s).

For an equally likely independent call in each arm within a group, requiring both to call and retaining complete sets preserves these proportions. This also applies to the change from pre to post when errors have the same probabilities. The argument assumes known, homogeneous symmetric error, arm-independent response and loss, equal control probabilities and complete independence of error from form and call. It does not generally apply to recruitment, disputed sources or unknown selection. No adjustment of the field labels. The acoustic checks establish no error rates for these data.

## Planned check

Replay the identical draws, seeds, estimators and unsupported rule for every scenario from the original simulation. In addition to the prior interval containment tests, require all the same intervals strictly inside ±.20r or ±.10r. Use f=.05, s=.05 except in loss (f=.10, s=.15). Retain recruitment as a stress check only. Also ask how often ordinary detection and unadjusted containment of ±.20 occurred together. Give both Monte Carlo limits as before for adjusted containment. A useful negative test for a 20-point latent *predictive* change should pass at zero ≥80% and at the ±.20 boundary ≤5% (same respective lower and upper Monte Carlo limits) for both directions and all larger sizes tested. Likewise at 10 points if supported. The conjunction of several intervals does not turn them into simultaneous intervals for estimation. Only call this a simulation-specific rule. Reproduce the original count columns exactly. Check numerically on a separate enumerated probability tree with error rates 0, .05 and .10 for f and 0, .05, .15 for s, d=0 and ±.20, baseline .4, .5 or .6. Validate the factor for both controls.

An intervention would need its own evidence on treatment assignment and delivery. Define eligibility and observation boundaries by a *common* pre-assignment timeline. Keep early responses, failures of delivery and missing observation as distinct outcomes. Conditioning on no response during the calls, on who answered, or on cues completing as emitted can undo random assignment. The label analysis has these limitations. The simulation tests a predictive association after data selection.
