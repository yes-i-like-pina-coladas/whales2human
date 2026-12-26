# Does one voice adjust the very next click during a potential overlap?

Exploratory extension after the other negative scores. Unlike
[#91](https://github.com/DenisSergeevitch/whales2human/pull/91), learn
an adjustment of either sign from a periodic representation of the
other voice, then test on the later and May dates. The previous tests
used completed calls. Here select the opportunity from the prefixes.

* Keep the initial date split, annotated roles and exclusions. For each
B look at clicks 2, 3 and 4 in order. At time t of that click, require
an A series with at least two marks by t, last interval P no longer than
500 ms and last mark after B began, between 2 ms (exclusive) and P
(inclusive) ago. Choose the most recent such mark, then lowest row.
Use the first eligible decision per B even if B has no more clicks.
No use of later A marks to select the pair or forecast. Labels and
exclusions still come from offline annotation. No assumption A continues.
* Count missing next B marks. If one exists, predict its log interval
relative to repeating B's latest gap. Baseline uses position, up to three
B log gaps padded with the first, A's last log gap and number so far
(capped at 5), plus the matching log gap of the previous B call when
already observed, otherwise repeat the latest gap and flag missing.
Include age of the last A mark in broad halves of P. Add the sine and
cosine of 2π times that age divided by P and of the projected phase
after one more B gap at B's present pace. Fit the same standardized
ridge as the return test on training dates only.
* Compare absolute log errors, equal date weights, to this baseline,
repeating B's last gap, and repeating the matching previous-call gap.
Require at least 20 scores on at least 4/4/2 dates, ≥5% gain over the
baseline and beats both repeats in both test panels. Require positive
gain after deletion of each test date. Report bootstrap and deletion
ranges and repeat with a 10 ms minimum age. As a sensitivity check add
0.10 times sine of current phase to the actual log outcome in every
panel, then refit. This constructed effect is not an animal result.
Verify choices with an independent indexing method and check that
truncating the chosen trains at t leaves features unchanged.

## Sensitivity repair after the first fit

Of 423 next marks, 54 later and 57 in May gave small opposing gains
(+0.73%, −0.37%). The ridge model lost to repeating the matching gap
in B's previous call. It failed even on the injected sinusoid. That
prevents an inference of absence from its loss.

Run a focused diagnostic on the same decisions. Predict the log departure
from the matching previous interval (same fallback), using only sine and
cosine of current phase and a constant. Estimate common coefficients by
minimum absolute deviation on all training decisions. Compare against
no adjustment and the training median departure. A phase signal must
improve over both by at least 5% on each test panel and retain positive
gain after deleting any date. Include the same 10 ms and synthetic checks.
Also project the artificial shift directly without learning it, to
distinguish a failed fit from a noisy test. No population-level inference.

## Specificity after the robust fit

The fitted sine and cosine adjustment gave small gains over a constant
median drift, 1.85% and 1.17%. The 5% threshold failed. Does correct
pairing matter at all? Condition on the learned predictor, including
its intercept, and permute the predicted phase adjustments across test
decisions among the same day and B click index. Also use a random cyclic
rotation across those decisions in recorded order. Preserve singletons.
Use 9,999 draws for each, seed 22014. Count terms that can move and
compare to replacing phase with the fitted intercept alone. Include a
stress test stratifying also on the number of A clicks so far (capped
at five). Evaluate both age guards. Give the lower-error one-sided
plus-one tails on each test panel. For specificity require better than
intercept, tails ≤0.05 on both evaluation panels for shuffle and rotation
on the primary guard. Dependence and nonexchangeability limit interpretation.
No selection of a preferred guard or revision of the 5% verdict.
