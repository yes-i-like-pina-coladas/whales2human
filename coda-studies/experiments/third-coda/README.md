# T02 · A third voice after two codas begin together

For full reconstruction use the [complete contributor tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26). This focused reading copy omits some sibling programs and reference tables. [Collection instructions](../../README.md).

[Read the scientific result](../../theories/current/third-coda.md) · [Check the ten returns](returns.md) · [Disputed clicks](credit-results.md) · [Predict C’s second click](first-interval.md) · [Early three-way calls](three-way-results.md) · [Limits on copying and echo checks](sound-paths.md) · [Change of pace](pace-results.md) · [Two or three callers](caller-results.md) · [Two-clock evidence](clock-results.md) · [Other recordings](receivers.md) · [Bottom recorders](floor-results.md) · [Power and causal limits](choice-results.md) · [Source credits and terms](sources.md)

**Exploratory and unresolved.** In the main Dominica comparison, five responses are listed in 19 close-start windows and five in 20 staggered windows. Four versus three have five clicks. Only one date has a listed response under both timings. None of those ten is the next turn after the pair. The [first plan](plan.md) and [implementation details](forecast-plan.md) preceded the scores. Later checks carry their own notes. All encounters were available to earlier investigations, with no sealed sample here. No field intervention.

The most useful lead is a [slower repetition of the same rhythm](pace-results.md). The strongest counterexample is that [two callers and three fit the same thirty paired marks](caller-results.md) under a direct-path model. The observed data do not establish three whales, intentional coordination or a causal response.

## Independent count with Python alone

Run in `experiments/third-coda`. The public inputs stay outside the study. Use Python 3.12 and curl. Review [the sources](sources.md) before downloading. The small check retrieves only the retagged table and the pinned attachment mask, 2,259,599 bytes together. In a checkout at the pinned base the mask is already present. The `--references` option also works in a standalone copy, adding missing project files beside this directory. The tool refuses mismatched files.

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --quick --references
python3 -I -S quick.py "$D/S19A/dswp-2014-2016-retagged-maor-2025.csv" ../behaviour-labels/deployments.csv
python3 -I -S verify.py "$D"
python3 -I -S verify_stretch.py "$D"
```

[quick.py](quick.py) is a self-contained recount. It reads only the two named CSVs, prints the ten original returns and shows the four contrasts in the [research summary](../../theories/current/third-coda.md). Expect +20, −10, −20 and 0 percentage points in order. All 180 first-C entries, including unlisted, agree across the two clocks and two controls in this check. Comparisons reuse calls.

Expected output of `verify.py` is `Verified 149 panel rows, 48 timing-arm summaries and 172 common-clock rows with Decimal.` This separate implementation uses the same specifications but no study imports. The original and common-clock sets include repeated windows across definitions and controls. They are **not** 149 listeners.

## Check what reached C in time

The same quick files suffice for the [three-way timing checks](three-way-results.md). Run from this directory after the quick retrieval.

```sh
D="$HOME/third-coda-inputs"
python3 -I -S verify_three.py "$D"
python3 -I -S verify_delivery.py "$D"
```

The first rechecks 1,066 pulse rows for 533 pairs with and without a mask, 117 opportunities, six triples, 168 trim settings, 126 reassignment settings and 120 timing rows. The second checks 367 panel rows at all six settings, 756 summaries and 432 shared-date counts. It enumerates joint extremes of the timing uncertainties. It takes the quality flags and switch labels as given. Both use the Decimal reader from `verify.py`. To rebuild with the environment below use `--only triple delivery` on both download and replay commands for the timing calculations with S01. Add `bracket` on both for pulse spacing and the S07 waveform check.

## Check disputed clicks

[Credit for a nearly simultaneous click](credit-results.md) can change the sign on 2 March. The [single](credit-checks/single.txt), [joint](credit-checks/joint.txt) and [opening margin](credit-checks/opening.txt) outputs are supplements separate from the original replay. `python3 -I -S credit_counts.py` checks all 267 joint totals and rows by counting the effects on specific lines without any downloads. [Raw-data commands](credit-results.md#reproduce) use the quick files to reselect windows on every revised timeline. The final two checks use the environment below.

## Check the next interval

The [test of both starters’ first gaps](first-interval.md) uses the same quick files. [Rebuild the two additional text files](first-interval.md#reproduce) for the interval errors, all fixed weightings and their sensitivity to shared marks. These follow-ups are separate from the 218-table replay.

## Can a starter use the other’s first interval?

The [location-free test](sound-paths.md) excludes this in both directions in 27 of 29 close starts under the direct model. The number falls to 21 when a surface reflection and disputed marks are allowed. The same test can exclude C waiting for B to finish even if C wore no tag. The [three path supplements](sound-paths.md#reproduce) use the original pressure records and one additional 31,003,776-byte S06 record from 2 March, pinned separately. Run the supplement commands there as well as the original replay for a full reconstruction.

## Check the pace and spectral results

The pace check with `verify_stretch.py` above also needs only the two quick files. It recounts 15 close repeats across both rosters and all types, 45 scene counts, 90 combination counts, 70 history-eligible windows and 144 summaries. The five wearer repeats are a subset. For [all 1,536 spectral cells](results/spectra.tsv) add the S58B labels. The following four files total 2,385,715 bytes.

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --references --only spectrum
python3 -I -S verify_spectrum.py "$D"
```

To regenerate the main pace and spectral analyses with the environment below, add `stretch` to the download after `spectrum` and run `python3 replay.py "$D" --only stretch spectrum`. This needs one additional S01 table for the alternative annotation.

## Check the number of callers

The [six-coda construction](caller-results.md) uses 99,435,407 bytes including the attachment mask. Install [requirements.txt](requirements.txt) in the environment below before running.

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --references --only voices
python3 replay.py "$D" --only voices
python3 verify_voices.py "$D"
python3 -I -S listener_gap.py
```

Expect nine tables, 2,520 arrival calculations across the saved trajectories, 180 motion bounds and 810 interval endpoints. The last program works **without a download**. For 090b it excludes neither initiator as C. With verified times from another instrument use `--remote` followed by x, A, B and y onset times in seconds on its own clock, in that order. Read the [matching requirements](third-clock.md) first. Without independent correspondences and identity evidence, abstain.

## Check the physical argument

The [depth and arrival checks](clock-results.md) concern two pairs on one date. These can be checked separately with seven files (150,730,834 bytes including the attachment mask). In the virtual environment described below, install [requirements.txt](requirements.txt) first. Then run

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --references --only clocks
python3 replay.py "$D" --only clocks
python3 verify_depth.py "$D"
python3 verify_geometry.py "$D"
```

This rebuilds 17 tables. The first independent script reads the first starts only and checks both candidate orders against 72 linear programs, including all six depth guards and repeated annotations. None of the observed return times goes into that test. The second checks six four-mark constraints and 600 hypothetical coordinate sets, with a worst timing residual below 1.1 microseconds from rounded outputs. These are mathematical checks. The photographs, clocks, apparent sender identities and direct paths remain uncertain. The separate `pressure` check adds an internal comparison with S429C.

## Full reconstruction

For the original replay and its shared-click and interval checks use the following commands. For the later [path and echo checks](sound-paths.md#reproduce) also run the commands on that page. Together they use 525 inputs (4,774,043,733 bytes) including the project references.

Read [inputs.tsv](inputs.tsv) and [references.tsv](references.tsv) or use `python3 fetch.py "$D" --list --references` for the inventory. It includes 498 source and derived files (4,741,193,772 bytes) and 26 pinned project inputs (1,846,185 bytes). It includes **non-commercial** Watkins measurements. Review the referenced Python instruments before using them. They are loaded from the local pinned project, never evaluated by the downloader. No downloaded notebooks, external models, pickles or credentials are required.

```sh
D="$HOME/third-coda-inputs"
python3 -m venv "$HOME/third-coda-environment"
. "$HOME/third-coda-environment/bin/activate"
python3 -m pip install -r requirements.txt
python3 fetch.py "$D" --references
python3 -m unittest -q
python3 -I -S verify.py "$D"
python3 -I -S verify_stretch.py "$D"
python3 -I -S verify_three.py "$D"
python3 -I -S verify_delivery.py "$D"
python3 -I -S verify_spectrum.py "$D"
python3 verify_voices.py "$D"
python3 verify_forecasts.py "$D"
python3 -I -S credit_counts.py
python3 verify_opening.py "$D"
python3 verify_credit.py "$D"
python3 verify_first.py "$D"
python3 verify_limits.py "$D"
python3 verify_depth.py "$D"
python3 verify_geometry.py "$D"
python3 replay.py "$D" --workers 3
```

Tested on Linux with CPython 3.12 and the versions in [requirements.txt](requirements.txt). After retrieval the replay runs offline. It verifies hashes, rebuilds every result TSV and fails on missing, unexpected or different tables. For a fresh output directory instead of comparison add `--output "$D/rebuilt"` with a path that does not exist. Last-place numerical differences can occur on different libraries. Compare changed values before interpreting a mismatch. Do not edit the manifests to bypass a version difference.

Expect 107 tests (104 original and three packaging tests), 218 result tables on full replay and agreement on 210 probability entries to displayed precision. [verify_forecasts.py](verify_forecasts.py) reconstructs the original cases, histories, tag depths and predictors through a separate code path, using BFGS to check the seven fits per scored case across the panels. The maximum absolute discrepancy was below 0.0000005. The same analyst wrote the checks. They test implementation reproducibility, not independent review or biological replication.

### Rebuild the return locators

The replay checks 217 tables directly and checks the 3,056,016 bytes of `floor_returns.tsv` against their original SHA-256. The 33,604 derived rows describe alternative screens of the same detections. They exceed the project file limit. For a local copy with the same inputs, use an unused output path.

```sh
python3 replay.py "$D" --only floor --output "$D/return-locators"
sha256sum "$D/return-locators/floor_returns.tsv"
```

Expect `c8330b27b043bfc8a9e9a137a5cc0df3e7716a89ebecfa403200bb51019d6a39`. The [generator](floor_study.py) and [checks](test_locator_digest.py) preserve the calculation. This packaging change on 26 December did not alter a score.

### Smaller runs

Use the same job names on both commands, for instance

```sh
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --references --only core
python3 replay.py "$D" --only core
python3 verify_forecasts.py "$D"
python3 replay.py --only identity power --workers 3
```

`identity` and `power` need no observations. `controlled` needs only a pinned project program. `--workers` parallelizes the matched-design simulations. The bottom-recorder studies take most of the time. Allow about 40 minutes for the full offline replay on this machine, longer on some computers. To run just these use `--only floor phase continuity bottom`. The phase check shares the main search when both run. The two targeted checks use [86 recorded locators](floor-recheck.tsv), verified against the complete survey during full replay.

| Job | Inputs and question | First tables to inspect |
| --- | --- | --- |
| `core` | S19A, S01, S06. What does the wearer or a previous participant call next? | [Cases](results/cases.tsv), [fixed clock](results/fixed_returns.tsv), [forms](results/forms.tsv), [contrasts](results/contrasts.tsv), [matches](results/support.tsv), [scores](results/scores.tsv), [exact codes](results/code_matches.tsv), [immediate switches](results/immediate.tsv), [three-tag excerpts](results/intervals.tsv) |
| `triple` | S19A, S01. Does C enter before either coda ends? | [Selection](results/triple_flow.tsv), [overlaps](results/triple_cases.tsv), [prefix available](results/triple_prefix.tsv), [deletions](results/triple_margins.tsv) |
| `delivery` | S19A, S01. Could both signals reach C by the first click? | [Individual bounds](results/delivery_windows.tsv), [retention](results/delivery_counts.tsv), [shared dates](results/delivery_dates.tsv) |
| `bracket` | S19A, S07. Do matching pulse intervals identify a caller? | [Masked assignments](results/bracket_pairs.tsv), [errors](results/bracket_counts.tsv), [stereo](results/bracket_stereo.tsv) |
| `stretch` | S19A, S01. Does C take longer to repeat? | [Calls](results/trough_times.tsv), [places in the same scene](results/trough_positions.tsv), [history first](results/choice_history.tsv), [two-tag agreement](results/pace_agreement.tsv) |
| `spectrum` | S19A, S58B. Does the category change? | [Switches](results/spectra.tsv), [coverage](results/spectral_support.tsv), [duration](results/tempo_returns.tsv) |
| `voices` | S19A, S06. Can two callers give the same arrivals? | [Examples](results/voice_models.tsv), [limits](results/voice_motion_limit.tsv), [conditional gaps](results/voice_windows.tsv) |
| `motion` | S19A, S06. Can motion identify the wearer in an overlap? | [Rates](results/motion_rates.tsv), [cases](results/motion_targets.tsv) |
| `clocks` | S01, S19A, S06 and S1645B. Can the marked starts have come from two particular wearers together? | [Two-start bounds](results/depth_gap.tsv), [clocks](results/clock_support.tsv), [arrivals](results/joint_arrivals.tsv), [counterexamples](results/joint_gaps.tsv) |
| `pressure` | S06, S19A and S429C. Do the two depth records share a clock? | [Full records](results/pressure_minutes.tsv), [local support](results/pressure_windows.tsv) |
| `receiver` | S19A, S429C. Do detection files recover the social calls? | [Recovery](results/recovery.tsv), [clock offsets](results/fitted_clocks.tsv) |
| `stereo` | S19A, S07. Are duplicated or hidden marks resolved? | [Bearings](results/bearings.tsv), [mixtures](results/planted.tsv), [calibration](results/concealed.tsv) |
| `may` | S04. Do May 2018 files supply new trios? | [Eligibility](results/may_funnel.tsv), [waveforms](results/may_similarity.tsv) |
| `watkins` and `controlled` | S1818M development measurements, S28V and synthetic signals. Could two tracks reuse one arrival? | [Cross-pair](results/cross_pair.tsv), [lag](results/delay_predictions.tsv), [same peak](results/same_peak.tsv), [synthetic test](results/multipath.tsv) |
| `remote` | S62R. Do two instruments agree on the streams? | [Opportunities](results/streams.tsv), [masking](results/acoustic_check.tsv) |
| `array` | S08, S1090S. Can two sounds reach the apparent responder in time? | [Independent channels](results/spare_totals.tsv), [angle bound](results/radii.tsv), [paths](results/propagation.tsv), [sensitivity](results/reach.tsv) |
| `floor` | #2986 on SADEON and S-AEON, #1524 controls and S19A templates. Is there a directional sequence? | [Search plan](floor-plan.md), [windows](results/floor_windows.tsv), [recovery](results/floor_control.tsv), [artificial examples](results/floor_plants.tsv) |
| `phase` | Can displaced streams look like answers? | [Shifts](results/floor_phase.tsv), [observed cases](results/floor_original.tsv) |
| `continuity` | What else was clicking at the same pace? | [Continuations](results/floor_cadence.tsv), [each run](results/floor_pace.tsv) |
| `bottom` | 26 four-channel recordings. Are the marks and apparent gaps supported by the audio? | [Recovery](results/floor_signals.tsv), [intervening activity](results/floor_interposed.tsv), [timeline](results/floor_timeline.tsv) |
| `identity` | Can selection or different responders explain the same observations? | [Counterexamples](results/worlds.tsv), [all codes](results/type_proof.tsv), [both controls](results/joint_worlds.tsv), [assignment power](results/assignment_power.tsv) |
| `power` | Can a future matched forecast detect a change or exclude one within a margin? | [Matched simulations](results/future.tsv), [error-aware limits](results/error_bounds.tsv) |

## Reading the results

`near` means strictly under 150 ms between starts with at least 100 ms shared. `stagger` means B begins 150–500 ms after A ends. `offset` means 150–500 ms between starts with at least 100 ms shared. All apply at the instrument. `wearer` selects the tag wearer as C. `prior` selects another recent role before scoring. `NA` means unavailable or inapplicable. `unlisted` concerns the table, never verified silence. An unavailable comparison is distinct from a numerical zero. Details including changes after seeing examples are in the dated plans linked from [returns](returns.md), [pace](pace-results.md), [early turns](three-way-results.md), [alternative callers](caller-results.md), [recordings](receivers.md) and [causal limits](choice-results.md).

Times are seconds unless a column specifies milliseconds or microseconds. Fractions use the stated subsets and differences are near minus comparison. A positive forecast gain means smaller log loss in natural units, averaged within held-out groups and then equally across them. Row locators use the source header as line 1. [replay.py](replay.py) lists the job inputs and calls each analysis. No source material or presumed actual no-calls should be added to the outcome tables.
