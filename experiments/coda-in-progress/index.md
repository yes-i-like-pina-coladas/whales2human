# Reproduction index

[Study guide](README.md) · [Results and sensitivities](evidence.md) · [Data](sources.md) · [After-scoring notes](audit-notes.md) · [Row counts and hashes](outputs.tsv)

Each row is one command in a one-chain [full rerun](run.py). Follow a script name to read the method, or a table name to inspect its results. Rows without output tables report their checks to the run log. See the date and prior results in each linked plan before interpreting the comparison. The first section is all that runs for the core stage. The timing stage continues through the history check. The Pacific stage runs just the Hawaiian section.

Shared code covers [enumeration](pending.py), [assignment flags](flags.py) and [interior windows](inside.py). Use [fetch.py](fetch.py) for source verification and [run.py](run.py) for the calculation.

## Smallest repeatable comparison

[T02 · A voice enters while a click is pending](plan.md) · [Implementation decisions before scoring](scoring-note.md) · [A second click reveals a new interval](news-plan.md) · [Opening diagnostics before scoring](news-details.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [score](score.py) | Observed scores for the original risk-set comparison. | [cases](results/cases.tsv) · [curve](results/curve.tsv) · [days](results/days.tsv) · [funnel](results/funnel.tsv) · [omit](results/omit.tsv) · [pending](results/pending.tsv) |
| [news](news.py) | Can newly observed information improve a forecast within an opening gap? | [news](results/news.tsv) · [news_cases](results/news_cases.tsv) · [news_clock](results/news_clock.tsv) · [news_decoy](results/news_decoy.tsv) · [news_funnel](results/news_funnel.tsv) |
| [audit](audit.py) | Independent standard-library replay. Does not import the experiment. | Log |
| [verify_news](verify_news.py) | Independent exact check using only the CSV loader in audit.py. | Log |

## Timing, assignment and movements

[How much of either result depends on the labels?](checks-plan.md) · [Are late clicks being deleted by the audit?](credit-plan.md) · [How soon could a pending click have changed?](clock-plan.md) · [Which constant delays are impossible for *every* common latency?](continuum-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [context](context.py) | Checks on prior motion, social activity, disputed labels and their clocks. | [balance](results/balance.tsv) · [contexts](results/contexts.tsv) · [eligibility_edits](results/eligibility_edits.tsv) · [entry_checks](results/entry_checks.tsv) · [entry_edits](results/entry_edits.tsv) · [news_checks](results/news_checks.tsv) · [news_edits](results/news_edits.tsv) · [prior_matching](results/prior_matching.tsv) · [risk_sets](results/risk_sets.tsv) |
| [credit](credit.py) | Trace apparently long waits to changes in who gets a near-coincident mark. | [credit_bounds](results/credit_bounds.tsv) · [credit_changes](results/credit_changes.tsv) · [credit_days](results/credit_days.tsv) · [credit_entry](results/credit_entry.tsv) · [credit_examples](results/credit_examples.tsv) · [credit_news](results/credit_news.tsv) · [single](results/single.tsv) |
| [clock](clock.py) | Physical admissibility, deterministic laws, and prediction with guarded cutoffs. | [decoys](results/decoys.tsv) · [guard](results/guard.tsv) · [leads](results/leads.tsv) · [margins](results/margins.tsv) · [news_time](results/news_time.tsv) · [vetoes](results/vetoes.tsv) |
| [continuum](continuum.py) | An exclusion bound valid for a continuum of hypothetical response latencies. | [continuum](results/continuum.tsv) · [pieces](results/pieces.tsv) |
| [verify_clock](verify_clock.py) | Recheck timing using the Decimal scan and an independent coverage algorithm. | Log |

## Three recorded roles

[Two other starts during a third role’s coda](two-starts.md) · [When could C use the two sounds together?](receiving-both.md) · [Two concrete reaction windows](time-budget.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [three](three.py) | Coverage and forecasts with two incoming roles, in both temporal orders. | [three_errors](results/three_errors.tsv) · [three_funnel](results/three_funnel.tsv) · [three_pending](results/three_pending.tsv) · [three_summary](results/three_summary.tsv) · [three_update](results/three_update.tsv) |
| [joint_time](joint_time.py) | Bounds on the first possible use of two partial trains within another one. | [joint_changes](results/joint_changes.tsv) · [joint_credit](results/joint_credit.tsv) · [joint_history](results/joint_history.tsv) · [joint_margins](results/joint_margins.tsv) · [joint_path](results/joint_path.tsv) · [joint_sources](results/joint_sources.tsv) · [joint_summary](results/joint_summary.tsv) · [joint_triples](results/joint_triples.tsv) |
| [budget](budget.py) | Audit clock joins and bound how late two pieces of information could be used. | [alternate_margins](results/alternate_margins.tsv) · [alternate_triples](results/alternate_triples.tsv) · [budget](results/budget.tsv) · [budget_sides](results/budget_sides.tsv) · [clock_links](results/clock_links.tsv) · [clock_overlap](results/clock_overlap.tsv) · [depth_needed](results/depth_needed.tsv) |
| [verify_joint](verify_joint.py) | Independent decimal reconstruction of the all-orders, all-gaps direct timing test. | Log |

## Timing after the first two clicks

[The first C click with time to use both partners’ intervals](after-two.md) · [The time of the last marked click in one second](tail-time.md) · [Can any continuation distinguish the two rules?](opportunity-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [after_two](after_two.py) | Forecast C's suffix at C2, including separate and joint timing updates. | [after_bounds](results/after_bounds.tsv) · [after_donors](results/after_donors.tsv) · [after_forecast](results/after_forecast.tsv) · [after_pair](results/after_pair.tsv) · [after_triples](results/after_triples.tsv) |
| [verify_after](verify_after.py) | Independent decimal census, pressure bounds and predictive scores at C2. | Log |
| [tail_time](tail_time.py) | Last mark in one second after C2, and what changing the overlap width could buy. | [tail_bounds](results/tail_bounds.tsv) · [tail_cases](results/tail_cases.tsv) · [tail_comparison](results/tail_comparison.tsv) |
| [verify_tail](verify_tail.py) | Last-mark replay from audited libraries, with a continuous linear-program check. | Log |
| [prefixes](prefixes.py) | Export the earlier reference and the two partner timings, never C's continuation. | [opportunities](results/opportunities.tsv) |
| [separable](separable.py) | Pre-response screen for a joint forecast distinct from four simpler forecasts. | [separable](results/separable.tsv) · [width_limits](results/width_limits.tsv) |
| [verify_separable](verify_separable.py) | Check the attainable gaps by intersecting inequalities, with no suffix data. | Log |

## Other instruments and two-way timing

[Can another recorder place the cue in the same gap?](coincidence-plan.md) · [Follow the false link and the 18.1167 ms wait](local-path.md) · [Is there time for a reply and a reply to the reply?](feedback-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [coincidence](coincidence.py) | Place both withheld clicks on another tag when possible. | [coincidence](results/coincidence.tsv) · [coincidence_checks](results/coincidence_checks.tsv) · [coincidence_decoys](results/coincidence_decoys.tsv) · [coincidence_pool](results/coincidence_pool.tsv) |
| [local_path](local_path.py) | Independent match scan and conditional test of constant local propagation delay. | [held_checks](results/held_checks.tsv) · [held_links](results/held_links.tsv) · [local_path](results/local_path.tsv) |
| [check_math](check_math.py) | Verify analytic extrema, signed gaps and independent cross-recorder matches. | Log |
| [feedback](feedback.py) | Could each intervener itself have been a reaction to the preceding click? | [feedback](results/feedback.tsv) · [feedback_summary](results/feedback_summary.tsv) |
| [verify_feedback](verify_feedback.py) | Independent enumeration, pressure and timing arithmetic, then simulated returns. | Log |
| [check_history](check_history.py) | Mutation tests for the point at which each forecast is made. | Log |

## Other recordings and May contrasts

[Other recording days and independent acoustic checks](transfer-plan.md) · [A delay or a choice between two rhythms?](choice-plan.md) · [Why did seven waits point the same way?](may-rivals.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [archive](archive.py) | Independent scenes for May tags, remote microphones and birth annotation layers. | [files](results/files.tsv) · [transfer](results/transfer.tsv) · [transfer_cases](results/transfer_cases.tsv) · [transfer_clock](results/transfer_clock.tsv) · [transfer_curve](results/transfer_curve.tsv) · [transfer_files](results/transfer_files.tsv) · [transfer_labels](results/transfer_labels.tsv) · [transfer_news](results/transfer_news.tsv) · [transfer_updates](results/transfer_updates.tsv) |
| [choice](choice.py) | Post-score tests of ordinary rhythm choices and onset timing in May. | [choices](results/choices.tsv) · [may_choices](results/may_choices.tsv) · [may_shifts](results/may_shifts.tsv) · [may_variants](results/may_variants.tsv) |
| [rivals](rivals.py) | Timing and assignment rivals on a single, selected day. | [assignments](results/assignments.tsv) · [local](results/local.tsv) · [signs](results/signs.tsv) |
| [verify_may](verify_may.py) | Independent Excel scan, integer time polling and May timing controls. | Log |

## May sound and omitted fragments

[Do the sounds support these marks?](sound-plan.md) · [Could the table have lost most of the stopped calls?](fragments-plan.md) · [Do the remaining possible peaks contain click-band energy?](fragment-bands.md) · [What if neither party was listed?](missing-both.md) · [Is a long second gap already predictable before the other start?](prefix-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [sound](sound.py) | Mono recording checks on the May calls. No audio written. | [recovery](results/recovery.tsv) · [sound_checks](results/sound_checks.tsv) · [sound_files](results/sound_files.tsv) |
| [fragments](fragments.py) | Upper bounds on distinct, loud two-click fragments in the May recordings. | [fragment_known](results/fragment_known.tsv) · [fragment_limits](results/fragment_limits.tsv) · [fragment_openings](results/fragment_openings.tsv) · [fragment_plants](results/fragment_plants.tsv) · [fragment_short](results/fragment_short.tsv) · [fragment_summary](results/fragment_summary.tsv) |
| [fragment_bands](fragment_bands.py) | Assess click-band levels at every position that could support an unlisted pair. | [filtered_examples](results/filtered_examples.tsv) · [filtered_summary](results/filtered_summary.tsv) |
| [verify_fragments](verify_fragments.py) | Threshold-first, first-peak-first check of fragment bounds with a separate XLS reader. | Log |
| [unlisted](unlisted.py) | Whole-file existence bounds. No cue, forecast or listed incoming row required. | [no_cue](results/no_cue.tsv) · [no_cue_known](results/no_cue_known.tsv) · [no_cue_starts](results/no_cue_starts.tsv) |
| [other_tag](other_tag.py) | Audit an unmatched exchange with two tags and the limits of worksheet coverage. | [cluster_links](results/cluster_links.tsv) · [clusters](results/clusters.tsv) · [coverage](results/coverage.tsv) · [offset_check](results/offset_check.tsv) · [offset_errors](results/offset_errors.tsv) · [offset_links](results/offset_links.tsv) · [offset_marks](results/offset_marks.tsv) · [projected](results/projected.tsv) · [second_view](results/second_view.tsv) |
| [prefix](prefix.py) | How much did C's own first two clicks predict before the entry? | [prefix_brier](results/prefix_brier.tsv) · [prefix_controls](results/prefix_controls.tsv) · [prefix_flow](results/prefix_flow.tsv) · [prefix_forecast](results/prefix_forecast.tsv) |
| [may_clock](may_clock.py) | What happens after the apparent missing short interval? | [may_alignment](results/may_alignment.tsv) · [may_copy](results/may_copy.tsv) · [may_form](results/may_form.tsv) · [may_swaps](results/may_swaps.tsv) |

## Two-channel assignments and crossed rhythms

[Can another recorder corroborate the event during the long wait?](two-microphones.md) · [Which clicks support a continuation on a different bearing?](direction-plan.md) · [Do those two directions fit each role’s earlier sounds?](bearing-checks.md) · [Can the two ongoing rows be distinguished on the raw clips?](inside-audio.md) · [Two rhythms almost predict the same time on the stereo tag](collision-plan.md) · [What produces the unfiltered fit? What sizes could hide?](collision-checks.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [stereo](stereo.py) | Waveform coverage and interchannel delays on the WhAM stereo tag excerpts. | [pcm](results/pcm.tsv) · [stereo](results/stereo.tsv) · [stereo_counts](results/stereo_counts.tsv) |
| [direction](direction.py) | Leave decisive clicks out of direction estimates and time both crops on one clock. | [bearing](results/bearing.tsv) · [bearing_controls](results/bearing_controls.tsv) · [bearing_counts](results/bearing_counts.tsv) |
| [prior_bearing](prior_bearing.py) | Check local role continuity, same-row collisions, and sensitivity to a single reference. | [source_controls](results/source_controls.tsv) · [source_drops](results/source_drops.tsv) · [source_four](results/source_four.tsv) · [source_held](results/source_held.tsv) · [source_marks](results/source_marks.tsv) · [source_prior](results/source_prior.tsv) · [source_splits](results/source_splits.tsv) · [source_vetoes](results/source_vetoes.tsv) |
| [verify_direction](verify_direction.py) | Independent check of two stereo examples using temporal cross-correlation. | Log |
| [inside_audio](inside_audio.py) | Stereo checks for cues intervening after both trains are under way. | [inside_audio](results/inside_audio.tsv) · [inside_prior](results/inside_prior.tsv) · [inside_rates](results/inside_rates.tsv) |
| [raw_steps](raw_steps.py) | Independent short-window estimates from the two public audio subsets. | [raw_correlations](results/raw_correlations.tsv) · [raw_counts](results/raw_counts.tsv) · [raw_details](results/raw_details.tsv) · [raw_examples](results/raw_examples.tsv) · [raw_stats](results/raw_stats.tsv) |
| [collision](collision.py) | Measure the predicted common beat and the displaced mark. See collision-plan.md. | [collision_delays](results/collision_delays.tsv) · [collision_energy](results/collision_energy.tsv) · [collision_limits](results/collision_limits.tsv) · [collision_recovery](results/collision_recovery.tsv) · [collision_similarity](results/collision_similarity.tsv) · [collision_times](results/collision_times.tsv) |
| [collision_checks](collision_checks.py) | Signal-level bounds and digital recovery through successive subtraction. | [collision_background](results/collision_background.tsv) · [collision_echo](results/collision_echo.tsv) · [collision_free](results/collision_free.tsv) · [collision_recover](results/collision_recover.tsv) · [collision_sensitivity](results/collision_sensitivity.tsv) · [collision_trend](results/collision_trend.tsv) |
| [verify_collision](verify_collision.py) | Recheck the C23/B22 projection from source, without importing either estimator. | Log |

## Prediction during an ongoing gap

[Two ongoing trains, one newly completed interval](inside-plan.md) · [Which part of the update actually needs the new time?](inside-parts.md) · [Do the timings just heard predict how the coda continues?](suffix-plan.md) · [Before a fast return from Ck is possible](early-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [inside_score](inside_score.py) | What does timing add once an intervening click is known? | [inside_cases](results/inside_cases.tsv) · [inside_clock](results/inside_clock.tsv) · [inside_coverage](results/inside_coverage.tsv) · [inside_rotated](results/inside_rotated.tsv) · [inside_rows](results/inside_rows.tsv) · [inside_scores](results/inside_scores.tsv) |
| [inside_parts](inside_parts.py) | Separate a known adjustment from a new time, including an exact two-weight ceiling. | [components_cases](results/components_cases.tsv) · [components_days](results/components_days.tsv) · [components_limits](results/components_limits.tsv) · [components_steps](results/components_steps.tsv) |
| [verify_inside](verify_inside.py) | Second implementation from file lines. Only uses Python standard library. | Log |
| [suffix](suffix.py) | Prospective distributions over continuations. See suffix-plan.md. | [suffix](results/suffix.tsv) · [suffix_cases](results/suffix_cases.tsv) · [suffix_support](results/suffix_support.tsv) |
| [verify_suffix](verify_suffix.py) | Rebuild the primary probability forecasts using a direct integral over jumps. | Log |
| [early](early.py) | Does hearing a further mark before a prompt return is possible help a forecast? | [early_cases](results/early_cases.tsv) · [early_gates](results/early_gates.tsv) · [early_groups](results/early_groups.tsv) · [early_injected](results/early_injected.tsv) · [early_scores](results/early_scores.tsv) |
| [verify_early](verify_early.py) | Independent 69 ms enumeration, exhaustive nearest neighbors and quadratic optimizer. | Log |
| [early_shifts](early_shifts.py) | Rebuild pre-return opportunities and neighbors for each displaced schedule. | [early_shifts](results/early_shifts.tsv) · [early_worlds](results/early_worlds.tsv) |

## Response ceilings and the rest of the train

[How many could have been stopped?](capacity-plan.md) · [Could C change a later click or skip an expected beat?](later-plan.md) · [More ordinary when a partner starts?](usual-plan.md) · [Does the next click change its sound, even if the beat continues?](spectra-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [capacity](capacity.py) | Outer bounds on possible stop and delay fractions under explicit response models. | [capacity](results/capacity.tsv) · [capacity_cases](results/capacity_cases.tsv) · [capacity_errors](results/capacity_errors.tsv) |
| [verify_capacity](verify_capacity.py) | Independent check from the Decimal source scan and midpoints of all latency cells. | Log |
| [later](later.py) | Click-count paths beyond the first mark, with scene-shift calibration. | [later](results/later.tsv) · [later_cases](results/later_cases.tsv) · [later_shifts](results/later_shifts.tsv) |
| [verify_later](verify_later.py) | Independent check by integrating count steps at every observed change point. | Log |
| [usual](usual.py) | Can central matches themselves produce smaller distances to the exposed call? | [usual](results/usual.tsv) · [usual_cases](results/usual_cases.tsv) · [usual_shifts](results/usual_shifts.tsv) |
| [spectra](spectra.py) | Does the next measured click sound different? See spectra-plan.md. | [spectra](results/spectra.tsv) · [spectra_dates](results/spectra_dates.tsv) · [spectra_examples](results/spectra_examples.tsv) · [spectra_links](results/spectra_links.tsv) · [spectra_sets](results/spectra_sets.tsv) |
| [verify_spectra](verify_spectra.py) | Independent check of conditional spectra and codes against audited risk sets. | Log |
| [spectrum_shifts](spectrum_shifts.py) | Change spectra in all roles they play in shifted scenes. See spectra-plan.md. | [spectrum_shifts](results/spectrum_shifts.tsv) |

## Simulated responses and sixth clicks

[Sensitivity of the pending-click comparison](power-plan.md) · [A different clock and known interruptions](replay-plan.md) · [Does a new voice predict an extra click?](extension-plan.md) · [What was already in progress at the supposed comparison?](extension-checks.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [power](power.py) | Artificial scenes only. See power-plan.md. No study data required. | [power](results/power.tsv) |
| [replay](replay.py) | Replay actual schedules against displaced arrivals and inject known responses. | [interventions](results/interventions.tsv) · [shifts](results/shifts.tsv) |
| [extension](extension.py) | Does entry accompany extension to a sixth same-row mark? | [extension_cases](results/extension_cases.tsv) · [extension_marks](results/extension_marks.tsv) · [extension_neighbors](results/extension_neighbors.tsv) · [extension_ordinal](results/extension_ordinal.tsv) · [extension_rates](results/extension_rates.tsv) · [extension_steps](results/extension_steps.tsv) |
| [extension_shifts](extension_shifts.py) | Schedule checks with recorded and injected sixth marks. | [extension_shifts](results/extension_shifts.tsv) |
| [extension_checks](extension_checks.py) | Require no recorded earlier intruder and locate a difference in schedule shifts. | [extension_097](results/extension_097.tsv) · [extension_411](results/extension_411.tsv) · [extension_alone](results/extension_alone.tsv) · [extension_displacement](results/extension_displacement.tsv) · [extension_isolation](results/extension_isolation.tsv) · [extension_sensitivity](results/extension_sensitivity.tsv) |
| [verify_extension](verify_extension.py) | Re-enumerate the two sixth-click comparisons in milliseconds. | Log |
| [verify_isolation](verify_isolation.py) | Independent check of isolated comparisons and every fixed displacement. | Log |

## Prior calls, annotation errors and ordinary endings

[Had C used the same pattern earlier?](familiar-plan.md) · [What if neighboring marks in one row are closer than a sample?](tiny-plan.md) · [Which positions are corroborated and do they account for the two largest departures?](tiny-review.md) · [Were either of those clicks expected?](expected-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [familiar](familiar.py) | Recurrent prior shapes, timing opportunities and influence of individual examples. | [examples](results/examples.tsv) · [familiar](results/familiar.tsv) · [influence](results/influence.tsv) · [recurrent](results/recurrent.tsv) |
| [tiny](tiny.py) | Audit within-row intervals shorter than one sample at both reported clock rates. | [tiny_audio](results/tiny_audio.tsv) · [tiny_counts](results/tiny_counts.tsv) · [tiny_links](results/tiny_links.tsv) · [tiny_pairs](results/tiny_pairs.tsv) · [tiny_summary](results/tiny_summary.tsv) |
| [tiny_effects](tiny_effects.py) | Rebuild decisions and reference populations in each tiny-gap sensitivity. | [tiny_changes](results/tiny_changes.tsv) · [tiny_edits](results/tiny_edits.tsv) · [tiny_effects](results/tiny_effects.tsv) · [tiny_joint](results/tiny_joint.tsv) · [tiny_limits](results/tiny_limits.tsv) · [tiny_named](results/tiny_named.tsv) · [tiny_prior](results/tiny_prior.tsv) |
| [tiny_review](tiny_review.py) | Trace tiny intervals in both directions and test single positions in the largest examples. | [tiny_extreme](results/tiny_extreme.tsv) · [tiny_intact](results/tiny_intact.tsv) · [tiny_positions](results/tiny_positions.tsv) · [tiny_previous](results/tiny_previous.tsv) · [tiny_reverse](results/tiny_reverse.tsv) · [tiny_successors](results/tiny_successors.tsv) · [tiny_trace](results/tiny_trace.tsv) · [tiny_trace_counts](results/tiny_trace_counts.tsv) |
| [verify_tiny](verify_tiny.py) | Independent check of short intervals using Decimal, wave and direct integration. | Log |
| [expected](expected.py) | Compare projected coincidences without requiring a subsequent click. | [expected_choices](results/expected_choices.tsv) · [expected_contrast](results/expected_contrast.tsv) · [expected_prior](results/expected_prior.tsv) · [expected_rates](results/expected_rates.tsv) |
| [verify_expected](verify_expected.py) | Independent prefix and double-projection check using decimal milliseconds. | Log |

## The Hawaiian array

[Can an apparent interruption physically precede the next pulse in Hawaii?](pacific-plan.md) · [Did the unused Hawaiian hydrophones hear those particular clicks?](pacific-sound.md) · [Can both long baselines support the same arrival?](pacific-rival.md) · [The order reverses across the array. Could either click have triggered the other?](reversal-plan.md) · [A second physical test across both short stretches of cable](aperture-plan.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [pacific](pacific.py) | Upper bounds on time to react to a mark during an apparent Pacific overlap. | [pacific_bridges](results/pacific_bridges.tsv) · [pacific_count](results/pacific_count.tsv) · [pacific_files](results/pacific_files.tsv) · [pacific_funnel](results/pacific_funnel.tsv) · [pacific_pairs](results/pacific_pairs.tsv) |
| [verify_pacific](verify_pacific.py) | Independent catalogue, budget and finite-aperture checks. No study imports. | Log |
| [pacific_sound](pacific_sound.py) | Check the Pacific catalogue on three additional hydrophones. No audio export. | [pacific_bands](results/pacific_bands.tsv) · [pacific_links](results/pacific_links.tsv) · [pacific_pulses](results/pacific_pulses.tsv) · [pacific_rows](results/pacific_rows.tsv) · [pacific_three](results/pacific_three.tsv) |
| [pacific_rival](pacific_rival.py) | Sweep a common delay on disjoint triplets, blind to the listed direction. | [rival_bands](results/rival_bands.tsv) · [rival_bounds](results/rival_bounds.tsv) · [rival_links](results/rival_links.tsv) · [rival_pulses](results/rival_pulses.tsv) · [rival_references](results/rival_references.tsv) · [rival_rows](results/rival_rows.tsv) · [rival_sweeps](results/rival_sweeps.tsv) · [rival_three](results/rival_three.tsv) |
| [verify_pacific_sound](verify_pacific_sound.py) | Independent check of published and swept arrivals on the raw NOAA recordings. | Log |
| [reversal](reversal.py) | Identify reversed arrivals and bound possible two-way reactions without known range. | [reversal_counts](results/reversal_counts.tsv) · [reversal_geometry](results/reversal_geometry.tsv) · [reversal_limits](results/reversal_limits.tsv) · [reversal_positions](results/reversal_positions.tsv) · [reversal_sensors](results/reversal_sensors.tsv) |
| [check_geometry](check_geometry.py) | Try to falsify the receiver-time inequality with known moving 3D sources. | Log |
| [aperture](aperture.py) | Recheck the relative lags within and across each array at native sample rate. | [aperture_detail](results/aperture_detail.tsv) · [aperture_measurements](results/aperture_measurements.tsv) |
| [aperture_time](aperture_time.py) | Use full short-baseline spans and bound orientation change from sensor speeds. | [aperture_counts](results/aperture_counts.tsv) · [aperture_limits](results/aperture_limits.tsv) |
| [check_aperture](check_aperture.py) | Construct feasible alternative geometries and test range bounds on moving arrays. | [aperture_examples](results/aperture_examples.tsv) |
| [verify_reversal](verify_reversal.py) | Recheck sensor clocks, lags and spatial ceilings without importing estimators. | Log |

## Cross-source assignment check

[Do the sounds stay with each train when order flips?](sound-order-plan.md) · [Can earlier sounds expose a wrong assignment?](prior-sound.md)

| Program | Scope | Tables |
| --- | --- | --- |
| [sound_order](sound_order.py) | Can one sensor sort a held-out pair of marks in an overlap? No audio exported. | [sound_order](results/sound_order.tsv) · [sound_order_counts](results/sound_order_counts.tsv) |
| [verify_sound_order](verify_sound_order.py) | Independent resampling, pulse and spectrum scores, conditional on the same local cuts. | Log |
| [prior_sound](prior_sound.py) | Rank earlier sounds without guaranteeing the labeled role or direction is offered. | [prior_choices](results/prior_choices.tsv) · [prior_rank](results/prior_rank.tsv) · [prior_templates](results/prior_templates.tsv) · [prior_three](results/prior_three.tsv) · [prior_votes](results/prior_votes.tsv) |
| [verify_prior](verify_prior.py) | Rebuild earlier template membership, scores and votes given the measured cuts. | Log |
