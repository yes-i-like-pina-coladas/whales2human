# Coordinator instructions for an independent read

**The separate generated reviewer page (`review.html`) is the only file a new reader needs.** Keep this guide, all results, the key and the study page away from reviewers until they have finalized their choices. Anyone who has seen the field example or the candidate times is unblinded. The authors of this packet are unblinded. No external reviewers have been contacted. No human result is reported here.

## Question and limits

Can a fresh observer locate a weak, distinct click in a short plot when the alternatives include the tail of a loud click and a delayed copy? This compact task evaluates the **visibility of one candidate** under a fixed display. Readers never see a catalog partition, disputed time, assignment, stage, source filename, algorithm decision or correct answer. The plot is a lossy energy summary. It cannot replace independent waveform work. It cannot identify two animals, determine a message or verify a listener. A positive trial is a known insertion of a different measured waveform. A negative trial has no such insertion. Unknown natural events are still possible in the backgrounds.

This design was prepared after all acoustic diagnostics on 25 December 2026. Treat it as a new annotation aid on selected examples, with no confirmation set. It uses S07 from one day. It does not duplicate the original acoustic calibration.

## How to run

Build a new packet first. The [build instructions](#rebuild-and-handling) require authorized local sources and the study dependencies. The necessary project checksums and scripts are included. Run the command from this folder, setting D to your input directory. Keep the answer key separate from the reader file and keep reader exports private.

1. A coordinator supplies only `review.html` to each independent, previously unexposed reader. Prefer at least two trained readers working separately. The app operates entirely offline, requires JavaScript, and does not send anything. It starts with no answers. It can save unfinished work to a JSON file for local import. Closing or refreshing without saving discards the session.
2. Readers determine whether a distinct weak component appears present, a copy looks more likely, nothing is separable, or they cannot tell. For a component or copy, mark the strongest early pulse of that event, using the same convention as the loud peak at time zero. Save all 31 decisions before any unmasking. Preserve the original exports, including uncertainty. Do not select a reader by their field verdict.
3. Score each full export locally with standard Python. Use the same key for all readers of the same packet.

```sh
python3 -I -S score.py output_directory/key.json review-answers.json
```

Count a hit for an inserted independent waveform only with a distinct-click decision and localization within 0.35 ms of the known planted anchor. Count every distinct-click choice anywhere in a negative trial as a false call against that condition. Keep all abstentions in the denominator and report them. A provisional calibration target per reader is at least 8 of 10 independent insertions localized, with at most 5% false calls in each negative category, meaning zero false calls in each small group. Report uncertainty. Even 0/10 false calls gives a one-sided 95% binomial upper limit near 26% under independence. These trials share a day, two donors, and common processing. A pass cannot validate field specificity.

The single unscored field excerpt can be compared descriptively with the listed and later positions **after** reading the controls. Treat disagreements, failed calibration and uncertain choices as unresolved. Even concordance among calibrated readers would justify raw-signal review, not replacement of a label. The primary roster and analyses do not change.

## Rebuild and handling

From this directory run `python3 build.py "$D" output_directory` with the [study dependencies and S19A and S07 files](../experiments/descent-coordination/README.md). The output directory must be new. A fixed seed reproduces this packet. A different integer `--seed` creates a new packet. Do not shop across seeds. Retain the matching key, packet code and original answers. The hash identifies the content, not the reviewer.

One randomly selected click per each of the 30 eligible five-click background trains in [the search](../experiments/descent-coordination/search-plan.md) supplies a control. The assignments are shuffled separately from display order. Ten have an overlay of one of two earlier weak clicks, selected at random. Ten are unchanged. Five have an inverted 1.022-times stretched copy with a 15 microsecond interchannel change. Five add a four-sample-delayed half-amplitude component to that copy before mixing. Insertions use the same tapered 17 ms snippet method as the study, at a uniform integer sample from 5 to 20 ms after the parent peak. Vary peak level uniformly in dB over ±3 dB of the observed residual level. Also include the single selected field case in randomized order. Its annotation and candidate times are absent from the review page.

Three plots show recorded, loud-template-subtracted and channel-prediction-residual amplitudes. Show 0–40 ms in 0.05 ms bins, RMS over samples and channels where available. Normalize all traces by the largest recorded RMS bin for the trial and round dB to integers with a −90 dB floor. A bright residual can be a model error. Search from 2 through 35 ms. The key and scorer are for the coordinator. The source waveform files are not included.

Derived from the Dominica Sperm Whale Project clips released by Orr Paradise and colleagues, [WhAM](https://arxiv.org/abs/2512.02206), [S07 revision a2e5d6d](https://huggingface.co/datasets/orrp/DSWP/tree/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [acoustic report](../experiments/descent-coordination/sound.md) for all limitations. The display, filters and mixes are modifications. No endorsement is implied.
