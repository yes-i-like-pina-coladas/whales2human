# Descent coordination · T02

For full reconstruction use the [complete contributor tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26). This focused reading copy omits some sibling programs and reference tables. [Collection instructions](../../README.md).

[Result and decision](../../theories/failed/descent-coordination.md) · [Study plan](plan.md) · [Timing and proof](timing.md) · [Acoustic case](sound.md) · [Receiver audit](listener.md) · [Archive search](archives.md) · [Joining guide](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/joining-summary.md)

**A majority of 42 close descent pairs was predicted to place the combined rhythm in the best tenth for reciprocal gap filling. Four did. Allowing every mark to move independently by up to 2 ms permits exactly 12 in the most favorable case, with mark assignments fixed.** Structural annotation errors and other possible rules are separate questions. The response of an independently identified third listener remains untested.

Exploratory analysis for @yes-i-like-pina-coladas. Codex designed, implemented and checked the tests on 25 December 2026, following the [review revision](https://github.com/DenisSergeevitch/whales2human/tree/b0a7707034a45e5b70009126d512564daf532780). The first plan was recorded locally at `6e0244e5` before new scores. The earlier overlap and listener work, prior aggregate counts and the example pairs had already been seen. There was no untouched confirmation set. The same analyst wrote the alternate implementations. Reproducing a calculation does not add a biological observation.

## Two CSVs and standard Python

From this directory, the [smallest checker](verify.py) needs the project [bouts.csv](../behaviour-labels/bouts.csv) and one [2.26 MB public CSV](https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv). See the terms below first. Choose a directory **outside** the checkout. The commands below use Python 3.12. Downloading is explicitly opt-in.

```sh
D="$HOME/whales2human-descent-inputs"
python3 inputs.py "$D" --sources S19A --fetch
python3 -I -S verify.py "$D"
```

Alternatively pass two local paths to `python3 -I -S verify.py MARKS_CSV BOUTS_CSV` in that order. The program checks hashes, derives the roster, scores exact rational placements, proves the exclusions and checks a simultaneous example attaining the limit. The final three counts must read **Recorded 4 of 42**, **Upper bound 12 of 42**, **Attained 12 of 42**. [Every line](results/verify.txt) · [Explanation](timing.md#the-exact-placement-limit). This check works without audio or scientific packages.

## Full replay

Use the full repository at the contributor tag. The code reads sibling repository manifests, [behavior labels](../behaviour-labels/bouts.csv), derived Hawaiian tables and the pinned [two-tag detector](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/experiments/two_tag_labels.py). `data.tsv` specifies each external relative path, SHA-256, byte count and URL. Leave data in a separate directory. A missing or mismatched file is a failed check. Existing files are never replaced. Keep assertions enabled.

```sh
python3 -m venv "$HOME/whale-descent-env"
. "$HOME/whale-descent-env/bin/activate"
python3 -m pip install -r requirements.txt
python3 -m unittest -v test_methods
python3 inputs.py "$D" --sources S19A
python3 replay.py "$D" --primary --jobs 3
```

The primary subset uses S19A and the repository labels. For full reproduction, after consulting the external terms, place the other files under the paths in [data.tsv](data.tsv) or request the missing files with the first command. The reader verifies both size and SHA-256. Providers can move or restrict files. Never substitute a different release silently.

```sh
python3 inputs.py "$D" --jobs 3 --fetch
python3 inputs.py "$D" --jobs 3
python3 replay.py "$D" --jobs 3 --output "$D/replay-01"
```

The output directory must be new. Omitting `--output` compares in memory. Individual analyses can be run with `--only` followed by result basenames, for example `python3 replay.py "$D" --only chain prediction search` for S19A and S07. The [full list](replay.py) covers every committed text output. `power` uses simulated data only. Replay never downloads. No notebook execution, model weights, user credentials or audio redistribution are needed.

Tested under Linux with CPython 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SoundFile 0.13.1 with libsndfile 1.2.2, and xlrd 2.0.1. In a clean local distribution 29 method tests passed, all 310 inputs totaling 2,335,318,688 bytes passed checks and **69/69** result files matched byte-for-byte. The comparison is intentionally strict. Different numerical libraries can change the text or a near-tie. Inspect the first difference before interpreting any change.

## Reading the record

| Question | Decisions and evidence |
| --- | --- |
| Who entered and which clock? | [Original plan](plan.md), [14-date table](results/records.txt), [clock rules](timing-plan.md), [recount](results/audit.txt) |
| Could shared activity account for the onset result? | [Exact calculation](exact-plan.md), [counts](results/exact.txt), [independent check](results/exact_check.txt), [context](context-plan.md), [cadence](cadence-plan.md) |
| Did the two intact rhythms line up? | [Shape plan](shape-plan.md), [grid](results/geometry.txt), [recurrence](results/recurrence.txt), [sensitivity](ceiling-plan.md), [forecast](phase-plan.md), [alternatives](alternatives-plan.md) |
| How can the count be bounded? | [First bound](bounds-plan.md), [remaining cases](limit-plan.md), [ambiguous membership](subset-plan.md), [small checker](verifier-plan.md) |
| Could erroneous annotations rescue it? | [Edits](edits-plan.md), [continuous search](continuous-plan.md), [independent-date imputation](imputation-plan.md) |
| Can sources actually be distinguished? | [Original split](audio-plan.md), [revised split](local-plan.md), [peak detection](detection-plan.md), [profiles](profile-plan.md), [staggered starts](staggered-plan.md), [selection](ascertainment-plan.md) |
| What if a pulse was counted as a click? | [Tail](tails-plan.md), [subtraction](residual-plan.md), [other files](other-audio-plan.md), [copy sensitivity](protection-plan.md), [raw channels](signal-review-plan.md) |
| Did a later sound occur? | [Replacement](replacement-plan.md), [long template](chain-plan.md), [transfer](recovery-plan.md), [relaxation](relaxed-plan.md), [forecast](prediction-plan.md), [search](search-plan.md) |
| Could a second receiver change the answer? | [Simultaneous tags](paths-plan.md), [May pair](double-plan.md), [Mauritius](array-plan.md), [Hawaiʻi](hawaii-plan.md), [continuous search](hawaii-blind-plan.md), [band checks](array-bands-plan.md) |
| Could the same timing fit at C? | [Continuous range](position-plan.md), [fixed changes](sequence-plan.md), [movement](tolerance-plan.md), [interpretation](position.md) |
| Could we test a third participant? | [Eligibility and power](listener-plan.md), [real opportunities](results/listener.txt), [simulation only](results/power.txt) |

Later plans say which outcomes had already been viewed. Failed implementations and intermediate ceilings remain visible. In particular, 13 in older bounds is conservative, superseded by 12. The timing result uses fixed recorded assignments. None of the candidate replacements has been applied to the primary table.

## Sources and rights

The repository's [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/b0a7707034a45e5b70009126d512564daf532780/SOURCES.md) gives collection histories and prior reuse. Original project work follows the repository [MIT license](../../LICENSE). Outside recordings and tables remain with their stewards under their own terms. This branch contains links, code and derived results. It does not redistribute those external datasets.

* **S19A, 1 CSV.** Maor Assayag, Shane Gero, Orr Paradise and Roee Diamant, [Bioacoustics article](https://doi.org/10.1080/09524622.2026.2684665), [revision aab40e2b](https://github.com/MaorAssayag/coda-sequences-relations-and-prediction/tree/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93). DSWP recordings. Rebuilt click times and local roles from the original table, discarding derived pairing fields. The repository names both MIT and Apache 2.0 in different places. No separate dataset license identified. Link only.
* **S06, 19 MAT files.** Ellen Jacobs, Shane Gero, Chloe Malinka, Pernille Tønnesen, Kristian Beedholm, Stacy DeRuiter and Peter Teglberg Madsen, [movement and depth v2](https://doi.org/10.17632/msvscjgtfp.2) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use original sensor data for depth, timing and availability checks, with precomputed phase and wear tables from @yesetsissenov [#1632](https://github.com/DenisSergeevitch/whales2human/pull/1632).
* **S07, 219 stereo WAV files.** Orr Paradise, Pranav Muralikrishnan, Liangyuan Chen, Hugo Flores García, Bryan Pardo, Roee Diamant, David F. Gruber, Shane Gero and Shafi Goldwasser, [WhAM](https://arxiv.org/abs/2512.02206), [DSWP clips at a2e5d6d](https://huggingface.co/datasets/orrp/DSWP/tree/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We filtered, aligned and compared waveforms and made private synthetic mixtures. The primary S19A, S06 and S07 data reuse the same Dominica Sperm Whale Project events.
* **S04, 30 FLAC and 30 XLS files.** Guy Gubnitsky, Yaly Mevorach, Shane Gero, David F. Gruber and Roee Diamant, [study](https://doi.org/10.1038/s41598-025-97009-z), [worksheets](https://drive.google.com/drive/folders/18QCPA8cVxPD4j2qKmZoVAfSkJGHuSi5K) and [audio](https://drive.google.com/drive/folders/1Q6jTnLI9OhtLmjRDMKodFG4sNUi2bCUE). DSWP, 20 and 23 May 2018. Separate dataset terms unclear. Aggregate results only. The simultaneous-view check uses both tags deliberately and counts each exchange once. Credit @egbred for [#749](https://github.com/DenisSergeevitch/whales2human/pull/749) and @gulldan for [#2795](https://github.com/DenisSergeevitch/whales2human/pull/2795).
* **S08, 4 six-channel FLAC files.** NOAA Pacific Islands Fisheries Science Center [HICEAS 2017 data](https://doi.org/10.25921/e12p-gj65), [DCLDE annotation and reuse guidance](https://www.soest.hawaii.edu/ore/dclde/dataset/). Original waveform checks on 19 July and 18 September with repository-derived detection tables and @gulldan's [#2686](https://github.com/DenisSergeevitch/whales2human/pull/2686) pulse measurements. This revisits the selected development dates. Follow archive terms.
* **S130, 7 files.** Lara Berkenbaum, Hervé Glotin, François Sarano, Walter M. X. Zimmer, Véronique Sarano, Olivier Adam and Pascale Giraudet, [preprint](https://arxiv.org/abs/2609.12593v1), [CIAN collection](https://cian.lis-lab.fr/pub/CIANSCAPE/JASA_Physeter_VocalSparring/). Credit Longitude 181, Un Océan De Vie and Label Bleu Productions. Four tables, data dictionary and two original multichannel sounds, 4 May 2023. No video, no external code execution and no redistribution. Separate terms unclear. See [#2545](https://github.com/DenisSergeevitch/whales2human/pull/2545) for earlier track checks.
