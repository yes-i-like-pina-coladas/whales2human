# T02 · Coda arrivals and overlapping rhythms

For full reconstruction use the [complete contributor tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26). This focused reading copy omits some sibling programs and reference tables. [Collection instructions](../../README.md).

[Results, errors and limits](../../theories/failed/arrival-overlap.md) · [Initial plan](plan.md) · [Further tests](followup.md) · [Controls](challenges.md) · [Merged shapes](templates.md) · [Next click during a call](within.md)

Analysis for @yes-i-like-pina-coladas by Codex. Base [a740827](https://github.com/DenisSergeevitch/whales2human/tree/a74082777d5734dc411501388db429e3ce406e49). This is an exploratory reanalysis. The initial local plan was recorded in 6c50663, timing implementation details in c2edcce, then the follow-ups were added in stages as earlier results became known. The original local identifiers describe that sequence. The [publication note](plan.md#publication-note-26-december-2026) links the preserved first plan. These are familiar records and do not supply a blind biological replication.

## Required files

Obtain the listed 293 originals from their stewards in a private directory D. Keep the four subdirectory names below. No dataset or derived event table is distributed. All analyses start from the original releases. Hashes are checked on read. No manual classification or editing of the records is required.

* **S19A** · Assayag, Gero, Paradise and Diamant (2026), [Exploring statistical relations between coda sequences of Dominica sperm whale pairs](https://doi.org/10.1080/09524622.2026.2684665). Save the [retagged CSV](https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv) in `S19A/` with its original name. We used role, time, count and inter-click gaps. Hash in [records.py](records.py). Separate dataset terms unclear.
* **S06** · Jacobs, Gero, Malinka, Tønnesen, Beedholm, DeRuiter and Madsen (2024), [The active space of sperm whale codas](https://doi.org/10.1242/jeb.246442), [Mendeley Data v2](https://doi.org/10.17632/msvscjgtfp.2) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Put the 13 MAT files for `106a 114b 119a 061b 078a 085a 090b 091a 097a 100a 103a 115b 134a` in `S06/`. See [names and hashes](../translator/sensors.sha256), including the 12.5 Hz file named `sw16_134aprh13.mat` for 134a. We used recording length, depth, vertical speed and pitch.
* **S04** · Gubnitsky, Mevorach, Gero, Gruber and Diamant (2025), [Automatic detection and annotation of eastern Caribbean sperm whale codas](https://doi.org/10.1038/s41598-025-97009-z). Put the 30 [XLS worksheets](https://drive.google.com/drive/folders/18QCPA8cVxPD4j2qKmZoVAfSkJGHuSi5K) and matching 30 [FLAC recordings](https://drive.google.com/drive/folders/1Q6jTnLI9OhtLmjRDMKodFG4sNUi2bCUE) directly in `S04/`. See [worksheet hashes](../inputs.sha256), [extra views](../sensor-shape.sha256) and [audio hashes](../may-audio.sha256). We used timing and role columns, recording bounds and transient comparisons. Separate dataset terms unclear.
* **S07** · Paradise, Muralikrishnan, Chen, Flores García, Pardo, Diamant, Gruber, Gero and Goldwasser (2025), [WhAM](https://arxiv.org/abs/2512.02206), [DSWP release a2e5d6d](https://huggingface.co/datasets/orrp/DSWP/tree/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Download `1204.wav` through `1422.wav` inclusive into `S07/` using the pattern [1204.wav](https://huggingface.co/datasets/orrp/DSWP/resolve/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be/1204.wav). [Checksums](../stereo-caller-label.sha256). We used @egbred's [stereo delay method](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/experiments/stereo_caller_label.py) from [#914](https://github.com/DenisSergeevitch/whales2human/pull/914), including its exclusion of clip 1390 from matching.

Credit for fieldwork belongs to the [Dominica Sperm Whale Project](https://www.thespermwhaleproject.org/) and recording teams. See the [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/a74082777d5734dc411501388db429e3ce406e49/SOURCES.md#which-recordings-overlap) for the annotation teams, including Project CETI, and overlapping material. Other tags, S06 sensors and S07 clips of the same encounter add no independent dates.

## Replay

From the repository or extracted study root, set D to the private input directory. Use Python 3.12.14 with NumPy 2.3.5, SciPy 1.17.0, xlrd 2.0.1 and soundfile 0.13.1. Install FFmpeg 7.1.5 on the command path. Leave Python assertions enabled. Use a fresh private output directory. The working tables in O contain per-record results.

```sh
set -eu
P=experiments/arrival-overlap
: "${D:?Set D to the input directory first}"
O=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$P/test_methods.py"
python3 "$P/run.py" "$D" "$O" > "$O/out.txt"
python3 "$P/check.py" "$D" "$O" > "$O/check.txt"
python3 "$P/more.py" "$D" > "$O/more.txt"
python3 "$P/robust.py" "$D" > "$O/phases.txt"
for name in challenges templates within correction substitute
do
  python3 "$P/$name.py" "$D" > "$O/$name.txt"
done
printf 'Private output in %s\n' "$O"
```

The five unit tests use synthetic trains only. For the real records expect 23,850 clocks, 14 reciprocal pairs, 441 eligible overlaps, 369 returns, 332 template matches and 423 next-click outcomes. Codes 106, 091 and 140 identify the three groups by their first tag day. The start model's five gain columns are opening, older opening, future opening, third click available and post-pause click. The three top-tenth counts per row in check.txt give the observed count, the count allowing ±2 ms and the number of returns.

The independent code in [check.py](check.py) reads the private tables, recounts clocks with sorted array searches, verifies the two short delays with decimal arithmetic and scores every overlap with explicit gap enumeration. It shares the input loader and stereo measurements. The template checks compare two calculations of normalized distance. The next-click check uses a second event index and truncates future marks. All of these check implementation consistency. They cannot detect every annotation error or establish causal effects.
