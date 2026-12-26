# T02 · Two callers and a third potential listener

For full reconstruction use the [complete contributor tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26). This focused reading copy omits some sibling programs and reference tables. [Collection instructions](../../README.md).

[Study report](../../theories/failed/third-listener.md) · [Initial plan](plan.md) · [Checks after scoring](challenges.md) · [Source checks](sources-plan.md) · [Archive search](archives.md)

Exploratory analysis for @yes-i-like-pina-coladas by Codex. Base [8f13f38](https://github.com/DenisSergeevitch/whales2human/tree/8f13f38fc71df10b6e41180145b2e83631bbf7d0). All dates already appeared in earlier work. The initial local plan ac339fb and its implementation notes 6f3d6a7 preceded the scores. Keep the 2023 birth, the two Norwegian trios and the Dominica tag dates distinct. Additional releases of an encounter do not increase the sample.

## Running the tests

Use Python 3.12.14, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3, rdata 1.0.0, xarray 2025.10.1 and soundfile 0.13.1. Run from the repository root or extracted study root. Use the private source folder as D and a new directory as O. Leave Python assertions enabled.

```sh
python3 experiments/third-listener/test_methods.py
sh experiments/third-listener/replay.sh "$D" "$O"
```

All inputs below are external. Keep them outside the checkout. The scripts check SHA-256 values before reading and use no network, author notebooks or fitted models. There is no manual relabeling. The R reader warns that POSIXct/POSIXt classes are returned as underlying numbers. We use seconds on their numeric clocks and verify all timestamps against the 0.1 s grid and consecutive 60 s spacing. Do not apply a local timezone adjustment.

## Input directory and credit

Field collection in Dominica by Shane Gero, the Dominica Sperm Whale Project and collaborators. Credit the release teams below for processing, annotations, collection and curation. Full credits, access terms and shared recordings are in the [upstream source ledger](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/SOURCES.md#which-recordings-overlap). Only the authors' original files listed below are needed. File names at left are relative to D.

| File | Release and use |
| --- | --- |
| `s01.csv` | Sharma, Gero, Payne, Gruber, Rus, Torralba and Andreas (2024), [Contextual and combinatorial structure](https://doi.org/10.1038/s41467-024-47221-8), [Project CETI dialogue CSV](https://raw.githubusercontent.com/Project-CETI/sw-combinatoriality/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/sperm-whale-dialogues.csv). S01 start times, gaps and local roles. |
| `s05.csv` | Aluma, Baron, Barrett, Baumgartner, Beguš and colleagues (2026), [collaborative birth](https://doi.org/10.1038/s41598-025-27438-3), [Haifa CSV](https://drive.google.com/file/d/15y5Yt0IKtH9wzFNWkyzNdDUnhp-a62Kn/view). S05 timing and track audit only. Article CC BY-NC-ND 4.0. |
| `S19A/dswp-2014-2016-retagged-maor-2025.csv` | Assayag, Gero, Paradise and Diamant (2026), [coda sequences](https://doi.org/10.1080/09524622.2026.2684665), [pinned table](https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv). Use tag-local times, roles, recording and intervals within and between clicks. |
| `S06/` and `secondary/S06/` | Jacobs, Gero, Malinka, Tønnesen, Beedholm, DeRuiter and Madsen (2024), [The active space of sperm whale codas](https://doi.org/10.1242/jeb.246442), [Mendeley Data v2](https://doi.org/10.17632/msvscjgtfp.2) CC BY 4.0. Select by [MAT manifest](../translator/sensors.sha256). In the first directory use 106a 114b 119a 061b 078a 085a 090b 091a 097a 100a 103a 115b 134a. In the second use 106b 114a 119b 078b 078c 090a 091b 100b. Read pressure, pitch and fs. |
| `S07/1204.wav` through `S07/1422.wav` | Paradise, Muralikrishnan, Chen, Flores García, Pardo, Diamant, Gruber, Gero and Goldwasser (2025), [WhAM](https://arxiv.org/abs/2512.02206), [DSWP snapshot](https://huggingface.co/datasets/orrp/DSWP/tree/a2e5d6dd02fc60343e1288c33314e14e8b7aa5be), CC BY 4.0. Include all 219 [pinned clips](../stereo-caller-label.sha256). Reuse @egbred's [stereo reader](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/experiments/stereo_caller_label.py) and [#914](https://github.com/DenisSergeevitch/whales2human/pull/914) scope including the skip of 1390 during matching. |
| `mtab.Rd` | Isojunno and 2005 and 3S field teams (2020), [S148M](https://doi.org/10.17630/73a5ddb2-78b0-4e99-a56b-6fc6c48e8a7b), [minute file](https://pure.st-andrews.ac.uk/ws/portalfiles/portal/266434262/Manuscript_mtab_etab.Rd), CC BY 4.0. Use the three 199 tags, Session = Baseline, depth, time, nBUZZ. |
| `Norway.Rdata` | Wensveen, Isojunno, Kvadsheim, Lam, Curé, von Benda-Beckmann and Miller (2025), 3S-2019-OPS teams, [S160W](https://doi.org/10.1016/j.marpolbul.2025.117742), [pinned data](https://raw.githubusercontent.com/PaulWens/sperm-whale-RL-v-Distance/0a36e4c7cccc514bf19796b3ae5f087bda9d4904/Supplementary_data.Rdata). Use 255b/c/d baseline mask, time and buzz starts, depth on b/c only. |
| `buzz.zip` and `clicks.zip` | Isojunno and Miller (2018), [Movement and Biosonar Behavior During Prey Encounters](https://doi.org/10.3389/fevo.2018.00200). Field and annotation credit to Johnson, Madsen, 3S teams and authors. [S101B Data Sheet 1](https://public-pages-files-2025.frontiersin.org/articles/417124/file/Data_Sheet_1.ZIP/417124_supplementary-materials_datasheets_1_zip/1) for buzz starts and durations and [S243C Data Sheet 2](https://public-pages-files-2025.frontiersin.org/articles/417124/file/data_sheet_2.zip/417124_supplementary-materials_datasheets_2_zip/1) for individual click detections. Keep the ZIPs intact. Use the 2005 origins from [S95T](https://doi.org/10.1016/j.jembe.2007.10.010), Teloni, Johnson, Miller and Madsen (2008), with the same −7,200 s correction for all three tags as in S148M. |

Independent redistribution terms are unclear for S01, S05, S19A, S160W, S101B and S243C. No raw tracks, clips or event tables are supplied. The sensor and stereo manifests include extra names for other studies. Only the listed 247 originals are used. Pins for the tables and ZIPs are in social.py, norway.py and peaks.py.

## Output checks

* social.txt and social_checks.txt give 85 third-role outcomes and 80 depth forecasts. Look for zero eligible later vocal cases. The three model errors correspond to the baseline, overlap with score availability, then the centered phase score. For the vocal model gains are absolute reductions in Brier error. For depth they are percentage reductions in mean absolute error. A negative gain means higher error.
* sources.txt gives the pulse-interval check on those 80, then separate alternate views. The alternate panels are correlated with the first.
* norway.txt and audit.txt give 1,983 earlier and 464 later opportunities for the primary forecast. The prior version omitted the final eligible donor minute on some tracks (1,981 and 462). The direct endpoint check exposed the error. Both versions missed the forecast criteria. The fixed version agrees across both indexing methods and alternative numerical solvers. The last part of audit.txt is explicitly synthetic.
* events.txt and peaks.txt give 25 stable overlaps, 24 nearby non-overlaps and 46 conditional opportunities after exclusions. The second method enumerates all pairs with array operations. The timing control uses the same shift of the candidate listener series for each role in a draw. It is a descriptive check within one encounter.
