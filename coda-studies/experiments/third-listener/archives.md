# Which public recordings could resolve a three-whale response?

Search on 22 December 2026. A direct test requires two distinguishable senders, observation of the combination at C, and a separately measured response by C on the same timeline. The movement might be a change of heading, diving or a new vocalization. A shared recorder clock alone does not establish a shared percept.

## Search and eligibility

I looked in [DataCite](https://api.datacite.org/dois), [OpenAlex](https://api.openalex.org/works), public GitHub repositories including Project CETI, the [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/SOURCES.md), and related work including [#51](https://github.com/DenisSergeevitch/whales2human/pull/51), [#106](https://github.com/DenisSergeevitch/whales2human/pull/106), [#171](https://github.com/DenisSergeevitch/whales2human/pull/171), [#490](https://github.com/DenisSergeevitch/whales2human/pull/490), [#641](https://github.com/DenisSergeevitch/whales2human/pull/641), [#914](https://github.com/DenisSergeevitch/whales2human/pull/914) and [#1230](https://github.com/DenisSergeevitch/whales2human/pull/1230). No new sample was reserved. The raw recordings for some published observations may still be held by the authors. Only open files were used. No data requests were sent.

The DataCite searches used the following Boolean queries. The first three were restricted to datasets. The counts include repeated versions and irrelevant material including molecular studies. These are search results, not counts of usable releases.

| Scope | Results | Query |
| --- | ---: | --- |
| Broad titles | 457 | `titles.title:"sperm whale" OR titles.title:"sperm whales" OR titles.title:"Physeter macrocephalus"` |
| Signals | 122 | `("sperm whale" OR "sperm whales" OR "Physeter macrocephalus") AND (coda* OR acoustic* OR vocali* OR tagging OR DTAG* OR synchronized OR sound*)` |
| French and scientific names | 12 | `(cachalot OR cachalots OR physeter) AND (codas OR coda OR enregistrements OR interactions)` |
| Other record types | 40 | `titles.title:(coda OR codas OR "vocal sparring" OR "vocal interaction" OR "hydrophone array" OR "whale interactions") AND ("sperm whale" OR "sperm whales" OR "Physeter" OR "CETI")` |
| Target tags | 0 | Exact strings sw02_254a/b/c, sw05_199a/b/c and sw19_255d, expanded to each individual identifier and joined with OR |
| Gulf | 9 | `("Sperm Whale Seismic Study" OR "SWSS" OR "multiple simultaneous acoustic tagging") AND ("Gulf of Mexico" OR "DTAG")` |

OpenAlex searches included synchronized multiple tags, social interactions, localization, and simultaneous tagging of three sperm whales. Selected leads were checked against their methods, repository layout or source tables. Harvard Dataverse timed out in this search. The preprint's Mauritius Zenodo record did not resolve through the API. Catalog absence or a failed download says nothing about whether an original exists.

## What was usable

| Source | Available evidence | Decision |
| --- | --- | --- |
| Dominica 2014–16, [S01](https://doi.org/10.1038/s41467-024-47221-8), [S19A](https://doi.org/10.1080/09524622.2026.2684665), [S06](https://doi.org/10.17632/msvscjgtfp.2) and [S07](https://huggingface.co/datasets/orrp/DSWP) | Local caller labels, tag-aligned click times and movement. A limited stereo block on one date. | Tested the next annotated role and, separately, movement on a third potential receiver. Zero eligible movement pairs fell in the stereo block. Shared dates across releases. |
| Dominica 2023 [birth audio annotations](https://doi.org/10.1038/s41598-025-27438-3) and [drone data](https://doi.org/10.7910/DVN/SWIHAN) | The tracks in the audio annotations are reproducible purely from timing. [Earlier clock audit](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/experiments/birth-listeners-plan.md) and [video code](https://github.com/Project-CETI/whale-birth-data-and-analysis-suite). | Verified the audio labels. No independently aligned source-to-video identity map or precise time link obtained. No drone outcome scored. |
| Norway [2005](https://doi.org/10.17630/73a5ddb2-78b0-4e99-a56b-6fc6c48e8a7b) and [2019](https://doi.org/10.1016/j.marpolbul.2025.117742) | Three concurrent tag records per encounter, with [event and click times for 2005](https://doi.org/10.3389/fevo.2018.00200). | Tested feeding activity plus depth. No verified path from each source to C. No social-call inference. [Range and assignment audit](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/theories/failed/norway-pair-separation.md). |
| Mauritius [audiovisual sparring study](https://arxiv.org/abs/2609.12593), Berkenbaum et al. (2026) | Synchronizes video with three hydrophones. The paper describes two focal animals, Ali and Daren. | A useful approach to assigning sound to animals. No validated third recipient track identified. |
| Norway [WhaleSonic](https://doi.org/10.3929/ethz-b-000722140), [four-channel annotations](https://doi.org/10.5281/zenodo.19143485), [Hawaii DCLDE](https://www.soest.hawaii.edu/ore/dclde/dataset/) and [Bahamas AUTEC](https://doi.org/10.82144/55546033) | Multiple receivers or group detections. | Useful for source localization. No three identified animals with paired receiver-side movement established in the materials checked. |
| [Sperm whale PAM](https://doi.org/10.5281/zenodo.22879231), [forehead acoustics](https://doi.org/10.5281/zenodo.25462167), [archival dive tags](https://doi.org/10.5441/001/1.rj857167) | Presence labels, simulated pressure traces or dive measurements respectively. | No matched third-listener evidence identified. |

## Best archive to pursue

[Johnson, Miller and Tyack (2003), p. 128](https://www.europeancetaceansociety.eu/sites/default/files/ECS%20Conference%20Proceedings%2017%202003.pdf#page=132) report **over 11 hours** of simultaneous DTAG recordings on three sperm whales in the Gulf of Mexico on 11 September 2002. Each recorder picked up clicks of the other whales. Orientation and pressure were recorded at the same time. The proceedings file was verified against S344J, SHA-256 `dc0f0b85edab170166b375f7c5e39be04a7e6088a029b63ff32c3906dc530824`.

The [annual report](https://espis.boem.gov/final%20reports/3041.pdf#page=128), [public click inventory](https://github.com/TiagoAMarques/SpermWhaleCueRates/tree/f35af43d1978877a95bf832dc5c2b2725512b377), and [clock comparison](https://github.com/DenisSergeevitch/whales2human/blob/8f13f38fc71df10b6e41180145b2e83631bbf7d0/theories/failed/gulf-wear-limits.md) leave timing and coverage unresolved. One proposed origin for tag a places its final mark 51 minutes beyond the stated end. The nine Gulf catalog hits concern sightings, telemetry, tracks or photo-identification. I did not locate the complete three-channel animal records with independent clock anchors. No experimental result is attributed to that deployment here.

The first useful inventory request would be for **sw02_254a, b and c**. Ask whether direct arrivals, synchronized clock corrections, continuous depth, orientation and tag attachment records are available together. Check whether there were social codas. The field report documents clicks during foraging and cannot guarantee suitable social exchanges. Even if available this is a single encounter.

For a sharper test use similar pairs of source calls at different relative arrival times at C. Compare simultaneous and staggered arrivals while matching received levels, each source's rhythm, C's previous activity, local noise and the surrounding group. Include both calls alone as controls. Freeze one behavior and horizon before scoring. A reproducible timing-dependent effect would support use of the combination. Evidence about meaning would still require context and further independent checks.
