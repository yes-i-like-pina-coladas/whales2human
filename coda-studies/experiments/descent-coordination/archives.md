# Search for synchronized receivers

25 December 2026 · [Receiver audit](listener.md) · [Source ledger at the review revision](https://github.com/DenisSergeevitch/whales2human/blob/b0a7707034a45e5b70009126d512564daf532780/SOURCES.md#which-recordings-overlap) · [Project data-request register](https://github.com/DenisSergeevitch/whales2human/issues/1062)

**Search outcome.** I could verify recordings of overlapping streams on multiple sensors. I could not verify an open, independent sample of social codas with two identified callers, both direct arrivals at an identified third animal, timing precise enough to resolve 150 ms, and continuous observations of that animal around the event. The distinction matters for this question. A publicly reported simultaneous deployment is a lead. It need not include public audio, enough social calls, an identified target or usable clocks.

## What was checked

The earlier listener inventory covered general tag, coda, localization, Gulf of Mexico and named-deployment queries. This pass focused on actual missing receivers, possible new releases and the evolving repository. Counts below describe metadata results including duplicates and irrelevant items. They are a search log, with no claim of exhaustiveness.

| Service | Search on 25 December | Outcome |
| --- | --- | --- |
| [DataCite](https://api.datacite.org/dois) | `("sw15_061" OR "sw15_090" OR "sw15_091" OR "sw16_133" OR "sw02_254" OR "SWSS" OR "Dominica Sperm Whale Project" OR "sperm whale codas") AND (acoustic* OR simultaneous OR click* OR coda* OR DTAG* OR tag* OR audio)` | 50 records. Included reanalyses, satellite tracking and sighting tables. |
| DataCite | Exact strings sw02_254a, sw02_254b, sw02_254c, sw15_061b, sw15_090a, sw15_090c, sw15_091a and sw15_091b joined by OR | Zero records for this spelling. |
| [OpenAlex](https://api.openalex.org/works) | `sperm whale synchronized tags communication codas multiple simultaneous receivers` from 2025 | 10 works. A second query was rate limited. |
| [Crossref](https://api.crossref.org/works) | Bibliographic query `sperm whale synchronous recordings animal borne hydrophones communication` from 2025 | First 35 results reviewed. |
| [GBIF](https://api.gbif.org/v1/dataset/search?q=Sperm%20Whale%20Seismic%20Study) | Sperm Whale Seismic Study | 23 results. BOEM entries cover photo ID, sightings, tracks and Argos telemetry. |
| [Figshare](https://api.figshare.com/v2/articles) | Article DOI 10.1242/jeb.246442 | No returned articles from this filter. The movement deposit itself is on Mendeley. |
| [GitHub](https://github.com/DenisSergeevitch/whales2human/pulls) | Current source ledger, pull requests, [#1062](https://github.com/DenisSergeevitch/whales2human/issues/1062) and first 100 repository results for `"sperm whale" pushed:>=2026-12-19` | Reviewed additional source and timing work including [#2795](https://github.com/DenisSergeevitch/whales2human/pull/2795), [#2858](https://github.com/DenisSergeevitch/whales2human/pull/2858), [#2924](https://github.com/DenisSergeevitch/whales2human/pull/2924) and [#2940](https://github.com/DenisSergeevitch/whales2human/pull/2940). |

Queries to Dryad, Zenodo and Harvard Dataverse were retried, with HTTP 403, HTTP 400 and a non-JSON response respectively. DataONE returned 503. These are access limitations. A missing catalog record cannot establish that a recording is absent. No requests for private material were sent. No field interventions were undertaken.

## Prioritized leads

1. **Dominica, 2 and 31 March 2015.** The 061a/b/c and 090a/b/c sensors are the most immediately relevant leads because eight known descent pairs have nominal coverage. Full continuous tag audio, a direct-path match for each source at the third tag, attachment intervals and clock drift calibration could turn them into a feasibility sample. All of these dates have been seen. For an independent test, reserve other encounters. The reciprocal 1 April pairs are good two-source comparators.
2. **Gulf of Mexico, 11 September 2002.** [Johnson, Miller and Tyack, p. 128](https://www.europeancetaceansociety.eu/sites/default/files/ECS%20Conference%20Proceedings%2017%202003.pdf#page=132) describe over eleven hours of three simultaneous acoustic tags. [BOEM report](https://espis.boem.gov/final%20reports/3041.pdf#page=128) · [Public click inventory](https://github.com/TiagoAMarques/SpermWhaleCueRates/tree/f35af43d1978877a95bf832dc5c2b2725512b377). The priority identifiers are sw02_254a/b/c. These are foraging observations. The presence of suitable social codas and release of continuous audio on three clocks remain unverified. [Satellite telemetry](https://doi.org/10.82144/e7ae4779) cannot supply pressure waveforms.
3. **May 2018, Hawaiʻi and Mauritius.** Read and tested original acoustics for the candidate pairs, array windows and named sparring tracks in [the receiver report](listener.md). They inform separation and propagation. We found no simultaneous third identified listener in those materials.
4. **Other contexts.** The [Norwegian foraging data](https://doi.org/10.17630/73a5ddb2-78b0-4e99-a56b-6fc6c48e8a7b), [WhaleSonic array](https://doi.org/10.3929/ethz-b-000722140), [birth annotations](https://doi.org/10.1038/s41598-025-27438-3) and [birth drone deposit](https://doi.org/10.7910/DVN/SWIHAN) were leads in the earlier listener investigation. They do not provide a verified independent combination of the social signals, caller attribution and synchronized recipient audio required here. We did not add their previously analyzed events to this study.

A useful archive record should document tag serial and animal assignment, attachment confidence, channel geometry, recording gaps, sample clocks and resets, known aliases, movement channels, and whether both signals can be localized at C. Check recording overlap and the project register before any separately authorized outreach.
