# How the evidence was checked

**Release verification** · 26 December 2026 · [Collection](https://github.com/yes-i-like-pina-coladas/whales2human/releases/tag/coda-studies-2026-12-26) · [Back to the guide](../README.md)

A repeat run on the same material tests whether the programs produce the recorded results. The same analyst prepared and reran them. These checks do not provide independent observations, a blind human assessment, validation of caller identity or a test of what a whale actually heard.

## Source-data replays

We ran each study from its own publication revision on Linux using CPython 3.12.14 and the versions in its replay guide. Separate source files were supplied locally. Input counts overlap. The **CI** column links to GitHub’s project workflow. The last column records the separate source-data reruns. GitHub’s workflow does not download and analyze all of those datasets.

| Guide | Review | Revision | CI | Local replay |
| --- | --- | --- | --- | --- |
| [Placement](../experiments/arrival-overlap/README.md) | [#3319](https://github.com/DenisSergeevitch/whales2human/pull/3319) | [`0d4f3a7765`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/0d4f3a77659bb5097d2dae1537b373de45394db4) | [Run](https://github.com/DenisSergeevitch/whales2human/actions/runs/51927814484) | 9 output files reproduced byte for byte. |
| [Third role](../experiments/third-listener/README.md) | [#3320](https://github.com/DenisSergeevitch/whales2human/pull/3320) | [`4d4fd2f88e`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/4d4fd2f88e3e53fb9c8845c3c98c777ba8c5ba28) | [Run](https://github.com/DenisSergeevitch/whales2human/actions/runs/51927816630) | 7 output files reproduced byte for byte. |
| [Descent](../experiments/descent-coordination/README.md) | [#3322](https://github.com/DenisSergeevitch/whales2human/pull/3322) | [`6f0b72b87f`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/6f0b72b87fa0fc98fdb82713e3673aa05ca7f047) | [Run](https://github.com/DenisSergeevitch/whales2human/actions/runs/51927814921) | 69/69 outputs matched exactly |
| [Third coda](../experiments/third-coda/README.md) | [#3323](https://github.com/DenisSergeevitch/whales2human/pull/3323) | [`bc7d59ffa8`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/bc7d59ffa863fb42d367723d6577b72268ff25d9) | [Run](https://github.com/DenisSergeevitch/whales2human/actions/runs/51927815378) | Matched 217 tables byte for byte and floor_returns.tsv by SHA-256. |
| [Coda in progress](../experiments/coda-in-progress/README.md) | [#3324](https://github.com/DenisSergeevitch/whales2human/pull/3324) | [`e95bf80538`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/e95bf805383c2d047a949f9d50e68e0f44031692) | [Run](https://github.com/DenisSergeevitch/whales2human/actions/runs/51927813172) | 270 tables checked. 270 byte identical. |

- **Placement.** Five method tests passed. The [nine summaries](arrival-overlap) were compared with newly generated text. Detailed working tables stay with the data.
- **Third role.** Six method tests passed. The [seven summaries](third-listener) matched. The R reader warned about the classes of numeric timestamps. See the [clock checks](../experiments/third-listener/README.md#running-the-tests) before interpreting them.
- **Descent.** All 310 input files were checked. The 29 method tests and the separate [bound calculation](../quick/descent/README.md) use the same definitions of eligible pairs.
- **Third coda.** The full replay needs 498 external files and 26 project references. An additional run covers 107 tests, eight text supplements, the [quick recount](quick.txt) and alternate calculations of key results, including 210 forecast probabilities checked to within 0.0000005. The [large derived table](../experiments/third-coda/README.md#rebuild-the-return-locators) has 33,604 data rows. Its 3,056,016 bytes can be regenerated locally. Its SHA-256 is `c8330b27b043bfc8a9e9a137a5cc0df3e7716a89ebecfa403200bb51019d6a39`.
- **Coda in progress.** The full run checks 375 external files and ten project references. The [output inventory](../experiments/coda-in-progress/outputs.tsv) lists all 270 table hashes. The 114 matched examples in [cases.csv](../cases.csv) comprise 102 main S19A comparisons and 12 S04 comparisons on a separate day. The latter are reported separately.

The small [one-file reproduction](../quick/README.md) needs the original S19A CSV. The [offline checker](../check.py) instead uses the supplied summaries, checks the file manifest and recounts the headline comparisons. A match in either check cannot remove shared recording dates or the assumptions behind grouping the callers.

## Publication record

The contributor tag [`coda-studies-2026-12-26`](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26) identifies commit [`f3bdeed6fc18d1c91b09a381ab8f197d460f5c65`](https://github.com/yes-i-like-pina-coladas/whales2human/commit/f3bdeed6fc18d1c91b09a381ab8f197d460f5c65) with tree `7b8578476d69473dbd48fbb1683b944a126608f2`. Its five parents are the revisions above. The review base was [`a2aac97bdf342700b94b5f4587fc325d2dbad2a6`](https://github.com/DenisSergeevitch/whales2human/tree/a2aac97bdf342700b94b5f4587fc325d2dbad2a6). All ten pairwise merges were clean. Combining the five in forward and reverse order gave identical trees. A merge test says nothing about whether a reviewer will accept the findings.

Each head and the combined checkout passed the project’s change checks, the nine replay-tool tests and all 15 curated offline checks. The upstream base already reported three guide-format warnings and a duplicate S-AZORES-ECHO heading. No new guide errors appeared. The checks cover selected project requirements, with no claim that unrelated studies were rerun.

The [revision map](../revisions.tsv) records the first published plan commit for each study. The [local history](../history.tsv) gives the earlier development sequence. These timestamps document work on previously examined observations. They are not prospective public registrations. The last study’s [plan dates](plan-dates.tsv) and [changes](plan-changes.diff) refer to the original local distribution.

The focused package contains unchanged study programs and selected project dependencies. Its Markdown guides link to the full repository where necessary. See the [link inventory](full-tree-links.tsv) for the destinations. The larger repository is needed for full replays. The [source credits](../CREDITS.md) explain the separate rights for each input.
