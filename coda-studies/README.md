# When calls overlap

**Five studies of sperm whale codas** · 26 December 2026 · [Research release](https://github.com/yes-i-like-pina-coladas/whales2human/releases/tag/coda-studies-2026-12-26) · [Full repository at this tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26)

Open [index.html](index.html) after extracting the archive. It works offline with JavaScript enabled. Two print briefings cover [the third coda](output/pdf/third-coda-brief.pdf) and [a coda in progress](output/pdf/one-more-click.pdf).

**The recordings do not establish that two simultaneous callers change a third whale’s next coda.** The most promising exchange gave 5.05 ms prediction error for a combined pattern. Adding the two individual timing effects gave exactly the same prediction. Every scorable exchange had a similar tie with at least one simpler forecast. The [next test](next-test.md) looks for cases where the forecasts diverge before the response is observed.

| Question and report | Result | Record |
| --- | --- | --- |
| [Do the clicks fit each other’s gaps?](overlap.html) | 56 of 441 overlaps in the best tenth for gap filling | [Evidence](theories/failed/arrival-overlap.md) · [Replay](experiments/arrival-overlap/README.md) · [#3319](https://github.com/DenisSergeevitch/whales2human/pull/3319) |
| [Does a third voice join in?](comparison.html) | 20/52 vs 14/33 third-role returns after overlap vs shorter or no overlap | [Evidence](theories/failed/third-listener.md) · [Replay](experiments/third-listener/README.md) · [#3320](https://github.com/DenisSergeevitch/whales2human/pull/3320) |
| [Are close starts special during descent?](descent.html) | 4 of 42 descent pairs in the best tenth, with 4.27 expected | [Evidence](theories/failed/descent-coordination.md) · [Replay](experiments/descent-coordination/README.md) · [#3322](https://github.com/DenisSergeevitch/whales2human/pull/3322) |
| [What does the third voice say next?](third-coda.html) | 4/5 vs 3/5 five-click returns after near vs staggered starts | [Evidence](theories/current/third-coda.md) · [Replay](experiments/third-coda/README.md) · [#3323](https://github.com/DenisSergeevitch/whales2human/pull/3323) |
| [Can a caller adjust a coda in progress?](one-more-click.html) | −0.52 ms waiting score difference, with +20 ms predicted | [Evidence](theories/current/coda-in-progress.md) · [Replay](experiments/coda-in-progress/README.md) · [#3324](https://github.com/DenisSergeevitch/whales2human/pull/3324) |

The broad overlap comparison and the descent test share recordings. The third-role studies also reuse dates, releases and recorder views. None of the counts above can be pooled to increase the independent sample. The five-click comparison reverses direction on the only date with returns under both conditions. One to six other calls started before each of the ten returns. C’s next call was never the group’s next turn in that comparison. Rare responses and missed interruptions remain possible.

## Reproduce the headline checks offline

Use CPython 3.12 from the extracted directory, without optimization. These commands do not download data. The first checks the summaries for all five studies, then reconstructs the waiting and timing comparisons from the saved evidence. The next two check which predictions could differ without knowing the response.

```sh
python3 -I -S check.py
python3 -I -S experiments/coda-in-progress/separable.py --check experiments/coda-in-progress/results
python3 -S experiments/coda-in-progress/verify_separable.py experiments/coda-in-progress/results
python3 -I -S planning.py
python3 -I -S future/screen.py --self-test
```

Expect 56 placements in 441 pairs, 20/52 versus 14/33 returns, four observed wins with at most 12 of 42 under retiming, 4/5 versus 3/5 five-click returns, and a −0.52 ms mean waiting contrast. Across both labelings and two timing features the screen finds 26 ties. These are repeated comparisons on overlapping material. The planning probabilities concern a hypothetical study. On Linux, run `sha256sum --check --quiet SHA256SUMS` to check the extracted files.

## Rebuild from source

The study scripts, selected summaries and researcher credits are here. For a full rebuild use the [complete tagged repository](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26) and the five replay guides above. That checkout includes the sibling tools and reference files on which the studies depend. The focused archive omits most sibling files, original audio, sensor streams, annotations and external datasets. Keep downloads outside the checkout and check the [sources and terms](CREDITS.md) before acquiring anything. Every external dataset retains its own terms.

```sh
git clone --branch coda-studies-2026-12-26 --depth 1 --single-branch https://github.com/yes-i-like-pina-coladas/whales2human.git coda-research
cd coda-research
git rev-parse HEAD
# Expected commit f3bdeed6fc18d1c91b09a381ab8f197d460f5c65
```

The [two small recounts](quick/README.md) start with less than 3 MB of input and standard Python. They are a faster way to check the two central counts from original labels. The package also provides [the 114 matched examples](cases.csv), [the original measurement checks to prioritize](listening-guide.md), [a private inventory template](future/README.md) and [a generator for blind review](blind/README.md). No new reader responses or field measurements were collected.

## What this archive preserves

[Publication revisions](revisions.tsv) identify the exact fork commits, the original study bases, the tested upstream revision and the full collection. The [development record](history.tsv) gives local commit subjects and dates. Local IDs describe a chronology, without public registration. The research branches preserve the first plan text and consolidate later development. For the last study the original [protocol revision inventory](checks/plan-dates.tsv) and [changes](checks/plan-changes.diff) give additional detail before publication notes were appended.

The [verification record](checks/README.md) separates reproducibility from biological replication. The studies are by @yes-i-like-pina-coladas with OpenAI Codex. The results are exploratory and presented for review. The collection was released on the contributor fork. Only the upstream maintainers can decide acceptance in [whales2human](https://github.com/DenisSergeevitch/whales2human).
