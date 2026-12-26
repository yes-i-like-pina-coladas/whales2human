# When calls overlap

**Five studies of sperm whale codas** · [Research release](https://github.com/yes-i-like-pina-coladas/whales2human/releases/tag/coda-studies-2026-12-26) · [Study guide](coda-studies/README.md) · [Credits and citations](coda-studies/CREDITS.md)

Do two sperm whales starting almost together change what a third whale says next? The recordings leave that question open. A striking improvement in one timing prediction can also be explained by adding the two callers’ separate effects.

**[Download the reports as a ZIP](https://github.com/yes-i-like-pina-coladas/whales2human/archive/refs/tags/coda-reports-2026-12-26.zip)** and extract the folder. Open **`coda-studies/index.html`** locally to explore all five reports, including the 114 matched examples and a calculator for designing a more informative test. JavaScript enables the controls. The reports work offline.

- Read [the third-coda brief](coda-studies/output/pdf/third-coda-brief.pdf) or [One more click](coda-studies/output/pdf/one-more-click.pdf).
- See [what was verified](coda-studies/checks/README.md), [what to test next](coda-studies/next-test.md) and [the source requirements](coda-studies/CREDITS.md).
- To recalculate two results from one public marks file, use [the small verification kit](https://github.com/yes-i-like-pina-coladas/whales2human/archive/refs/tags/coda-checks-2026-12-26.zip). Full replays use the [complete contributor source](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26) and separately supplied recordings and tables.

## Verify the download

From the extracted folder, use standard Python 3.12. The first command checks the 1,157 files listed in [the collection inventory](coda-studies/SHA256SUMS) and recounts the headline comparisons from the supplied summaries. The second runs the screen for distinct forecasts across both sets of labels.

```sh
python3 -I -S coda-studies/check.py
python3 -I -S coda-studies/experiments/coda-in-progress/separable.py --check coda-studies/experiments/coda-in-progress/results
```

## Rebuild the reference archives

GitHub creates its own outer ZIP when you download a tag. Its top-level folder and compression can differ from a contributor ZIP. For the contributor’s exact distribution, run the following command using a new output directory.

```sh
python3 -I -S make_archives.py ../coda-downloads
```

This optional command uses only the supplied files. It writes the two reference ZIPs, both PDF briefs and their [SHA-256 inventory](SHA256SUMS). It verifies every file inside the ZIPs, then compares the archive digests. The release was built with CPython 3.12.14 and zlib 1.3.2. Other compressors may produce different bytes even for identical content. The [annotated source tag](https://github.com/yes-i-like-pina-coladas/whales2human/releases/tag/coda-studies-2026-12-26) records the SHA-256 of this outer inventory as `c1f22f2785f4e8916b5a8603239f36242a8e15e44f86deca80513a65cce99521`.

The studies were prepared by @yes-i-like-pina-coladas with OpenAI Codex for review in [whales2human](https://github.com/DenisSergeevitch/whales2human). The [project license](coda-studies/LICENSE) covers the project work. External data retain their own terms.
