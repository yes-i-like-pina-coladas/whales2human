# Two small recounts from one click table

**Can close starts predict the third voice’s next call?** Five clicks appeared in four of five recorded returns after close starts and three of five after staggered starts. Keeping only the date with returns under both conditions gives one of two versus three of five. One to six other calls started before each of those ten returns. The recordings leave causal influence unresolved.

This kit also checks a narrower hypothesis about how clicks fit into gaps during descent. Only four of 42 pairs reached the best tenth. Under the fixed annotations, up to 2 ms of error on each click allows at most 12. It would take 22 to reach a majority.

## Run all six checks

Read [source credits and terms](descent/README.md#credits-and-terms) before downloading the [2.26 MB S19A marks table](https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv). Save it as `marks.csv` outside this directory or use an existing unmodified copy. The expected SHA-256 begins with `17b37605`. Use standard Python 3.12 from this directory. No audio, Git checkout, network connection or extra library is required to run the check.

```sh
python3 -I -S check_marks.py /path/to/marks.csv
```

Look for six matched files. The [runner](check_marks.py) verifies the full input digest, launches each study and compares its output to the supplied text. Further instructions explain the assumptions and how to repeat individual calculations.

- [Descent](descent/README.md) includes the S06-derived project bout labels.
- [Third coda](third/README.md) includes the project's [deployment list](third/deployments.csv) for the same dates. The four supplementary checks cover timing margins, shared clicks, first intervals and whether sound could have arrived in time.

The programs share an analyst and data. A successful replay checks the calculations only. The studies are by @yes-i-like-pina-coladas with OpenAI Codex. Please credit the Dominica Sperm Whale Project, Maor Assayag and colleagues, Ellen Jacobs and colleagues and the whales2human contributors as detailed in both guides. The included project labels remain unchanged. The MIT license covers the project work. External material retains its own terms.

[Five-study release](https://github.com/yes-i-like-pina-coladas/whales2human/releases/tag/coda-studies-2026-12-26) · [Descent submission](https://github.com/DenisSergeevitch/whales2human/pull/3322) · [Third-coda submission](https://github.com/DenisSergeevitch/whales2human/pull/3323)
