# While a coda is in progress

For full reconstruction use the [complete contributor tag](https://github.com/yes-i-like-pina-coladas/whales2human/tree/coda-studies-2026-12-26). This focused reading copy omits some sibling programs and reference tables. [Collection instructions](../../README.md).

[What did we find?](../../theories/current/coda-in-progress.md) · [First plan](plan.md) · [Detailed evidence](evidence.md) · [Sources, reuse and contributors](sources.md) · [Corrections](audit-notes.md)

On 102 entries matched at the same elapsed time in a gap, waiting from 100 to 400 ms averaged **44.34 versus 44.86 ms**. The forecast of at least 20 ms more waiting failed. The specific three-caller case is still under-observed. These are exploratory timing and assignment tests on familiar recordings, with no established causal listener effect. Read [the timing guide](https://github.com/yes-i-like-pina-coladas/whales2human/blob/coda-studies-2026-12-26/theories/current/shared-rhythm.md) before proposing a repeat.

## A quick check

Use this folder as the working directory. We tested on Linux with CPython 3.12.14. The core calculations use the standard library only. You need the rest of the repository at the [tested revision](https://github.com/DenisSergeevitch/whales2human/tree/835a61f30368ccfc757207ba9bd789d2f31db309) or with the same [dependency hashes](references.tsv). Do not use Python optimization. Some checks use assertions.

The [source note](sources.md) explains the original terms and any uncertainties. Keep data and output outside the checkout. Supply the files yourself following [inputs.tsv](inputs.tsv) or use the opt-in HTTPS downloader with a current `curl`. It checks every byte count and SHA-256, follows HTTPS redirects only, and never replaces an existing source. Change the data path if needed.

```sh
D="$HOME/whale-data"
OUT="$(mktemp -d)"
python3 -I -S fetch.py "$D" --stage core --size
# Optional, only if missing and access terms permit
python3 -I -S fetch.py "$D" --stage core --download
python3 -B run.py "$D" "$OUT" --stage core
```

Expected result on the tested system is `11 tables checked. 11 byte identical.` [audit.py](audit.py) is a short stand-alone recount. It independently rebuilds the candidate and control lists, entry contrasts, group omissions and exact sign tails. [verify_news.py](verify_news.py) checks the first-interval calculation. You can run just those two against the saved output.

```sh
python3 -I -S audit.py "$D" ../behaviour-labels/deployments.csv results
python3 -S verify_news.py "$D" ../behaviour-labels/deployments.csv results
```

Look for `wearer 102/107 9 -0.516184 ms tail 0.789062` and `wearer 65 8`. The 107 candidates include five without controls. The 65 opening cases answer a different question.

## Screen new opportunities

Before examining C’s next mark, ask whether the joint rule can predict a time different from C’s prior behavior, each partner separately and their sum. The small [calculator](separable.py) needs only Python’s standard library. The [prefix table](results/opportunities.tsv) has no future C marks. Run these commands from this folder, including from the exported copy without a repository checkout.

```sh
python3 -I -S separable.py --check results
python3 -S verify_separable.py results
python3 -I -S separable.py --arrivals -152.8318 -79.9698 -178.9126 -63.0908 --base 545.8917 --floor 72.9092
python3 -I -S separable.py --arrivals -240 -180 -150 -270 --base 500
```

The four inputs are the two expected second arrival times followed by the two measured second arrival times in the same order, in ms relative to C2. Estimate expectations from prior calls, add the current start times and subtract C2. Both measured times must be at or before zero. Supply the own forecast from a previous isolated C. For the last mark through one second, use a floor of max(0, 136 + later measured arrival) and cap 1000 ms, or give your own limits. Defaults are 0 and 1000. The width defaults to 150 ms, weight to 0.5. Fixed input and outcome allowances default to 5 ms each.

Expect 26 forecast comparisons across two views and two features, each tied with at least one rival. The third command is C1175. The closest rival makes exactly the same prediction. The last command is a synthetic positive check with 30 ms between predictions. The nearest distance is `gap_ms`. If `center_safe` is 1, an observation at the joint prediction stays closer to it than any rival even after the stated outcome uncertainty. If `certified` is 1 this sufficient separation also holds at the perturbed prediction under the separate input budget. Neither flag says the outcome fits. Clocks, identification, lag to react and held encounters need their own checks. See [the design](opportunity-plan.md) and [the finding](evidence.md#can-the-pair-make-a-distinct-prediction-at-all).

## Other stages

Use a virtual environment outside the repository. The [pinned packages](requirements.txt) include NumPy, SciPy, SoundFile, openpyxl and xlrd. SoundFile needs libsndfile. Linux wheels normally supply it.

```sh
python3 -m pip install -r requirements.txt
STAGE=full
python3 -I -S fetch.py "$D" --stage "$STAGE" --size
# Optional as above
python3 -I -S fetch.py "$D" --stage "$STAGE" --download
python3 -B run.py "$D" "$(mktemp -d)" --stage "$STAGE" --jobs 2
```

| Stage | External files | Bytes | Main scope |
| --- | ---: | ---: | --- |
| `core` | 2 | 2,331,401 | S19A, duplicate review, main and opening forecasts |
| `timing` | 17 | 634,831,405 | Core, S01, pressure, clock bounds, simultaneous starts, second recorders |
| `pacific` | 9 | 1,376,170,663 | Hawaiian array only, including the geometry checks |
| `full` | 375 | 3,306,853,245 | All stages, transfers, simulations, stereo clips, spectra and cross-source checks |

[run.py](run.py) has the command order, arguments and stages. Use an empty, new output directory each time. It checks all required digests before analysis, writes process logs to `OUT/logs` and compares regenerated tables to [results/](results/). The full run has 92 commands and 270 tables. The scripts check for byte agreement. Any numeric differences are reported. The comparator accepts at most 1.1 × 10⁻⁷ absolute difference on decimal fields, with exact comparisons on integers and text. Default is one chain at a time. Up to three chains can run concurrently. Some simulations use three workers themselves. Results are small relative to the source files.

[The full index](index.md) gives all 92 commands, their plans and their tables. [The manifest](outputs.tsv) lists table producers, row counts, stage and SHA-256. Core expects 11 tables, timing 75, Pacific 28 and full 270. Each stage checks both the exact set of output files and the hashes of the corresponding saved tables before comparing values.

## Which files answer which question?

| Question | Decision rule and main computation | Start reading here |
| --- | --- | --- |
| Does entry prolong a wait? | [Rule](plan.md), [ties and boundaries](scoring-note.md), [matching](pending.py), [scores](score.py) | [Flow](results/funnel.tsv), [sets](results/cases.tsv), [dates](results/days.tsv), [mean and alternatives](results/pending.tsv) |
| Could prior activity or assignment explain it? | [Controls](checks-plan.md), [credit](credit-plan.md), [context.py](context.py) | [Matching](results/entry_checks.tsv), [single changes](results/single.tsv), [previous examples](results/familiar.tsv) |
| Could we see an interruption? | [Shift and implant](replay-plan.md), [bounds](capacity-plan.md), [common rule](continuum-plan.md) | [Counts, power and missed attempts](evidence.md#can-we-see-an-interruption) |
| What if A and B start together? | [Entry](two-starts.md), [all orders](receiving-both.md), [reaction budget](time-budget.md), [next clicks](after-two.md), [last click](tail-time.md), [design screen](opportunity-plan.md) | [Seven candidates](evidence.md#the-third-whale) |
| Does a new interval help? | [First](news-plan.md), [interior](inside-plan.md), [joint histories](inside-parts.md), [earliest arrivals](early-plan.md) | [Forecast comparisons](evidence.md#what-did-a-new-interval-add) |
| Does another day support it? | [Transfer](transfer-plan.md), [short or long](choice-plan.md), [unlisted peaks](fragments-plan.md) | [Why May looks different](evidence.md#why-may-looks-different) |
| Did the call change later? | [Click times](later-plan.md), [probabilities](suffix-plan.md), [extra click](extension-plan.md), [spectra](spectra-plan.md) | [Later results](evidence.md#did-the-rest-of-the-sequence-change) |
| Are the assignments credible? | [Tiny gaps](tiny-plan.md), [stereo](direction-plan.md), [frequency and interference](collision-plan.md), [ordinary endings](expected-plan.md) | [Sub-sample marks](evidence.md#when-a-short-interval-is-a-data-problem), [C23](evidence.md#the-late-mark-on-row-22) |
| Would another sensor hear the same order? | [Paired tags](coincidence-plan.md), [array](pacific-plan.md), [range](aperture-plan.md), [waveform](sound-order-plan.md), [earlier alternatives](prior-sound.md) | [Hawaiian example](evidence.md#the-hawaiian-array) |

## Reading the files

TSVs use UTF-8, a header, and blank or quoted empty fields for missing values. Use `csv.DictReader(stream, delimiter="\t")`. Lines in S19A and S01 count the header as 1. A panel name and source are part of each key. C is the ongoing role and B the partner. A marks a further partner. The indices k and j count clicks already observed unless a specific file names a target ordinal. In the entry score positive means **more waiting**. In the forecast files positive savings means **less error**. A time on a receiver does not automatically give an emission time.

The first plan preceded scoring. Follow-ups are dated and identify earlier evidence where it affected selection. Rules and audit scripts retain ambiguous cases, shifted schedules and contrary observations. Interpreting signals as direct, identifying an animal and deciding how the original annotators might have coded a fragment remain judgments. The tests do not validate those assumptions. There is no manual relabeling required for the rerun.
