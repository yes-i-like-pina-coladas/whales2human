# Can we recount the third-coda result from scratch?

**Yes.** [quick.py](quick.py) only reads two checksum-pinned CSVs. It uses no packages outside the Python 3.12 standard library, reads no saved results, and has no network access of its own. It reconstructs the ten main outcomes directly from annotations. This is the compact check of the counts in the 25 December 2026 T02 research brief. Work by OpenAI Codex for @yes-i-like-pina-coladas. The findings remain exploratory.

## Two inputs

- **Codas.** Dominica Sperm Whale Project (Shane Gero, participating field crews and collaborators). Maor Assayag, Shane Gero, Orr Paradise and Roee Diamant, [Exploring statistical relations between coda sequences of Dominica sperm whale pairs](https://doi.org/10.1080/09524622.2026.2684665), 2026. [S19A](https://github.com/DenisSergeevitch/whales2human/blob/e9074216d143d58c58021e7c4e18f3390ffa4b39/SOURCES.md#s19a-retagged-deployment), 2,258,170 bytes, version aab40e2. The project mentions MIT. Separate data terms unclear.
- **Attachment bounds.** [Whales2human #1632](https://github.com/DenisSergeevitch/whales2human/pull/1632), [methods](https://github.com/DenisSergeevitch/whales2human/blob/e9074216d143d58c58021e7c4e18f3390ffa4b39/experiments/behaviour-labels/README.md). Provisional on/off times from the S06 pressure and posture records by [Jacobs et al.](https://doi.org/10.17632/msvscjgtfp.2) (2024, CC BY 4.0). 1,429 bytes. Same dates. The project’s MIT license covers the new software. The observations retain their original terms.

After reviewing the terms, use a fresh directory with this script. The following commands fetch only the two CSVs by HTTPS. If already downloaded, pass their paths directly. Nothing in this check downloads the field recordings. The script refuses changed bytes.

```sh
curl -q --retry 4 -fsSL --proto '=https' --proto-redir '=https' -o codas.csv https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv
curl -q --retry 4 -fsSL --proto '=https' --proto-redir '=https' -o deployments.csv https://raw.githubusercontent.com/DenisSergeevitch/whales2human/e9074216d143d58c58021e7c4e18f3390ffa4b39/experiments/behaviour-labels/deployments.csv
python3 -I -S quick.py codas.csv deployments.csv
```

Compare [the expected output](expected.txt). With the two source files, compare automatically on Linux using `python3 -I -S quick.py codas.csv deployments.csv | diff -u expected.txt -`. First answers after B with five clicks give **4/5 versus 3/5**, **1/2 versus 3/5** on the only date with both timings represented among returns, **4/5 versus 4/4** against later overlaps and **6/7 versus 6/7** with quick entries allowed.

## What the script counts

A and B are different local nonwearer labels. C is the tag wearer chosen in advance. Use one primary tag per date. Use full same-scene annotations, no start ties, a 30 s attachment history, a 4 s completion buffer, no potential copies and no cross-click within 2 ms. Remove if the counts are equal, starts are within 2 s and every corresponding gap differs by at most 10 ms. Close starts must be less than 150 ms apart with at least 100 ms shared. Staggered starts put B 150 to 500 ms after A ends. Later overlaps have at least 100 ms shared with a 150 to 500 ms delay from A's start.

The main calculation uses consecutive starts, excludes an active C through one second after both calls finish and takes the first C starting over the next ten seconds. The quick version hides C when selecting pairs, then takes the first C in ten seconds from A, keeping cases where C entered before B in a separate count. Protect the whole window before the next pair. A case without a usable first response is never replaced. Each comparison is selected separately.

The type match uses the supplied rhythm code. A form such as `10i` can cover several click counts. `next` means C is literally the next start after B. `by B` means the first C has already occurred. Unlisted calls cannot establish silence. The comparisons reuse dates and labels. Do not combine the counts as independent trials. No observation here proves who was calling, what was heard, intention or a causal change.

**The recount preserves every supplied mark.** On 2 March, lines 580 and 826 each start within 0.06 ms of another caller’s mark. Giving either disputed sound solely to that caller would turn one five into a four, making 1/2 versus 2/5 on the same date. The full study tests those and other assignments after recomputing eligibility. This short script checks the original count only.

## Check the early exchanges

The two CSVs can also check a narrower timing claim. Run from this directory after the quick count. Neither step needs additional packages.

```sh
python3 -S opening.py codas.csv deployments.csv | diff -u opening.txt -
python3 -I -S credit.py codas.csv deployments.csv | diff -u single.txt -
```

[opening.py](opening.py) checks three apparent overlapping triples before excluding nearby windows. It uses [credit.py](credit.py) and [quick.py](quick.py). The [expected table](opening.txt) allows independent loss of every mark within 10 ms of another train on the same tag. Keep the remaining assignments, assume direct arrivals, a sound speed of at least 1,450 m/s, a maximum 10 m local path from C to the tag, a maximum 20 m from tag to hearing point and 15 ms total marking and interval error. The smallest lower bound from both opening arrivals to C's first emission is **191.61 ms**. The tightest lower bound from C's first emission to either ending is just **5.85 ms**. On these assumptions C both had time to hear the starts and was too early to hear either complete rhythm. Whether C actually listened or reacted is unknown. All examples are from the same day. The calculation does not establish a close start at C, the senders’ emission times or the identities of the callers.

The [single-edit comparison](single.txt) reselects windows after changing credit for one group of nearly simultaneous marks. It considers 1, 2 and 10 ms definitions separately, checking 83 alternatives with overlap between rules. `PANEL` gives the new opportunity, early, missing and post-B counts and differences in percentage points on each clock. `TRIO` includes two timing flags. A 1 excludes having received both complete rhythms by C’s first or second click, respectively. If the mark at 423.1 is retained only on 421.3, the second flag becomes zero. The first flag stays one. Neither this exercise nor the full simultaneous test in the longer study assigns likelihoods to possible transcription errors.

## Can a weighted average improve the forecast?

Run the following with the same two public files and Python’s standard library.

```sh
python3 -S first_interval.py codas.csv deployments.csv | diff -u intervals.txt -
```

[The calculator](first_interval.py) tests the two gaps between the first and second clicks of the starters. Predict C’s own first gap 200 ms into its coda when its next click has yet to appear on the recorder. Require time for both incoming gaps to have arrived, allowing zero processing delay. The comparison against staggered starts has six eligible close cases. Weight the first starter A by w, and B by 1 − w. Raise predictions below 200 to 200 ms. [The exact calculation](first_weight.py) uses fractions. Each absolute error is a straight line between the weights where a prediction reaches 200 ms or the observed answer. Checking those points and both ends covers every fixed weight from zero to one.

In [the output](intervals.txt), look for `MAE` and `WEIGHT` with `stagger near 200 0 all`. Errors are 130.97 ms for A, 72.02 for B and 103.09 for an equal mix. Even choosing the best common weight after seeing C’s answers, `78983/1219181` on A, only saves **1.51 ms** over B alone. The 200 ms choice followed inspection of the examples. The result changes at other times and cannot rule out other ways of combining the sounds. `EARLY` rows for 558 with `-` and `560.2` show the difference between B and C increasing from 2.719 ms to 384.197 ms if C’s second mark is assigned only to A. These are exploratory checks of a few known calls. The full study gives the wider sensitivity tests.

## Can either starter have waited to hear the other’s first interval?

There is a short check which does not need the callers’ locations. Use the same two public files.

```sh
python3 -S wherever.py codas.csv deployments.csv | diff -u wherever.txt -
```

Assume straight direct sound through still water, speed at least 1,450 m/s and movement up to 15 m/s. Suppose the maximum distance between hearing and sound production on the responding animal is 20 m. A path via that animal cannot beat the direct one to the recorder by more than this shortcut adjusted for motion. With 15 ms relative timing error and 100 parts per million clock allowance, **a stimulus marked more than 28.94 ms after a response is too late**. The precise threshold used in [wherever.py](wherever.py) is `15 + 1.0001 × 20 / 1.435` ms. The argument works even with instant processing. Retain the original marks.

[The output](wherever.txt) includes every eligible pair before thinning windows, including calls from nearby windows. A 1 flags an exclusion, 0 leaves timing unresolved and NA means no usable C. `TOTAL` gives 27 of 29 close starts in which neither could have waited to hear the other’s second click. Eight close pairs have C starting after B. In three of those, C could not have waited for both codas to finish reaching it. These cases are clustered on one date. This is a timing constraint. Starting within 150 ms already favors such exclusions. The numbers cannot establish coordination or a change to the listener’s coda.

Surface echoes can make a stimulus appear late. Allowing one surface reflection and disputed marks to be missing leaves 21 of 29 exclusions for the starters in the full study. Rechecking that result requires the pressure records and the full study’s path calculations. The compact script checks only the direct version.
