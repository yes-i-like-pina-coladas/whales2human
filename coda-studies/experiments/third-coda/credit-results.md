# Can one disputed click change the result?

[Original comparison](returns.md) · [Early calls](three-way-results.md) · [One change at a time](credit-plan.md) · [Joint changes](joint-credit.md) · [Sources](sources.md)

**Yes.** On the only date that supports both timings, reassigning one of two disputed openings changes the difference from −10 to +10 percentage points. The all-date difference stays positive throughout this particular stress test. It still compares largely different dates. On the clock that includes quick turns, either direction is possible even in the pooled comparison.

This is an exploratory check prompted by [#3044](https://github.com/DenisSergeevitch/whales2human/pull/3044) after the first results. We do not know which assignments are correct. Times are differences between annotations. Their decimal places do not establish acoustic resolution.

## Trace it to two openings

The [main rule](plan.md) waits one second after both calls finish and takes the first C start in the next ten seconds. On 2 March 2015, the five staggered returns include three fives. Two have first clicks extremely close to a click of another participant.

| Source lines on sw15_061b | Difference between marks | Delay to C’s next mark | If the mark goes to the other caller alone |
| --- | ---: | ---: | --- |
| 579 click 2, 580 click 1 | 0.0532 ms | 290.3 ms | 580 now has four clicks |
| 825 click 2, 826 click 1 | 0.0201 ms | 463.2 ms | 826 now has four clicks |

The source is Assayag et al.’s [S19A](sources.md), with the header on line 1. In both cases the competing mark is on a call **between** the pair and C. The [other annotation](results/flags.tsv) agrees on the three selected rows under the original linkage rule in both cases. Both are in the disputed block. Agreement on a second table of the same observations does not settle whether separate waves were present. Assigning the sound only to the other caller leaves the same first C within ten seconds. It changes what we count. We recalculate the timelines and the eligibility of the whole sample before scoring.

| Disputed openings removed from C | Fives after near starts on 2 March | Fives after staggered starts | 2 March difference | Pooled difference |
| --- | ---: | ---: | ---: | ---: |
| Neither | 1/2 | 3/5 | −10 points | +20 points |
| 580 or 826 alone | 1/2 | 2/5 | +10 points | +40 points |
| Both | 1/2 | 1/5 | +30 points | +60 points |

These four specific scenarios keep all seven returns on this date and all ten overall. The three extra close returns on other dates are all fives. This accounts for the 30-point offset between the two columns. The apparent difference depends on date and transcription. An arbitrary change of one answer can erase +20, as reported [earlier](returns.md). The **specific** disputed marks in this exercise can only increase the pooled wait difference or leave it unchanged.

## Can C have waited for the complete sounds?

For each of three [early close-start triples](three-way-results.md#how-many-incoming-clicks-could-precede-c) we asked whether the first and second retained C clicks were too early for **both** endings to have arrived. Across every supported assignment here the same three trains still overlap and C **begins** too soon. This result is conditional on the remaining grouping, direct paths, the stated local distances, 15 ms combined marking and interval tolerance, and zero required processing time. It does not show who heard the starts or whether they influenced later clicks.

- **421–423.** The third mark of A is 0.0228 ms from C’s first. If A alone made this sound, C now starts 655.2 ms after B instead of 400.9 ms. Its revised first click is still too early. Its second is the original third, by which both incoming trains have time to arrive. Thus the original timing exclusion for the **second** click fails in this case.
- **558–560.** Two marks on A nearly coincide with one on C. Even keeping just one of these three, the second retained C click is too early for both endings.
- **962–964.** No competing marks within 10 ms. Both timing exclusions stand. Other possible errors, such as a misplaced last mark or a different caller assignment, are outside this test. The gap between starts is just 0.6 ms inside the threshold.

## Both openings before C and both endings after C

**C started after both openings could arrive and before either rhythm could have finished arriving.** This sharper result is conditional on the same local travel and marking bounds. It holds even if each mark within 10 ms of another train can independently be present or missing. This allows both keeping and deleting all the disputed marks as well as a single winner. Every remaining train has at least three marks. The first clicks of A and B are fixed. C’s first click can shift in only one example. We retain the proposals for who made each train and for their direct paths.

| A line | Time from later arrival of the two openings to C | From C to A’s last arrival | From C to B’s last arrival | Limiting hearing radius |
| --- | ---: | ---: | ---: | ---: |
| 421 | ≥365.21 ms | ≥5.85 ms | ≥46.24 ms | 28.486 m |
| 558 | ≥191.61 ms | ≥237.51 ms | ≥781.37 ms | 297.835 m |
| 962 | ≥552.41 ms | ≥65.03 ms | ≥648.98 ms | 114.295 m |

The first three columns of durations are conservative lower bounds at 20 m, rounded down, with C’s first emission as the reference. These are **not reaction times**. The first row is tight. An extra 6 ms of allowance for the relative timing could lose the guarantee for A. Without attribution or direct paths the argument need not hold. A close arrival of the two starts at C is also a separate requirement that remains uncertain.

**Derivation.** Use milliseconds and speed at least 1.45 metres per millisecond. From C’s earliest retained start subtract the later recorded opening. Then subtract 15 ms for measurement error and (20 + 10)/1.45 ms for travel. For each ending use its earliest retained time minus C’s latest retained opening. Subtract 15 ms and 20/1.45 ms. The two sides differ because C emits before its own sound arrives at the tag. Taking C's local path as zero favors an incoming ending arriving before C. Every bound is positive. Replacing 20 m by an unknown radius, the last column gives the threshold below which all three inequalities are strict, rounded down to 0.001 m. These sufficient limits concern the position of C’s hearing point relative to the tag. They do not measure a whale’s hearing range.

For example, on lines 421–423 the latest possible listed opening of C is 764.3667 ms after A starts. A’s ending is at 799.0123 ms. That leaves 34.6456 ms before the travel and marking allowance, and just over 5.85 ms afterward. With either assignment C has time to receive *parts* of both trains. Time available does not establish perception, planning or a behavioral response. On other exchanges C can be much later.

[Plan and prior exposure](opening-plan.md) · [All margins](credit-checks/opening.txt) · [Interval calculation](opening.py) · [All thirteen retained subsets](verify_opening.py). This uses four subsets on 421, eight on 558 and one on 962. They are possible versions of three observations from one date. The first calculation uses the first, second and last mandatory marks to bound the latest first, latest second and earliest last clicks. The second enumerates the independent removals and checks the integer travel inequalities. See [reproduction](#reproduce).

## How wide is the sensitivity?

At 1 ms require the same recording and different known wearer status. At 2 or 10 ms allow any two rows on the same tag. Join linked marks, check the full span, and keep groups touching any specified A, B or C in a selected return or one of the six early triples. The 1 and 2 ms rules find exactly the same ten two-mark groups and one three-mark group on those targets. At 10 ms seven more two-mark groups enter. Treating every such group as just one real click is an extreme challenge. Separate calls can contain genuinely nearby clicks.

**One change.** At 2 ms there are 20 ways to assign one two-mark group to one side. All preserve the selected rows on both clocks. Two change a C count on the wait clock. Nine change an early or later C count on the common clock. The latter clock starts at A and counts the first C only when it follows B. Its pooled difference can range from −14.3 to +14.3 points with one edit, and its 2 March difference from −25.7 to +8.6. The repeated-row case gives three further ways. The [single output](credit-checks/single.txt) covers 83 single assignments across the three overlapping definitions, including the single changes at 10 ms. These are not 83 distinct errors.

**Joint changes.** Apply every choice to every use of a call. Keep one mark per two-mark group. In the standard case leave the three-mark group as listed. The extended case also requires exactly one winner there. The mixed case at 2 ms allows each group to be left untouched as well. Recompute the first C and all exclusions each time. The table shows extrema in percentage points, near minus staggered. Only discrete values occur. No assignment left a changed coda with fewer than three clicks or an incomplete train. No assignment was discarded.

| Rule | Assignments | Wait, pooled | Wait, 2 March | From A, pooled | From A, 2 March |
| --- | ---: | ---: | ---: | ---: | ---: |
| As listed | 1 | +20 | −10 | 0 | −5.7 |
| 2 ms standard | 1,024 | +20 to +60 | −10 to +30 | −14.3 to +42.9 | −25.7 to +37.1 |
| 2 ms extended | 3,072 | +20 to +60 | −10 to +30 | −28.6 to +42.9 | −45.7 to +37.1 |
| 2 ms mixed | 236,196 | +20 to +60 | −10 to +30 | −28.6 to +42.9 | −45.7 to +37.1 |
| 10 ms standard | 131,072 | +20 to +60 | −10 to +30 | −14.3 to +42.9 | −25.7 to +37.1 |
| 10 ms extended | 393,216 | +20 to +60 | −10 to +30 | −28.6 to +42.9 | −45.7 to +37.1 |

These are overlapping sets of possibilities conditional on fixed targets, unchanged identities and unaltered marks elsewhere. The counts have no probability interpretation. The true answer need not lie between these extremes. We did not reassign the supplied coda types or repeat the rhythm or pace forecasts on imagined edits.

### A counting argument

The [joint output](credit-checks/joint.txt) keeps the contrasts together. The same choice applies on both clocks, so taking the largest difference on one and the smallest on the other can be impossible. The following describes all reported cells and checks their multiplicities.

- Let **w** be how many of 580 and 826 lose their opening. The wait differences as fractions are `(1+w)/5` pooled and `1/2 − (3−w)/5` on 2 March.
- Let **s** be w plus one if 832 loses its opening. Let **n** count the responses among 754 and 560 losing any mark. A loss at 560 requires the extended or mixed rule. The common-clock differences are `(s−n)/7` pooled and `(4−n)/5 − (6−s)/7` on 2 March. For example, 754 losing its third click and 560 losing its second to a single retained mark of 558 gives 4/7 versus 6/7 if all other marks are as listed. Losing the openings of 580, 826 and 832 instead gives 6/7 versus 3/7.
- The wait selection can also gain one **unlisted** near opportunity (756 then 755). This happens when 755 loses its opening to 754’s third mark and 754 loses its fifth to 755’s second. The other roster entries are preserved. No common-clock roster changes. The counts of early C rows 419, 1164 and 1350 can also change without entering the contrast.
- For timing, 423 losing its opening changes only the second-click conclusion above. The extra groups at 10 ms leave these outputs unchanged, multiplying each frequency by 128.

The [short calculation](credit_counts.py) assumes those line effects and checks every frequency. In the mixed case there are `3^10 × 4` combinations. In the standard case there are `2^10`, and in the extended case `2^10 × 3`. Numerical entries in the output labeled `TOTAL` give supported, unsupported and distinct rows of results. In `CELL`, `normal` means standard and `061` means 2 March. The four flags show changes to the chosen rows or their position before/after B, then changes to those or to C's counts, for each clock. Each three-digit field, e.g. `110` for 421, describes whether the three trains overlap and whether the timing excludes both complete rhythms by C’s first and second clicks respectively. The final field counts assignments giving that complete row.

## Reproduce

From this directory, the first check needs no input downloads. The three mark reconstructions use the [two quick inputs](README.md#independent-count-with-python-alone). Review source terms before retrieval. The joint calculation can take tens of minutes. The last two checks use the [full Python environment](README.md#full-reconstruction) and the same two input files.

```sh
python3 -I -S credit_counts.py
D="$HOME/third-coda-inputs"
python3 fetch.py "$D" --quick --references
T="$D/S19A/dswp-2014-2016-retagged-maor-2025.csv"
M=../behaviour-labels/deployments.csv
python3 -I -S credit.py "$T" "$M" | diff -u credit-checks/single.txt -
python3 -S joint_credit.py "$T" "$M" --workers 2 | diff -u credit-checks/joint.txt -
python3 -S opening.py "$T" "$M" | diff -u credit-checks/opening.txt -
python3 verify_opening.py "$D"
python3 verify_credit.py "$D"
```

[credit.py](credit.py) and [joint_credit.py](joint_credit.py) use decimal times. [verify_credit.py](verify_credit.py) independently rebuilds the mark groups with integer times and reruns the original selection, checking all 83 single assignments, both clocks and all joint results. The same analyst wrote all implementations. The three text files are separate from the original 218 result tables. No new recordings or biological replication.
