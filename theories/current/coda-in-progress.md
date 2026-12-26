# Does a whale change a coda while making it?

T02 · @yes-i-like-pina-coladas with OpenAI Codex · exploratory analysis of previously studied recordings · [First plan](../../experiments/coda-in-progress/plan.md) · [Methods and checks](../../experiments/coda-in-progress/README.md) · [Data and credits](../../experiments/coda-in-progress/sources.md)

**A partner can get a click in with time to spare. We could not reliably predict a change in the ongoing coda from that new sound.** A particular prediction failed. We expected at least 20 ms more waiting in a defined 300 ms window after another coda began. Across 102 matched entries the difference was **−0.52 ms**. Several labeled trains also continue too soon to fit a universal long delay, yet too late to dismiss as already beyond reach under the timing model. Smaller, occasional or form-specific reactions remain possible.

The three-whale question is harder. In the main tag view there was **no** example of two other roles starting within 150 ms while the wearer was already two to four clicks in and in the required waiting window. In just one exchange the first intervals of both partners became available inside one wearer gap under the direct-path assumptions. Even there the next click allows at most **92.04 ms** to react to both intervals. A response to the two **starts** could have begun earlier.

By C’s second click both first intervals were available on that model. A later click is credited to three roles within 0.048 ms. Which click comes next depends on the assignment. The **last** marked click through one second stays at 519.37 ms after C2 either way. An earlier isolated example of C predicted it with 26.53 ms error. A rule using the overlap of two 150 ms windows beginning at the second arrivals cut the error to **5.05 ms**. Adding the two separate timing changes gave exactly the same prediction. For this exchange we can show that **no window width** beats that additive comparison at half weight. Even after fitting the weight, no strict win survives a ±5 ms sensitivity on the last mark. [What could be predicted at C2](../../experiments/coda-in-progress/evidence.md#one-click-later) · [Ending and limits of the overlap test](../../experiments/coda-in-progress/evidence.md#can-overlap-predict-when-c-finishes)

**The problem is visible before C responds.** Of twelve combinations where both partners’ second marks were on record by C2, six had the required history. In all six, each of the two proposed joint forecasts was identical to at least one simpler forecast. Only two had starts less than 150 ms apart. Even varying the overlap width across its full range and allowing up to full weight, the nearest rival stays within 8.44 ms for both. [Why the comparison cannot decide](../../experiments/coda-in-progress/evidence.md#can-the-pair-make-a-distinct-prediction-at-all)

## What was predictable at the decision?

A coda is a short train of clicks. Call the presumed tag wearer C and a different recorded role B. These are local annotations. Assignment can be wrong, especially in overlapping sound. We used the [Assayag et al. retagging of DSWP recordings](../../SOURCES.md#s19a-retagged-deployment) from 2014–16, with [provisional on-animal times](../../experiments/behaviour-labels/README.md). Another tag, annotation or spectrum of the same exchange stays on the same recording date. Some animals recur across dates.

Waiting longer itself gives another whale more chances to start. To avoid rewarding that artifact, freeze time when B starts. C has made two, three or four clicks, the last 35–350 ms earlier. Find up to five other rows from that role and scene with similar previous gaps, no other onset and **still waiting after exactly that much time**. No future C click required. If the next click occurs 170 ms after entry, score 70 ms. If it comes in 90 ms, score zero. At 400 ms or with no same-row continuation, score 300 ms. The result measures time spent waiting from +100 through +400 ms. It is not the raw length of the interval.

[Of 3,933 rows](../../experiments/coda-in-progress/results/funnel.tsv), 3,071 are on the chosen instruments. Of 1,183 wearer starts, 107 qualify, 102 have controls. The 102 span ten dates and nine groups that join nearby dates. Subtract the control mean per case, average within group, then average the groups equally.

| Test on these labels | Observations | With entry | Comparison | Difference |
| --- | ---: | ---: | ---: | ---: |
| [Main waiting score](../../experiments/coda-in-progress/results/pending.tsv) | 102 | 44.34 ms | 44.86 ms | −0.52 ms |
| [Also match previous pace, depth change and activity](../../experiments/coda-in-progress/results/entry_checks.tsv) | 72 | 47.06 ms | 48.40 ms | −1.34 ms |
| [Screen shared marks and repeated views](../../experiments/coda-in-progress/results/entry_checks.tsv) | 57 | 44.96 ms | 47.01 ms | −2.04 ms |
| [May 2018 wearer, separate recording](../../experiments/coda-in-progress/results/transfer.tsv) | 12 | 64.21 ms | 39.38 ms | +24.83 ms |

The main 95% Student interval across groups is **−5.02 to +3.99 ms**. The exact two-sided sign-flip tail is 0.789. Omitting each group in turn gives −1.63 to +1.02 ms. Giving each entry equal weight gives +0.29 ms. Joining dates by recurrent wearer IDs can leave as few as four groups. These are descriptive checks under group assumptions, with no randomized onset or claim of nine independent populations. [Date breakdown](../../experiments/coda-in-progress/results/days.tsv) · [Case list](../../experiments/coda-in-progress/results/cases.tsv) · [Earlier questions about entry](shared-rhythm.md)

**The May difference deserves a check on new data.** All matches were on 20 May. Two long second intervals among short and long alternatives account for most of it. Removing those two leaves +8.26 ms. Taking the closest earlier opening interval among the original controls leaves nine sets and +4.64 ms. Selecting up to five controls anew from earlier rows gives +45.27 ms in ten sets. Closely similar long sequences already existed. In the two cases B's first click could be early enough to matter, but B's second came too late to choose between the proposed short and long beats. One case has a clipped third click. Neither has a second tag verifying the critical assignment. [May evidence and alternatives](../../experiments/coda-in-progress/evidence.md#why-may-looks-different)

## Can we tell whether C listened to something new?

Knowing that two trains overlap can help predict both from their shared situation. We instead asked whether knowing the **exact timing of the latest partner click** adds something.

* [Opening gap](../../experiments/coda-in-progress/results/news.tsv) · In 65 decisions, at 200 ms into C's first gap, using half the difference between B's observed or censored first interval and its historical expectation reduced mean absolute error from 21.82 to 18.33 ms. The 3.50 ms gain was uncertain (95% group interval −2.32 to +9.31). It fell to 1.30 ms without 13 May 2016, and to 0.44 ms when the cue had to be available early enough to allow 100 ms before any scored continuation under the direct model. [Earlier cutoffs](../../experiments/coda-in-progress/results/guard.tsv)
* [Inside both trains](../../experiments/coda-in-progress/results/inside_scores.tsv) · On 201 decisions on 158 calls, both forecasts know another B click arrived 35–150 ms into C's wait. At 150 ms, predict C's next interval with comparable histories from other date groups. Moving the forecast by half the unexpected timing of B's click **increased** error from 88.66 to 89.95 ms. The best common fraction between zero and one, chosen with hindsight, was zero.
* [A useful false lead](../../experiments/coda-in-progress/inside-parts.md) · A different forecast based on joint histories appeared to save 2.13 ms by adding the new timing. Replacing the actual timing with an estimate made from previous gaps saved **2.50 ms**. Information already present in the two rhythms can explain the entire apparent gain. [Decomposition](../../experiments/coda-in-progress/results/components_steps.tsv)
* [Earlier one-way opportunity](../../experiments/coda-in-progress/early-plan.md) · At a hypothetical 100 ms latency a B click arriving by 69 ms cannot already be a reaction to the latest C click under the direct model. Ninety-nine of 702 eligible decisions had a new B click in (35, 69] ms. A forecast that adjusts for this occurrence helped by date group only because of one two-case group. Pooling decisions or deleting that group reversed the gain. This leaves B responding to earlier C clicks quite possible. [Groups](../../experiments/coda-in-progress/results/early_groups.tsv) · [Shifted schedules](../../experiments/coda-in-progress/results/early_shifts.tsv)

These tests use different, overlapping opportunities. They do not add up to independent experiments. The longer path, sixth click and changes in click spectrum also gave no robust lead. [Outcomes, power and counterexamples](../../experiments/coda-in-progress/evidence.md)

## Two different kinds of evidence

### Time to hear, with little sign of adjustment

On 2 March 2015, [WhAM stereo clips](../../SOURCES.md#s07-wham-clips) cover S19A rows 22 and 23. Let C's first click be time zero. These are measured times at the recorder.

| Event | B1 | C1 | B2 | C2 | B3 | C3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Time in ms | −238.4 | 0 | 96.4 | 350.8 | 428.6 | 676.6 |

The six early marks alternate between two channel-delay patterns, also supported by references from earlier calls. B2 precedes C2 by 254.4 ms, B3 precedes C3 by 247.9 ms. Even allowing one possible surface return under the depth model leaves at least 179 and 173 ms respectively. The two updates **worsen** prediction by 19.19 and 4.22 ms. A signal may be available without producing the forecast adjustment. [Timing](../../experiments/coda-in-progress/results/inside_audio.tsv) · [Prior references](../../experiments/coda-in-progress/results/inside_prior.tsv) · [Forecasts](../../experiments/coda-in-progress/results/news_cases.tsv)

There is an instructive problem at the end. [@ormeilu in #1824](../failed/two-before.md) found the fifth mark credited to B resembles C. We tested the proposed frequency split. It follows C in both the low and high bands. A [separate single-channel pulse and spectrum test](../../experiments/coda-in-progress/sound-order-plan.md) supports both early assignments on both channels and also places the disputed final mark nearer C. No source label was silently corrected. The apparent missed beat has an ordinary rival. Comparable rows usually end there. [What the raw signal permits](../../experiments/coda-in-progress/evidence.md#the-late-mark-on-row-22)

An [earlier-reference test](../../experiments/coda-in-progress/evidence.md#what-if-neither-offered-caller-was-responsible) favors the listed roles for nine of these ten marks, the exception again being B5. With four additional distractor roles the verdict stays the same. In a separate check that removes a previously available labeled role from the options, both channels still strongly pick the same remaining alternative on 10 of 11 eligible openings. This shows why even a clear acoustic winner cannot verify identity. The six receiver votes for the Hawaiian examples below also fail to agree on a particular previous direction.

### Which sound came first depends on where you listen

In the [NOAA Hawaiian array](../../SOURCES.md#s08-hawaiian-array), the second mark of automated row 417 preceded the first of 418 by **22.28 ms** at one end. At the other end it followed it by **10.97 ms**. The microphones recorded the same pair. A waveform comparison preferred that pairing over swapping the two marks at each sensor, although one sensor disagreed on an individual mark. Under one straight-path array model neither could have triggered the other, even allowing zero processing time. Looser geometry reopens the possibility. Another band fails the strict acoustic screen.

This is evidence about the order of sound at receivers. The local survey also logged rough-toothed dolphins. These rows have no verified species, individuals or listener position. One recording cannot tell us which combination reached an uninstrumented third animal. [Six times and caveats](../../experiments/coda-in-progress/evidence.md#the-hawaiian-array)

## Which strong responses can be ruled out?

Assume that a click planned less than r ms after cue arrival cannot change, while **every** planned wait of at least r increases by at least D. Then a realized wait in [r, r+D) cannot occur. Under the [direct-path assumptions](../../experiments/coda-in-progress/clock-plan.md), for **every** common r between 0 and 200 ms a universal delay of 100 ms conflicts with examples in at least three groups. An always-stop rule conflicts with at least five. Allowing a different threshold per case or a missing direct arrival weakens these statements. The 100 ms latency used for examples is a proposed threshold, not a measured reaction time.

At r = 100 ms there are 41 listed continuations definitely late enough for an effect, and just one absent next mark. In a model with no created clicks, no resumption and correct assignment, **at most 1 of 42** actionable planned waits could therefore have been completely suppressed in this matched sample. That is a ceiling, not an estimate. The one ending closely resembles a previous four-click call. Four lost stopped cases would already let the ceiling reach 10%.

**The biggest limitation is what never became a coda row.** Of the 41 clear continuations, 38 follow just two clicks. An interruption could erase such a case from the list. After three or four clicks the corresponding ceiling is 1 of 4. Across all eligible cases after three or more clicks including ordinary endings, it is 36 of 40. [Calculations and assumptions](../../experiments/coda-in-progress/capacity-plan.md) · [Counts and missingness](../../experiments/coda-in-progress/results/capacity_errors.tsv) · [Interruption simulations](../../experiments/coda-in-progress/replay-plan.md)

## What would settle more?

A promising opportunity is a reversal of the **expected order of second arrivals**. In a constructed example this separates the joint forecast by 30 ms from its nearest rival. Use the [calculation at C2](../../experiments/coda-in-progress/README.md#screen-new-opportunities) to check the gap and the effect of timing uncertainty before unblinding future outcomes.

The strongest next observation would be a **third whale already producing a recognizable sequence when two identifiable partners begin**, with continuous synchronized audio at the receiver and each source. Choose the receiver before the starts, recover each direct arrival and keep one- and two-click attempts, overlaps and silences. Reserve entire new encounters before examining responses. Use the same preceding rhythm, gap age, depth and activity in both forecasts. Compare an actual new partner interval against its prediction from the past. Include cues too late to matter as a negative control.

Require the added information to improve predictions on independent dates, with the change starting only after receipt, and survive alternative assignments, missed clicks and shared-rhythm controls. For a specifically **combined** sound, require an additional gain over both single partners and their separate contributions. Such evidence would strengthen a response interpretation. Without exogenous variation a common cause can still explain it. [The seven three-role examples](../../experiments/coda-in-progress/evidence.md#the-third-whale) · [Existing guidance on joint starts](joining-summary.md)
