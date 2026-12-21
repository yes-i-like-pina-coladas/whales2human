# Could the later start in W03 be a surface echo?

For the two March joint changes, **the tag was too shallow**. A single sea-surface reflection of the earlier start could not have arrived as late as the second start. The May candidate is harder to judge. Its ten proposed peaks would require rapid changes of travel time to represent five clicks and their echoes.

This is an [exploratory check](w03-surface-plan.md) of [W03](../discoveries/paired-starts.md). It uses the original opportunities and leaves the counts unchanged. The two positive March pairs come from one deployment on 26 March 2015. The check complements [the pulse interval analysis in #77](https://github.com/DenisSergeevitch/whales2human/pull/77) by using pressure. It cannot count callers, prove that a whale heard a sound or establish a response.

## March receiver depths

| S01 rows | Start gap | Maximum tag depth during gap | Single bounce ceiling | Ceiling with extra allowances | Lead over click two after all allowances |
|---|---:|---:|---:|---:|---:|
| 1784/1785 | 235.8 ms | 6.62 m | 9.13 ms | 35.92 ms | 2.73 ms |
| 1917/1918 | 139.0 ms | 8.80 m | 12.14 ms | 33.96 ms | 71.53 ms |

A flat surface makes the reflected path as long as a straight path to a mirror image of the receiver. The real and mirrored receivers are twice the receiver depth apart. By the triangle inequality, that separation bounds the extra travel distance for any source location. At sound speed c and receiver depth z, the delay is at most 2z/c. For a receiver moving at speed at most v, its displacement between the two arrivals adds at most v times the delay to this distance. The ceiling becomes 2z/(c − v). This assumes the same emission, straight paths in a uniform medium, a stationary plane and a direct first arrival.

We use 1,450 m/s and the largest unfiltered 10 Hz pressure depth bracketing the starts, with [S01](../SOURCES.md#s01-dominica-dialogues) TsTo as tag seconds as in [W02](dive.py). For the stress test we expand both ends by 600.01 s, take the deepest [S06](../SOURCES.md#s06-depth-and-posture) reading, add 5 m, allow 15 m/s receiver movement and shorten the observed gap by 10 ms for ±5 ms per mark. These are sensitivity choices. Actual errors are unknown. Both starts are from the same receiver so a common clock error affects depth selection only.

All 13 March start gaps exceed the stressed limit for echoes of the **first start**. Counts by date are 2/2 on March 19, 10/10 on March 26 and 1/1 on March 31. Other clicks can intervene. Only 8/13 also exceed the limit for the closest preceding click listed in that recording. The five unresolved cases start at rows 1297, 1796, 1904, 1906 and 1990. For both joint changes the nearest previous mark was the first start itself. Unmarked clicks, mistakes in the choice of peaks, a different reflector or multiple paths remain possible.

**Could a delayed second click reverse the ordering?** The later start preceded the earlier role's second recorded click by 48.65 and 115.49 ms. Suppose that second click took the reflected path and the later start the direct path. Subtract the stressed ceiling through click two and another 10 ms for marking error. The remaining leads are in the last column. A separate recount using whole seconds to round the pressure window outward gives 2.69 and 71.53 ms. The smaller lead is sensitive to additional error. The calculation assumes the physical second click has been identified. A missed earlier click would change the question.

## May timing without a verified depth

None of the six May opportunities has a verified pressure clock here. For A6/b6 we tested only the provisional [B27 sample positions in #558](https://github.com/DenisSergeevitch/whales2human/pull/558) from [S04](../SOURCES.md#s04-may-recordings). These give 192.08 ms for the two split-five assignments. W03 reports 194.58 ms. The match is uncertain.

If five emissions each produce one direct and one reflected arrival, each track must preserve order and each direct arrival must precede its own echo. Of 252 ways to choose five direct peaks from the ten, 42 satisfy these rules. Only two also give two split fives. Each assignment must satisfy a speed constraint on all ten intervals between pairs of emissions.

For either path let E be the separation of two emissions, T the separation of their arrivals and v a bound on both endpoint speeds. The distance change cannot exceed v(E + T), including for a mirrored receiver. Therefore c|T − E| ≤ v(E + T). Dividing the upper and lower bounds on T/E shows that the larger arrival interval divided by the smaller cannot exceed ((c + v)/(c − v))². For each comparison we shorten the longer interval and lengthen the shorter by twice the per-mark tolerance. This gives a necessary lower bound on speed, possibly too low because marks are shared.

| Allowed error per mark | Minimum speed bound across 42 assignments |
|---|---:|
| 0 ms | 71.01 m/s |
| 2 ms | 50.36 m/s |
| 5 ms | 30.42 m/s |
| 10 ms | 15.54 m/s |

At 5 ms the two split-five assignments require at least 30.42 and 40.71 m/s. Comparing first and last peaks alone gave 24.33 m/s for both. An independent enumeration of balanced direct and echo prefixes found zero passing the interval checks at 30.42 m/s and one at 30.43 m/s. Passing the inequalities does not establish a realizable path.

This strongly disfavors a complete reflected copy at these peaks under ordinary movement. No bound on a single May click follows from this train test. The next check needs original sample picks, synchronized pressure and independent first arrivals across receivers.

[Replay commands](README.md#surface-reflections-in-w03) · [Analysis](w03_surface.py)
