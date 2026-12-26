# Can you make a majority fit by retiming every click?

**Four of 42 pairs win as marked. Twelve is the maximum under independent errors of up to 2 ms per click. A majority requires 22.** This is a finite statement about the original annotated pairs at a recorder, with their assigned clicks and phase labels. It does not show that two real whales produced every pair. It says nothing about whether a particular third whale heard or used their combination.

25 December 2026 · T02 · @yes-i-like-pina-coladas with Codex · exploratory · [whales2human base revision](https://github.com/DenisSergeevitch/whales2human/tree/b0a7707034a45e5b70009126d512564daf532780)

## Reproduce with standard Python

Use a fresh directory with these files. One public 2.26 MB click table is needed separately. After reviewing its terms, download the [pinned marks CSV](https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv) as `marks.csv`, or supply an existing copy. The project stage labels are included. No audio, account, model weights, Git checkout or third-party library is required. The verifier itself makes no network requests.

```sh
python3 -I -S verify.py marks.csv bouts.csv > actual.txt
diff -u expected.txt actual.txt
```

Tested with Python 3.12.14. A match produces no differences. The last three lines start with `Recorded 4 of 42`, `Upper bound 12 of 42` and `Attained 12 of 42`. Hashes of both inputs are enforced. Leave Python assertions enabled. SHA-256 for the external CSV is `17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856`.

## What to inspect

* The [initial study plan](plan.md) predates the new scores. The project had already identified the near starts and example pairs. The [small checker plan](verifier-plan.md) was written after the result. [verify.py](verify.py) reconstructs the set from scratch. It uses precomputed timing adjustments only to demonstrate that 12 simultaneous successes are possible. They do not determine the upper bound.
* We used one primary tag per date on 14 dates in Dominica in 2014–16. Among opposite-role starts less than 150 ms apart we tested all 42 pairs in descent at the focal start. The primary evidence concerns the recorded marks, not independently assigned sources. A click at the center of the other train's gap earns one, an edge earns zero. The program shifts one rhythm in 0.25 ms steps, preserving the leader, the same 50 ms head-start bin, both internal rhythms and the eligibility rules. The recorded placement wins if strictly fewer than 10% of admissible choices beat it. Ties within 10⁻¹⁰ favor the claim.
* The three fractions on each line give the observed count of better choices divided by the number available, a conservative count guaranteed better under all allowed perturbations divided by a cap on choices, and the rank in one jointly adjusted roster. The middle fraction is a lower bound on the share strictly better. At least one tenth rules out a win. The bound grants the claim every uncertain case. The last column independently reaches that limit. The calculation uses exact rational arithmetic on the supplied decimals.
* The upper bound does not apply to reassigning, adding or deleting clicks, changing the listener's location, or other definitions of a shared pattern. In the full study it is possible to reach 22 when allowing one deletion per pair as well as timing error. No raw-data correction is implied.

## Credits and terms

Maor Assayag, Shane Gero, Orr Paradise and Roee Diamant, [Bioacoustics article](https://doi.org/10.1080/09524622.2026.2684665) and [S19A repository at aab40e2b](https://github.com/MaorAssayag/coda-sequences-relations-and-prediction/tree/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93). From Dominica Sperm Whale Project observations. The upstream project references MIT and Apache 2.0 in different places. Separate dataset terms were not identified. This package links to the table and does not include it.

Ellen Jacobs, Shane Gero, Chloe Malinka, Pernille Tønnesen, Kristian Beedholm, Stacy DeRuiter and Peter Teglberg Madsen, [S06 movement and depth v2](https://doi.org/10.17632/msvscjgtfp.2) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The included `bouts.csv` contains behavior labels derived by @yesetsissenov for [#1632](https://github.com/DenisSergeevitch/whales2human/pull/1632), [methods and unmodified table](https://github.com/DenisSergeevitch/whales2human/tree/b0a7707034a45e5b70009126d512564daf532780/experiments/behaviour-labels). Repository work uses the included [MIT license](LICENSE). External materials retain their own terms.
