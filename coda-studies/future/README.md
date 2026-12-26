# Screen new paired recordings before looking at responses

This is a feasibility tool for **two** callers. It checks metadata and input format, leaving scientific judgments to the recording stewards. Use a copy of the blank template and keep it private. Running the inventory check on the supplied empty header gives “No groups supplied.” Add at least one group to your local copy before running that command. Do not enter names, locations, raw times or response labels. For **three** callers a separate [timing screen](../next-test.md) is also needed.

## Private inventory

Use a copy of `inventory.csv`. Group every tag, excerpt and reannotation of an encounter together. Group linked dates conservatively if independence is unclear. Use one opaque key per group. Enter `yes`, `no` or `unknown` in each remaining column. Check all conditions on the **same usable span**, without examining whether B called afterward.

| Field | What qualifies for yes |
| --- | --- |
| unseen | The group is independent of development encounters and has been protected from outcome inspection for this test. Reserve new animals or social units separately if claiming generality to them. |
| two_sources | Independent evidence identifies A and B, verifies attachment where applicable and distinguishes source identity from the timing pattern being tested. |
| clocks | A separate reference bounds clock offsets and drift to the precision needed for scoring. |
| direct_arrival | Direct arrivals at B can be separated from echoes and competing sources. Ambiguous event order is flagged. |
| continuous | Audio and annotation coverage can establish both starts and nonstarts throughout prior and follow-up windows, even in overlaps. |
| movement | Both animals have aligned movement history, including depth, speed or posture suitable for controlling shared activity. |
| noise | Local background noise and recording quality at B can be measured. |
| live_cue | The data permit an opening estimate using only sound available by each forecast time. A separate blinded review can check the labels. |
| opening_and_control | The same context contains source-verified openings and ordinary clicks by A with comparable received level, noise and movement. Select controls without consulting subsequent B starts. |
| delay_varies | Optional. Within the same pair and activity, independent measurements show travel-time contrasts resolvable above combined clock, path and timestamp uncertainty. |

Run offline with Python 3.9 or later.

```sh
python3 -I screen.py --self-test
python3 -I screen.py --inventory inventory.csv
```

The script counts flags and rejects extra columns or duplicate keys. It accepts the steward's judgments as given. A candidate still needs manual review and a power calculation. Keep small groups private where aggregate totals could reveal identities.
