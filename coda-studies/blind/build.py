"""Build the unlabelled display and a SEPARATE coordinator key, using local data."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import random
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "experiments" / "descent-coordination"
sys.path.insert(0, str(STUDY))
from field import Audio  # noqa: E402
from chain import target, segments, eligible, MS  # noqa: E402
from tails import leave_one, alignment, spatial_model, spatial, ANCHOR  # noqa: E402
from chain_plants import add  # noqa: E402
from self_plants import echo  # noqa: E402


def display(y, p, h):
    def rms(q):
        block = q[ANCHOR : ANCHOR + 40 * MS].reshape(800, -1)
        return np.sqrt(np.mean(block**2, axis=1))

    levels = np.array([rms(q) for q in (y, y - p, spatial(y, h))])
    db = 20 * np.log10(np.maximum(1e-8, levels / np.max(levels[0])))
    assert np.isfinite(db).all()
    return np.maximum(-90, np.rint(db)).astype(int).tolist()


def make(data, seed):
    rng = random.Random(seed)
    u, k, off, refs, _ = target(data)
    p = leave_one(u, alignment(u), 3)
    level = abs((u[3] - p)[k]).sum()
    key = dict(
        kind="field",
        line=137,
        click=4,
        listed_ms=(off + data.cs[136].rel[2] * 120000 - ANCHOR) / MS,
        candidate_ms=(k - ANCHOR) / MS,
    )
    trials = [(display(u[3], p, spatial_model(u, 3)), key)]
    roles = ["unchanged"] * 10 + ["insertion"] * 10 + ["echo"] * 5 + ["filtered"] * 5
    rng.shuffle(roles)
    for c, role in zip(eligible(data), roles, strict=True):
        z, _ = segments(data, c)
        j = rng.randrange(5)
        x = z[j]
        p = leave_one(z, alignment(z), j)
        h = spatial_model(z, j)
        key = dict(kind=role, line=c.line, click=j + 1)
        if role == "unchanged":
            y = x
        else:
            at = ANCHOR + rng.randint(5 * MS, 20 * MS)
            amplitude = rng.uniform(-3, 3)
            key.update(at_ms=(at - ANCHOR) / MS, amplitude_db=amplitude)
            if role == "insertion":
                index = rng.randrange(2)
                key["probe"] = index + 1
                insert = refs[index]
            else:
                insert = echo(x, 1.022)
                if role == "filtered":
                    insert = insert + 0.5 * np.pad(insert[:-4], ((4, 0), (0, 0)))
            y = add(x, insert, at, level * 10 ** (amplitude / 20))
        trials.append((display(y, p, h), key))
    assert len(trials) == len(set(k["line"] for x, k in trials)) == 31
    rng.shuffle(trials)
    plots, keys = zip(*trials)
    blob = json.dumps(plots, separators=(",", ":"))
    identifier = sha256(blob.encode()).hexdigest()[:16]
    template = (HERE / "template.html").read_text()
    assert template.count("__SERIES__") == template.count("__IDENTIFIER__") == 1
    page = template.replace("__SERIES__", blob).replace("__IDENTIFIER__", identifier)
    return page, dict(packet=identifier, seed=seed, items=keys)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--seed", type=int, default=251231)
    args = ap.parse_args()
    args.output.mkdir(exist_ok=False, parents=True)
    page, key = make(Audio(args.inputs), args.seed)
    (args.output / "review.html").write_text(page)
    (args.output / "key.json").write_text(json.dumps(key, indent=2) + "\n")
    print("Packet", key["packet"], len(key["items"]), "trials. Keep the key separate.")
