"""Check W03 start gaps against a flat, stationary, single surface bounce."""
import argparse
import csv
import hashlib
from functools import lru_cache
from itertools import accumulate, combinations
from math import ceil, floor, sqrt
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
C = 1450  # m/s
V = 15  # m/s, receiver speed in sensitivity check


def check(path):
    digest = next(line.split()[0] for line in (HERE / 'inputs.sha256').read_text().splitlines()
                  if line.endswith('/' + path.name))
    with path.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != digest:
            raise ValueError(f'Wrong source version for {path.name}')


@lru_cache(None)
def depth(path):
    check(path)
    m = loadmat(path, squeeze_me=True, variable_names=['p', 'fs'])
    assert m['fs'] == 10 and m['p'].ndim == 1
    return m['p']


def upper(p, a, b, offset):
    lo, hi = floor(10 * (a-offset)), ceil(10 * (b+offset))
    if lo < 0 or hi >= len(p) or not np.isfinite(p[lo:hi+1]).all():
        raise ValueError('Check pressure coverage')
    return max(0., p[lo:hi+1].max())


def read(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def march(dialogues, tags):
    check(dialogues)
    calls = dict(enumerate(read(dialogues), 2))
    pairs = read(HERE / 'paired-starts.csv')
    for pair in pairs:
        if not pair['date'].startswith('2015'):
            continue
        i, j = int(pair['earlier']), int(pair['later'])
        first, second = calls[i], calls[j]
        rec = pair['recording']
        assert first['REC'] == second['REC'] == rec
        a, b = float(first['TsTo']), float(second['TsTo'])
        lag = (b-a)*1000
        assert abs(lag-float(pair['lag_ms'])) < .001
        p = depth(tags / ('sw15_' + rec[2:6] + 'prh10.mat'))
        z = upper(p, a, b, 0)
        z_stress = upper(p, a, b, 600.01)
        cap = 2000*z/C
        stressed = 2000*(z_stress+5)/(C-V)
        # Compare with every marked predecessor, including the earlier train.
        clicks = []
        for r in calls.values():
            if r['REC'] == rec:
                gaps = (float(r[f'ICI{k}']) for k in range(1, int(r['nClicks'])))
                clicks.extend(accumulate(gaps, initial=float(r['TsTo'])))
        nearest = (b-max(t for t in clicks if t < b))*1000
        if int(pair['both_split']):
            click_two = a + float(first['ICI1'])
            lead = (click_two-b)*1000
            assert abs(lead + float(pair['margin_ms'])) < .001
            high = upper(p, a, max(b, click_two), 600.01)
            residual = lead - 10 - 2000*(high+5)/(C-V)
            # If marks changed order within timing uncertainty, abstain.
            assert min(t for t in clicks if t > b) - b > .010
            assert sum(t == b for t in clicks) == 1
        else:
            residual = None
        yield [f'{i}/{j}', pair['date'], int(pair['both_split']), round(lag, 3),
               round(nearest, 3), round(z, 3), round(cap, 3), round(z_stress, 3),
               round(stressed, 3), int(lag > cap), int(lag-10 > stressed),
               int(nearest-10 > stressed), None if residual is None else round(residual, 3)]


def speed(x, y, error, ends_only=False):
    """Necessary lower bound on max(source speed, receiver speed) in m/s."""
    intervals = [(0, 4)] if ends_only else combinations(range(5), 2)
    result = 0.
    for i, j in intervals:
        small, large = sorted((x[j]-x[i], y[j]-y[i]))
        r = sqrt(max(1., (large-2*error)/(small+2*error)))
        result = max(result, C*(r-1)/(r+1))
    return result


def split(x):
    a, b, c, d = np.diff(x)
    return (200 <= min(a,b) and max(a,b) <= 320 and 100 <= min(c,d)
            and max(c,d) <= 200 and a+b >= 1.4*(c+d))


def may():
    # Proposed sample positions, 60 kHz, from upstream PR 558. Units below are ms.
    p = sorted([1472851, 1489097, 1503297, 1512466, 1520107,
                1484376, 1501179, 1516074, 1526858, 1536154])
    for ix in combinations(range(10), 5):
        x = [p[k]/60 for k in ix]
        y = [v/60 for k, v in enumerate(p) if k not in ix]
        if all(a < b for a,b in zip(x,y)):
            for e in (0, 2, 5, 10):
                yield ['-'.join(str(k+1) for k in ix), int(split(x) and split(y)), e,
                       round(speed(x,y,e,True),3), round(speed(x,y,e),3)]


def write(path, fields, rows):
    with path.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dialogues', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    rows = list(march(args.dialogues, args.tags))
    write(args.out/'march.csv', 'pair date joint gap_ms nearest_ms max_depth_m cap_ms '
          'stress_depth_m stress_cap_ms excluded excluded_stress excluded_nearest_stress remaining_lead_ms', rows)
    print('March pairs, excluded, excluded under stress', len(rows),
          sum(r[-4] for r in rows), sum(r[-3] for r in rows))
    for row in rows:
        if row[2]:
            print('Joint change', *row)
    possibilities = list(may())
    write(args.out/'may.csv', 'direct_indices split_pair error_ms spans_m_s all_intervals_m_s',
          possibilities)
    for e in (0, 2, 5, 10):
        subset = [r for r in possibilities if r[2] == e]
        print('May error (ms), partitions, split pairs, min speed bound (m/s)',
              e, len(subset), sum(r[1] for r in subset), min(r[-1] for r in subset))


if __name__ == '__main__':
    main()
