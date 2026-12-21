"""Exact check of the apartment compatibility obstruction for GO(2,4).

Python 3.10+, NumPy, SciPy. Run with assertions on. The default check does
not run a solver or read any example octagon. See apartment_compatibility.md.
"""
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import block_diag, coo_matrix, csr_matrix, vstack

import apartment_trace_counts as apt
import theta_line_margins as theta

assert __debug__
CERTIFICATE = Path(__file__).with_suffix('.json')
POINT_CYCLES = [[0, 2+7*i, 3+7*i, 4+7*i, 1, 4+7*j, 3+7*j, 2+7*j]
                for i, j in permutations(range(5), 2)]
LINE_CYCLE = [0, 1, 2, 3, 10, 9, 8, 7]


def code(triples):
    """A multiset of three ordered 8-tuples. Keep the rows together."""
    assert triples.shape[1:] == (3, 8) and 0 <= triples.min() <= triples.max() <= 4
    assert 5**24 < 2**63
    rows = triples @ (5**np.arange(8, dtype=np.int64))
    return np.sort(rows, axis=1) @ (5**np.arange(0, 24, 8, dtype=np.int64))


def stars(n, m, records):
    """Degree and inward equations. Keep only distinct tests at a profile."""
    row, col, val = [], [], []
    count = 0
    for k, ids, mult, tests in records:
        seen = set()
        for need, use in [(5, np.ones(len(ids), dtype=bool)), *((1, t) for t in tests)]:
            key = need, use.tobytes()
            if key in seen:
                continue
            seen.add(key)
            links = ids[use]
            row.extend([count]*(1+len(links)))
            col.extend([k, *(n+links)])
            val.extend([-need, *mult[use]])
            count += 1
    return coo_matrix((val, (row, col)), shape=(count, n+m), dtype=np.int64).tocsr()


def point_diagram():
    _, edges, _ = apt.fan()
    p, labels, reps = apt.point_profiles(uniform_parity=False)
    n = len(reps)
    obs = np.column_stack([2*p, 2*p[:, edges].min(axis=2)+1])
    places, inward = apt.line_places(p, reps, obs)
    alive = apt.supported(reps, labels, obs, places, inward)
    ok = alive[places[:, 0]] & alive[labels[places[:, 1:]]].all(axis=1)
    places, inward = places[ok], inward[ok]
    keys, ids, key = apt.line_orbits(p, reps, places)
    m = len(keys)
    k, j, t = places.T
    lines = np.column_stack([reps[k], j, t])
    mult = (lines == reps[k, None]).sum(axis=1)
    assert np.flatnonzero(p[reps, 0] == 0).tolist() == [0]

    def records():
        for a, i in enumerate(reps):
            loc = np.flatnonzero(k == a)
            active = (obs[i] > 0) & (obs[i] < 8)
            yield a, ids[loc], mult[loc], inward[loc][:, active].T

    matrix = stars(n, m, records())
    # Count named line profiles in each orbit by the three incidences.
    weighted = np.bincount(labels)[k]*mult
    totals = np.zeros(m, dtype=np.int64)
    np.add.at(totals, ids, weighted)
    assert (totals % 3 == 0).all()
    size = totals//3
    assert (size > 0).all() and (120 % size == 0).all()
    first = np.unique(ids, return_index=True)[1]
    prof = p[lines[first]]
    names = np.concatenate([code(prof[:, :, seq]) for seq in POINT_CYCLES])
    cols, vals = np.tile(n+np.arange(m), 20), np.tile(size, 20)
    print(f'Point diagram: {len(p)} profiles, {alive.sum()} surviving point orbits, '
          f'{m} line orbits, {matrix.shape[0]} local equations.')
    return matrix, names, cols, vals, (p, labels, reps, lines, ids, weighted, key)


def line_diagram():
    _, p, lines, labels, ids, _, _ = theta.geometry()
    reps = np.unique(labels, return_index=True)[1]
    n, m = len(reps), int(ids.max())+1
    assert (len(p), n, len(lines), m) == (753, 78, 8982, 824)
    low = p[lines].min(axis=1)

    def records():
        for a, i in enumerate(reps):
            mult = (lines == i).sum(axis=1)
            loc = np.flatnonzero(mult)
            active = (p[i] > 0) & (p[i] < 4)
            yield a, ids[loc], mult[loc], (low[loc] < p[i])[:, active].T

    matrix = stars(n, m, records())
    names = code(p[lines][:, :, LINE_CYCLE])
    print(f'Line diagram: {len(p)} profiles, {n} point orbits, {m} line orbits, '
          f'{matrix.shape[0]} local equations.')
    return matrix, names, n+ids, np.full(len(ids), -20, dtype=np.int64)


def system(audit=False, model=False):
    f, fn, fc, fv, detail = point_diagram()
    g, gn, gc, gv = line_diagram()
    width = f.shape[1]+g.shape[1]
    patterns, row = np.unique(np.r_[fn, gn], return_inverse=True)
    common = coo_matrix((np.r_[fv, gv], (row, np.r_[fc, f.shape[1]+gc])),
                        shape=(len(patterns), width), dtype=np.int64).tocsr()
    if audit:
        independent_count(detail, patterns, common[:, :f.shape[1]])
    if model:
        control(f, detail, patterns, common[:, :f.shape[1]])
    anchor = csr_matrix(([1], ([0], [0])), shape=(1, width), dtype=np.int64)
    a = vstack([anchor, block_diag([f, g]), common], format='csr')
    assert a.dtype == np.int64 and a.shape == (15132, 24853)
    print(f'{len(patterns)} joint line patterns. {a.shape[0]} rows, {width} columns.')
    return a


def independent_count(detail, patterns, common):
    # Instead of using one representative of a line orbit, sum *pointed*
    # placements, with all three possible distinguished point positions.
    p, _, reps, lines, ids, weights, _ = detail
    n = len(reps)
    direct = csr_matrix(common.shape, dtype=np.int64)
    for seq in POINT_CYCLES:
        codes = code(p[:, seq][lines])
        row = np.searchsorted(patterns, codes)
        assert np.array_equal(patterns[row], codes)
        direct += coo_matrix((weights, (row, n+ids)), shape=direct.shape).tocsr()
    assert (direct-3*common).nnz == 0
    print('Pointed placements reproduce every compatibility coefficient on the point side.')


def control(f, detail, patterns, common):
    # A positive control on the point diagram and the common distribution.
    # The model itself has seventh points, so its counts do not belong in
    # the restricted line diagram.
    p, labels, reps, lines, ids, weights, key = detail
    counts, observed = apt.model(apt.fan()[0], p)
    first = np.unique(ids, return_index=True)[1]
    lookup = {key(lines[i]): j for j, i in enumerate(first)}
    which = [lookup[key(line)] for line in observed]
    sizes = np.zeros(len(first), dtype=np.int64)
    np.add.at(sizes, ids, weights)
    multiplicities = np.r_[np.bincount(labels[counts], minlength=len(reps)),
                           np.bincount(which, minlength=len(first))]
    sizes = np.r_[np.bincount(labels), sizes//3]
    assert (120 % sizes == 0).all()
    scaled = multiplicities*(120//sizes)
    assert scaled[0] == 120 and not (f@scaled).any()
    assert len(observed) == 2925
    predicted = common@scaled
    for seq in POINT_CYCLES:
        actual = code(p[:, seq][observed])
        loc = np.searchsorted(patterns, actual)
        assert np.array_equal(patterns[loc], actual)
        hist = np.bincount(loc, minlength=len(patterns))
        assert np.array_equal(predicted, 120*20*hist)
    print('Model control: all point-side rows and 20 direct counts of 2,925 lines agree.')


def verify(a, cert):
    # Python integer arithmetic for every operation involving a multiplier.
    assert len(cert['weights']) == a.shape[0]
    weights = cert['weights']
    assert all(type(v) is int for v in weights) and weights[0] > 0
    scores = [0]*a.shape[1]
    for i, v in enumerate(weights):
        if v:
            for j in range(a.indptr[i], a.indptr[i+1]):
                scores[a.indices[j]] += v*int(a.data[j])
    upper = 2925*sum(max(t, 0) for t in scores)
    print(f'Right-hand side {weights[0]:,}. Sum of positive coefficients '
          f'{upper//2925:,}. Upper bound {upper:,}.')
    assert upper < weights[0]
    print('Contradiction. Some opposite-line pair has a seventh point.')


def main():
    assert sys.argv[1:] in ([], ['--audit'], ['--model'])
    cert = json.loads(CERTIFICATE.read_text())
    a = system(audit=bool(sys.argv[1:]), model='--model' in sys.argv)
    verify(a, cert)


if __name__ == '__main__':
    main()
