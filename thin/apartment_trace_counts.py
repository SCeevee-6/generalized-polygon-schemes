"""Exact lower bound for the apartment triple count. Run from any directory.

Default: reconstruct the necessary equations and check the integer dual certificate.
--model: also count the 10,240 triples directly in the ATLAS geometry.
--solve: use HiGHS to search for another certificate and check it before saving.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import shortest_path

from theta_line_margins import quotient
from theta_profiles import COS

CERTIFICATE = Path(__file__).with_suffix(".json")
ROOT = Path(__file__).resolve().parents[1]
ARM_COUNT = 5


def complete_metric(core, edges):
    """The third least-eigenspace vector on a line is minus the first two."""
    coeff = np.eye(len(core), dtype=int)
    coeff = np.vstack([coeff, [-coeff[a] - coeff[b] for a, b in edges]])
    gram = coeff @ COS[core] @ coeff.T
    decode = {int(v): i for i, v in enumerate(COS)}
    dist = np.array([[decode[v] for v in row] for row in gram], dtype=np.int8)
    lines = np.array([(a, b, len(core) + j) for j, (a, b) in enumerate(edges)])
    return dist, lines


def incidence_metric(dist, lines):
    mixed = 2 * dist[:, lines].min(axis=2) + 1
    dual = mixed[lines].min(axis=1) + 1
    np.fill_diagonal(dual, 0)
    return np.block([[2 * dist, mixed], [mixed.T, dual]])


def fan():
    paths = [(0, 2+3*k, 3+3*k, 4+3*k, 1) for k in range(ARM_COUNT)]
    edges = [(a, b) for path in paths for a, b in zip(path, path[1:])]
    graph = np.zeros((17, 17), dtype=np.int8)
    for a, b in edges:
        graph[a, b] = graph[b, a] = 1
    core = shortest_path(csr_matrix(graph), unweighted=True).astype(int)
    dist, lines = complete_metric(core, edges)
    # Put the three internal points and four third points together in each arm.
    order = [0, 1]
    for k, path in enumerate(paths):
        order.extend(path[1:-1])
        order.extend(range(17 + 4*k, 21 + 4*k))
    lines = np.argsort(order)[lines]
    dist = dist[np.ix_(order, order)]
    return dist, lines, incidence_metric(dist, lines)


def apartment_profiles():
    corners = np.arange(8)
    gaps = abs(corners[:, None] - corners)
    edges = [(i, (i+1) % 8) for i in corners]
    dist, lines = complete_metric(np.minimum(gaps, 8-gaps), edges)
    full = incidence_metric(dist, lines)
    p = np.array(list(product(range(5), repeat=8)), dtype=np.int8)
    q = np.roll(p, -1, axis=1)
    ok = (abs(p-q) <= 1).all(axis=1) & (p+q > 0).all(axis=1)
    p, q = p[ok], q[ok]
    points = np.column_stack([p, np.where(p == q, p-1, np.maximum(p, q))])
    obs = np.column_stack([2*points, 2*points[:, lines].min(axis=2)+1])
    ok = np.ones(len(obs), dtype=bool)
    for i, j in combinations(range(len(full)), 2):
        a, b = obs[:, i], obs[:, j]
        ok &= (abs(a-b) <= full[i, j]) & (a+b >= full[i, j])
    for i in corners:
        ok &= (p[:, i] == 4) | (obs[:, i] < obs[:, 16+i]) | (obs[:, i] < obs[:, 16+(i-1)%8])
    obs, p = obs[ok], p[ok]
    ok = np.ones(len(p), dtype=bool)
    for i, j, k in combinations(range(len(full)), 3):
        a = obs[:, i] + full[j, k]
        b = obs[:, j] + full[i, k]
        c = obs[:, k] + full[i, j]
        ok &= (((a+b >= 16) & (a+c >= 16) & (b+c >= 16)) |
               ((a == b) & (a >= c)) | ((a == c) & (a >= b)) | ((b == c) & (b >= a)))
    return p[ok]


def point_profiles(*, uniform_parity=True):
    apt = apartment_profiles()
    rows, labels, reps = [], [], []
    for h, k in product(range(5), repeat=2):
        options = {(tuple(p[1:4]), tuple(p[7:4:-1])) for p in apt if (p[0], p[4]) == (h, k)}
        for arms in combinations_with_replacement(sorted({a for a, b in options}), 5):
            if any(pair not in options for pair in combinations(arms, 2)):
                continue
            if 0 < h < 4 and sum(a[0] <= h for a in arms) != 1:
                continue
            if 0 < k < 4 and sum(a[-1] <= k for a in arms) != 1:
                continue
            if uniform_parity and h == 4 and sum(a[0] == 4 for a in arms) % 2:
                continue
            if uniform_parity and k == 4 and sum(a[-1] == 4 for a in arms) % 2:
                continue
            extended = []
            for triple in arms:
                path = (h,) + triple + (k,)
                spare = tuple(u-1 if u == v else max(u, v) for u, v in zip(path, path[1:]))
                extended.append(triple + spare)
            label = len(reps)
            reps.append(len(rows))
            for arr in sorted(set(permutations(extended))):
                rows.append((h, k) + sum(arr, ()))
                labels.append(label)
    return np.array(rows, dtype=np.int8), np.array(labels), np.array(reps)


def line_places(points, reps, obs):
    index = {p.tobytes(): j for j, p in enumerate(points)}
    places, inward = [], []
    for k, i in enumerate(reps):
        p = points[i]
        js = np.flatnonzero((abs(points-p) <= 1).all(axis=1))
        third = np.where(points[js] == p, p-1, np.maximum(points[js], p))
        pairs = [(j, t) for j, r in zip(js, third) if (t := index.get(r.tobytes(), -1)) >= j]
        if not pairs:
            continue
        j, t = np.array(pairs).T
        values = np.stack([np.broadcast_to(obs[i], obs[j].shape), obs[j], obs[t]], axis=1)
        height = 1 + values.min(axis=1)
        height[:, 37:][(values[:, :, 37:] == 1).all(axis=1)] = 0
        expected = np.where(height == 0, 0, np.where(height == 8, 3, 1))
        ok = ((values == height[:, None, :]-1).sum(axis=1) == expected).all(axis=1)
        places.extend((k, a, b) for a, b in zip(j[ok], t[ok]))
        inward.extend((height[ok] < obs[i]) & (obs[i] < 8) & (obs[i] > 0))
    return np.asarray(places), np.asarray(inward)


def supported(reps, labels, obs, places, inward):
    bits = 1 << np.arange(obs.shape[1])
    masks = inward @ bits
    groups = [np.flatnonzero(places[:, 0] == k) for k in range(len(reps))]
    keep = np.ones(len(reps), dtype=bool)
    while True:
        after = keep.copy()
        for k in np.flatnonzero(keep):
            i = reps[k]
            group = groups[k]
            group = group[keep[labels[places[group, 1:]]].all(axis=1)]
            choices = set(masks[group].tolist())

            @lru_cache(None)
            def cover(remaining, slots):
                if not remaining:
                    return slots == 0 or 0 in choices
                if not slots:
                    return False
                bit = remaining & -remaining
                return any(cover(remaining ^ m, slots-1) for m in choices
                           if m & bit and m & remaining == m)

            after[k] = cover(int(((obs[i] > 0) & (obs[i] < 8)) @ bits), 5)
        if np.array_equal(keep, after):
            return keep
        keep = after


def line_orbits(points, reps, places):
    # A base-five digit for each distance, then sort whole arms under S5.
    arms = points[:, 2:].reshape(-1, 5, 7) @ (5 ** np.arange(7))
    ends = points[:, 0].astype(int)*5 + points[:, 1]
    def orbit(vertices):
        def key(order):
            a, b, c = order
            cols = (arms[a]*78125 + arms[b])*78125 + arms[c]
            return (ends[a], ends[b], ends[c], tuple(sorted(cols)))
        return min(key(order) for order in permutations(vertices))

    keys, ids = {}, []
    for k, j, t in places:
        small = orbit((reps[k], j, t))
        ids.append(keys.setdefault(small, len(keys)))
    return keys, np.array(ids), orbit


def margins(points, labels, full, obs):
    """One row per different margin. All right hand sides come from the radial quotient."""
    rows, targets = [], []
    seen = {}
    def add(values, target):
        row = np.bincount(labels, weights=values).astype(np.int64)
        key = row.tobytes()
        if key not in seen:
            seen[key] = int(target)
            rows.append(row)
            targets.append(int(target))
        else:
            assert seen[key] == target

    # When an arm first occurs, use its smallest not-yet-used index.
    arm = [-1, -1] + [k for k in range(5) for _ in range(7)] + [k for k in range(5) for _ in range(4)]
    def representative(seq):
        used = []
        for i in seq:
            k = arm[i]
            if k >= 0 and k not in used:
                if k != len(used):
                    return False
                used.append(k)
        return True
    radial = [quotient(0), quotient(1)]
    for i, j in product(range(len(full)), repeat=2):
        if representative((i, j)):
            for h in range(int(i >= 37), 9, 2):
                for k in range(int(j >= 37), 9, 2):
                    add((obs[:, i] == h) & (obs[:, j] == k),
                        radial[int(i >= 37)][k, full[i, j], h])
    core = [0, 1] + [2+7*k+j for k in range(5) for j in range(3)]
    for i, j, k in product(core, repeat=3):
        if representative((i, j, k)):
            add(COS[points[:, i]] * COS[points[:, j]] * COS[points[:, k]], 0)
    return np.array(rows), np.array(targets)


def system(check_model=False):
    dist, lines, full = fan()
    p, labels, reps = point_profiles()
    w = np.bincount(labels)
    obs = np.column_stack([2*p, 2*p[:, lines].min(axis=2)+1])
    places, inward = line_places(p, reps, obs)
    alive = supported(reps, labels, obs, places, inward)
    ok = alive[places[:, 0]] & alive[labels[places[:, 1:]]].all(axis=1)
    places, inward = places[ok], inward[ok]
    n = len(reps)
    line_keys, lids, line_key = line_orbits(p, reps, places)
    m = len(line_keys)
    pair_rows, pair_rhs = margins(p, labels, full, obs)
    rows, cols, coeff, rhs = [], [], [], []
    def add(inds, vals, target=0):
        rows.extend([len(rhs)]*len(inds))
        cols.extend(inds)
        coeff.extend(vals)
        rhs.append(target)
    for row, target in zip(pair_rows, pair_rhs):
        nz = np.flatnonzero(row)
        add(nz, row[nz], target)
    margin_end = len(rhs)
    cost = [0]*(n+m)
    near = 2 + 7*np.arange(5)
    chars = np.array([(p[:, 0] == 4) * (2*(p[:, a] == 3).astype(np.int8)-1) *
                      (2*(p[:, b] == 3).astype(np.int8)-1) for a, b in combinations(near, 2)])
    for k, i in enumerate(reps):
        if not alive[k]:
            add([k], [1])
            continue
        group = np.flatnonzero(places[:, 0] == k)
        j, t = places[group, 1:].T
        multi = 1 + (j == i).astype(int) + (t == i)
        ids = np.r_[k, n + lids[group]]
        tests = [np.r_[-5, multi]]
        for v in np.flatnonzero((obs[i] > 0) & (obs[i] < 8)):
            tests.append(np.r_[-1, inward[group, v]*multi])
        for row in np.unique(tests, axis=0):
            nz = np.flatnonzero(row)
            add(ids[nz], row[nz])
        # Every column is the signed contribution of both other points of a line.
        eqs = np.column_stack([-chars[:, i], (chars[:, j]+chars[:, t])*multi])
        for row, count in zip(*np.unique(eqs, axis=0, return_counts=True)):
            nz = np.flatnonzero(row)
            if not len(nz):
                continue
            if p[i, 0] == 3:
                s = len(cost)
                cost.extend([int(count*w[k])]*2)
                add(np.r_[ids[nz], s, s+1], np.r_[row[nz], -8, 8])
            else:
                add(ids[nz], row[nz])
    a = coo_matrix((np.array(coeff, dtype=np.int64), (rows, cols)),
                   shape=(len(rhs), len(cost))).tocsr()
    caps = np.r_[np.full(n, 1755), np.full(m, 2925), np.full(len(cost)-n-m, 1755)]
    print(f"{len(p)} named point profiles, {n} orbits, {alive.sum()} supported, {m} line orbits")
    if check_model:
        counts, model_lines = model(dist, p)
        mult = 1 + (places[:, 1] == reps[places[:, 0]]).astype(int)
        mult += (places[:, 2] == reps[places[:, 0]]).astype(int)
        sizes = np.zeros(m, dtype=np.int64)
        np.add.at(sizes, lids, w[places[:, 0]] * mult)
        assert np.all(sizes % 3 == 0)
        sizes //= 3
        assert np.all(120 % w == 0) and np.all(120 % sizes == 0)
        u = np.zeros(len(cost), dtype=np.int64)
        u[:n] = np.bincount(labels[counts], minlength=n)*(120//w)
        model_ids = [line_keys[line_key(triple)] for triple in model_lines]
        u[n:n+m] = np.bincount(model_ids, minlength=m)*(120//sizes)
        residual = a@u - 120*np.asarray(rhs)
        slack_rows = np.unique(a[:, n+m:].tocoo().row)
        assert np.all(residual[slack_rows] % 8 == 0)
        signed = residual[slack_rows]//8
        u[n+m::2] = np.maximum(signed, 0)
        u[n+m+1::2] = np.maximum(-signed, 0)
        assert np.array_equal(a@u, 120*np.asarray(rhs))
        assert np.all((u >= 0) & (u <= 120*caps)) and np.asarray(cost)@u <= 120*1280
        print(f"ATLAS fan satisfies all {len(rhs)} equations exactly")
    return a, np.asarray(rhs), np.asarray(cost), caps, margin_end


def verify(data, certificate):
    a, rhs, cost, caps, _ = data
    scale, entries = certificate['scale'], certificate['multipliers']
    assert type(scale) is int and scale > 0
    lam = np.zeros(len(rhs), dtype=np.int64)
    for i, v in entries:
        assert type(i) is int and type(v) is int and 0 <= i < len(lam) and lam[i] == 0 and v
        lam[i] = v
    # Verify that the sparse integer matrix-vector multiplication cannot overflow.
    max_lam = int(abs(lam).max())
    limit = 2**63-1
    assert int(abs(a).sum(axis=0).max())*max_lam + scale*int(cost.max()) < limit
    residual = scale*cost - a.T@lam
    bound = sum(int(x)*int(y) for x, y in zip(rhs, lam))
    bound += sum(min(int(v), 0)*int(cap) for v, cap in zip(residual, caps))
    print(f"integer lower bound on the weighted number of active pairs: {bound}/{scale}")
    assert bound > 127*scale
    return bound


def solve(data):
    from scipy.linalg import qr
    from scipy.optimize import linprog
    a, b, cost, caps, margin_end = data
    # This row selection only proposes a certificate. verify() uses the full system.
    m = a[:margin_end, :385].toarray().astype(float)
    _, r, piv = qr(m.T, pivoting=True, mode='economic')
    rank = np.count_nonzero(abs(r.diagonal()) > 1e-7)
    pick = np.r_[piv[:rank], np.arange(margin_end, len(b))]
    res = linprog(cost, A_eq=a[pick], b_eq=b[pick], options={'time_limit': 300})
    if not res.success:
        raise RuntimeError(res.message)
    scale = 10**8
    lam = np.zeros(len(b), dtype=np.int64)
    lam[pick] = np.rint(scale*res.eqlin.marginals).astype(np.int64)
    return {"scale": scale, "multipliers": [[int(i), int(lam[i])] for i in np.flatnonzero(lam)]}


def model(fan_metric, profiles):
    generators = np.load(ROOT / "data/generators.npy")
    edges = [(0, 72)]
    visited = set(edges)
    for u, v in edges:
        for g in generators:
            e = tuple(sorted((int(g[u]), int(g[v]))))
            if e not in visited:
                visited.add(e)
                edges.append(e)
    u, v = np.array(edges).T
    graph = csr_matrix((np.ones(len(u)), (u, v)), shape=(1755, 1755))
    d = shortest_path(graph+graph.T, unweighted=True).astype(np.int8)
    h = np.flatnonzero(d[0] == 3)
    o = np.flatnonzero(d[0] == 4)
    p = np.flatnonzero(d[0] == 2)
    b = (d[np.ix_(o, h)] == 1).astype(np.int64)
    t = (d[np.ix_(p, h)] == 1).astype(np.int64)
    dirs = [(a, c) for a, c in combinations(np.flatnonzero(d[0] == 1), 2) if d[a, c] == 1]
    histogram = Counter()
    active = 0
    for (a, aa), (c, cc) in combinations(dirs, 2):
        va, vc = d[a, o] == 3, d[c, o] == 3
        f = (2*va.astype(int)-1)*(2*vc.astype(int)-1)
        g = b.T@f
        active += int(np.count_nonzero(g))
        expected = 72 + f*(b@g)
        actual = np.count_nonzero((d[np.where(va, a, aa)] == 3) &
                                  (d[np.where(vc, c, cc)] == 3) & (d[o] == 2), axis=1)
        assert np.array_equal(4*actual, expected)
        assert 16*np.sum((actual-20)**2) + np.sum((t@g)**2) == 65536
        histogram.update(actual.tolist())
    assert histogram == {20: 10240} and active == 1280
    print(f"ATLAS root: {dict(histogram)}, {active} active pairs")
    y = o[0]
    named = [0, y]
    for a in np.flatnonzero((d[0] == 1) & (d[y] == 3)):
        c = np.flatnonzero((d[a] == 1) & (d[y] == 2)).item()
        end = np.flatnonzero((d[c] == 1) & (d[y] == 1)).item()
        path = (0, a, c, end, y)
        named.extend(path[1:-1])
        named.extend(np.flatnonzero((d[u] == 1) & (d[v] == 1)).item()
                     for u, v in zip(path, path[1:]))
    assert np.array_equal(d[np.ix_(named, named)], fan_metric)
    lookup = {row.tobytes(): j for j, row in enumerate(profiles)}
    observed = np.array([lookup[row.tobytes()] for row in d[:, named]])
    lines = [tuple((u, v, w)) for u, v in edges
             for w in np.flatnonzero((d[u] == 1) & (d[v] == 1)) if v < w]
    assert len(lines) == 2925
    return observed, observed[np.asarray(lines)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', action='store_true')
    parser.add_argument('--solve', action='store_true')
    args = parser.parse_args()
    data = system(check_model=args.model)
    if args.solve:
        certificate = solve(data)
        verify(data, certificate)
        CERTIFICATE.write_text(json.dumps(certificate, separators=(',', ':'))+'\n')
    else:
        verify(data, json.loads(CERTIFICATE.read_text()))
