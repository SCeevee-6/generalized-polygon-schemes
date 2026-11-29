"""Certify classical recognition after any three folded columns are erased."""
import json
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
from pysat.solvers import Cadical195
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from line_exterior_rank import ROOT, octagon
from line_exterior_split import cycle_formula, cycles, folded_layers, replay, support_tables


def root_action(generators, lines, inward):
    # Lower case acts by a source generator, upper case by its inverse.
    perms = dict(zip("ab", generators))
    perms.update({k.upper(): np.argsort(v) for k, v in list(perms.items())})
    column_id = {tuple(lines[g]): i for i, g in enumerate(inward)}
    gens = []
    for word in ("bbaBB", "bbbababbABABBBAB", "ababbbabbABBBABAB"):
        f = np.arange(generators.shape[1])
        for letter in word:
            f = perms[letter][f]
        assert np.array_equal(np.sort(f[lines[0]]), lines[0])
        gens.append(np.array([column_id[tuple(t)] for t in np.sort(f[lines[inward]], axis=1)],
                             dtype=np.int16))
    group = [np.arange(len(inward), dtype=np.int16)]
    seen = {group[0].tobytes()}
    for f in group:
        for g in gens:
            product = g[f]
            key = product.tobytes()
            if key not in seen:
                seen.add(key)
                group.append(product)
    group = np.array(group)
    assert len(group) == 12288 and len(np.unique(group[:, 0])) == len(inward)
    return group


def check_retained_splits(supports, all_cycles, erased):
    def surviving(records):
        return records[~np.isin(records[:, :, 0], erased).any(axis=1)].tolist()

    eights, tens = (surviving(records) for records in all_cycles)
    clauses, _, _ = cycle_formula(supports, eights, tens, erased)
    with Cadical195(bootstrap_with=clauses, with_proof=True) as solver:
        assert solver.solve() is False
        proof = solver.get_proof()
    replay(clauses, proof)


def frontier_distances(rows, fine, erased):
    """Keep all exterior lines, the surviving leaves and their inward lines."""
    nrows = len(rows)
    ncols = int(rows.max()) + 1
    missing = np.isin(rows, erased)
    deficit = missing.sum(axis=1)
    frontier = np.flatnonzero(deficit)
    retained = np.setdiff1d(np.arange(ncols), erased)
    r, j = np.nonzero(~missing)
    left = np.r_[r, nrows + np.repeat(retained, 2)]
    right = nrows + ncols + np.r_[fine[r, j], (2 * retained[:, None] + [0, 1]).ravel()]
    n = nrows + 3 * ncols
    graph = csr_matrix((np.ones(len(left)), (left, right)), shape=(n, n))
    distances = shortest_path(graph, indices=frontier, directed=False, unweighted=True)
    return frontier, deficit[frontier], distances[:, frontier]


def far_quartets(far):
    for i, adjacent in enumerate(far):
        for j in np.flatnonzero(adjacent[:i]):
            common = adjacent[:j] & far[j, :j]
            for k in np.flatnonzero(common):
                for l in np.flatnonzero(common[:k] & far[k, :k]):
                    yield (l, k, j, i)


def check_missing_leaves(rows, fine, erased):
    frontier, demand, distances = frontier_distances(rows, fine, erased)
    candidates = set(far_quartets(distances >= 14))
    forced = set()
    while demand.any():
        counts = np.bincount(np.array(sorted(candidates), dtype=int).ravel(), minlength=len(frontier))
        assert (counts >= demand).all()
        tight = set(np.flatnonzero((demand > 0) & (counts == demand)))
        new = {q for q in candidates if tight.intersection(q)}
        assert new, "row counts do not force the missing quartets"
        demand -= np.bincount(np.array(sorted(new)).ravel(), minlength=len(frontier))
        assert (demand >= 0).all()
        forced.update(new)
        saturated = set(np.flatnonzero(demand == 0))
        candidates = {q for q in candidates - new if not saturated.intersection(q)}
    actual = {tuple(np.flatnonzero((fine[frontier] == leaf).any(axis=1)))
              for leaf in (2 * erased[:, None] + [0, 1]).ravel()}
    assert forced == actual and len(forced) == 2 * len(erased)


def check_far_matching(fine):
    # Independent last step once every leaf is recovered. Here the two halves
    # of column g have labels 2g, 2g+1; the graph does not use this pairing.
    nrows, nleaves = len(fine), int(fine.max()) + 1
    r = np.repeat(np.arange(nrows), 3)
    graph = csr_matrix((np.ones(len(r)), (r, nrows + fine.ravel())),
                       shape=(nrows + nleaves,) * 2)
    for start in range(0, nleaves, 128):
        leaves = np.arange(start, min(start + 128, nleaves))
        d = shortest_path(graph, indices=nrows + leaves, directed=False, unweighted=True)
        observer, far = np.nonzero(d[:, nrows:] >= 14)
        assert np.array_equal(observer, np.arange(len(leaves)))
        assert np.array_equal(far, leaves ^ 1)


def main():
    gens = np.load(ROOT / "data/generators.npy")
    distances, lines = octagon(gens)
    outer, inward, siblings = folded_layers(distances, lines, 0)
    rows, supports = support_tables(lines[outer], siblings)
    all_cycles = [np.array(list(cycles(rows, supports, n)), dtype=np.int16) for n in (8, 10)]
    assert [len(records) for records in all_cycles] == [1536, 49152]
    rows = np.array(rows)
    fine = 2 * rows + (lines[outer] == siblings[rows, 1])
    assert np.array_equal(lines[outer], siblings.ravel()[fine])
    group = root_action(gens, lines, inward)
    covered = np.zeros((len(inward), len(inward)), dtype=bool)
    example_sets = json.loads(Path(__file__).with_suffix(".json").read_text())
    for item in example_sets:
        erased = np.array(item)
        assert len(np.unique(erased)) == len(erased) == 48 and min(erased) >= 0 and max(erased) < len(inward)
        check_retained_splits(supports, all_cycles, erased)
        check_missing_leaves(rows, fine, erased)
        images = group[:, erased]
        containing_zero = images[(images == 0).any(axis=1)]
        covered[containing_zero[:, :, None], containing_zero[:, None, :]] = True
    # Column transitivity takes one member of any triple to 0.
    assert all(covered[a, b] for a, b in combinations(range(1, len(inward)), 2))
    check_far_matching(fine)
    print(f"{len(example_sets)} sets of 48: split proofs replayed, all 96 missing leaves forced in each")
    print(f"all {comb(len(inward), 3)} triples covered; exactly 768 far pairs")


if __name__ == "__main__":
    main()
