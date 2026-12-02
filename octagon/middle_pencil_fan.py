"""Eight distinct projections through a boundary point, including free tree labels."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from middle_leaf_pencil import admissible_blocks, example, projections


def switch_classes(table):
    """Orbits of the two pairings preserving the target coarse label."""
    coarse = 2*(table[:, 2]//4) + table[:, 2]%2
    graph_edges = []
    for i in (0, 1):
        key = table[:, i]*32 + coarse
        counts = np.bincount(key)
        assert set(counts) == {0, 2}
        x, y = np.argsort(key).reshape(-1, 2).T
        assert ((table[x, 2] ^ table[y, 2]) == 2).all()
        graph_edges.append((x, y))
    x, y = np.concatenate(graph_edges, axis=1)
    num, part = connected_components(csr_matrix((np.ones(len(x)), (x, y)),
                                                shape=(2048, 2048)), directed=False)
    assert num == 256 and set(np.bincount(part)) == {8}
    return coarse


def possible_leaves(table, coarse):
    support = projections(table)
    # The support in the two unchanged sectors is fixed. In sector 2
    # the two labels allowed at a row have the same signed neighbors.
    twin = np.arange(64)^2
    assert np.array_equal(support[0], support[0][:, twin])
    assert np.array_equal(support[1], support[1][twin])
    leaves = []
    for i in range(3):
        blocks = []
        labels = coarse if i == 2 else table[:, i]
        for label in np.unique(labels):
            rows = np.flatnonzero(labels == label)
            local = admissible_blocks(table, support, i, rows, known_branches=())
            blocks.extend(rows[list(b)] for b in local)
        leaves.append(np.array(blocks, dtype=np.int32))
    return leaves


def forced_groups(table, leaves, i):
    # Signed labels in distinct depth-two branches need four distinct
    # intermediates on their unique length-eight incidence geodesics.
    counts = np.zeros((64, 64), dtype=int)
    for j, blocks in enumerate(leaves):
        if i == j:
            continue
        labels = table[blocks, i]
        for a, b in combinations(range(4), 2):
            np.add.at(counts, (labels[:, a], labels[:, b]), 1)
    same = counts + counts.T < 4
    same[np.arange(64), np.arange(64)^1] = True
    _, groups = connected_components(same, directed=False)
    assert Counter(np.bincount(groups)) == {8: 8}
    return groups


def partitions(left):
    """Perfect matchings of the eight forced groups."""
    if not left:
        yield ()
        return
    a, *tail = left
    for b in tail:
        for rest in partitions([x for x in tail if x != b]):
            yield ((a, b),) + rest


@lru_cache(maxsize=262144)
def distinct_targets(masks):
    if not masks:
        return True
    first, *tail = masks
    while first:
        bit = first & -first
        remaining = tuple(sorted((m & ~bit for m in tail), key=int.bit_count))
        if distinct_targets(remaining):
            return True
        first ^= bit
    return False


def fan_filter(table, leaves, i, middles):
    """Use just this one sector's branches, leaving both other trees free."""
    label = middles[table[:, i]//2]  # Branch in high bits, local middle in low three.
    target_bit = 1 << (label % 8)
    dest = label//8
    choices = []
    for j in range(3):
        if j == i:
            continue
        blocks = leaves[j]
        ordering = np.argsort(dest[blocks], axis=1)
        sorted_rows = np.take_along_axis(blocks, ordering, axis=1)
        transverse = sorted_rows[np.all(dest[sorted_rows] == np.arange(4), axis=1)]
        masks = np.zeros((4, 2048), dtype=np.uint8)
        for d in range(4):
            np.bitwise_or.at(masks[d], transverse.ravel(),
                             np.repeat(target_bit[transverse[:, d]], 4).astype(np.uint8))
        choices.append(masks)
    selected = leaves[i]
    for d in range(4):
        left, right = (m[d, selected] for m in choices)
        readings = np.column_stack((left, right))
        own = dest[selected[:, 0]] == d
        eligible = (~own & readings.all(axis=1)
                    & (np.bitwise_or.reduce(readings, axis=1) == 255))
        passing = own.copy()
        if eligible.any():
            patterns, inv = np.unique(np.sort(readings[eligible], axis=1), axis=0, return_inverse=True)
            tests = [distinct_targets(tuple(sorted(map(int, pat), key=int.bit_count))) for pat in patterns]
            passing[eligible] = np.asarray(tests)[inv]
        selected = selected[passing]
        if not len(selected):
            break
    return selected


def enumerate_trees():
    table = example()
    coarse = switch_classes(table)
    leaves = possible_leaves(table, coarse)
    print('Induced matchings before any branches', [len(x) for x in leaves], flush=True)
    forced = [forced_groups(table, leaves, i) for i in (0, 1)]
    # All forced identifications are safe simultaneously.
    for j, blocks in enumerate(leaves):
        use = np.ones(len(blocks), dtype=bool)
        for i, labels in enumerate(forced):
            if j != i:
                groups = np.sort(labels[table[blocks, i]], axis=1)
                use &= np.all(groups[:, 1:] != groups[:, :-1], axis=1)
        leaves[j] = blocks[use]
    choices = []
    for i, labels in enumerate(forced):
        census = Counter()
        survivors = []
        for parts in partitions(list(range(8))):
            middles = np.empty(32, dtype=int)
            for d, pair in enumerate(parts):
                group = np.flatnonzero(np.isin(labels[::2], pair))
                assert len(group) == 8
                middles[group] = 8*d + np.arange(8)
            selected = fan_filter(table, leaves, i, middles)
            count = len(np.unique(selected))
            census[count] += 1
            if count == 2048:
                survivors.append(middles)
        print('sector', i, 'covered rows for the 105 partitions', dict(sorted(census.items())),
              flush=True)
        assert len(survivors) == 17
        choices.append(survivors)
    return table, leaves, choices


def transverse(blocks, branch):
    values = np.sort(branch[blocks], axis=1)
    return blocks[np.all(values[:, 1:] != values[:, :-1], axis=1)]


def check_joint():
    table, leaves, choices = enumerate_trees()
    counts = Counter()
    for left in choices[0]:
        for right in choices[1]:
            eligible = leaves.copy()
            for i, middles in enumerate((left, right)):
                branch = middles[table[:, i]//2]//8
                for j in range(3):
                    if j != i:
                        eligible[j] = transverse(eligible[j], branch)
            survivors = fan_filter(table, eligible, 0, left)
            covered = len(np.unique(survivors))
            assert covered < 2048
            counts[covered] += 1
    assert sum(counts.values()) == 289 and max(counts) == 1920
    print('Joint tree choices by surviving row count', dict(sorted(counts.items())))


def model_control():
    from root_grid_switch import ROOT, octagon, prefixes
    distances, lines = octagon(np.load(ROOT / 'data/generators.npy'))
    depth = distances[lines[0]].min(axis=0)
    sector = distances[lines[0]].argmin(axis=0)
    outer = set(np.flatnonzero((depth[lines] == 3).all(axis=1)))
    pref = prefixes(lines, depth, sector, outer)
    table = np.empty((2048, 3), dtype=int)
    leaves = []
    middles_by_sector = []
    for i in range(3):
        _, middle = np.unique(pref[4][i], return_inverse=True)
        _, branch = np.unique(pref[2][i], return_inverse=True)
        mids = np.empty(32, dtype=int)
        for d in range(4):
            mids[np.unique(middle[branch == d])] = 8*d + np.arange(8)
        table[:, i] = 2*middle
        for m in range(32):
            use = middle == m
            _, bit = np.unique(pref[5][i, use], return_inverse=True)
            table[use, i] += bit
        leaves.append(np.argsort(pref[7][i]).reshape(512, 4))
        middles_by_sector.append(mids)
    for i, mids in enumerate(middles_by_sector):
        assert np.array_equal(fan_filter(table, leaves, i, mids), leaves[i])
    print('Ree–Tits: all 1,536 actual leaves pass the eight-projection test.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model-control', action='store_true')
    check_model = parser.parse_args().model_control
    check_joint()
    if check_model:
        model_control()
