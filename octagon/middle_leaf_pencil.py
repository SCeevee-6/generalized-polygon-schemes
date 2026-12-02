"""Exact-cover census and an intersecting-line certificate for signed middles.

Run from the repository root with NumPy and SciPy. Use --classical-control
to check the four projection bits directly in the ATLAS model as well.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


LATIN = (
    "4fd7921b5ec60a83", "c65e0a83d74f921b", "7df4b1296ce538a0", "e56c38a0f47db129",
    "19b2d47f3a805ce6", "a3086ec5912bf74d", "2b91f74d08a36ec5", "803a5ce6b219d47f",
    "5ec6a0384fd729b1", "d74f29b1c65ea038", "f47d1b92e56c830a", "6ce5830a7df41b92",
    "b2194df7803ac56e", "08a3e65c2b917fd4", "3a80c56e19b24df7", "912b7fd4a308e65c",
)
SIGN_X = (0xb782, 0x12e4, 0x4772, 0x1deb, 0x7e48, 0x2bde, 0x8eb8, 0xdb2e,
          0x478d, 0xe2eb, 0xede4, 0x4882, 0x2b21, 0x7eb7, 0x71b8, 0xdbd1)
SIGN_Y = (0x27b4, 0x7dd2, 0x72dd, 0xd744, 0xb4e7, 0x1e71, 0xee81, 0x4417,
          0x2844, 0x7222, 0x82d2, 0x274b, 0xee7e, 0x44e8, 0x4be7, 0x1e8e)


def example():
    rows = []
    for a, b, x, y, sign in product(range(2), range(2), range(16), range(16), range(2)):
        z = int(LATIN[x][y], 16) ^ (a & b)
        left = (4*x + 2*a + (sign ^ ((SIGN_X[x] >> z) & 1))) ^ (16*a)
        right = (4*y + 2*b + (sign ^ ((SIGN_Y[y] >> z) & 1))) ^ (16*b)
        rows.append((left, right, 4*z + 2*(a ^ b ^ sign) + sign))
    return np.array(rows, dtype=np.int64)


def projections(table):
    support = np.zeros((3, 64, 64), dtype=bool)
    for i in range(3):
        support[i, table[:, (i+1) % 3], table[:, (i+2) % 3]] = True
    return support


def check_middle(table):
    middle = table // 2
    assert len(set(map(tuple, middle))) == 2048
    for i, j in permutations(range(3), 2):
        assert len(set(zip(middle[:, i], table[:, j]))) == 2048
    edges = []
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        key = 32*middle[:, j] + middle[:, k]
        assert np.all(np.bincount(key, minlength=1024) == 2)
        u, v = np.argsort(key).reshape(-1, 2).T
        if i == 2:
            assert np.all((middle[u, i] ^ middle[v, i]) == 1)
        else:
            assert np.all(table[u, i] // 16 != table[v, i] // 16)
        edges.append((u, v))
    u, v = np.concatenate(edges, axis=1)
    graph = csr_matrix((np.ones(len(u)), (u, v)), shape=(2048, 2048))
    _, component = connected_components(graph, directed=False)
    assert Counter(np.bincount(component)) == {16: 128}
    # Name components by their least row so the certificate needs no graph-library ordering.
    first = np.full(128, 2048)
    np.minimum.at(first, component, np.arange(2048))

    signs = np.zeros((2048, 96), dtype=np.int64)
    for i in range(3):
        signs[np.arange(2048), 32*i+middle[:, i]] = 1-2*(table[:, i] % 2)
    gram = signs.T @ signs
    ident = np.eye(96, dtype=np.int64)
    assert not ((gram-32*ident) @ (gram-64*ident) @ (gram-80*ident)).any()
    assert np.trace(gram) == 6144 and np.trace(gram @ gram) == 417792
    return first[component]


def admissible_blocks(table, support, sector, rows, *, known_branches=None):
    """All induced four-edge matchings with four different branches on each side.

    The returned entries index the supplied rows locally. The family census
    also uses this routine before assigning the rows to one of two middles.
    """
    j, k = (sector+1) % 3, (sector+2) % 3
    left, right = table[rows, j], table[rows, k]
    chords = support[sector, left[:, None], right[None, :]]
    compatible = ~(chords | chords.T)
    for i, labels in ((j, left), (k, right)):
        if known_branches is None or i in known_branches:
            branch = labels // 16
            compatible &= branch[:, None] != branch[None, :]
    forward = [set(np.flatnonzero(compatible[r, r+1:]) + r+1) for r in range(len(rows))]
    return [(a, b, c, d) for a in range(len(rows)) for b in forward[a]
            for c in forward[a] & forward[b] for d in forward[a] & forward[b] & forward[c]]


def exact_cover(blocks, size=32):
    """Return indices of disjoint blocks covering the fibre, or None."""
    choices = [[] for _ in range(size)]
    for idx, block in enumerate(blocks):
        mask = sum(1 << int(x) for x in block)
        assert mask.bit_count() == len(block)
        for x in block:
            choices[x].append((mask, idx))

    def visit(unused):
        if not unused:
            return ()
        candidates = min(
            ([p for p in choices[x] if p[0] & unused == p[0]]
             for x in range(size) if unused & (1 << x)), key=len)
        for mask, idx in candidates:
            rest = visit(unused ^ mask)
            if rest is not None:
                return (idx,) + rest
        return None

    return visit((1 << size) - 1)


def paired_completion(table, support):
    # These choices split the eight middles below every depth-two line four and four.
    bit = table // 2 % 2
    bit[:, 2] ^= np.isin(table[:, 2] // 4, [3, 7, 9, 13])
    branch = table // 16
    depth3 = 2*branch + bit
    folded = np.full_like(table, -1)
    leaves = np.full_like(table, -1)
    for i in range(3):
        for label in range(64):
            rows = np.flatnonzero(table[:, i] == label)
            blocks = admissible_blocks(table, support, i, rows)
            by_word = defaultdict(list)
            for block in blocks:
                face = rows[list(block)]
                words = tuple(sum(int(bit[r, j]) << int(branch[r, j]) for r in face)
                              for j in range(3) if j != i)
                by_word[words].append(block)
            pairs = [u+v for (x, y), group in by_word.items() if x < 8
                     for u in group for v in by_word.get((15 ^ x, 15 ^ y), [])]
            solution = exact_cover(pairs)
            assert solution is not None and len(solution) == 4
            for k, idx in enumerate(solution):
                group = rows[list(pairs[idx])]
                folded[group, i] = 4*label + k
                leaves[group, i] = 2*(4*label+k) + np.repeat([0, 1], 4)
    levels = (None, np.zeros_like(table), branch, depth3, table//2, table, folded, leaves)
    for h in range(2, 8):
        for i in range(3):
            child = levels[h][:, i]
            parent = levels[h-1][:, i]
            assert len(set(zip(child, parent))) == len(set(child))
            assert set(Counter(dict(zip(child, parent)).values()).values()) == {4 if h % 2 == 0 else 2}
    for h in range(2, 8):
        for i, j in permutations(range(3), 2):
            assert len(set(zip(levels[h][:, i], levels[9-h][:, j]))) == 2048


def switch_invariants(table, component, support):
    # Signed projections and the unsigned face set are fixed even for a single switch.
    for part in np.unique(component):
        group = table[component == part]
        moved = group.copy()
        moved[:, 2] ^= 2
        assert set(map(tuple, moved//2)) == set(map(tuple, group//2))
        for i, j in combinations(range(3), 2):
            assert Counter(zip(moved[:, i], moved[:, j])) == Counter(zip(group[:, i], group[:, j]))
    twin = np.arange(64) ^ 2
    assert np.array_equal(support[0], support[0][:, twin])
    assert np.array_equal(support[1], support[1][twin, :])


def family_census(table, component, support):
    # Only sector 2 can change its available leaves. Choices separate by z.
    for z in range(16):
        group = np.flatnonzero(table[:, 2] // 4 == z)
        parts = np.unique(component[group])
        assert len(parts) == 8 and all(np.all(table[component == c, 2] // 4 == z) for c in parts)
        fibres = []
        for sign in (0, 1):
            rows = group[table[group, 2] % 2 == sign]
            blocks = np.array(admissible_blocks(table, support, 2, rows))
            fibres.append((table[rows, 2]//2 % 2, np.searchsorted(parts, component[rows]), blocks))

        def admits_partition(mask):
            for original, part_ids, blocks in fibres:
                twin = original ^ ((mask >> part_ids) & 1)
                for which in (0, 1):
                    rows = np.flatnonzero(twin == which)
                    assert len(rows) == 32
                    available = blocks[np.all(twin[blocks] == which, axis=1)]
                    if not len(available) or exact_cover(np.searchsorted(rows, available)) is None:
                        return False
            return True

        counts = Counter(mask.bit_count() for mask in range(256) if admits_partition(mask))
        assert counts == {0: 1, 2: 8, 4: 18, 6: 8, 8: 1}


def pencil_certificate(table, component, support):
    # For each leaf containing the specified row, find its row in branch 3 of sector 2.
    expected = {
        1725: ((184, 31), (220, 24)),
        1753: ((220, 24), (184, 30)),
    }
    for row, pair in expected.items():
        assert table[row, 2] // 16 == 1
        for i in (0, 1):
            rows = np.flatnonzero(table[:, i] == table[row, i])
            observed = []
            for local in admissible_blocks(table, support, i, rows):
                block = rows[list(local)]
                if row in block:
                    target, = block[table[block, 2] // 16 == 3]
                    observed.append((component[target], table[target, 2] // 2))
            assert observed == [pair[i]]*2


def branch_cuts(table, add_repeat_edges=True):
    """Surviving balanced cuts for each of the twelve depth-two lines, with child 0 fixed.

    Input entries encode the signed middle as in middle_signed_candidate.csv.
    This is a necessary projection test, and does not select a joint leaf partition.
    """
    assert table.shape == (2048, 3) and np.all((0 <= table) & (table < 64))
    middle = table // 2
    branch = table // 16
    support = projections(table)
    # For a leaf in sector j on row r, collect all possible middle labels
    # reached in branch d of sector i. The eight possibilities fit in a byte.
    target = np.zeros((3, 3, 2048, 4), dtype=np.uint8)
    for j, label in product(range(3), range(64)):
        rows = np.flatnonzero(table[:, j] == label)
        assert len(rows) == 32
        for local in admissible_blocks(table, support, j, rows):
            leaf = rows[list(local)]
            for i in range(3):
                if i != j:
                    for r in leaf:
                        target[j, i, leaf, branch[r, i]] |= 1 << int(middle[r, i] % 8)

    cuts = {}
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        edge = 32*middle[:, j] + middle[:, k]
        assert np.all(np.bincount(edge, minlength=1024) == 2)
        u, v = np.argsort(edge).reshape(-1, 2).T
        for d in range(4):
            elsewhere = branch[:, i] != d
            left, right = target[j, i, elsewhere, d], target[k, i, elsewhere, d]
            # Some available pair has opposite bits iff both sets are nonempty
            # and their union meets both colors of the cut.
            obligations = set(np.where((left != 0) & (right != 0), left | right, 0).tolist())
            if add_repeat_edges:
                same = (branch[u, i] == d) & (branch[v, i] == d)
                for x, y in zip(middle[u[same], i], middle[v[same], i]):
                    obligations.add((1 << int(x % 8)) | (1 << int(y % 8)))
            cuts[i, d] = [c for c in range(1, 256, 2) if c.bit_count() == 4
                          and all((c & e) and ((255 ^ c) & e) for e in obligations)]
    return cuts


def saved_table_check():
    table = np.loadtxt(Path(__file__).with_name('middle_signed_candidate.csv'), delimiter=',', dtype=int)
    support = projections(table)
    for i, label in product(range(3), range(64)):
        rows = np.flatnonzero(table[:, i] == label)
        blocks = admissible_blocks(table, support, i, rows)
        assert len(set(x for block in blocks for x in block)) < 32


def classical_control():
    from root_grid_switch import ROOT, octagon, prefixes
    distances, lines = octagon(np.load(ROOT / 'data/generators.npy'))
    depth = distances[lines[0]].min(axis=0)
    sector = distances[lines[0]].argmin(axis=0)
    outer = set(np.flatnonzero((depth[lines] == 3).all(axis=1)))
    pref = prefixes(lines, depth, sector, outer)
    for i in range(3):
        branches, branch = np.unique(pref[2][i], return_inverse=True)
        bit = np.zeros(2048, dtype=int)
        for d in range(len(branches)):
            use = branch == d
            children, bit[use] = np.unique(pref[3][i, use], return_inverse=True)
            assert len(children) == 2
        words = []
        for j in range(3):
            if j == i:
                continue
            leaves, index = np.unique(pref[7][j], return_inverse=True)
            assert len(set(zip(index, branch))) == 2048
            value = np.zeros(len(leaves), dtype=int)
            np.bitwise_or.at(value, index, bit << branch)
            words.append(value[index])
        assert np.array_equal(words[0] ^ words[1], 15 ^ (1 << branch))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--classical-control', action='store_true')
    args = parser.parse_args()
    saved_table_check()
    table = example()
    support = projections(table)
    component = check_middle(table)
    paired_completion(table, support)
    print("2048 simple faces in 128 components of 16; all 192 paired partitions and prefixes pass")
    switch_invariants(table, component, support)
    family_census(table, component, support)
    print("36^16 of 2^128 labelled tables admit all 192 leaf partitions")
    assert [len(v) for v in branch_cuts(table, False).values()] == [2]*8 + [1]*4
    assert [len(v) for v in branch_cuts(table).values()] == [2]*8 + [0]*4
    assert set(map(tuple, (table[[2, 3]] // 2))) == {(0, 2, 30), (0, 2, 31)}
    pencil_certificate(table, component, support)
    print("Rows 1725 and 1753 force sector-2 middles 30 and 31 to share their ancestor after any switches")
    if args.classical_control:
        classical_control()
        print("All 6144 projection comparisons pass in Ree–Tits at the model root")


if __name__ == '__main__':
    main()
