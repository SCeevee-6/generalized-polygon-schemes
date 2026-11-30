"""Boundary and sibling certificates for the square-free double covers of K."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from contracted_square_covers import classical_component, signed_lift


# An affine binary equation is a bit mask; bit zero is the constant term.
def impose(basis, equations):
    for row in equations:
        while row > 1 and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        if row == 1:
            return False
        if row:
            basis[row.bit_length()] = row
    return True


def remainder(row, basis):
    for pivot in sorted(basis, reverse=True):
        if row & (1 << (pivot - 1)):
            row ^= basis[pivot]
    return row


def canonical(basis):
    reduced = {}
    for pivot, row in sorted(basis.items()):
        reduced[pivot] = remainder(row, reduced)
    return tuple(reduced.values())


def substitute(row, images):
    result = 0
    while row:
        bit = row & -row
        result ^= images[bit]
        row ^= bit
    return result


def signed_edges(matches):
    n = len(matches)
    edges = sorted((a, b) for a in range(n) for b in matches[a] if a < b)
    variables = {edge: 2 << i for i, edge in enumerate(edges)}
    graph = [[(b, variables[tuple(sorted((a, b)))]) for b in row]
             for a, row in enumerate(matches)]
    basis = {}
    for i, j in combinations(range(5), 2):
        seen = set()
        for start in range(n):
            if start in seen:
                continue
            x, equation = start, 1
            for color in (i, j) * 4:
                seen.add(x)
                x, voltage = graph[x][color]
                equation ^= voltage
            assert x == start and impose(basis, [equation])
    assert len(basis) == 562
    # Set tree voltages to zero to represent each switching class once.
    tree = [0]
    seen = set(tree)
    for a in tree:
        for b, voltage in graph[a]:
            if b not in seen:
                tree.append(b)
                seen.add(b)
                assert impose(basis, [voltage])
    free = [v for v in variables.values() if v.bit_length() not in basis]
    assert len(free) == 207
    compact = {v: 2 << k for k, v in enumerate(sorted(free))}
    compact[1] = 1
    return [[(b, substitute(remainder(v, basis), compact)) for b, v in row] for row in graph]


FIRST_SHEET = 208
SECOND_SHEET = FIRST_SHEET + 128


def trace_words(graph):
    words = {0: 0}
    queue = [0]
    for a in queue:
        for color, (b, _) in enumerate(graph[a]):
            word = words[a] ^ (31 ^ (1 << color))
            if b not in words:
                queue.append(b)
                words[b] = word
            assert words[b] == word
    return words


def separation(graph, category, depth, second_sheet):
    """Equations forbidding every outer path of length at most depth."""
    endpoint = {}
    for j, a in enumerate(category):
        b, sign = graph[a][0]
        endpoint[a], endpoint[b] = (j, 0), (j, sign)
    result = {}
    for j, a in enumerate(category):
        paths = [set() for _ in category]

        def visit(p, previous, voltage, remaining):
            if p in endpoint:
                k, offset = endpoint[p]
                paths[k].add(voltage ^ offset)
            if remaining:
                for b, sign in graph[p]:
                    if b != previous:
                        visit(b, p, voltage ^ sign, remaining - 1)

        b, sign = graph[a][0]
        visit(a, b, 0, depth)
        visit(b, a, sign, depth)
        for k, voltages in enumerate(paths):
            sheets = (1 << (FIRST_SHEET + j)) ^ (1 << (second_sheet + k))
            system = {}
            if impose(system, (sheets ^ v ^ 1 for v in voltages)):
                result[j, k] = tuple(system.values())
    return result


def project(system):
    # All sheet columns pivot above all 207 signing coordinates.
    return canonical({p: row for p, row in system.items() if p <= FIRST_SHEET})


def boundary_spaces(graph, words):
    category = [a for a, row in enumerate(graph) if a < row[0][0] and words[a] % 2 == 0]
    assert len(category) == 128 and category[0] == 0
    near = separation(graph, category, 5, FIRST_SHEET)
    cross = separation(graph, category, 4, SECOND_SHEET)
    mates = [(a, b) for (a, b), rows in near.items() if a < b and not rows]
    assert sorted(v for pair in mates for v in pair) == list(range(128))
    sign_mask = (1 << FIRST_SHEET) - 1
    second = {pair: tuple((r & sign_mask) | ((r >> FIRST_SHEET) << SECOND_SHEET) for r in rows)
              for pair, rows in near.items()}

    # The first quartet projects to four distinct edges and contains edge 0.
    spaces = set()
    first_count = 0
    for others in combinations(range(1, len(category)), 3):
        first = (0,) + others
        system = {}
        if not all(pair in near and impose(system, near[pair]) for pair in combinations(first, 2)):
            continue
        first_count += 1
        # A sibling quartet with repeated projection contains both sheets at each mate.
        if any(all(cross.get((v, t)) == () for v in first for t in pair) for pair in mates):
            spaces.add(project(system))

        eligible = []
        for r in range(len(category)):
            pairs = [(v, r) for v in first]
            if all(pair in cross for pair in pairs):
                equations = tuple(row for pair in pairs for row in cross[pair])
                if impose(system.copy(), equations):
                    eligible.append((r, equations))

        def extend(chosen, options, current):
            if len(chosen) == 4:
                spaces.add(project(current))
                return
            for j, (r, equations) in enumerate(options):
                child = current.copy()
                if impose(child, equations) and all((v, r) in second and impose(child, second[v, r])
                                                    for v in chosen):
                    extend(chosen + [r], options[j + 1:], child)

        extend([], eligible, system)
    assert first_count == 3191 and len(spaces) == 1776
    return sorted(spaces)


def action(graph, target, colors):
    """Pull back edge signs under a base automorphism and restore the tree gauge."""
    image = {0: target}
    potential = {0: 0}
    queue = [0]
    for a in queue:
        for k, (b, _) in enumerate(graph[a]):
            dest, sign = graph[image[a]][colors[k]]
            if b not in image:
                queue.append(b)
                image[b] = dest
                potential[b] = potential[a] ^ sign
            assert image[b] == dest
    assert len(set(image.values())) == len(graph)
    images = {1: 1}
    for a, row in enumerate(graph):
        for k, (b, sign) in enumerate(row):
            if sign > 1 and sign.bit_count() == 1:
                value = potential[a] ^ potential[b] ^ graph[image[a]][colors[k]][1]
                assert images.get(sign, value) == value
                images[sign] = value
    assert len(images) == 208
    for a, row in enumerate(graph):
        for k, (b, sign) in enumerate(row):
            assert substitute(sign, images) == potential[a] ^ potential[b] ^ graph[image[a]][colors[k]][1]
    return images


def fixed_by(actions):
    system = {}
    for images in actions:
        assert impose(system, (key ^ value for key, value in images.items()))
    return canonical(system)



def check_uncoloured_witness(matches):
    lift = signed_lift(matches)
    graph = csr_matrix((np.ones(lift.size), (np.repeat(np.arange(len(lift)), 5), lift.ravel())),
                       shape=(len(lift), len(lift)))
    dist = shortest_path(graph, directed=False, unweighted=True).astype(int)
    edges = [(x, y) for x, row in enumerate(lift) for y in row if x < y]

    def far(e, f):
        return all(dist[x, y] >= 6 for x in e for y in f)

    quartets = []
    for y in lift[0, :2]:
        e = (0, y)
        candidates = [other for other in edges if far(e, other)]
        triples = [t for t in combinations(candidates, 3) if all(far(a, b) for a, b in combinations(t, 2))]
        assert len(triples) == 1 and (1, y ^ 1) in triples[0]
        quartets.append({e, *triples[0]})
    assert quartets[0] != quartets[1]
    print("the uncoloured witness forces two boundary points shared by the same pair of outer points")


def check():
    matches = classical_component()
    check_uncoloured_witness(matches)
    graph = signed_edges(matches.tolist())
    words = trace_words(graph)
    blocks = boundary_spaces(graph, words)
    union = sum(Fraction(1, 2**len(space)) for space in blocks)
    bound = 5 * union / 4
    assert bound < Fraction(1, 2**26)
    print("admissible fraction at most", bound, "among 2^207 labelled switching classes")

    identity = tuple(range(5))
    rot = (1, 2, 4, 0, 3)
    four = (0, 2, 3, 4, 1)
    perms = {0: identity}
    perm = rot
    while perm != identity:
        perms[perm[0]] = perm
        perm = tuple(rot[k] for k in perm)
    assert len(perms) == 5

    @lru_cache(None)
    def move(target, color):
        return action(graph, target, perms[color])

    def intersect(space, target, color):
        basis = {r.bit_length(): r for r in space}
        images = {k: remainder(v, basis) for k, v in move(target, color).items()}
        convert = lru_cache(None)(lambda row: substitute(row, images))
        output = set()
        for block in blocks:
            extra = {}
            if impose(extra, (convert(r) for r in block)):
                output.add(canonical(basis | extra))
        return output

    def either(pool, vertex):
        return {s for space in pool for c in (0, 1) for s in intersect(space, vertex, c)}

    regular = fixed_by(action(graph, v, identity) for v in words if words[v] == 0)
    fivefold = fixed_by([action(graph, 0, rot)])
    fourfold = fixed_by([action(graph, 0, four)])
    assert [207 - len(s) for s in (regular, fivefold, fourfold)] == [20, 43, 56]
    # At most one incident direction can use a quartet with repeated projection.
    regular_pool = either([regular], 0)
    five_pool = intersect(fivefold, 0, 0)
    four_pool = intersect(fourfold, 0, 1)
    assert [len(p) for p in (regular_pool, five_pool, four_pool)] == [8, 4, 7]
    assert not either(regular_pool, 1) and not either(five_pool, 1)
    four_pool = either(four_pool, 1)
    assert len(four_pool) == 5 and not either(four_pool, 2)
    print("all classes excluded in the deck-invariant, fivefold and fourfold families")


if __name__ == "__main__":
    check()
