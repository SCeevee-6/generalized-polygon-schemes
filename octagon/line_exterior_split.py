"""Check uniqueness of the leaf split for the fixed Ree–Tits folded matrix."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from pysat.solvers import Cadical195, Glucose4

from line_exterior_rank import ROOT, octagon


def folded_layers(distances, lines, root):
    depth = distances[lines[root]].min(axis=0)
    heights = np.sort(depth[lines], axis=1)
    outer = np.flatnonzero((heights == 3).all(axis=1))
    inward = np.flatnonzero((heights == [2, 3, 3]).all(axis=1))
    children = lines[inward]
    siblings = children[depth[children] == 3].reshape(-1, 2)
    return outer, inward, siblings


def support_tables(exterior, siblings):
    owner = {p: column for column, pair in enumerate(siblings) for p in pair}
    side = {p: bit for pair in siblings for bit, p in enumerate(pair)}
    rows = [tuple(owner[p] for p in line) for line in exterior]
    supports = [dict() for _ in siblings]
    for row, line in enumerate(exterior):
        for p in line:
            supports[owner[p]][row] = side[p]
    return rows, supports


def classical_support():
    distances, lines = octagon(np.load(ROOT / "data/generators.npy"))
    outer, _, siblings = folded_layers(distances, lines, 0)
    return support_tables(lines[outer], siblings)


def cycles(rows, supports, length):
    # Start at the least row. Pair the two paths to its opposite vertex.
    for a, columns in enumerate(rows):
        paths = defaultdict(list)
        for g in columns:
            for b in supports[g]:
                if b <= a:
                    continue
                for h in rows[b]:
                    if h == g:
                        continue
                    for c in supports[h]:
                        if c <= a or c == b:
                            continue
                        if length == 8:
                            paths[c].append((g, b, h, c))
                        else:
                            for k in rows[c]:
                                if k != g and k != h:
                                    paths[k].append((g, b, h, c))
        for opposite, entries in paths.items():
            for (g, b, h, c), (j, f, i, d) in combinations(entries, 2):
                if len({g, h, i, j}) != 4 or b == f:
                    continue
                turns = [(g, a, b), (h, b, c), (i, d, f), (j, f, a)]
                if length == 10:
                    if len({b, c, d, f}) != 4:
                        continue
                    turns.append((opposite, c, d))
                yield turns


def cycle_formula(supports, eights, tens, omitted=()):
    """Block the known split on the surviving columns using their cycles."""
    omitted = set(omitted)
    mates = [set() for _ in supports]
    for cycle in eights:
        for g, a, b in cycle:
            mates[g].add(tuple(sorted((a, b))))

    clauses, known = [], {}
    change = {}
    for g, pairs in enumerate(mates):
        if g in omitted:
            continue
        labels = {}
        orient = supports[g][min(supports[g])]
        for a, b in sorted(pairs):
            assert a not in labels and b not in labels
            var = len(known) + 1
            labels[a], labels[b] = var, -var
            known[var] = supports[g][a] ^ orient
            assert supports[g][b] != supports[g][a]
        if len(labels) < 8:
            # An erasure can destroy both eight-cycles witnessing a pair.
            # Leave each unmatched bit free and explicitly require four of each.
            assert omitted
            for a in sorted(supports[g].keys() - labels.keys()):
                var = len(known) + 1
                labels[a] = var
                known[var] = supports[g][a] ^ orient
            for five in combinations(labels.values(), 5):
                clauses.extend([list(five), [-v for v in five]])
        clauses.append([-labels[min(labels)]])
        # A switch is already forced on each mate pair. The other turns
        # are XORs of the same four bits, up to sign.
        differences = {}
        for a, b in combinations(sorted(labels), 2):
            x, y = labels[a], labels[b]
            u, v = sorted((abs(x), abs(y)))
            if u == v:
                change[g, a, b] = None
                continue
            if (u, v) not in differences:
                z = len(known) + 1
                known[z] = known[u] ^ known[v]
                clauses.extend([[-u, -v, -z], [u, v, -z], [u, -v, z], [-u, v, z]])
                differences[u, v] = z
            z = differences[u, v]
            change[g, a, b] = z if (x > 0) == (y > 0) else -z

    triples = set()
    count = 0
    for cycle in tens:
        count += 1
        turns = [change[g, min(a, b), max(a, b)] for g, a, b in cycle]
        for triple in combinations(turns, 3):
            if None not in triple:
                triples.add(tuple(sorted(triple)))
    clauses.extend(sorted(triples))
    assert all(any(known[abs(x)] == (x > 0) for x in clause) for clause in clauses)
    clauses.append([-x if value else x for x, value in known.items()])
    return clauses, count, len(triples)


def split_formula():
    rows, supports = classical_support()
    clauses, count, distinct = cycle_formula(
        supports, cycles(rows, supports, 8), cycles(rows, supports, 10))
    assert (count, distinct) == (49152, 380928)
    return clauses


def replay(clauses, proof):
    # Retaining deleted clauses is sound for reverse unit propagation (RUP).
    # Each accepted addition already follows from the original formula.
    last = None
    with Glucose4(bootstrap_with=clauses) as checker:
        for step in proof:
            if step.startswith("d "):
                continue
            literals = list(map(int, step.split()))
            assert literals.pop() == 0
            consistent, _ = checker.propagate(assumptions=[-x for x in literals])
            assert not consistent, "certificate contains a non-RUP addition"
            checker.add_clause(literals)
            last = literals
    assert last == [], "certificate has no final contradiction"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cnf", type=Path, help="write the blocked instance as DIMACS")
    parser.add_argument("--proof", type=Path, help="write the solver's DRAT certificate")
    args = parser.parse_args()
    clauses = split_formula()
    if args.cnf:
        with args.cnf.open("w") as out:
            print("p cnf", len(clauses[-1]), len(clauses), file=out)
            for clause in clauses:
                print(*clause, 0, file=out)
    with Cadical195(bootstrap_with=clauses, with_proof=True) as solver:
        assert solver.solve() is False
        proof = solver.get_proof()
    replay(clauses, proof)
    if args.proof:
        args.proof.write_text("\n".join(proof) + "\n")
    print("49152 ten-cycles, 380928 distinct ternary constraints; second split UNSAT (RUP replay passed)")


if __name__ == "__main__":
    main()
