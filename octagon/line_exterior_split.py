"""Check uniqueness of the leaf split for the fixed Ree–Tits folded matrix."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from pysat.solvers import Cadical195, Glucose4

from line_exterior_rank import ROOT, octagon


def classical_support():
    distances, lines = octagon(np.load(ROOT / "data/generators.npy"))
    depth = distances[lines[0]].min(axis=0)
    heights = np.sort(depth[lines], axis=1)
    exterior = lines[(heights == 3).all(axis=1)]
    inward = lines[(heights == [2, 3, 3]).all(axis=1)]
    owner, side = {}, {}
    for column, line in enumerate(inward):
        for bit, point in enumerate(line[depth[line] == 3]):
            owner[point], side[point] = column, bit
    rows = [tuple(owner[p] for p in line) for line in exterior]
    supports = [dict() for _ in inward]
    for row, line in enumerate(exterior):
        for p in line:
            supports[owner[p]][row] = side[p]
    return rows, supports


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


def split_formula():
    rows, supports = classical_support()
    mates = [set() for _ in supports]
    for cycle in cycles(rows, supports, 8):
        for g, a, b in cycle:
            mates[g].add(tuple(sorted((a, b))))

    clauses, known = [], {}
    change = {}
    for g, pairs in enumerate(mates):
        assert len(pairs) == 4 and {r for pair in pairs for r in pair} == supports[g].keys()
        labels = {}
        orient = supports[g][min(supports[g])]
        for a, b in sorted(pairs):
            var = len(known) + 1
            labels[a], labels[b] = var, -var
            known[var] = supports[g][a] ^ orient
            assert supports[g][b] != supports[g][a]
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
    for cycle in cycles(rows, supports, 10):
        count += 1
        turns = [change[g, min(a, b), max(a, b)] for g, a, b in cycle]
        for triple in combinations(turns, 3):
            if None not in triple:
                triples.add(tuple(sorted(triple)))
    assert count == 49152 and len(triples) == 380928
    clauses.extend(sorted(triples))
    assert all(any(known[abs(x)] == (x > 0) for x in clause) for clause in clauses)
    clauses.append([-x if value else x for x, value in known.items()])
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
