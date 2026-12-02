"""Verify the integral census with the repository at commit 3f38431.

Run python verify.py /path/to/generalized-polygon-schemes with Python, NumPy and SciPy.
"""
import csv
import json
import re
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

import numpy as np

repository = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(repository / "thin"), str(repository / "triple")]
from theta_profiles import COS, GROUP, LINES, MIDDLE, seed_distances
from theta_line_margins import quotient
from theta_incidence_stars import reduced
from theta_star_margins import star_system
from triple_zero_proofs import feasible
from failed_neighbor_profiles import neighboring_seeds
from grid_path_closure import LineConstraints, extend_paths
from opposite_link_surfaces import failed_metrics

def counts(codes, weights, length):
    result = np.zeros(length, dtype=np.int64)
    np.add.at(result, codes, weights)
    return result

def chart(pair, a, c, d):
    for action in GROUP:
        order = pair[list(action)]
        if all(set(order[list(LINES[j])]) == target for j, target in ((0, a), (3, c), (6, d))):
            return order
    raise ValueError("Invalid ordered opposite-pair chart")

def edge_classes(left, right, metric, profiles):
    ends = [[set(seed[list(line)]) for line in LINES[:2]] for seed in (left, right)]
    orders = [np.r_[chart(left, a, c, d), chart(right, c, a, b)]
              for a,b in (ends[0],ends[0][::-1]) for c,d in (ends[1],ends[1][::-1])]
    metrics = [metric[np.ix_(order, order)].tobytes() for order in orders]
    best = min(metrics)
    candidates = [profiles[:, order] for order, m in zip(orders, metrics) if m == best]
    return [(best, min(row.tobytes() for row in rows)) for rows in zip(*candidates)]

def verify():
    data = json.loads(Path(__file__).with_name("witness.json").read_text())
    metric = np.array(data["point_metric"], dtype=np.int64)
    named = np.array(data["named_lines"], dtype=int)
    seeds = np.array(data["seeds"], dtype=int)
    den = int(data["denominator"])
    assert den == 2995200
    profiles = np.array([[int(x) for x in word] for word in data["point_mass"]], dtype=np.int64)
    weights = np.array([int(x) for x in data["point_mass"].values()], dtype=np.int64)
    assert all(type(w) is int and 0<w<=1755*den for w in data["point_mass"].values())
    assert all(type(w) is int and 0<w<=2925*den for w in data["star_system_mass"].values())
    assert (weights > 0).all() and sum(weights) == 1755 * den
    assert metric.shape == (36,36) and named.shape == (20,3)
    seed = seed_distances()
    _, line_slots, _ = extend_paths((1 << seed).astype(np.uint8), LINES, list(combinations(MIDDLE,2)))
    for candidate in failed_metrics(LineConstraints()):
        charts, lines = neighboring_seeds(candidate, line_slots, seed)
        ids = list(dict.fromkeys(x for chart_slots in charts for x in chart_slots))
        named_candidate = sorted({tuple(sorted(ids.index(x) for x in line)) for line in lines})
        if (np.array_equal(candidate[np.ix_(ids,ids)],metric)
            and np.array_equal([[ids.index(x) for x in s] for s in charts],seeds)
            and np.array_equal(named_candidate,named)):
            break
    else:
        raise ValueError("The chart does not occur in the failed-metric enumeration")
    for s in seeds:
        assert np.array_equal(metric[np.ix_(s,s)],seed)
        assert not np.any(np.all(profiles[:,s[[4,6,11,13,18,20]]] == 3,axis=1))

    mixed = 1 + 2*metric[:, named].min(axis=2)
    dual = 1 + mixed[named].min(axis=1)
    np.fill_diagonal(dual,0)
    full = np.block([[2*metric,mixed],[mixed.T,dual]])
    obs = np.column_stack((2*profiles,1+2*profiles[:,named].min(axis=2)))
    radial = [quotient(0),quotient(1)]
    for i,j in combinations_with_replacement(range(len(full)),2):
        hist = counts(9*obs[:,i]+obs[:,j],weights,81).reshape(9,9)
        for h,k in product(range(9),repeat=2):
            rhs = (radial[int(i>=36)][k,full[i,j],h] if (h%2==int(i>=36) and k%2==int(j>=36)) else 0)
            assert hist[h,k] == den*int(rhs)
    cos = COS[profiles].astype(np.int64)
    for i,j in combinations_with_replacement(range(36),2):
        assert not np.any((weights*cos[:,i]*cos[:,j]) @ cos)

    vectors = {}
    with (repository/"triple/out_orbits/triple_orbit_vectors.csv").open() as f:
        for row in csv.DictReader(f):
            typ = tuple(map(int,re.findall(r"\d",row["type"])))
            if typ[0] == 1 or typ == (2,2,2):
                v = np.zeros(125,dtype=int)
                for match in re.finditer(r"\[(\d)(\d)(\d)\]=(\d+)",row["vector"]):
                    a,b,c,value = map(int,match.groups())
                    v[25*a+5*b+c] = value
                assert sum(v)==1755
                assert np.array_equal(vectors.setdefault(typ,v),v)
    zeros = {}
    for triple in combinations(range(36),3):
        typ,(i,j,k) = min(((metric[i,j],metric[i,k],metric[j,k]),(i,j,k)) for i,j,k in permutations(triple))
        code=25*profiles[:,i]+5*profiles[:,j]+profiles[:,k]
        hist=counts(code,weights,125)
        if typ not in zeros:
            zeros[typ]=[25*a+5*b+c for a,b,c in product(range(1,4),repeat=3) if not feasible(*typ,a,b,c)]
        assert not np.any(hist[zeros[typ]])
        if typ in vectors:
            assert np.array_equal(hist,den*vectors[typ].astype(np.int64))
        if typ in [(2,3,4),(2,4,4)]:
            assert hist[83] == 4*den
        if typ == (2,4,4):
            assert hist[43] == 4*den

    forward, reverse = Counter(),Counter()
    for other in seeds[1:]:
        for left,right,table in [(seeds[0],other,forward),(other,seeds[0],reverse)]:
            for key,w in zip(edge_classes(left,right,metric,profiles),weights):
                table[key]+=w
    assert forward==reverse

    system, targets = star_system()
    star_weights=np.zeros(system.shape[1],dtype=np.int64)
    for index,value in data["star_system_mass"].items():
        assert 0<=int(index)<len(star_weights) and int(value)>0
        star_weights[int(index)]=int(value)
    system=system.tocsr()
    for i,target in enumerate(targets):
        a,b=system.indptr[i:i+2]
        assert sum(int(c)*star_weights[j] for j,c in zip(system.indices[a:b],system.data[a:b]))==den*int(target)
    _, point_table, _, labels, _, _, _ = reduced()
    lookup={tuple(p):int(l) for p,l in zip(point_table,labels)}
    pclasses=[lookup[tuple(p)] for p in profiles[:,seeds[0]]]
    hist=counts(pclasses,weights,int(max(labels))+1)
    assert np.array_equal(hist,np.bincount(labels).astype(np.int64)*star_weights[:len(hist)])
    # An average over 2,995,200 roots must have integer global totals
    # for each orbit under coordinate relabelling. Test this on the coarse seed.
    bad=sum(int(w*2995200%den!=0) for w in hist)
    assert bad == 0
    assert sum(map(int, weights)) == 5256576000
    print(f"Verified {len(profiles)} positive point profiles and {len(data['star_system_mass'])} positive star-system variables.")
    print(f"Verified reversed edge counts, pair margins, cubic identities, triple counts and {len(targets)} star-system rows exactly.")
    print(f"Coarse profile orbits with fractional global counts for this witness: {bad}")
if __name__=="__main__":
    verify()
