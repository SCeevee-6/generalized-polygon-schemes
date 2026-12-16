"""Exact certificate for the incidence/spectrum bound. Python 3, standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from collections import Counter

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

def dot(a, b):
    return sum(x*y for x,y in zip(a,b))

def solve(rows, rhs):
    M = [list(map(F,row)) + [F(b)] for row,b in zip(rows, rhs)]
    for i in range(len(M)):
        k = next((k for k in range(i,len(M)) if M[k][i]), None)
        if k is None:
            return None
        M[i], M[k] = M[k], M[i]
        M[i] = [x/M[i][i] for x in M[i]]
        for j in range(len(M)):
            if j != i and M[j][i]:
                M[j] = [a-M[j][i]*b for a,b in zip(M[j], M[i])]
    return tuple(r[-1] for r in M)

# Six types in the proof, in order. d is the point degree, b the line degree.
b = (2,3,3,4,4,5)
d = tuple(2*j for j in b)
units = tuple(tuple(int(j==i) for j in range(6)) for i in range(6))
L = (4,4,2,2,0,-5)
r1 = (5,3,5,4,5,F(11,3))
r2 = (9,7,7,6,5,0)
cuts = (L,)
costs = (r1,r2)
def factor(p):
    h = [a/(5+k) for a,k in zip(p,b)]
    return dot(p,d)-5+dot(h,[v*v for v in d])-dot(h,d)**2/sum(h)

def vertices():
    # The 6 nonnegativity hyperplanes, one feasibility hyperplane
    # and two cost hyperplanes. Choose 6 at a time,
    # adjoining the normalization. A free upward ray creates no minimum.
    hypers = [u+(0,) for u in units+cuts] + [r+(-1,) for r in costs]
    count = 0
    for rows in combinations(hypers,6):
        count += 1
        if all(row[-1]==0 for row in rows):
            continue
        # Eliminate coordinates set to zero before rational Gaussian elimination.
        active = [j for j in range(6) if units[j]+(0,) not in rows]
        reduced = [tuple(row[k] for k in active)+(row[-1],) for row in rows
                   if row not in hypers[:6]]
        sol = solve([(1,)*len(active)+(0,)] + reduced, [1]+[0]*len(active))
        if sol is None or min(sol[:-1]) < 0:continue
        v = [F(0)]*6
        for k,x in zip(active,sol): v[k] = x
        p,w = tuple(v),sol[-1]
        if any(dot(p,row)>0 for row in cuts):continue
        if w!=max(dot(p,row) for row in costs):continue
        yield p,w
    assert count==comb(9,6)==84

def local():
    # Four switches in the F2^3/<111> test. Label the three singleton
    # classes 1,2,3. A presentation has to avoid zero after all switches.
    for C,D,t in product(range(1,4),range(1,4),range(4)):
        if 0 not in {t,t^C,t^D,t^C^D}:
            assert C==D and t not in (0,C)
    # At most one matching may have any constant label at a good group.
    # The label with value +1 must be paired with a label with value -1.
    parts = ((0,1,2,3),(0,2,1,3),(0,3,1,2))
    slots = []
    for a,b,c,d0 in parts:
        slots.append([set(),{a,b},{c,d0},{a,b,c,d0}])
    for sets in product(*slots):
        if sum(map(len,sets))==len(set.union(*sets)):
            assert sum(map(bool,sets))<=1
    # Transfer arithmetic. Only one rank-ten line at any contributing donor.
    for k in range(5):
        w = 5-k-(F(1,3) if k==1 else 0)+(F(2*k,3) if k>=2 else 0)
        assert w>=F(11,3)
    print("Switches, matching positions and transfer inequalities passed.")

def main():
    local()
    vs = set(vertices())
    print("Active sets: 84. Distinct feasible vertices:",len(vs))
    assert all(w>0 and factor(p)>0 for p,w in vs)
    lower,p0,w0 = min((117*factor(p)*w,p,w) for p,w in vs)
    size = min(351*factor(p) for p,w in vs)
    print("Minimum n bound:",size)
    print("Minimum m bound:",lower)
    print("Minimizing p:",*[str(v) for v in p0]," w:",w0)
    ceil = lambda t: -(-t.numerator//t.denominator)
    print("Integer conclusions: n >=",ceil(size)," m >=",ceil(lower))
    assert ceil(lower)>=1384

if __name__=="__main__":
    main()
