"""All two-cube, two-plane supports in dimension four, up to basis.
Python standard library. Integers encode binary vectors in four coordinates.
"""
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
V=range(16)
def span(vectors):
    S={0}
    for v in vectors:
        S |= {x^v for x in S}
    return S
planes=sorted(set(tuple(sorted(span([i,j]))) for i,j in combinations(range(1,16),2)))
def candidates(H):
    g=[sum(u in B for B in H)%2 for u in V]
    # A repeat at the first side was translated to zero.
    # Try all locations of a repeat on the second side.
    for z in V:
        if not g[z]:continue
        S={u for u in V if g[u^z]!=g[u]}
        # Each occupied H-coset needs both signs. Iteratively delete
        # values which cannot be in a coset of this kind.
        while True:
            T={u for u in S if all(any(u^v in S and g[u^v]!=g[u]
                                        for v in B) for B in H)}
            if T==S:break
            S=T
        if 0 not in S or z not in S or len(span(S))<16:continue
        if min(sum(g[u]==b for u in S) for b in (0,1))<4:continue
        # Test every surviving subset, including the whole set.
        rest=sorted(S-{0,z})
        for n in range(6,len(rest)+1):
            for combo in combinations(rest,n):
                M={0,z,*combo}
                if len(span(M))<16:continue
                Y={u for u in M if not g[u]}
                Z=M-Y
                if min(len(Y),len(Z))<4:continue
                if not all(any(u^v in M and g[u^v]!=g[u] for v in B)
                           for B in H for u in M):continue
                yield tuple(sorted(Y)),tuple(sorted(Z))
def main():
    assert len(planes)==35
    count=Counter()
    out=[]
    for n in (9,12):
        for A,B in combinations_with_replacement(planes,2):
            H=((0,9),(0,n),A,B)
            for Y,Z in set(candidates(H)):
                count[n]+=1
                out.append((H,Y,Z))
    assert count=={12:24}
    base=((0,3,8,11),(0,6,11,13),(0,1,4,5,10,15),(3,6,8,9,12,13))
    orbit=set()
    for a,b in product(V,repeat=2):
        basis=(9,12,a,b)
        if len(span(basis))!=16:continue
        # The domain basis is 9,12,1,2, with 9 and 12 fixed.
        image={0:0}
        for s,t in zip((9,12,1,2),basis):
            image.update({u^s:v^t for u,v in image.items()})
        A,B,Y,Z=[tuple(sorted(image[u] for u in U)) for U in base]
        orbit.add((((0,9),(0,12),*sorted((A,B))),Y,Z))
    assert set(out)==orbit
    A,B,Y,Z=base
    H=((0,9),(0,12),A,B)
    M=Y+Z
    g=[sum(u in L for L in H)%2 for u in V]
    possible=[u for u in M if all(g[u^v]==g[u]^g[v] for v in M)]
    assert set(possible)=={0,5,9,12}
    # Two opposite translations determine the absolute multiplicities
    # on 3 blocks of 4 values. Test all sizes in 1,...,8.
    sizes=[]
    for a,b,c in product(range(1,9),repeat=3):
        f=[0]*16
        for i,t in zip((0,1,10),(a,b,c)):
            for j in (0,5,9,12):
                f[i^j]=(-1)**g[i^j]*t
        if sum(f[u] for u in Y)!=32:continue
        if all(sum(f[u^v] for v in L)==0 for L in H for u in V):
            sizes.append((a,b,c))
    assert sizes==[(8,i,8-i) for i in range(1,8)]
    assert [s for s in sizes if max(s[1:])<=4]==[(8,4,4)]
    print("1260 systems. Supports with equal normals: 0. Distinct normals: 24.")
    print("All 24 form one orbit. Possible repeat values:",sorted(possible))
    print("Magnitudes on the three cosets:",sizes)
if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions must be enabled.")
    main()
