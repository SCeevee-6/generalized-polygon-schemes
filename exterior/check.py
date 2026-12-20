"""Exact finite checks. Run with Python 3.10+ and assertions enabled.
The classical model check also uses numpy, scipy and generators.npy.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter
from pathlib import Path
from math import prod

assert __debug__
def dims():
    # Cartan matrices use rows indexed by simple coroots.
    for typ in "BCE":
        C=[[2*int(i==j) for j in range(6)] for i in range(6)]
        edges=[(0,1),(1,2),(2,3),(3,4),(2,5) if typ=='E' else (4,5)]
        for i,j in edges:
            C[i][j]=C[j][i]=-1
        if typ=='B': C[5][4]=-2
        if typ=='C': C[4][5]=-2
        def enum(M):
            todo=[tuple(int(i==j) for j in range(6)) for i in range(6)]
            S=set(todo)
            for r in todo:
                for i in range(6):
                    s=list(r)
                    s[i]-=sum(a*b for a,b in zip(M[i],r))
                    if tuple(s) not in S:
                        S.add(tuple(s))
                        todo.append(tuple(s))
            assert len(S)==72
            return [r for r in S if min(r)>=0]
        dual=enum(list(zip(*C)))
        def dim(a):
            return prod(Q(sum((i+1)*j for i,j in zip(a,r)),sum(r)) for r in dual)
        # If a Dynkin coefficient is >=3, its dimension exceeds the cutoff.
        assert all(dim([3*int(i==j) for i in range(6)])>78 for j in range(6))
        small={a:int(dim(a)) for a in product(range(3),repeat=6) if dim(a)<=78}
        print(typ+'6 irreducibles through dimension 78:',small)
        assert list(small.values()).count(78)==1
        if typ!='E':continue
        # Express the defining element at a point in the closed chamber.
        # All simple roots evaluate to 0 or 1.
        roots=enum(C)
        def dot(a,b):return sum(i*j for i,j in zip(a,b))
        marks=[a for a in product(range(2),repeat=6) if Counter(dot(a,r) for r in roots)=={0:20,1:16}]
        assert len(marks)==2
        weights=[a for a in small if small[a]==27]
        assert len(weights)==2
        for a in marks:
            # Solve C h=a.
            mat=[[Q(x) for x in c+[y]] for c,y in zip(C,a)]
            for i in range(6):
                mat[i]=[z/mat[i][i] for z in mat[i]]
                for j in range(6):
                    if j!=i: mat[j]=[z-mat[j][i]*w for z,w in zip(mat[j],mat[i])]
            h=[row[-1] for row in mat]
            hist=[]
            for v in weights:
                todo=[v]
                for w in todo:
                    for i,k in enumerate(w):
                        t=tuple(b-k*m for b,m in zip(w,C[i]))
                        if t not in todo:todo.append(t)
                assert len(todo)==27
                hist.append(Counter(dot(h,u) for u in todo))
            D={Q(4,3):1,Q(1,3):16,Q(-2,3):10}
            assert D in hist and {-k:v for k,v in D.items()} in hist
            print('E6 marking',a,'gives both opposite spectra')

def constants():
    # Real second moment of the sum of the exterior-square projections.
    def second(xs):return sum(a*b for a,b in combinations(xs,2))
    assert second([Q(1,16)]*6)==Q(15,256)
    for count,expected in [(1,Q(4,64)),(2,Q(5,64)),(4,Q(11,128))]:
        assert second([Q(1,4)]+[Q(1,4*count)]*count)==expected
    assert 1755*(25+640*Q(5,64)+1024*Q(15,256))==9*26325
    assert Q(26325,9)==2925
    # Intersection numbers for the Jacobi and projection identities.
    # Row multiplication on shell values of functions of the distance from x.
    C=[[0,10,0,0,0],[1,1,8,0,0],[0,1,1,8,0],[0,0,1,1,8],[0,0,0,5,5]]
    def act(v):
        return [sum(i*j for i,j in zip(row,v)) for row in C]
    v=[256,64,16,4,1]
    a=act(v)
    assert [Q(i-j,24) for i,j in zip(a,v)]==[16,16,4,1,1]
    def residual(v,const):
        a=act(v)
        return [const+Q(11*i+2*j-k,24) for i,j,k in zip(v,a,act(a))]
    u=residual(v,16)
    assert u==[0,0,0,6,Q(15,2)]
    assert residual(u,32)==[32,16,12,13,Q(53,4)]
    assert 24*32+32+160==80*12
    # At distance three the block of signs has m row classes.
    even=[z for z in product([1,-1],repeat=4) if prod(z)==1]
    types=Counter()
    for rows in product(even,repeat=4):
        if any(prod(c)!=1 for c in zip(*rows)): continue
        mult=Counter(tuple(a*b[0] for a in b) for b in rows)
        m=len(mult)
        assert m in (1,2,4) and all(m*j==4 for j in mult.values())
        assert all(not sum(x*y for x,y in zip(i,j)) for i,j in combinations(mult,2))
        types[m]+=1
    assert sum(types.values())==512
    print('Even sign matrices by class count:',sorted(types.items()))
    # Ordered distant triples in section 8.
    areas=[]
    for i,j,k in [(16,16,16),(16,4,4),(4,1,1),(1,1,1)]:
        areas.append((i*j-Q(k-i-j,2)**2)/192)
    assert areas==[1,0,0,Q(1,256)]
    assert sum(a*b for a,b in zip(areas,[3,24,192,1536]))==9
    assert 15*236925-79*26325-19*17550==1140750
    # Coefficients on the v_x tensor-square span.
    T=[10,5,1,-3,-5]
    D=[1,351,650,675,78]
    assert sum(D)==1755
    assert sum(x*y for x,y in zip(D,T))==0
    q=[5760,720,144,144,0]
    for i,t in enumerate(T):
        t2=t*t-t-10
        t3=(t-1)*t2-8*t
        t4=1755*(i==0)-1-t-t2-t3
        J=Q((t-1)*(16+16*t+4*t2+t3+t4),24)
        R=Q(1+t-t2,24)+Q(1755,360)*(i==0)
        assert 256+64*t+16*t2+4*t3+t4==q[i]
        if q[i]:
            K=(Q(4320,576)*(Q(16*1755,360)*(i==0)+2)+Q(q[i],12)-J)/2
            assert R==16*Q(1755,360)*(i==0)-1-(J-K)/9
            assert R==[2,-Q(1,6),Q(1,2),-Q(1,6)][i]
    assert 2+650*Q(1,2)-2430*Q(1,6)==-78
    assert 4+650*Q(1,4)+2430*Q(1,36)==234
    for d,(g,r) in enumerate(zip([16,-8,4,-2,1],[0,0,0,6,Q(15,2)])):
        t=Q(g,12)
        assert ((t-Q(1,3))*(t+Q(2,3))+Q(r,24))/2==[1,0,0,0,Q(1,16)][d]
    print('Exterior moment, Jacobi, Casimir and overlap constants verified')

def rank2(rows):
    pivots = {}
    for a in np.packbits(rows, axis=1):
        v = int.from_bytes(a.tobytes(), 'little')
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def build(path):
    generators = np.load(path, allow_pickle=False)
    edges = [(0, 72)]
    visited = set(edges)
    for a, b in edges:
        for g in generators:
            pair = tuple(sorted((int(g[a]), int(g[b]))))
            if pair not in visited:
                edges.append(pair)
                visited.add(pair)
    assert len(edges) == 8775
    a, b = np.array(edges).T
    adj = csr_matrix((np.ones(len(a)), (a, b)), shape=(1755, 1755))
    d = shortest_path(adj+adj.T, unweighted=True).astype(np.int8)
    assert np.bincount(d[0]).tolist() == [1, 10, 80, 640, 1024]
    lines = []
    for a, b in edges:
        c, = np.flatnonzero((d[a] == 1) & (d[b] == 1))
        if b < c:
            lines.append((a, b, c))
    assert len(lines) == 2925
    orbit, seen = [0], {0}
    for v in orbit:
        for g in generators:
            w = int(g[v])
            if w not in seen:
                orbit.append(w)
                seen.add(w)
    assert len(seen) == 1755
    return d, np.array(lines)


def model():
    d,l=build(Path(__file__).with_name('generators.npy'))
    assert rank2(d==4)==26
    assert (d==1).sum(axis=1).min()==(d==1).sum(axis=1).max()==10
    G=np.array([16,-8,4,-2,1],dtype=np.int64)[d]
    # Independent test coordinates, certified over the rationals by reduction.
    H=G.copy()%101
    cols=[]
    for j in range(len(G)):
        i=len(cols)
        nz=np.flatnonzero(H[i:,j])
        if nz.size==0:continue
        r=i+nz[0]
        H[[i,r]]=H[[r,i]]
        H[i:]=(H[i:]-(H[i:,j,None]*pow(int(H[i,j]),-1,101)%101)*H[i])%101
        cols.append(j)
        if len(cols)==78:break
    assert len(cols)==78
    W=G[:,cols]
    C=csr_matrix((d==1).astype(np.int64))
    def p(x):
        u=W*G[:,x,None]
        return C@u-u
    for i in range(5):
        vertices=np.flatnonzero(d[0]==i)
        # Compute the Gram of projected vectors at point 0.
        near=G[d[0]==1]
        assert np.all((near[:,vertices]**2).sum(0)-G[0,vertices]**2==24*[16,16,4,1,1][i])
    X=p(0)
    for y in np.where((d[0]>0)&(d[0]<=2))[0]:
        Y=p(y)
        h=X.T@Y
        w=np.outer(W[0],W[y])
        assert np.array_equal(h-h.T,9*24**2*(w-w.T))
    print('Ree-Tits model: binary rank 26, T = 9 times the projector on its range, nullity 78')

if __name__=='__main__':
    import sys
    constants()
    dims()
    if '--model' in sys.argv:
        import numpy as np
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import shortest_path
        model()
