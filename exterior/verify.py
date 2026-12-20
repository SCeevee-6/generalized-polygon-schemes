"""Use Python >= 3.10 with assertions. Pass --model for the NumPy/SciPy checks."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from collections import Counter
import sys

assert __debug__


def constants():
    shells = [1, 10, 80, 640, 1024]
    inner = [16, -8, 4, -2, 1]
    overlaps = [6, 2, 1, F(1, 2), F(3, 8)]
    alpha = F(1755,78)*sum(n*t*t for n,t in zip(shells,overlaps))
    quad = F(1755,78)*sum(n*t**4 for n,t in zip(shells,inner))
    sigma = (4320**2*F(80,3)+2*4320*16*5760+16**2*quad)/576**2
    assert (alpha,quad,sigma)==(10350,3110400,6300)
    assert 77-2*F(675,9)+F(3,162)*(alpha-sigma)==2
    assert 2*81*576**2==3*17915904
    assert 2*17915904==3*3456**2
    chars = [[1,10,80,640,1024],[1,5,10,0,-16],[1,1,-10,-8,16],
             [1,-3,2,16,-16],[1,-5,20,-80,64]]
    e=[F(10,27),F(1,27),-F(5,108),-F(1,216),F(5,864)]
    for i,row in enumerate(chars):
        assert sum(x*y for x,y in zip(row,e))==int(i==2)
        q=sum(v*v*s for v,s in zip(inner,row))
        j=q*F((row[1]-1)**2,576)
        z=F(17*78,12)*int(i==0)-F(1,6)-j/6+F(q,216)
        assert z==[2,-F(1,6),F(1,2),-F(1,6),-F(1,6)][i]
    for i,(a,b,g) in enumerate(zip(e,[11,-1,1,0,0],inner)):
        assert a/144 == F(25,12*360**2)-F(b,2304)+F(int(i==0),144)+F(g,41472)
    assert F(28,3)>F(256,36)
    assert (F(1,36)+F(2,9)*F(25,156))/6==F(89,8424)
    print('All contraction, projection and subspace constants verified.')


def independent(A, p=101):
    H=A.copy()%p
    cols=[]
    for j in range(H.shape[1]):
        i=len(cols)
        r=np.flatnonzero(H[i:,j])
        if len(r)==0:
            continue
        H[[i,i+r[0]]]=H[[i+r[0],i]]
        H[i:]=(H[i:]-(H[i:,j,None]*pow(int(H[i,j]),-1,p)%p)*H[i])%p
        cols.append(j)
        if len(cols)==78:
            break
    assert len(cols)==78
    return np.array(cols)


def kernel_vector(A):
    """Exact nullspace when it has dimension one."""
    U=[[F(int(a)) for a in row] for row in A]
    piv=[]
    for j in range(len(U[0])):
        k=len(piv)
        r=next((r for r in range(k,len(U)) if U[r][j]),None)
        if r is None:
            continue
        U[k],U[r]=U[r],U[k]
        U[k]=[v/U[k][j] for v in U[k]]
        for i in range(len(U)):
            if i!=k and U[i][j]:
                U[i]=[a-U[i][j]*b for a,b in zip(U[i],U[k])]
        piv.append(j)
    j,=set(range(len(U[0])))-set(piv)
    sol=[0]*len(U[0])
    sol[j]=1
    for i,k in enumerate(piv):
        assert abs(U[i][j])==1
        sol[k]=-int(U[i][j])
    return np.array(sol,dtype=np.int64)


def model():
    data=Path(__file__).with_name('generators.npy')
    d,lines=check.build(data)
    gens=np.load(data,allow_pickle=False)
    G=np.array([16,-8,4,-2,1],dtype=np.int64)[d]
    base=independent(G)
    W=G[:,base]
    def residual(i,M):
        # Return 24 times R_i applied to columns in point-evaluation coordinates.
        a=d[i]<=1
        b=d[i]==2
        return 24*M+G[:,a]@M[a]-G[:,b]@M[b]
    def r(i,M):
        N=residual(i,M)
        assert (N%24==0).all()
        return N//24
    arms=np.array([line[line!=0] for line in lines if 0 in line])
    A=r(0,8*W)
    # Test the trace-word compression on all eighty distance-two parents.
    counts=Counter()
    for c in np.flatnonzero(d[0]==2):
        j,=np.flatnonzero((d[c,arms]==1).any(1))
        t=np.delete(arms,j,axis=0)
        V=G[:,t[:,0]]-G[:,t[:,1]]
        O=(d[0]==4)&(d[c]==2)
        assert O.sum()==64
        Z=V[O]//3
        assert (np.abs(Z)==1).all()
        signs,mult=np.unique(Z*Z[:,[0]],axis=0,return_counts=True)
        counts[tuple(map(int,sorted(mult)))]+=1
        B=residual(c,V)
        assert np.array_equal(B[t[:,0]]-B[t[:,1]],24*48*np.eye(4,dtype=int)-9*(Z.T@Z))
    assert counts=={(32,32):80}
    print('Root trace-class multiplicities, omitting zero classes:',dict(counts))
    # Split the 32-space by the five choices of a neighbor.
    parts=[A]
    for i,j in arms:
        E=r(i,A)
        assert np.array_equal(r(0,E),E)
        assert np.array_equal(E+r(j,A),A)
        for k in arms[:,0]:
            assert np.array_equal(r(k,E),r(i,r(k,A)))
        children=[]
        for H in parts:
            q=r(i,H)
            children.extend(t for t in [q,H-q] if np.any(t))
        parts=children
    assert len(parts)==16 and np.array_equal(sum(parts),A)
    pairs=[]
    for H in parts:
        # H consists of 8 times the evaluations of projected basis columns.
        assert abs(H).max()<=128
        assert np.array_equal(H.T@H,2880*H[base])
        sq=np.diag(H[base])
        a=np.flatnonzero(sq==3)[0]
        b=np.flatnonzero((sq==3)&(H[base[a]]==0))[0]
        U=2*H[:,[a,b]]
        assert np.array_equal(U@U[base].T,12*H)
        pairs.append(U)
    Z=np.column_stack(pairs)
    assert np.array_equal(Z.T@Z,34560*np.eye(32,dtype=int))
    assert abs(Z).max()<=12
    i,j=np.where(np.triu((d==1)|(d==2)))
    constraints=Z[i,::2]*Z[j,1::2]-Z[i,1::2]*Z[j,::2]
    weights=kernel_vector(constraints.T@constraints)
    assert not np.any(constraints@weights)
    print('16 planes of dimension 2. Rank of the skew constraints on them: 15.')
    M=(Z[:,::2]*weights)@Z[:,1::2].T
    M=M-M.T
    assert not np.any(M[d[0]<=2])
    assert np.any(M)
    keys,counts=np.unique(M,return_counts=True)
    print('Root contraction value counts:',dict(zip(keys.tolist(),counts.tolist())))
    for a,b,c in [(3,3,3),(3,3,4),(3,4,4),(4,4,4)]:
        mask=(d[0,:,None]==a)&(d[0,None,:]==b)&(d==c)
        print('Triangle distances and absolute contraction values:', (a,b,c), Counter(map(int,abs(M[mask]))))
    # A word sending 0 to each x, stored as its inverse permutation.
    inv=np.argsort(gens,axis=1)
    perm=np.empty_like(d,dtype=np.int64)
    perm[0]=np.arange(len(d))
    orbit=[0]
    used={0}
    steps=[]
    for x in orbit:
        for i,g in enumerate(gens):
            y=int(g[x])
            if y in used:
                continue
            used.add(y)
            orbit.append(y)
            steps.append((x,i,y))
            perm[y]=perm[x,inv[i]]
    assert len(orbit)==1755
    B=perm[:,base]
    mat=M[B[:,:,None],B[:,None,:]]
    for signs in product([1,-1],repeat=len(gens)):
        s=np.ones(len(d),dtype=np.int64)
        for x,i,y in steps:
            s[y]=s[x]*signs[i]
        L=mat*s[:,None,None]
        if not np.any(L[lines[:,0]]+L[lines[:,1]]+L[lines[:,2]]):
            break
    else:
        raise AssertionError('No consistent transport')
    assert not np.any(L[base]+L[base].transpose(1,0,2))
    assert not np.any(L+L.transpose(0,2,1))
    assert np.any(L[base])
    # Verify the distance-three equations directly on all ordered pairs.
    for ids in np.array_split(np.arange(len(d)),90):
        ii,j=np.where(d[ids]==3)
        i=ids[ii]
        u=s[i,None]*M[perm[i,j,None],B[i]]
        v=s[j,None]*M[perm[j,i,None],B[j]]
        assert np.array_equal(u,-v)
    print('Distance-three exchange holds on all 1,123,200 ordered pairs.')
    # Test the third point of the middle line for every path starting at 0.
    for y in np.flatnonzero(d[0]==3):
        a,=np.flatnonzero((d[0]==1)&(d[y]==2))
        t,=np.flatnonzero((d[0]==2)&(d[y]==1))
        b,=np.flatnonzero((d[a]==1)&(d[t]==1))
        adj=d[b]==1
        assert np.any(M[y])
        assert np.array_equal(M[y,adj]@W[adj]-M[y,b]*W[b],24*M[y,base])
    print('Nonzero vector in the third neighborhood space on all 640 root paths.')
    independent(L[base].reshape(78,-1))
    print('Generator signs:',signs)
    print('All 2925 line sums vanish. Alternation holds on a basis. Contraction rank 78.')


if __name__=='__main__':
    constants()
    if '--model' in sys.argv:
        import numpy as np
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import shortest_path
        import check
        check.np,check.csr_matrix,check.shortest_path=np,csr_matrix,shortest_path
        model()
