"""Check all flag ranks and the common-space case on the transitive model."""
from collections import Counter
import sys

import numpy as np
from model_check import build,rank2

def main(path):
    dist, lines=build(path)
    P=dist==4
    balls=Counter(rank2(P[row<=2]) for row in dist)
    ranks=Counter(rank2(P[dist[u].min(axis=0)<=1]) for u in lines)
    assert balls=={14:1755} and ranks=={8:2925}
    print('Ball and line ranks over all points and lines',balls,ranks)
    G=np.array([16,-8,4,-2,1],dtype=np.int32)[dist]
    n=0
    for u in lines[(lines==0).any(axis=1)]:
        lists=[]
        for x in u:
            F=[]
            for D in lines[(lines==x).any(axis=1)]:
                if np.array_equal(D,u):
                    continue
                for a in D[D!=x]:
                    F.extend(l[l!=a] for l in lines[(lines==a).any(axis=1)] if x not in l)
            lists.append(np.array(F))
        for i in range(3):
            X,Y,Z=[lists[(j+i)%3] for j in range(3)]
            def cross(A,B):
                c=G[A[:,0]]-G[A[:,1]]
                d=c[:,B[:,0]]-c[:,B[:,1]]
                assert np.all(abs(d)==6)
                return d//6
            xy,xz,yz=cross(X,Y),cross(X,Z),cross(Y,Z)
            assert np.array_equal(xy.T@xz,8*yz)
            cols=np.column_stack((xy,xz))
            unique,cnt=np.unique(cols*cols[:,:1],axis=0,return_counts=True)
            assert len(unique)==16 and np.all(cnt==2)
            for half in cols.reshape(8,4,64):
                assert len(np.unique(half*half[:,:1],axis=0))==2
            n+=1
    print('Common 16-space identity and internal repeats on',n,'flags over the 5 lines at zero')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main(sys.argv[1])
