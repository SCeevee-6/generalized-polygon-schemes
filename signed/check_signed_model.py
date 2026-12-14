"""Direct all-line checks on O(2). Requires NumPy, SciPy and branch generators."""
from collections import Counter
import sys
import numpy as np
from model_check import build, rank2


def run(path):
    d,lines=build(path)
    dirs=[[] for _ in range(len(d))]
    for line in lines:
        for a in line:
            dirs[a].append(line[line!=a])
    dirs=np.array(dirs)
    assert dirs.shape==(1755,5,2)
    G=np.array([16,-8,4,-2,1],dtype=np.int16)[d]
    P=d==4
    rank_counts=Counter()
    hist=Counter()
    for u in lines:
        # Sign functions are computed from endpoint distances, independently
        # of the assignment of labels to the 2048 exterior lines below.
        near=d[u].min(axis=0)
        ext=lines[(near[lines]==3).all(axis=1)]
        assert len(ext)==2048
        arms=dirs[u]
        arms=arms[~np.isin(arms,u).any(axis=2)].reshape(3,4,2)
        sign=(G[arms[:,:,1]]-G[arms[:,:,0]])//3
        out=[]
        labels=[]
        tau=[]
        for i in range(3):
            leaves=ext[d[u[i],ext]==3]
            assert len(leaves)==2048 and len(np.unique(leaves))==512
            out.append(leaves)
            vals=d[arms[i,:,:,None],leaves].reshape(8,-1)
            assert np.all((vals==2).sum(axis=0)==1)
            first=vals.argmin(axis=0)
            labels.append(first//2)
            tau.append(1-2*(first%2))
        idx=16*labels[0]+4*labels[1]+labels[2]
        hist.update(np.bincount(idx,minlength=64).tolist())
        signed=np.zeros(64,dtype=np.int64)
        np.add.at(signed,idx,tau[0]*tau[1]*tau[2])
        assert not signed.any()
        # Sign identities for each of the three choices of reference.
        for i,x in enumerate(u):
            j,k=(i+1)%3,(i+2)%3
            obs=out[i]
            a,b,c=labels[i],labels[j],labels[k]
            assert np.array_equal(sign[i,a,obs],-2*tau[i])
            assert np.array_equal(sign[j,b,obs],tau[j])
            assert np.array_equal(sign[k,c,obs],tau[k])
            lhs=np.zeros((4,4,4),dtype=np.int64)
            rhs=np.zeros_like(lhs)
            np.add.at(rhs,(a,b,c),2*tau[j]*tau[k])
            for g in range(4):
                sel=np.flatnonzero(a==g)
                leaf=obs[sel]
                reps,ix=np.unique(leaf,return_index=True)
                assert len(reps)==128
                M=np.column_stack([sign[t][:,reps].T for t in (j,k)])
                assert (abs(M)==1).all()
                s=tau[i][sel[ix]]
                assert not s.sum()
                assert not ((M.T*s)@M).any()
                lhs[g]=M[:,:4].T@M[:,4:]
            assert np.array_equal(lhs,rhs) and not lhs.sum(axis=0).any()
            # Explicit 29-row test and an independent computation on all 128
            # columns by taking all outward endpoints and all even differences.
            Uleaves=np.flatnonzero((d[x]==3)&(near==2))
            assert len(Uleaves)==128
            sib=lines[(d[x,lines]==3).sum(axis=1)==2]
            sib=sib[(near[sib]==1).any(axis=1)]
            sib=sib[d[x,sib]==3].reshape(-1,2)
            assert np.array_equal(np.sort(sib.ravel()),Uleaves)
            ends=dirs[arms[i]]
            ends=ends[~(ends==x).any(axis=-1)].reshape(4,8,2)
            extra=arms[j,0,0]
            def generators(C,H):
                m=P[C[:,:,None],H]
                pairs=(m[:,1:]^m[:,:1]).reshape(-1,len(H))
                odd=np.bitwise_xor.reduce(m[:,0],axis=0)^P[extra,H]
                M=np.vstack([pairs,odd])
                return M^M[:,:1]
            small=generators(ends[:,:,0],sib[:,0])
            assert small.shape==(29,64)
            assert np.array_equal(small,generators(ends[:,:,0],sib[:,1]))
            r=rank2(small)
            assert r==rank2(generators(ends.reshape(4,16),Uleaves))
            rank_counts[r]+=1
    assert rank_counts=={3:8775}
    print('Signed checks over all',len(lines),'lines and',len(lines)*64,'triples')
    print('Number of opposite lines per triple, with frequencies',dict(hist))
    print('Evaluation ranks on all flags',dict(rank_counts))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    run(sys.argv[1])
