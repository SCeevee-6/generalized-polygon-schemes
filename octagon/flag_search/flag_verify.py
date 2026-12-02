import sys,collections,numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from pathlib import Path
def validate(data,out):
    rad=[4,2,4,2,4,2,4,2]
    pos=12
    assert np.array_equal(np.sort(out),np.arange(4096))
    for h in range(9):
        high=(np.arange(4096)>>pos)<<pos
        low=out&((1<<pos)-1)
        assert len(np.unique(high|low))==4096
        if h<8:pos-=rad[h].bit_length()-1
    fixed=data['edges'];p,l=fixed[0]
    src=np.r_[fixed[:,0],np.repeat(data['left'],2)]
    dst=np.r_[fixed[:,1],data['right'][out&1023]]
    graph=sparse.coo_matrix((np.ones(len(src),dtype=np.int8),(src,dst)),shape=(4680,4680)).tocsr()
    graph+=graph.T
    assert graph.nnz==2*8775 and (graph.data==1).all()
    assert collections.Counter(np.diff(graph.indptr))=={5:1755,3:2925}
    c=np.column_stack((np.arange(2048)>>6,(out[::2]>>1)&31,(out[1::2]>>1)&31))
    _,sizes=np.unique(c,axis=0,return_counts=True)
    print('middle triples:',dict(collections.Counter(map(int,sizes))),flush=True)
    # Test every incidence edge for its shortest alternative path. BFS only
    # needs depth 15, as the fixed flag plus a crossing always gives a 16-cycle.
    best=16;neighbors=[graph.indices[graph.indptr[i]:graph.indptr[i+1]].tolist() for i in range(4680)]
    for k,s in enumerate(src):
        stop=dst[k];q=collections.deque([s]);level={s:0}
        while q:
            v=q.popleft();d=level[v]+1
            if d+1>=best:continue
            for w in neighbors[v]:
                if w==stop:
                    if v!=s:best=d+1
                elif w not in level:level[w]=d;q.append(w)
    print('exact girth:',best,flush=True)
    if best>=16:
        d=shortest_path(graph,unweighted=True,indices=[int(l)]+data['left'].tolist()).astype('int16')
        assert (d[0,data['left']]==8).all()
        roots=np.flatnonzero(d[0]==4)
        middle=np.asarray(d[1:,roots]==4)
        assert (middle.sum(1)==3).all()
        _,mc=np.unique(np.where(middle)[1].reshape(-1,3),axis=0,return_counts=True)
        assert list(sorted(mc))==list(sorted(sizes))
    return best
if __name__=='__main__':
    data=np.load('flag-layout.npz')
    assert validate(data,data['target'])==16
    assert validate(data,np.fromfile('flag-first.bin',dtype=np.int32))<16
