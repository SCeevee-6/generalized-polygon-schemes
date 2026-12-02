"""Evaluate the two nonnegative terms of the flag obstruction in integer arithmetic."""
import sys
from collections import Counter
import numpy as np
from scipy import sparse
def defect(data,out):
    fixed=data['edges']
    src=np.r_[fixed[:,0],np.repeat(data['left'],2)]
    dst=np.r_[fixed[:,1],data['right'][out&1023]]
    g=sparse.csr_matrix((np.ones(len(src),dtype=np.int64),(src,dst)),shape=(4680,4680))
    g+=g.T
    degrees=np.diff(g.indptr); X=g[degrees==5][:,degrees==3].tocsr()
    assert X.shape==(1755,2925) and X.nnz==8775 and (X.data==1).all()
    M=X@X.T;I=sparse.eye(X.shape[0],dtype=np.int64,format='csr');P=X
    for k in (2,6,10):P=(M-k*I)@P
    P.eliminate_zeros()
    assert P.data.min()>=1 and (np.asarray(P.sum(axis=1)).ravel()==2925).all()
    excess=int(P.data@P.data)-1755*2925
    codes=np.column_stack((np.arange(2048)>>6,(out[::2]>>1)&31,(out[1::2]>>1)&31))
    _,mult=np.unique(codes,axis=0,return_counts=True)
    repeats=int(mult@(mult-1))//2
    print('nonbacktracking path discrepancy',excess,'equal middle-triple pairs',repeats,'defect',excess+repeats)
    return excess,repeats
if __name__=='__main__':
    data=np.load('flag-layout.npz')
    assert defect(data,data['target'])==(0,1024)
    e,g=defect(data,np.fromfile('flag-first.bin',dtype=np.int32))
    assert e>0 and g==0
