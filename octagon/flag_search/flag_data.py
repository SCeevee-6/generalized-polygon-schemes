import sys,collections,itertools,numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'flags'))
from o2_build import octagon
D,lines=octagon(np.load(ROOT/'data/generators.npy'))
n=len(D);all_edges=[(int(x),n+i) for i,t in enumerate(lines) for x in t]
adj=[[] for _ in range(n+len(lines))]
for x,y in all_edges:adj[x].append(y);adj[y].append(x)
p=int(lines[0,0]);l=n
bp=[4,2,4,2,4,2,4,2];fixed=[(p,l)]
def tree(root,blocked,side):
    levels=[(root,blocked,0)]
    count=0
    for h in range(7):
        new=[];r=bp[h] if side==0 else bp[7-h]
        for v,parent,code in levels:
            nxt=sorted(set(adj[v])-{parent})
            assert len(nxt)==r
            for digit,k in enumerate(nxt):
                fixed.append((v,k))
                if side==0:tag=r*code+digit
                else:tag=code+(digit<<count)
                new.append((k,v,tag))
        count+=r.bit_length()-1
        levels=new
    return {v:c for v,parent,c in levels}
A=tree(p,l,0);B=tree(l,p,1)
assert len(fixed)==4679 and len(set(frozenset(z) for z in fixed))==4679
left=np.empty(2048,dtype=int);right=np.empty(1024,dtype=int);target=np.full(4096,-1,dtype=int)
for a,k in A.items():
    left[k]=a
    for b in adj[a]:
        if b in B:
            o=B[b];target[(k<<1)|(o&1)]=o|((k>>9)<<10)
for b,o in B.items():right[o]=b
assert len(set(target))==4096 and target.min()==0
def sw_index(w,z,r):
    return (w>>(z+(r.bit_length()-1))<<z)+(w&((1<<z)-1))
def maps(bits,i):
    for s,step in enumerate([1,2,1]):
        g=(i>>1) if step==1 else (i&1)
        if bits[2*s+g]:i^=step
    return i
perm={tuple(maps(b,i) for i in range(4)):b for b in itertools.product(range(2),repeat=6)}
assert len(perm)==24
words=np.arange(4096);truth=[];layers=[];z=1
for r in [4,2,4,2,4,2]:
    nbox=4096//r;bsize=6 if r==4 else 1
    layers.append((z,r,len(truth)))
    P=np.full((nbox,r),-1);ids=sw_index(words,z,r);digit=(words>>z)&(r-1);new=(target>>z)&(r-1)
    P[ids,digit]=new;assert np.array_equal(np.sort(P,axis=1),np.tile(np.arange(r),(nbox,1)))
    for row in P:
        truth.extend(perm[tuple(row)] if r==4 else [row[0]])
    words^=(digit^new)<<z
    z+=r.bit_length()-1
assert np.array_equal(words,target)
np.savez('flag-layout.npz',left=left,right=right,edges=fixed,truth=truth,layers=layers,target=target)
print('vertices',len(adj),'edges',len(all_edges),'free binary switches',len(truth),flush=True)
with open('flag-input.bin','wb') as stream:
    for array in (left, right, fixed, truth, target):
        np.asarray(array,dtype=np.int32).tofile(stream)
