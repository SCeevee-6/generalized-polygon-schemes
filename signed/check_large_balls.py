"""Check the finite Petersen cases and the integer counting certificate."""
from itertools import combinations,product
from collections import Counter

def cases():
    pairs=list(combinations(range(5),2))
    edges=[]
    for k in range(5):
        e=[(a,b) for a,b in combinations(pairs,2) if k not in a+b and len(set(a+b))==4]
        assert len(e)==3
        edges.extend((k,i,a,b) for i,(a,b) in enumerate(e))
    for witness,empty,twisted in [(1,1,0),(1,0,2),(0,1,2)]:
        outputs=Counter()
        for labels in product(range(3),repeat=witness+twisted):
            removed=set(edges[labels[0]][2:]) if witness else set()
            used=[v for k in range(witness,len(labels)) for v in edges[3*k+labels[k]][2:]]
            if len(used)!=len(set(used)):
                outputs['collision']+=1
                continue
            remain=[]
            for k,i,a,b in edges:
                if (empty and k==4) or {a,b}&removed:
                    continue
                if witness<=k<len(labels):
                    if i==labels[k]:
                        continue
                    third=edges[3*k+3-i-labels[k]][2:]
                    if set(third)&set(used):
                        continue
                remain.append((k,a,b))
            while True:
                deg=Counter(v for k,a,b in remain for v in (a,b))
                if 1 not in deg.values():
                    break
                remain=[(k,a,b) for k,a,b in remain if min(deg[a],deg[b])>=2]
            if remain:
                assert witness and set(deg.values())=={2}
                assert len(remain) in [5,6]
                colours=sorted(Counter(k for k,a,b in remain).values())
                assert colours==([1]*5 if len(remain)==5 else [2]*3)
            outputs[len(remain)]+=1
        print('witness, empty, twisted',witness,empty,twisted,dict(outputs))

def counts():
    assert all(100*i>(i+17)*(9+i) for i in range(3,38))
    assert all(5*i*(1755-i)>170*1755 for i in range(38,878))
    assert 2925-5*17>2925-2048
    assert 2925-5*(17+105)>2925-2048
    rows=[
        (13392,23196,204,20,3348,11160,[0,-804,12,396,537,804]),
        (7992,11904,156,64,1692,4608,[0,-636,-12,256,471,636]),
    ]
    for D,L,Y,Z,W,H,p in rows:
        assert D%6==0
        for i,j in product(range(1,6),repeat=2):
            assert p[i]+p[j]<=Y*(i-1)*(j-1)
        tested=0
        for a,c,f,u in product(range(6),range(6),range(6),range(2)):
            if a+c+f>5 or (u and a+c>1):
                continue
            k=a+f
            reward=D*(3*a+2*c)//6
            upper=L+Y*(k*k+2*c+4*k*c-14)+2*k*p[k]+Z*c*(3*k+6*c-18)-W*f-H*u
            assert reward<=upper,(a,c,f,u,reward,upper)
            tested+=1
        assert tested==72
    print('Each of 2 certificate rows passed 25 pair and 72 vertex tests')
    exceptions=[]
    for t,m in product(range(3),range(16)):
        F=max(8*t,2*((m+4*t+2)//3))
        if 3*F>=2*m+12*t:
            j=0
        else:
            exceptions.append((t,m))
            if m>=13:
                assert t in (1,2)
                assert 2*(m+t)+m+(15-m)*(5-int(t==2))<52
                continue
            j=1
        D,L,Y,Z,W,H,p=rows[j]
        assert (m+t)*D+15*L-W*F-H*m < 26*D,(t,m)
    assert exceptions==[(1,7),(1,8),(1,10),(1,11),(1,13),(1,14),(2,13),(2,14),(2,15)]
    print('All 48 size cases excluded, exceptional cases',exceptions)
    print('Required number of balls of rank at least 16:',16)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    cases()
    counts()
