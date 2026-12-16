"""Finite arithmetic in GO24-fourth-moment.md and GO24-single.md.
Python 3.10+. All identities use integer or rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import combinations, product

def mul(A,x):
    return [sum(a*b for a,b in zip(row,x)) for row in A]

R=[[1,10,80,640,1024],[1,5,10,0,-16],[1,1,-10,-8,16],[1,-3,2,16,-16],[1,-5,20,-80,64]]
for row in R:
    _,a,b,c,d=row
    assert b==a*a-a-10 and c==(a-1)*b-8*a
    assert d==(1755 if a==10 else 0)-sum(row[:4])
q=mul(R,[256,64,16,4,1])
assert q==[5760,720,144,144,0]
z=[1105920,1437696,1437696,1416960,1416960]
assert mul(R,z)==[v*v*(row[1]**2-25) for v,row in zip(q,R)]
assert (16*75-240)*360==4320*80
assert z[0]==4320*256
assert 2*z[1]+3*z[0]-2*z[1]==2*4320*(256+2*64)
assert (16*z[2]-8*z[1]+z[0])==81*155648
assert 155648+2*(64*128-24*1024)==4320*Q(16,3)**2
assert Q(81,2)*Q(128,3)*2==3456
print('Fourth-degree coefficients and trace verified')

# Every possible common centered distribution on four child lines.
# If a centered law at two directions is identical at every parent,
# the zero parent-average condition fixes their unconditional activities.
laws={}
for w in combinations(range(6),4):
    vals=[i-j-1 for j,i in enumerate(w)]
    avg=Q(sum(vals),4)
    if abs(avg)==1 or len(set(vals))==1: continue
    key=tuple(x-avg for x in vals)
    laws.setdefault(key,[]).append((avg,Q(sum(x!=0 for x in vals),4)))
solutions=[]
for law,p in laws.items():
    if len(p)==1:
        if p[0][0]!=0: continue
        activity=p[0][1]
    else:
        assert len(p)==2
        (m,a),(n,b)=p
        if m*n>0:continue
        activity=(n*a-m*b)/(n-m)
    if 2*activity==1: solutions.append(law)
assert set(solutions)=={(-1,0,0,1),(Q(-1,2),)*2+(Q(1,2),)*2}
print('Degree two centered laws:',len(solutions))

D=set(range(5))
V=list(map(frozenset,combinations(range(5),2)))
M=[(i,j) for i,j in combinations(range(10),2) if not V[i]&V[j]]
K=[next(iter(D-V[i]-V[j])) for i,j in M]
assert len(M)==15

def cycles(edges):
    adj=[set() for v in V]
    for i in edges:
        a,b=M[i]
        adj[a].add(b)
        adj[b].add(a)
    assert all(len(row) in (0,2) for row in adj)
    unseen={i for i,row in enumerate(adj) if row}
    sizes=[]
    while unseen:
        todo=[next(iter(unseen))]
        group=set()
        while todo:
            i=todo.pop()
            if i in group: continue
            group.add(i)
            todo.extend(adj[i]-group)
        unseen-=group
        labels={K[i] for i in edges if M[i][0] in group}
        sizes.append((len(group),len(labels)))
    return sorted(sizes)

for i in range(15):
    rest=[j for j in range(15) if K[i]!=K[j] and not set(M[i])&set(M[j])]
    assert cycles(rest)==[(8,4)]
print('One fixed matching: 15 eight-cycles checked')

def equation(indices,value):
    return [Q(i in indices) for i in range(15)]+[Q(value)]

def solve(rows):
    # Exact Gauss-Jordan elimination. Require a unique solution.
    rows=[r[:] for r in rows]
    for i in range(15):
        j=next(j for j in range(i,len(rows)) if rows[j][i])
        rows[i],rows[j]=rows[j],rows[i]
        rows[i]=[x/rows[i][i] for x in rows[i]]
        for j,r in enumerate(rows):
            if i!=j and r[i]:
                rows[j]=[x-r[i]*y for x,y in zip(r,rows[i])]
    assert not any(any(r) for r in rows[15:])
    return [r[-1] for r in rows[:15]]

base=[equation({i for i,e in enumerate(M) if v in e},1) for v in range(10)]
base+=[equation({i for i,c in enumerate(K) if c==k},1) for k in range(5)]
count=0
for i,j in combinations(range(15),2):
    if K[i]==K[j] or set(M[i])&set(M[j]):continue
    rows=base+[equation({i},0),equation({j},0)]
    for s in (i,j):
        for t in range(15):
            if t!=s and set(M[s])&set(M[t]):
                rows.append(equation({t},Q(1,2)))
    u=solve(rows)
    assert set(u)=={0,Q(1,2)}
    assert cycles([z for z,p in enumerate(u) if p])==[(5,5),(5,5)]
    count+=1
assert count==60
print('Two missing matchings:',count,'systems checked')

def swap(m,i,j):
    return frozenset(frozenset(j if v==i else i if v==j else v for v in pair) for pair in m)

groups=[[frozenset((V[a],V[b])) for l,(a,b) in enumerate(M) if K[l]==i] for i in range(5)]
for I in combinations(range(5),4):
    passed=0
    for entries in product(*(groups[i] for i in I)):
        m=dict(zip(I,entries))
        passed+=all(len({swap(m[a],a,u) for a in I if a!=u})==1 for u in I)
    assert not passed
print('Two successive transports: 405 four-direction assignments ruled out')
