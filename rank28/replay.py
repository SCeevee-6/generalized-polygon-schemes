"""Independent replay without orbit pruning or binary row elimination.
Standard library only. Also checks the three-cube support case.
"""
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
from functools import reduce
from operator import xor

def mask(points):
    return sum(1<<u for u in set(points))

def vectors(m):
    return [u for u in range(16) if m>>u&1]

def subspace(vs):
    s={0}
    for u in vs:
        s={p^v for p in s for v in (0,u)}
    return mask(s)

def translate(m,x):
    return mask(u^x for u in vectors(m))

def saturated_supports():
    planes=sorted(set(subspace(p) for p in combinations(range(1,16),2)))
    assert len(planes)==35
    shifts={P:[translate(P,i) for i in range(16)]
            for P in planes+[subspace([j]) for j in range(1,16)]}
    results=Counter()
    trials=Counter()
    # At least two annihilator lines. Fix the first two using a basis.
    # Unlike check_two.py, enumerate supports as unions of cosets,
    # with no choice of a repeat on the opposite side and no pruning.
    for n in (9,12):
        H=subspace([9,n])
        cosets=sorted({translate(H,x) for x in range(16)}-{H})
        supports=[]
        for keep in product((0,1),repeat=len(cosets)):
            s=H+sum(u*k for u,k in zip(cosets,keep))
            if s.bit_count()>=8 and subspace(vectors(s))==65535:
                supports.append((s,vectors(s)))
        for k in (2,3,4):
            choices=[planes if i>=k else [subspace([j]) for j in range(1,16)]
                     for i in (2,3)]
            for A,B in product(*choices):
                if k!=3 and A>B:continue
                groups=[subspace([9]),subspace([n]),A,B]
                trials[k,n]+=1
                g=reduce(xor,groups)
                for s,vm in supports:
                    Y=s&~g
                    Z=s&g
                    if min(Y.bit_count(),Z.bit_count())<4:continue
                    if any(not (m&Y and m&Z) for h in groups
                           for m in set(shifts[h]) if m&s):continue
                    if not any(all((g>>(u^v)^g>>v)&1 for v in vm)
                               for u in vectors(Z)):continue
                    results[k,n]+=1
    assert results=={(2,12):24}
    print("Direct support enumeration",dict(trials),"survivors",dict(results))

def brute_ranks():
    # Build all rank <=2 alternating forms as a wedge product. Use raw
    # kernel sizes to recover ranks, with no Gaussian elimination.
    def parity(i):return i.bit_count()&1
    def wedge(u,v):
        return tuple(parity(x&u)*v ^ parity(x&v)*u for x in range(16))
    matrices={wedge(a,b) for a,b in product(range(16),repeat=2)}
    assert len(matrices)==36
    J=lambda x:(x%4)*4+x//4
    B=wedge(1,2)
    Q=tuple(B[x]^wedge(4,8)[x] for x in range(16))
    for mode in (0,1,2):
        M=[J(x)^(B[x]*mode) if mode!=2 else Q[x] for x in range(16)]
        hist=Counter()
        # For a kernel triple x,y,z, the first equation fixes y.
        for A,C in product(matrices,repeat=2):
            size=0
            for x,z in product(range(16),repeat=2):
                y=J(A[x]^M[z])
                if J(x^z)==B[y] and M[x]^J(y)==C[z]:size+=1
            assert size>0 and size&(size-1)==0
            hist[13-size.bit_length()]+=1
        print("Kernel test",mode,dict(sorted(hist.items())))
        if mode==2:
            # Negative control. Swapping the third block for the polar
            # of a different quadratic permits rank six.
            assert hist[6]==1 and min(hist)==6
        else:
            assert hist=={8:20,10:652,12:624}

def matching_test():
    # Two halves. Each of the other three positions names a kernel
    # line, and a coordinate has at most one odd partner at the fourth.
    rows=[t for t in product(range(3),repeat=3) if len(set(t))<3]
    for h,k in product(rows,repeat=2):
        c=sum(len(set(t))==1 for t in (h,k))
        total=sum(t[i]==t[j] for t in (h,k) for i,j in combinations(range(3),2))
        assert total==2+2*c
        if c<=1:assert (4*total)%3!=0
    print("Rank-30 local pairs checked",len(rows)**2)

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    saturated_supports()
    brute_ranks()
    matching_test()

