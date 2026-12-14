"""Four rank-ten directions. Exact enumeration on a 4-space and a 5-set."""
from itertools import combinations, product
from collections import Counter
from functools import reduce
from operator import xor

def span(vs):
    s={0}
    for v in vs:
        s|={t^v for t in s}
    return s

def perfect(S,K):
    return all(sum((x^y) in K for y in S)==2 for x in S)

def check_kernels():
    # In J_D the two planes have directions <1,2> and <1,4>.
    # The translation between the origins is the independent vector 8.
    S=(0,1,2,3,8,9,12,13)
    planes={frozenset(span([x,y])) for x,y in combinations(range(1,16),2)}
    assert len(planes)==35
    good=[K for K in planes if perfect(S,K)]
    assert len(good)==13
    log=Counter()
    for A,B,C in combinations(good,3):
        if len(A&B&C)==1:
            continue
        log['common_nonzero']+=1
        pairs=[(i,j) for i,j in combinations(range(8),2)
               if sum((S[i]^S[j]) in K for K in (A,B,C))%2]
        if len(pairs)!=4:
            log['no_matching']+=1
            continue
        assert sorted(t for p in pairs for t in p)==list(range(8))
        forced=span(S[i]^S[j] for i,j in pairs)
        assert not perfect(S,forced)
        log['excess_multiplicity']+=1
    print('Paired planes',len(good),'of',len(planes),dict(log))
    assert log['common_nonzero']==log['no_matching']+log['excess_multiplicity']>0
    for K in good:
        killed={x^y for x,y in combinations(S,2) if (x^y) in K}
        if len(killed)==1:
            assert K=={0,1,6,7} and killed=={1}
    print('Only one paired plane kills just one nonzero pair sum')

def check_assignments():
    def choices(i):
        a,b,c,d=sorted(set(range(5))-{i})
        def edge(a,b,c,d):
            return frozenset([frozenset((a,b)),frozenset((c,d))])
        return [edge(a,b,c,d),edge(a,c,b,d),edge(a,d,b,c)]
    for four in combinations(range(5),4):
        C=[choices(i) for i in four]
        n=0
        for assignment in product(*C):
            used=frozenset().union(*assignment)
            if len(used)!=8:
                continue
            n+=1
            for pencil in C:
                assert all(m & used for m in pencil)
        assert n==6
    print('All 5 choices of four directions admit 6 disjoint assignments each')
    print('No additional matching in any of the four pencils is disjoint from those in the others')

def check_counts():
    def balance(m,a):
        q,t=divmod(m,a)
        return (a-t)*q*(q-1)+t*q*(q+1)

    minima=[10000]*4
    survivors=0
    for n0,n1,n2 in product(range(27),repeat=3):
        n3=26-n0-n1-n2
        if n3<0:
            continue
        counts=(n0,n1,n2,n3)
        p=n1+2*n2+3*n3
        m=208-2*p
        for y in range(max((p+1)//2,p-n1),min(p,69)+1):
            for x in range((m+9)//10,70-y):
                limit=26*(x+2*y-8)//6
                if balance(m,x)>limit:
                    continue
                possible=True
                for i in range(4):
                    a=b=0
                    for j in range(i,4):
                        a+=counts[j]
                        b+=j*counts[j]
                        k=8*a-2*b
                        q=balance(k,x)
                        if k+(6-2*j)*q>a*x or b+i*q>a*y:
                            possible=False
                            break
                    if not possible:
                        break
                if not possible:
                    continue
                v=limit-3*m+4*x
                if v<0 or (v==0 and m>2*x):
                    continue
                e=max(m-2*x,0)
                u=(e*e+v-1)//v if e else 0
                if u>x:
                    continue
                c=x+y
                flags=4*c+u
                vals=[c,flags,flags-c//2,(flags+2)//3]
                minima=list(map(min,minima,vals))
                survivors+=1
    assert minima==[62,274,242,92]
    print('Small parameter tuples passing the bounds',survivors)
    print('Minima for targets, defects, rank >=4 flags and lines',minima)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check_kernels()
    check_assignments()
    check_counts()
