"""Verify the dimension example in section 10 over the binary field."""
from itertools import combinations

def multiply(a,b):
    c=0
    while b:
        if b&1:
            c^=a
        b>>=1
        a<<=1
        if a&8:
            a^=0b1011
    return c

def plus(A,B):
    return {x^y for x in A for y in B}

def check():
    Q=set(range(128))
    J=[{u|(multiply(a,u)<<3)|((int(a==0)*(u&1))<<6)
           for u in range(8)} for a in range(5)]
    for A in J:
        assert len(A)==8 and plus(A,A)==A
    for A,B in combinations(J,2):
        assert A&B=={0}
        assert len(plus(A,B))==64
        assert len({min(a^b for b in B) for a in A})==8
    assert plus(plus(J[1],J[2]),J[0])==Q
    print('Five 3-spaces in dimension 7 passed intersection, quotient and span tests')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
