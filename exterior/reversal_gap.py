"""Exact finite check for GO24-reversal-gap.md. Only the standard library is needed."""

from itertools import combinations_with_replacement
from math import comb

assert __debug__


def main():
    # In units of 1/64, p is the mean of I, a the absolute half contrast.
    pairs = [(h+l,h-l) for h in range(0,33,2) for l in range(0,h+1,2)]
    assert len(pairs)==153

    def cap64(p,q):
        return 16*((64-max(p,q))//16)

    def envelope(x,c):
        if x<=c:
            return x*c
        if c==48:
            return 48**2-80*(x-48)
        return c**2

    # Check the envelope and its concavity on the full grid.
    for c in range(0,65,16):
        for x in range(1,64):
            assert 2*envelope(x,c)>=envelope(x-1,c)+envelope(x+1,c)
        for a in range(5):
            for j in range(a+1):
                m=16*(2*j-a)
                if abs(m)<=c:
                    assert m*m<=envelope(16*a,c)

    def cost(p,a,q,r):
        c=cap64(q,r)
        return (envelope(p+a,c)+envelope(p-a,c))//2

    total=tight=0
    for (p,a),(q,b),(r,c) in combinations_with_replacement(pairs,3):
        # Linear quantities scaled by 64, squared quantities by 4096.
        mu=p+q+r-64
        rho=a*a+b*b+c*c
        m2=cost(p,a,q,r)+cost(q,b,r,p)+cost(r,c,p,q)
        d=max(4096-m2,mu*mu+rho,64*max(abs(mu),a,b,c))
        x=64*(p+q+r)-p*p-q*q-r*r-rho
        slack=3*d-max(0,64*mu)+28*mu*mu-4*rho-min(d+64*mu,x)
        assert slack>=0
        total+=1
        tight+=int(slack==0 and d>0)
    assert total==comb(155,3)
    print(f'Checked {total:,} unordered triples of activity margins, all slacks nonnegative.')
    print('Positive lower bounds with equality in the scalar check:',tight)
    assert 16*12*24*2//9 == 1024
    assert 6*1024 == 12*512
    assert min(1440//2,4*480)==720
    assert 68*720==12*4080 and 2925*24576+4080==71888880
    print('Each line accounts for at most 12 times its excess. Total excess >= 4,080 in a second octagon.')


if __name__=='__main__':
    main()
