"""Check finite arithmetic of GO24-marked-lines.md using only integers."""
from fractions import Fraction
from itertools import permutations


def mul(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q):
            out[i+j] += u*v
    return out


def check():
    for k in range(2,6):
        assert 5-k+Fraction(2*k,2)==5
    for degree, weight in zip(range(2,6),(5,3,1,1)):
        assert weight >= max(1,9-2*degree)
    assert -Fraction(5,4)+2 > 0
    s = [1]
    for _ in range(3):
        s = mul(s,[4,2])
        s[0] += 1
    p = mul(s,[3,-2])
    assert p == [255,172,-72,-80,-16]
    assert sum(p[1:]) == 4
    assert sum(s) == 259
    print("Polynomial coefficients, constant first", p)

    A = [[0,6,0,0,0],[1,1,4,0,0],[0,1,1,4,0],
         [0,0,1,1,4],[0,0,0,3,3]]
    poly = [0]*6
    for g in permutations(range(5)):
        sign = (-1)**sum(g[i]>g[j] for i in range(5) for j in range(i+1,5))
        term = [sign]
        for i,j in enumerate(g):
            term = mul(term,[-A[i][j], int(i==j)])
        poly = [x+y for x,y in zip(poly,term)]
    assert poly == mul(mul([-6,1],[-1,1]),mul([3,1],[-7,-2,1]))
    print("Characteristic polynomial coefficients", poly)
    solutions = []
    for b in range(255):
        for c in range((254-b)//2+1):
            a = 254-b-2*c
            if 6+a-3*b+2*c == 0 and 36+a+9*b+18*c == 255*6:
                solutions.append((a,b,c))
    assert solutions == [(99,65,45)]
    a,b,c = solutions[0]
    tr = 6**3+a-27*b+2*(1+3*8)*c
    assert tr == 810 and tr != 255*6
    print("Cubic case multiplicities", solutions[0], "trace", tr, "required", 255*6)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
