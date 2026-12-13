"""Exact rational checks of the uniform compact E8 peak inequalities.

Run with sage -python. The separate moment and parity proofs are required.
"""
from itertools import product
from math import comb, factorial

from sage.all import AA, QQ, PolynomialRing, matrix, identity_matrix

R = PolynomialRing(QQ, 't')
t = R.gen()
from fractions import Fraction


def q(s):
    return QQ(str(Fraction(s))) if isinstance(s,str) else QQ(s)


def positive(p, lo, hi, steps=16):
    """Bernstein control polygons, then independently isolate real roots."""
    lo,hi = q(lo),q(hi)
    n = int(p.degree())
    for j in range(steps):
        a = p(lo+(hi-lo)*(t+j)/steps)
        assert all(sum(a[k]*q(comb(i,k))/comb(n,k) for k in range(i+1))>0
                   for i in range(n+1))
    assert p(lo)>0 and p(hi)>0
    assert all(v<lo or v>hi for v in p.roots(AA,multiplicities=False))


def run():
    a,b,c,d = map(q,['2.959','14.65','96.89','873'])
    u,v,h = map(q,['1.06','1.88','.60'])
    assert 1-q('2.977')/6+q('14.4')/120-q('100.1')/5040 > h
    assert a-u*u*b/6 > 0 and 1-u*u*q('2.977')/6 > 0
    g = t-a*t**3/6+b*t**5/factorial(5)-c*t**7/factorial(7)+d*t**9/factorial(9)
    positive(-g.derivative(),u,'1.5')
    positive(h-g,'1.5',v)
    assert v/q('3.14') < h
    bound = q('1.08')
    assert 1+1/q('2.5')**2 < bound**2
    positive(bound-(t**2/3-t**4/30+t**6/840),0,'2.5')
    assert bound < h*(v-v**3/180)
    assert all(bound**2*k*k < h*h*30*2**k for k in range(1,9))
    # Verify the two SU2 frames.
    A = list(product((0,1),repeat=3))
    H = matrix(QQ,[[q((-1)**sum(i*j for i,j in zip(x,y)))/2
                       for y in A[1:]+A[:1]] for x in A])
    assert H*H.transpose()==2*identity_matrix(QQ,8)
    assert all(sum(e<0 for e in row)%2==0 for row in H)
    assert list(sum(H.rows())) == [0]*7+[4]
    print("PASS rational Bernstein and real-root bounds, variance tests and E8 frame")


if __name__=="__main__":
    run()
