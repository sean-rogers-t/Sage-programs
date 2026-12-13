"""The original E6 additive problem when all shifted labels are multiples of 3.

Run with six positive ordinary Dynkin labels for a decision, or with no
arguments for exact independent tests. Uses only the Python standard library.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random
import sys


def heights(labels):
    if len(labels) != 6 or any(x < 1 or (x+1)%3 for x in labels):
        raise ValueError("Need six positive labels, each 2 modulo 3")
    b = [0]
    for j in (0,2,3,4,5):
        b.append(b[-1]+labels[j]+1)
    c = labels[1]+1-sum(b[:3])+sum(b)//3
    y = [c+x for x in b]
    assert sum(y)%3 == 0
    t = sum(y)//3
    return [-x for x in y]+[x+z-t for i,x in enumerate(y) for z in y[:i]]+[t-x for x in y]


def jump(kind,H,d):
    if kind == "root":
        return int(3*d < 2*H <= 4*d)
    if kind == "spin":
        return 1
    assert d > 0
    if kind == "same":
        return 1-int(15*d < 10*H <= 17*d)
    assert kind == "quartic"
    return 1+int(2*d < H <= 3*d or 9*d < 2*H <= 11*d or 17*d < 2*H <= 20*d)


def rule(labels):
    h = heights(labels)
    even = sum(x%2==0 for x in h)
    if even == 27:
        return (0,0)
    def one(sign):
        v = [sign*x for x in h]
        a = max(v)
        H = a-8
        if even == 15:
            return jump("root",H,a-max(x for x in v if x%2==0))
        assert even == 11
        if a%2:
            return 1
        return jump("same" if 4*a == -sum(x for x in v if x%2==0) else "quartic",
                    H,a-max(x for x in v if x%2))
    return one(1),one(-1)


# Independent derivation from Weyl cosets and the individual open sections
# of the angular divisors. Does not use cubic surface coordinates, mod-two
# orbit names or the collected interval endpoints in the calculation.
edges = [(0,2),(1,3),(2,3),(3,4),(4,5)]
rows = [[2 if j==i else -int((min(i,j),max(i,j)) in edges)
         for j in range(6)] for i in range(6)]


def reflect(v,i):
    return tuple(x-v[i]*c for x,c in zip(v,rows[i]))


def words():
    first = (1,0,0,0,0,0)
    seen = {first:()}
    queue = [first]
    for v in queue:
        for i in range(6):
            r = reflect(v,i)
            if r not in seen:
                seen[r] = (i,)+seen[v]
                queue.append(r)
    assert len(seen) == 27
    return list(seen.values())


W = words()


def levi(v):
    # Doubled orthogonal frequencies. No sorting required since signed
    # permutation preserves the test.
    b = v[1]+v[2]
    c = b+2*v[3]
    d = c+2*v[4]
    z = [d+2*v[5],d,c,b,v[1]-v[2]]
    if z[0]%2:
        return "spin"
    k = sum(x%4 == 0 for x in z)
    return {0:"same",1:"quartic",2:"unit"}[min(k,5-k)]


def sections(kind,H,d):
    quartic = kind == "quartic"
    P = 4 if quartic else 12
    ans = 1
    for n, w, p, h, chi in [
        (1,(3,),P,3,1), (2,(1,),P,2,1),
        (1,(1,1),P,2,-6 if quartic else -2),
        (2,(3,1),P,2,-2), (2,(6,3),2*P,6,-1),
        (1,(3,1,1),P,2,16 if quartic else 8),
        (1,(6,3,3),2*P,6,2)]:
        for vals in product(*[(0,k) for k in w]):
            if H*(p-h) <= d*(p+sum(vals)):
                ans -= n*chi*(p-h)*(-1)**sum(x!=0 for x in vals)
    return ans % 3


def simplex(H,d):
    # Projected Newton volumes for the three angular axes, taking differences
    # over the two root-factor choices on each nonzero axis.
    ans = 0
    for va in (-1,0,3):
        for vb,vc in product((-1,0,1),repeat=2):
            vals = (va,vb,vc)
            if 6*H <= d*(6+2*max(0,va)+3*max(0,vb)+3*max(0,vc)):
                term = 1
                for x,p in zip(vals,(3,2,2)):
                    term *= 1 if x<0 else (-p if x==0 else p)
                ans += term
    return ans%3


def direct(labels):
    eta = tuple((x+1)//3 for x in labels)
    data = []
    for word in W:
        v = eta
        for i in word:
            v = reflect(v,i)
        data.append((sum(x*c for x,c in zip(v,[4,3,5,6,4,2])),levi(v)))
    assert sorted(heights(labels)) == sorted(x for x,k in data)
    kinds = Counter(k for x,k in data)
    if kinds == {"same":27}:
        return (0,0)
    def one(sign):
        a,top = max((x*sign,k) for x,k in data)
        H = a-8
        family = "unit" if kinds["unit"] else "spin"
        best = max(x*sign for x,k in data if k==family)
        assert data.count((best*sign,family)) == 1
        gap = a-best
        if family == "unit":
            assert H>gap
            return simplex(H,gap)
        if top == "spin":
            return 1
        if top == "same":
            assert 3*H > 4*gap
        return sections(top,H,gap)
    return one(1),one(-1)


def audit():
    # Exact interval endpoints and adjacent cells, including values that
    # might not be realizable simultaneously by an actual weight.
    cuts = [F(4,3),F(3,2),F(17,10),2,3,F(9,2),F(11,2),F(17,2),10]
    for H in [c+t for c,t in product(cuts,(-F(1,101),0,F(1,101)))]:
        assert simplex(H,1)==jump("root",H,1)
        assert sections("quartic",H,1)==jump("quartic",H,1)
        if 3*H>4:
            assert sections("same",H,1)==jump("same",H,1)
    rng = Random(731)
    inputs = list(product(range(1,4),repeat=6))
    for _ in range(1800):
        v = [rng.randrange(1,10) for _ in range(6)]
        v[rng.randrange(6)] += rng.randrange(300)
        inputs.append(v)
    tally = Counter()
    for v in inputs:
        labels = [3*x-1 for x in v]
        ans = rule(labels)
        assert direct(labels)==ans, (v,ans,direct(labels))
        assert rule([labels[i] for i in [5,1,4,3,2,0]]) == ans[::-1]
        tally[ans] += 1
    assert rule([50,2,5,2,2,2]) == (1,0)
    print(len(inputs),"exact comparisons including all parity classes and duality")
    print(sorted(tally.items()))


if __name__ == "__main__":
    if len(sys.argv)==1:
        audit()
    else:
        labels = list(map(int,sys.argv[1:]))
        plus,minus = rule(labels)
        print("Even heights",sum(x%2==0 for x in heights(labels)))
        print("J+",plus,"J-",minus,"positive column entry",(plus-minus)%3)
        print("Every permutation of triples,",
              "sum-zero rotations" if plus==minus else "all rotations")

