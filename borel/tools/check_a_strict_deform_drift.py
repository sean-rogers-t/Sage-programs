"""Independent controls for the pure cubic pin argument."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial

import sympy as s


def discriminant():
    # Compute from arbitrary logarithmic derivatives of a polynomial rather
    # than assuming the discriminant expansion quoted in the proof.
    x, y, z, u = s.symbols("x y z u")
    a, b, c, f, g, h, t = s.symbols("a b c f g h t")
    d, e, k = s.symbols("d e k")
    scalar = 1+u*(a*x+b*y+c*z+f*x*y+g*y*z+h*z*x+t*x*y*z)
    denominator_log = d*x*y+e*y*z+k*z*x
    log = denominator_log+s.log(scalar)
    zero = {x: 0, y: 0, z: 0}
    polys = [-log.diff(i, j).subs(zero) for i, j in ((x, y), (y, z), (z, x))]
    tri = log.diff(x, y, z).subs(zero)
    dis = s.Poly(s.expand(tri**2-4*s.prod(polys)), u)
    assert dis.degree() == 4
    lead = dis.nth(4).subs({f: 0, g: 0, h: 0})
    expected = 4*a*b*c*(t+c*d+a*e+b*k)
    assert s.expand(lead-expected) == 0

    # Recalculate the tie with z the isolated letter.
    delta, A, r = s.symbols("delta A r", nonzero=True)
    data = {c: r*(1-A)/(delta*u), f: 0, g: -r*A*b/delta, h: -r*A*a/delta,
            t: 0, e: 0, k: 0}
    tie = s.cancel((tri**2-4*s.prod(polys)).subs(data))
    assert s.cancel(tie-4*r**2*u**2*a*b*d/delta**2) == 0


def clusters():
    # The energy argument needs only positive graph weights. Use exact
    # complete graphs with unit eigenvalue on all centered vectors.
    def values(m, offset):
        active = list(range(offset, offset+m-1))
        return active+[-sum(active)]
    count = 0
    for m in range(2, 11):
        for n in range(2, 11):
            blocks = [values(m, 1), values(n, 25)]
            all_values = sum(blocks, [])
            assert len(all_values) == len(set(all_values))
            c = Q(2, sum(x*x for x in all_values))
            failed = False
            for v in blocks:
                weight = Q(1, len(v))
                for a in v:
                    assert sum(weight*(a-b) for b in v) == a
                pos = [a for a in v if a > 0]
                neg = [-a for a in v if a < 0]
                total = sum(a*a for a in v)
                assert sum(pos) == sum(neg)
                assert sum(a*b*(a+b) for a in pos for b in neg) == total*sum(pos)
                failed |= any(weight > c*a*b for a in pos for b in neg)
            assert failed
            count += 1
    return count


def rows():
    # Check the actual matrix derivative in the row of the omitted letter.
    b = s.Matrix(4, 4, s.symbols("b:16"))
    db = (b**2)[:, 0]*s.eye(4)[0, :] - b[:, 0]*b[0, :]
    for i in range(1, 4):
        lhs = db[0, i]*b[i, 0]+b[0, i]*db[i, 0]
        rhs = (b[i, i]-b[0, 0])*b[0, i]*b[i, 0]
        rhs += sum(b[0, i]*b[i, j]*b[j, 0] for j in range(1, 4) if j != i)
        assert s.expand(lhs-rhs) == 0
    for i, j, k in permutations((1, 2, 3)):
        arrows = s.prod(b[0, x]*b[x, y]*b[y, 0] for x, y in ((i, j), (j, k), (k, i)))
        assert arrows == b[i, j]*b[j, k]*b[k, i]*s.prod(b[0, x]*b[x, 0] for x in (i, j, k))

    n = 6
    pairs = list(combinations(range(n), 2))
    count = 0
    for mask in range(1 << len(pairs)):
        outgoing = [0]*n
        for edge, (i, j) in enumerate(pairs):
            if mask & (1 << edge):
                outgoing[i] |= 1 << j
            else:
                outgoing[j] |= 1 << i
        if any((outgoing[j] & ~outgoing[i]) if outgoing[i] & (1 << j)
               else (outgoing[i] & ~outgoing[j]) for i, j in pairs):
            continue
        count += 1
        assert any(bin(row).count("1") == 1 for row in outgoing)
    assert count == factorial(n)
    return count


if __name__ == "__main__":
    discriminant()
    print("Discriminant, tie, %d positive graph pairs and %d acyclic tournaments passed."
          % (clusters(), rows()))
