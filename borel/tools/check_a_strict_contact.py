"""Independent exact checks for the type A two-singleton contact argument.

Run with Python 3.10+. No symbolic packages or project code are needed.
"""

from fractions import Fraction as Q
from itertools import permutations, product
from math import prod


def parity(perm):
    return (-1) ** sum(y < x for i, x in enumerate(perm) for y in perm[i+1:])


def determinant(rows):
    n = len(rows)
    return sum(parity(p) * prod(rows[i][j] for i, j in enumerate(p))
               for p in permutations(range(n)))


def complete(letters, bound):
    a = [Q(1)] + [Q(0)] * bound
    for x in letters:
        for k in range(1, bound+1):
            a[k] += x*a[k-1]
    return a


def schur(letters, shifted):
    """Jacobi-Trudi, removing the determinant twist."""
    n = len(letters)
    power = min(shifted)
    lam = [a-power-(n-1-i) for i, a in enumerate(sorted(shifted, reverse=True))]
    h = complete(letters, lam[0]+n)
    rows = [[h[d-i+j] if d-i+j >= 0 else 0 for j in range(n)]
            for i, d in enumerate(lam)]
    return prod(letters)**power * determinant(rows)


def block(letters, shifted):
    return schur(letters, shifted)/schur([Q(1)]*len(letters), shifted)


def three_letter_hessian(p, q, x, u):
    """Exact log Hessian via GL3/GL2 branching instead of the alternant."""
    weights = [(r, a+b-r, p+2*q-3-a-b)
               for a in range(q-1, p+q-1)
               for b in range(q)
               for r in range(b, a+1)]
    terms = [(x**(j+k)*u**k, (j+k, k)) for i, j, k in weights]
    total = sum(c for c, _ in terms)
    mean = [sum(c*y[j] for c, y in terms)/total for j in range(2)]
    return [[sum(c*(y[i]-mean[i])*(y[j]-mean[j]) for c, y in terms)/total
             for j in range(2)] for i in range(2)]


def two_letters(n, labels):
    """Compare the exact confluence to a Jacobi-Trudi character."""
    shifted = [sum(labels[i:])+n-1-i for i in range(n)]
    m = n-2

    def B(u, der):
        return sum(j**der * u**j / prod(j-k for k in shifted if j != k)
                   for j in shifted)

    def ratio(t, s):
        top = B(t, 1)*B(s, 0)-B(t, 0)*B(s, 1)
        bottom = (t-s)*(t-1)**m*(s-1)**m
        return top/bottom/schur([t, s]+[Q(1)]*m, shifted)
    ref = ratio(Q(3), Q(2))
    for t, s in [(Q(4), Q(-2)), (Q(1, 3), Q(5, 2)), (Q(1, 9), Q(7))]:
        assert ratio(t, s) == ref


def laurent_det(letters, shifted):
    """Subset expansion of a raw alternant without using the block cuts."""
    partial = {0: {0: Q(1)}}
    for scalar, degree in letters:
        next_partial = {}
        for mask, polynomial in partial.items():
            for j, exponent in enumerate(shifted):
                if mask & (1 << j):
                    continue
                sign = (-1) ** (mask >> (j+1)).bit_count()
                coeff = sign * scalar**exponent
                dest = next_partial.setdefault(mask | (1 << j), {})
                for k, value in polynomial.items():
                    if value:
                        d = k+degree*exponent
                        dest[d] = dest.get(d, 0)+coeff*value
        partial = next_partial
    result, = partial.values()
    d = max(k for k, val in result.items() if val)
    return d, result[d]


def twisted(half_gaps, center):
    """Compare (1) with the full unexpanded character at independent angles."""
    b = len(half_gaps)
    n = 2*b+2
    assert center % 2 == 0 and b % 2 == 0
    # Translate the shifted exponents so their sum is zero.
    first = center//2
    high = [first+sum(half_gaps[i:]) for i in range(b)]
    shifted = high+[first, -first]+[-a for a in reversed(high)]
    # The central pair at equal parity requires a half-integral determinant
    # normalization. On the slice the product is -y^2, so its fixed phase
    # cancels out of the ratios below.
    gap = min(a-first for a in high if (a-first) % 2)
    changed = [a if a-first != gap else first for a in high]
    P = 2*sum(high)-b*(b+2)
    assert (b-1) % 2 and sum(2*a-2*first-gap for a in high
                             if a-first != gap) % 2

    def test(y, z, w):
        assert prod(z) == prod(w) == 1
        points = [(y, 0), (-y, 0)] + [(a, 1) for a in z]+[(a, -1) for a in w]
        d, val = laurent_det(points, shifted)
        j, div = laurent_det(points, list(reversed(range(n))))
        assert d-j == P-gap, (d-j, P-gap)
        actual = val/div*y**(n-1)
        inv = [1/a for a in w]
        expected = (y**gap * block(z, changed)*block(inv, high)
                    -y**-gap * block(z, high)*block(inv, changed))
        return actual/expected

    def angles(r):
        a = [Q(i+r) for i in range(b-1)]
        return a + [1/prod(a)]
    ref = test(Q(2), angles(2), angles(3))
    assert ref == test(Q(3), angles(5), angles(4))
    assert ref == test(Q(4), angles(3), angles(2))


def check():
    count = 0
    for labels in product((1, 2), repeat=4):
        two_letters(5, labels)
        count += 1
    two_letters(6, (2, 1, 3, 1, 4))
    for gaps, center in [([2, 3], 2), ([3, 2], 10),
                         ([3, 4, 2, 2], 6), ([2, 2, 3, 4], 8)]:
        twisted(gaps, center)
    assert determinant(three_letter_hessian(8, 2, Q(2), Q(-3, 2))) == Q(-18225, 10903552)
    for p, q in product(range(2, 11), repeat=2):
        assert determinant(three_letter_hessian(p, q, Q(2), Q(-3, 2))) != 0
    for m in range(3, 16):
        for k in range(m//2+1, m):
            for a, b in [(Q(3), Q(5)), (Q(7, 3), Q(7, 3)), (Q(8), Q(3))]:
                l = m-k
                r, s = -(a*k+b*l)/(a*l+b*k), Q(1)
                X = k*r+l*s
                Y = k/r+l/s
                assert a*r/X-b/(Y*r) == (a-b)/m == a*s/X-b/(Y*s)
                q = (a+b)/(k-l)
                assert a*r/X+b/(Y*r) == q
                assert a*s/X+b/(Y*s) == -q
                q0 = m*r*s*(a/X**2+b/(r*s*Y)**2)
                assert q0 <= -(a+b)/m
                assert (k*k-l*l)*q+q0 <= (m*m-1)*(a+b)/m
    print(f"Confluent identities for {count+1} strict weights passed.")
    print("All four twisted alternant tests passed, including nonadjacent swaps.")
    print("The three-letter zero-divisor Hessian is nonzero for 81 shifted pairs.")
    print("All two-valued angular stationary points checked through rank 14.")


if __name__ == "__main__":
    check()
