"""Full Weyl-sum controls for the F4 signed-plane argument.

Run sage -python tools/check_f4_joint_branch.py from borel.
These specialize all 1152 alternant terms directly before any
Levi grouping. The sign-pin tests use the first nonzero transverse
jet (not the rank-three sine formula). The vertex test uses generic
tail values without any confluence.
"""

from collections import defaultdict

from sage.all import ZZ, QQ, PolynomialRing, CartanMatrix, vector, matrix
from check_f4_unrestricted import orbit

C = CartanMatrix("F4")
R = PolynomialRing(ZZ, 'Y')
Y = R.gen()
unit_labels = (1, 1, 1, 1)


def jet(labels, axial):
    """List coefficients of the confluenced signed orbit sum."""
    rows = [defaultdict(int) for _ in range(5)]
    for (i, j, k, h), sign in orbit(labels):
        # Along tail log ray (4,2) the first nonzero jet is order 4.
        d = 4*i-2*j-2*k+3*h
        a, b = (h, i) if axial else (i, h)
        for order, row in enumerate(rows):
            row[a, b] += sign*d**order
    assert not any(v for row in rows[:4] for v in row.values())
    ans = defaultdict(lambda: R.zero())
    for (a, b), v in rows[-1].items():
        ans[a] += v*Y**b
    return {a: f for a, f in ans.items() if f}


def pin_order(f):
    assert f
    k = 0
    while not f(-1):
        f = f.derivative()
        k += 1
    return k


def first_layers(labels, t, u):
    """Pure z,w Taylor coefficients via the full alternants."""
    t, u = QQ(t), QQ(u)  # vector letters t^2, u^2

    def slices(shift):
        f = defaultdict(QQ)
        for (i, j, k, h), sign in orbit(shift):
            if i+h <= 1:
                f[h, i] += sign*t**(2*i-2*j+h)*u**(2*j-2*k+h)
        return f

    n, d = slices(labels), slices(unit_labels)
    top = n[0, 0]/d[0, 0]
    for k, expected in [((1, 0), (t+1/t)*(u+1/u)),
                        ((0, 1), 1+t**2+1/t**2+u**2+1/u**2)]:
        assert (n[k]-top*d[k])/d[0, 0] == top*expected

    # Also check that the subtracted full top monomial has
    # the powers specified in the note, and the remaining
    # vertex term is indeed the independent B2 alternant.
    a, b, h, k = C.inverse()*vector(ZZ, [i-1 for i in labels])
    # Above are simple coefficients. Convert to vector weights.
    v = (k/2, a-k/2, b-a-k/2, h-b-k/2)
    assert 2*v[0] == k and v[0]+v[1] == a

    def b2(x, y):
        return matrix(QQ, [[z**e-z**(-e) for e in (x, y)]
                           for z in (t, u)]).det()
    assert top*t**(2*v[2])*u**(2*v[3]) == (
        b2(2*v[2]+3, 2*v[3]+1)/b2(3, 1))


def main():
    tested = [(2, 2, 2, 2), (4, 2, 6, 8), (2, 2, 2, 3),
              (6, 2, 4, 5), (3, 3, 2, 2), (3, 5, 4, 6),
              (3, 2, 3, 2), (2, 4, 3, 3), (3, 3, 3, 3),
              (3, 2, 2, 3), (2, 3, 2, 2)]
    for labels in tested:
        first_layers(labels, 2, 3)
        first_layers(labels, 3, 5)
    print(len(tested), "full alternant vertex comparisons at two tails")
    for axial in (True, False):
        d = jet(unit_labels, axial)
        den = pin_order(d[0])
        assert den == (0 if axial else 1)
        for labels in tested:
            n = jet(labels, axial)
            m = pin_order(n[0])-den
            high = all(v % 2 == 0 for v in
                       (labels[:3] if axial else labels[2:]))
            assert m == (5 if axial else 4) if high else m <= 2
            # Full denominator jets retain their pin factor.
            assert all(pin_order(f) >= den for f in d.values())
            if high and axial and labels[3] % 2:
                p = labels[3]
                assert min(set(n)-{0}) == p and n[p](-1)
            elif high:
                assert all(pin_order(f) >= den+m for f in n.values())
            else:
                # Exact independent test of real multiplicity off -1.
                f, rem = n[0].quo_rem(d[0])
                assert not rem
                common = f.gcd(f.derivative()).gcd(f.derivative().derivative())
                assert common.change_ring(QQ).number_of_real_roots() == 0
        print("axial" if axial else "diagonal",
              "high pins, full persistence and first breaking terms passed")


if __name__ == "__main__":
    main()
