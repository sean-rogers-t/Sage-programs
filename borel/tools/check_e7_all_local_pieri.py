"""Independent Pieri and Casimir checks for E7_ALL_LOCAL.md, section 16."""
from itertools import product
import sympy as sp


def tableaux(shape):
    """Gelfand--Tsetlin branching, with multiplicity."""
    if len(shape) == 1:
        yield shape
        return
    for row in product(*(range(lo, hi + 1) for hi, lo in zip(shape, shape[1:]))):
        for nu in tableaux(row):
            yield nu + (sum(shape) - sum(row),)


def samples():
    # Test the trace formulas before imposing flatness, including collisions.
    for a, b, xs in [(1, 1, (2, 3, 4, 5, 7)), (2, 1, (2, 2, -3, -3, 1)),
                     (1, 3, (-3, -3, 4, 4, 1)), (3, 2, (1, 1, 1, 1, 1))]:
        A = a + b
        mu = (A, A, b, b, 0)
        powers = lambda nu: sp.prod(sp.Integer(x)**t for x, t in zip(xs, nu))
        vals = [(nu, powers(nu)) for nu in tableaux(mu)]
        H = sum(c for nu, c in vals)
        assert H
        first = [sum(nu[i]*c for nu, c in vals) for i in range(5)]
        diag = [sum(nu[i]**2*c for nu, c in vals) for i in range(5)]
        for i in range(5):
            for j in range(5):
                if i == j:
                    continue
                if xs[i] == xs[j]:
                    diag[i] += sum(nu[i]*(nu[i]-nu[j])*c for nu, c in vals)
                else:
                    diag[i] += xs[j]*(first[i]-first[j])/(xs[i]-xs[j])
        assert sum(diag) == H*sum(t*(t+4-2*i) for i, t in enumerate(mu))
        shifted = sum(powers(nu) for nu in tableaux((A+1,) + mu[1:]))
        assert (a+2)*(A+4)*shifted == sum(
            xs[i]*(diag[i]+(6-b)*first[i]-4*(b-2)*H) for i in range(5))
    print("Unrestricted trace identities checked at four exact character values")


def elimination():
    a, b, t = sp.symbols("a b t")
    A = a+b
    D = (a+2)*(A+4)
    assert sp.expand(D - 2*(b+4) - a*(A+6)) == 0
    assert sp.expand(D + 4*(b-2) - A*(a+6)) == 0
    L = a*(A+6)*t + 6*b
    y = (t-1)/2
    x = y + (1-y)*L/(4*b)
    B = a*a*(A+2)*(A+6)*t*t + 4*a*b*(A+4)*t - 4*b*(4*a+3*b)
    C = 2*a*y/(x-y)+A/(x-1)+b/(y-1)
    assert sp.cancel((y-1)*L*(L-4*b)*C - b*B) == 0
    assert sp.cancel(B.subs(t, -6*b/(a*(A+6))) + 16*b*(a+6)*A/(A+6)) == 0
    assert sp.cancel(B.subs(t, -6/a) - 4*(a+6)*(9*a+8*b+18)) == 0
    assert all(c > 0 for c in sp.Poly(B.subs({t:3, a:a+1, b:b+1}), a, b).coeffs())
    for j in (2, 4):
        m = j+2
        F = (1-x**m)*y**m*(y-1) - (1-y**m)*x**m*(x-1)
        G = sp.cancel(F.subs(a, j)).as_numer_denom()[0]
        R = sp.Poly(sp.resultant(B.subs(a, j), G, t), b)
        assert not R.is_zero
        roots = R.ground_roots()
        assert set(roots) == {0, -j, -j-6}
        print("Collinearity resultant", j, R.degree(), roots)


def rectangles():
    lists = [(2, 0, 10, 0), (0, 0, 24, 0), (2, 4, 0, 8), (0, 8, 0, 4)]
    normalized = []
    for labels in lists:
        row = [sum(labels[i:]) for i in range(5)]
        offset = sp.Rational(2-sum(row), 5)
        normalized.append(tuple(x+offset for x in row))
    assert normalized == [(6, 4, 4, -6, -6), (10, 10, 10, -14, -14),
                          (6, 4, 0, 0, -8), (6, 6, -2, -2, -6)]
    d, y, z = sp.symbols("d y z")
    for a, b, c, expected, roots in [
        (4, -6, 6, (6*d*y-6*d-2*y-3)*(7*d*y-7*d-7*y-3),
         [((6*d+3)/(6*d-2), (6*d+3)/(6*d+2)),
          ((7*d+3)/(7*d-7), d/(d-1))]),
        (6, -2, -6, (3*d*y-3*d-3*y-1)*(5*d*y-5*d-3*y-5),
         [((3*d+1)/(3*d-3), (3*d+1)/(3*d-1)),
          ((5*d+5)/(5*d-3), 5*d/(5*d-3))]),
    ]:
        P = (d+3)*a - d*a*a - 2*(a-b)/(1-y) - (a-c)/(1-z)
        Q = (d+3)*b - d*b*b - 2*(b-a)*y/(y-1) - (b-c)*y/(y-z)
        L, M = [sp.cancel(f).as_numer_denom()[0] for f in (P, Q)]
        res = sp.cancel(sp.resultant(L, M, z)/expected)
        assert res == 12*(y-1)
        for Y, Z in roots:
            assert sp.factor(P.subs({y:Y, z:Z})) == 0
            assert sp.factor(Q.subs({y:Y, z:Z})) == 0
    print("Rectangle moment ratios and all three-value positions checked")

if __name__ == "__main__":
    samples()
    elimination()
    rectangles()
