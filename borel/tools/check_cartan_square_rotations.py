"""Exact examples for CARTAN_SQUARE_ROTATIONS.md. Run with Python and SymPy."""
import sympy as s
from itertools import product


def projection():
    t = s.Symbol("t")
    for k in range(1, 8):
        for a, b in [(2, 3), (-7, 2)]:
            v = (a, b, -a - b)
            p = [s.Rational(1, 3) + t * x for x in v]
            h = s.prod(p) ** k
            for c in (None, 2, 5):
                f = t - h if c is None else t - 1 + c * h
                f = s.Poly(f, t)
                assert f.degree() == 3 * k and f.is_sqf
                if c is not None:
                    assert f.eval(0) != 0
                # Compute the norm as determinant of multiplication in the
                # quotient algebra, without substituting the distinguished roots.
                q = f.monic().all_coeffs()
                M = s.zeros(3 * k)
                for j in range(3 * k - 1):
                    M[j + 1, j] = 1
                M[:, 3 * k - 1] = s.Matrix([-z for z in q[:0:-1]])
                norms = [(s.eye(3 * k) / 3 + x * M).det() for x in v]
                for i in (0, 1):
                    want = s.Rational(v[i], v[2]) ** (3 * k - 1)
                    if c is not None:
                        want *= s.Rational(1 + 3 * v[i], 1 + 3 * v[2])
                    assert norms[i] / norms[2] == want
    print("Both norm calculations passed.")


def angular():
    x, y = s.symbols("x y")
    f = s.prod(z**2 + z + 1 for z in (x, y, x * y))

    a, b = s.symbols("a b")
    p = x * s.diff(f, x) - a * f
    q = y * s.diff(f, y) - b * f
    # Entire boundary x=0 or x^3=1 contributes no allowed solution generically.
    assert s.monic(s.gcd(p.subs(x, 1), q.subs(x, 1)), y) == y * y + y + 1
    boundary = 9 * x**4 * (x - 1) ** 2 * (x * x + x + 1) ** 6
    d = s.Poly(s.cancel(s.resultant(p, q, y) / boundary), x)
    assert d.degree() == 10
    # One specialization certifies squarefreeness and unique simple lifts
    # persist generically. Hence all ten roots and no others contribute.
    ev = {a: 2, b: 7}
    R = s.Poly(d.as_expr().subs(ev), x, domain=s.QQ)
    assert R.degree() == 10 and R.is_sqf
    P, Q = p.subs(ev), q.subs(ev)
    L = next(z for z in s.subresultants(P, Q, y) if s.degree(z, y) == 1)
    top = -L.subs(y, 0)
    bot = s.diff(L, y)

    def mod(g):
        return s.Poly(g, x, domain=s.QQ).rem(R)

    Y = (mod(top) * mod(bot).invert(R)).rem(R)

    def lift(g):
        return sum(mod(b) * Y**i for (i,), b in s.Poly(g, y).terms()).rem(R)

    assert lift(P).is_zero and lift(Q).is_zero
    J = s.diff(P, x) * s.diff(Q, y) - s.diff(P, y) * s.diff(Q, x)
    assert lift(J * f * x * y).gcd(R).degree() == 0
    print("A2 angular degree ten passed.")


def signed():
    # Type A2, twice the defining highest weight. At any signed letters
    # 2 h2 = sum x_i^2 + (sum x_i)^2. Yet strict convexity can fail.
    a, b, c, t = s.symbols("a b c t")
    f = a * a + b * b + c * c + a * b + a * c + b * c
    assert s.expand(2 * f - (a + b + c) ** 2 - a * a - b * b - c * c) == 0
    # Preserve product one on the split SL3 torus.
    q = f.subs({a: 16, b: -s.exp(t) / 4, c: -s.exp(-t) / 4})
    assert q.diff(t, 2).subs(t, 0) < 0
    print("Positive trace and nonconvex signed chamber passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    projection()
    angular()
    signed()
