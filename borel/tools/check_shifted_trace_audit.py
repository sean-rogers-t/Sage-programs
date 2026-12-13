"""Independent controls for SHIFTED_TRACE_AUDIT.md. Python 3 with SymPy."""

from itertools import product

import sympy as s


def rank_one():
    t, y, z, c = s.symbols("t y z c")
    walls = set()
    critical = s.Integer(1)
    for m in range(1, 5):
        # Effective coordinate t for highest weight 2m.
        chi = sum(t**j for j in range(-m,m+1))
        F = t * chi.diff(t)
        a = (t*F.diff(t)).subs(t, 1)
        original = s.Poly((t**m * (F - a*y)).expand(), t)
        shifted = s.Poly((t**m * (F - a*y*(chi-c))).expand(), t)
        assert original.TC() == -original.LC()
        assert s.cancel(shifted.TC()/shifted.LC() + (m+a*y)/(m-a*y)) == 0
        D = s.resultant(original.as_expr(), (t**m * (z-chi)).expand(), t)
        D = s.Poly(D, y,z).monic()  # renormalize instead in z below
        Dz = s.Poly(D.as_expr(),z).LC()
        top = sum(coef*y**i*z**j for (i,j),coef in D.terms() if i+j==2*m)/Dz
        assert s.expand(top - (z**2-(a*y/m)**2)**m) == 0
        walls.update([m/a,-m/a])
        # A simultaneous center check via simple ramification, independently
        # of plane duality. For c=37 the cleared equations have distinct
        # critical values, all away from every finite wall in this list.
        disc = s.discriminant(shifted.as_expr().subs(c,37), t)
        assert s.degree(disc,y) == 4*m-2
        critical *= disc
    assert len(walls) == 8
    assert s.degree(s.gcd(critical,critical.diff(y)),y) == 0
    assert all(critical.subs(y,w) != 0 for w in walls)
    print("A1, labels 2,4,6,8: norm slopes, shifted products and a common center checked")


def determinant_norms(n, target, c):
    # Standard B_n vector. Put x_i=t_i+1/t_i and u=chi-c.
    x = s.symbols(f"x0:{n}")
    u = sum(x)+1-c
    eq = [xi**2-4-4*yi**2*u**2 for xi,yi in zip(x,target)]
    basis = s.groebner(eq,*x,domain=s.QQ)
    assert basis.is_zero_dimensional
    lm = [p.LM().exponents for p in basis.polys]
    seen = set()
    todo = [(0,)*n]
    while todo:
        m = todo.pop()
        if m in seen or any(all(i>=j for i,j in zip(m,l)) for l in lm):
            continue
        seen.add(m)
        todo.extend(tuple(a+int(i==j) for i,a in enumerate(m)) for j in range(n))
    exps = sorted(seen)
    assert len(exps) == 2**n
    mons = [s.prod(xi**a for xi,a in zip(x,e)) for e in exps]

    def norm(v):
        cols = [s.Poly(basis.reduce((v*m).expand())[1], *x) for m in mons]
        return s.Matrix([[p.coeff_monomial(m) for p in cols] for m in mons]).det()

    assert norm(u) != 0
    return [norm((xi+2*yi*u)/2) for xi,yi in zip(x,target)]


def vector_cases():
    for n in [1,2,3]:
        delta = (-1)**(2**(n-1))
        for k in [0,1]:
            target = [s.Rational(2**i+k,29) for i in range(n)]
            expected = [delta] * n
            for signs in product([-1,1],repeat=n):
                wall = 1-2*sum(e*y for e,y in zip(signs,target))
                for i,e in enumerate(signs):
                    expected[i] *= wall**(-e)
            for c in [17,23]:
                assert determinant_norms(n,target,c) == expected
        print(f"B{n} vector: actual quotient-algebra products agree at two centers and two targets")


if __name__ == "__main__":
    rank_one()
    vector_cases()
