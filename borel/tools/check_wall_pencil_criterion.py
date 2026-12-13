"""Exact control for the two-layer criterion. No root-data assertion."""
import sympy as S


def main():
    z, b, c = S.symbols("z b c")
    G = S.diag(1, 1, 0)
    A = S.diag(1, 2, 1)
    B = S.Matrix([[0, 1, 1], [1, 0, 0], [1, 0, 1]])
    H = (z*G + b*A + c*B).det().expand()
    assert H.coeff(z, 2) == b+c
    assert H.coeff(z).subs(b, -c) == -c**2
    for x, y in [(b,c), (c,b)]:
        f = H.subs({x:0, y:1})
        assert S.degree(f,z) == 2 and S.discriminant(f,z) != 0
    D = S.discriminant(H.subs(c,1),z)
    assert D == b**4+2*b**3+7*b**2+10*b+5
    assert S.discriminant(D,b) == 16640
    partials = [H.diff(x) for x in (z,b,c)]
    for x, y, w in [(z,b,c),(b,z,c),(c,b,z)]:
        assert list(S.groebner([f.subs(x,1) for f in partials], y,w, domain=S.QQ)) == [1]
    print("Two-layer linear algebra control passed")


if __name__ == "__main__":
    main()
