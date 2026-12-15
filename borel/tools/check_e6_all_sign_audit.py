"""Independent controls on E6 sign separation. Run with Python and SymPy.

All characters here are obtained via Demazure operators for a reduced
word. The exceptional comparison uses one wall value and a finite
resultant. No other repository modules or data files are imported.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
import sympy as s


I = s.eye(6)
M = 2 * I
for i, j in ((1, 3), (2, 4), (3, 4), (4, 5), (5, 6)):
    M[i-1, j-1] = M[j-1, i-1] = -1
MN = [tuple(int(x) for x in row) for row in M.tolist()]
T = 3 * M.inv()
ENDS = [tuple(int(x) for x in T.row(i)) for i in (0, 5)]
J = range(1, 5)
A, B, C = s.symbols("A B C")


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def shift(w, i, j):
    return tuple(a-j*b for a, b in zip(w, MN[i]))


def word(nodes):
    w, result = (1,)*6, []
    while any(w[i] > 0 for i in nodes):
        i = next(i for i in nodes if w[i] > 0)
        result.append(i)
        w = shift(w, i, w[i])
    assert all(w[i] == -1 for i in nodes)
    return result


@lru_cache(None)
def character(lam):
    weights = {lam: 1}
    for i in word(range(6)):
        row = Counter()
        for w, k in weights.items():
            r = w[i]
            for j in range(min(0, r+1), max(0, r+1)):
                row[shift(w, i, j)] += k if r >= 0 else -k
        assert min(row.values()) >= 0
        weights = {w: k for w, k in row.items() if k}
    assert all(weights[shift(w, i, w[i])] == k for w, k in weights.items()
               for i in range(6))
    return weights


def frame():
    # The longest elements of the two D5 groups act by the two A2
    # reflections modulo D4. Work on the root basis for this test.
    assert len(word(range(6))) == 36 and len(word(J)) == 12
    for n, a in [(0, [[-1, 1], [0, 1]]), (5, [[1, 0], [1, -1]])]:
        w = I
        for i in word([*J, n]):
            w = (I - I[:, i]*M[i, :])*w
        assert w[[0, 5], list(J)] == s.zeros(2, 4)
        assert w[[0, 5], [0, 5]] == s.Matrix(a)
    # The two end roots project to the two spin weights up to sign.
    # The subgroup of even changes gives vectors  +-e_i +-e_j
    # as differences on those weights. Check all 24 D4 roots.
    R = s.Matrix([[1, 0, 0, 0], [-1, 0, 1, 0],
                  [0, 1, -1, 1], [0, -1, 0, 1]])
    assert R.T*R == M[list(J), list(J)]
    weights = [R.T.inv()*M[list(J), j] for j in (0, 5)]
    assert all(abs(x) == s.Rational(1, 2) for w in weights for x in w)
    signs = [s.diag(*e) for e in product((-1, 1), repeat=4) if s.prod(e) == 1]
    roots = {tuple(g*w-f*w) for w in weights for f in signs for g in signs
             if (g*w-f*w).dot(g*w-f*w) == 2}
    assert len(roots) == 24
    assert all(tuple(R[:, i]) in roots for i in range(4))
    assert M.det() == 3 and (R.T*R).det() == 4
    assert 2*T[[0, 5], [0, 5]].inv()*3 == s.Matrix([[2, -1], [-1, 2]])
    # Inversion roots in the reduced word give all first layers and
    # the mixed extra layer. Test every D4 simple coroot on each.
    layers = {}
    w = I
    for i in word(range(6)):
        root = w[:, i]
        layers.setdefault((root[0], root[5]), []).append(tuple(root))
        w = w*(I-I[:, i]*M[i, :])
    assert {k: len(set(v)) for k, v in layers.items()} == {
        (0, 0): 12, (1, 0): 8, (0, 1): 8, (1, 1): 8}
    for j in J:
        for edge in ((1, 0), (0, 1), (1, 1)):
            a = [dot(MN[j], t) for t in layers[edge]]
            assert sum(a) == 0 and sum(x*x for x in a) == 4
            assert sum((x+y)**2 for i, x in enumerate(a) for y in a[i:]) == 40
    # Spin parity and balanced-height parity, as linear forms.
    assert [x % 2 for x in ENDS[0]] == [0, 1, 1, 0, 0, 0]
    assert [x % 2 for x in ENDS[1]] == [0, 1, 0, 0, 1, 0]
    assert (T[0, :] - T[-1, :]) == s.Matrix([[2, 0, 1, 0, -1, -2]])
    assert (T[0, :] + T[-1, :])/3 == s.Matrix([[2, 2, 3, 4, 3, 2]])
    print("Both projected reflections, 24 D4 roots, spin and height parity")


def plane(w):
    return tuple(dot(row, w) for row in ENDS)


def layers(lam, triangle=False):
    x, y = plane(lam)
    n, m = Counter(), Counter()
    for w, k in character(lam).items():
        i, j = plane(w)
        assert (x-i) % 3 == (y-j) % 3 == 0
        a, b = (x-i)//3, (y-j)//3
        if triangle:
            a -= b
        assert min(a, b) >= 0
        n[a, b] += k
        m[a, b] += k*w[1]**2
    return n, m


def scalar(lam):
    n, m = layers(lam)
    c = s.Rational(sum(m.values()), 2)
    assert c > 0
    a, b = plane(lam)
    return (n[0, 0]/c)**3 * s.Rational(n[1, 0], n[0, 0])**a * (
        s.Rational(n[0, 1], n[0, 0])**b)


def corners():
    for d in (2, 3):
        for bal in (0, 1):
            n, m = layers((d, 0, 0, 0, 0, d*bal), not bal)
            assert [(n[i], m[i]) for i in
                    [(0, 0), (0, 1), (1, 0), (0, 2), (2, 0), (1, 1)]] == [
                        (1, 0), (8, 4), (8, 4), (36, 40), (36, 40),
                        (64+8*bal, 64+4*bal)]
    # Height-four corner collision with the 650. Bound every label by
    # two using positivity of the height row.
    vals = {w: scalar(w) for w in product(range(3), repeat=6)
            if plane(w) == (6, 6)}
    assert vals == {
        (1, 0, 0, 0, 0, 1): s.Rational(1024, 75)**3,
        (0, 2, 0, 0, 0, 0): s.Rational(7168, 50625)**3,
        (0, 0, 0, 1, 0, 0): s.Rational(32768, 77175)**3,
    }
    # Real obstruction to a scalar-only comparison for arbitrary pairs.
    a, b = (1, 0, 0, 0, 2, 0), (0, 0, 2, 0, 0, 1)
    assert plane(a) == plane(b) == (12, 12) and scalar(a) == scalar(b)
    D = M[list(J), list(J)].inv()
    heights = []
    for w in (a, b):
        retained = [z for z in character(w) if plane(z) == plane(w)]
        heights.append(max(dot(D[-1, :], z[1:5]) for z in retained))
    assert heights == [2, 1]
    print("Balanced/triangular jets, three scalar values and a distinct tied pair")


def restriction(lam, degree, multiplicity=lambda w: 1):
    count = Counter()
    for w, k in character(lam).items():
        i, j = plane(w)
        e = i+degree, j-i+degree, degree-j
        assert min(e) >= 0 and all(t % 3 == 0 for t in e)
        count[tuple(t//3 for t in e)] += k*multiplicity(w)
    return sum(k*A**a*B**b*C**c for (a, b, c), k in count.items())


def loggrad(f):
    return (s.expand(A*f.diff(A)-C*f.diff(C)), s.expand(B*f.diff(B)-C*f.diff(C)))


def planar(f):
    a, b = loggrad(f)
    return a, b, s.expand(loggrad(a)[0]*loggrad(b)[1]-loggrad(a)[1]**2)


def wall27():
    w = (1, 0, 0, 0, 0, 0)
    f = restriction(w, 2)
    assert sum(character(w).values()) == 27
    assert sum(k*z[1]**2 for z, k in character(w).items()) == 2*6
    assert character(w[::-1]) == {tuple(-i for i in z): k
                                 for z, k in character(w).items()}
    H = A*B+A*C+B*C
    D = 2*(A+B+C)**2-3*H
    U, V, det = planar(f)
    assert s.expand(f - (A+B+C)**2 - 6*H) == 0
    assert restriction(w, 2, lambda z: z[1]**2) == 4*H
    assert s.expand(det-16*D*H) == 0
    assert s.expand(V-2*(B-C)*(4*A+B+C)) == 0
    x = (-1+3*s.I)/2
    sample = {A: x, B: 1, C: 1}
    assert s.expand(D.subs(sample)) == V.subs(sample) == 0
    assert s.expand(D.diff(A).subs(sample)) != 0
    assert s.expand((V.diff(B)-V.diff(C)).subs(sample)) != 0
    assert s.expand_complex((U**3/(A*B*C)**2).subs(sample)) == -1458-2916*s.I
    # The other wall component has B+C=-4 when A=1.
    for P, condition in ((H, B*C-4), (D, -3*(B*C-10))):
        assert s.expand((P-condition).subs({A: 1, C: -4-B})) == 0
    assert s.rem(U.subs({A: 1, C: -4-B}), B**2+4*B+10, B) == -90
    print("27 wall value, invertible transverse moment and nonradial tangent")


def wall650():
    w = (1, 0, 0, 0, 0, 1)
    assert sum(character(w).values()) == 650
    assert sum(k*z[1]**2 for z, k in character(w).items()) == 2*300
    g = restriction(w, 6)
    h, t, p = A+B+C, A*B+A*C+B*C, A*B*C
    assert s.expand(g - (h*h+6*t)*(t*t+6*h*p) + 8*h*t*p + 7*p*p) == 0
    U, V, det = planar(g)
    wall = {B: 1, C: 1}
    assert s.expand(U.subs(wall)-30*(A**2-1)*(A**2+8*A+1)) == 0
    assert s.expand(det.subs(wall) - 720*(A**4+4*A**3+4*A+1)
                    * (A**4+36*A**3+76*A**2+36*A+1)) == 0
    u, v = s.symbols("u v")

    def sym(poly):
        p, rest, terms = s.symmetrize(poly.subs(A, 1), B, C, formal=True)
        assert rest == 0
        return s.expand(p.subs({terms[0][0]: u, terms[1][0]: v}))

    P = sym(s.cancel(V/(B-C)))
    Q = sym(det)
    L = sym(U-V/2)
    assert s.expand(L + 3*(u*u+6*v)*(v-1)*(4*u+v+1)) == 0
    assert s.LC(P, u) == 4 and s.LC(Q, u) == 288*(v+1)
    R = s.resultant(P, Q, u)

    def rec(*a):
        return s.Poly.from_list([*a, *a[:-1][::-1]], v).as_expr()

    f4 = rec(1, -1144, 3186)
    f6 = rec(1, 258, -651, 884)
    f10 = rec(17, -17194, -78373, -912752, -5453156, 17724916)
    assert s.expand(R-34398535680*v**2*f4*f6*f10) == 0
    assert s.Poly(R/v**2, v).is_sqf
    assert f4.subs(v, 0) > 0 > f4.subs(v, s.Rational(1, 10)) and f4.subs(v, 1) > 0
    for p, prime in ((f6, 7), (f10, 13)):
        assert p.subs(v, -1) < 0 < p.subs(v, 0)
        assert s.Poly(p, v, modulus=prime).is_irreducible
    print("650 wall resultant, 20 simple nonzero roots and real field embeddings")

    # Test the compact maximum directly by substituting the axial
    # parameter and differentiating Laurent polynomials.
    z, x = s.symbols("z x")
    orbit = {A: z, B: 1, C: 1/z}
    t = (z+1/z)/2
    P = 8*(x+4)*(2*x+1)*(2*x+3)
    axial = restriction(w, 6).subs(orbit)
    assert s.expand(z*axial.diff(z) - (z-1/z)*P.subs(x, t)) == 0
    assert s.expand(x*P-(1-x*x)*P.diff(x) -
                    8*(2*x*x+8*x+5)*(8*x*x+4*x-7)) == 0
    for k, moment in [
        (lambda w: w[1]**2, 8*(4*t+1)*(2*t*t+8*t+5)),
        (lambda w: s.Rational(plane(w)[0]-plane(w)[1], 3)**2,
         16*(4*t+1)*(2*t*t+3))]:
        assert s.expand(restriction(w, 6, k).subs(orbit)-moment) == 0
    print("650 axial derivative and both transverse moments")


def edge_obstructions():
    L, z, h = s.symbols("L z h")

    def data(m, h):
        # At a tie of u^m and x^h u, set z=x^h W/(u^(m-1) V).
        # Remove V and the appropriate power of u in each derivative.
        C = [L+(L-h)*z, m+z]
        H = s.Matrix([[L**2+(L-h)**2*z, m*L+(L-h)*z],
                      [m*L+(L-h)*z, m*(m-1)]])
        return C, H

    for m in (2, 3, 8):
        _, H = data(m, h)
        assert s.expand(H.det().subs(z, 0)) == -m*L**2
    _, H = data(3, 1)
    assert s.expand(H.det()+((L-1)*z+3)**2+3*L**2-9) == 0
    assert s.factor(s.resultant(H[0, 0], H[0, 1], z)
                    - L*(L-1)*(2*L-3)) == 0
    C, H = data(8, h)
    assert s.expand(s.resultant(H[0, 1], C[0], z)+7*L*(L-h)) == 0
    assert C[0].subs(z, -8) == 8*h-7*L
    # For omitted label even and retained labels odd 3L is even.
    assert all(sum(e[1:5])+e[0]+e[5] == 24 for e in ENDS)
    assert all((sum(e)-e[i]) % 2 == 0 for i, e in zip((0, 5), ENDS))
    # Verify the signed pin determinant by clearing the Vandermonde.
    a = s.symbols("a:5")
    mat = s.Matrix([[v**i for v in a] for i in (0, 1, 2, 4, 6)])
    vand = s.prod(a[j]-a[i] for j in range(5) for i in range(j))
    p = sum(a)**3 - sum(x**3 for x in a)
    assert s.expand(3*mat.det(method="berkowitz")-p*vand) == 0
    for v in product((1, 5, 9, 13), repeat=5):
        assert (sum(v)**3 - sum(x**3 for x in v)) % 16 == 8
    print("Double, hypothetical triple and deformed pin balances, D5 pin determinant")


if __name__ == "__main__":
    frame()
    edge_obstructions()
    corners()
    wall27()
    wall650()
