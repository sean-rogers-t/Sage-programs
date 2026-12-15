"""Exact checks supporting F4_SINGLE_RAYS.md.  Run with Python 3 and SymPy."""
from itertools import product, combinations
from math import comb
import sympy as s


def outer_faces():
    # Doubled weights. Recover facets by supporting hyperplanes through
    # a vertex and three neighbors on a candidate plane. Use integer
    # determinant minors for the normal, independently of Weyl numbering.
    roots = [x for x in product(range(-2, 3), repeat=4)
             if sum(a*a for a in x) in (4, 8)
             and len({a % 2 for a in x}) == 1]
    assert len(roots) == 48

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    def det3(u, v, w):
        return (u[0]*(v[1]*w[2]-v[2]*w[1]) +
                u[1]*(v[2]*w[0]-v[0]*w[2]) +
                u[2]*(v[0]*w[1]-v[1]*w[0]))

    def normal(base, triple):
        M = [tuple(a-b for a, b in zip(v, base)) for v in triple]
        return tuple((-1)**j * det3(*(row[:j]+row[j+1:] for row in M))
                     for j in range(4))

    simple = [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1),
              tuple(s.Rational(a, 2) for a in (1, -1, -1, -1))]
    for i, sq, u, axis in (
        (1, 8, (2, 0, 0, 0), (0, 1, 0, 0)),
        (4, 4, (1, 1, 0, 0), (1, -1, 0, 0)),
    ):
        verts = tuple(v for v in roots if dot(v, v) == sq)
        assert len(verts) == 24
        fs = set()
        for q in combinations(verts, 4):
            n = normal(q[0], q[1:])
            if not any(n):
                continue
            c = dot(n, q[0])
            if c < 0:
                n = tuple(-a for a in n)
                c = -c
            if c and all(dot(n, v) <= c for v in verts):
                fs.add(frozenset(v for v in verts if dot(n, v) == c))
        assert len(fs) == 24 and {len(f) for f in fs} == {6}
        pairs = {a & b for a, b in combinations(fs, 2)}
        assert {len(t) for t in pairs} == {0, 1, 3}
        triangles = {t for t in pairs if len(t) == 3}
        assert len(triangles) == 96
        assert all(dot(a, b)*2 == sq for t in triangles
                   for a, b in combinations(t, 2))
        assert [dot(u, r) for r in simple] == (
            [0, 0, 0, 1] if i == 1 else [1, 0, 0, 0])
        h = max(dot(u, v) for v in verts)
        assert h == (4 if i == 1 else 2)
        F = frozenset(v for v in verts if dot(u, v) == h)
        assert F in fs
        axes = [tuple(6*b-sum(v[j] for v in F)
                      for j, b in enumerate(a)) for a in F]
        assert any(all(a[j]*dot(axis, axis) == axis[j]*dot(a, axis)
                       for j in range(4)) for a in axes)
        for v in verts:
            if dot(v, u) == 0:
                assert sum(bool(dot(v, a)) for a in axes) == 4
            elif i == 1:
                assert sum(bool(dot(v, a)) for a in axes) == 2
        print(f"node {i} | {len(fs)} facets | {len(triangles)} triangles"
              f" | height {h//2} | angular axis test passed")


def outer_angular():
    # Direct log differentiation before restricting to equal letters.
    a, b, c, t = s.symbols("a b c t")
    for node in (1, 4):
        letters = (a, b, c)
        if node == 1:
            X, Y, Z = (v + 1/v for v in letters)
            P = X*Y*Z+X+Y+Z
            denom = 1
            condition = 3*t**4-t**2+3
        else:
            P = s.prod(v+1/v for v in letters)
            denom = 2  # letter is the square root of the vector letter
            condition = 3*t**4-2*t**2+3
        D = lambda p, x: x*s.diff(p, x)/denom
        H = s.Matrix([[D(D(P, i), j) for i in letters]
                      for j in letters]).subs({a:t, b:t, c:t})
        H = H.applyfunc(s.factor)
        E = s.Matrix([1]*3)
        M = H.applyfunc(lambda f: s.factor(D(f, t)))
        A = s.Matrix([1, -1, 0])

        def unit(f):
            return all(s.gcd(v, condition) == 1
                       for v in s.cancel(f).as_numer_denom())
        assert all(s.rem(s.cancel(f).as_numer_denom()[0], condition, t) == 0
                   for f in H*E)
        assert unit((A.T*H*A)[0]) and unit((E.T*M*E)[0])
        assert unit(M.det())
        print(f"node {node} | diagonal kernel, transverse fold,"
              " invertible normal variation")


def signed_rows():
    x, y, z, t = s.symbols("x y z t")
    m = s.symbols("m", integer=True, positive=True)
    U = 1/(1-x*t+t*t)
    X = (x, y, z)
    R = s.prod(1/(1-u*t+t*t) for u in X)
    E = lambda f: t*s.diff(f, t)
    for b, c, j in ((1, -3*x, 2), (1+t, -2*(x+1), 1)):
        p = b*U
        dd = sum(p.subs(x, u)/s.prod(u-v for v in X if v != u) for u in X)
        assert s.cancel(dd-b*t**2*R) == 0
        assert s.cancel((4-x*x)*s.diff(p, x, 2)+c*s.diff(p, x)+
                        E(E(p))+j*E(p)) == 0
        # At x=2 the derivative is b t/(1-t)^4, giving the claimed
        # formulas by the binomial theorem.
        assert s.cancel(s.diff(p, x).subs(x, 2)-b*t/(1-t)**4) == 0
        val = m*(m+1)*(m+2)/6
        if j == 1:
            val += m*(m-1)*(m+1)/6
        assert s.expand(val-m*(m+1)*((m+2) if j == 2 else (2*m+1))/6) == 0
    G = s.prod(1/(1-u*t) for u in X)
    assert s.cancel(sum(s.diff(G, u) for u in X)-t*(E(G)+3*G)) == 0
    assert s.cancel(s.diff(G, x)-t*(G+x*s.diff(G, x))) == 0
    assert s.cancel((x-y)*s.diff(G, x, y)-s.diff(G, x)+s.diff(G, y)) == 0
    # Two top layers as generating functions, arbitrary d.
    e = s.symbols("e")
    rs = lambda v: (1-v*t)*(1-t/v)
    g = (1+t)/(rs(x)*rs(y)*rs(z))
    g0 = g.subs({y:1/e, z:z/e, t:t*e}, simultaneous=True)
    g1 = g0.subs(x, x/e)
    for h, h0, h1 in ((g0, 1/(1-t)/(1-z*t), t*(x+1/x+1)),
                      (g1, G.subs(y, 1), t)):
        assert s.cancel(h.subs(e, 0)-h0) == 0
        assert s.cancel(s.diff(h, e).subs(e, 0)-h0*h1) == 0
    print("signed rows | all-degree differential, simplex and layer identities")


def angular_folds():
    x, y, z, X = s.symbols("x y z X")
    V = [a+1/a for a in (x, y, z)]
    P = s.prod(V)+sum(V)
    difference = x*s.diff(P, x)-y*s.diff(P, y)
    assert s.cancel(x*y*z*difference-(x-y)*
                    (2*x+2*y+z+2*z*z*(x+y)+x*y*z)) == 0
    # Sym^2 f = (f(x)^2+f(x^2))/2 on a common diagonal.
    C = lambda u: u**3+3*u
    Csq, Bsq = C(X)**2, (X+2)**3
    Q_C1 = 1+((3*X)**2+3*(X**2-2))/2
    Q_C2 = 1+(Csq+C(X**2-2))/2
    Q_B1 = 2+3*X
    Q_B2 = 1+3*X+(Bsq+X**3)/2
    for sq, val, changes, expected in (
        (Csq, s.sqrt(s.Rational(7, 3)), (Q_C1, Q_C2),
         (s.Rational(9, 40), s.Rational(17, 16))),
        (Bsq, s.Rational(2, 3), (Q_B1, Q_B2),
         (s.Rational(9, 32), s.Rational(43, 32)))):
        ratios = [s.simplify((2*s.diff(f, X)/s.diff(sq, X)).subs(X, val))
                  for f in changes]
        assert tuple(ratios) == expected
        assert ratios[0] != s.Rational(1, 4) and ratios[1] > 1
        print("outer angular velocities", ratios)



def direct_width():
    """Full-width certificates from the Freudenthal recursion.

    This recomputes the two interior fundamental characters without
    using decompositions of exterior squares or any tables of weights.
    All vectors in the F4 case are simple-root coordinates.
    """
    from itertools import permutations
    simple = s.Matrix([(0, 1, -1, 0), (0, 0, 1, -1),
                       (0, 0, 0, 1), (1, -1, -1, -1)])
    simple[3, :] /= 2
    gram = 2*simple*simple.T
    G = tuple(tuple(int(x) for x in row) for row in gram.tolist())
    cartan = s.Matrix(4, 4, lambda i, j: 2*gram[i, j]/gram[i, i])
    C = tuple(tuple(int(x) for x in row) for row in cartan.tolist())
    rho = tuple(map(int, cartan.inv()*s.ones(4, 1)))

    def multiply(mat, v):
        return tuple(sum(a*b for a, b in zip(row, v)) for row in mat)

    def pair(v, w):
        return sum(a*b for a, b in zip(multiply(G, v), w))

    def add(v, w):
        return tuple(a+b for a, b in zip(v, w))

    def orbit(seed):
        vertices = [seed]
        seen = set(vertices)
        for x in vertices:
            for i, y in enumerate(multiply(C, x)):
                z = x[:i]+(x[i]-y,)+x[i+1:]
                if z not in seen:
                    vertices.append(z)
                    seen.add(z)
        return seen

    roots = orbit((1, 0, 0, 0)) | orbit((0, 0, 0, 1))
    positive = [a for a in roots if min(a) >= 0]
    assert len(roots) == 48 and len(positive) == 24
    assert all(2*r == sum(a[i] for a in positive) for i, r in enumerate(rho))

    def fundamental(node, height, dimension):
        lam = tuple(map(int, cartan.inv()[:, node-1]))
        possibilities = product(*(range(c+1) for c in lam))
        dominant = [u for u in possibilities if min(multiply(C, u)) >= 0]
        result = dict.fromkeys(orbit(lam), 1)
        for u in sorted(dominant, key=sum, reverse=True):
            if u == lam:
                continue
            value = 0
            for a in positive:
                w = add(u, a)
                while all(c <= d for c, d in zip(w, lam)):
                    value += 2*pair(w, a)*result.get(w, 0)
                    w = add(w, a)
            denom = pair(add(lam, rho), add(lam, rho))-pair(add(u, rho), add(u, rho))
            assert denom > 0 and value >= 0 and value % denom == 0
            if value:
                result.update(dict.fromkeys(orbit(u), value//denom))
        assert sum(result.values()) == dimension
        assert max(u[0] for u in result) == -min(u[0] for u in result) == height
        return result

    def check(label, rep, v, width, z, z0, t0):
        prime = 29
        t = s.Symbol("t")
        n = len(v)
        height = max(sum(a*b for a, b in zip(v, u)) for u in rep)
        def section(point):
            # Clear the same negative degree in every entry and then
            # strip the monomial from the determinant.
            D = [[{} for j in v] for i in v]
            for u, m in rep.items():
                e = height+sum(a*b for a, b in zip(v, u))
                assert e >= 0
                val = m*s.prod(pow(b, a, prime) for a, b in zip(u, point))
                for i, row in enumerate(D):
                    for j, entry in enumerate(row):
                        entry[e] = (entry.get(e, 0)+u[i]*u[j]*val) % prime
            M = [[s.Poly.from_dict(d, (t,), modulus=prime) for d in row]
                 for row in D]
            F = s.Poly(0, t, modulus=prime)
            for p in permutations(range(n)):
                inv = sum(x > y for i, y in enumerate(p) for x in p[:i])
                F += (-1)**inv * s.prod(M[i][j] for i, j in enumerate(p))
            F = F.set_modulus(prime)
            shift = min(e for e, in F.monoms())
            return F.exquo(s.Poly(t**shift, t, modulus=prime)).set_modulus(prime)
        F = section(z)
        J = section(z0)
        assert F.domain == J.domain == s.GF(prime)
        assert F.degree() == width and F.is_irreducible
        assert J.eval(t0) % prime == 0 and J.diff().eval(t0) % prime != 0
        # Check that the Weyl orbit of directions detects every
        # quadratic form. The F4 direction uses simple root pairings.
        if n == 4:
            directions = {multiply(G, a) for a in roots if pair(a, a) == 4}
            assert tuple(2*x for x in v) in directions
        else:
            directions = {u for u in product((-1, 0, 1), repeat=3)
                          if sum(x*x for x in u) == 2}
        assert s.Matrix([[u[i]*u[j] for i in range(n) for j in range(i+1)]
                         for u in directions]).rank() == n*(n+1)//2
        print(f"{label} | full width {width}, smooth root {t0} mod 29")

    P = dict.fromkeys(product((-1, 1), repeat=3), 1)
    P.update(dict.fromkeys([u for u in product((-1, 0, 1), repeat=3)
                            if sum(x*x for x in u) == 1], 1))
    check("C3", P, (1, 1, 0), 10, (1, 26, 13), (1, 28, 26), 25)
    check("F4 node 2", fundamental(2, 3, 1274), (1, 0, 0, 0), 24,
          (1, 18, 8, 13), (1, 9, 4, 16), 23)
    check("F4 node 3", fundamental(3, 2, 273), (1, 0, 0, 0), 16,
          (1, 27, 24, 17), (1, 5, 19, 28), 14)


if __name__ == "__main__":
    outer_faces()
    outer_angular()
    signed_rows()
    angular_folds()
    direct_width()
