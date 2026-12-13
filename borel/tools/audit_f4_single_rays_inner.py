"""Independent symbolic checks for the inner rays in F4_SINGLE_RAYS.md.

Use Python 3 with SymPy.  No Sage or project code is required.
"""
from itertools import permutations, product
import sympy as s


def angular():
    rows = (
        (1, (2, 3, 6), (25, 25, 5), (8, 4, 1)),
        (2, (2, 3, 7), (28, 4, 14), (26, 9, 8)),
    )
    for k, point, kernel, expected in rows:
        v = s.Matrix(kernel)
        G, B, M = s.zeros(3, 1), s.zeros(3), s.zeros(3)
        for i in range(k+1):
            for j in range(k-i+1):
                r = k-i-j
                for sign in (1, -1):
                    powers = (sign, i-r, j-r)
                    a = s.Matrix(powers)
                    value = s.prod(pow(x, n, 29) for x, n in zip(point, powers))
                    G += value*a
                    B += value*a*a.T
                    M += value*a.dot(v)*a*a.T
        assert (B*v) % 29 == s.zeros(3, 1)
        assert B.adjugate() % 29 != s.zeros(3)
        assert (point[0]**2+1) % 29
        actual = (M.det() % 29, v.dot(M*v) % 29, v.dot(G) % 29)
        assert actual == expected
        print(f"angular k={k} | rank 2, cubic data mod 29 {actual}")


def orbit(v, reflections):
    queue = [v]
    seen = set(queue)
    for x in queue:
        for r in reflections:
            y = tuple(r*s.Matrix(x))
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return seen


def root_data():
    # The basis uses ordinary real roots. The orbit calculations below
    # double the weights and check the signed permutations directly.
    roots = s.Matrix([(0, 1, -1, 0), (0, 0, 1, -1),
                      (0, 0, 0, 1), (1, -1, -1, -1)]).T
    roots[:, 3] /= 2
    dual = s.Matrix.hstack(*(2*a/a.dot(a) for a in roots.columnspace()))
    weights = dual.T.inv()
    assert roots.inv()*weights == s.Matrix([
        [2, 3, 2, 1], [3, 6, 4, 2], [4, 8, 6, 3], [2, 4, 3, 2]])
    reflect = [s.eye(4)-a*b.T for a, b in
               zip(roots.columnspace(), dual.columnspace())]
    for i, seeds in ((2, ((4, 2, 2, 0),)),
                     (3, ((3, 1, 1, 1), (2, 2, 2, 0)))):
        lam = tuple(2*weights[:, i-1])
        O = orbit(lam, reflect)
        assert O == {tuple(a*b for a, b in zip(signs, p))
                     for seed in seeds for p in permutations(seed)
                     for signs in product((-1, 1), repeat=4)}
        assert len(O) == 96
        for I in ([i], [1, 2] if i == 2 else [3, 4], [2, 3]):
            V = orbit(lam, [reflect[j-1] for j in I])
            X = s.Matrix.hstack(*(s.Matrix(v) for v in sorted(V)))
            tests = X.T.nullspace()
            inside = [s.Matrix(v) for v in O
                      if all(r.dot(s.Matrix(v)) == 0 for r in tests)]
            if I == [2, 3]:
                assert {tuple(v) for v in inside} == (
                    V | {tuple(-s.Matrix(u)) for u in V})
                assert len(inside) == 8
            else:
                a = (X.T*X).inv()*X.T
                ratios = {tuple(sorted((a*v)/sum(a*v)))
                          for v in inside if sum(a*v)}
                assert ratios == ({(0, 1)} if len(I) == 1 else
                                  {(0, 0, 1), (-3, 1, 3)})
                assert len(inside) == (4 if len(I) == 1 else 24)
            print(f"node {i} | retained {I} | {len(inside)} in span")
        for facet, frame, middle in (
            ("B3", s.eye(4), i == 2),
            ("C3", s.Matrix([[1, 1, 0, 0], [1, -1, 0, 0],
                             [0, 0, 1, 1], [0, 0, 1, -1]])/2, i == 3),
        ):
            change = frame.inv()
            reps = [change*s.Matrix(v) for v in O]
            angular = [sorted(abs(c) for c in v[1:]) for v in reps if not v[0]]
            assert angular
            for a, b, c in angular:
                assert a == b and a > 0 and c == (2 if middle else 1)*a
            if i == 3 and facet == "B3":
                assert all(sum(bool(c) for c in v[1:]) >= 2 for v in reps)
            print(f"node {i} | {facet} | {len(angular)} purely angular")

    # Reconstruct all minimal left representatives of the B3 facet
    # in simple-root coordinates. Pull w^{-1} through each retained
    # simple root to test minimality. The omitted deficit is affine in d.
    def inverse(w):
        # In the orthogonal frame all reflections are symmetric.
        return w.T

    simple = roots.inv()
    gens = [s.ImmutableMatrix(r) for r in reflect]
    queue = [s.ImmutableMatrix(s.eye(4))]
    seen = set(queue)
    for w in queue:
        for r in gens:
            f = r*w
            if f not in seen:
                queue.append(f)
                seen.add(f)
    assert len(seen) == 1152
    # For each coset only a vector's height on the omitted coweight
    # is needed. Test positivity on the first three inverse root images.
    reps = [w for w in queue if min(simple*inverse(w)*roots[:, :3]) >= 0]
    assert len(reps) == 24
    d = s.symbols("d")
    for i in (2, 3):
        rho = weights*s.ones(4, 1)
        top = d*weights[:, i-1]+rho
        low = []
        for w in reps:
            wt = w*top
            gap = s.expand((simple*(top-wt))[3])
            assert gap.coeff(d) >= 0
            limit = 2 if i == 2 else 1
            if gap.subs(d, 1) <= limit:
                assert not gap.coeff(d)
                low.append((gap, tuple((dual.T*wt-s.ones(4, 1))[:3])))
        assert sorted(low) == ([(0, (0, d, 0)), (1, (0, d, 1)),
                                (2, (0, d+1, 0))] if i == 2 else
                               [(0, (0, 0, d)), (1, (0, 0, d+1))])
        print(f"node {i} | B3 shifted numerator {sorted(low)}")


def adjacent():
    x, y, t, l = s.symbols("x y t l")
    J = 4-x*x
    for eta in (0, 1):
        # p and q here are generating functions over ell >= 0.
        p = (1+eta*t)/(1-x*t+t*t)
        q = t*p
        E = lambda f: t*s.diff(f, t)
        assert s.cancel(J*s.diff(p, x)-(eta*p-x*E(p)+
                        2*E(q)+(2-eta)*q)) == -eta
        assert s.cancel(J*s.diff(q, x)-(-2*E(p)+eta*p+
                        eta*q+x*(E(q)+(1-eta)*q))) == -eta
        b = l+1-eta
        M = s.Matrix([[eta-l*x, 2*l+2-eta], [-2*l+eta, eta+b*x]])
        assert s.expand(M.det()-l*b*J) == 0
        H = (M+2*x*s.eye(2)+M.diff(x)*M.adjugate()/(l*b)).applyfunc(s.cancel)
        assert H.diff(x).applyfunc(s.cancel) == s.diag(1-l, b+1)
        assert s.cancel(H[0, 1]-(2*l+2-eta)*(1+1/b)) == 0
        assert s.cancel(H[1, 0]+(2*l-eta)*(1-1/l)) == 0
        ratio = M[1, 0]+M[1, 1]*y-y*(M[0, 0]+M[0, 1]*y)
        assert s.expand(ratio+2*l-eta-(2*l+1-eta)*x*y+(2*l+2-eta)*y*y) == 0
        a, c = s.symbols("a c")
        f = lambda u, v: u*u+v*v-x*u*v
        assert s.expand(f(x*a-c, a)-f(a, c)) == 0
        assert s.expand(f(x+eta, 1)-(1+eta*x+eta**2)) == 0
    print("adjacent Jacobi systems | all degrees from rational generating series")


def cubic_rank():
    x, y, z, a, b, c = s.symbols("x y z a b c")
    C = a*x*(y*y-z*z)+b*y*(z*z-x*x)+c*z*(x*x-y*y)
    assert s.trace(s.hessian(C, (x, y, z))) == 0
    # Independent smoothness proof by a degree-four multiplication
    # minor. Distinct squares imply b != 0 after relabeling.
    mons = lambda n: [(i, j, n-i-j) for i in range(n+1)
                      for j in range(n-i+1)]
    polys = [s.Poly(x**i*y**j*z**k*C.diff(t), x, y, z)
             for t in (x, y, z) for i, j, k in mons(2)]
    M = s.Matrix([[p.coeff_monomial(u) for p in polys] for u in mons(4)])
    I = [j for j in range(18) if j not in (10, 16, 17)]
    minor = M[:, I].det(method="domain-ge")
    assert s.expand(minor-1728*b**3*((a*a-b*b)*(a*a-c*c)*(b*b-c*c))**2) == 0
    # Check the singular-pencil argument by a general traceless matrix.
    t, r, d = s.symbols("t r d")
    A = s.diag(1, -1, 0)
    B = s.Matrix([[a,b,c], [b,-a-r,d], [c,d,r]])
    q = s.expand((A+t*B).det())
    assert q.coeff(t) == -r
    assert q.coeff(t, 2).subs(r, 0) == c*c-d*d
    for e in (1, -1):
        assert s.expand(q.coeff(t, 3).subs({r:0, d:e*c})) == 2*e*b*c*c
        U = s.Matrix([[0,1],[0,-e],[1,0]])
        assert U.T*A*U == s.zeros(2)
        assert U.T*B.subs({r:0, d:e*c, b:0})*U == s.zeros(2)
    print("ternary cubic | rank 15 multiplication minor, harmonic pencil test")


def deformation():
    # Compute full determinant jets through the needed orders.
    u, g, l = s.symbols("u g l")
    X = s.Matrix(s.symbols("X0:3"))
    y = s.Matrix(s.symbols("y0:3"))
    t = s.Matrix(s.symbols("t0:3"))
    b = s.Matrix(s.symbols("b0:3"))
    def bracket(A, B):
        return s.Matrix.hstack(s.ones(3, 1), A, B).det()
    def sq(A):
        return A.multiply_elementwise(A)
    H = lambda z: bracket(b.multiply_elementwise(sq(z)), z)
    e3 = s.Matrix([0, 0, 1])
    o = s.ones(3, 1)
    for sigma in (1, -1):
        # g is E, arbitrary at the translation step.
        shift = sigma*g*u/4
        D = X+g*g*b/16
        tau = t-shift*o
        original = (-sigma*H(t)+g*u*bracket(b.multiply_elementwise(t), t)/2
                    +sigma*u*u*bracket(X, t))
        translated = -sigma*H(tau)+sigma*u*u*bracket(D, tau)
        assert s.expand(original-translated) == 0
        # Direct determinant coefficients. Only the shown orders of
        # V, T, X(y) are needed because both first columns are constant
        # at the center. Include an arbitrary quadratic correction to T.
        h = s.symbols("h")
        V = sigma*o-h*h*sigma*l*l*sq(y)/2
        T = h*t+h*h*s.Matrix(s.symbols("q0:3"))
        p, q = V+T, -V+T
        coefficient = lambda F, n: s.expand(F).coeff(h, n)
        assert coefficient(bracket(p, q), 3) == s.expand(-sigma*l*l*bracket(sq(y), t))
        assert all(coefficient(bracket(p, q), n) == 0 for n in range(3))
        pnext = X.multiply_elementwise(p)-q
        assert coefficient(bracket(pnext, p), 1) == s.expand(sigma*bracket(X, t))
        assert coefficient(bracket(pnext, p), 0) == 0
        Uprev = h*(b+o).multiply_elementwise(t)/2
        assert coefficient(-g*bracket(p, Uprev), 2) == s.expand(
            g*bracket(b.multiply_elementwise(t), t)/2)
        # Pin case. g now denotes E1 E2.
        t0 = s.Matrix([t[0], t[1], 0])
        Uprev0 = -sigma*l*e3
        assert coefficient(g*h*y[2]*bracket(p, Uprev0), 2) == s.expand(
            sigma*g*l*y[2]*bracket(e3, t0))
        shifted_y = y-u*g*e3/(2*l)
        orig_pin = (-sigma*l*l*bracket(sq(y), t0)
                    +sigma*l*u*g*y[2]*bracket(e3, t0)
                    +sigma*u*u*bracket(X, t0))
        after_pin = (-sigma*l*l*bracket(sq(shifted_y), t0)
                     +sigma*u*u*bracket(X+g*g*e3/4, t0))
        assert s.expand(orig_pin-after_pin) == 0
    # Residual differences with b=4/(X+2)-1. The polynomial expression
    # also specializes directly to the third-letter pin.
    Esq = s.prod(v+2 for v in X)
    D = [s.cancel(v+Esq*(4/(v+2)-1)/16) for v in X]
    assert D[2].subs(X[2], -2).expand() == s.expand(-2+(X[0]+2)*(X[1]+2)/4)
    for i, j, k in permutations(range(3)):
        assert s.expand(D[i]-D[j]-(X[i]-X[j])*(2-X[k])/4) == 0
    print("triple deformation | both signs, pin and no pin, residual linear term")


def line_separation():
    """Independently test on a different line, by ranks of powers."""
    t = s.Symbol("t")
    a, c = 11, 4
    prime = 1009
    for k in (1, 2):
        A = 2*t*t+(1-c)*t-2*c
        B = 5*(t-c)
        x, y, z = ((t, 1+c*(t-1), 1) if k == 1
                   else (A-B, A-t*B, A))
        P = lambda u: s.Poly(u, t, domain=s.GF(prime))
        if k == 2:
            mat = s.Matrix([[P(u).nth(i) for i in range(3)] for u in (x, y, z)])
            assert mat.det() % prime
        p, g, h = 0, 0, 0
        for i in range(k+1):
            for j in range(k-i+1):
                m = x**i*y**j*z**(k-i-j)
                p += m
                g += (2*i+j-k)*m
                h += (i+2*j-k)*m
        assert s.expand(h-c*g) == 0
        factors = [P(u) for u in (p, g, p-a*g, p+a*g, x, y, z)]
        D = P(1)
        for factor in factors:
            D *= factor
        assert D.degree() == 4*k*k+3*k-1 and D.is_sqf
        C = P(0)
        for factor, order in zip(factors, (6, 6, -3, -3, -2*k, -2*k, -2*k)):
            C += D.exquo(factor)*factor.diff()*order
        C = C.set_modulus(prime)
        n = C.degree()
        assert C.domain == s.GF(prime)
        assert n == D.degree()-1 and C.is_sqf and C.gcd(D).degree() == 0
        # The squared ratio g^2/p^2 generates the reduced finite algebra
        # if its first n powers form a basis. Clear p^(2n-2) on every
        # row and reverse powers of p^2, so no inversion is required.
        p, g = factors[:2]
        M = []
        for i in range(n):
            b = (g**(2*i)*p**(2*(n-1-i))).rem(C)
            assert b.domain == s.GF(prime)
            M.append([b.nth(j) for j in range(n)])
        value = s.Matrix(M).det(method="domain-ge") % prime
        assert value == (960 if k == 1 else 644)
        print(f"k={k} | slope power matrix {n}x{n}, determinant {value} mod {prime}")


if __name__ == "__main__":
    angular()
    root_data()
    adjacent()
    cubic_rank()
    deformation()
    line_separation()
