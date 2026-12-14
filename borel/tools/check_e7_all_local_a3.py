"""Exact checks for E7_ALL_LOCAL.md §14. No rank specialization."""
import sympy as s

u, p, q, v, w, a, b = s.symbols("u p q v w a b")


def triple(E, U, order=0, split=0):
    z = 0
    for i in range(4):
        t = [E[k] for k in range(4) if k != i]
        V = (t[1] - t[0]) * (t[2] - t[0]) * (t[2] - t[1])
        if split:
            V *= sum(x*x for x in t) - (t[0]*t[1] + t[1]*t[2] + t[0]*t[2])
        z += (-1)**(i+1) * V * U[i] * E[i]**order
    return s.expand(z)


def pairs(E, U, order=0, split=0):
    z = 0
    for i in range(4):
        for j in range(i+1, 4):
            a, b = E[i], E[j]
            c, d = [E[x] for x in range(4) if x not in [i, j]]
            V = (-1)**(i+j+1) * (b-a) * (d-c)
            if split == 1:
                V *= (d-c)**2
            if split == 2:
                V *= (b-a)**2
            z += V * U[i] * U[j] * (a+b)**order
    return s.expand(z)


def proof(h, top):
    E = [0, p, q-1, q] if top else [0, 1, p, q]
    U = [1, v, w, w*u] if top else [1, u, v, w]
    d = triple if h == 3 else pairs
    D, D1, D2 = [d(E, U, i) for i in range(3)]
    S = [d(E[:-1] + [q+1], U[:-1] + [U[-1]*u], i) for i in range(2)]
    Q = (h+(4-h)*u)*D - S[0]
    Q1 = (h+(4-h)*u)*D1 + (4-h)*u*D - S[1]
    rows = [Q, Q1]
    for j in range(1, 5-h):
        rows.append((u-1)**2*(d(E, U, split=j) - (2*h-3)*D) + 12*u*D)

    def lin(T):
        t = s.Poly(T, v, w)
        if top and h == 2:
            return [t.nth(1, 0), t.nth(0, 1), t.nth(1, 1), t.nth(0, 2)]
        return [t.nth(0, 0), t.nth(1, 0), t.nth(0, 1), t.nth(1, 1)][:6-h]

    M = s.Matrix([lin(T) for T in rows])
    J = s.Matrix([(-1)**i*M.minor_submatrix(M.rows-1, i).det()
                  for i in range(M.rows)])
    k = M.det(method="berkowitz")
    if h == 3:
        d0, d1, d2 = [J.dot(lin(t)) for t in (D, D1, D2)]
        r = (u-1)**2*(d0*d2 - d1**2) + 3*u*d0**2
        f = p**2*q**2*(p-1)**2*(u-1)**2
        if top:
            f = p**2*(p-q+1)**2*(q-1)**2*(u-1)**2
        g = f**2
    else:
        r = J[0]*J[3] - J[1]*J[2]
        f = (p-q)*p**2*(p-1)**2*q**2*u*(u-1)**6
        g = p**3*(p-1)**3*q**3*u*(u-1)**6
        if top:
            f = p**3*(p-q+1)**2*(q-1)**2*u*(u-1)**6
            g = p**4*(p-q+1)**3*(q-1)**3*u**2*(u-1)**6
    K, R = [s.Poly(x, u, p, q).exquo(s.Poly(y, u, p, q)).as_expr()
            for x, y in [(k, f), (r, g)]]
    assert (s.degree(K, u), s.degree(R, u)) == ((3, 3) if h == 3 else (2, 6-int(top)))
    c, factors = s.factor_list(s.resultant(K, R, u), p, q)
    maximum = (10 if top else 11) if h == 3 else (6 if top else 9)
    assert c and max(s.total_degree(x) for x, e in factors) == maximum
    for x, e in factors:
        if top:
            ranges = [(a+2, a+b+10)] + [(a+2, a+j+5) for j in range(5)]
        else:
            ranges = [(a+3, a+b+6), (a+3, a+5), (-2-a, 3), (-2-a, 4+b)]
        for P, Q in ranges:
            t = s.Poly(x.subs({p: P, q: Q}), a, b)
            assert t.nth(0, 0)
            if t.degree(b) == 0:
                assert not any(r.is_integer and r >= 0 for r in
                               s.Poly(t.as_expr(), a).ground_roots())
            else:
                assert all(y*t.nth(0, 0) > 0 for y in t.coeffs()), (P, Q, t)
    print(h, top, [(s.total_degree(x), e) for x, e in factors], flush=True)


if __name__ == "__main__":
    for h in (3, 2):
        for top in (False, True):
            proof(h, top)
