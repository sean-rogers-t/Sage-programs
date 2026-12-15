"""Independent exact tests of A_STRICT_DEFORM_TIE.md."""
from itertools import combinations, permutations, product
from math import factorial

import sympy as s


def discriminant():
    # A general normalized triple. Leading coefficients are independent of
    # slot sizes after dividing the derivative tensors by the individual g_i.
    h, t = s.symbols("h t")
    m = s.symbols("m:3")
    a, b, c = s.symbols("a b c")
    total = 2*t**3-t**2*(a+b+c)+t*sum(m)
    pair_prod = s.prod(t**2-t*z for z in (a, b, c))
    dis = s.Poly(s.expand(total**2-4*pair_prod), t)
    assert dis.degree() == 4
    assert s.expand(dis.nth(4).subs({a: h, b: h, c: h})-4*sum(m)+3*h**2) == 0
    # First-order part of the opposite triangle identity.
    x, y, z, w = s.symbols("x y z w")
    expr = (1+x*t)*(1+y*t)*(1+z*t)*(1-w*t)
    expr -= (1-x*t)*(1-y*t)*(1-z*t)*(1+w*t)
    assert s.expand(expr).coeff(t) == 2*(x+y+z-w)


def mixed_derivatives():
    # Reconstruct the scalar Taylor profile as a polynomial with one omitted
    # letter. Differentiate log directly and use (4) on all mixed coefficients.
    x, y, z = s.symbols("x y z")
    a, b, m, n = s.symbols("a b m n")
    A, p, h, u, delta, L, B, r, Y = s.symbols("A p h u delta L B r Y")
    lin = a*x+b*y
    bform = m*a*x+n*b*y
    c0 = 1/u+lin+h*lin**2/2+lin**2*bform/2
    j = -(A+h*L)*lin/delta
    t = -((A+p)*h*lin**2+B*lin**2+2*L*lin*bform)/delta
    poly = c0 + r*z*(Y+j+t/2)
    log = s.log(poly)
    at = {x: 0, y: 0, z: 0}

    def coef(*args):
        return s.diff(log, *args).subs(at).expand().coeff(r)
    value = ((p-A)/u-L)/delta
    assert s.cancel(-coef(x, z).subs(Y, value) - u*(p-(u-h)*L)*a/delta) == 0
    for i, j_, prod_l, bj in ((x, y, a*b, m+n), (x, x, a*a, 2*m)):
        expected = -u*prod_l*(h*(2*p-u*L)+B+L*bj)/delta
        assert s.cancel((coef(i, j_, z).subs(Y, value)-expected).subs(p, (u-h)*L)) == 0
    assert coef(x, z, z) == 0

    # When p>1 the scalar and angular motion compensate the leading isolated
    # letter at order one below p. Give it the outsider coefficients directly.
    low = poly.subs({A: 0, p: 0, L: -delta*Y, B: -delta*Y*b})
    def lowcoef(*args):
        return s.diff(s.log(low), *args).subs(at).expand().coeff(r)
    assert s.expand(lowcoef(x, z)+u*a*Y*(u-h)) == 0
    assert s.expand(lowcoef(x, y, z)-u*a*b*Y*(m+n+b-3*u*h+2*u*u)) == 0
    assert s.expand(lowcoef(x, x, z)-u*a*a*Y*(2*m+b-3*u*h+2*u*u)) == 0
    assert lowcoef(x, z, z) == 0


def cyclic_orders(n):
    # Exhaust all orientations for n<=5. Test coherence using the independent
    # acyclicity condition at each vertex. Check the predecessor rule also
    # after adjoining one distinguished slot of vanishing coefficient.
    vertices = list(range(n))
    triples = list(combinations(vertices, 3))
    count = 0
    for assignment in product((0, 1), repeat=len(triples)):
        orient = set()
        for (a, b, c), sign in zip(triples, assignment):
            if sign:
                b, c = c, b
            orient.update(((a, b, c), (b, c, a), (c, a, b)))
        if any((a, i, j) in orient and (a, j, k) in orient and (a, k, i) in orient
               for a, i, j, k in permutations(vertices, 4)):
            continue
        count += 1
        predecessors = {}
        for j in vertices:
            options = [i for i in vertices if i != j
                       and all((i, s_, j) not in orient for s_ in vertices)]
            assert len(options) == 1
            predecessors[j] = options[0]
        assert set(predecessors.values()) == set(vertices)
    assert count == factorial(n-1)
    return count


def gauge_and_height():
    # The mixed orientation identity uses each slot of the repeated
    # pair in the correct direction.
    b = s.Matrix(4, 4, s.symbols("b:16"))
    tri = lambda i, j, k: b[i, j]*b[j, k]*b[k, i]
    pair = lambda i, j: b[i, j]*b[j, i]
    for i, j, l, o in permutations(range(4)):
        assert tri(o, j, i)*tri(o, l, j)*pair(i, l) == pair(o, j)*tri(o, l, i)*tri(j, i, l)
    h, k, p, r = s.symbols("h k p r")
    # W=0 in the resonance and (19) in the ordered-height regime.
    u = k+h
    assert s.cancel(-(2*p-u*p/k)*h/(p/k)-h**2+k*h) == 0
    assert s.cancel((r-p)*h/(r/h)-h**2+h**2*p/r) == 0


if __name__ == "__main__":
    discriminant()
    mixed_derivatives()
    gauge_and_height()
    total = sum(cyclic_orders(n) for n in range(2, 6))
    print("Discriminants, active and omitted jets, 24 graph products, "
          "%d coherent cyclic orders and scalar identities passed." % total)
