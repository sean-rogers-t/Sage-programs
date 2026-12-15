"""Check the Gauss count on the original torus in simple-root letters.

Use plain Python with SymPy. Reconstruct the first layer and solve
M v = lambda for one exact probe on every support, avoiding spin covers.
The general argument is in F4_GAUSS_COUNT.md.
"""
from itertools import combinations
import sympy as s
from audit_f4_classification_support import coordinates, roots, score


def quotient_size(G):
    assert G.is_zero_dimensional
    leading = [tuple(g.LM(order=G.order)) for g in G.polys]
    todo, seen = {(0,)*len(G.gens)}, set()
    while todo:
        m = todo.pop()
        if m in seen or any(all(a >= b for a, b in zip(m, l)) for l in leading):
            continue
        seen.add(m)
        for j in range(len(m)):
            todo.add(tuple(a+(i==j) for i,a in enumerate(m)))
    return len(seen)


def check_supports(labels, normal):
    weights = list(map(coordinates, [(2,2,0,0), (4,2,2,0), (3,1,1,1), (2,0,0,0)]))
    degree = {'12':4,'13':2,'14':10,'23':1,'24':5,'34':1,'123':1,
              '124':3,'134':2,'234':1,'1234':1}
    z = s.symbols('z1:5')
    t = s.Symbol('t')
    for k in (2,3,4):
        for S in combinations(range(4), k):
            code = ''.join(str(i+1) for i in S)
            layer = [r for r in map(coordinates, roots()) if sum(r[i] for i in S)==1]
            a = [sum(labels[i]*weights[i][j] for i in S) for j in range(4)]
            v = [a[3]*x for x in normal]+[-score(a, normal)]
            assert not score(a,v)
            M = s.zeros(4)
            for r in layer:
                R = s.Matrix(r)
                mon = s.prod(x**e for x,e in zip(z,r))
                M += mon * R * R.T
            E = M * s.Matrix(v) - s.Matrix(a)
            eqs, var = list(E), z
            # Every equation has a nonzero constant and all its remaining
            # monomials contain the corresponding simple-root letter.
            assert all(E[i].subs(z[i], 0) == -a[i] for i in range(4))
            if code=='13':
                eqs.append(t*(1+z[1])-1)
                var = z+(t,)
            G = s.groebner(eqs, *var, order='grevlex', domain=s.QQ)
            b = quotient_size(G)
            assert b == degree[code], (code,b)
            for det_matrix in [M, E.jacobian(z)]:
                # Unit tests in the original quotient. No new t variable.
                rem = G.reduce(det_matrix.det(method="domain-ge"))[1]
                test = s.groebner([*G,rem], *var, order='grevlex', domain=s.QQ)
                assert list(test) == [1], code
            print("support",code,"simple quotient length",b, "height",sum(a[i] for i in S))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_supports([1,1,1,1], [3,-11,7])
    check_supports([2,5,3,7], [13,17,-23])
