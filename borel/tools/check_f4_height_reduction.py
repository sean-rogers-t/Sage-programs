"""Fixed algebra and all support vertices in F4_HEIGHT_REDUCTION.md."""

from itertools import combinations, product
from math import factorial

import sympy as s


def supports(k):
    for d in range(k,5):
        for a in combinations(range(4),d):
            yield set(a)


def code(q):
    return ''.join(str(j+1) for j in sorted(q))


def decode(q):
    return {int(j)-1 for j in q}


def vertices():
    C = s.Matrix([[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])
    M = C.inv()
    assert M.det() == 1
    table = {"12":["13"], "13":["23","124"], "14":["12","3","13","23","24","34"],
             "24":["13","23","34","134"], "124":["23","123","134"], "134":["234"]}
    # Compute shortest cost from a zero-one labeling by a relaxation,
    # without the interval enumeration of the proof.
    diagram = {}
    for active in supports(2):
        label = code(active)
        certified = set()
        for J in supports(1):
            if active <= J:
                continue
            cost = [int(i in J) for i in range(4)]
            D = [cost[i] if i in active else 100 for i in range(4)]
            for _ in range(3):
                D = [min([D[i]] + [D[j]+cost[i] for j in range(4)
                                     if i!=j and C[i,j]]) for i in range(4)]
            if max(D)>1:
                continue
            diff = s.Matrix([[cost[i]-int(i in active) for i in range(4)]])*M
            co = [diff[i] for i in active]
            if max(co)<=0 and any(t<0 for t in co):
                continue
            certified.add(code(J))
            for zero in supports(1):
                if zero & J or not (zero & active):
                    continue
                raw = code(zero)
                parts = []
                for i in sorted(zero):
                    if (i-1) not in zero:
                        parts.append(set())
                    parts[-1].add(i)
                used = [A for A in parts if A & active]
                assert all(len(A)==1 or (code(A) in ("12","34") and
                           len(A & active)==1 and label in ("14","24")) for A in used)
                diagram.setdefault(label,set()).add(raw)
        assert certified == set(table.get(label,[])), (label,certified)
    assert set(diagram) == set(table)
    print("Interval maxima: 11 supports,",sum(map(len,table.values())),
          "admissible zero-one vertices,",sum(map(len,diagram.values())),"zero diagrams")

    e = [s.eye(4)[:,i] for i in range(4)]
    roots = [k*v for v in e for k in (-1,1)]
    roots += [s.Matrix(v)/2 for v in product((-1,1),repeat=4)]
    roots += [r*e[i]+t*e[j] for i,j in combinations(range(4),2)
              for r,t in product((-1,1),repeat=2)]
    base = s.Matrix.hstack(e[1]-e[2],e[2]-e[3],e[3],(e[0]-e[1]-e[2]-e[3])/2)
    assert s.diag(1,1,2,2)*base.T*base == C
    for pair in ("12","34","23","13"):
        I = decode(pair)
        par = [v for v in roots if all((base.inv()*v)[i]==0 for i in set(range(4))-I)]
        perp = [v for v in roots if all(v.dot(base[:,i])==0 for i in I)]
        has_a2 = lambda V: any(v.dot(v)==w.dot(w)==-2*v.dot(w)
                                 for v,w in combinations(V,2))
        if pair in ("12","34"):
            assert has_a2(perp) and len(perp)==6
        else:
            assert not has_a2(par)
    print("F4 angular A2 and perpendicular-root tests passed")


def complete():
    x,y,z,t = s.symbols('x y z t')
    R = 1/((1-x*t)*(1-y*t)*(1-z*t))
    zero = lambda p: s.cancel(p)==0
    assert zero((x-y)*R.diff(x,y) - R.diff(x) + R.diff(y))
    assert zero((R.diff(x,2)-2*R.diff(x,y)).subs(y,x))
    assert zero(R.diff(x)/t - R - x*R.diff(x))
    a,b = s.symbols('a b')
    X,Y = a/(1+a),b/(1+b)
    assert zero((X-Y)*a*b/(X*Y)-a/X+b/Y)
    assert zero(2*a/X+a*(a-1)/X - (1+a)**2)
    assert zero(b/Y + X*a*b/(X*Y) - (1+a)*(1+b))
    # Coefficient-by-coefficient simplex integration in small degrees.
    T,U = s.symbols("T U")
    cases = 0
    for i,j,k in product(range(6),repeat=3):
        m = i+j+k
        if m>5:
            continue
        I = s.integrate(T**i*U**j*(1-T-U)**k,(U,0,1-T),(T,0,1))
        assert I*factorial(m+2) == factorial(i)*factorial(j)*factorial(k)
        cases += 1
    print("A2 complete rows: generating-function and Hessian identities,",
          cases,"simplex moments passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    vertices()
    complete()
