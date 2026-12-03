"""Reconstruct and compare every two-factor E6/E7 packet with a factor of rank >=3."""
from itertools import combinations

import sympy as sp

from audit_a2_product_exceptional import opposition
from audit_affine_branching_certificates import cartan
from check_euclidean_fiber_packets import exceptional_roots
from audit_single_a_branching import roots_in_simple_coordinates


def chains(matrix, nodes):
    adjacent = {i: [j for j in nodes if matrix[i][j] == -1] for i in nodes}
    if any(len(x) > 2 for x in adjacent.values()):
        return []
    remaining = set(nodes)
    result = []
    while remaining:
        head = min(i for i in remaining if len(adjacent[i]) < 2)
        path = []
        while head is not None:
            remaining.remove(head)
            path.append(head)
            head = next((i for i in adjacent[head] if i in remaining), None)
        result.append(path)
    return sorted(result, key=lambda x: -len(x))


def residual(matrix, nodes):
    paths = chains(matrix, nodes)
    xx = sp.symbols("x:"+str(len(matrix)))
    omitted = [i for i in range(len(matrix)) if i not in nodes]
    zz = sp.symbols("z:"+str(len(omitted)), nonzero=True)
    f = len(omitted)+sum(xx[path[0]]*xx[path[-1]]-1 for path in paths)
    for root in roots_in_simple_coordinates(matrix):
        charge = [root[i] for i in omitted]
        if not any(charge):
            continue
        labels = [sum(a*b for a, b in zip(matrix[j],root)) for j in nodes]
        if min(labels) < 0:
            continue
        assert all(sum(labels[list(nodes).index(i)] for i in path) <= 1 for path in paths)
        f += (sp.prod(z**p for z,p in zip(zz,charge)) *
              sp.prod(xx[i]**p for i,p in zip(nodes,labels)))
    x, xb = xx[paths[0][0]], xx[paths[0][-1]]
    px, pxb = f.diff(x)-xb, f.diff(xb)-x
    assert not (px.has(x,xb) or pxb.has(x,xb))
    res = sp.expand(f-x*xb-px*x-pxb*xb-px*pxb)
    return [xx[i] for path in paths for i in path if xx[i] not in (x,xb)], zz, res


def trace(u):
    return u+1/u


def independently_check_root_input():
    # Twice the Euclidean Bourbaki roots in the reference E8 weight space.
    simple = [(1,-1,-1,-1,-1,-1,-1,1), (2,2,0,0,0,0,0,0)]
    for j in range(6):
        v = [0]*8
        v[j],v[j+1] = -2,2
        simple.append(tuple(v))
    conversion = sp.Matrix(simple).T.inv()
    all_roots = []
    for root in exceptional_roots(8):
        coordinates = tuple(conversion*sp.Matrix(root))
        assert all(k.is_Integer for k in coordinates)
        all_roots.append(tuple(map(int,coordinates)))
    for rank in (6,7,8):
        direct = {row[:rank] for row in all_roots if not any(row[rank:])}
        assert direct == set(roots_in_simple_coordinates(cartan("E"+str(rank))))


def expected(kind, label, xx, zz):
    if kind == "E6" and label == "1245":
        m,t = xx
        a,b = zz
        return trace(a)*t*(m-trace(a**2*b**2))-2
    if kind == "E6" and label == "12346":
        m,n,t = xx
        a, = zz
        return t*(a*m+n/a)+t*t-2
    if label == "1245":
        m,t = xx
        a,b,c = zz
        A,B,C = trace(a),trace(a**2*b**2*c),1+trace(c)
        return m*(A*t+B)-C*(t*t+A*B*t+A*A-1)-2
    if label == "2457":
        m,t = xx
        a,b,c = zz
        u,v,w = (trace(b), trace(a*b), trace(a*b*b*c*c))
        p = u+v+w
        ab = 4+u*v+v*w+w*u
        return m*p+(1-ab)*t*t+ab-3
    if label == "12346":
        m,n,t = xx
        a,b = zz
        return a*m*(t+b)+n/a*(t+1/b)-trace(a**5*b*b)*t-trace(a**5*b)-2
    if label == "13467":
        m,u,v = xx
        a,b = zz
        U, C = a*b, 1+trace(a*b**3)
        return m*(u/U+U*v)-C*(u*v+U**2*u+v/U**2)-2
    if label == "123467":
        m,n,u,v = xx
        a, = zz
        return a*m*v+n*u/a-a**5*u-v/a**5-2
    if label == "124567":
        m,unused,n,t = xx
        a, = zz
        P,Q = a*t+a**-2, t/a+a**2
        return n*P+m*Q+P*Q-2
    raise ValueError((kind,label))


def coverage(kind):
    matrix = cartan(kind)
    rank = len(matrix)
    available = set()
    for m in range(4,rank):
        for nodes in combinations(range(rank),m):
            paths = chains(matrix,nodes)
            if len(paths) == 2 and len(paths[0]) >= 3:
                available.add(frozenset(nodes))
    counts = {}
    while available:
        start = min(available,key=lambda g:(len(g),sorted(g)))
        visited, todo = {start}, [start]
        while todo:
            a = todo.pop()
            for i in set(range(rank))-a:
                perm = opposition(matrix,a|{i})
                b = frozenset(perm[j] for j in a)
                if b not in visited:
                    visited.add(b)
                    todo.append(b)
        assert visited <= available
        available -= visited
        label = "".join(str(i+1) for i in sorted(start))
        xx,zz,f = residual(matrix,sorted(start))
        assert sp.cancel(f-expected(kind,label,xx,zz)) == 0
        counts[label] = len(visited)
    return counts


def graph_witnesses():
    U,V,W = sp.symbols("U V W",nonzero=True)
    A,B,C = trace(U),trace(V),1+trace(W)
    functions = ((-C*(A*A-1)*(1-B*B/A**2)-2, {U:1,V:2,W:1}, -sp.Rational(483327,256)),
                 (-C*(U**3-U**-3)**2/4-2, {U:2,W:1}, sp.Rational(439046811,8192)))
    for f, at, det in functions:
        h = sp.Matrix([[a*(b*f.diff(b)).diff(a) for b in at] for a in at]).subs(at)
        assert h.det() == det


def independent_e8_multiplier_audit():
    matrix = cartan("E8")
    found = set()
    for size in (6, 7):
        for nodes in combinations(range(8),size):
            shape = tuple(map(len,chains(matrix,nodes)))
            if shape not in ((5,1), (6,1)):
                continue
            label = "".join(str(i+1) for i in nodes)
            found.add(label)
            xx,zz,f = residual(matrix,nodes)
            if shape == (6,1):
                a, = zz
                assert (f.diff(xx[1]),f.diff(xx[2])) == (a*a,a**-2)
                continue
            a,b = zz
            t = xx[-1]
            U,V = {"124567":(a,a*a*b), "134568":(a*b,a), "145678":(a*b,a*b*b)}[label]
            eqs = ((t+U**3)/U,trace(V),(t*U**3+1)/U**2)
            assert all(sp.cancel(f.diff(v)-target) == 0 for v,target in zip(xx,eqs))
    assert found == {"124567","134568","145678","1245678"}


if __name__ == "__main__":
    independently_check_root_input()
    assert coverage("E6") == {"1245":4,"12346":2}
    assert coverage("E7") == {"1245":9,"2457":2,"12346":5,"13467":3,"123467":1,"124567":1}
    graph_witnesses()
    independent_e8_multiplier_audit()
    print("Verified six E6 and 21 E7 standard subsets, eight branching models, and both exact log-Hessian witnesses.")
    print("Independently reconstructed the E8/A5+A1 and E8/A6+A1 multiplier derivatives in all four embeddings.")
