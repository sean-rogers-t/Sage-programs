"""Exact characteristic-zero audit of all exceptional A2-product Levi fibers."""

from collections import Counter, deque
from itertools import combinations, product

from sympy import Matrix, Rational, diff, factor, symbols

from audit_affine_branching_certificates import cartan
from audit_single_a_branching import roots_in_simple_coordinates


def inner(matrix, left, right):
    return sum(x*sum(a*y for a, y in zip(row, right))
               for x, row in zip(left, matrix))


def positive(root):
    return any(root) and all(v >= 0 for v in root)


def matchings(matrix, size):
    """Induced matchings are exactly standard subsets of type A2^size."""
    n = len(matrix)
    for nodes in combinations(range(n), 2*size):
        if all(sum(matrix[i][j] == -1 for j in nodes) == 1 for i in nodes):
            yield frozenset(nodes)


def opposition(matrix, nodes):
    """Compute the subsystem's longest element on its actual simple roots."""
    n = len(matrix)
    nodes = sorted(nodes)
    basis = [tuple(int(i == j) for i in range(n)) for j in nodes]
    # Right-multiplication by a descent-increasing simple reflection updates
    # the images of the simple roots by the original Cartan integers.
    images = list(basis)
    while any(positive(root) for root in images):
        j = next(i for i, root in enumerate(images) if positive(root))
        images = [tuple(a-matrix[nodes[j]][i]*b for a,b in zip(root, images[j]))
                  for i,root in zip(nodes,images)]
    return {i:nodes[basis.index(tuple(-v for v in root))]
            for i,root in zip(nodes,images)}


def equivalent_subsets(matrix, expected):
    start = frozenset(i-1 for i in (1,3,5,6))
    paths = {start: []}
    queue = deque([start])
    while queue:
        subset = queue.popleft()
        for i in range(len(matrix)):
            if i in subset:
                continue
            op = opposition(matrix, subset | {i})
            target = frozenset(op[j] for j in subset)
            if target not in paths:
                paths[target] = paths[subset] + [i+1]
                queue.append(target)
    assert set(paths) == set(expected)
    return {''.join(str(i+1) for i in sorted(k)):v
            for k,v in sorted(paths.items(), key=lambda item: sorted(item[0]))}


def joint_weights(kind):
    matrix = cartan(kind)
    rank = len(matrix)
    basis = [tuple(int(i == j) for i in range(rank)) for j in range(rank)]
    roots = roots_in_simple_coordinates(matrix)
    retained = [basis[i-1] for i in (1,3,5,6)]
    perp = [r for r in roots if positive(r) and not any(inner(matrix,r,s) for s in retained)]
    simple = [r for r in perp if not any(tuple(a-b for a,b in zip(r,v)) in perp for v in perp)]
    pairs = [retained[:2],retained[2:]]
    pairs.extend((r,s) for r,s in combinations(simple,2) if inner(matrix,r,s)==-1)
    assert len(set(x for pair in pairs for x in pair)) == len(pairs)*2
    assert len(pairs) == (4 if kind == 'E8' else 3)
    def grade(r):
        result = tuple(inner(matrix,r,s) for pair in pairs for s in pair)
        return result+(r[-1],) if kind == 'E7' else result
    actual = Counter(grade(r) for r in roots)
    actual[grade((0,)*rank)] += rank
    return actual,len(pairs)


def formula_weights(kind, count, orientations, charge):
    """Expand every weight in each proposed tensor summand."""
    n = 2*count+int(kind=='E7')
    zero = (0,)*n
    chars = []
    for i,sgn in enumerate(orientations):
        chars.append([(0,)*(2*i)+(sgn*a,sgn*b)+(0,)*(n-2*i-2)
                      for a,b in ((1,0),(-1,1),(0,-1))])
    result = Counter()
    def packet(*factors):
        for weights in product(*factors):
            result[tuple(map(sum,zip(*weights)))] += 1
    def dual(weights):
        return [tuple(-v for v in w) for w in weights]
    def conjugate_pair(*factors):
        packet(*factors)
        packet(*(dual(f) for f in factors))
    for c in chars:
        packet(c,dual(c))
        result[zero] -= 1
    x,u,a = chars[:3]
    conjugate_pair(x,u,a)
    if kind != 'E6':
        p = [(0,)*(n-1)+(charge,)] if kind == 'E7' else chars[3]
        if kind == 'E7':
            result[zero] += 1
        for pos,neg in ((x,u),(u,a),(a,x)):
            conjugate_pair(p,pos,dual(neg))
    return +result


def check_roots(kind):
    matrix = cartan(kind)
    pairs = list(matchings(matrix,2))
    assert len(pairs)=={'E6':1,'E7':4,'E8':8}[kind]
    assert not list(matchings(matrix,3))
    paths = equivalent_subsets(matrix,pairs)
    weights, count = joint_weights(kind)
    assert any(formula_weights(kind,count,orientations,charge) == weights
               for orientations in product((1,-1),repeat=count)
               for charge in ((1,-1) if kind=='E7' else (1,)))
    return paths


def check_residual():
    x,y,u,v,a,b,p,q,z = symbols('x y u v a b p q z')
    chi = x*y+u*v+a*b-3+a*x*u+b*y*v+p*(x*v+u*b+y*a)+q*(y*u+v*a+x*b)
    lift = {y:-a*u-p*v-q*b, x:-b*v-q*u-p*a}
    residual = chi.subs(lift,simultaneous=True).expand()
    H = Matrix([[diff(residual,i,j) for j in (u,v)] for i in (u,v)])
    L = Matrix([diff(residual,i).subs({u:0,v:0}) for i in (u,v)])
    Q = residual.subs({u:0,v:0})
    assert H == Matrix([[-2*a*q,1-a*b-p*q],[1-a*b-p*q,-2*p*b]])
    assert all(factor(i)==0 for i in L-Matrix([(p-q**2)*b-p*a**2,(q-p**2)*a-q*b**2]))
    assert factor(Q-(a*b*(1-p*q)-3))==0
    det = H.det()
    assert factor(det-(4*a*b*p*q-(1-a*b-p*q)**2))==0
    for av,bv,pv,qv in ((0,1,2,Rational(1,2)),(1,0,2,Rational(1,2)),(1,4,1,1)):
        values = {a:av,b:bv,p:pv,q:qv}
        h,l = H.subs(values),L.subs(values)
        assert h.rank()==1 and h.row_join(l).rank()==2
    schur = Q-(L.T*H.adjugate()*L)[0]/(2*det)
    for kind, pv, qv, extra, known in (
        ('E6',0,0,0,(-64,6,None)), ('E7',z,1/z,1,(-45,Rational(108,25),Rational(54,5))),
        ('E8',p,q,p*q-1,(35,Rational(-300,49),Rational(-300,49)))):
        torus = (schur+extra).subs({p:pv,q:qv})
        ident = {a:3,b:3,p:3,q:3,z:1}
        coefficient = (diff(torus,a)+diff(torus,b)).subs(ident)
        extra_coefficient = None
        if kind=='E7':
            extra_coefficient = (z*diff(z*diff(torus,z),z)).subs(ident)
        if kind=='E8':
            extra_coefficient = (diff(torus,p)+diff(torus,q)).subs(ident)
        result = (det.subs({p:pv,q:qv}).subs(ident),coefficient,extra_coefficient)
        assert result == known
        print(kind,'(det H, first A2 Hessian scalar, extra scalar)',result)


if __name__ == '__main__':
    for family in ('E6','E7','E8'):
        print(family,'all pure A2 products from the seed:',check_roots(family))
    check_residual()

