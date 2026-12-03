"""Run with sage -python tools/check_exceptional_gauss.py.

Exact long-coroot section and fold tests in the effective root lattice.
"""
from sage.all import CartanMatrix, GF, PolynomialRing, matrix, prod


# First a full-width irreducible section, then a section and parameter
# giving a simple rational zero with nonzero kernel cubic.
CASES = {
    4: ([657,827,267,820], [69,21,412,563], 793),
    6: ([813,588,842,83,497,781], [825,747,272,679,823,625], 362),
    7: ([120,506,61,224,787,295,133], [332,971,155,405,667,50,75], 733),
    8: ([32,471,500,465,400,507,587,197], [233,380,986,385,130,198,722,45], 906),
}


def orbit(start, step):
    known = set(start)
    todo = list(known)
    while todo:
        for v in step(todo.pop()):
            if v not in known:
                known.add(v)
                todo.append(v)
    return sorted(known)


def root_data(letter, n):
    A = CartanMatrix([letter,n])
    def refl(a):
        for i in range(n):
            b = list(a)
            b[i] -= sum(A[i,j]*a[j] for j in range(n))
            yield tuple(b)
    basis = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    roots = orbit(basis, refl)
    assert len(roots) == {4:48, 6:72, 7:126, 8:240}[n]
    def corefl(v):
        for i in range(n):
            yield tuple(v[j]-v[i]*A[i,j] for j in range(n))
    direction = tuple(A[0,j] for j in range(n))
    coroots = orbit([direction], corefl)
    squares = [[v[i]*v[j] for i in range(n) for j in range(i,n)] for v in coroots]
    assert matrix(squares).rank() == n*(n+1)//2
    weights = [sum(a[i]*direction[i] for i in range(n)) for a in roots]
    assert max(map(abs, weights)) == 2 and weights.count(2) == weights.count(-2) == 1
    return roots, weights, direction


def test(letter, n, prime=1009):
    roots, weights, direction = root_data(letter,n)
    F = GF(prime)
    R = PolynomialRing(F, "X")
    X = R.gen()
    A = matrix(F, roots)
    def section(point):
        z = list(map(F, point))
        terms = [prod(t**a for t,a in zip(z,b)) for b in roots]
        # Multiply each entry by X^2 to clear denominators.
        H = matrix(R,n,n,lambda i,j:sum(
            terms[k]*b[i]*b[j]*X**(weights[k]+2)
            for k,b in enumerate(roots) if b[i]*b[j]))
        D, rem = H.det().quo_rem(X**(n-1))
        assert not rem and D.degree() <= 2*n+2
        return D,H,terms
    first, second, parameter = CASES[n]
    D,_,_ = section(first)
    assert D.degree() == 2*n+2 and D[0] and D.is_irreducible()
    print(letter,n,'irreducible',first,D,flush=True)
    D,H,terms = section(second)
    t = F(parameter)
    assert t and not D(t) and D.derivative()(t)
    h = H.apply_map(lambda f: f(t), R=F)
    assert h.rank() == n-1
    v = h.right_kernel().basis()[0]
    cube = sum(c*t**e*r**3 for c,e,r in zip(terms,weights,A*v))
    assert cube
    print(letter,n,'fold',second,t,v,cube,flush=True)


if __name__ == '__main__':
    for letter,n in [('E',6),('E',7),('E',8),('F',4)]:
        test(letter,n)
