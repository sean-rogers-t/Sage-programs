"""Independent volume and smoothness controls, using Sage in characteristic zero.

No imports from other project proofs.  D4/D5 use a finite Weyl quotient,
including repeated letters and all sign strata in one ideal per character.
Exceptional Weyl volumes come from recursive facet heights, not triangulation.
"""
from functools import lru_cache
from math import prod
from sage.all import QQ, ZZ, PolynomialRing, CartanMatrix, matrix, vector

def orthogonal(n):
    # Power sums of x_i=t_i+1/t_i and the sign product p.
    R = PolynomialRing(QQ, names=['b%d' % i for i in range(1,n+1)] + ['p'])
    p = R.gen(n)
    b = [R(n)] + list(R.gens()[:-1])
    e = [R(1)]
    for j in range(1,n+1):
        e.append(sum((-1)**(i-1)*e[j-i]*b[i] for i in range(1,j+1))/QQ(j))
    for j in range(n+1,2*n+1):
        b.append(sum((-1)**(i-1)*e[i]*b[j-i] for i in range(1,n+1)))
    # B(a)=prod(x_i^2-a)=(-1)^n f(sqrt(a))f(-sqrt(a)).
    B = R.zero()
    dB = R.zero()
    for i in range(n+1):
        for j in range(n+1):
            if (i+j)%2:
                continue
            k = n - (i+j)//2
            term = (-1)**j * e[i]*e[j]*4**k
            B += term
            dB += term * (QQ(k)/4)
    H = matrix(R, n+1, n+1)
    for i in range(1,n+1):
        H[i-1,n] = H[n,i-1] = i*b[i]*p
        for j in range(1,n+1):
            H[i-1,j-1] = i*j*(b[i+j]-4*b[i+j-2])
    H[n,n] = n*B - 4*dB
    def check(name,f,answer):
        ideal = R.ideal([p*p-B, f] +
                        list(H*vector(R, [f.derivative(t) for t in R.gens()])))
        assert (list(ideal.groebner_basis()) == [1]) == answer, name
        print('D%d' % n, name, 'smooth' if answer else 'singular', flush=True)
    h2 = e[1]**2-e[2]
    h3 = e[1]**3-2*e[1]*e[2]+e[3]
    check('vector', e[1], n == 5)
    check('traceless quadratic', h2-(n+1), n == 4)
    if n == 5:
        check('traceless cubic', h3-7*e[1], True)
        check('twice spin (both signs by automorphism)', e[5]+2*e[3]+6*e[1]+p, True)
        check('second node doubled', (e[2]+5)*(e[2]+6)-5*e[1]**2-e[1]*e[3], False)
    else:
        check('adjoint', 4+e[2], False)

# Facets of a Weyl polytope arise by deleting one simple root from all
# active components, meaning one deletion overall, retaining active support
# on each connected component that remains. Normalize in the root lattice.
@lru_cache(None)
def order(A):
    if not A:
        return 1
    C = CartanMatrix(matrix(ZZ, A))
    # Compute |W| recursively by orbit-stabilizer, on the smallest
    # nonzero fundamental orbit, chosen here by a root-length heuristic.
    m = min(range(len(A)), key=lambda i:C.inverse()[i,i])
    v = tuple(int(j == m) for j in range(len(A)))
    seen = {v}
    stack = [v]
    while stack:
        x = stack.pop()
        for i,a in enumerate(x):
            if a:
                y = tuple(t-a*s for t,s in zip(x,A[i]))
                if y not in seen:
                    stack.append(y)
                    seen.add(y)
    return len(seen) * order(delete(A,m))

def delete(A,m):
    return tuple(r[:m]+r[m+1:] for i,r in enumerate(A) if i!=m)

@lru_cache(None)
def volume(A,labels):
    if not A:
        return QQ.one()
    heights = matrix(QQ,A).inverse()*vector(QQ,labels)
    if min(heights) == 0:
        return QQ.zero()
    result = QQ.zero()
    for i,h in enumerate(heights):
        sub = delete(A,i)
        base = volume(sub, labels[:i]+labels[i+1:])
        if base:
            result += (order(A)//order(sub))*h*base
    return result

def exceptional():
    for n,i,k,actual in [(6,1,1,1080),(6,6,3,787320),(6,2,2,539136),
                         (7,1,3,93218688),(7,7,2,1253376),
                         (8,8,1,328320),(8,8,3,2154107520),(8,8,5,128250000000)]:
        C = CartanMatrix('E%d' % n)
        A = tuple(tuple(int(x) for x in row) for row in C)
        labels = tuple(k*int(j==i) for j in range(1,n+1))
        assert C.det()*volume(A,labels) == actual
        print('E%d' % n, labels, 'volume in P', actual, flush=True)

if __name__ == '__main__':
    orthogonal(4)
    orthogonal(5)
    exceptional()

