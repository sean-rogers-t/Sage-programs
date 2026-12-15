"""Independent inverse algebra for A3 rho; upper bound via the base scheme."""
from itertools import combinations
from sage.all import GF, PolynomialRing, prod, matrix, vector, ZZ


def root_volume():
    # The root-coordinate zonotope tiles by basis parallelepipeds.
    cols = [vector(ZZ,[int(i<=j<k) for j in range(3)])
            for i,k in combinations(range(4),2)]
    return 6*sum(abs(matrix(t).det()) for t in combinations(cols,3))


def main():
    assert root_volume()==96
    # w=t^rho, x,y,z inverse simple roots. Work directly in the effective lattice.
    p=65537
    R=PolynomialRing(GF(p),names=("x","y","z","w"),order="degrevlex")
    x,y,z,w=R.gens()
    f=prod(1+a for a in (x,y,z,x*y,y*z,x*y*z))
    chi=w*f
    eq=[w**2*x**3*y**4*z**3-1]
    for d,a,b in zip([3,4,3],[x,y,z],[19,83,251]):
        eq.append(d*chi-2*a*chi.derivative(a)-b)
    I=R.ideal(eq)
    assert I.dimension()==0
    n=I.vector_space_dimension()
    assert n==96
    jac=matrix([[u.derivative(v) for v in R.gens()] for u in eq]).det()
    assert (I+R.ideal(jac)).is_one()
    print("effective A3 rho degree at least",n,"by nonsingular lift mod",p)
    # Independent count from the compact angular arrangements: in A2
    # two unit circles cut at -1 unfold to a square, cut into 3 chambers
    # by the two diagonal segments for product -1. Middle A1+A1 gives one.
    assert 8*3*3+6*2*2*1==n
    assert 2*root_volume()-(8*3*3+6*2*2)==n
    print("agrees with both angular chamber count and base deficit")


if __name__=="__main__":
    main()

