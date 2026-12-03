"""Run with sage -python. Exact matrix checks of mixed adjoint Jordan transport."""

from sage.all import QQ, PolynomialRing, block_diagonal_matrix, factorial, identity_matrix, matrix, zero_matrix


def jordan(size, ring=QQ):
    return matrix(ring, size, size, lambda i, j: 1 if j == i + 1 else 0)


def evaluate(g, inverse, tau):
    return (g-inverse)*(tau*identity_matrix(g.base_ring(),g.nrows())-g-inverse)


def inverse_branch(eigenvalue, tau, size):
    """Lift one scalar root to an entire prescribed Jordan chain."""
    ring = eigenvalue.parent()
    unit = identity_matrix(ring, size)
    nil = jordan(size, ring)
    g = eigenvalue*unit
    derivative = (1+eigenvalue**(-2))*tau - 2*(eigenvalue+eigenvalue**(-3))
    derivative_inverse = derivative**(-1)
    for degree in range(1,size):
        old_nil = (g-eigenvalue*unit)*eigenvalue**(-1)
        inverse = eigenvalue**(-1)*sum(((-old_nil)**i for i in range(size)), zero_matrix(ring,size))
        defect = evaluate(g,inverse,tau)[0,degree] - (1 if degree==1 else 0)
        g -= (defect*derivative_inverse) * nil**degree
    small = (g-eigenvalue*unit)*eigenvalue**(-1)
    inverse = eigenvalue**(-1)*sum(((-small)**i for i in range(size)),zero_matrix(ring,size))
    assert g*inverse == unit
    c = (eigenvalue-eigenvalue**(-1))*(tau-eigenvalue-eigenvalue**(-1))
    assert evaluate(g,inverse,tau)==c*unit+nil
    return g,inverse


def one_block_regular(kind, b, m, target, expected):
    if m:
        residual_parts = ((2*m,) if kind=="C" else
                          (2*m+1,) if kind=="B" else (2*m-1,1))
        signs = (1,) if kind=="B" else (1,-1)
    else:
        residual_parts = (1,) if kind=="B" else ()
        signs=(1,)
    poly = PolynomialRing(QQ,"u")
    u = poly.gen()
    answer = 0
    for sign in signs:
        eps = -1 if kind=="C" else 1
        target_poly=(u*u-1)*((eps*b-1)*(u*u+1)+eps*sign*sum(residual_parts)*u) - target*u*u
        # Clearing the inverse squares can introduce a zero root in a linear-degree cancellation.
        target_poly=target_poly//(u**target_poly.valuation())
        assert target_poly.gcd(target_poly.derivative()).degree()==0
        for factor, mult in target_poly.factor():
            assert mult==1
            ring=poly.quotient(factor,"e")
            e=ring.gen()
            tau=eps*(b*(e+e**(-1))+sign*sum(residual_parts))
            g, inv=inverse_branch(e,tau,b)
            pieces,inv_pieces=[g,inv.transpose()],[inv,g.transpose()]
            for size in residual_parts:
                val,val_inv=inverse_branch(ring(sign),tau,size)
                # Residual Jordan skew form is antidiagonal with alternating signs.
                gram=matrix(ring,size,size,lambda i,j:(-1)**i if i+j==size-1 else 0)
                if size>1:
                    assert val.transpose()*gram*val==gram
                pieces.append(val)
                inv_pieces.append(val_inv)
            full=block_diagonal_matrix(pieces)
            full_inv=block_diagonal_matrix(inv_pieces)
            assert full*full_inv==identity_matrix(ring,full.nrows()) and tau==eps*full.trace()
            image=evaluate(full,full_inv,tau)
            assert image[:b,:b]==target*identity_matrix(ring,b)+jordan(b,ring)
            assert image[b:2*b,b:2*b]==-image[:b,:b].transpose()
            answer+=factor.degree()*(1 if kind=="C" else 2)
    assert answer==expected
    print(f"{kind}, GL_{b}, residual rank {m}: {answer} regular mixed-target points",flush=True)


def cube_example():
    # Sp_26 with GL_4 x Sp_18, collision trace tau=2 and signed spaces 6,12.
    p=PolynomialRing(QQ,'y')
    y=p.gen()
    f=y**4-2*y**3+7*y**2+2*y-1
    assert f.gcd(f.derivative()).degree()==0
    g=matrix.companion(f)
    def exponential_chain(size, sign):
        n=jordan(size)
        return sign*sum((n**i/factorial(i) for i in range(size)),zero_matrix(QQ,size))
    plus,minus=exponential_chain(6,1),exponential_chain(12,-1)
    full=block_diagonal_matrix([g,g.inverse().transpose(),plus,minus])
    assert -full.trace()==2
    image=evaluate(full,full.inverse(),QQ(2))
    assert image[:4,:4]==7*identity_matrix(QQ,4) and image[4:8,4:8]==-image[:4,:4].transpose()
    active=image[8:14,8:14]
    opposite=image[14:,14:]
    assert active.rank()==3 and active**2==0
    assert opposite**12==0 and (opposite**11).rank()==1
    print("Sp26 exact sign collision: signed source (6),(12) maps to nilpotent (2,2,2),(12).")


if __name__=="__main__":
    for data in [("C",2,0,7,4),("C",1,1,7,8),("B",2,0,7,8),("B",1,1,7,4),
                 ("D",4,0,7,8),("D",1,3,7,8)]:
        one_block_regular(*data)
    cube_example()

