"""Exact controls for common dilation and the trailing-column argument."""

from sage.all import QQ, PolynomialRing, matrix, prod


def character(xs, part, kind):
    n = len(xs)
    exps = list(part)+[0]*(n-len(part))
    rows = []
    for x in xs:
        p = [1, x+1]
        for i in range(2, n+part[0]):
            p.append(x*p[-1]-p[-2])
        powers = [n-1-i+e for i,e in enumerate(exps)]
        rows.append([p[a] if kind == "B" else x**a for a in powers])
    v = prod(x-y for i,x in enumerate(xs) for y in xs[i+1:])
    q,r = matrix(xs[0].parent(), rows).det().quo_rem(v)
    assert not r
    return q


def layers(part, groups):
    R = PolynomialRing(QQ, "t")
    t = R.gen()
    letters = [-2, 1, 3, -5, 7, 9, -13, 15, -21]
    xs = []
    H = R.one()
    order = 0
    pos = 0
    for speed,size in enumerate(groups):
        block = letters[pos:pos+size]
        weight = len(groups)+1-speed
        shape = part[pos:pos+size]
        H *= character([R(x) for x in block], shape, "A")
        xs.extend(x*t**weight for x in block)
        order += weight*sum(shape)
        pos += size
    assert H
    xs.extend(x*t for x in letters[pos:])
    m = len(xs)-pos
    j = len(part)-pos
    assert tuple(part[pos:]) == (1,)*j
    e = prod(1+x*t for x in letters[pos:])
    k = sum(part)
    # Recover each ordinary degree by rational interpolation of the
    # entire B Weyl alternant quotient after simultaneous dilation.
    pts = [QQ(i+1) for i in range(k+1)]
    v = matrix(QQ, [[a**b for b in range(k+1)] for a in pts]).inverse()
    chars = [character([a*x for x in xs], part, "B") for a in pts]
    for loss in range(4):
        f = sum(c*g for c,g in zip(v[k-loss], chars))
        top = order+j-loss
        assert f.degree() <= top
        assert f[top] == H[0]*e[j-loss]*(m-j+loss if loss>=2 else 1)


def corrections():
    R = PolynomialRing(QQ, names="b,r,M")
    b,r,M = R.gens()
    s2 = b+(b+1)*r
    s3 = b-(b+1)*r**2
    # Equation (6) divided by e_j, with sigma_1=-1.
    v2 = (M+1-s2)/(M+2)
    u3 = -v2+s2+s3-M
    f = (-1-4*s3)+3*(M+2)*v2+3*u3
    assert (M+2)*f == (b+1)*(r+1)*((M+2)*r-(M-1))
    S = PolynomialRing(QQ, "t")
    t = S.gen()
    # Reconstruct p directly from the vector ratios, choose its negative
    # square root, and compare the cubic coefficient after dilation.
    x = [QQ(3),QQ(1)/5,-QQ(7),-QQ(2)/3]
    g = (prod(1-2*t*a for a in x) *
         prod(1+2*t*a for a in x).inverse_mod(t**4)-1) % (t**4)
    p = -1-(g/2-g**2/8+g**3/16) % (t**4)
    a = ((1+p)*(1-p).inverse_mod(t**4)) % (t**4)
    assert a-t*a.derivative() == (sum(x)**3-4*sum(z**3 for z in x))*t**3*QQ(2)/3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    corrections()
    layers((1,1,1,1), ())
    layers((3,1,1,1,1), (2,))
    layers((2,2,1,1,1,1), (1,1))
    layers((3,2,1,1,1), (2,))
    print("Four direct B Weyl layer checks and the cubic/multiplicity identities passed.")
