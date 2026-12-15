# The outer angular pencils at E6 string roots

## Statement

This is a project deduction about a specific obstruction in the
upper-string argument. It uses Weyl character theory, the
Jacobi–Trudi formula, and elementary algebra. The assertion concerns
the **angular pencil** itself. Passage from the full torus Jacobian
to this pencil requires the edge expansion separately.

Delete an active leaf and its active neighbor in E6, with the four
remaining nodes inactive. For \(13\) the residual system is A4
and the neighbor attaches at the exterior square. For \(24\)
the residual system is A2 times A2 and the attachments are defining
weights after orienting each factor. Use Bourbaki indices.
Diagram symmetry covers \(56\) as well. Write \(\nu\) for the
sum of the attachment weights and put
\[
 P=\chi_\nu,\qquad Q_{\rm red}=\chi_{n\nu},\qquad
 Q_{\rm blue}=\sum_b\chi_{(n+1)\nu-\alpha_b},
\]
where \(b\) runs through the inactive neighbors of the active
neighbor. The colors refer to the arrivals when a nonreal string
root \(\zeta\) has \(\zeta^n\ne1\) or \(\zeta^n=1\), respectively.

**Proposition.** In both diagrams and for either \(Q\), for every
integer \(n\ge2\), the pencil
\[
                         \det(zD^2P-D^2Q)
\]
has no divisor of positive \(z\)-degree monic in \(z\) with Laurent
polynomial coefficients in the angular torus. Here \(D\) means
logarithmic differentiation. The assertion holds after pullback by
any connected finite torus isogeny and under nonzero constant
rescalings of the two matrices. It also holds after inverting
each defining character appearing in the tensor, or the exterior
square character in dimension five. In particular the blue proof
covers the entire required range \(n\ge3\).

We first force a monic factor to contain a whole simple-component
block of tangent directions at the identity. A single pole test
then rules out the radial root in that block. This avoids having to
prove a pole on every perpendicular eigenspace, which can fail in
a tensor product.

## 1. The tangent cone

Work on the simply connected angular torus or a finite cover.
Use the traceless log coordinates \(x_1,\ldots,x_m\) in each
simple component, where \(m=5\) for the exterior square and
\(m=3\) for each of the tensor factors. At the identity
\(D^2P\) and \(D^2Q\) are positive scalar multiples of the
standard form. In the tensor case there is no cross term, and
the same scalars apply on both components by interchange.
Write \(z_0\) for the ratio of the \(Q\) scalar to the \(P\) scalar.

For any character here, its third moment on each component is
a multiple of \(\sum x_i^3\), since this spans the symmetric cubics
on the traceless space. No mixed cubic occurs, by absence of
invariant linear functions. On the cocharacter
\[
                      v=(m-1,-1,\ldots,-1)
\]
of one component write \(r\) for the third moment divided by the
second. This determines the cubic scalar relative to the quadratic
one, since \(\sum v_i^3/\sum v_i^2=m-2\).
For \(P\) the ratio is \(1\) in both diagrams. For \(Q\) it is
as follows, with the computation justified in §3.

| \(m\) | red | blue |
|---|---|---|
| 5 | \((2n+5)/7\) | \(6(n+1)(n+6)/(7(3n+13))\) |
| 3 | \((2n+3)/5\) | \((n+4)(4n+1)/(5(2n+5))\) |

All four are strictly greater than one for \(n\ge2\).
Thus near \(z=z_0,x=0\) the linear matrix term on each component,
up to a common nonzero scalar, is the compression to the traceless
space of
\[
               \operatorname{diag}(\delta+\gamma x_i),\qquad
       \delta=z-z_0,\qquad \gamma=z_0(1-r)/(m-2)\ne0 .
\]
The initial of the determinant is the product of the determinants
of these blocks. Indeed the product is nonzero already at \(x=0\)
as a polynomial in \(\delta\). In a basis \(e_i-e_m\) each
determinant is \(e_{m-1}(u_1,\ldots,u_m)\), the elementary symmetric
polynomial with \(u_i=\delta+\gamma x_i\). These are independent
linear coordinates for \(\delta\) and this component. The polynomial
is irreducible, being linear in \(u_m\) with relatively prime
coefficients \(\prod_{i<m}u_i\) and \(e_{m-2}(u_1,\ldots,u_{m-1})\).
The two tensor factors are distinct irreducibles in the larger
polynomial ring, as the angular variables they depend on are
different.

A monic Laurent factor of positive degree specializes at \(x=0\)
to a positive power of \(\delta\). Its local initial must therefore
contain at least one whole block determinant, by multiplicativity
of initials. These arguments take place in ordinary analytic log
coordinates and are unchanged by an isogeny, which gives an invertible
linear change in the logarithms.

## 2. Forcing a radial root and excluding it by a pole

Take the indicated line \(x=\tau v\) in a selected component,
holding the other component at the identity when present. The
symmetry of the last \(m-1\) letters splits off the line of \(v\).
The distinct first derivatives of the roots from this block
in the variable \(\tau\) are
\[
               -\gamma(m-2)\quad\text{and}\quad \gamma .
\]
Indeed the compression of \(\operatorname{diag}(v_i)\) has those
unscaled eigenvalues \(m-2,-1\) on the radial line and perpendicular,
respectively. The other block if present gives derivative zero.

It follows that the monic factor contains the radial root on this
line. For detail, substitute \(\delta=\tau h\) and cancel the
initial powers of \(\tau\) in the factor and its complement.
The specialization of every tangent block has nonzero top
\(h\)-coefficient, and the radial root is simple and belongs to
the selected initial alone. The complement is a unit at that root
after this substitution. Thus the actual radial root, analytic
near the identity, vanishes on the selected factor. It equals
\[
                      z_\parallel=\frac{D_v^2 Q}{D_v^2 P}
\]
on the line by symmetry and hence is a rational function there.
The vanishing is therefore a rational identity.

Put the torus letters on this component equal to
\((a^{m-1},a^{-1},\ldots,a^{-1})\) and let \(y=a^m\).
On a finite cover take a further power of \(a\) so the cocharacter
lifts. The denominator is
\[
 D_v^2P=
 \begin{cases}
 a^{-2}(24+36y),&m=5,\\
 3a^{-1}(2+4y),&m=3 .
 \end{cases}
\]
Use \(y_0=-2/3,-1/2\) respectively. In §3 we compute, with
\(d=2n,2(n+1)\) for the two colors in dimension five or
\(d=n,n+1\) in dimension three,
\[
        a^d D_v^2Q\big|_{y=y_0}=c(n)\,[f(n)+y_0^n g(n)],
                       \qquad c(n)>0,\quad f(n)>g(n)>0.
\]
Thus the radial root has a genuine pole at a finite nonzero torus
point, also on every power cover. It cannot satisfy a monic
equation over the Laurent ring of the line. Inverting the specified
characters causes no issue. They are units at the identity and at
the pole, since the defining character there is proportional to
\(y_0+2\) in dimension three and the exterior square character to
\(4y_0+6\) in dimension five. This proves the proposition.

## 3. Exact formulas and verification in the unbounded parameter

Here are \(c,f,g\), with all entries read as polynomials in \(n\).

* For \(m=5\), red,
  \[
  c=\frac{3(n+2)(n+3)^2(n+5)}{625},\quad
  f=25n^2+15n-16,\quad g=4(5n+4).
  \]
* For \(m=5\), blue,
  \[
  \begin{aligned}
  c&=(n+2)/625,\\
  f&=200n^5+3020n^4+15567n^3+32020n^2+21433n-240,\\
  g&=4(15n^4+177n^3+725n^2+1023n+60).
  \end{aligned}
  \]
* For \(m=3\), red,
  \[
    c=(n+1)^2(n+2)(n+3)/9,\qquad f=3n-2,\qquad g=2 .
  \]
* For \(m=3\), blue,
  \[
    c=(n+1)(n+2)/18,\qquad f=15n^3+98n^2+133n-30,\qquad
    g=2(2n^2+10n+15).
  \]

In each row \(f-g\) has positive coefficients in \(n-2\).
We specify a short exact certificate of the identities for all
\(n\). The following operations reproduce it, with code in the
[independent checker](tools/check_e6_all_outer.py).

Let \(h_j=h_j(y,1^{m-1})\) be complete homogeneous polynomials and
write \(a^d Q=q(y)\) on the line. In dimension five the partitions
are \((n,n)\) and \((n+1,n,1)\), respectively. In the tensor case
take the two rows \((n)\) and \((n)\) on the two factors for red.
For blue use the sum of \((n,1)\) paired with \((n+1)\) and its
interchange. This follows by subtracting the indicated simple root
in the partition coordinates. The Jacobi–Trudi expressions for
\(q\) in the order of the four cases above are
\[
 \begin{aligned}
 &h_n^2-h_{n-1}h_{n+1},\\
 &h_{n+1}h_nh_1-h_{n+1}^2-h_{n+2}h_{n-1}h_1+h_{n+3}h_{n-1},\\
 &\binom{n+2}2 h_n,\\
 &\binom{n+3}2 h_1 h_n+\left(n(n+2)-\binom{n+3}2\right)h_{n+1}.
 \end{aligned}
\]
The normalized \(k\)-th moment is
\((my\partial_y-d)^k q\). At \(y=1\) the order-\(j\) ordinary
derivative of \(h_l\) is
\(j!\binom{l+m-1}{m-1+j}\) by the generating function.
Hence the second and third moments there are polynomials of degree
at most 10 and 11 in \(n\). Clearing the denominators in the
moment ratio table gives polynomial identities of degree at most 12.

At \(y\ne0,1\) use partial fractions in the generating variable
for \((1-yT)^{-1}(1-T)^{1-m}\). This gives
\[
                   h_l=U(l,y)+V(y)y^l ,
 \qquad \deg_l U\le m-2 .
\]
In the first two expressions for \(q\) the \(V^2\) terms cancel
identically, also before differentiating. In either tensor formula
there is only one factor with growing index. It follows after
two differentiations and evaluation at \(y_0\) that the result is
\(F(n)+y_0^n G(n)\) with both degrees at most eight. This holds
also for the proposed answers. Their difference is annihilated
by the monic recurrence \((E-1)^9(E-y_0)^9\) in the forward shift
\(E\). Therefore checking the eighteen consecutive values
\(n=2,\ldots,19\) proves every identity above in the full range.

For each value the checker forms the four expressions with
\([y^j]h_l=\binom{l-j+m-2}{m-2}\) for \(0\le j\le l\).
It independently recovers the coefficients by interlacing
\({\rm GL}_m\) to \({\rm GL}_{m-1}\) and using the Weyl dimension
formula for each interlacing weight. All comparisons use exact
integers and fractions. Run from the borel directory.

~~~sh
python -B tools/check_e6_all_outer.py
~~~

This proves the angular exclusion without a rank or label cutoff.
The argument does not claim global irreducibility of a full
character determinant from this exclusion alone.
