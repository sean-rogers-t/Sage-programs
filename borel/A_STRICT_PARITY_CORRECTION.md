# First harmonic correction to the product model

This is a conditional obstruction for the [anisotropic reciprocal
test](A_STRICT_PARITY_NEWTON.md). It uses a polynomial identity in
arbitrary dimension. Its hypotheses include the indicated correction
order, and its conclusion is **not** an unconditional classification
of the remaining lifts. All arguments are project deductions over
characteristic zero.

## A harmonic identity that cannot hold

Let \(d\ge2\), \(r^2=\sum x_i^2\), and \(S=x_1\cdots x_d\).
For arbitrary homogeneous polynomials \(H_j\) of degrees \(jd+2\)
harmonic in the ordinary Euclidean metric, no finite sum satisfies
\[
                r^2=\sum_{j\ge0}\frac{H_j(x)}{S(x)^j}.
 \tag{1}
\]
The same applies after an orthogonal coordinate change, translating
the common origin, or multiplying \(S\) by a nonzero scalar with the
obvious rescalings.

Use the Fischer pairing, in which distinct monomials are orthogonal
and \(x^\alpha\) has squared norm \(\alpha!\). Multiplication by
\(r^2\) is adjoint to \(\Delta\), and multiplication by \(S\)
to \(D=\partial_1\cdots\partial_d\).
We construct homogeneous \(F_j\) of degree \(jd+2\) with
\[
           F_0=r^2,\qquad DF_{j+1}=F_j,\qquad r^2\mid F_j .
 \tag{2}
\]
They are symmetric under coordinate permutations and have exponent
parity \(j\) in **each** coordinate. If the sum ends at \(J\),
multiply (1) by \(S^J\) and pair with \(F_J\). The right side
vanishes term by term by (2), while the left gives
\(\langle r^2,r^2\rangle>0\), proving the claim.

### Construction of the functionals

Write \(y_i=x_i^2,\ \ell=\sum y_i\). For the even step \(2l\)
we seek \(F_{2l}=f(y)\) of degree \(m=ld+1\) in \(y\). The odd
step is then forced:
\[
      F_{2l+1}=S\,Jf,\qquad
      J=\prod_{i=1}^d (1+2y_i\partial_{y_i})^{-1}.
\]
Thus we need \(f,Jf\) both divisible by \(\ell\).
For \(l=0\), take \(f=\ell\). For \(l>0\), \(DF_{2l}=F_{2l-1}\)
fixes precisely the coefficients of \(f\) at **interior**
multiindices, those with every part positive. The coefficients
with some zero part are free. Everything prescribed is symmetric.

We claim the map on symmetric boundary-supported polynomials
\[
             f\longmapsto (f\bmod\ell,\ Jf\bmod\ell)
 \tag{3}
\]
is onto the two symmetric degree-\(m\) quotient spaces.
This will let us cancel any restriction of the interior terms.
Use the Fischer pairing in \(y\), with dual variables \(z\).
The dual of the quotient by \(\ell\) consists of homogeneous
polynomials killed by \(\sum_i\partial_{z_i}\), equivalently
invariant under simultaneous translation. Symmetric duals may
be used by averaging. Failure of surjectivity would give a
nonzero pair \(A,B\) of symmetric translation-invariant polynomials
with
\[
      B_\alpha=-\prod_i(2\alpha_i+1) A_\alpha
             \qquad\text{whenever }\min\alpha_i=0 .
 \tag{4}
\]
This follows since \(J\) is diagonal and the coefficients are
symmetric. Translation invariance recovers a polynomial from its
restriction at any \(z_i=0\). Thus for every \(i\)
\[
       -B(z)=\prod_{k\ne i}
           \left(1+2(z_k-z_i)\partial_{z_k}\right) A(z) .
 \tag{5}
\]
The formula is obtained by computing the indicated diagonal operator
on \(z_i=0\) and translating by \(-z_i\).

Introduce a scalar \(u\) and form the polynomial
\[
 W(u)=\sum_{J'\subsetneq\{1,\ldots,d\}} 2^{|J'|}
             \prod_{j\in J'}(z_j-u)\ \partial_{J'} A(z),
 \qquad \partial_{J'}=\prod_{j\in J'}\partial_{z_j}.
\]
It has degree at most \(d-1\) in \(u\). At **all** \(d\) distinct
arguments \(u=z_i\) over the rational function field, (5) gives
the same value \(-B\). Hence \(W(0)=-B\). The diagonal operator
\(A\mapsto W(0)\) has multipliers
\[
                 w_\alpha=\prod_i(2\alpha_i+1)-\prod_i 2\alpha_i .
\]
In particular both \(A\) and \(wA\) are translation invariant,
where \(wA\) denotes this diagonal operation.

If \(d=2\), a degree-\(m\) translation-invariant polynomial is
a multiple of \((z_1-z_2)^m\). Here \(m=2l+1\) is odd, so symmetry
already gives zero. For \(d\ge3\), suppose \(A\ne0\) and choose the
lexicographically largest decreasing partition \(\alpha\) in its
support. Decrease a smallest positive part \(a\) by one to obtain
\(\gamma\). In the coefficient at \(\gamma\) of
\(\sum_i\partial_{z_i} A=0\), increasing any other already positive
part would give a lexicographically larger partition than \(\alpha\).
Only restoring the part or increasing an originally zero part can
contribute. If \(a=1\) these possibilities all represent \(\alpha\),
which is impossible. If \(a>1\), the only possible second partition
\(\alpha'\) replaces \((a,0)\) by \((a-1,1)\). In the absence
of any originally zero part there is already a contradiction.
Otherwise the multipliers differ:
\[
        w_{\alpha'}-w_\alpha=
          4(a-1)\left(\prod_{\rm other}(2\alpha_i+1)
                              -\prod_{\rm other}2\alpha_i\right)>0 .
\]
Thus the two translation identities for \(A,wA\) force the
coefficient at \(\alpha\) to vanish. This contradiction proves
\(A=0\), then \(B=0\) by (4) and translation.
This proves (3), the recursion, and (1).

A binary alternative is useful. For \(d=2\) one can replace \(S\)
by **any** nonzero real homogeneous harmonic polynomial of degree
\(s\ge2\) and \(jd+2\) by \(js+2\). Rotation through \(\pi/s\)
negates \(S\). On harmonic binary forms of degree \(js+2\) the
two complex eigenvalues of the rotation are
\((-1)^j\exp(\pm 2\pi i/s)\). Thus averaging over the cyclic
group annihilates every quotient in (1), while preserving \(r^2\).

## The obstruction

Normalize the [Newton model](A_STRICT_PARITY_NEWTON.md) by a
nonzero scalar. Write \(k=m-N>0,\ \beta=k/N\),
let \(T(t)\) be monic of degree \(N\), and take \(T^\beta\)
polynomial. Let
\[
 R=S(X)T(t)-1,\qquad
 Q_0=(1+\beta)T^\beta-\beta S(X)T^{\beta+1} .
\]
Here \(S\) is a nonzero real scalar multiple of the coordinate
product in \(d\ge2\) variables with \(s=d\), or in two variables
any nonzero real homogeneous harmonic form of degree \(s\ge2\).
Assume \(R\) irreducible over the complex numbers. In the
[Newton theorem](A_STRICT_PARITY_NEWTON.md) one can absorb the
constant \(a\) by rescaling \(S\); for real \(Q\), monic \(T\)
and real choice of \(S\), the normalized \(a\) is real as well.

Suppose a polynomial \(Q_1(X,t)\) and a rational function \(M(X)\)
satisfy
\[
            \Delta_X Q_1=-\partial_t^2 Q_0,\qquad
            Q_1\equiv M(X)T^\beta\pmod{R}
               \quad\text{in }\mathbb C(X)[t].
 \tag{6}
\]
**Theorem.** If \(N\ge3\), necessarily
\[
                       dN=2s(k-1).
 \tag{7}
\]
In particular for the coordinate product one must have
\(N=2(k-1)\), so \(N\) is even and
\(\beta=1/2+1/N\). A stationary sheet of odd algebraic degree
\(N\ge3\) cannot satisfy (6) in this model.

For the proof let \(u=T(t)^{1/N}\) be the monic Laurent
determination at infinity. Thus \(t=u+O(1)\) with a convergent
or formal expansion in descending powers. In this variable
\(T^\beta=u^k\), up to a common choice of scalar absorbed in
\(Q_0\). Work on \(R=0\), with \(X=z x\) for general \(x\)
and \(z\to0\). Then \(u^N=z^{-s}/S(x)\) and **all** determinations
are available. Since the second identity in (6) holds modulo
\(R\), the sum of terms of \(Q_1\) with powers of \(u\) congruent
to \(k-2\bmod N\) vanishes there. This is projection to that
character of the \(N\)th roots of unity, and \(k\) is in a
different residue class. In fact this particular argument about
residue classes uses only \(N\nmid2\).

Use
\[
         \Delta_X r^2=2d,\qquad
         \Delta_X(r^2 S)=2(d+2s)S .
\]
A particular solution for \(Q_1\) is
\[
   -\frac{1+\beta}{2d}\,r^2\partial_t^2(T^\beta)
    +\frac{\beta}{2(d+2s)}\,r^2 S\partial_t^2(T^{\beta+1}).
 \tag{8}
\]
The remainder has harmonic \(X\)-coefficients also after changing
to \(u\), since the change is independent of \(X\). In the
chosen residue class extract the order of \(z^2u^{k-2}\),
dividing by that monomial. A remainder coefficient of
\(u^{k-2+jN}\) contributes precisely its homogeneous part of
degree \(js+2\), divided by \(S(x)^j\). Negative \(j\) contribute
nothing except possibly \(j=-1,s=2\). In that exceptional situation
the contribution is a constant times \(S(x)\), itself a degree-two
harmonic term. Only finitely many \(j\) occur, since the Laurent
series is bounded above.

From (8) the two highest powers of the separate terms give
\[
    \left(-\frac{(1+\beta)k(k-1)}{2d}
            +\frac{\beta m(m-1)}{2(d+2s)}\right) r(x)^2 .
\]
Indeed the \(t\)-derivatives have leading terms
\(k(k-1)u^{k-2}\) and \(m(m-1)u^{m-2}\), and
\(S(zx)u^N=1\). If \(k=1\) the first derivative expression
vanishes identically. All lower terms in the selected class
drop further in this extraction. By (1) the displayed coefficient
must vanish. Using \((1+\beta)k=\beta m\) gives (7).
Conversely if (7) holds and \(T=t^N\), (8) itself vanishes
on \(R\). Thus the equality case cannot be discarded by (6)
alone.

## When the correction equation is justified

One way to obtain (6) is to have a first-order parameter \(a\)
with
\[
     (\Delta_X+a\partial_t^2)(Q_0+aQ_1+O(a^2))=0
                       \pmod {a^2}.
\]
Suppose also that \(P_i=P_{i,0}(X)+aP_{i,1}(X)+O(a^2)\)
are independent of \(t\) through first order. If the stationary
identity with \(h(P)=c\prod |P_i|^{-b_i}\) persists over a
general root of \(R\), differentiation gives the second identity
in (6) with \(M=-\sum b_i P_{i,1}/P_{i,0}\). The variation
of the stationary argument drops out since \(Q_{0,t}=0\) on
\(R\), and \(Q_0=T^\beta\) there.

This calculation does **not** permit ignoring earlier Puiseux
terms in an actual deformation. Those can change the stationary
value at the order where the Laplacian correction first appears.
A simultaneous change of the tangential outputs depending on
\(t\) may also change the residue class in (6). The result
therefore tests proposed extensions of the product model. It
does not show that every competing arc has these hypotheses.

## A linear stationary factor

The case \(N=1\) needs a separate argument, since the angular
response now occurs in the same residue class. Suppose
\(S=x_1\cdots x_d\) up to a real scalar, \(d\ge2\), in exactly
these \(d\) variables. In addition to (6), assume
\[
                    M=\sum_i c_i \frac{B_i(X)}{P_i(X)}
\]
with the \(B_i\) harmonic polynomials and the \(P_i\) nonzero
monomials dividing \(S\) up to nonzero constants. This includes
all the possible zeroth-order factors if the squarefree product
in the Newton theorem is \(S\).

**Theorem.** Under these hypotheses the correction (6) is
impossible for \(N=1\).

Translate \(t\) so \(T=t\). In the extraction used above,
\(t=1/S\). The right side now contributes precisely the degree-two
part of \(M/S^2\) in ordinary scaling, hence a term of the form
\[
                     \frac{1}{S^3}\sum_i c_i
                      \frac{S}{P_i}\,B_{i,\,2d+2+\deg P_i}.
 \tag{9}
\]
Here the subscript selects the homogeneous degree.
One may arrange the functionals of (2) with
\[
                    F_3=c_* S(r^2)^{d+1},\qquad c_*\ne0 .
\]
Indeed set \(F_j=D^{3-j}F_3\) for \(0\le j<3\).
The polynomial \(F_2\) is divisible by \(r^2\) since \(D\)
has order \(d\). By symmetry and parity \(F_1\) is a multiple
of \(Sr^2\), and \(F_0\) a multiple of \(r^2\). These multiples
are nonzero, as is seen by differentiating the monomial
\(x_1^5 x_2^3\cdots x_d^3\) in \(F_3\), with no cancellation.
Choose \(c_*\) to normalize \(F_0\), then extend beyond \(F_3\)
by the construction starting at \(l=2\).

Pairing the numerator of (9) with \(F_3\) now gives zero. For
each term transfer multiplication by \(S/P_i\) to the adjoint
constant-coefficient differential operator on \(F_3\). Its order
is at most \(d\), so the result is still divisible by \(r^2\) and
pairs to zero with the harmonic homogeneous component of \(B_i\).
Consequently the same resonance (7) is necessary, which would
give \(1=2(k-1)\), impossible for an integer \(k\).

In particular this rules out the specified first correction for
the models \(Q_0=2t-t^2xy\) and \(Q_0=t^4(5-4txyz)\) in their
respective two and three active variables, provided the input
perturbations have the form above. It does not rule out the
unperturbed [strict-mass model](A_STRICT_CONTACT_POLES.md).
Additional variables can change the ambient Laplacian even when
the original model is independent of them. Restricting a harmonic
perturbation to the original active space need not preserve its
harmonicity.

## Exact controls

From the library directory run
[the independent symbolic checks](tools/check_a_strict_parity_newton.py)
with Python and SymPy. The script checks six stationary and
Poisson profiles, including nonreal limiting centers and a resonance.
It verifies (3) directly by rational matrix ranks for \(2\le d\le5\),
\(1\le l\le3\), without using the multiplier argument, and checks
the special initial lifts in dimensions two through four. These
finite tests are separate from the proofs above.
