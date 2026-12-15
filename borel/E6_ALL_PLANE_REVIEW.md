# Independent plane check for the minuscule determinant

This note checks the plane obstruction in
[the Lie-plane argument](E6_ALL_PLANE.md). It gives a duality
proof for the finite schemes, and a separate differential descent
using a scalar connection. The only representation used is the
27-dimensional minuscule representation of E6. Work over
\(\mathbb C\), with three variables \(x=(x_1,x_2,x_3)\) in a
vector space \(E\) and a general linear map
\(\phi:E\to\mathfrak g\).

Use the normalized invariant polynomials
\(u=X_5,\ v=X_9,\ A=X_8,\ B=X_{12}\), so that up to a nonzero
constant the determinant is
\[
                    P=v^3+u^2 A v+u^3B.                        \tag{1}
\]
For this normalization see [the determinant coordinates](E6_DETERMINANT_COORDINATES.md)
and [their independent calculation](INVARIANT_LINE_AUDIT.md), §4.
Write the same letters after substitution of \(\phi x\).
The claim is that
\[
               P(\phi x)=s^3+bc,\qquad
        \deg(s,b,c)=(9,9,18),\qquad b\ne0                     \tag{2}
\]
has no solution in homogeneous forms on a general plane.
The variables of the unknown forms have no symmetry imposed.

## 1. Geometry and finite schemes

I use the regular adjoint quotient and uniform position inputs
in [the plane proof](E6_ALL_PLANE.md), §2. Here are checks of
the needed consequences. On the regular locus the adjoint quotient
is smooth, so the singular set of (1) there is exactly \(u=v=0\)
by the derivatives in \(B,v\). The nonregular locus and the
special part \(u=v=4A^3+27B^2=0\) have codimension at least
three, using the dimension of adjoint quotient fibers for the
latter. General planes avoid both. The closure of the regular
part of \(u=v=0\) is irreducible by the Kostant section and
conjugacy in regular fibers. There are no other components
by the codimension of the nonregular set. This is a reduced
complete intersection by generic smoothness and unmixedness.
The same regular-locus test gives smoothness of a general
plane section \(Q=(u=0)\). Irreducibility of (1) follows
from primitivity as a polynomial linear in \(B\) in the
invariant ring and invariance of every irreducible factor
upstairs, by connectedness and absence of characters. Thus
Bertini and transversality give an integral plane curve with
exactly 45 ordinary triples at \(Z=(u=v=0)\), a reduced
complete intersection of degrees 5 and 9. The tangent cubic
there has three different linear factors by the discriminant
test. The plane quintic \(Q\) is smooth of genus six.

The evaluation rank of nonics on \(Z\) is \(55-15-1=39\)
by the complete intersection ideal. The uniform position
theorem applies by cutting the above irreducible
codimension-two locus first to an integral curve in a
general projective three-space, then taking its general
hyperplane section. Consequently every subset of at most
39 points gives independent nonic evaluations.

Suppose (2) at the geometric generic parameter. If \(b\)
is reducible choose an irreducible factor \(f\) of degree
\(e\le4\), and otherwise put \(f=b,\ e=9\). Thus
\(P=s^3+fg\) with \(\deg g=27-e\). The forms \(f,s\)
are relatively prime by integrality of the plane curve.
Set
\[
                   D=(f,s^2),\qquad W=(f,s^2,g)
\]
as projective finite schemes. All partial derivatives of
\(P\) vanish on \(W\), so its support is among the triples.
At a point of \(W\), both \(f\) and \(g\) vanish and one
must be smooth. If both had order at least two, the cubic
term would be a cube or zero. On the smooth branch of one
of these forms, one derivative of \(P\) has order exactly two.
Indeed the two binary quadrics obtained by differentiating
the ordinary cubic initial have no common projective zero.
This bounds the length of \(W\) at that point by two.

If the support has at most 38 points, the restriction
\[
              H^0(\mathbb P^2,\mathcal O(14))
                    \longrightarrow H^0(W,\mathcal O_W(14))   \tag{3}
\]
is onto. To see this, restrict first to \(Q\). Since \(f\)
is irreducible and \(e\ne5\), the subscheme \(W\cap Q\)
has length at most \(5e\le45\). The bundle
\(\mathcal O_Q(14)(-W\cap Q)\) has degree at least 25,
so \(H^1\) vanishes. Sections of \(\mathcal O_Q(14)\)
lift to the plane. The residual scheme to \(Q\) in \(W\)
is reduced and supported on at most 38 points. Indeed in
each length-two local ring the image of \(u\) either vanishes
or spans its one-dimensional maximal ideal, and the colon
by \(u\) gives respectively the empty scheme or one simple
point. The remaining evaluations can thus be supplied by
\(u\) times arbitrary nonics using uniform position. This
also handles tangencies without counting how often a
particular tangent direction occurs.

For use below here is a direct duality verification of
\[
  \deg a\le e+1,\quad ag\in(f,s^2)
                 \quad\Longrightarrow\quad f\mid a           \tag{4}
\]
when (3) holds. It suffices to treat degree \(e+1\) by
multiplying smaller forms by something prime to \(f\).
The dualizing sheaf of the finite complete intersection
\(D\) is \(\mathcal O_D(e+15)\). Its trace gives a perfect
pairing of degrees \(e+1\) and 14 on \(D\). Moreover the
trace kills restrictions of plane forms of degree \(e+15\).
Indeed the Koszul sequence twisted by \(e+15\) has left
term \(\mathcal O(-3)\). The connecting map to
\(H^2(\mathcal O(-3))\) is the dualizing trace up to the
choice of scalar, by the adjunction isomorphism obtained
from this same sequence. Equivalently its dual takes the
constant one to the constant one on \(D\).

Now \(a|_D\) annihilates the ideal of \(W\) in \(D\),
since that ideal is generated locally by \(g\). Its pairing
with every degree-14 section on \(D\) therefore depends only
on restriction to \(W\). By (3) those restrictions lift
to the plane, where the product has zero trace. Perfection
gives \(a|_D=0\). The homogeneous complete intersection
ideal is saturated, and \(e+1<18\), proving (4).

## 2. Differential operators and exact descent

If the solutions occurred densely, the polynomial identity
and the factorization choices would give a solution over a
finite extension of the generic parameter field by
constructibility and taking a closed point in the generic
fiber. Work on a small complex ball in the full coefficient
space on which one branch of all this data is holomorphic.
Such a ball exists after restricting to the étale locus.
The coordinates of \(\phi\) are the three columns
\(\phi_i\in\mathfrak g\). Let \(\partial_{i,w}\) differentiate
in column \(i\) along \(w\in\mathfrak g\). Use three kinds of
derivations on the joint variables:
\[
\begin{split}
  \xi_{ij,w}&=x_j\partial_{i,w}-x_i\partial_{j,w},\\
  L_M&:\quad(\dot\phi,\dot x)=(-\phi M,Mx),
                                      \quad M\in\mathfrak{sl}(E),\\
  D_Y&:\quad(\dot\phi,\dot x)=([Y,\phi],0),
                                      \quad Y\in\mathfrak g .
\end{split}                                                     \tag{5}
\]
The first two fix \(\phi x\) and the last follows an adjoint
orbit. Hence they all kill each ambient invariant after
evaluation. The first raises homogeneous \(x\)-degree by one,
the others preserve it.

We need two versions of polynomial descent.

**Exact version.** Suppose \(F(x,\phi)\) is homogeneous of
degree \(r\) in \(x\), holomorphic in \(\phi\) on the ball,
and \(\xi_{ij,w}F=0\). Then
\[
                         \partial_{i,w}F=x_i F_w
\]
for one common polynomial \(F_w\) in \(x\) of degree \(r-1\).
This follows by coprimality of the variables. Each \(\xi\)
commutes with every column derivative and kills \(x_i\),
so kills \(F_w\) too. Induction gives zero for every
column derivative of order \(r+1\). Consequently \(F\) is
polynomial also in the coefficients of \(\phi\), of total
degree at most \(r\) in those coefficients. These identities
now hold on the entire coefficient space. If also \(L_M F=0\)
for every traceless \(M\), then
\[
                            F=F_0(\phi x)
\]
for a homogeneous polynomial \(F_0\) of degree \(r\) on
\(\mathfrak g\). Indeed at \(x=e_1\) the first identities
make \(F\) a function of the first column only. The connected
group \(\mathrm{SL}(E)\) acts transitively on nonzero vectors
and gives the formula everywhere by polynomiality.
The further conditions \(D_YF=0\) give adjoint invariance.

**Divisibility version.** Suppose a nonzero homogeneous
\(f\) of degree \(e\) in \(x\), holomorphic in the parameters,
divides each of its derivatives in (5). Then up to a nowhere
zero scalar function of the parameters on a smaller ball,
\(f\) comes from a homogeneous invariant of degree \(e\).

To prove this, write \(\xi_{ij,w}f=\ell_{ij,w} f\) with
\(\ell_{ij,w}\) linear in \(x\). The coefficients may be
taken holomorphic on shrinking the ball, by linear division
of forms of fixed degree. The identity
\[
                  x_k\ell_{ij,w}+x_i\ell_{jk,w}
                              +x_j\ell_{ki,w}=0
\]
for three distinct indices gives
\(\ell_{ij,w}=x_j c_{i,w}-x_i c_{j,w}\), where the \(c\)'s
are scalar functions of \(\phi\), linear in \(w\). This
follows directly by comparing the six quadratic coefficients.
Put \(\nabla_{i,w}=\partial_{i,w}-c_{i,w}\). Then
\[
                       \nabla_{i,w}f=x_i f_w .
\]
The commutator of two such operators is scalar multiplication
by a function of \(\phi\). Applied to \(f\), it vanishes at
\(x_i=x_j=0\), also when the two column labels agree.
One may choose the original coordinate basis so that \(f\)
is nonzero at each coordinate point at the center of the ball,
and shrink again. This choice is permitted since the kernel
operators in (5) transform into linear combinations of each
other under coordinate changes. Hence every commutator is
zero. The one-form with coefficients \(c_{i,w}\) is closed.

Choose a nonvanishing holomorphic scalar \(a(\phi)\) with
\(\partial_{i,w}\log a=c_{i,w}\) locally. Then \(F=f/a\)
is killed by all \(\xi\). By the exact version it is a
polynomial in the parameters. It has no nonconstant common
factor purely in those parameters. Indeed if an irreducible
parameter polynomial divides all coefficients, the equations
\(\xi F=0\) imply, after removing its full multiplicity,
that this polynomial divides its own \(\xi\)-derivatives.
Their parameter degrees are strictly smaller, so all those
derivatives vanish. For a parameter-only polynomial this
forces all ordinary parameter derivatives to vanish.

Therefore \(F\) is primitive over the polynomial ring in
\(\phi\). The divisibilities by \(F\) of \(L_MF,D_YF\)
still hold over the parameter function field. To see this,
on the ball their ratios are scalar in \(x\), and comparing
any nonzero coefficient gives a rational ratio. By Gauss's
lemma these ratios are polynomials in the parameters.
Neither derivation increases parameter degree, so the
ratios are constants. The two Lie algebras in question
are perfect. A common eigenvector for either one must have
zero eigencharacter, since every commutator kills it.
Thus \(L_MF=D_YF=0\), proving the divisibility version.
The reparametrizations in (5) are important here because
the fixed-\(x\) variations alone only control dependence
on the columns.

## 3. Excluding the two cases

Differentiate \(P=s^3+fg\) by every derivation \(\delta\)
in (5). This gives \(g\,\delta f\in(f,s^2)\).
If \(W\) has at most 38 support points, (4) gives
\(f\mid\delta f\). Hence \(f\) is, up to a parameter scalar,
the restriction of an ambient invariant \(F_0\) of degree
\(e\le4\) or \(e=9\).

The invariant is irreducible since the general restriction
is irreducible and positive-degree homogeneous factors would
restrict nontrivially with unchanged degree. In particular
\(u\) is not a factor. Its expression in the basic invariants
is independent of \(B\) by degree. On the nonempty smooth
part \(F_0=0,\ u\ne0\) of the quotient, one can solve
\(P=0\) uniquely for \(B\) and the two equations meet
transversely there, by \(P_B=u^3\). More explicitly take
a smooth point of \(F_0=0\) in the five other coordinates
with \(u\ne0\), then choose \(B\). The regular adjoint
quotient lifts this to a smooth transverse part of the
ambient codimension-two intersection. Its projectivized
closure meets a general projective plane in this good open,
transversely, by dimension and Bertini. But at a point of
\(P=f=0\) on the plane one has \(s=0\) and \(dP=g\,df\).
This contradicts transversality. The invariant \(F_0\)
here is fixed while the plane ranges through an analytic
open, which meets every nonempty Zariski open.

Finally suppose \(W\) is supported on at least 39 points.
Both \(s\) and \(f\) then vanish on all of \(Z\) by §1.
For \(e<9\) multiply \(f\) by a form of complementary
degree nonvanishing on \(Z\) to obtain this conclusion.
There is no nonzero form of degree at most four in the
ideal of \(Z\). Thus \(e=9\), and after normalization write
\[
                f=v+uT,\qquad s=\alpha f+uR
\]
with \(T,R\) quartics. The coefficient of \(v\) in \(f\)
must be nonzero by irreducibility. These decompositions
vary holomorphically by uniqueness in the degree-nine
ideal. Reducing (1) modulo \(f\) and canceling \(u^3\),
which is prime to \(f\), gives
\[
                       B-T^3-AT-R^3=f C                        \tag{6}
\]
for a cubic \(C\).

The three forms \(f,R^2,3T^2+A+uC\) have no common projective
zero. Otherwise, rewriting (1) by (6) gives
\[
 P=f^3-3uTf^2+u^2 f(3T^2+A+uC)+u^3R^3 .
\]
At such a zero every term and every first derivative
vanishes. Therefore \(u=v=0\). Now (6) and the third
equation give \(B=T^3+AT\) and \(3T^2+A=0\), contradicting
\(4A^3+27B^2\ne0\) at an ordinary triple. In particular the
three forms are a regular sequence in the three-variable
polynomial ring.

For each \(\delta\) in (5) we have
\[
          (3T^2+A+uC)\delta T+3R^2\delta R+f\delta C=0 .
\]
Modulo the other two terms each regular-sequence member is
a nonzerodivisor. The degrees of the three derivatives are
at most \(5,5,4\), whereas all three forms have degree at
least eight. All derivatives therefore vanish. By exact
descent \(T,R,C\) are restrictions of ambient invariant
forms of degrees \(4,4,3\). The quartics must be scalar
multiples of \(X_2^2\), and the cubic vanishes. Now (6)
would give a polynomial identity for all of \(\mathfrak g\)
by varying the coefficients in the open ball. This
contradicts algebraic independence of \(B\) from \(A,X_2\).

The calculation treats only the stated plane obstruction.
Its use for paths and arithmetic requires the additional
geometry in the main note. The finite-scheme and differential
arguments here are project deductions using the standard
inputs cited there.
