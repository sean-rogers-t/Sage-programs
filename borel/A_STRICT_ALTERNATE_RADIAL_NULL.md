# The residual line with only even endpoint exponents

**Theorem.** In the real strict comparison for
\(\mathrm{SL}_n,\ n\ge7\), consider the
[remaining unscaled radial line](A_STRICT_CONTACT_RADIAL_LINE.md)
with \(q=0,\ C<\rho,\ p<\rho\) and
[polynomial degree two](A_STRICT_RADIAL_CUBIC.md).
Assume the leading shift points at infinity are
noncollinear. Then the endpoint weight \(A_1\) is positive.

This project deduction uses the actual trace-normalized
character gradient on the effective torus. The real form
of the argument and the variation of the full marked normal
are essential. Work over the algebraic closure \(L\) of
the angular coefficient field, retaining the real structure
when indicated. Keep \(r=n-1\), \(A=\sum a_i\),
\(Z_i=P_i(t)+u+b_i h\) and \(N=[L(t,u,h):L(t)]\).
We use the [endpoint distributions and genericity](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
and the [reciprocal spanning theorem](A_STRICT_RADIAL_GENUS.md).

## Descent to a rational curve

Suppose \(A_1=0\). All pole degrees above infinity and
all orders above zero belong to \(\{0,2\}\). In particular
\(A_0=A_2+1\). Both fibers are unramified by the
[real endpoint argument](A_STRICT_RADIAL_DEGREE.md).
At an infinity place write
\[
             (u,h)=t^2 T+t U+O(1).
\]
For a slot of pole degree zero, the two equations are
\[
        p_{i2}+(1,b_i)T=0,\qquad
        p_{i1}+(1,b_i)U=0,
\]
with \(P_i=\sum p_{ij}t^j\). The first equality already
characterizes these slots because degree one never occurs.
Any two distinct leading points \(T,T'\) have a common
incident line of positive weight at least \(A-2A_2=1\).
Thus \(U-U'\) is parallel to \(T-T'\). This also determines
\(U\) uniquely for fixed \(T\), since two nonparallel
incident lines are available by noncollinearity.
Comparing three noncollinear points and then any further
point gives \(U=cT+d\) with common scalar \(c\) and
two-vector \(d\).

Every slot is incident somewhere by the overlap theorem.
Hence \(p_{i1}=c p_{i2}-(1,b_i)d\) for every \(i\).
The coefficients of \(P\) lie in a fixed complement to
the two shifts, so \(d=0\). The moment equations
\(\sum a_i p_{ij}/Z_i=A_j t^{-j}\) for \(j=1,2\) now
give \(c=0\), since \(A_1=0<A_2\).

Set \(s=t^2\). At an infinity place subtract \(t^2 T\)
from the shifts. The two stationary equations in the
remaining bounded shifts have coefficients depending on
\(1/s\) only. Their Jacobian at \(1/s=0\) is negative
definite, from the slots of pole degree zero alone, since
they include two distinct slopes. Thus \(u,h\) have Laurent
expansions in \(1/s\) by formal implicit solution. It
follows that \(F_0=L(s,u,h)\) has index two in \(L(t,u,h)\),
since every element of \(F_0\) has even order at this
place. Therefore \([F_0:L(s)]=N\).

On the smooth projective curve of \(F_0\) the fibers
over zero and infinity of \(s\) are again unramified.
Indeed the stationary equations with polynomial argument
\(s\) force every branch real for both signs of nonzero
real \(s\). The imaginary-part test applies directly to
the two shifts on this curve. Taking the Laurent series
on two rays over opposite signs forces integral exponents,
as in the real endpoint proof. Thus \(Z_i\) have pole
degrees \(0,1\) at infinity, orders \(0,1\) at zero and
are units elsewhere. The endpoint weights of the ones
are \(A_2\).

Let \(E=s^*(\infty)\) on this curve. The functions
\(s/Z_i\) lie in the linear system of \(E\) and span
\(F_0\) over \(L(s)\). Indeed the rank after extending
to \(L(t)\) is \(N\) by the reciprocal spanning theorem.
Their \(L\)-span also contains both \(1,s\), by the
two moment equations at \(0,2\). Thus that span has
dimension at least \(N+1\). A divisor of degree \(N>0\)
has at most \(N+1\) independent sections. Equality here
forces genus zero. For example, remove \(N-1\) points
of \(E\), losing at most one section per point. There
remain two independent sections with poles bounded by
a single point. Consequently the \(s/Z_i\) span the
complete linear system and define an immersion at every
point, even over the algebraic closure. The two independent
stationary relations also give
\[
                           r\ge N+3 .                        \tag{1}
\]

## A rank bound for null residues

Choose a real rational coordinate \(x\) on the descended
curve. This is possible using a real point over a real
parameter. Write \(c_1,\ldots,c_{2N}\) for the distinct
real points over \(s=0,\infty\), all taken finite. Equip
\(\mathbb R^{r+1}\) with its usual Lorentz product, with
the last coordinate negative. Equivalently use the real
closed coefficient field of the angular patch. Define
\[
 \begin{aligned}
  e_j&=\big((\sqrt{a_i}\operatorname{ord}_{c_j}Z_i)_i,
                      \sqrt{A_2}\operatorname{ord}_{c_j}s\big),\\
  \Phi(x)&=\sum_{j=1}^{2N}\frac{e_j}{x-c_j}.
 \end{aligned}
\]
These residues are constant after fixing the discrete
order lists. They are nonzero null vectors and sum to
zero. Moreover \(\Phi\cdot\Phi=0\). Indeed
\(\Phi\,dx\) consists of the respective logarithmic
differentials with the same weights. The
[constant logarithmic speed](A_STRICT_CONTACT_RADIAL_METRIC.md)
is \(4A_2\) in \(t\), thus \(A_2\) in \(s\). Taking
the simple poles of the null identity gives
\[
       \mathcal E_j(c)=
        \sum_{k\ne j}\frac{\Gamma_{jk}}{c_j-c_k}=0,\qquad
                      \Gamma_{jk}=e_j\cdot e_k .              \tag{2}
\]

We bound the dimension of configurations solving these
equations using two elementary matrices. Let \(H\) be
the Jacobian of (2), symmetric with off-diagonal entries
\(\Gamma_{jk}/(c_j-c_k)^2\). Let \(X=\operatorname{diag}(c_j)\)
and
\[
   Q=XH-HX,\qquad Q_{jk}=\Gamma_{jk}/(c_j-c_k)
                       \quad(j\ne k).
\]
The matrix \(Q\) is skew-symmetric. Its kernel has
**dimension exactly two**.

To prove this, both the constant vector and the vector
of \(c_j\)'s belong to the kernel by (2) and
\(\sum e_j=0\). For any real \(y\in\ker Q\) put
\[
                 G(x)=\sum_j\frac{y_j e_j}{x-c_j}.
\]
Both \(G\cdot G\) and \(G\cdot\Phi\) are zero. Their
double poles vanish by nullity of the residues, and
their simple poles have residues \(2y_j(Qy)_j\) and
\((Qy)_j+y_j\mathcal E_j\), respectively. Both
functions decay at infinity. In a real Lorentz space
two orthogonal null vectors are proportional when one
is nonzero. This follows by equality in Cauchy–Schwarz
on the positive coordinates. Consequently \(G=f\Phi\)
for a real rational function \(f\).

The vector differential \(\Phi\,dx\) has no common
zero away from the \(c_j\), **including over the complex
field**. A common zero would force all differentials
of \(s/Z_i\) to vanish there, since \(s,Z_i\) are
units. That contradicts the immersion proved above.
At each \(c_j\) the nonzero residue prevents a pole of
\(f\) and gives \(f(c_j)=y_j\). At infinity \(\Phi\)
has order exactly two as a rational vector, since the
differential is nonvanishing there. The vector \(G\)
has order at least one. Thus \(f\) is affine and \(y\)
is in the stated two-dimensional span. This proves the
kernel assertion over the reals, hence over the algebraic
closure by equality of matrix ranks.

Now \(\ker H\) is isotropic for \(Q\) by the commutator
formula. Quotienting by the two-dimensional radical
gives a symplectic space of dimension \(2N-2\). Hence
\[
                         \dim\ker H\le N+1.
\]
Three of the points may be normalized by projective
coordinate change. Equations (2) persist after the
change by the null differential identity. Their
infinitesimal projective motions are the three columns
\((1)_j,(c_j)_j,(c_j^2)_j\) in \(\ker H\), independent
on the three chosen slots by Vandermonde. The normalized
configurations thus have dimension at most \(N-2\)
at the point considered, by their tangent dimension.

## Contradiction with the full marked family

The configuration in this argument can be taken over
the real angular function field after real algebraic
extension. Alternatively specialize on a real open patch
where all ranks, real incidences and immersion persist,
with the same discrete residue labels. The tangent
bound is on the equations (2) with those fixed residues,
so it bounds the number of algebraically independent
parameters of the normalized points.

The initial point \(x_0\) above \(s=1\) costs one further
parameter. The functions \(s\) and \(Z_i(x)/Z_i(x_0)\)
are now fixed by their divisors and initial values.
As in the [three-sheet proof](A_STRICT_ALTERNATE_RADIAL_TRACE.md),
the leading coefficient vectors of the normalized letters
at the infinity points of \(s\) have differences spanning
the plane
\[
       \left\langle (1/Z_i(x_0))_i,\,
                             (b_i/Z_i(x_0))_i\right\rangle .
\]
Indeed those differences are the two shift differences
in this frame, and the leading points are noncollinear.
Consequently the projective initial reciprocal vector
depends on at most \(N-2+1+1=N\) parameters. Its actual
dimension is \(r-2\ge N+1\) by (1), since the marked
normal is general. This contradiction proves the theorem.

The rank calculation relies on having the full rational
linear system of the descended reciprocals. With exponent
one present, a rational descent and the resulting
no-common-zero statement are not established by this proof.

## A repetition at infinity is necessary

**Further consequence.** In the noncollinear case just
considered there must be a repeated leading shift point
over infinity. More precisely, if the number \(m\) of
distinct leading points is at least four, they consist
of \(m-1\) points on a line and one exceptional point.
If the exceptional point occurs at a single place over
infinity, at most two of the other points can occur at
a single place each.

We now have \(A_1>0,\ N\ge4\) and positive genus on
the original curve of \(t,u,h\), by the theorem above,
the [degree bound](A_STRICT_ALTERNATE_RADIAL_TRACE.md)
and the [genus calculation](A_STRICT_RADIAL_GENUS.md).
For \(m=3\) the first assertion is automatic. For
\(m\ge4\) the indicated point configuration follows
from the [incidence argument](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
Call the exceptional point \(T_0\) and the main points
\(T_1,\ldots,T_{m-1}\). Suppose that \(T_0\) occurs
only once. All endpoint places are unramified.

Use the following groups of slots, defined by the line
\(p_{i2}+(1,b_i)T=0\). A slot is incident with at least
one point by the overlap theorem.

* Group \(J\) contains the slots on the main line.
* Group \(I_j\) contains the slots on the line through
  \(T_0,T_j\).
* The other slots are incident at just one point.

Write \(a(S)=\sum_{i\in S}a_i\), put \(B_1=A_1+1=A-2A_2\),
and write \(x_j\) for the total weight incident only at
\(T_j\), including \(x_0\) for \(T_0\). Any two distinct
points have common incidence weight at least \(B_1\).
In particular \(a(I_j)\ge B_1\). Also
\[
  a(J)=(m-2)B_1+(m-3)\sum_{j\ge1}x_j+x_0>2A_1.
                                                               \tag{3}
\]
Indeed at \(T_j\) for \(j\ge1\) the total
\(a(I_j)+x_j\) is constant, say \(W\), since each
point has incidence weight \(A-A_2\). Equating the weights
at \(T_0,T_j\) and using the total weight gives
\(W=B_1+\sum_{j\ge1}x_j\), and then (3).

Among \(J\), the slots of degree zero at a main place
are exactly a class of equal \(p_{i1}\)'s. This follows
by cancelling the linear coefficient in the shifts
since the leading coefficient and \(b_i\) agree
throughout \(J\). At least \(a(J)-A_1>a(J)/2\)
weight must be in that class, so the class is fixed
at every main place. Consequently the weight \(y\)
of degree-one slots outside \(J\) at any main place
is constant.

A slot incident only with a point occurring once
cannot have degree one there. Otherwise \(t^2/Z_i\)
has just a single simple pole, impossible in positive
genus. Thus at \(T_0\) all degree-one slots belong
to the groups \(I_j\), and at a main point occurring
once all the weight \(y\) belongs to \(I_j\).
In fact \(y>0\). If zero, every group \(I_j\) would
have only degree-zero slots at its main point, making
the \(p_{i1}\)'s within that group equal. At \(T_0\)
at least one slot of each such group has degree zero
since \(a(I_j)>A_1\), hence all would. This contradicts
\(A_1>0\) at \(T_0\).

Fix now a main point occurring once and consider its
group \(I_j\). Each of its letters has degree two
at the other \(N-2\) places. At the two incident
places, degrees are zero or one. At least one slot
has degree one at the main point, and some have
degree zero at each incident point. We claim that
all these letters have the same \(p_{i0}\). Pair a
slot having degree one at the main point with any
other slot in this group. The sum of their pole
degrees is at least \(4(N-2)+1>2N\) for \(N\ge4\).
Distinct \(p_{i0}\)'s would separate their zeros
into disjoint sets over zero since \(b_i\) agrees,
allowing total zero degree at most \(2N\). This proves
the claim.

The \(p_{i1}\)'s in this group must therefore be
pairwise distinct, as otherwise two letters coincide.
At each place above zero there is at most one letter
of the group of order two. At each incident place
above infinity there is exactly one of degree zero.
Write \(d=|I_j|\), so \(d\ge2\). The total pole degree
of the group is \(2(N-2)d+2(d-1)\), and the total
zero degree is at most \(N(d+1)\). Consequently
\[
                        (N-2)d\le N+2 .                       \tag{4}
\]

For \(N\ge5\), (4) forces \(d=2\) whenever such a
point exists. Hence at the main point exactly one slot
carries weight \(y\). This is the same weight at every
such main point. The positive simple-root coefficients
of a strictly dominant weight form a strictly concave
sequence, since their successive differences are the
distinct decreasing vector-letter coordinates. The
value \(y\) can occur at most twice. This proves the
second assertion for \(N\ge5\).

If \(N=4\) and \(m\ge4\), all four points occur once.
Now \(d=2\) or \(3\) by (4). For \(d=2\) the zero
degree is ten and the two letters have the same
constant coefficient and slope. Thus they vanish
at the same places above zero. They must vanish at
all four since each contributes jointly at most
three per place. But they cannot both have order
one there since \(a(I_j)>A_1\). Hence they would
contribute exactly three per place, contradicting
ten. For \(d=3\) equality holds in (4), so the
orders at each zero place are \(2,1,1\). Every
individual letter in the group has at least one
pole of degree one or has degree zero at both
incident places. Its total pole degree is at most
six. Consequently each letter has order one at
least twice among the four zero places. The total
weight contributed to the order-one sets over zero
by the group is therefore at least
\(2a(I_j)>2A_1\). There are three disjoint groups
\(I_j\), each forced to have this size, while
these sets over all four places have total weight
only \(4A_1\). This contradiction proves the result
also when \(N=4\).

This argument does not exclude repeated points at
infinity. In particular when only three distinct
points occur, a different control on the repeated
leading terms is required.

## Independent genus check and exact controls

I checked the genus calculation for the original curve
without assuming descent. For the projected normal columns
\(\xi_a\) of the curvature proof, the eigenvalues \(h_a\)
are distinct since \(h\) generates the full extension.
The values \(\xi_a^t S\xi_a\) are nonzero since this holds
on the initial sheet. The symmetric pencil gives
\(\xi_a^t S\xi_b=0\) for distinct embeddings. Thus
the reciprocal evaluation matrix has row rank \(N\),
since passage to those columns is a fixed linear
projection up to nonzero row factors. Let \(E'\) be
a general finite fiber and \(E\) the pole fiber of
\(t\) on the original curve. The evaluation kernel in
the system of \(2E\) is the system of \(2E-E'\),
of dimension \(\ell(E)\). Hence \(\ell(2E)-\ell(E)=N\).
Riemann–Roch gives \(\ell(K_C-E)=\ell(K_C-E-E')\).
The corresponding inclusion of differential spaces
is equality for every general \(E'\). A differential
in the first would vanish on all those fibers, so the
common dimension is zero. Thus \(\ell(E)=N+1-g\),
giving \(g\le N-1\) by \(1,t\). This confirms the
genus proof with the full field degree.

Run the [null-residue checker](tools/check_a_strict_alternate_radial_null.py)
from this directory with

    python -B tools/check_a_strict_alternate_radial_null.py

For \(N=3,\dots,8\), explicit real three-component null
vectors give kernel dimensions \(2,3\) for \(Q,H\) in
the regular models and \(4,5\) when a common zero at
infinity is introduced. This tests the role of the
immersion in the first proof. The four-place enumeration
finds no admissible two-slot profile and 54 ordered
three-slot profiles before combining the three groups.
These finite checks concern the local algebra. They do
not assert realization by any competing character.
