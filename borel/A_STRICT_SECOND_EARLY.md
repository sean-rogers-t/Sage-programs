# No angular variation before the first pin contribution

This is a project deduction for
[the second strict type A comparison](A_STRICT_SECOND_SESSION.md).
Assume the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md),
\(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\), and
\[
  0<\rho\le p<C<1+\rho,\qquad
  \delta=C-p,\quad\alpha=C-\rho,\quad
  0<\delta\le\alpha<1 .
\]
Write \(a\) for the least order among nonconstant coefficients
of \(G(\epsilon^C X)\) and \(\gamma=\nu g(0)\), allowing
infinity. The letters are in the real effective torus up to
common scaling, and the marked value has the usual first term
\(\lambda+\epsilon Y+O(\epsilon^2)\).

**Theorem.** One has
\[
                   \delta\le a\le\min(\alpha,2\delta).
\]
The argument for the lower bound uses the moving conormal
as well as the two alternants. It does not suppose a
particular height or face multiplicity.

## 1. Reduction to a harmonic jet on a plane

Write \(J=D G(0)\). Let the normalized angular velocities be
\(u_i\), with orders \(C_i\), and use the adjusted radial
velocity \(e\) and loss \(q\) of the adjusted chart. Thus
\[
 Je=\epsilon^{-\rho}(-A\lambda+o(1)),\quad
 Ju_i=O(\epsilon^{1-C_i}),\quad
 U=\langle\bar u_i\rangle\subset K=\lambda^\perp,\qquad
 \beta=\rho+q .
\]
Here \(\beta\) always means this sum even when below \(C\).
The space \(U\) has codimension two in the sum-zero space.
It contains \(w\) since \(\rho>0\).

By the [bounded-gradient scale](A_STRICT_CHANGE_SCALE.md),
\(a\ge0,\ \nu J\ge-p\), and the equation on \(e\) gives
\(a\le\alpha\). The upper bound \(a\le2\delta\) follows
by differentiating the radial Weyl equation as in
[the earlier angular test](A_STRICT_ALTERNATE_PINS.md), (1).
If \(a>2\delta\), the drift derivative times \(\lambda\)
would vanish at order \(2\delta\), impossible by pairing
with \(\lambda\) and summing the squares over maximal pins.

Assume \(a<\delta\). The order \(a\) part of
\(G(\epsilon^C X)-G(0)\) is a nonconstant gradient
\(\nabla H\) with \(H\) harmonic, \(H(0)=0\).
Indeed the radial drift has order at least \(-p\) before
multiplication by \(\epsilon^{C-a}\). The full gradient
and scalar are bounded. The polynomial vanishes to
order at least two at the origin.

Necessarily \(q>\alpha\). Otherwise the derivation
\[
  \epsilon^\alpha R,\qquad
       R=\dot{\ }-\sum_i \epsilon^{-C_i}a_iD_i
\]
preserves orders by the definition of \(q\). Its logarithmic
velocity is \(\epsilon^C e\). Use also the angular
derivations \(\epsilon^{C-C_i}D_i\), with velocities
\(\epsilon^C u_i\). The joint formal flow displaces the
source by order at least \(C\) in every coefficient and
its reduction after division by \(\epsilon^C\) has rank
\(n-2\), by independence. The parameter changes by a ratio
\(1+O(\epsilon^\alpha)\), so the actual gradient with
the original normalization stays \(\lambda+O(\epsilon^\alpha)\).
Thus \(\nabla H\) vanishes on a hypersurface. This forces
a repeated factor of \(H\), impossible by
[harmonic squarefreeness](A_STRICT_ALTERNATE.md).

Take now just the angular flows, including the slower ones
scaled as above. The rank is \(n-3\) and the reduced
displacements belong to \(K\). The leading potential, its
gradient and its Hessian all vanish there. Indeed the gradient
varies only at order one on these flows, and the regraded
Hessian has order at least \(C-p>a\) at the moved points,
using the bound for \(J\) at generic angular parameters.
The closure inside \(K\) is a hypersurface there, since
otherwise \(H\) would have a repeated factor. Add the common
translation line to work in all \(n\) variables. Denote
the resulting irreducible variety by \(S\), of codimension
two, contained in \(L=\lambda\cdot X=0\).
One may take the defining prime over the algebraic closure
of the angular coefficient field, with its real structure
from the formal real family. All tangent and normal
calculations may be made at general real points or over
a real closure of the corresponding function field.

At a generic point of \(S\) let \(F\) be the first nonzero
homogeneous Taylor term of \(H\), of degree \(m\ge3\).
It is a binary harmonic form on the normal plane \(N\)
to \(S\). Differentiating the vanishing of the lower
derivatives along \(S\) proves dependence only on \(N\).
This plane contains \(\lambda\) and is perpendicular to
\(w\). Indeed the tangent at the moving point is the
span of the moved normalized angular velocities and
common translation. To check this, express the derivatives
of the displaced log point in the moved angular frame.
After division by \(\epsilon^C\) the results are integral
combinations of the moved \(u_i\) by their independent
residues, and the rank gives equality of the spans. The
argument that \(w\in U\) holds at every such point.

## 2. A cubic on an affine angular family

Suppose \(m=3\) and \(S\) is affine linear. This is impossible.
We prove it without any restriction on \(\gamma\).

First \(v\notin U\) at a generic point of this family.
Indeed \(U\) is then constant on the angular motions, with
the constant common translation removed. Take a unit vector
\(b\in U^\perp\cap K\) in the sum-zero space. If \(v\in U\)
identically, every marked normal on the fastest angular
motions would kill \(b\). But \(b\) belongs to the variation
plane in \(K\) perpendicular to the slower residues, and
the fastest angular targets there have rank one less
than that dimension. The [strict curvature argument](A_STRICT_ALTERNATE.md)
excludes a fixed annihilated direction. For clarity, at
fixed parameter the slower corrections on the fastest
motions have positive order and keep displacement in the
frozen orthogonal complement of the slower residues.
That span of slower residues stays fixed by transporting
the velocities as in the adjusted chart. Symmetry of the
Hessian and the estimates on \(Ju_i\) place the moving
targets in the stated translate. This part of the argument
requires neither the radial comparison of the adjusted chart
nor its harmonicity assumption. These corrected motions lie
in the same angular family, by formal change of angular
parameters. Equivalently one can integrate them using the
scaled angular frame of §1 with integral coefficients.

Work at such a general point, now the origin. This does
not change the velocity hypotheses. More explicitly,
generic angular shifts act by substitutions on the leading
coefficients and translate the polynomial \(H\), since
the scale and normalization are unchanged. Thus its cubic
jet is now a nonzero binary harmonic cubic on \(U^\perp\).
The [Schur complement lemma](A_STRICT_SECOND_SCHUR.md)
excludes exactly this situation, including when the
leading Hessian has order below \(-\rho\).

## 3. Small central scalar and the boundary of the large-scalar calculation

Put \(t=C-\min(\gamma,C)\). If \(t<a\), necessarily
\(a>0\). Use the variation order \(a\) as the order unit.
In those units the denominator gauge at scale \(C\) has
entry orders at least \(\delta/a>1\). The
[quartic calculation](A_STRICT_QUARTIC.md), §§1–3, applies
with normalized linear order \(t/a<1\). Its hypotheses
are just the scaled scalar ratio, denominator bounds and
first-gradient precision. Here the initial gradient error
has order \(1/a>1\), and a generic recentering if \(t=0\)
keeps that error of order at least one in the new units.
For \(t/a\ge1/2\) the active chord test excludes degrees
at least four. For \(0<t/a<1/2\) the rank-one estimate
does the same. When \(t=0\) a possible quartic is zero
by §3 there since \(\partial_w H=0\). Indeed
differentiating the scaled gradient along the radial
velocity gives a spatial derivative with a factor
\(\epsilon^C\), and \(C>a\). Thus \(H\) has degree at
most three. Its Hessian vanishes along \(S\), hence
\(m=3\) and \(S\) is linear. To see the latter explicitly,
the binary cubic at a general point depends only on the
normal plane there. Its Hessian is a linear isomorphism
from that plane to the trace-free symmetric two-by-two
matrices. The vanishing locus of the full Hessian, by
translation, is just the affine tangent plane to \(S\).
Section 2 excludes this possibility.

If \(t=a=0\), the initial scalar is a possible constant
plus \(L+H\). Its ratio with the leading denominator
is unaltered up to a constant, since \(C>p\). The
[bounded-gradient test](A_STRICT_CHANGE_SCALE.md)
only gives \(a\ge0\), so this endpoint needs a check.

The top homogeneous part of \(H\) is itself a common
nilpotent determinant up to scalar, by applying the
[alternant lattice lemma](A_STRICT_ALTERNATE_ALTERNANT.md)
and then dilating to take the top form. It is real
harmonic and squarefree. Restrict \(H\) and its derivatives
through order two to \(L=0\). They vanish on \(S\)
by §1. Their top homogeneous terms thus vanish on the
zero set, inside \(L=0\), of the highest part of the
equation of \(S\) on this hyperplane. This also holds
if restriction kills a particular top term. Any component
of that zero set has codimension two and gives multiplicity
at least three for the top determinant. This contradicts
[exact multiplicity two](A_STRICT_CONTACT_SINGULAR.md).
Only positive degree for the equation of \(S\) is
needed in this triple-vanishing argument.

If \(t=a>0\), the argument under “The tie” in
[the singular component calculation](A_STRICT_CONTACT_SINGULAR.md)
applies through its conclusion that \(S\) must be affine
linear with \(m=3\). Indeed all its uses of pin order
are supplied by \(\delta>a\). At the generic point of \(S\)
the quadratic term of the order \(2a\) log ratio is
\(-L^2/(2\Gamma^2)\), with
\(\Gamma=\operatorname{res}\epsilon^{-\gamma}g(0)\).
Active pair costs are \(2a\), so splitting longest cycles
along active chords gives a nonzero cubic jet. In the
normal plane that proof uses harmonicity and the vanishing
of a repeated cubic derivative along each directed edge
of a longest such cycle through a prescribed active pair
to show that the normal plane is constant. The final
nonaffinity step there is replaced here by §2.

## 4. The larger scalar, strict crossing pairs

There remains \(t>a\). Put \(D=t+a\), so \(2t>D\).
Here \(C-\gamma=t>0\). Use the scaled numerator and
denominator matrices \(B,B^0\) of
[the pinned calculation](A_STRICT_PINNED_CYCLES.md)
at scale \(C\). Each reference off-diagonal order \(u_{ij}\)
in its symmetric gauge is at least \(\delta>a\).
Declare \(i,j\) in the same clique when \(2u_{ij}\le D\).
This includes equality. It is an equivalence relation
with the diagonal added since \(D/2<C\) and the low-order
pairs are just pins of order at least \(C-D/2>0\).
Call pairs across cliques crossing.

At a scaled center \(X\), the nonlinear part of the
log scalar ratio in further variables \(Z\) starts
at order at least \(D\), with coefficient
\[
   \Gamma^{-1}\big(H(X+Z)-H(X)-dH(X)Z\big).
\]
This holds also at \(a=0\), since \(t>0\) and
the square of any linear term costs at least \(2t>D\).
Write \(P_{ij}=B_{ij}B_{ji}\) for \(i\ne j\). In this
section \(X\) may first vary freely. On any crossing
pair
\[
 P_{ij}=-\epsilon^D H_{,ij}(X)/\Gamma+o(\epsilon^D)
\]
by the mixed derivative formula. The Cramer identity of
[the binary proof](A_STRICT_SECOND_BINARY.md), in scaled
variables, gives
\[
  H_{,ij}\,\partial_i\partial_j H_{,ij}
                  =(\partial_i H_{,ij})(\partial_j H_{,ij}).
                                                               \tag{1}
\]
Indeed clear the denominator in
\(\partial_i\partial_j\log P_{ij}=2P_{ij}\)
and compare order \(2D\).

Use the generic point of \(S\) from now on. A supported
slot means one having nonzero projection on \(N\).
At least \(n-1\) slots are supported. For any such slot
the directional derivative of \(F\) repeated \(m-1\)
times is a nonzero linear form, by binary harmonicity.
There is a crossing pair of supported slots. Otherwise
all supported slots are in one clique of size at least
\(n-1\), contradicting the following single-letter bound.

In fact, if a pure degree \(j\ge2\) coefficient in
slot \(i\) of \(H\) at a general scaled translate is
nonzero, then
\[
                 j\le n-m_i-1,\qquad
       m_i=\#\{l:\nu(s_l/s_i-1)>0\},
                                                               \tag{2}
\]
including \(i\) in the count. Translate generically at
scale \(C\), preserving all pins. Take any arbitrarily
small positive exponent \(b\) below all pins.
The degree \(j\) term of \(g\) on displacing that slot
by \(\epsilon^b\) has order \(C+a-j(C-b)\),
negative for small \(b\) since \(a<C\).
Every lower degree has strictly larger order by the
gradient variation bound, the bounded scalar and the
linear term. Thus the first univariate polynomial has
degree at least \(j\), and [the letter estimate](A_STRICT_ALTERNATE_BINARY.md),
(5), yields (2) because growth is nonconstant. The
degree \(m-1\) derivative above gives such a nonzero
coefficient at a general translate.

For a supported crossing pair \(i,j\), the first term of
\(H_{,ij}\) at the generic point is \(F_{,ij}\), a nonzero
binary harmonic of degree \(m-2\). It too satisfies (1).
Its distinct real linear factors must each be killed by
\(\partial_i\) or \(\partial_j\), as is seen by dividing
by its square and examining the double pole of the mixed
log derivative at each factor. Therefore \(m\le4\).

## 5. The triangle alternative

At the generic point of \(S\) every pair product agrees
with its reference strictly beyond order \(D\), by the
vanishing Hessian. Thus crossing pairs cost strictly
more than \(D\), and internal pairs have cost \(2u_{ij}\).
Every triangle across cliques costs at least \(D\),
and at most one orientation has that cost. Its oriented
products have sum of order at least \(D\) by the
squarefree log derivative, and product of order strictly
greater than \(2D\) by the pair costs. On an internal
triangle the same argument gives lower bound the minimum
of \(D\) and the reference triangle cost.

Two opposite arrows on one crossing pair cannot both
occur in cost-\(D\) triangles. Otherwise deleting the
pair gives a quadrilateral of cost strictly less than
\(D\), with the chosen pair one of its diagonals.
If the other diagonal is internal, with pair cost \(2u\le D\),
split along that diagonal. At least one resulting triangle
crosses, and the other costs at least \(2u\) by the
triangle bounds and the ultrametric inequality on the
reference orders. Their product gives cost at least
\(D+2u\), a contradiction. If both diagonals cross,
the low pairs on those four vertices form a matching,
so every triangle crosses. An oriented quadrilateral
of cost at most \(D\) is unique there. Its reverse
has greater cost by the pair products. Its union with
any other ordering except the reverse splits into two
triangles and a pair by cutting on a different chord.
Their total cost exceeds \(2D\). The unique term of
cost below \(D\) contradicts the squarefree log
coefficient, proving the assertion.

For \(m=3\) the cubic now satisfies exactly (2) of the
[binary cubic argument](A_STRICT_ALTERNATE_BINARY.md)
up to the common scalar. The squarefree terms are the
oriented triangle sums, and the repeated terms on
crossing pairs are the negative sums through directed
edges, by the pair derivative formula. Loop times
crossing pair has higher order, as do reference
triangles on crossing pairs. Thus every nonzero repeated
coefficient specifies an orientation respected by every
nonzero squarefree triple through that pair. The proof
of §2 there applies to \(N\), since \(\lambda\in N\)
and \(w\perp N\). It forces either one clique on the
support or two of equal growth with one a singleton
(the size \(2,2\) option needs \(n=5\)). In the latter
case there is an omitted slot since the growth is
nonconstant, and the clique of size \(n-2\) has a
slot with \(F_{,iii}\ne0\). Both conclusions contradict
(2) here. This excludes \(m=3\).

## 6. The quartic alternative

At \(m=4\) the two linear factors of \(F_{,ij}\) are
perpendicular for every supported crossing pair. Hence
by (1) their two projected slot directions must also
be perpendicular. There are exactly two cliques of
supported letters, and all projections in either one
are parallel. Use orthonormal coordinates \(x,y\)
along these lines. The factorization on any crossing
pair gives \(F_{xy}\) proportional to \(xy\), with
nonzero coefficient. Thus \(F_{,iijj}\ne0\) on such
a pair \(i,j\).

We detail what the fourth coefficient on that pair
requires. Every crossing triangle now costs strictly
more than \(D\), since its squarefree coefficient
vanishes and only one orientation could contribute.
Every crossing quadrilateral with a low diagonal costs
strictly more than \(D\), by splitting along it as
in §5 and using this strict triangle bound. With
both diagonals crossing, uniqueness as in §5 gives
cost at least \(D\) by the signed sum.
For degree four supported on a crossing pair, the
log determinant expansion into closed walks can have
no term of order \(D\) other than a simple crossing
quadrilateral. In fact log terms with a disconnected
union of walks cancel, by specializing to a matrix
block diagonal on the distinct components and using
additivity of the log. A connected contribution
joining two cliques must use a crossing cycle.
All simple cycles of length at most three have positive
cost, and one crossing has cost greater than \(D\).
The reference likewise has no such contribution.
By the [cycle expansion](A_STRICT_CYCLES.md), for
\(X_i^2 X_j^2\) the two slots must be opposite in a
cost-\(D\) cycle. Take one in order \(i,k,j,l\).
Its full squarefree coefficient is nonzero by uniqueness,
so all four slots are supported. Relabel the starting
opposite pair if needed to have \(i,k\) in the same
clique and \(j,l\) in the other. Indeed opposite
vertices must be in different cliques, and we may also
start at \(j\) or choose the other diagonal.

Put \(d_*=\nu(B_{ik}B_{kj})\).
Then \(\nu B_{ij}>d_*\) since the shortcut would give
a crossing triangle of cost at most \(D\) otherwise.
For all \(s\), \(\nu(B_{is}B_{sj})\ge d_*\), with
equality for \(s=k\). For an outside slot use the
quadrilateral bound. For \(s=i,j\) use the shortcut
and positive loop cost. For \(s=l\), the pair products
on \(i,l\) and \(l,j\) have combined cost greater
than \(D\), since \(i,l\) cross. This gives strict
inequality.

Differentiate the shifted evaluation matrix along \(S\)
with the angular coefficient field fixed. The identity
\[
               dB_{ij}=\sum_s B_{is}B_{sj}(dX_j-dX_s)
\]
follows by differentiating the inverse too. As in the
[shortest cycle argument](A_STRICT_CONTACT_SINGULAR.md),
differentiation preserves order, hence dividing the
right side by \(\epsilon^{d_*}\) and reducing gives
a covector in \(N\). Its coefficient at \(i\) is
zero and its coefficient at \(k\) is nonzero.
This is impossible because their projections to
\(N\) are nonzero and parallel. This excludes \(m=4\)
and proves the theorem.
