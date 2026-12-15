# Real wall signs. Independent comparison and shorter angular proof

I checked [the wall sign argument](A_WALL_EVEN_SIGNS.md)
in both height orders. I obtain the same separation for its
stated list, conditional on the indicated determinant, escape
and strictly dominant results. In the mixed comparison one
can omit the drift and harmonic arguments altogether. The
essential point is to **test the face jet before following the
moving family**. This forces a polynomial of degree at most two
in the disputed angular comparison. Below are independent
details of this reduction and the family argument. All new
inferences here are project deductions.

## 1. Positivity, the marked point and height

Use \(r=n-1\ge4\), the sum-zero space \(V\), lowering roots
\(\beta_i\), positive heights \(\lambda=\sum a_i\beta_i\)
and \(A=\sum a_i>1\) as in the sign note. These heights can
be nonintegral. They are intrinsic to a simple vertex, up
to permutation, since the primitive incident edge directions
determine the basis. In particular the sum scales linearly
on a weight ray and is unchanged by taking the dual.

In a tied block of an even-label face the Schur alternant,
after removing a common power, has exponents starting at zero
with odd successive differences. A polynomial in that list
with at least two nonzero terms has at most \(l-1\) real
nonzero roots with multiplicities, \(l\) the list length.
Indeed a jump spanning \(j\) slots contributes one to the sum
of positive and negative sign variations for odd \(j\), at
most two for even \(j\), and the total is at most \(l-1\).
This proves nonsingular confluent evaluation on every
nonzero real tuple by Descartes' rule. The same holds with
a single letter zero. Vanishing there deletes the term of
degree zero, leaving the shorter list against \(l-1\) nonzero
conditions. Consequently the Schur quotient stays nonzero
when moving one letter at a time from the positive orthant,
including across coincidences and zero. It is therefore positive.
This also proves the assertion over a real closed coefficient
field by real closed transfer. Face blocks can use representative
letters with all ratios real. A common scaling and any monomial
removed from the entire face are harmless for nonvanishing.
In the column test below use the stripped block itself to
ensure the stated signs.

For the moving fold take general \(v\in\mathbb P(K)\),
\(K=\lambda^\perp\), and set \(b_i=\beta_i(v)\) in a chart.
Both signs can occur with
\(\prod \operatorname{sign}(b_i)^{q a_i}=1\), where
\(q\) is the order modulo the root lattice. Use a single
negative slot with even exponent or two negative slots
otherwise. The linear constraint \(\sum a_i b_i=0\)
is the only one. Perturb \(v\) so that its pairing with
\(\lambda\) is \(\delta\). Writing \(x_i=t^{-\beta_i}\),
the normal equation is \(x_i\partial_i f=a_i f\) for
the directional output divided by the highest monomial
and with trace scalar suppressed. Here
\(f=\delta-\sum b_i x_i+O(2)\).
The linearization is invertible, since \(b_i\ne0\)
and \(A\ne1\), with solution
\[
        x_i=\frac{\delta a_i}{(A-1)b_i}+O(\delta^2).
\]
The leading Hessian on \(\lambda^\perp\) is the restriction
of a nonsingular diagonal form with one-dimensional radical
spanned by \(v\), since \(\sum a_i b_i=0\). Thus the actual
corank is one. The cubic on the actual kernel starts with
\(-\delta\sum a_i b_i^2/(A-1)\), after the same normalization.
The nonzero \(f\) of order one gives a nonconical fold. The
real effective lift exists by the sign choice and
\(U^q=\prod x_i^{-q a_i}\), \(U=t^\lambda\).

Projective normals vary in full dimension, so these real
parameters meet the generic branch. Normalizing the scale to
\(\epsilon\) gives \(\epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2)\).
With \(\pi\) the projection to \(K\), one has
\[
       \bar Y=\pi Y=dR(v),\qquad
              R(v)=C\prod_i|b_i|^{a_i/A},\quad C\ne0 .
\]
This follows from the linear lowering terms and the lift
identity. Weighted variance makes \(dv\cdot d\bar Y\)
definite in the \(r-2\) angular parameters. Thus \(\bar Y\)
has full angular rank and normal \(v\). In particular it
cannot lie in any fixed hyperplane of \(K\), so the actual
target generically avoids the root walls even for a singular
\(\lambda\).

The general critical packet set is finite. It has a marked
real point. If its cardinality is even, the rest contains
another real packet by conjugation. Similarly a shared
branch with a second input of odd critical count supplies
a real competitor of that input. For an even-label competitor
there is no effective inversion pairing, as shown in the
[orbital review](A_WALL_REAL_REVIEW.md) §4. One can work
over a real closure of the Laurent field in \(\epsilon\)
over a real closure of the angular function field, using a
power to clear \(A\). An odd residual set has a real point
there by conjugation, and the point has an algebraic Puiseux
expansion by characteristic zero. The common conormal
condition holds by generic separability and Hessian symmetry.
No restriction on the ramification denominator is necessary.

In the competitor's exposing chamber the lowering orders
are nonnegative. Its height \(H\) is at least \(A\).
If greater, the leading face gradient vanishes. Pairing
with the exposing vector forces a zero of the face, which
positivity excludes. At equality its normalized directional
output has order exactly one, from the same marked target
and normal. Thus all its lowering orders are at most one
by \(x_i\partial_i f=a_i f\) on that side.
If both inputs have even labels, mark the larger height
sum. All orders are then one, both sums equal, and the
competitor's vertex collinear with \(\lambda\), hence
\(\lambda\) or \(-\lambda\). At the same vertex the
implicit solution is unique in root coordinates and the
target fixes the lift. The negative case inverts the torus
and changes the target sign for the dual. Correcting this
sign requires a central minus, precisely the even-order
dual identification. For a self-dual all-even weight the
order is one. This proves oddness and separation within
the even list.

## 2. The rational log-gradient fiber

Now mark a strict weight against a genuine even wall
without imposing any comparison of height sums. Put
\(w=-\operatorname{res}\dot{\log s}\) for the competitor
\(s\), where the dot means \(\epsilon\partial_\epsilon\),
and \(g(X)=\epsilon^A c_\mu^{-1}\chi_\mu(s\exp X)\).
All Taylor coefficients are integral for the valuation
because \(H=A\). With \(g_0\) the reduction, the leading
gradient is \(\lambda\), and the exposing Euler identity gives
\[
         t=g_0(0)=\lambda(w)/A\ne0,\qquad
                       D\log g_0(0)=\lambda/t .
\]
Here \(w\) is rational and \(t\) is fixed. The letters within
every tied block are distinct, because equal letters would
make the corresponding gradient coordinates equal. A point
face cannot give the strict target direction from a wall.

For a one-dimensional face write \(S=\sum_{a=0}^{d}x^a\),
\(N=d+1\). The conormal equation forces \(D^2\log S=0\)
since \(\lambda(v)=0\) and the edge root does not kill a
general \(v\in K\). This is impossible at a rational value
of \(D\log S\). Indeed
\[
 (1-x)^2\big(S D^2 S-(DS)^2\big)=x(S^2-N^2 x^d).
\]
At \(1\) the variance is positive. At any candidate off
\(1\) with \(S\ne0\), put \(z=S/N\). Then
\(x z^2=1+(x-1)Nz\), so
\(x=(1-Nz)/(z^2-Nz)\) and \(D\log S=(Nz-1)/(z+1)\).
All denominators are nonzero by the preceding equation
and \(x\ne1\). A rational value forces \(z\) and \(x\)
rational. The monic integral equation with constant one
leaves only \(\pm1\), neither a solution.

Suppose the face has dimension \(l\ge2\). The prescribed
log gradient in its independent difference torus is rational
and cannot equal a vertex, since adding back the shift would
make \(\lambda\) collinear with a wall vertex. For a face
polynomial \(f\) in this torus, let \(D\log f=u\) off \(f=0\).
A divisor of solutions would give a repeated nonunit factor
of \(f-cx^u\) after clearing the denominators of \(u\) by
a power cover. Indeed the differential of \(x^{-u}f\)
vanishes on the divisor, hence its restriction is constant
\(c\ne0\) in characteristic zero. Vanishing of its ambient
first derivatives forces multiplicity at least two at the
generic smooth point.

The Newton polytope is the hull of the old polytope with
\(u\), since no old vertex is canceled. Any edge missing
\(u\) is an unchanged old edge. Its polynomial remains
squarefree in the torus even after a power substitution,
by the geometric strings in characteristic zero. The
repeated Minkowski summand must have point face at every
such edge. To spell out the graph step, each vertex of
the hull has a unique corresponding vertex in the summand
by maximizing in its normal cone. The same vertex works
all along that cone's interior, since a nontrivial exposed
summand would prevent a point maximum. These labels agree
across unchanged edges, by taking a covector exposing the
edge and perturbing to its endpoints.
If \(u\) is no vertex, at most one edge is affected, and a
detour along a two-face keeps all other edges connected.
If \(u\) is a new vertex, a generic functional maximal
there gives descending paths from every other vertex to
the same minimum avoiding \(u\). At \(u\) the label
difference must then be parallel to every incident edge,
hence zero. Every summand vertex occurs at a generic
supporting covector, so the summand is a point, impossible.

Thus the independent ratios of leading units satisfy two
conditions, and \(t\ne0\) cuts one more by scaling along
\(w\) with nonzero weight \(A\). In particular the angular
rank of the competitor's leading units is at most \(r-3\).
The proof here used squarefree edges, rationality and the
nonvertex condition. A general reducibility assertion for
the whole gradient fiber is unnecessary.

## 3. The bounded jet test first

At least one of \(\pi D^2 g_0(0),\pi D^3 g_0(0)\) is
nonzero. Otherwise symmetry makes them multiples before
projection of \(\lambda^{\otimes2}\) and
\(\lambda^{\otimes3}\). The Euler identity on contraction
with \(w\) fixes those multiples to \(1/t,1/t^2\).
Consequently the logarithm of the face has zero second and
third derivatives. This statement on \(V\) extends to
unrestricted diagonal coordinates by homogeneity. It holds
on each block separately by factorization.

For a nonconstant block use \(B=M^{-1}\operatorname{diag}
(l_a)M\) and \(B^0\) at exponents \(0,1,\ldots\), with
representatives \(M_{aj}=s_j^{l_a}\). I checked the
following signs directly. Replacing column \(i\) by
evaluation at \(x\) and applying \(x\partial_x\) at
\(s_j,\ j\ne i\), gives \(B_{ij}\) after normalization.
Only the Vandermonde derivative contributes on writing
the determinant as Vandermonde times Schur. It is nonzero
since the original letters are distinct and nonzero.
Thus \(r_{ij}=B_{ij}/B^0_{ij}\) is the ratio of the
confluent to original Schur values, strictly positive
by §1.

Write \(P_{ij}=B_{ij}B_{ji}\),
\(V_{ijk}=B_{ij}B_{jk}B_{ki}\). Direct differentiation gives
\(D_iB=B^2 E_{ii}-B E_{ii}B\) and
\(D_iD_j\log\det M=-P_{ij}\) for \(i\ne j\).
Thus \(P=P^0\) on pairs. On distinct triples,
\[
     -D_kP_{ij}=V_{ijk}+V_{ikj}.
\]
The reference sum is zero since the denominator logarithm
is a sum over pairs. The numerator sum must be zero also,
and the two products of triangles agree by pair equality.
Equivalently \(r_{ij}r_{jk}r_{ki}\) equals its reciprocal.
Its positive sign forces one. This includes all triples
needed for
\[
 D_i P_{ij}=(B_{jj}-B_{ii})P_{ij}+
                         \sum_{k\ne i,j}V_{ijk}.
\]
Indeed \(D_iB_{ij}=-B_{ii}B_{ij}\) and
\(D_i B_{ji}=(B^2)_{ji}-B_{ji}B_{ii}\). The repeated
third derivatives agree with the reference, so the
differences \(B_{ii}-B^0_{ii}\) are constant on each block,
including a two-letter block with empty triangle sum. The
common monomial shifts within the block do not affect this
conclusion. This contradicts distinctness of the entries
of \(\lambda\), proving the jet test.

## 4. Independent angular comparison at equal height

This verifies the use of [the primary comparison](A_STRICT_ALTERNATE.md)
when its surplus-height assumption is absent. The argument below
needs the degree obstruction there and no radial Laplacian.
Let \(z\) denote the \(d=r-2\) angular parameters and \(G=Dg\).
All computations are over a common ramified series field with
coefficients algebraic over the real angular field. Spatial
derivatives below use the log frame.

First arrange that all angular log velocities lie in \(K\).
The radial identity
\[
       (A-\dot{\ })g(0)=-G(0)\cdot\dot{\log s}
\]
and \(\partial g(0)=G(0)\cdot\partial\log s\) for an
angular derivative give
\(A\partial g(0)=-\partial G(0)\cdot\dot{\log s}
+\dot G(0)\cdot\partial\log s=O(\epsilon)\).
Hence \(\lambda\cdot\partial\log s=O(\epsilon)\).
On a power cover \(s^\lambda\) is therefore
\(C\epsilon^{-\lambda(w)}(1+O(\epsilon))\) with \(C\)
constant in the angular parameters. Use the near-identity
change of radial parameter making this expression exactly
\(C\epsilon^{-\lambda(w)}\), possible since \(\lambda(w)\ne0\).
It leaves \(\bar Y\) and \(g_0\) unchanged.

The \(d\) angular columns now have full rank by differentiating
\(\pi G(0)=\epsilon\bar Y+O(\epsilon^2)\). By §2 their
order-zero rank is less than \(d\). Use invertible integral
column operations to obtain angular derivations \(E_i\) with
\[
 E_i\log s=\epsilon^{\beta_i}u_i,\qquad
        \operatorname{res}u_i\ \text{independent},\qquad
    0\le\beta_i\le c=\max_i\beta_i,\quad c>0 .
\]
Call the \(k\) columns with order \(c\) fast. Let \(L\subset K\)
be the orthogonal complement in \(K\) of all slower residues.
It has dimension \(k+1\). Freeze this plane over the initial
coefficient field.

### Displacing the sources

At nearby formal angular points subtract from each fast field
a combination of slower fields to put its log velocity exactly
in \(L\). Project the normalized slower columns onto the frozen
slower span. Their matrix is a unit at the starting point, so
the corrections have orders at least \(c-\beta_j>0\)
on the original slow fields. Follow the corrected fields
successively in \(k\) formal variables. Equivalently use
independent formal angular coordinates about \(z\), keeping
the initial plane fixed in the coefficients. The fields and
their derivatives in these new coordinates preserve orders.
Their velocities belong to \(\epsilon^c L\) throughout.
Thus the displaced point \(s'\) satisfies
\(\log(s'/s)=\epsilon^c X_\epsilon\) with \(X_\epsilon\)
integral in \(L\). Its reduction \(X\) has rank \(k\) at
the origin by independence of the normalized residues.
The leading transverse targets \(\bar Y'\) also have rank
\(k\), since the changes in angular parameters have
independent reductions.

In fact \(\bar Y'-\bar Y\in L\). For any original slow
derivation of order \(\beta<c\), differentiate the displaced
point in the *initial* parameters, leaving the formal flow
parameters fixed. Its log velocity differs from the undisplaced
one by \(O(\epsilon^c)\), since coefficientwise differentiation
preserves order. Applying the displaced full Hessian \(J'\)
to it gives \(O(\epsilon)\), since the displaced target
starts with the constant \(\lambda\). Pair against a flow
velocity \(O(\epsilon^c)\). By symmetry the reverse pairing
has order at least \(1+c\), so the order \(1+\beta\) term
vanishes. This says the original slow residue annihilates
each derivative of \(\bar Y'\), as claimed.

Let \(v'\) denote the displaced limiting normal.
Its projection to \(L\) is generically nonzero, since
otherwise \(dv'\cdot d\bar Y'=0\), contradicting the
definite form restricted to these directions. Nor can
any fixed nonzero element of \(L\) be killed by every
\(v'\). It would belong to the tangent space
\(L\cap(v')^\perp\) and be killed also by every \(dv'\),
again impossible. These rank assertions hold over the
formal parameter field by nonvanishing at the initial
real point, or nearby general points.

### Why only quadratic maps need consideration

Let \(a\) be the least order of the nonconstant coefficients
of \(\pi G(\epsilon^c X)\) in unrestricted \(X\). By §3
and integrality,
\[
                 c\le a\le 2c,\qquad a\le1 .
\]
The latter bound follows from the nonzero order-one
target variation along a fast field. Thus the first
nonconstant vector polynomial \(B\), obtained at order \(a\),
has degree at most two. It vanishes at zero and is independent
of every slow residual direction and of \(w\). Indeed
differentiating the entire scaled series by a slower field
gives order at least \(a\), including its projection's
constant coefficient of order one. But the chain rule gives
the spatial derivative times \(\epsilon^{\beta-c}\) along
the corresponding normalized column. The radial derivative
works the same way with order zero and additional Euler
and scalar terms preserving order \(a\). This proves the
two independence assertions. Since \(w\notin K\), the
slower span and \(w\) complement \(L\) in \(V\). The
restriction to \(L\) is therefore nonzero, and on \(K\)
the derivative is symmetric, so the image is in \(L\).
Write \(B|_L=\nabla H\) with \(H\) of degree at most
three and no constant or linear term.

On the frozen plane consider
\[
           P_\epsilon(Z)=\epsilon^{-1}
                     \operatorname{pr}_L G(\epsilon^c Z).
\]
It has polynomial coefficients at each order in \(\epsilon\).
On the displaced family it is integral with reduction
\(\operatorname{pr}_L\bar Y'\). Its restricted derivative
there is bounded and kills \(\operatorname{pr}_L v'\)
in residue. To check this, the \(k\) flow tangents give
bounded derivatives by differentiation of integral outputs.
Use the displaced actual conormal for a further direction.
Subtract an order-\(\epsilon\) multiple of the displaced
radial velocity to put it in \(K\), using \(\lambda(w)\ne0\),
then integral multiples of the normalized original slow
velocities differentiated at \(s'\) as above to put it in
\(L\). The latter velocities reduce to the same frozen
slower basis. In \(DP_\epsilon\), i.e. after scaling the
Hessian by \(\epsilon^{c-1}\) and projecting, the removed
terms cost at least \(c\) and \(c-\beta>0\) respectively.
The conormal therefore gives an integral vector reducing to
\(\operatorname{pr}_L v'\) whose image is \(o(1)\).
Boundedness in all directions is automatic for \(a=1\).
For \(a<1\) it follows from the hyperplane argument next.

If \(a<1\), the rank-\(k\) family \(X\) lies in
\(\nabla H=0\). Its closure is a hypersurface, and
\(H\) is constant zero there since the family starts at
zero. Its prime is repeated in \(H\), hence linear by the
degree bound. Write its equation as \(t=0\) in orthonormal
coordinates \((Z,t)\) on \(L\). The hyperplane is real,
for instance by its real tangent span at the origin.
Its fixed normal pairs nontrivially with \(v'\) generically.
Thus the extra direction above is independent of the flow
tangents in residue over the formal fraction field,
proving the promised boundedness. Multiplicity two would
give an unbounded \(tt\) derivative there. Multiplicity
three gives \(H=\gamma t^3\), \(\gamma\ne0\).

In the cubic case reparametrize by the actual \(Z\)
directions using formal inversion, writing the last
coordinate as \(t_\epsilon(Z)=o(1)\). The scalar
\(\epsilon^{1-a}\partial_t(P_\epsilon)_t\) reduces to
\(6\gamma t\), so has a unique small formal root \(t_0\)
with coefficients polynomial in \(Z\) by successive
solution. Boundedness along the family gives
\(t_\epsilon-t_0=O(\epsilon^{1-a})\).
Replacing \(t_\epsilon\) by \(t_0\) does not change the
reduction of the output, by bounded first derivative and
higher derivatives of order at least \(a-1\). Thus \(\bar
Y'\) would be parametrized by polynomials in \(k\)
variables, since its component off \(L\) is fixed. This
contradicts the degree obstruction below.

If \(a=1\), the reduced map \(P\) on \(L\) has degree
at most two. Its derivative is singular on the family by
the conormal calculation. If the determinant vanishes
identically, the total image has dimension \(k\), since
it contains the rank-\(k\) family. A general \(k\)-plane
in the source then parametrizes a dense subset of the same
image. Otherwise the family closure is a hypersurface
component of degree at most \(k+1\) in \(L\). In either
case adding back the fixed component off \(L\) produces
the forbidden family in the next paragraph.

### Why the parametrizations are impossible

For completeness here is a check of the degree obstruction
in the moving setting. Let \(M\) denote the irreducible
closure of the angular targets on the chosen sheet. At a
general point the projective normal gives \([v]\), and
\(v\cdot\bar Y=R(v)\). Hence the expression
\[
       \frac{R(v)}{\prod b_i}\,
          \iota_{\rm Euler}(dv_1\wedge\cdots\wedge dv_{r-1})
\]
in linear coordinates on \(K\) is a rational top form
on \(M\). It is homogeneous of degree zero, horizontal
and nonzero since the projective normal varies fully.
At any divisorial place over this field, scale the
coordinates of \(v\) to be integral with one a unit.
The \(b_i\) that vanish in residue form part of affine
parameters there, by the single relation with nonzero
coefficients. Thus after removing \(R\) there is at
worst a logarithmic pole, since a wedge uses a
uniformizer differential at most once. A vanishing
\(b_i\) forces positive integral order of \(R\) by
its power identity, canceling the possible pole.

In each case above the family is dominant onto \(M\)
over the constants because it passes through the
original generic \(\bar Y\). Over the algebraic closure
of the angular coefficient field it has differential
rank \(k\). Thus upon pullback one can wedge the form
with \(k\) angular base differentials to obtain a nonzero
absolute top form, then divide by the base volume to
obtain a relative top form. It is regular at each
geometric divisorial place trivial on the base, since
the base differentials remain independent on the
residue field.

No such form exists on an irreducible hypersurface
of dimension \(k\) and degree \(\delta\le k+1\), including
an affine \(k\)-plane. Project its projective closure
from a point at infinity outside it to projective
\(k\)-space. A linear last coordinate \(x\) is a
primitive generator of degree \(\delta\), integral on
the affine chart and with pole at most the pullback of
infinity. Multiply the form by \(x^j,\ 0\le j<\delta\)
and trace to the base of the projection. Each trace is
regular on affine space with pole order at most \(j\)
at infinity: at ramification index \(e\) the pulled-back
local base volume has order \(e-1\), and field trace
rounds a coefficient of order greater than \(-e\)
up to nonnegative order. At infinity first clear the
allowed pole. Every nonzero affine regular top form
has pole order at least \(k+1\), so all these traces
vanish, contradicting the nondegenerate field trace
pairing. This proves both contradictions.

## 5. Result and controls

This verifies that no real competitor can realize
the mixed coincidence, and that the all-even comparison
uses the correct height even when the marked weight is
singular. The two strict inputs use the
[strict theorem](A_STRICT_SECOND_GUIDE.md).
At general nonconical branch points the folds give a
meridian sign equal to the parity of the number of
critical packets. Freeness of the deck action there
gives trivial products around the local cycles, by
choosing disjoint neighborhoods of the inverse points.

Run [the exact controls](tools/check_a_wall_signs.py) with

    python -B tools/check_a_wall_signs.py

The script checks 2,044 confluence inputs including a
single zero and arbitrary repeated nonzero letters,
60 signed charts with 888 ordered pairs, 47 bivariate
log-gradient fiber controls and strings of degrees
2 through 32. The derivative comparison uses the full
weight moments, independently of alternant division.
One odd-label control reverses a replacement sign,
which explains why positivity cannot simply be dropped
from the argument as written. The tests corroborate
the identities and do not count critical packets in
arbitrary rank.

## 6. Independent audit of two later ingredients

### The [universal distinct-letter jet](A_WALL_JET.md)

I obtained the same interpolation contradiction independently.
For the original exponent span \(V\), write \(\ell_j\) for
its cardinal polynomials and \(I\) for interpolation in \(V\).
The polynomials
\[
                  Xg-I(Xg),\qquad g\in V
\]
are exactly the span of the column replacements times
\(\Delta=\prod(X-t_j)\). Their kernel as a map from \(V\)
has dimension \(z\), the number of unit exponent gaps,
since precisely those monomials remain in \(V\) upon
multiplication by \(X\). This verifies the dimension
\(l-z\) without an assumption on independence of all
replacement polynomials.

For the derivative identity put \(R_i\) equal to the
Schur ratio with letter \(i\) replaced by \(X\).
At \(t_j,\ j\ne i\), both cardinal polynomials
\(\ell_i,\ell_i^0\) vanish simply. The mixed Hessian
test gives \(P_{ij}=P_{ij}^0\ne0\), ensuring the
numerator derivative does not vanish. The second
log-coordinate derivatives divided by the first
differ by \(2D\log R_i\) via the product rule.
The repeated third test gives precisely \(2u_j\)
for this difference by differentiating \(P_{ij}\).
At the own node this follows directly by replacement.
Every member \(Q\) of the ratio span thus satisfies
\(DQ(t_j)=u_jQ(t_j)\). Killing \(l-z-1\) values
forces \(Q\Delta\) to have at least \(3l-2z-2\)
real nonzero roots counted with multiplicity.
An odd label saves at least one in the Descartes
bound because the gap *after* adjoining \(XV\) is
the label itself at every positive label. In the
all-even case positivity and the pair and triangle
identities of §3 give a rank-one array of values.
Evaluation is injective by the same double-root
test at all \(l\) nodes. As \(l-z\ge2\) this too
is impossible.

### The [two-odd-label singular zero](A_WALL_TWO_SIGN.md) §1

Here the exponent space has exactly two even gaps.
Removing an interior endpoint of one merges it with
its neighbor and removes exactly one even gap, also
when the two are consecutive. There are at least
three exponents. Removing an endpoint of the remaining
even gap gives an alternating list of length \(l-2\).
The Descartes bounds for these three spaces are
\(l+1,l-1,l-3\). Thus the full confluent matrix at
a zero has corank exactly one, and any \(l-2\)
upper-truncated columns are independent.

For a cluster of multiplicity \(p\), let the columns be
\(M_0,\ldots,M_{p-1}\) with the factorial normalization
in that note. Its common motion only changes the
determinant through \(pM_p\) in the last column.
In the unique left-kernel polynomial \(P\), a nonzero
right-kernel coefficient on that column therefore
requires one additional root multiplicity at a
singular point. At most one cluster can pay for this.
Two zero last coefficients would violate the
\(l-2\) independence. A lone cluster is impossible
since consecutive jet evaluation of distinct powers
is a Vandermonde in the exponents up to units. Hence
there are just two clusters \(x,y\), sizes \(p,q\),
with the last coefficient at \(x\) zero. Necessarily
\(p\ge2\), and the penultimate coefficient there is
nonzero by the same independence. The root orders
of \(P\) are exactly \(p,q+1\), exhausting Descartes.
By homogeneity there are finitely many ratios, since
evaluation at all ones is positive.

In fact the log Hessian on the sum-zero space of
this block has **full rank \(l-1\)**. To verify the
stronger bound, on a contrast \(h\) of any cluster
of size \(s\ge2\), replace its columns by coefficients
of the vector remainder modulo \(\prod(z-h_i)\).
The only quadratic changes are
\(-e_2(h) M_s\) and \(-e_2(h) M_{s+1}\) on the
penultimate and last columns respectively.
There is no linear change. At \(x\) the first term
contributes nontrivially and the second disappears
by the zero last coefficient. At \(y\) the first
term disappears because \(P\) has order \(q+1\),
and the last contributes nontrivially by that same
exact order and the nonzero last coefficient there.
This covers the \(y\) contrasts when \(q\ge2\);
there are none for \(q=1\). Thus both contrast
spaces have nonsingular scalar forms. Moving \(y\)
as a unit gives a nonzero quadratic term from
\(\binom{q+1}{2}M_{q+1}(y)\) in the last column.
Every other possibility through that order lies
in the hyperplane annihilated by \(P\). Symmetry
kills all mixed terms between these three summands.
Changing to log coordinates preserves rank at the
critical point, and the common scaling line is
already null by homogeneity. This proves the stronger
rank assertion and therefore the bound used there.

On a face the adjacent differences in each block
are consecutive original labels after ordering by the
exposing direction. A boundary label between blocks
is absent. Thus the total number of odd differences
on all blocks is at most two in this application.
In particular a singular block as above cannot coexist
with another vanishing real block. Two smooth zeros
on separate blocks use the distinct rank-two argument
cited in that note.
