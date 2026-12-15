# A complex normal test at infinity

This project deduction uses the strict real type A setting of
[the early angular comparison](A_STRICT_SECOND_EARLY.md),
with \(n\ge7\), nonconstant growth \(w\), and \(L=\lambda(X)\).
Use independent log-letter coordinates, extending by common
translation. Here \(\lambda\) is real with at most one zero
entry and \(\lambda(w)=0\).

At \(p=\rho<C,\ a=\alpha=C-p,\ q>\alpha\), suppose the initial
Hessian has rank one and \(v\in U\), in the notation of
[the maximal pin comparison](A_STRICT_ROUTE_RANK.md).
Then **the entire potential at order \(\alpha\) is quadratic**.
The argument also gives a normal test on a complex component,
without assuming a real point at infinity.

## The homogeneous problem

Write
\[
 G(\epsilon^C X)=\lambda+\epsilon^\alpha\nabla H(X)
                                  +o(\epsilon^\alpha),
 \qquad H''(0)=\tau\lambda\lambda^t,\qquad \tau\ne0.
\]
Along the fixed-radial angular displacements at scale \(C\)
the Hessian is the same matrix by the trace argument of
§3 of the maximal pin comparison. Consequently
\(H-\tau L^2/2\), its gradient and its Hessian vanish on
the family. The family lies in \(L=0\) with rank \(n-2\)
after adding common translation. It is not contained in
an affine hyperplane there. Indeed its tangent at the
varying center is the span of the varying normalized
angular residues and common translation. In the affine
case the fixed unit normal \(b\in K\cap U^\perp\) would
be killed by every moving conormal on the fastest angular
motions by \(v\in U\), impossible by the strict curvature
argument in §2 of the early angular comparison.

The difference \(H-\tau L^2/2\) is real harmonic since the
Laplacian is constant. If it is nonzero its degree \(\ell\)
is at least four. In degree three the Hessian entries are
affine and vanish identically on \(L=0\) by nonaffinity,
giving a repeated factor of a nonzero harmonic polynomial.
Write \(F=H_\ell\). By §1 of the maximal pin comparison,
\(\gamma=\nu g(0)\le p\). Use
\[
 t=C-\gamma\ge\alpha,\qquad D=t+\alpha .
\]
By [the cycle theorem](A_STRICT_CONTACT_CYCLE_FACTOR.md),
\(F\) is a nonzero sum of length-\(\ell\) simple cycle forms
with no low chord for the cliques \(2u_{ij}<D\), where
\(u_{ij}\) are the reference orders at scale \(C\). In
particular \(L\nmid F\). Thus the family closes to a
hypersurface in \(L=0\) with equation \(S\). The restrictions
of \(F\) and its derivatives through order two vanish on
every component \(V_0\) of the zero set of the highest part
of \(S\) inside \(L=0\). In fact the restrictions of the
corresponding derivatives of the difference are multiples
of \(S\). This reasoning includes vanishing of the top
restriction itself.

Here \(F\) is translation invariant, harmonic, and killed by
\(w\), the last assertion by taking the scaled radial
derivative with \(C>\alpha\). We can take \(V_0\) invariant
under translation and \(w\). In detail \(S\) divides the
restriction of the difference to \(L=0\), which is invariant
in both directions, so \(S\) and its top homogeneous factors
are invariant by additivity of degree in each of those
directions. At a generic point of \(V_0\) the first nonzero
term of \(F\) has degree \(m\ge3\). Call this term \(J\).
It is harmonic and depends only on the two-dimensional
conormal \(N\) there. This follows by differentiating lower
Taylor coefficients that vanish along \(V_0\). We have
\(\lambda\in N\subset\langle\mathbf1,w\rangle^\perp\).
We use the ordinary bilinear metric over the algebraically
closed field of these coefficients. It can degenerate
on \(N\).

## Orders and three consequences

Take sufficiently small positive rational \(h\). Use the
coarser scale \(C'=C-h\) and put
\[
 a'=\alpha-(\ell-1)h,\quad t'=t-h,\qquad D'=t'+a'=D-\ell h .
\]
The first nonconstant gradient coefficient there is precisely
\(\nabla F\) at order \(a'>0\). In fact the degree \(i\)
piece of the former gradient loses \(ih\) in order. All
higher pieces with \(i\ge\ell\) still cost more than \(a'\)
by discreteness for finitely many \(i\) and then by the
linear order bound from the finite character sum with
\(C'>0\). We have \(C'-p>a'\) and \(t'>a'\).
The cliques of §4 of the early angular comparison at this
new scale are exactly the previous strict low cliques, since
\(2(u_{ij}-h)\le D'\) is equivalent to \(2u_{ij}<D\)
for sufficiently small \(h\).

Here are the consequences needed below. Call a pair crossing
when it is in different cliques.

1. For any three distinct indices \(i,j,k\) in one clique,
   \(F_{,ijk}=0\) identically by cycle support. Thus also
   \(J_{,ijk}=0\). Every slot with nonzero pure directional
   derivative \(\partial_i^{m-1}J\) satisfies
   \[
      m-1\le n-m_i-1,\qquad
      m_i=\#\{j:\nu(s_j/s_i-1)>0\}
   \]
   including \(i\). This is (2) of the early angular comparison
   at scale \(C'\), since \(F\) has degree at least \(m-1\)
   in that slot, and \(m-1\ge2\). The single-letter estimate
   can be made at a general real translate of \(F\) before
   passing to the function field of \(V_0\).
2. For crossing \(i,j\), the mixed derivative
   \(P=J_{,ij}\) satisfies \(P P_{,ij}=P_{,i}P_{,j}\).
   This follows first for \(F_{,ij}\) from the Cramer identity
   (1) there, then for the indicated lowest homogeneous term.
   If \(P\ne0\), each of its linear factors is killed by
   \(\partial_i\) or \(\partial_j\) by the double pole of
   the mixed log derivative.
3. If \(m=3\), on a crossing pair at most one of
   \(J_{,iij},J_{,ijj}\) is nonzero. A nonzero \(J_{,iij}\)
   marks \(i\to j\), and every triple of distinct vertices
   with nonzero cubic coefficient crossing the partition must
   admit a cyclic orientation respecting the marks.

For the last assertion use the shifted alternants at the
generic point of \(V_0\), with orders \(a',t',D'\). The
nonlinear log term at order \(D'\) is the variation of \(F\)
after removing constant and linear terms, times a nonzero
constant. All pair products agree with their references
strictly past \(D'\) by the vanishing Hessian there.
The proof of §5 of the early comparison now applies. It
uses only the mixed log derivatives, triangle and quadrilateral
sums, pair products, and the ultrametric on reference orders,
all valid at a complex point. In particular this step does
not use any sign comparison for internal triangles.

## Complex binary forms

Suppose first \(N\) is nondegenerate. Take independent null
forms \(z,z'\) spanning it. Then
\[
                         J=A z^m+B(z')^m .
\]
Every nonzero null form here has at least three nonzero entries
since it kills common translation. A single power is impossible.
Indeed by consequence 2 its support is contained in a clique,
contradicting consequence 1 on three distinct supported slots.
Thus \(AB\ne0\).

There is no slot with \(z_i=0,\ z'_i\ne0\). Otherwise every
\(j\) with \(z'_j\ne0\) belongs to the same clique by
consequence 2, since \(J_{,ij}\) would be a pure power on
that pair and neither derivative kills \(z'\). Three distinct
slots in this clique including \(i\) violate consequence 1.
The reverse holds too. Thus the two supports coincide and
contain all active slots \(\lambda_i\ne0\). There must be
a supported crossing pair by consequence 1, since
\(\partial_i^{m-1}J\) is nonzero on each supported slot
and a single such clique would contain at least \(n-1\)
slots. For any such pair \(J_{,ij}\) has \(m-2\) distinct
linear factors. Consequence 2 gives \(m\le4\).

Now suppose \(N\) is degenerate. Since \(\lambda^2\ne0\),
its radical is a line spanned by a null form \(z\).
Harmonicity gives
\[
                           J=z^{m-1}z'
\]
for \(z'\in N\). As before a pure power is impossible,
so \(z'\) and \(z\) are independent. If \(m\ge4\), the
mixed derivative on any two slots of the support of \(z\)
is a nonzero multiple of \(z^{m-3}\) times a linear
form with nonzero \(z'\)-coefficient. Thus all supported
slots for \(z\) belong to a single clique by consequence 2.
Any three such slots have a nonzero third derivative,
contrary to consequence 1. This leaves \(m=3\).

If some \(j\) has \(z_j=0,\ z'_j\ne0\), then the clique
of \(j\) contains all but at most one slot in the support
of \(z\). Indeed two distinct supported slots \(i,k\)
outside that clique would both be marked into \(j\) by
the repeated derivatives, inconsistent with
\(J_{,ijk}\ne0\) by consequence 3. All such \(j\)'s must
lie in the same clique since the support of \(z\) has
size at least three. The clique now contains at least
\(n-2\) slots, as only one further slot can be omitted
by both forms. But \(\partial_i^2 J\ne0\) at each
supported \(i\) of \(z\), violating consequence 1.
Hence in this case too the support of \(z\) contains
all slots where at least one of the forms is nonzero.

## The two remaining degrees

At \(m=3\) let \(I\) be the union of the supports of the
two forms. On \(I\) there are group coordinates \(\theta_i\)
such that \(J_{,ijk}=0\) exactly when
\(\theta_i+\theta_j+\theta_k=0\), with repetitions allowed.
In the nondegenerate case use the multiplicative group
in additive notation, taking \(\theta_i\) to be \(z_i/z'_i\)
times a fixed cube root of \(-A/B\). In the degenerate
case take \(z'_i/z_i\) in the additive group.
Equality of these coordinates means the column pairs
\((z_i,z'_i)\) are proportional, and the coordinates
are not all equal by independence.

Consequence 3 now gives the argument of §2 of
[the binary cubic exclusion](A_STRICT_ALTERNATE_BINARY.md)
without a reality condition. To spell out the transfer,
for distinct coordinates on a crossing pair the marked
orientation \(i\to j\) is characterized by
\(\theta_i=-2\theta_j\). Equal crossing coordinates must
satisfy \(3\theta_i=0\). Two incoming vertices violate
the triple rule and all outgoing neighbors have the same
coordinate, by the same angle sums. The classification
there uses just these group relations. It gives either
a single clique, two cliques of sizes \(2,2\), or a singleton
and its complement in \(I\). In the last two cases the
sum of the column pairs on one clique is nonzero.
Since the sum over \(I\) is zero both unweighted and
weighted by \(w\), the growth on the two cliques agrees.
A single clique is impossible by consequence 1 since
\(\partial_i^2J\ne0\) for all \(i\in I\).
The case \(2,2\) has too few vertices. In the singleton
case nonconstant growth forces the complement to have
\(n-2\) slots, again impossible by consequence 1.

Finally \(m=4\) occurs only in a nondegenerate plane.
Each supported slot projects to a nonisotropic vector
since both null coordinates are nonzero. The two factors
of \(J_{,ij}\) for a supported crossing pair are distinct
and perpendicular under the bilinear metric. Thus the two
projected slot directions are perpendicular by consequence 2.
There are exactly two cliques on the support and each
projects to a single line. Use orthonormal coordinates along
these lines over the algebraic closure. The mixed second
derivative along them is a nonzero multiple of their
product, so \(J_{,iijj}\ne0\) on each supported crossing pair.

Section 6 of the early angular comparison applies from this
point. Indeed the shifted squarefree cubic coefficients
vanish, so crossing triangles have cost strictly greater
than \(D'\). A nonzero repeated quartic coefficient on a
crossing pair requires a cost-\(D'\) quadrilateral with
that pair opposite, by the closed walk calculation there.
The opposite diagonal must also cross, and the squarefree
coefficient is nonzero, so all four slots are supported.
Use the labeling \(i,k,j,l\) in order with \(i,k\) in one
clique and \(j,l\) in the other. The shortest two-arrow
estimate of that section gives
\[
 \nu B_{ij}>d_*=\nu(B_{ik}B_{kj}),\qquad
             \nu(B_{is}B_{sj})\ge d_*
\]
for every \(s\). In the shifted matrix differential
\(\mathrm d B_{ij}=\sum_s B_{is}B_{sj}(\mathrm dX_j-\mathrm dX_s)\),
differentiation along \(V_0\) preserves orders since
the small parameter is fixed. Dividing by \(\epsilon^{d_*}\)
and reducing gives a covector in \(N\) with zero entry at
\(i\) and nonzero entry at \(k\). This contradicts the
parallel nonzero projections of these slots. The argument
excludes the last complex case and proves the assertion.

## Scope

The normal test in the last two sections only needs the three
listed consequences, harmonicity of the first normal term,
and the configuration of \(\lambda,w\). In particular it does
not require \(V_0\) to have real points. For the application
above the real alternant sign argument is used at the original
center to supply the cycle support. It is never applied at
the complex component.
