# Audit of the large scalar order and the weighted pin test

These are checks and deductions for the
[strict type A program](A_STRICT_SECOND_SESSION.md).
The input here is a real family as in
[the isolated-slot proof](A_STRICT_DEFORM_TIE.md) with
\(n\ge7\), except that the growth vector \(w\) is initially
assumed only nonconstant. The marked vector has distinct
entries, with at most one zero. The largest pin order is
\(p>0\), and the first three positive degrees of the scaled
scalar have bounded coefficients and reduce to
\[
    L+\tfrac12 h L^2+\tfrac12 L^2(b\cdot X),\qquad
                     L=\lambda\cdot X .
\]
The scalar order \(\gamma\) is positive, allowing infinity.
The conclusions below concern the use of this jet. The earlier
geometric arguments producing it are separate inputs.

## 1. Weighted pin derivatives

I recomputed the diagonal identity in
[the weighted proof](A_STRICT_DEFORM_PIN.md) directly from
the normalized exponential-column determinant. Its second
derivative on column \(i\), divided by the determinant at
the moving evaluation point, is \((B^2)_{ii}\) in the
moving basis. Differentiating in column \(j\) gives
\((B^3)_{ij}\delta_{ji}-B_{ij}(B^2)_{ji}\).
After weighting by \(f_i\), summation gives exactly
\(\operatorname{diag}(B^3F-B^2FB)\) as a vector.
With \(R=B[B,W]\), the matrix for \(F=W^2\) is
\[
                 BRW+R(BW-WB)+BWR .
\]
Indeed the two intermediate pairs cancel upon expansion.
Only diagonal squares and reciprocal entry pairs occur after
using \(R=\epsilon^p(p B-\dot B)\) and taking the diagonal.
The logarithmic order estimate therefore needs no bound
on individual entries. The sign uses
\(W=-\operatorname{diag}\dot{\log s}\).

For \(u=\epsilon^p/g(0)\) integral the loop and pair bounds
follow from the first two log derivatives. The divided
weighted derivative has order at least \(p-\nu u=\gamma>0\).
In the jet comparison the only terms transverse to
\(\lambda\) are \(S_f b+2F_0D\lambda\), with
\(S_f=\sum f_i\lambda_i^2\), residue weight \(F_0\),
and negative pin Laplacian \(D\). Subtracting the ordinary
weight times the weighted mean gives
\[
       (f_i-S_f/S)(D\lambda)_i=c_f\lambda_i,
                 \qquad S=\|\lambda\|^2 .
\]
Even in projection to the sum-zero space no extra constant
vector arises, since \(b\) sums to zero and \(F_0\) is
constant on every maximal pin cluster. On each such cluster
multiply by \(\lambda_i\) and sum. The strict sign of the
energy on every nonsingleton and the weighted mean force
\(c_f=0\), also when singletons occur. Applying the result
to \(W,W^2\) and evaluating at a nonsingleton recovers zero
variance on the active letters. This checks the applicability
of §§1–3 of the weighted proof for \(0<\gamma\le p\),
with no angular order condition.

For \(\gamma>p\), boundedness of the full gradient at scale
\(p\) had been an extra hypothesis of the isolated-slot proof.
It follows from the
[balanced first-meeting argument](A_STRICT_DEFORM_MEETING.md),
including when \(\gamma=\infty\). In the applications it also
follows by the earlier first-meeting argument using the angular
scale. In fact if the order of displacements there is \(C>p\),
\(\delta=C-p<1\), it suffices that all gradient degrees
\(i\ge3\) have orders strictly above \(\delta\).
This holds in [the augmented case](A_STRICT_SECOND_AUGMENT.md)
by the degree bound and divisibility through \(2\delta\),
and in the [tangent comparison](A_STRICT_CHANGE_TANGENT.md)
by the bound \(\min(i\delta,m)\) with \(m\ge2\delta\).
For the transverse pure cubic one can use the finer order
\(\beta\) instead of \(C\) by §1 of
[the transverse calculation](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md).
The new argument avoids any dependence on this choice.

More explicitly, take \(0<\eta<\min(1,p,\gamma-p)\)
and shift to a generic point at order \(p+\eta\), as in
§5 of the transverse calculation. Now the displaced scalar
has order \(p+\eta\) and the ratio parameter is a unit.
For the normalized scalar difference at this new scale,
the first gradient correction of order \(\eta\) is parallel
to \(\lambda\), the first Hessian is
\(\epsilon^\eta(h\lambda\lambda^t+o(1))\), and the cubic
tensor after division by \(\epsilon^{2\eta}\) is unchanged
in residue. Indeed a degree \(i\) gradient term after
regrading costs at least \(i\eta\). The log reference
gradient has order at least \(\eta\), its Hessian has
residue \(D\) after dividing by \(\epsilon^{2\eta}\).
Thus the derivative of the quotient denominator in the
weighted equation, projected perpendicular to \(\lambda\),
is \(o(\epsilon^{2\eta})\), being a product of orders
at least \(\eta\) and strictly above \(\eta\).
The unprojected weighted determinant error has order at
least \(p+\eta>2\eta\). This gives the same centered
relation. This also checks the shifted test of §2 in
the isolated-slot proof. For an early difference at order
\(r<p\) use \(\eta<p-r\) and the polynomial in log
velocities divided by \(\epsilon^r\) there. Its entries
remain bounded at the displaced point and have the same
residues. The weighted determinant estimate becomes
\(p+\eta-r>2\eta\). When \(\gamma=p\) use the original
point and the strict gain \(p-r>0\) instead.

## 2. The adjoined slot and the three-outsider argument

After growth isolation let \(o\) be the omitted letter,
and use \(r,\Delta,U\) of the isolated-slot proof.
For \(r=1<p\) the small factor \(G_o=\epsilon Y_o+
O(\epsilon^2)\) has to be kept in all normalizations.
The proof needs \(Y_o\ne0\). This follows in the marked
chart from the varying angular normal.
Contraction of \(J,T\) along the radial log velocity
gives the two mixed limits (8) there since
\(\lambda\cdot U=-\Delta Y_o,\ b\cdot U=-b_0\Delta Y_o\).
In particular the \(i,i,o\) term is included, and
\(J_{oo},T_{ioo}=o(\epsilon)\).
The reference pair and its derivative through \(o\)
cost more than \(2p\), so division by \(G_o\) preserves
strict vanishing. For clarity, on the tie differentiation
of the pair formula gives, up to the reference,
\[
 \frac{\partial_i P_{ij}}{uG_iG_j}
   =-\frac{T_{iij}}{G_iG_j}
       +u\left(\frac{J_{ii}}{G_i}
                      +\frac{2J_{ij}}{G_j}\right)-2u^2G_i .
\]
This reduces to \(-3m_0\lambda_i\) for outsider
pairs, including zero when \(i=o\). In particular
the cyclic comparison of
[the triangle proof](A_STRICT_ALTERNATE_TRIANGLES.md)
is valid with the zero entry. The proof involving a
fourth nonexceptional slot uses a triple already
containing \(o\) if adjoined. Thus its two further
slots are active, and one divides the two-column system
by \(G_s\) for each outsider \(s\) before testing the
determinant. Its three column ratios have distinct
residues after scaling, so some two squared ratios
are distinct. No nonzero assumption on \(\lambda_o\)
enters that test.

For \(\gamma>p\) I checked the discriminant directly:
after dividing by \(u^6(G_iG_jG_k)^2\), constant and
linear orders in \(1/u\) cancel algebraically. The
quadratic term reduces to \(4\sum b_i'-3h^2\) on
three distinct clusters. The normalized reference
entries vanish and the normalized jet entries are bounded,
including for the adjoined slot. Hence the additive
identity (10) there follows by comparing the two
orientations of the exact four-slot product to first
order. The use of real coefficients in the resulting
three-term comparison is necessary.

For \(\gamma=p,\ k=0\) in the notation \(k=\bar u-h\)
of the isolated-slot proof, the cyclic order has the
required orientation. Fix the first slot \(i\). A
directed triangle in its tournament violates the
product identity with vanishing right side. If
\(j<l<s\), the reversed triple \(j,s,l\) would create
the triangle \(i,j,s\) in the tournament at \(l\).
Thus immediate predecessor pairs eliminate every
intermediate outsider in (13). For a list of two
active outsiders there is no intermediate outsider
either. The coefficient on the left uses the reversed
repeated derivative (12), with nonzero value
\(-3m_0u_0\lambda_i\lambda_j^2\). This confirms (14)
also in this branch.

## 3. The resonant matrix and the final contradiction

For \(X_*=0\) on the tie, substituting
\(J_{io}/\epsilon^p\to u_0Y_*\lambda_i\) in the
triangle identity gives exactly \(W\) in (17),
using \(u_0\Delta Y_*=p-A-u_0L_*\).
In the convention \(C_{ij}\) for \(V_{oji}\),
the \(o\)-derivative gives column sum zero and the
\(i\)-derivative gives row sum \(-W_{ii}\).
The path product implies that two-step endpoints
lie in one maximal cluster, and all predecessors of a
vertex with a successor have the same sign of \(\lambda\).
The latter holds for either sign of \(u_0 k\).

I checked the vertex count as follows. A cycle must
use one cluster or two alternating clusters. With
one cluster, a vertex in another cluster forces all
cycle values equal by nonadjacency. The complete
orientation on the cycle would have a directed triangle.
With two clusters, two cycle vertices in one cluster
with opposite nonzero values cannot both be nonadjacent
to a third there. But an opposite cycle vertex needs
two predecessors and a different successor in that
cluster. Thus the graph is acyclic. A vertex maximizing
the nonzero absolute value has a successor by the row
sum, and cannot have predecessors by their sign and
the column sum. The first nonsource must have at least
two predecessors.
Hence there are exactly two sources
with opposite nonzero values, and both point to all
other vertices. Among the latter, those with a further
predecessor obey a fixed distance ratio from the two
sources, giving at most two slots. Those without one
have equal nonzero values by the column equations,
so at most one such slot occurs. Six active slots
therefore exclude nonzero \(W\). This is the use of
\(n\ge7\).

With \(W=0\) the sign in (18) gives
\(\kappa=-khS/2>0\). A disconnected cluster when
\(u_0 k<0\) would require squared mass
\((h/u_0)S/2>S/2\). Thus there is a connected cluster,
since at least two active clusters occur. The tree
gauge of §5 is valid because the selected edges all
have unit pair products. The omitted row and column
estimate uses the radial equation **before** conjugation
and then multiplies by the diagonal ratios. In particular
no derivative of a moving gauge is being suppressed.

Finally \(|\Delta|\ge n/2\) requires the comparison
height \(A_\lambda\ge A_\mu\), and the competing weight
is strict, giving the exponent gap at least two.
These verify the strict exchange inequality of the
[height proof](A_STRICT_DEFORM_HEIGHT.md) at \(p\le1\).
The derivative ratio is first obtained for generic
displacements and then is a polynomial identity on
the initial scalar, so no evaluation of a ratio at a
common zero is used. The two radial contractions give
\(h L_*=H-A>0\) and, on the tie,
\(3b_*=h^2(H-A-p)/(H-A)<h^2\), contrary to the
pin eigenvalue. This confirms the large-order exclusion
under the stated moving chart hypotheses.

Exact independent algebra tests are available for
[the weighted comparison](tools/check_a_strict_deform_pin.py),
[the new balancing estimate](tools/check_a_strict_deform_meeting.py),
[the scalar tie](tools/check_a_strict_deform_tie.py)
and [the ordered cut](tools/check_a_strict_deform_height.py).
