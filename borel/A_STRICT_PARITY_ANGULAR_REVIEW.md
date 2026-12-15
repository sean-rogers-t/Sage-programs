# Independent calculations for the angular quadric and the pin trace

This is an internal proof check of the
[angular quadric obstruction](A_STRICT_ANGULAR_QUADRIC.md)
and the [rank-one pin argument](A_STRICT_ANGULAR_PINS.md).
The second half gives a different calculation on the two active
clusters. The [adjusted velocity frame](A_STRICT_CONTACT_ADJUSTED.md),
the [earlier angular and top-form tests](A_STRICT_ALTERNATE_REVIEW.md)
and the mark's strict angular curvature are inputs.

## The rank-two hypothesis

Set \(K=\ker\lambda\), \(U=\langle\bar u_i\rangle\),
\(h=-\nu J\) for the full Hessian \(J\). In the case
\(c=1+\rho>1,\ j=0,\ \lambda(w)=0\) we have
\(C_i<1+\rho\), \(J u_i=O(\epsilon^{1-C_i})\)
and \(J e=\epsilon^{-\rho}(-A\lambda+o(1))\).
Consequently \(h\ge\rho\), and \(J_*\) of order \(-h\)
kills \(U\) of codimension two. Rank two requires \(h=\rho\)
and \(v\in U\). The latter holds also at the moving
generic point by the actual kernel. If \(C=0\), all \(U\)
would annihilate the quartic by differentiating the
vanishing third derivatives at the leading units. In the
two-cluster case this is impossible by essential
dimension \(P+Q-1\ge3\) of the quartic.

For \(C>0\) let \(l\) count the fastest columns and \(T\)
denote the normalized slower span. The fast formal flows
at fixed \(\epsilon\) have displacement reduction of rank \(l\)
in \(W=K\cap T^\perp\) of dimension \(l+1\), and their
angular outputs have rank \(l\) in \(\pi Y+W\).
The rank checks are written out in §3 of the
[large-cubic proof](A_STRICT_PARITY_ANGULAR.md).
The tangent space of the displacements is \(U'\cap T^\perp\),
so it contains \(v'_W\). A displacement hyperplane would
give one fixed nonzero vector of \(W\) annihilated by all
\(v'_W\), contradicting angular curvature.
This reasoning requires \(v\in U\) for the nonplanarity
of the source, and that membership has been provided.

At the first gradient-variation order \(a\le C-h<1\),
the limiting potential \(H\) has degree at most four and
its gradient is zero on these displacements. If \(H|_W\ne0\),
the displacement closure is an irreducible hypersurface
of degree at least two occurring twice there. Indeed the
vanishing of all first derivatives implies order at least
two at its generic smooth point. This forces a square
quartic on \(W\) and hence on \(K=T+W\).
For the rectangular quartic this is impossible even over
the complex field. In (1) of the
[two-cluster formula](A_STRICT_PARITY_FOUR.md), leave
one variable \(X_i\) and one \(Y_j\) free, and set all
others to zero. The polynomial vanishes, while its derivative
in a different \(X_l\) is
\[
      -\frac{12}{P(P^2-1)Q}X_i^2Y_j+
        \frac{12}{P(P-1)Q(Q+1)}X_iY_j^2
\]
in the normalization \(F(\mathbf1,0)=1\). Here
\(\partial_{X_l}s_{21}=X_i^2\) and
\(\partial_{X_l}s_{11}=X_i\) on this plane.
Choose nonzero \(\lambda_i,\lambda_j\) and the corresponding
nonzero ratio \(\lambda_i X_i+\lambda_j Y_j=0\).
At least two distinct such ratios exist by regularity,
so one avoids the further linear zero of the displayed
derivative. The \(X_i\) partial vanishes, hence \(DF\) is
not parallel to \(\lambda\). The restriction has a smooth
zero. Common translation removes the need to impose the
sum-zero constraint separately on this two-letter check.

It follows that \(H=xQ(Z)+x^2B(x,Z)\) for the coordinate
\(x\) along \(\lambda\), with \(\deg Q\le2,\ \deg B\le1\).
For \(Q=0\) the Hessian at zero would have rank at most one,
forcing \(a<C-h\). The Hessian then vanishes at all moving
points after reduction, since the moving unscaled Hessian
still has order \(-h\). Thus the affine \(B(0,Z)\) vanishes
on the nonplanar displacement family and is zero identically.
For the pure cube, \(a\le0\) is impossible by weighted
harmonicity, and \(a>0\) requires \(C>p\) by displacement
to a wall. Its nonzero trace gives
\(C+h<2C-a\le\max(2p,p+h)\). Thus \(p>h\) and at the pin
through degree three we get \(L\) plus at most a multiple
of \(L^3\). The affine-wall argument of §5 of the two-cluster
proof applies without assumptions on the scalar order.

## The critical value on the quadric

If \(Q\ne0\) it must define an irreducible quadric since
the displacements lie on it but in no hyperplane. At a smooth
point choose a local section \(b_0\) with \(dQ\,b_0=1\)
and shift \(Z\) by \(\xi b_0(Z)\) normally. The reduced
Hessian in \(x,\xi\) is
\[
         \begin{pmatrix}2B(0,Z)&1\\1&0\end{pmatrix}.
\]
Its determinant is \(-1\). In particular \(a=C-h\) since
otherwise the scaled Hessian vanishes on the whole moving
family. Rank two at the initial point now implies \(dQ(0)\ne0\)
by the same block calculation, so the original family starts
in a smooth patch even if the quadric is singular elsewhere.

The implicit critical lifts differ from the true normal
coordinates by \(O(\epsilon^{1-a})\) by the invertible
divided difference. The potential values therefore differ
by \(O(\epsilon^{2(1-a)})\). The tangential derivatives
differ by \(o(\epsilon^{1-a})\) because the limiting mixed
normal-tangent block vanishes. By density the coefficients
of the lifted value below order \(1-a\) are constant on
the quadric successively. This is needed before comparing
different choices of transversal. Since lower coefficients
are constant, all the order-\((1-a)\) coefficients are the
same rational function evaluated at the common reduced
point. Its differential is exactly the tangential pairing
with the first marked output. It is regular at every smooth
point, as the implicit equations can be solved there with
regular coefficients.

For a singular irreducible quadric, translation to a singular
point gives a form of rank at least three. Over the algebraic
closure write its equation \(uv+q(y)=0\), with \(q\ne0\).
In its coordinate domain \(R\), multiplication by \(v\)
is injective modulo \(u\), since \(v\) is a polynomial
variable over the ring defined by \(q(y)=0\). It is thus
injective modulo every \(u^j\) by cancellation and induction.
This proves \(R[1/u]\cap R[1/v]=R\), enough to extend the
critical value from the smooth locus to a polynomial. The
coefficients can be made real by averaging conjugate lifts.

The polynomial lift gives
\(\pi Y'=\operatorname{pr}_T\pi Y+\nabla B_1+t\nabla Q\)
with \(v'_W\cdot\nabla Q=0\). For a singular quadric the
consistent real linear system for a critical point gives
a real solution, and all such points have the same value
zero. A line through that point and a general real point
of the quadric scales \(\nabla Q\) by a scalar. The
[fixed-direction chamber proof](A_STRICT_ALTERNATE_FOLD.md)
applies locally on this line. Its polynomial data are the
lifted gradient and constant slope after absorbing the
nonzero line parameter into the unknown scalar. Uniqueness
of the chamber maximum identifies the local branch, so
continuation for the polynomial data gives the contradiction
with full angular rank.

For a smooth quadric I checked the
[bordered determinant alternative](A_STRICT_CONTACT_QUADRIC.md).
A translation direction of the level gives the preceding
fixed-slope proof. Without one, the quadratic matrix is
invertible or has one-dimensional kernel on which the
linear part is nonzero. The leading coefficient of the
bordered determinant is then a nonzero constant on the level.
The unknown \(t\) is integral of degree at most \(l\), so
the marked letters are integral units by their weighted
product. The compactification has one irreducible divisor
at infinity for \(l\ge2\) in full rank, or is the affine
space compactification in corank one. Normalization thus
allows at most \(l\) boundary primes and unit rank at most
\(l-1\), inconsistent with angular rank \(l\). In full
rank and \(l=1\), the conic is rational and the determinant
gives degree one in \(t\), so the
[top differential argument](A_STRICT_ALTERNATE.md)
excludes the resulting moving rational curve.

## A second pin calculation when \(k\le2p\)

Use the midpoint identity of §1 of the
[rank-one pin proof](A_STRICT_ANGULAR_PINS.md). Its
coefficients can be obtained by writing
\(u=t+d/2\), expanding \(f(t)\) in even powers of \(u\),
then evaluating at \(u=d/2\). A quartic term \(c u^4\)
contributes \(4c u^3\) to \(f'\) and \(12c u^3\)
to \(u f''\), so their difference is
\(-d^3 f^{(4)}/24\) through that order.
Since \(F(\alpha)=12c_P/P\) within the first cluster,
every actual active pin satisfies
\(\sigma\le p+2p_\alpha\). In particular \(\sigma\le3p\).
Thus the pin limit through degree four exists.

If \(\sigma<3p\), every maximal pin restricts to degree at
most three, hence at most two by the even symmetry. Thus
\(2\lambda(\alpha)/d_\alpha=J_0[\alpha,\alpha]\),
with \(d_\alpha\) the scaled log difference. The scaled
radial trace is the trace of \(J_0\) plus the sum of these
terms, which cannot vanish for a real rank-one matrix.
The zero matrix is also impossible by regularity at a maximal
pin. The same single-pair formula remains true at any maximal
pin outside the two clusters when \(\sigma=3p\).

Assume now \(\sigma=3p\). Then every active pin has
\(p_\alpha=p\), and \(k=2p\) by the third derivative
midpoint identity. We have \(C\ge p\) by differentiation
of the third derivatives in at least one angular direction
acting on \(F\). Recenter the two affine permutation groups
with mean-zero shifts \(u,v\) within their clusters.
The mixed block between the centered variables at the
actual center is
\[
                       -24\xi(PQ-1)c_Pc_Q u v^t,
\]
since both centered variables require degree at least two.
It is nonzero, so \(h=p\).

One may prove alignment **before** bounding the cluster
sizes. If \(J_0\) is not on the \(\lambda\) line then
\(v_{\rm normal}\in U\), since it lies in the intersection of
the two distinct kernel hyperplanes containing \(U\).
Thus the nonplanar displacement property proved above
holds. The first order of variation at scale \(C\) is now
\(C-p<1\), with nonzero restriction of its quadratic part
to \(W\) by the failure of alignment. If \(C>p\) it is
only quadratic, and if \(C=p\) the top term is \(\xi F\).
The same repeated-hypersurface argument excludes both.
We may therefore write
\(J_0=\tau\lambda\lambda^t,\ \tau\ne0\).

The mixed block now forces the first-cluster gradient
projected to centered variables to equal \(A u\) for
some \(A\ne0\), and similarly for the other cluster.
Holding all other coordinates fixed, the recentered
polynomial on the first centered space has the form
\[
       a\Big(\sum_i X_i^2\Big)^2+b\sum_i X_i^3
                      +d\sum_i X_i^2+\text{constant},
           \qquad a=3\xi c_P/P .
\]
This follows from the quartic and separate symmetry of
lower terms on the mean-zero space. At \(X=u\) the
centered gradient is
\[
       (4a\|u\|^2+2d)u+
                      3b\,\operatorname{pr}_{\mathbf1^\perp}
                                      (u_i^2)_i .
\]
If \(P\ge3\), all entries \(u_i\) are distinct, so the
projected vector of squares is not proportional to \(u\).
This forces \(b=0\). Its Hessian would be
\(A I+8a uu^t\), whereas alignment requires a scalar
multiple of \(uu^t\). Since \(A\ne0\) this is impossible
on a centered space of dimension at least two. Thus \(P=2\),
and similarly \(Q=2\). This check does not use the mixed
mean-difference derivative of the reference proof.

Write the centered vectors as \((X,-X),(Y,-Y)\), with
actual shifts \(r,s\ne0\). Use \(\lambda_X,\lambda_Y\)
for the two derivatives, i.e. the root differences, and
put \(A=\lambda_X/r,\ B=\lambda_Y/s\). Both are nonzero.
The top term is \(\xi(X^2-Y^2)^2\), and lower contributions
are quadratic in each variable separately with no mixed
term. At \((r,s)\), the three Hessian entries in these
coordinates are
\[
                A+8\xi r^2,\quad -8\xi rs,\quad B+8\xi s^2 .
\]
Here the coordinate directions are the actual roots, not
unit vectors. Equating to the aligned rank-one form gives
\[
          \tau AB=-8\xi,\qquad
             \tau(A+B)r^2=\tau(A+B)s^2=1
\]
by substitution and division by \(A,B\), respectively.
The two active contributions to the trace equation sum to
\(A+B\) since their signed pin distances are \(2r,2s\).
This sum has the strict sign of \(\tau\), as does the
trace. Every remaining maximal pin has this sign by the
single-pair equation. Thus the trace cannot vanish.

The symbolic and finite-difference checks for the quartic
and midpoint constants are linked from the
[rectangular proof](A_STRICT_PARITY_FOUR.md) and
[angular derivative proof](A_STRICT_PARITY_ANGULAR.md).
I found no unresolved local implication in the two
arguments reviewed here, conditional on the indicated
earlier inputs. This is not an external literature or
priority assessment.
