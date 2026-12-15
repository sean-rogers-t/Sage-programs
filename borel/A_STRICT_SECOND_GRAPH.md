# A projected gradient on a moving hypersurface

This is a project deduction for
[the second type A comparison](A_STRICT_SECOND_SESSION.md).
Let \(W\subset K=\lambda^\perp\) have dimension \(m\ge2\)
in the real sum-zero letter space. Write \(E=\langle e_x\rangle
\oplus W\) with \(e_x=\lambda/\|\lambda\|\), and use coordinates
\(x,Z\) in these summands. Write \(\pi_W\) for projection.
All coefficient fields, general-position statements and
conormal hypotheses below are those of the
[polynomial pencil lemma](A_STRICT_SECOND_PENCIL.md).
Use actual scaled gradient \(B_\epsilon\) with
\(D B_\epsilon=O(\epsilon^a)\), \(a>0\), and
\(P_\epsilon=\pi_K B_\epsilon\) in all spatial variables.
Suppose a formal family has actual displacement
\(X_\epsilon\in E\) with reduction \(X\) of rank \(m\),
and on this family
\[
             P_\epsilon(X_\epsilon)=\epsilon Y+o(\epsilon).
\]
Here \(Y\) lies on the first reciprocal hypersurface.
Its full normal \(v\in K\) has a lift \(v_\epsilon\)
with
\[
           v_\epsilon^t D P_\epsilon(X_\epsilon)
                                            =o(\epsilon).      \tag{1}
\]
The coordinate \(x\) varies submersively in reduction. On
the fixed-radial subfamily it is zero in reduction, and
the target and reduced displacement there both have rank
\(m-1\). Those targets lie in a fixed translate of \(W\),
so \(n=\pi_W v\) there has full projective variation by
strict curvature. These ranks persist on general fixed
\(x\) slices by openness, using \(x\) as one local coordinate
and the remaining parameters chosen along the original
fixed-radial motion.

Let \(s\le1\) be the first coefficient order of \(P_\epsilon\)
and suppose its coefficient \(P=P_s\) has the following
properties:

1. It is \(\pi_K\nabla H\) for a polynomial \(H\).
   It is independent of \(T=E^\perp\), so \(P_T=\pi_T P\)
   depends only on \(x\), by gradient symmetry.
2. If \(d=\deg H\ge4\), its top form \(H_d\) is harmonic
   and has the support rules of
   [the repeated-factor lemma](A_STRICT_SECOND_SQUARE.md),
   with fixed chord distances and no reversed common four-cycle triples as in
   [the chord proof](A_STRICT_ALTERNATE_CHORDS.md).
3. In the special case where the reduced family fills an
   affine hyperplane with normal projecting nontrivially
   on \(W\), assume
   \(D P_\epsilon(X_\epsilon)=O(\epsilon)\) on that family.

**Theorem.** This configuration is impossible.

## 1. Useful degree information

When \(d\ge4\), \(H_d\) is independent of \(T\). Indeed its
derivatives in \(T\) are multiples of \(x^{d-1}\) by (1)
of the hypotheses and also harmonic, hence zero.
The [dense linear factor test](A_STRICT_ALTERNATE_CHORDS.md),
including its one-omission paragraph, gives \(x\nmid H_d\).
Recall that \(x\) on the full space is proportional to
\(\lambda\cdot X\), with at most one zero letter.

We also have \(d\le m+2\). In fact the essential dimension
of the top form is at least \(d-1\). To see this apply
§4 of the [cycle dimension argument](A_STRICT_SECOND_CYCLES.md).
When two contributing \(d\)-cycles share \(d-1\) slots,
their positions agree up to cyclic shift. For \(d\ge5\)
this follows from the fixed chord distances and the
connectivity of the complement of a path on \(d-1\)
vertices. When \(d=4\) the common triple has fixed
placement, by the unique gap rule on triples, since its
doubled slot fixes which position follows the missing one
and the common opposite pair fixes the two endpoints.
More explicitly the unpaired slot in the triple must be
the middle slot. The order of the two endpoints is fixed
by the no-reversal argument of §3 of the chord proof,
which applies to the contributing cycles even if a
particular triple coefficient cancels.

Thus on deleting one vertex of a contributing cycle all
replacements for that slot occupy that position. The
squarefree deletion equations on the original cycle
give \(d\) covectors on the annihilator of the top form,
whose restrictions to this support have rank at least
\(d-1\), exactly as in that proof.

## 2. At the target order

Suppose \(s=1\). The map \(P_W=\pi_W P\) on \(E\)
has generically invertible \(Z\)-Jacobian. Indeed if
singular identically, then for general fixed \(x\) its
image has dimension at most \(m-1\). The moving family
at that fixed \(x\) already has that rank, and the other
target components are constant there. Thus by density the
polynomial map on the entire \(Z\) space at that \(x\)
lands in the reciprocal hypersurface, through a general
point over the absolute constants. This contradicts the
projective differential. These statements can equally
be made on function fields, adjoining \(x\) to the
coefficient field and working at the generic point.
The original family is dominant over the absolute constants
since its start is the general marked point. Its closure
in \(E\) must therefore be a hypersurface \(S=0\),
as a dense family in \(E\) would give the same contradiction.

First assume \(P_T\) nonconstant. Then the rank of the
full target is \(m\). Use the
[logarithmic vector form](A_STRICT_ROUTE_LOG.md) on this
hypersurface, projecting its values to \(W\).
The scalar projection lemma there gives a nonzero
polynomial vector \(A\) representing this form with
\(\deg A\le\deg S-(m+1)\) and proportional to \(n\)
on \(S\). By (1),
\[
                         (D_Z P_W)^t A=0\bmod S .
\]
The degree of the product is strictly less than \(\deg S\)
since \(d\le m+2\). Thus it vanishes identically, impossible.

When \(P_T\) is constant, the target rank is \(m-1\).
Indeed it is at least this and is bounded by (1), with
\(n\ne0\). Write \(J=D_E P_W\). As in the equality
case of the logarithmic proof, wedge the relative
\((m-1)\)-form times \(n\) with each coordinate
differential of \(E\). This gives a nonzero polynomial
\(m\)-by-\((m+1)\) matrix \(U\) of degree at most
\(\deg S-m\), proportional on \(S\) to \(n R^t\),
where \(R\) spans the tangent line to the target fibers
in \(S\). Thus
\[
                     J^t U=S C,\qquad U J^t=S C'
\]
for constant matrices, using (1), \(JR=0\) and the degree
bound. In particular \(C\ne0\) by generic row rank of
\(J\), forcing \(d=m+2\ge4\). Associativity gives
\(C J^t=J^t C'\). On \(S\) the kernel of \(J^t\) is
the line of \(n\) by the target rank, so \(C'n\)
is on that line. Density of normal directions implies
\(C'=c I_m\). Thus the images of \(J^t\) are in the
fixed eigenspace \(\ker(C-c I)\), proper since
\(C\ne0\) and \(\operatorname{rank} C\le m\).
There is a fixed nonzero \(b\in E\) with \(J b=0\).
Hence \(\partial_b H_d\) depends only on \(x\).
Harmonicity forces it to vanish since \(d-1\ge3\).
This contradicts the essential dimension \(d-1=m+1\).

## 3. Before the target order

Suppose \(s<1\), so \(P=0\) on the reduced family.
Since \(x\) varies, \(P_T=0\) identically, and \(H\)
is independent of \(T\). The reduced family fills an
irreducible hypersurface \(S=0\) in \(E\), and
\(\nabla_Z H\ne0\) as a polynomial vector, divisible
by \(S\). Use an algebraic closure of the angular
coefficient field throughout.

If \(S^2\mid \nabla_Z H\), then \(d\le3\). Otherwise
some nonzero \(Z\)-derivative of \(H_d\), a real harmonic
form, has a repeated factor. This contradicts
[harmonic squarefreeness](A_STRICT_ALTERNATE.md), since
one can include the conjugate factor as well. Thus \(S\)
is affine linear, and \(P=b S^2\) for a constant nonzero
vector \(b\in W\). The \(Z\)-part of the normal to \(S\)
is nonzero by variation of \(x\).

Take a component of \(P_\epsilon\) with corresponding
nonzero entry of \(b\), and differentiate it along an
axis transverse to \(S\) in \(E\). Divide the result by
\(\epsilon^s\) and solve for its zero in that coordinate.
The reduced equation is a constant times \(S\), so the
solution has polynomial coefficients in the other \(m\)
coordinates by successive substitution. By hypothesis 3
the actual coordinate differs by \(O(\epsilon^{1-s})\).
Replacing it changes \(P_\epsilon\) by \(o(\epsilon)\),
since its derivative on the actual family is
\(O(\epsilon)\) and all higher derivatives are
\(O(\epsilon^s)\). The remaining coordinates are free
in reduction, so all lower output coefficients vanish
identically on this lift and its coefficient at order
one gives a forbidden polynomial motion.

We may therefore write \(\nabla_Z H=S B\) with \(B\)
not identically zero on \(S\). Symmetry forces \(B\)
there to be proportional to \(\nabla_Z S\). Equation
(1) at order \(s\) gives \(n\cdot\nabla_Z S=0\)
there. Fix generic \(x\), allowing algebraic coefficients
over the field of rational functions in \(x\). On the
resulting geometric component \(F(Z)=0\), \(\nabla_Z S\)
is a nonzero multiple of \(\nabla_Z F\) at its generic
point, by separability. This \(F\) cannot be linear,
as otherwise the projective variation of the normal
\(n\) along the fixed \(x\) slice would be deficient.
Equivalently, the submersive parameter \(x\) and the
projective normal together have rank \(m\) already at
the general starting point, whereas a hyperplane
defined over the algebraic closure of the field in
\(x\) would reduce that rank by one.

Hence \(\deg_Z F=k\ge2\). Since the gradient in \(Z\)
vanishes on this component, \(H\) is constant there,
say \(c(x)\), by characteristic zero. Thus
\[
                  F(Z)^2\mid H(x,Z)-c(x) .
\]
In particular \(d\ge4\), so §1 gives \(\deg_Z H=d\).

## 4. Passing to the leading stationary value

For precision we justify the required passage to infinity
with \(x\) as the varying coordinate. Choose a place at
\(x=\infty\) of a finite extension containing the coefficients
of \(F,c(x)\). Use the polynomial
\[
                 A_x(Z)=x^{-d}H(x,x Z)
\]
over its valuation ring. Its reduction is \(H_d(1,Z)\),
of degree \(d\) in \(Z\). Normalize \(F(xZ)\) by a
constant in that extension to have minimum coefficient
order zero.
 Its reduction still has degree \(k\), since
this primitive polynomial divides some \(Z\)-derivative
of \(A_x\) whose reduction has degree \(d-1\).
Indeed Gauss valuation is multiplicative, and no degree
loss is possible in either factor of that derivative.
Then \(x^{-d}c(x)\) is integral. A pole would make
\(A_x-x^{-d}c(x)\) reduce after normalization to a
nonzero constant divisible by a positive-degree polynomial.

Reducing and homogenizing thus gives
\[
             F_0(x,Z)^2\mid H_d(x,Z)-c_0 x^d,\qquad
                              \deg F_0=k\ge2 .
\]
Here the coordinate \(x\) in the homogeneous expression
is again a spatial variable. The constant \(c_0\) is
nonzero by harmonic squarefreeness. Since \(H_d\)
is independent of \(T\), this is also a divisibility
on the full sum-zero space and hence on all letters
after adjoining common translation. It contradicts
the repeated-factor lemma, proving the theorem.
