# A second angular obstruction with no hypothesis on the largest pin

These are project deductions. Use the [adjusted radial comparison](A_STRICT_CONTACT_ADJUSTED.md)
for strict type A, \(n\ge5\), \(c=1+\rho>1,\ j=0,\ \lambda(w)=0\).
Use its \(C_i,C,u_i,e\) and \(q\), with the normalized angular
span denoted by \(U=\langle\bar u_i\rangle\). This \(q\)
is a differential order, unrelated to the central character.

**Theorem.** Suppose the leading face zero has multiplicity
four and homogeneous tangent \(F\) with
\[
                  F|_K\ne0,\qquad
              F|_K\text{ not a scalar multiple of a square},
                    \qquad K=\lambda^\perp .
\tag{1}
\]
Assume also the two pin properties of the
[rectangular tangent](A_STRICT_PARITY_FOUR.md), §§3 and 5.
Namely \(\Delta F\ne0\), and for each pin root \(\alpha\)
either \(\partial_\alpha F=0\) or
\(D^2F[\alpha,\alpha]\) does not vanish identically on
\(K\cap\alpha^\perp\). Then for a competing real family the leading coefficient
of its actual Hessian \(J=D^2g(0)\) has **rank one**.
In particular, if \(h=-\nu J\) and \(p\) is the maximum pin order,
\[
                           p\ge h\ge\rho>0.
\tag{2}
\]
For the two-cluster tangent produced by three odd Dynkin labels
we prove (1) below.

## 1. The angular argument

By the adjusted radial equations, without any order comparison
involving \(p\),
\[
       J e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
       J u_i=O(\epsilon^{1-C_i}),\qquad 1-C_i>-\rho .
\]
Thus \(h\ge\rho\) and by symmetry \(U\subset K\).
In the sum-zero space \(V\) of dimension \(r=n-1\),
\(U\) has codimension two. The leading Hessian
\(J_*=\operatorname{res}\epsilon^hJ\) kills \(U\).

Suppose its rank is two. Then \(h=\rho\) since for
\(h>\rho\) the independent direction \(\bar e\) is also killed.
We have
\[
                   v\in U,\qquad C>0 .
\tag{3}
\]
The first follows by taking residues of the actual Hessian
kernel. For the second, if \(C=0\), then \(U\) consists
of angular velocities of the leading units, which kill the
tangent \(F\) by translation. Indeed differentiate the zero
third derivatives in the leading face. This implies
\(F(v)=0\), excluded by [the tangent contact lemma](A_STRICT_PARITY_CUBIC.md),
(3) and (1) here.

Put
\[
   a=\min_{d\ge2}\big\{(d-1)C+\nu D^d g(0)\big\}
                    \le C-h<1.
\]
At displacement scale \(\epsilon^C\) the potential
\[
   V_\epsilon(X)=\epsilon^{-C-a}
      (g(\epsilon^C X)-g(0)-\epsilon^C\lambda(X))
\]
has polynomial coefficients order by order. Its reduction
\(H\) has no constant or linear term, is nonzero and has
degree at most four. Indeed every Taylor coefficient of
the original \(g\) has order at least \(-\sigma\) for
the excess monomial height \(\sigma>0\), attained in
degree four. When the degree is four, its top form is
proportional to \(F\).

Let \(l\ge1\) count the angular orders equal to \(C\),
let \(T\) be the span of the slower residues, \(E=T^\perp\)
in \(V\), and \(W=E\cap K\). Thus
\(\dim E=l+2,\ \dim W=l+1\).

The fixed-radial motions at order \(C\) of
[the singular-component argument](A_STRICT_CONTACT_SINGULAR.md)
apply verbatim with (3). For clarity the required steps follow.

* In the scaled gradient the spatial derivative in direction
  \(u_i\) equals \(\epsilon^{C-C_i}\) times the corresponding
  angular parameter derivative. Hence \(H\) uses only \(E\).
* Flow in the \(l\) fastest angular parameters, adding slower
  derivatives to fix the \(T\)-displacement to zero. The
  correction coefficients have orders at least \(C-C_i>0\)
  by inverting the projected normalized slow frame. The
  displacements divided by \(\epsilon^C\) have reductions
  in \(W\) by \(U\subset K\), with rank \(l\).
  The slow span stays fixed. Indeed applying an original
  slower derivation to the difference of the log positions
  gives order at least \(C\), and the transported derivative
  is an integral combination of moving angular derivatives.
  Comparing independent normalized columns gives the claim.
* Along this reduced family \(\nabla H=0\), since the actual
  scaled gradient of \(V_\epsilon\) is
  \(\epsilon^{1-a}(Y'+o(1))\) with the first output \(Y'\)
  at the moved point. The projected outputs vary with rank
  \(l\) in \(\bar Y+W\) by symmetry between the faster and
  slower columns of \(J\), where \(\bar Y=\operatorname{pr}_K Y\).
  Explicitly the fast first outputs pair to zero with the
  slow residues by the factor \(\epsilon^{C-C_i}\).
  The projections of the \(v'\) to \(W\) cannot annihilate
  a common nonzero direction in \(W\), by the definite
  second fundamental form as in the [primary proof](A_STRICT_ALTERNATE.md).
* The tangent space of reduced displacements is the moving
  \(U'\cap E\), by independent column residues and dimension
  \(l\). Since \(v'\in U'\) and \(T\subset U'\), this space
  contains \(\operatorname{pr}_W v'\). Thus this family
  lies in **no proper affine hyperplane** of \(W\).

If \(H|_W\ne0\), the displacements fill an irreducible
hypersurface in \(W\). Its degree is at least two by the last
point, and its equation divides \(H|_W\) twice by stationarity.
Thus \(H\) is quartic, and its top restriction is a multiple of
a square on \(W\), hence also on \(K=T+W\), impossible by (1).

Consequently \(H=xP(x,Z)\), with \(x\) the unit coordinate
along \(\lambda\) and \(Z\in W\). Its degree is at most three
since (1) excludes a quartic vanishing on \(K\).
The polynomial \(Q(Z)=P(0,Z)\) vanishes on the displacements.
If \(Q=0\) then \(H\) has the form \(x^2 B\) for an affine
linear polynomial \(B\). The Hessian at zero has rank at most
one, so \(a<C-h\) since \(J_*\) has rank two.
But then the Hessian of \(H\) vanishes on the whole moving
family, by the order \(C-h>a\) on the moved Hessian.
This forces \(B|_{x=0}=0\) by the last point above. The
resulting nonzero multiple of \(x^3\) is impossible by the
following radial observation.

The case \(H=b x^3\) has \(-\nu D^3g=2C-a>C+h\).
If \(a\le0\), the weighted radial argument of
[the primary proof](A_STRICT_ALTERNATE.md) excludes the cube:
after the indicated rescaling the constant scalar contributes
\(O(\epsilon^{C-a})\) in the Laplacian, the regular drift
disappears and only the wall terms of orders at least \(C\)
survive. Take the top homogeneous piece to get weighted
harmonicity, impossible for a repeated real factor. In this
argument the prescribed linear part is included when \(a=0\)
and disappears in the top degree. Thus \(a>0\) and \(p<C\)
by evaluating on any wall of order at least \(C\), where its
gradient would be regular with nonzero root pairing.

Differentiating the radial equation once gives
\[
 \Delta G=\kappa G-(Dd)G-Jd ,
\]
where \(d\) is the Weyl drift, of order at least \(-p\)
at the base point, and \(Dd\) of order at least \(-2p\).
Since the trace contraction of \(x^3\) is nonzero,
\(2C-a\le\max(2p,h+p)\). As \(2C-a>C+h\) this requires
\(2C-a\le2p\) and \(p>h\).
Consequently at scale \(p\), after subtracting the scalar
and dividing by \(\epsilon^p\), the first three degrees
reduce to \(L\) plus at most a multiple of \(L^3\),
where \(L=\lambda(X)\). This is exactly (11) in the
[affine pin obstruction](A_STRICT_PARITY_FOUR.md).
The argument of §5 there uses just the two stated pin
properties and excludes all \(\sigma\) in this setting as
well. This finishes \(Q=0\).

The remaining case requires a genuinely quadratic \(Q\) with
irreducible zero set, since a proper affine hyperplane cannot
contain the displacements. We give details as the level could
be a **singular quadric**, and no deformation through nearby
levels is assumed.

## 2. The critical value on a quadric, including the cone

Here \(H=xQ(Z)+x^2 B(x,Z)\) with \(B\) affine. The
reduced moving family is dense on \(S=\{Q=0\}\) in \(W\).
At its general point the gradient of \(Q\) is nonzero.
The scaled gradient error on the actual family has order
at least \(\eta=1-a>0\) and coefficient \(\operatorname{pr}_E Y'\)
in \(E\). Work locally on the smooth locus of \(S\),
using a regular vector \(b_0(Z)\) with
\(dQ(Z)b_0(Z)=1\). Use coordinates
\[
                    x,\quad Z+\xi b_0(Z),\qquad Z\in S .
\]
The Hessian of \(H\) in \(x,\xi\) at \(x=\xi=0\) has
diagonal entries \(2B(0,Z),0\) and off-diagonal entries
one. Its determinant is \(-1\), and the mixed derivatives
with a tangent to \(S\) vanish. In particular the Hessian
of \(H\) is nonzero there and \(a=C-h\). In particular
\(dQ(0)\ne0\) as the Hessian at the origin now has rank
two and its entire \(W\)-block vanishes. Thus the original
formal family starts in the smooth locus.

As in the [smooth-level argument](A_STRICT_CONTACT_QUADRIC.md)
there are unique implicit lifts with the \(x,\xi\) derivatives
of \(V_\epsilon\) equal to zero. Their successive coefficients
are regular on the chosen open set. On the actual family the
normal variables differ by \(O(\epsilon^\eta)\) from those
lifts with the same \(S\)-coordinate. Replacing them changes
the value by \(O(\epsilon^{2\eta})\) by Taylor expansion, and
the tangent derivatives by \(o(\epsilon^\eta)\) by the
vanishing of the mixed derivatives. Hence the coefficients
of the lifted value below order \(\eta\) have zero differential
on \(S\), successively, by dominance of the reduced family.
They are constants, and the order-\(\eta\) coefficient \(B_1\)
has differential given by the pairing with \(Y'\) on
\(T_Z S\).

These value coefficients through order \(\eta\) agree between
all choices of the transversal. Indeed each lift computes
the same actual value to that order. Lower coefficients are
constant and both parametrizations have the same reduction
\(Z\). Density therefore identifies the functions \(B_1\).
Thus \(B_1\) is regular on the entire smooth locus. It extends
to a polynomial on the affine quadric. To see the only issue,
a singular geometrically irreducible quadratic is, after
translation over the algebraic closure, a homogeneous quadratic
of rank at least three. Put it in the form \(u v+Q_1(y)\)
with \(Q_1\ne0\), allowing extra variables. The coordinate
ring \(R\) is the intersection \(R[1/u]\cap R[1/v]\)
inside its fraction field. Indeed \(v\) is a nonzero divisor
modulo \(u\), hence modulo every \(u^j\) by cancellation.
Use this to cancel any denominator power of \(u\) in the
intersection. Both charts lie in the smooth locus. The
extension of a real function has a real polynomial lift
by taking the real part.

For a polynomial lift, still denoted by \(B_1\), we have
\[
  \bar Y'=\operatorname{pr}_T\bar Y+\nabla B_1(Z)+t\nabla Q(Z),
                 \qquad v'_W\cdot\nabla Q(Z)=0 .
\tag{4}
\]
The first identity is the tangent differential just computed.
The second follows from (3) and the tangent-space assertion
in §1. If \(S\) is smooth these are precisely the polynomial
pencil and conormal data used in the last part of the
[quadric proof](A_STRICT_CONTACT_QUADRIC.md), equations (4)–(5).
The proof there uses just the ranks in §1, these data and
the marked reciprocal sheet. It excludes the smooth case.

On a singular quadric let \(Z_0\) be a real singular point,
which exists by the consistent real linear gradient system
and the constant value of \(Q\) along it. Take the line
\(Z_0+s(Z-Z_0)\) through a general real \(Z\in S\).
The gradient of \(Q\) along it is \(s\nabla Q(Z)\).
Near \(s=1\) absorb this factor into \(t\). The direction in
(4) is then constant, nonzero and killed by the moving
normal. The [bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md),
§3, forces constant projected output on this line. Indeed
the product and the two stationary sums determine the
missing shifts uniquely in the real sign chamber, with
invertible derivative. One can first restrict the formal
parameters to the line using full rank on \(S\). Only a
neighborhood of \(s=1\) is needed before applying that
argument to the polynomial part and the fixed direction.
This contradicts rank \(l\).

We have excluded rank two. A real rank-one symmetric matrix
has nonzero trace, so the radial trace at the center gives
\(h\le p\) since the scalar and gradient are bounded.
This proves (2).

## 3. The rectangular restriction

For the two-by-two rectangle of
[the two-cluster theorem](A_STRICT_PARITY_FOUR.md),
let \(X_i,Y_j\) be one variable from each cluster.
Use independent letter coordinates, since common translation
changes neither \(F\) nor \(L\). On this two-letter plane
\(F\) vanishes identically. Indeed in the complementary
Schur expansion each term has a partition of length at least
two on one alphabet. On this plane the derivative with
respect to another first-cluster variable \(X_k\) has form
\[
                   a X_i^2Y_j+b X_i Y_j^2,\qquad ab\ne0 .
\tag{5}
\]
The two terms come from \(s_{21}(X)s_1(Y)\) and
\(s_{11}(X)s_2(Y)\) with nonzero coefficients. The coefficients
are independent of the chosen indices.

Choose \(i,j\) with nonzero entries of \(\lambda\), and
\(X_i,Y_j\ne0\) on \(L=0\) making (5) nonzero. This is
possible since each cluster has size at least two, all
entries are distinct and at most one is zero. Thus at least
two ratios are available and only one fails. The derivative
in \(X_i\) is zero there, so the full differential cannot
be proportional to \(L\). This gives a smooth zero on
the restriction, proving (1) even over the complex numbers.
The two pin properties are proved in §§1 and 3 of the
two-cluster calculation.
