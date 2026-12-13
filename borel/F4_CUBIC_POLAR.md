# A three-variable cubic test using the full character equation

This is a local project deduction, independent of the permutation
classification in the [session guide](F4_CLASSIFICATION_SESSION.md).
See [the height comparison](F4_HEIGHT_REDUCTION.md) for how these
hypotheses arise. The growth direction need **not** pair nontrivially
with the target. The cubic can have a singular projective curve.

## Statement

Use the logarithmic gradient \(F=D\chi\) of a Weyl character.
Consider a competing critical arc over the general vertex branch.
In a facet frame let \(e\) be the primitive radial vector with omitted
simple gap one and use a fixed angular lift \(t_*\). Write
\[
 t=u^{-e}t_*\exp Z,\quad Z\to0,\quad Z\in E=e^\perp,
 \quad \dim E=3,\qquad
 \chi(t)=u^{-a}\phi(u,Z)
\]
with \(\phi\) regular, integral in \(u\). Use the positive definite
real root metric and its complexification. Symbols for vectors and
linear forms are identified by that metric when convenient. The
exponents in \(u\) are integral because all deficits are in the
root lattice. The facet has height \(a>0\). Suppose the following hold.

* The order \(p=\operatorname{ord}_\epsilon u\) exceeds one,
  \(ap>A>1\). With \(m\) a nonzero real target covector, the
  competing arc has
  \[
      F=\epsilon^{-A}(m+O(\epsilon)),\qquad
      DF\,v=0,\qquad
      v\to v_0\text{ general in }\ker m,\qquad
      \operatorname{ord}_\epsilon(v\cdot F)=1-A .
  \]
  A scalar on \(v_0\) can be freely included.
* The limiting angular point is fixed as the normal varies (a
  finite list suffices). The Taylor expansion of \(\phi(0,Z)\)
  starts with a cubic \(g\). Put \(T=D^3g\), in the ordinary additive
  coordinates \(Z\).
* For general \(w\) in the angular projection \(W\) of \(\ker m\),
  the matrix \(T_w=T(w,-,-)\) is invertible. The real-defined
  space \(W\) is either \(E\) or a plane.

**Conclusion.** Such a competing arc does not exist. For example
\(g\) can be a product of three independent linear forms provided
none vanishes identically on \(W\).

## 1. Center and polar

Let the reflections in angular roots with \(t_*^\alpha=1\)
generate the pinned subgroup. It preserves \(\phi\) in the angular
coordinates for all \(u\). The map \(x\mapsto T_x\) is injective
by invertibility of \(T_w\) somewhere. Choose a linear complement
to its image in symmetric matrices, invariant under the pinned
subgroup by averaging a projection. Center the series by writing
\(Z=Z_*(u)+X\) so that its Hessian in the new origin is in this
complement. The analytic implicit function theorem gives a unique
such \(Z_*(u)=O(u)\), fixed by that subgroup. Write the translated
series as
\[
 \widetilde\phi=C(u)+l(u)X+\tfrac12 B(u)[X,X]+g(X)
                        +O(u X^3,X^4).
\]
Here \(B\) denotes the matrix in the chosen complement, and
\(c,L,b\) denote the orders of \(C,l,B\), possibly infinite and
all positive.

Write \(v=w+s e\), with \(w\in E\). Use \(v\) temporarily as an
unconstrained variable near the general limit. For
\(R=u^a F(e)\) and \(G=u^a F|_E\) the exact formulas are
\[
 G=\partial_X\widetilde\phi,\qquad
 R=(a-u\partial_u)\widetilde\phi+G\cdot\dot Z_* ,
 \qquad \dot Z_*=u\,dZ_*/du .
\]
Consider the angular polar equations
\[
                     \partial_X(w\cdot G+sR)=0 .
\]
At \(u=0,X=0\) the derivative in \(X\) is \(T_w\). Thus there
is a unique solution \(X(u,v)=O(u^{\min(b,L)})\) for general
such \(w\), integral in \(u\) with coefficients rational in \(v\)
and regular around its general limiting value. This follows
successively using \(T_w^{-1}\). The order bound follows from
the constant term \(B w+s((a-u\partial_u)l+B\dot Z_*)\).
Any actual competing solution is this series evaluated on the
moving normal.

Put \(j=\min(c,L,2b)\), and \(\delta=1/p<1,\ d=a-A\delta\).
At the stationary point just constructed both \(G,R\) have order
at least \(j\), uniformly near the general limiting normal.
This follows by inserting the bound on \(X\). Hence \(j\le d<a\)
in any competition. In particular \(j\) is finite. If \(j<2b\)
their coefficient at \(j\) is
\[
                        (l_j,(a-j)C_j)\ne0 .
\]
We show that for \(j=2b\) the coefficient also cannot vanish
identically on the general limiting hyperplane.

## 2. The possible cancellation

Suppose \(j=2b\) and denote the leading matrix by \(B_b\ne0\).
Put
\[
 z=-T_w^{-1} B_b w,\qquad
 Q(x)=l_j x+\tfrac12 B_b[x,x]+g(x),\qquad H(x)=B_b+T_x .
\]
The first formula is the coefficient of \(u^b\) in the implicit
angular solution. Only \(B_bw\) and \(T_w z\) enter that order.
Consequently at order \(j\) we get
\[
               (G_j,R_j)=(\nabla Q(z),(a-j)C_j),\qquad
                         H(z)w=0.                               \tag{1}
\]
The vector \(z\) is rational in \(w\) and homogeneous of degree
zero. Assume \(\nabla Q(z)=0\) for general \(w\in W\).

The character equation supplies a trace constraint
\[
                         \operatorname{tr}(D H(z))=0              \tag{2}
\]
for a fixed real positive definite matrix \(D\). Here is the
calculation including singular denominator walls. The Weyl
numerator and denominator are Laplace eigenfunctions by their
alternant expansions, so their quotient satisfies
\[
 \Delta\chi+\sum_{\alpha>0}\frac{t^\alpha+1}{t^\alpha-1}
             D_\alpha\chi
   =(\|\lambda+\rho\|^2-\|\rho\|^2)\chi
\]
in the real root metric. Multiply by \(u^a\) and evaluate at
\(Z_*(u)+u^b z\), keeping \(z\) fixed in this evaluation.
At order \(b\) only the angular Hessian and possibly pinned
drifts survive. Indeed \(\widetilde\phi,G,R=O(u^{2b})\)
there, \(G=o(u^{2b})\) by our assumption, and the radial second
derivative is \(o(u^b)\). To see the last assertion, apply the
radial operator \(a-u\partial_u+\dot Z_*\partial_X\) twice.
The two derivatives at fixed \(X\) preserve the order estimates
of the individual Taylor terms. The terms differentiating
twice in \(X\) contain two factors of \(\dot Z_*=O(u)\).

A pinned root with \(\alpha(z)\ne0\) gives a drift of order
strictly higher than \(b\), since its denominator has order
\(b\) and its derivative numerator is \(o(u^{2b})\).
If \(\alpha(z)=0\) the entire evaluation lies on the wall
since \(Z_*\) is fixed by the pinned reflection. The removable
drift at order \(b\) is then \(2 H(z)[\alpha,\alpha]/\|\alpha\|^2\)
by differentiation normal to that wall. Thus \(D\) is the
identity plus twice the orthogonal projections onto the latter
root lines, summed over those positive roots. This subset is
fixed for general \(w\) by rationality. This proves (2).

Now \(H(z)\) cannot be zero by the complement choice. It cannot
have rank one either. Indeed the image of
\(D^{1/2}H(z)D^{1/2}\) would be an isotropic line, rational
over \(\mathbb C(W)\), orthogonal to \(D^{-1/2}w\) in the
ordinary metric. The perpendicular binary quadratic form over
this field has determinant, up to squares,
\(\|D^{-1/2}w\|^2\), by orthogonal direct sum with the line.
That norm is a real positive definite quadratic on the real
space of dimension at least two. It is nonsquare in the complex
function field (in dimension two it splits into **distinct**
linear factors). A nonsingular binary form with an isotropic
line has negative square determinant, impossible here.

It follows that \(H(z)\) has rank two generically, with kernel
exactly \(\mathbb C w\). Differentiating \(\nabla Q(z)=0\)
gives \(dz(W)\subseteq\mathbb Cw\). If \(z\) is constant,
\(H(z)\) would kill the entire space \(W\), impossible. If
\(\dim W=3\), a nonconstant \(z\) has image a curve by the
differential bound in characteristic zero. Its tangent at
a general smooth image point recovers the line \([w]\).
A curve cannot supply the general projective direction of a
three-space.

In the remaining case \(\dim W=2\), the image curve lies in
a translate of \(W\), since its differential takes values there.
The restriction of \(Q\) to this plane still has degree three:
if \(g|_W\) vanished, \(T_w\) would vanish on \(W\times W\),
impossible for an invertible form in dimension three. The
gradient of the restricted polynomial vanishes on that curve,
so the polynomial is constant there. After subtracting the
constant, the curve must occur with multiplicity at least two.
A plane polynomial of degree three can have only a line as
such a component. Its fixed tangent contradicts the generality
of \([w]\). This finishes the proof of noncancellation in (1).

## 3. The gap of one

By noncancellation \(d=j\) is an integer. At the stationary
angular solution let
\[
                  L(u,v)=w\cdot G+sR=\sum_{i\ge j}u^i L_i(v).
\]
The exact radial Hessian row of \(DF\,v=0\) gives
\((a-u\partial_u)L(u,v)=0\) on the competing arc. This derivative
is at **fixed** \(v\), since angular chain terms vanish by
stationarity. Subtracting \((a-j)L\) leaves a series of order
at least \(j+1\), also upon substitution of the moving \(v\).
As \(a-j\ne0\), \(L\) itself must then have order at least
\(j+1\). Its actual order is \(a-(A-1)\delta=j+\delta<j+1\).
This contradiction proves the assertion.

The method uses a ternary angular form, the metric reality of the
target, a general projected normal in dimension at least two,
integral radial steps, and a fixed angular limit. It is not a
proof for a family of moving singular centers, or for a cubic
whose contraction is identically singular on the available
normal directions.
