# A necessary tangency for a vertical first contact

We use the [two-rate chart](A_STRICT_TRANSVERSE_SCALE.md), including
all its real-lift and actual-conormal hypotheses. This note is a
project deduction. It concerns the oddness argument for the effective
strict type A maps of the [session](A_STRICT_SESSION.md).
It assumes the indicated orders on the normal component. The order
assumptions matter at moving root walls.

## Hypotheses

Write \(d=r-2\), \(w\ne0\) for the primary source order vector and
\(v\in\ker\lambda\) for the limiting marked normal. Use \(Y\) as
the \(d\) independent real parameters after the radial normalization.
The two small parameters are \(\epsilon,\delta\), in this order.
Put \(\tau^{(a,b)}=\epsilon^a\delta^b\). Let \(s\) be an algebraic
family over these parameters and \(Y\), with leading coefficients
in a real algebraic extension. Work at a general real point. All
derivations of \(Y\), and \(\dot{\ }=\epsilon\partial_\epsilon\),
preserve the Puiseux valuation filtration. Indeed take a common
ramified series field and differentiate the coefficients. The log
velocity \(\dot{\log s}\) reduces to \(-w\).

We use the following rescaled output functions of the source,
including the same choice of signs on the real chamber as in the
two-rate chart. Write \(G(X)\) there for the gradient at log
displacement \(X\), multiplied by
\(\epsilon^A\delta^{a_i+a_j}\) and a fixed scalar. Write \(R\) for
a linear functional with \(R(\lambda)=1\), and \(J\) for the
\(d\) chosen linear coordinates on the output modulo the radial
and remaining scalar directions. Thus \(J(\lambda)=0\).
Set
\[
  {\cal P}(X)=\frac{J(G(X))}{\epsilon R(G(X))^{(A-1)/A}},\qquad
  {\cal Q}(X)=\frac{v\cdot G(X)}
             {\epsilon\delta R(G(X))^{(A-1)/A}} .
 \tag{1}
\]
The \(\epsilon\) factors then cancel in these functions of the
actual torus point. This is the reason for the exponent. All
fractional powers around radial residue one are the unit branches.
Assume that at the chosen transverse radius \(\tau^b\), of
positive primary order, these functions evaluated at \(\tau^b X\)
have integral expansions with polynomial residues \(P(X),Q(X)\),
where \(P\) is nonconstant. We use the additional properties

* \(G(\tau^b X)\) reduces to \(\lambda\), \(P(0)=Y\),
  \(Q(0)=h(Y)\), \(P\) is independent of \(v\), and
  \(\Delta Q\) is constant. Here
  \(h(Y)=c\prod |Y_i|^{-b_i}\) with \(b_i>0,\ c\ne0\).
* The marked branch equation in the coordinates (1) has leading
  equation \({\cal Q}=h({\cal P})\) also with first derivatives,
  allowing the radial argument near one. The actual conormal kills
  the whole spatial derivative of the competing map at the center.
  Thus on the rescaled source the centered point satisfies the
  sheet equation and its spatial derivatives before reduction.

Only the first assertion about the Laplacian will need the Euclidean
metric. The leading-contact statements are consequences of the
actual equations under the scale assumptions. In particular a
repeated factor alone is insufficient.

## The tangent space of the slower motions

Choose angular derivations
\[
  D_i=\partial_{Y_i}-c_i\dot{\ },\qquad
  c_i=\frac{(w,\partial_{Y_i}\log s)}{(w,\dot{\log s})}.
\]
The denominator is a unit, and all \(c_i\) are integral. Form the
matrix \(U\) with columns \(D_i\log s\). Its columns lie in
\(w^\perp\). They have integral entries since the monomial orders
of the letters are constant in the angular parameters.
By (1) and the chain rule,
\[
 \operatorname{res}\big(D_X{\cal P}(0)\,U\big)=I_d .
\]
Indeed the explicit powers of \(\epsilon\) cancel, and the angular
derivatives of the residue \(Y\) give this identity. Take invertible
integral column operations giving columns
\(\tau^{\beta_i}u_i\) with independent residues of the \(u_i\).
This just uses valuation-ring elimination on finitely many entries
and allows extracting the monomials by ramification. Make the same
linear combinations of the \(D_i\), denoting the new derivations
by \(E_i\). The residue columns of \(E_i{\cal P}(0)\) are still
independent. Thus all \(\beta_i\le b\).

Let \(T\subset w^\perp\) be the span of the residues of the \(u_i\)
with \(\beta_i<b\), and let \(k\) count those with \(\beta_i=b\).
The following are consequences of the entire varying family, not
of a single arc.

1. Both \(P,Q\) are independent of \(T+\mathbb Rw\).
2. In the quotient by this space, of dimension \(k+1\), there is a
   formal family of dimension \(k\) through zero on which
   \(Q-h(P)=0\) and \(dQ-dh(P)\,dP=0\). Its image under \(P\)
   has differential of rank \(k\).

To see the first claim for \(T\), note that applying \(E_i\) to
the series in (1) at \(\tau^b X\) preserves integrality. Besides
the term
\(\tau^{\beta_i-b}\partial_{u_i}\) on the rescaled series,
only a bounded Euler derivative in \(X\) occurs, since the explicit
powers of \(\epsilon\) have canceled and \(E_i\delta=0\).
So every residue direction for \(\beta_i<b\) kills both series
after reduction. The identical argument with \(\dot{\ }\), whose
log velocity has order zero, adds \(w\).

For the second claim use the \(k\) derivations with \(\beta_i=b\).
Apply their successive formal flows with independent variables
\(t_i\), by the characteristic-zero Taylor series of the
derivations; no commutativity is needed. They preserve valuation
orders, so the displaced log position relative to the starting
position belongs to \(\tau^b(t_1,\ldots,t_k)\) coefficientwise.
On torus letters one may equivalently take the log of the ratio
to the initial letter, since this ratio is one at \(t=0\). Its
displacement divided by \(\tau^b\) has initial derivative columns
\(\bar u_i\) in the residue field. Apply the same flows to the
actual branch equations and conormal equations. The radial
parameter changes by a unit, and that unit reduces to one. Indeed
\(E_i\log s\) is of positive primary order, so taking the residue
of \(E_i R(G(0))\) gives \(A\operatorname{res}(E_i\epsilon/\epsilon)\),
because \(R(G(\tau^b X))\) reduces to the constant one. The left
side has zero residue. The same fact holds after Taylor expansion,
by preservation of the filtration. Thus reduction gives exactly
the displayed equations in the original scaled coordinates. Finally
the differential of \(P\) on these columns has rank \(k\) by the
independent angular derivatives above. This proves both claims.

## The obstruction

**Theorem.** Under the preceding hypotheses,
\[
                           v\in T+\mathbb Rw .
 \tag{2}
\]
If \(v\) were outside this space, write the quotient by it (meaning
\(T+\mathbb Rw\)) as the orthogonal complement, and take orthonormal
coordinates \((Z,u)\) there with \(u\) in the direction of the
nonzero projection of \(v\). The Laplacian condition on \(Q\)
survives this operation, and \(P\) is independent of \(u\).
Nonconstancy gives \(k>0\). Since the \(k\)-parameter formal family
has rank \(k\) under \(P\), it projects isomorphically in the
formal category to the \(k\) coordinates \(Z\) near zero. On it,
\[
                  Q(Z,u)=h(P(Z)),\qquad Q_u(Z,u)=0 .
\]
If \(Q\) varies in \(u\), the resultant gives the forbidden
critical-value identity on an open set by the
[reciprocal cone lemma](A_STRICT_HARMONIC_CONE.md). If \(Q\) does
not vary in \(u\), it gives the equally impossible polynomial
identity. This proves (2).

In particular if all the adjusted angular velocities have order
at least \(b\), and \(w\) is not parallel to \(v\), the vertical
case is impossible. More generally the issue is whether a
combination of slower angular motions can point along the projection
of \(v\). The [example with the hyperbola](A_STRICT_HARMONIC_CONE.md)
explains why the projected rank is essential. Equation (2) is a
necessary condition, not an exclusion of the tangent case.

## A second reduction after tangency

Here we additionally assume that \(P\) is harmonic componentwise,
that \(\Delta Q=0\), and that the unnormalized projected components
satisfy the two variation bounds in
[the transverse-scale note](A_STRICT_TRANSVERSE_SCALE.md).
These hypotheses hold in its clean range. Work with raw variations
\(J(G)/\epsilon\), \((v\cdot G)/(\epsilon\delta)\) when using
symmetry. They have the same reductions as (1). We can take \(J\)
to be orthonormal projection onto \(K\cap v^\perp\),
\(K=\lambda^\perp\), using the corresponding invertible linear change
in \(h\) and in the angular parameters. Thus \(h\) is a constant
times a product of negative rational powers of independent linear
forms, positive arguments in the chosen chamber. Absorb a sign by
reversing \(v\) to arrange \(h>0\). Rescale \(v\) to a unit vector.

Write \(C=T+\mathbb Rw\), \(E=C^\perp\). We now have \(v\in C\)
by (2). In particular, \(P,Q\) are harmonic polynomials on \(E\),
of dimension \(k+1\). The only constant vector in \(E\)
annihilating \(P\) identically is zero. Otherwise choose it as the
last coordinate in the proof of (2), which again gives a
contradiction. In particular the \(k=0\) case would give \(P\)
nonconstant on a line, so it needs attention below.

We can build a logarithmic motion \(V=v+\eta\), with
\(\eta\in E,\ \nu\eta>0\), as follows. Combine the normalized
columns \(u_i\) of orders \(\beta_i<b\) and the radial column
\(-\dot{\log s}\). The projection of this list to \(C\) has
invertible residue. Solve for its integral coefficients giving
projection exactly \(v\). The corresponding linear combination
of \(\tau^{-\beta_i}E_i\) and the radial derivation has coefficients
of orders at least \(-\beta_*\), for some \(0\le\beta_*<b\);
one may simply take the maximum of zero and all the slow
\(\beta_i\).

Put \(f=(0,1)\), the order of \(\delta\), and assume the
**strict inequality**
\[
                             b-\beta_*>f .
 \tag{3}
\]
For the scaled raw variation \(\widetilde P=J(G(\tau^b X))/\epsilon\)
the motion gives \(\partial_V\widetilde P=O(\tau^{b-\beta_*})\).
Indeed its parameter derivatives, its Euler derivatives in \(X\),
and all explicit scalar log derivatives have orders at least
\(-\beta_*\) after the indicated combination, before the multiplier
\(\tau^b\) from spatial scaling. Likewise
\(\widetilde Q=(v\cdot G(\tau^b X))/(\epsilon\delta)\)
has integral coefficients. Gradient symmetry then gives
\[
     \partial_\eta\widetilde P
                 +\delta J\nabla\widetilde Q=O(\tau^{b-\beta_*}).
 \tag{4}
\]
If \(\nu\eta<f\), the initial coefficient of \(\eta\) kills
\(P\), which we excluded. Thus \(\nu\eta\ge f\).
For \(a=\operatorname{res}(\eta/\delta)\in E\) we obtain
\[
                  \partial_aP + J\nabla Q=0.
 \tag{5}
\]

Suppose first that \(\lambda\notin E\).
Every vector of \(E\) has a lift in \(K\cap v^\perp\) by
projection. Fix such a linear lift \(S\), and take \(l=S(a)\).
Gradient symmetry on \(K\cap v^\perp\) gives
\(\partial_a P=J\nabla(l\cdot P)\). More explicitly one
differentiates the raw expression in the direction \(l\) and
uses symmetry before reducing, then replaces \(l\) by its
projection \(a\) for that directional derivative. Hence
\[
                     Q+l\cdot P=\text{constant}.
 \tag{6}
\]
Here (5) kills all directions of \(K\cap v^\perp\), and
\(P,Q\) have no other dependence because this plane projects
onto \(E\). The same symmetry shows that all variations of \(P\)
are orthogonal to \(C\cap K\cap v^\perp\). Indeed differentiating
the component along such a vector in any direction in
\(K\cap v^\perp\) gives zero by symmetry. Pairing with \(S\)
therefore identifies its variation space with a subspace of
\(E^*\), and \(S^tP\) is a gradient on \(E\).
The number of independent variables of this gradient is \(k+1\).

If \(\lambda\in E\), take \(J_0=K\cap E\), of dimension \(k\).
In this case the projection of \(K\cap v^\perp\) is \(J_0\).
In particular (5) need not imply (6). We keep this case
separate.

## A binary obstruction under (3)

Assume the hypotheses just used, including (3), and
\(\lambda\notin E\). Then **\(k=1\) is impossible**.

The case \(k=0\) would give a one-variable nonconstant harmonic \(P\),
hence affine linear. Equation (6) would make \(Q\) affine as well.
This is compatible with double contact at a single point. To
exclude it one needs the extra trace condition that the
one-dimensional gradient \(S^t P\) have zero divergence. We do
**not** infer this condition from harmonicity of the components.


For \(k=1\) the gradient \(S^t P\) on \(E\cong\mathbb R^2\)
has no constant kernel direction. If affine, its linear part is
invertible by this condition. Otherwise its top form is the
gradient of a nonzero homogeneous harmonic polynomial of degree
at least three, since a potential with harmonic gradient has
constant Laplacian. The two components of this top form are
independent and have no common projective zero even over
\(\mathbb C\). In complex linear coordinates \(x+iy,x-iy\)
they span the pure powers of the two coordinates. In either case,
for any independent linear combinations of the two components
the top forms still have no common projective zero. Every affine
function of \(P\) is an affine function of those two components,
by the variation-space assertion after (6).

The rank-one formal family now gives an algebraic curve on which
\[
              Q^{m_0}\prod_j L_j(P)^{m_j}
                       = c_0,\qquad
              d\left(Q^{m_0}\prod_j L_j(P)^{m_j}\right)=0 ,
 \tag{7}
\]
where the \(L_j\) are the chamber forms, all \(m_j\) including
\(m_0\) are positive integers, and \(c_0\ne0\). This follows by
clearing the powers in the contact identities. The derivative here
vanishes in the **whole plane**. The Zariski closure is a curve
since the rank-one family is not constant and the product
polynomial is nonconstant. Indeed all factors are polynomials,
nonzero at the basepoint, and at least one varies.

Take any place at infinity of its projective normalization,
and let \(R\) be the maximum pole order of the two plane
coordinates there. Write \(m=\deg P\). Some factor has pole
order \(mR\) since the coordinate forms of \(P\) span the
two-dimensional variation space and their top forms have no
common projective zero. The constant product requires at least
one vanishing factor \(D\). All other nonconstant factors with
linear parts independent of that of \(D\) have pole order \(mR\).
Those with proportional linear parts are either constant multiples
of \(D\) or have nonzero finite limits. Finally \(dD\) as a vector
of ambient partials has pole order exactly \((m-1)R\).
For \(m=1\) this is a nonzero constant vector. For \(m>1\)
the leading binary harmonic form has a simple projective zero in
the limiting direction, by the pure-power description and
reality. Thus in the logarithmic differential of the product,
the terms proportional to \(dD/D\) strictly dominate every
other term, and their positive integer coefficients add.
This contradicts (7).

## Scope of the test

The gap (3) is an inequality in the **ordered pair** of valuations.
It holds whenever every slow angular motion has strictly lower
primary order than \(b\). A slow motion with the same primary
order and a small secondary gap can defeat (3). At equality the
derivative of the entire varying family can contribute to the
right side of (5). Treating this derivative as independent of
the spatial variables has no justification.

The other obstruction is genuinely higher-dimensional. Two
independent derivatives of a real harmonic polynomial in three
variables can have a common projective divisor, as the derivatives
of \(xyz\) with respect to \(x,y\) show. The binary argument does
not establish the required statement in arbitrary dimension.
