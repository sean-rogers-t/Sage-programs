# A joint angular and radial primary test

Use the strict \(\mathrm{SL}_n\) setup and notation of
[the primary differential test](A_STRICT_ALTERNATE.md),
including the real algebraic family, the target and actual
conormal equations. This is a project deduction. It removes
the hypothesis \(\lambda\cdot w\ne0\) from part of that test.
These are necessary conditions for a competitor, without any
assertion of full oddness. We do not require odd denominators.

## Statement

This note uses the **full** velocity matrix
\[
       U=[\,\epsilon\dot{\log s},\ \partial_z\log s\,] .
\]
Write \(c\) for its largest elementary-divisor order and \(k\)
for its multiplicity. Thus \(c\ge1\), since the first column
is divisible by \(\epsilon\). As before let \(p\) be the largest
order of a root pin or zero. For integral invertible column
operations giving normalized columns
\(\epsilon^{\beta_i}u_i\) with independent residues, the
corresponding derivations \(E_i\) satisfy
\[
      E_i\log s=\epsilon^{\beta_i}u_i,\qquad
      G=D_Xg,\quad g(X)=\epsilon^A\Phi(s\exp X).
\]
Apply the same operations to the target derivative columns
\([-A\lambda,\partial_z Y]\) and reduce. The \(k\) columns with
\(\beta_i=c\) have joint rank \(k\). Write \(j\) for their rank
after projection by \(\pi\) modulo \(\lambda\). Thus
\(j\in\{k-1,k\}\).

**Theorem.** If \(j>0\), the following hold.

* The full first variation scale
  \(\max_{l\ge1}(1-\nu D^lG(0))/l\) equals \(c>p\).
* At this scale \(P(X)=\operatorname{res}
  \epsilon^{-1}(G(\epsilon^c X)-\lambda)\) takes values
  in a translate of an \(m=k+1\) dimensional space \(E\),
  and depends only on the projection to \(E\).
* If \(j=k\), the Jacobian determinant of this map in \(E\)
  has a prime factor through the origin of degree at least
  \(k+2\). If \(j=k-1\), then \(\lambda\in E\), and some
  nonzero \(k\)-rowed minor of the derivative restricted to
  \(E\cap K\) has such a factor of degree at least \(k+1\).
  In either case \(\deg P\ge3\).

When \(j=0\) necessarily \(k=1\), and the fastest motion
changes just the radial coefficient of the first-order target.
The following proof uses positive angular rank essentially.

## The family in the plane of dimension \(m\)

Set \(T=\langle\bar u_i:\beta_i<c\rangle\), \(E=T^\perp\).
The spatial Jacobian is symmetric. Applied to the normalized
columns, it has order at least \(1-\beta_i\), with coefficients
there given by the indicated column operations on
\([-A\lambda,\partial_zY]\). Thus the fast output columns
are perpendicular to \(T\). Follow the \(k\) fast motions
with the same slow corrections as in the primary differential
test, now projecting onto \(T\) itself to keep the displacement
in the fixed plane \(E\). The corrections have positive orders.
All derivations have radial coefficients \(O(\epsilon)\).
The slow span remains fixed, by the same comparison of
normalized columns before and after displacement.

We get a formal family of displacements \(\epsilon^c X\) in \(E\)
of rank \(k\) after division and reduction. The corresponding
reduced first outputs \(Y'\) lie in \(Y+E\), have rank \(k\)
and \(\bar Y'=\pi Y'\) belongs to the marked reciprocal
hypersurface \(M\). Indeed the change in \(\epsilon\) has
ratio \(1+O(\epsilon)\), contributing just a radial term at
first order. At the origin of the formal family the angular
rank is \(j\). If \(\lambda\notin E\) it is always \(k\).

The varying normal \(v'\) generically has nonzero restriction
to \(E\). Otherwise \(dv'\cdot dY'\) would vanish identically,
contrary to the definiteness on the nonconstant angular motions.
The tangent span is therefore \(E\cap(v')^\perp\), and if
\(\lambda\in E\) the generic angular rank is \(k-1\).
In fact \(j=k\) cannot occur at the origin in this case, since
it bounds the generic rank from below. A fixed vector in \(E\)
killed by every \(v'\) is necessarily parallel to \(\lambda\).
Indeed it belongs to the tangent span and is killed by all
\(dv'\). The second fundamental form on the tangent span
has radical precisely its intersection with the radial line,
by the strict angular curvature.

In particular a rational parametrization of these projected
outputs in \(k\) variables is impossible by
[the top form argument](A_STRICT_ALTERNATE.md). To see this
when \(j<k\), restrict to \(j\)-planes in the parameters with
general independent coefficients. The rank remains \(j\);
dominance over \(\mathbb C\) holds with the plane parameters
included in the base. Formula (2) there and its trace proof
work unchanged over this enlarged coefficient field: one wedges
with enough independent base differentials to complete an absolute
top form before factoring out the base volume.

## Excluding an earlier divergence

Let \(a\le1\) be the least order of the nonconstant coefficients
of \(G(\epsilon^c X)\). The leading variation is a gradient
\(\nabla H\) on \(E\) by symmetry and differentiation in the
slow directions, exactly as in the primary test. Assume \(a<1\).
This gradient vanishes along the reduced formal family, hence
the defining prime of its closure divides \(H\) at least twice.
The weighted harmonic argument there applies directly to the
full potential if \(a\le0\), excluding this possibility, and
then moving to a wall gives \(c>p\).

At \(0<a<1\), differentiate the radial Weyl equation in the
primary test, scaling by \(\epsilon^{2c-a}\). It gives
\[
      \Delta\nabla H
       =-\operatorname{res}\epsilon^{2c-a}
                                  (Dd)(\epsilon^c X)\lambda .
\]
No projection is used. If \(p=0\), this vanishes since \(c\ge1\).
If \(p>0\) the coefficient of \((Dd)\lambda\) at order
\(-2p\) is nonzero by pairing with \(\lambda\) over the real
field. Thus \(a\le2(c-p)\), and the right side is constant.
In degrees greater than three the top homogeneous part of
\(H\) would be harmonic, contradicting the repeated factor.
Hence the reduced family fills a hyperplane in \(E\) and
its multiplicity in \(H\) is two or three.

Put \(P_\epsilon=\epsilon^{-1}\operatorname{pr}_E
(G(\epsilon^c X)-\lambda)\) on \(E\). Its leading coefficient
at order \(-d=a-1<0\) is \(\nabla H\).
As in the primary proof, let \(X=(Z,t)\) be orthonormal
coordinates on \(E\) with reduced family \(t=0\). Write the
actual family as \(t=t_\epsilon(Z)=o(1)\). If the \(t\)-direction
is not radial, the entire matrix \(DP_\epsilon\) is bounded
there: on the \(k\) tangent vectors by integrality of the outputs,
and on the actual conormal corrected by slow columns by the
orders \(c-\beta_i>0\). The latter has generically nonzero
limiting \(t\)-component by the previous section. Multiplicity
two is impossible and multiplicity three gives rational
output reductions, as in the primary proof.

It remains that the \(t\)-direction is radial. For multiplicity
two, the leading term of \((P_\epsilon)_t\) has simple zero at
\(t=0\) over the rational function field of \(Z\). Lift its zero
as a formal series with rational coefficients. The actual
\(t_\epsilon\) differs from this lift by \(O(\epsilon^d)\).
Substituting the lift leaves the angular output reductions unchanged,
since the derivatives in \(t\) of the leading angular terms vanish
at \(t=0\). Thus these reductions would again be rational.

### The purely radial cubic

For multiplicity three we have \(H=Ct^3\) with \(C\ne0\).
Write \(P_\epsilon=\epsilon^{-d}\nabla W\), where \(W\) has
integral series with polynomial coefficients and residue \(Ct^3\).
The equation \(W_{tt}=0\) has a solution \(t_0=o(1)\) with
polynomial coefficients, by the constant linearization. Write
\[
   W(Z,t_0+\xi)=L(Z)+M_1(Z)\xi+N(Z,\xi)\xi^3,\qquad
                       \operatorname{res}N=C.
\]
The coefficient series are polynomial order by order.
At \(\xi=t_\epsilon-t_0\), the \(t\)-derivative has order at
least \(d\). In computing the angular outputs to order \(d\)
the derivatives of \(t_0\) therefore make no contribution.
Write \(b=\nu\xi>0\), allowing infinity.

If \(2b\ge d\), then \(\nu M_1\ge d\) and the angular reductions
are polynomial, from \(L\) alone. Otherwise \(\nu M_1=2b\) and
the leading coefficient \(s\) of \(\xi\) satisfies
\[
                    3Cs^2+[\,\epsilon^{2b}\,]M_1=0.          \tag{1}
\]
The first possible contribution to the angular gradient from
the nonconstant \(\xi\)-terms occurs at order \(3b\), and is
\(s\nabla [\epsilon^{2b}]M_1\). If \(3b>d\) we again have
polynomial reductions. If \(3b<d\), this contribution must
cancel the coefficient from \(\nabla L\). Thus \(s\) is rational,
also when \([\epsilon^{2b}]M_1\) is constant by (1). In this
case solve \(W_t=0\) after dividing by \(\epsilon^{2b}\) and
scaling \(\xi\) by \(\epsilon^b\). The chosen residue root is
simple, giving rational coefficients. The actual \(\xi\)
differs from that solution by \(O(\epsilon^{d-b})\) by the
unit divided difference in the scaled variable. This has no
effect on the reduced angular values since the corresponding
mixed derivatives in \(\xi,Z\) have order at least \(2b\).
We again reach the excluded rational case.

For \(3b=d\), the angular coordinates are polynomial in \(Z,s\),
where \(s\) is integral of degree at most two over the polynomial
ring by (1). All outputs are taken modulo \(\lambda\), so no
control of the still free radial value is needed here.
We exclude this case by a unit argument.

## The unit argument

Let \(L\) be the algebraically closed angular coefficient field.
If the moving angular output belongs to an at most quadratic
extension of \(L(Z)\) and is integral over \(L[Z]\), each of
the marked reciprocal letters belongs to that extension and
is an integral unit. Indeed the general marked output determines
its normal line, so the letters
\[
        x_i=\frac{a_i}{A}\frac{v'\cdot\bar Y'}{\alpha_i(v')}
\]
are rational functions of that output. They satisfy
\(\bar Y'=\pi\sum_i x_i\alpha_i\) and a fixed nonzero product
identity \(\prod_i x_i^{m_i}=C'\), with all \(m_i\) positive
integers. Thus the \(x_i\) are determined linearly by the
angular coordinates up to a common multiple of \((a_i)\).
The product identity gives a monic equation for this last scalar
after division by a constant. The same identity gives integrality
of the inverses.

The normalization of projective \(k\)-space in the extension has
at most two prime divisors over infinity. All \(x_i\) have divisors
supported on these primes. Consequently their multiplicative
rank modulo constants is at most one. Indeed divisors of rational
functions determine the functions up to constants, and a nonzero
principal divisor must have both signs by properness. A subgroup
of rank two in \(\mathbb Z^2\) would contain a nonzero effective
vector. If the rank is zero the output is constant over \(L\).
In rank one the output is rationally parametrized by a single
function, by choosing a generator modulo constants. This would
give a moving rational curve in the reciprocal slice, again
excluded by its top form. This completes the exclusion of \(a<1\).

## Degrees at the actual scale

At \(a=1\) the full first variation scale is \(c\) and \(c>p\),
as above. If the polynomial \(P\) on \(E\) has generic rank
at most \(k\), its image closure coincides with the closure of
the output family, since the family already has rank \(k\).
The angular projection then gives the excluded moving rational
parametrization. Thus \(P\) has full generic rank. The reduced
family maps to the cylinder over \(M\) and is in the critical
locus of \(P\) by the surviving conormal. In fact the derivative
of the projected gradient on \(E\) is symmetric and kills
\(\operatorname{pr}_E v'\), generically nonzero.

For \(j=k\), the family therefore fills a prime of the determinant,
of degree at least \(k+2\) by the top form argument. For \(j=k-1\)
the same prime divides every \(k\)-rowed minor restricted to
\(E\cap K\), since \(\operatorname{pr}_E v'\in E\cap K\).
Some such minor is nonzero by full generic rank. This time
cut the source hypersurface by a general affine hyperplane
to remove the radial direction. The angular image has differential
rank \(k-1\) on a general such cut: the rank on the hypersurface
is \(k-1\) and its one-dimensional kernel is transverse to a
general hyperplane. One may use the incidence with the variable
hyperplanes through general smooth points and then take the generic
hyperplane as part of the coefficient field. Some geometric
component still maps dominantly over \(\mathbb C\) with the indicated
relative rank, by the irreducible incidence and the generic rank
calculation. Its degree is at most the original degree. Apply
the top form argument in dimension \(k-1\) to obtain the lower
bound \(k+1\). The upper bounds on the two minors are respectively
\((k+1)(\deg P-1)\) and \(k(\deg P-1)\), proving the result.
