# A quadric at the tied angular and adjusted radial scale

This is a project deduction in the [adjusted radial chart](A_STRICT_CONTACT_ADJUSTED.md).
Keep its notation and assumptions in strict \(\mathrm{SL}_n\),
\(n\ge5\), in particular \(c>1,\ j=0,\ \lambda(w)=0\).
Let \(\bar e\) be the residue of the orthogonal radial
remainder of (1) there. We treat a case in which the
differentiation in (4) of that note no longer improves the
nonconstant leading coefficients.

**Theorem.** No competing real family exists under
\[
               C=\rho+q,\qquad p<\rho,\qquad
                               \lambda(\bar e)=0.              \tag{1}
\]
Here \(0\le q<1\), so the assertion allows a genuine change
of leading radial parameter when \(q=0\). No parity restriction
or nonvanishing assumption on individual entries of
\(\lambda\) is used.

## A second, transverse motion at the same scale

Let \(l\ge1\) be the multiplicity of \(C\) among the angular
orders. Use all angular derivations \(D_i\) and the adjusted
radial one
\[
      D_*=\epsilon^q\dot{\ }
               -\sum_i\epsilon^{q-C_i}a_i D_i,\qquad
            D_*\log s=\epsilon^C e .
\]
This derivation preserves orders. By differentiating \(G(0)\)
and using the scalar normalization one has
\[
    D G(0)e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
    D G(0)u_i=O(\epsilon^{1-C_i}).
\]
By symmetry every \(\bar u_i\in K=\lambda^\perp\) since
\(1-C_i>-\rho\). Let \(T\) be the span of \(\bar u_i\)
for \(C_i<C\), \(E=T^\perp\), \(W=K\cap E\).
Then \(\dim E=l+2,\ \dim W=l+1\).

Use the joint fast motions \(D_*\) and the \(l\) fastest
\(D_i\), adding slower angular motions with coefficients
of orders at least \(C-C_i>0\) as in the
[moving-family argument](A_STRICT_ALTERNATE.md) to stay
in the fixed plane \(E\). The projected fast residues span
\(W\) by (1) and independence. The displacement divided by
\(\epsilon^C\) reduces to a family in \(W\) of rank \(l+1\).
Indeed the leading velocity pairings with \(\lambda\)
vanish identically in the angular coefficient field and
thus also at the moved points. This applies when \(q=0\)
as well, with the factor from the change of \(\epsilon\)
a nonvanishing unit. The original slow span \(T\) stays
fixed. One can see this by applying an original slow
derivation to the displaced logarithmic point. The difference
from its old velocity has order at least \(C\). At the moved
point the transported derivation is an integral combination
of the angular derivations and \(D_*\): the transported
logarithmic derivative of \(\epsilon\) has order at least
\(q\) since the new-to-old parameter ratio is
\(1+O(\epsilon^q)\) for \(q>0\), and integral for \(q=0\).
Dividing by \(\epsilon^q\) thus gives an integral coefficient
on \(D_*\), leaving only integral angular coefficients.
The independent normalized slower residues must consequently
span the old ones, and dimensions are equal.

Write \(a\) for the order of nonconstant variation of
\(G(\epsilon^C X)\), so \(a\le q\) by the displayed
equation for \(e\). Its leading variation is a gradient
\(\nabla H\) on \(E\), by differentiation along the slower
angular columns. The polynomial \(H\) has no constant or
linear term and is harmonic since \(C-p>q\), by the
same scalar radial calculation as in the adjusted chart.
Along the joint motion the gradient in the original
normalization is
\[
       (\epsilon'/\epsilon)^{-A}
                (\lambda+\epsilon'Y'+O((\epsilon')^2)).
\]
Thus if \(a<q\), \(\nabla H\) vanishes on \(W\), contrary
to harmonic squarefreeness. We have \(a=q\). The gradient
\(\nabla H\) is parallel to \(\lambda\) on the entire
\(W\), so \(\lambda X\mid H\). At the origin
\[
                         D^2H(0)\bar e=-A\lambda .             \tag{2}
\]

In fact \(\deg H\le3\). For \(q>0\), use the alternant
argument at the end of [the adjusted proof](A_STRICT_CONTACT_ADJUSTED.md)
with \(\alpha=q\). It needs only the order of variation
and divisibility of the top form. For \(q=0\) use the
[order-zero variant](A_STRICT_CONTACT_CYCLE_FACTOR.md)
with \(\gamma=\nu g(0)\) arbitrary.
In orthonormal coordinates \(X=x\lambda/\|\lambda\|+Z\)
on \(E\), \(Z\in W\), divisibility and harmonicity give
\[
               H=x Q(Z)+b x^3,\qquad
                      Q(0)=0,\quad \deg Q\le2,\quad
                      dQ(0)\ne0 .                             \tag{3}
\]
In particular the \(x^2\) and \(x^2Z_i\) coefficients vanish,
and the differential is nonzero by (2).

## A smooth level and two eliminations

We may take the level \(Q=0\) to have no critical points
over the algebraic closure. Indeed a polynomial of degree
at most two has at most one critical value, from its
linear gradient equations. If necessary first change base
point by a general joint fast motion, with reduced displacement
\(Z_*\in W\). This is a legitimate generic parameter
extension of the original formal family. Equivalently work
over the fraction field of the fast flow power series and
then take its algebraic closure for the algebraic steps.
The displacements fill \(W\), so \(Q(Z_*)\) is general.
If the parameter ratio has residue \(a_*\ne0\), the new
gradient is obtained by multiplying the old gradient by
the ratio to power \(A\), translating and scaling \(X\)
by the ratio to power \(C\). Subtracting its value at
zero and taking order \(q\) gives a nonzero constant
multiple of
\[
           \nabla H(Z_*+a_*^C X)-\nabla H(Z_*).
\]
The new level is thus \(Q(Z_*+a_*^C Z)=Q(Z_*)\).
In particular the slow span, rank and actual conormal
conditions are preserved. All data of the new polynomial
and its finite corrections are still obtained by evaluating
the original algebraic angular coefficients at the changed
generic parameters. For real arguments below one can work
on a real open angular patch: the noncritical-level condition
is a nonvanishing algebraic condition on these coefficients.
The general displacement just proved that it cannot fail
identically. We now use \(Q\) for the resulting polynomial.

Follow only the fastest **angular** columns with the same
slower angular corrections, holding \(\epsilon\) fixed.
The scaled displacement has reduction \(x=0\) and
\(Q(Z)=0\), since \(\nabla H=0\) along this motion.
It has rank \(l\) and therefore fills a component of
the smooth affine level
\[
                         S=\{Z\in W:Q(Z)=0\}.
\]
The projected first targets \(\bar Y'\) vary with rank \(l\)
in \(\bar Y+W\), as in the adjusted proof. The projection
\(v'_W\) of their marked normals is generically nonzero,
by strict curvature.

Choose a polynomial vector \(b_0(Z)\) such that
\(dQ(Z)b_0(Z)=1\) on \(S\). If the gradient equations
have no solution take a constant vector by linear algebra.
Otherwise translate to a critical point and use a scalar
multiple of the radius vector since the critical value is
nonzero. Work in coordinates
\[
                  (Z,\xi,x)\longmapsto
            Z+\xi b_0(Z)+x\lambda/\|\lambda\|,\qquad Z\in S .
\]
They are invertible formally at the reduced section by
the transversality of \(b_0\). Put
\[
      V=\epsilon^{-(C+q)}
          (g(\epsilon^C X)-g(0)-\epsilon^C\lambda X),
                          \qquad \eta=1-q>0 .
\]
Its coefficients are polynomial at each order, with reduction
\(H\), and its spatial gradient on the actual family is
\(\epsilon^\eta(\operatorname{pr}_E Y'+o(1))\).
The Jacobian in \(x,\xi\) of the two equations
\(V_x=V_\xi=0\) at the reduced section is
\(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\)
by (3). Thus there are unique small solutions
\(x_0,\xi_0\) with coefficients polynomial on \(S\),
by successive lifting with that constant matrix.
The actual family values differ by \(O(\epsilon^\eta)\)
at the same parameter on \(S\), by the invertible
divided-difference matrix.

Let \(B(Z)\) be the order-\(\eta\) coefficient of
\(V(Z,\xi_0,x_0)\), lifting it to any ambient polynomial.
The differentials in tangent directions to \(S\) of this
critical value series have order at least \(\eta\) and
at that order agree with the actual tangent differentials
of the potential. Indeed the leading mixed derivatives
of \(V\) in tangent and \(x,\xi\) directions vanish
along the section because its two partials vanish there.
Thus replacing the two actual arguments by their lifts
changes tangent partials by \(o(\epsilon^\eta)\).
A nonzero lower-order coefficient on the selected component
would survive on the dominant parameter family there.
The chain rule at the lifts gives the assertion.
Consequently for a scalar \(t\) on the family we have
\[
          \bar Y'=\operatorname{pr}_T\bar Y+
                                \nabla B(Z)+t\nabla Q(Z).
 \tag{4}
\]
The surviving conormal equation \(D^2H(X)v'=0\) gives
\(dQ(Z)v'_W=0\). Differentiating (4), using
\(v'\cdot d\bar Y'=0\), shows that
\[
       \left.(B''+tQ'')\right|_{T_Z S\times T_Z S}
                   \quad\text{has nonzero kernel }v'_W .
 \tag{5}
\]

## Excluding a quadric

First suppose a nonzero constant vector \(b_1\) satisfies
\(Q''b_1=0,\ dQ(0)b_1=0\). The equations are real linear,
so take it real. Then every line \(Z+s b_1\) stays in \(S\)
with constant \(\nabla Q\). This is precisely the constant
direction case of the
[bounded-chamber proof](A_STRICT_ALTERNATE_FOLD.md), §3.
To specify its hypotheses, the constant part of (4) and
\(\nabla B\) are polynomial along the line. The last slope
\(\nabla Q\) is nonzero in \(K\), and the conormal kills it.
Therefore the marked letters have both stationary equations
(4) of that proof, the fixed product and the negative definite
two-variable Jacobian. The formal branch is the unique
implicit lift, and its real specialization exists on a
general real patch through the base point since \(S\) is
smooth there. The same concave maximum and polynomial
vertex-average argument forces all letters constant along
the line. This contradicts rank \(l\) at a general point.

Otherwise either \(Q''\) is invertible, or it has exactly
one-dimensional kernel on which \(dQ(0)\ne0\). Consider
the bordered determinant
\[
      \det\begin{pmatrix}B''+tQ''&\nabla Q\\
                          (\nabla Q)^t&0\end{pmatrix}.
\]
It vanishes by (5) and its leading coefficient in \(t\)
of degree \(l\) is
\(-(\nabla Q)^t\operatorname{adj}(Q'')\nabla Q\).
This is a nonzero constant on \(S\). For an invertible
matrix translate to its critical point and use the nonzero
critical value. In corank one the adjugate is a nonzero
multiple of the outer product of the kernel vector, on
which \(dQ\) is constant nonzero. Thus \(t\) is integral
of degree at most \(l\) over the coordinate ring of \(S\).

Use the algebraically closed angular coefficient field \(F\).
The marked letters belong to \(F(S,t)\) and are integral
units over the coordinate ring of \(S\) by the rational
normal recovery, the projection back to the simple roots
and the fixed product relation of the angular contact proof.
Their transcendence degree over \(F\) is at least \(l\)
by the rank of (4).

In corank one \(S\) is isomorphic to affine \(l\)-space
by solving for the kernel coordinate. In full rank with
\(l\ge2\), \(S\) is a smooth affine quadric whose projective
closure has just one irreducible divisor at infinity,
since the homogeneous quadratic part has rank \(l+1\ge3\).
In both cases normalize the indicated projective compactification
in the extension \(F(S,t)\) of degree at most \(l\). At most
\(l\) prime divisors lie over infinity. Thus the multiplicative
rank of those units modulo constants is at most \(l-1\),
since a full-rank lattice on that support would contain a
nonzero effective principal divisor. Their transcendence degree
is at most that rank, a contradiction. For full rank and
\(l=1\), \(S\) is a rational conic and \(t\) is rational
by its degree-one equation. The resulting moving rational
parametrization is excluded directly by
[the top differential](A_STRICT_ALTERNATE.md), as the
angular image contains the original generic marked point.
This proves the theorem.

This argument uses \(\lambda(\bar e)=0\) to make the
leading family fill a fixed hyperplane. It does not treat
a family on which \(\lambda(X)\) genuinely varies, or the
case \(C<\rho+q\) where the adjusted radial scale alone
is fastest and there is no positive-dimensional fixed-level
angular family at that scale.
