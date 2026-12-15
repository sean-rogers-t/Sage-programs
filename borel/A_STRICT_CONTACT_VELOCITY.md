# When an angular motion would change the radial parameter at leading order

This is a project deduction for the
[purely radial residual case](A_STRICT_ALTERNATE_RADIAL.md).
We use the same varying real Puiseux family at the marked
primary vertex for a strictly dominant \(\lambda\) of
\(\mathrm{SL}_n\), \(n\ge5\). The additional scale used here
comes from the **unscaled** radial velocity. We give the
argument separately since it uses a degree bound on a two-letter
plane, without a total-degree hypothesis on the entire
transverse polynomial.

Let \(r=n-1\), \(\lambda=\sum a_i\alpha_i\),
\(A=\sum a_i\), \(K=\ker\lambda\) in the sum-zero space
\(V\). We have
\[
  g(X)=\epsilon^A\Phi(s\exp X),\quad G=D_Xg,\quad
  G(0)=\lambda+\epsilon Y+O(\epsilon^2),\quad
  w=-\operatorname{res}\dot{\log s}\ne0,\qquad
     \dot{\ }=\epsilon\partial_\epsilon.
\]
Assume the competing monomial height exceeds \(A\) and
\(\lambda\cdot w=0\). The angular parameters are \(z\),
of dimension \(r-2\). We work in a common ramified
series field with real algebraic angular coefficients.
Write \(\gamma=\nu g(0)>0\), allowing infinity. The positivity
follows from the scalar radial identity in the
[primary test](A_STRICT_ALTERNATE.md).

## Unscaled velocity test

Use the matrix
\[
       [\,\dot{\log s},\ \partial_z\log s\,] .
\]
Write \(\beta\) for its largest elementary-divisor order,
\(k\) for the multiplicity of this order. Use invertible
integral column operations to put all columns in the form
\(\epsilon^{\beta_i}u_i\) with independent residues.
Let \(E_i\) be the corresponding derivations, and
\(l_i=E_i\epsilon/\epsilon\).

**Theorem.** We have \(\beta>0\). If any \(i\) with
\(\beta_i=\beta\) has \(\operatorname{res}l_i\ne0\), then
\[
                          \beta\ge1,\qquad \gamma\ge1.
\]
In particular at an unscaled maximum below one every
fastest adjusted angular velocity preserves the leading
radial parameter.

### The moving hypersurface

The rank of the velocity matrix is \(r-1\), by applying the
actual Hessian and using the leading radial column
\(-A\lambda+O(\epsilon)\) and transverse columns
\(\epsilon\,dY+O(\epsilon^2)\) of independent angular
rank modulo \(\lambda\). At order zero the matrix is the
log differential of the leading unit map including the
exposing one-parameter action. Its rank is at most \(r-2\)
by reducedness of the exposed face and the singularity
at the leading unit. The [Schur argument](A_STRICT_CONTACT_SCHUR.md)
in fact gives at most \(r-3\) for the real comparison.
Thus \(\beta>0\).

Let \(T\) be the span of the normalized residues below order
\(\beta\), and \(E=T^\perp\) of dimension \(k+1\). Use the
formal flows of the \(k\) fastest adjusted derivations as
in the [moving-family proof](A_STRICT_ALTERNATE.md).
No projection correction is needed for the first argument.
Each log displacement from the initial point is divisible by
\(\epsilon^\beta\) coefficientwise, since the derivations
preserve orders. Write \(X\) for its residue after this
division. The rank of the projection of \(X\) to \(E\)
is \(k\) by the independent normalized residues. Write
\(\tau\) for the reduction of the ratio of the moved
\(\epsilon\) to the original one. We assume for contradiction
when \(\beta<1\) that some fast \(l_i\) is a unit. Then
\(\tau\) is nonconstant and has constant term one.
On the formal family the actual gradient, with its **original**
normalization, has reduction \(\lambda\tau^{-A}\).

At scale \(\epsilon^\beta\) the full gradient is bounded
coefficientwise. Here is the proof to address possible
pins. If it had negative least order \(a\), the leading
gradient would be a nonzero gradient \(\nabla H\)
of a polynomial without constant or linear term.
It is independent of \(T\). Indeed apply a slower
derivative to the full rescaled series. The spatial
derivative has multiplier \(\epsilon^{\beta_i-\beta}\)
and all other terms, including the explicit radial
normalization and Euler derivative, have order at least
\(a\). Thus the leading term is killed in each slow
residue direction. Symmetry of the gradient and its zero
value at the origin give \(\nabla H\) valued in \(E\).
The formal family projects to a hypersurface in \(E\)
on which \(\nabla H\) vanishes: the rank gives the lower
bound and the nonzero polynomial the upper bound. Thus
\(H\) has a repeated real factor, by subtracting its
constant value there, which is zero by passage through
the origin. The top form of \(H\) is weighted harmonic
for the root walls of order at least \(\beta\), by
scaling the radial Weyl equation exactly as in the
earlier-divergence proof of the primary test. In detail
the scalar at the center is bounded, the nonconstant
scalar terms have order at least \(a+\beta\), and the
scaled drift tends to
\(2\sum_\alpha\alpha/(\alpha(X)+d_\alpha)\) over those
walls. The real spherical orthogonality argument in that
proof excludes any repeated real factor of the top form.
This proves boundedness.

The reduced gradient now has the form
\[
             \lambda+\nabla H(\operatorname{pr}_E X),
\]
using the same slower-derivative argument at order zero.
Since it varies along the formal family, we have
\(\lambda\in E\). On that family it equals
\(\lambda\tau^{-A}\). In particular the scalar variation
has order at least \(\beta\), by integration in the
rescaled variables. We reserve the symbol \(U\) for the
coefficient of order \(\beta\) in the full scalar.

### The order comparison

At every order \(0<\gamma<1\), the coefficient of \(g(0)\)
is constant in the angular variables. Indeed the scalar
and radial equations give
\[
     A\,\partial_z g(0)
       =\dot G(0)\cdot\partial_z\log s
                       - (\partial_zG(0))\cdot\dot{\log s}
       =O(\epsilon)
\]
by the chain rule, with no assumption on the radial pairing.
In particular if the first order \(\gamma\) were less than
\(\min(1,\beta)\), the corresponding scalar coefficient
on the moved family in the original normalization would
be \(\Gamma\tau^{\gamma-A}\) with \(\Gamma\ne0\) constant.
This contradicts the just-proved variation bound since
\(A>1\). Thus \(\gamma\ge\min(1,\beta)\).

Suppose now \(\beta<1\). We have \(\gamma\ge\beta\) and the
initial scalar at scale \(\epsilon^\beta\) is
\[
 U(X)=\Gamma+\lambda(X)+H(\operatorname{pr}_E X),\qquad
 U(X_{\mathrm{family}})=\Gamma\tau^{\beta-A},
 \qquad \nabla U(X_{\mathrm{family}})=\lambda\tau^{-A}.
                                                        \tag{1}
\]
Here \(\Gamma=0\) if \(\gamma>\beta\), and otherwise
\(\Gamma\) is the leading nonzero constant just discussed.
All derivatives along the formal family give
\[
       \lambda(X_{\mathrm{family}})
                 =\Gamma\frac{\beta-A}{\beta}(\tau^\beta-1)
                                                        \tag{2}
\]
by integration of (1) and the initial displacement zero.

When \(\Gamma=0\), the rank-\(k\) projected family fills the
hyperplane \(\lambda X=0\) in \(E\), hence \(U\) vanishes on
the full hyperplane by independence of \(T\). The
[affine-factor theorem](A_STRICT_ALTERNATE_ALTERNANT.md)
makes \(U\) linear. Indeed its product by the initial
denominator is an initial nilpotent determinant, and the
linear factor has pairwise distinct entries with at most
one zero. The gradient would be constant, contrary to (1).

### A two-letter pole bound

Let \(\Gamma\ne0\). By (2) the function
\[
                t=1+\frac{\beta\lambda(X)}{\Gamma(\beta-A)}
\]
is nonconstant on the family. On it the scalar value is
\(\Gamma t^{1-A/\beta}\). We reduce this to a stationary
value of a polynomial in two variables. If the derivatives
of \(U\) in all directions in \(K\) vanished identically,
\(U\) would be a polynomial in \(t\) alone, already impossible
by this negative power. Otherwise the projected formal family
fills an irreducible hypersurface in \(E\), since all such
derivatives vanish on the family and its rank is \(k\).
Extend this hypersurface by all translations in \(T\)
and in the common-letter direction. In the full space of
\(n\) letters we get an irreducible hypersurface \(S\)
on which (1) holds in its cleared-power form, together with
the vanishing of all derivatives orthogonal to \(\lambda\).
The rational function \(t\) is nonconstant there.

There is a pair of letters \(i,j\) with a direction supported
on them, killing \(\lambda\) and transverse to \(S\) at
a general point. Indeed such pair directions span the whole
kernel of \(\lambda\), by choosing any nonzero entry as
pivot. If all were tangent, the differential of \(t\) on
\(S\) would vanish generically. Varying just these two letters
therefore gives a plane with coordinates \(t,y\), where \(y\)
moves in that selected direction. At a general point the
other \(n-2\) letter coordinates together with \(t\) are
independent on \(S\). Regard the other coordinates as
parameters. On a finite extension of the rational function
field in \(t\) we have
\[
             U_y=0,\qquad U=\Gamma\,t^{1-A/\beta}
\]
up to a fixed root of unity from clearing the power.

The degree \(D\) of this two-letter polynomial is at most
\(2n-3\). Indeed the denominator times \(U\) is the
initial determinant of columns \(\exp(X_j B)c_j\)
with a single nilpotent generator of size \(n\), by
[the lattice argument](A_STRICT_ALTERNATE_ALTERNANT.md).
Each column has degree at most \(n-1\), and the top powers
of two columns cannot both occur, since \(B^{n-1}\) has
rank at most one. The denominator here is a nonzero
polynomial, so removing it cannot increase the degree.
The affine change to \(t,y\) also cannot increase it.

For completeness, at a place over \(t=0\) let \(y\)
have pole order \(p>0\) relative to \(t\), which it must
since the value has a pole. For \(U=\sum_j U_j(t)y^j\),
the minimum of \(\nu U_j-jp\) over \(j\ge1\) with nonzero
coefficient must occur at least twice by \(yU_y=0\).
For two minimizing indices \(i<j\),
\[
           p\le\frac{D-j}{j-i},\qquad
       -\nu U\le ip\le i(D-i-1)\le (D-1)^2/4 .
\]
Indeed \(\nu U_j\le D-j\), \(\nu U_i\ge0\), and the
constant coefficient cannot supply a pole. Identical
vanishing of \(U_y\) as a polynomial would already make
a pole impossible. Consequently
\[
            A/\beta-1 \ \le\ (n-2)^2.
\]
But strict dominance gives
\(A\ge\sum_{i=1}^{n-1}i(n-i)/2=n(n^2-1)/12\),
and \(n(n^2-1)/12-1\ge(n-2)^2\) for \(n\ge5\),
with equality at \(n=5\). The strict inequality
\(\beta<1\) gives a contradiction. This proves the theorem.

The only use of a two-letter polynomial was after the
full-rank moving hypersurface had been obtained. A single
point of the initial gradient equation would not justify
the stationary-value identity over the field of \(t\).
