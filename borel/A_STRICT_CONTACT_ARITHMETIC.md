# Bounded integer relations from a moving polynomial family

This is a project deduction for the
[primary comparison](A_STRICT_ALTERNATE.md). The geometric
argument needs neither harmonicity nor a smooth or irreducible
projective boundary. It uses a curve in the affine critical
hypersurface. The finer [infinity test](A_STRICT_CONTACT_INFINITY.md)
can supply sharper restrictions in the harmonic case.

## A finite collection of rational hyperplanes

Use the notation there with \(n\ge5\), \(r=n-1\),
\(\lambda=\sum_{i=1}^r a_i\alpha_i\), \(A=\sum a_i\),
\(K=\lambda^\perp\) in the sum-zero space. Put
\[
                   N=\binom n2,\qquad
                   B=(n-2)(N-2)(N-1).
\]
Suppose there is a competing real Puiseux family of height
greater than the marked one in the sense of that note, with
nonzero radial pairing \(\lambda\cdot w\ne0\).
Then there is a nonzero integer vector \(h\) of length \(r\) with
\[
     -B\le h_i\le B,\qquad \sum_i a_i h_i=0,\qquad
       \#\{i:h_i=\max_j h_j\}\ge2 .                         \tag{1}
\]
In particular the nonzero-pairing alternative is excluded
outside an **explicit finite union** of proper rational
hyperplanes, uniformly over competing weights.

We distinguish the algebraic and degree parts of this deduction.
The first also applies to other constructions of a moving family
having the same polynomial properties.

## The algebraic part

Take a polynomial \(P\) in \(k+1\) spatial variables of degree
\(d\), in the target coordinates of the slice, over the algebraic
closure of the angular coefficient field. Suppose a hypersurface
component \(S\) of degree \(\delta\) maps into the sheet
\(M=\{dR(v)\}\) from the moving-family note, dominantly over
\(\mathbb C\), and the restriction has positive differential
rank over the coefficient field. Write
\[
                 P=\sum_{i=1}^r a_i p_i\alpha_i .
\]
The \(p_i\) have degree at most \(d\). The representation of
the transverse target by a vector in \(K\) is convenient,
or one may translate all the \(p_i\) together.

The general point of the sheet recovers its projective normal
\(v\) rationally. Set \(b_i=\alpha_i(v)\) and recover
\(R\) by \(R=v\cdot P\). The expressions
\[
            W_i=\frac{R}{A b_i}
\]
are independent of scaling \(v\). Because \(P=dR\) modulo
\(\lambda\), there exists a common rational function \(T\)
on \(S\) with
\[
         W_i=p_i+T,\qquad \prod_i W_i^{a_i}=C\ne0,\qquad
                            \sum_i\frac{a_i}{W_i}=0 .        \tag{2}
\]
Powers in the product are understood after clearing common
denominators, with the constant adjusted. These equations follow
by differentiating \(R=C'\prod b_i^{a_i/A}\) and using
\(\sum a_i b_i=0\). Dominance ensures that the open locus
used for the rational expressions is nonempty.

Choose a plane section of \(S\) with a curve component \(D\)
of degree at most \(\delta\) meeting this open and on which
some \(p_i-p_j\) is nonconstant. Indeed choose a smooth point
with that differential nonzero along \(S\), take a tangent
vector witnessing this, and a plane spanned by it and a
transverse vector through the point. The section is smooth
there. Some difference must qualify since \(P\) modulo the
common translation has positive rank. Work on the smooth
projective normalization of the closure of \(D\).

Above an affine point of the curve every \(W_i\) is a unit.
A pole in \(T\) there would give a pole of every \(W_i\),
contradicting the product. There can then be no zero either.
At any point above infinity let \(e\) denote the order of
the hyperplane at infinity. Each \(p_i\) has order at least
\(-de\). The same argument bounds \(\operatorname{ord}T\)
and each \(\operatorname{ord}W_i\) below by \(-de\).
The total degree of the pole divisor of each \(W_i\) is at
most \(d\deg D\), since the sum of the \(e\)'s is \(\deg D\).
The zero divisor has equal degree, so
\[
                       |\operatorname{ord} W_i|\le d\delta .
\]
At least one \(W_i\) is nonconstant by the difference just
chosen. Take a point where it has a pole and set
\(h_i=\operatorname{ord} W_i\) for every \(i\) there.
The product in (2) gives the integer relation, and the
reciprocal sum forces the maximum order to occur at least
twice. This proves (1) with \(d\delta\) in place of \(B\).

In the situation of the moving-family theorem,
\(1\le k\le n-3\), \(P\) has a nonzero Jacobian in its
effective variables and \(S\) is a component of that
determinant. Hence \(\delta\le(k+1)(d-1)\).

## A uniform degree bound

We show \(d\le N-1\) under all the radial-pairing hypotheses of
the moving-family theorem. This will give the displayed bound
in (1). In the clean cycle regime that theorem gives the sharper
\(d\le k\), so one can use \(k(k+1)(k-1)\) there.

Use its notation, in particular \(c=b>p\), where \(p\)
is the highest positive order of a root wall or zero.
The [scale estimate](A_STRICT_TRANSVERSE_SCALE.md) gives
\(c\ge1/3\). Write
\[
       f(X)=\epsilon^A\Phi(s\exp(\epsilon^c X)),\qquad
       F(X)=\epsilon^A(D\Phi)(s\exp(\epsilon^c X)).
\]
Thus \(\nabla_X f=\epsilon^c F\),
\(F(0)=\lambda+O(\epsilon)\), \(\pi F=O(\epsilon)\)
coefficientwise for the projection onto \(K\).
Here \(f(0)\) is bounded. Subscripts on polynomials or series
below denote homogeneous degree in \(X\).

### Radial coefficients

For every \(j\ge0\),
\[
              \nu F_j\ \ge\ \min(1,jc).
                                                               \tag{3}
\]
In fact with \(W=-\dot{\log s}=w+o(1)\),
\(\dot{\ }=\epsilon\partial_\epsilon\), the derivative of
the scaled series gives
\[
         \partial_W F_j
           =\epsilon^c\big(A+c(j-1)-\dot{\ }\big) F_{j-1},
                    \qquad j\ge1 .
\]
Thus induction gives the bound for this spatial derivative.
Any term of \(F_j\) of lower order would be parallel to
\(\lambda\), by the transverse bound, and invariant under
translation along \(w\). Since it is a gradient, it depends
only on \(\lambda(X)\). The nonzero radial pairing precludes
such a nonconstant term, proving (3). Consequently
\[
             \nu f_j\ \ge\ \min(1+c,jc),\qquad j\ge0 .
                                                               \tag{4}
\]

### The two alternants

Let \(D(X)\) be the Weyl denominator at the moving point,
divided by its value at \(X=0\). All coefficients are integral,
and \(D\equiv1\) in residue because \(c>p\). Let \(q_0\)
be the number of positive roots with positive pin order.
Then \(q_0\le N-(n-1)\). Indeed \(w\ne0\) gives at least
two distinct order blocks and there are at least \(n-1\)
cross-block pairs.

The product formula for the denominator gives
\[
              \nu D_j\ \ge\ \max(0,c(j-q_0)).
                                                               \tag{5}
\]
A root factor of degree contribution \(l\ge1\) costs at least
\(lc\) without a pin, or \(lc-p_\alpha\ge(l-1)c\) if its
pin order is \(p_\alpha>0\). The exponential monomial costs
\(lc\). This proves (5) including the possibility of
cancellations.

Write \(E=D f\), a scalar multiple of the normalized numerator
alternant. By (4) and (5),
\[
              \nu E_j\ \ge\ \min(1+c,c(j-q_0)).
                                                               \tag{6}
\]
As a series in \(X\), \(E\) is a linear combination of
\(\exp(\epsilon^c(\sigma M,X))\) for a fixed shifted exponent
tuple \(M=\mu+\rho\) and all permutations \(\sigma\). Every
function on this finite set of distinct permutation points
is a polynomial in the exponent coordinates of degree at
most \(N\). Indeed for a chosen permutation, isolate its
first coordinate by ordinary Lagrange interpolation of
degree \(n-1\), then the second from the remaining letters
with degree \(n-2\), and so on. The product is the required
indicator, of degree \(N\).

In particular for every \(m>N\) the degree-\(m\) coefficients
of \(E\) are linear combinations of the degree-\(j\) coefficients
for \(j\le N\), multiplied by \(\epsilon^{c(m-j)}\) and
constants. One may use all \(n\) displacement variables, since
the centered alternants and their quotient are invariant by
simultaneous translation. Applying (6) gives
\[
   \nu E_m\ \ge\ \min_{0\le j\le N}
        \left(c(m-j)+\min(1+c,c(j-q_0))\right)>1+c .
\]
Indeed \(c(m-q_0)\ge cn>1+c\) for \(n\ge5,\ c\ge1/3\);
the other possible minimum has \(m-j\ge1\).

Finally \(f_m=E_m-\sum_{l=1}^m D_l f_{m-l}\) since \(D_0=1\).
Every summand on the right has order strictly larger than
\(1+c\) for \(m>N\). If \(f_{m-l}\) has order at least
\(1+c\) use \(D_l=o(1)\), and otherwise use (4), (5)
and \(c(m-q_0)>1+c\). Thus \(\nu f_m>1+c\) for
\(m>N\). Since \(P\) is obtained by projecting
\(\epsilon^{-1-c}\nabla_X f\) and taking residue, this
proves \(d\le N-1\).

## An independent coarse bound

For comparison, even without (3) or \(c\ge1/3\), as long as
\(c>p\) and the projected gradient divided by \(\epsilon\)
is bounded coefficientwise, multiply it by \(D^2\). Its
residue is unchanged. The new expression is a linear
combination of exponentials with frequencies
\(\sigma M+\tau\rho\), by the quotient rule. In each single
displacement coordinate there are at most \(n^2\) distinct
exponents. Thus the product of the corresponding first-order
operators \(\partial_j-\epsilon^c u\) kills that expression,
with \(u\) ranging over those exponents in slot \(j\).
Reduction gives degree at most \(n^2-1\) in each coordinate.
One may set one displacement coordinate to zero by translation,
so the total degree is at most \((n-1)(n^2-1)\).
This argument also illustrates why the number of weights
of the representation need not enter any arithmetic bound.

## Limits of the conclusion

The bounded-integer-relation argument requires a moving
positive-rank polynomial family of the stated kind. It places
no restriction on a case for which such a family has not
been obtained. Lying on one of the hyperplanes in (1) is
only a necessary condition for a competitor to exist.

## Many independent relations and the sharper degree bound

We now retain all divisor orders instead of just one. Let \(j>0\)
denote the generic differential rank, over the algebraically
closed coefficient field \(L\), of the projected target on \(S\).
Assume as before that the image dominates \(M\) over \(\mathbb C\).
Then **at least \(j+1\)** independent integer relations in (1)
hold, each with \(|h_i|\le d\delta\) and the repeated-maximum
condition.

Indeed work on the normalization of the projective closure
of \(S\), pulling back the hyperplane class. All \(W_i\)
are units on its affine part by (2). Their orders at every
prime divisor are bounded by \(d\delta\). For the proof let
\(e_D\) be the multiplicity of a prime in the pullback of
the hyperplane at infinity. We again have
\(\nu_D W_i\ge-de_D\). The pullback has degree \(\delta\)
against \(k-1\) general hyperplanes, and every prime divisor
has positive integral degree because normalization is finite.
Principal divisors have degree zero for this intersection,
by restriction to a general curve, so positive orders too
are at most \(d\delta\). This does not require one fixed
curve capturing all independent functions.

The row rank of the resulting order matrix equals the rank
of the group generated by \(W_i\) modulo constants. Indeed
all divisors are supported on finitely many primes, and a
rational function with zero divisor on a normal projective
variety is constant. This group is free abelian of finite
rank \(b\). Write each \(W_i\) as a constant times a monomial
in a basis \(t_1,\ldots,t_b\). The field generated over \(L\)
by the \(W_i\) has transcendence degree \(j\), since the marked
output determines the \(W_i\) and conversely. Thus \(b\ge j\).

If \(b=j\) the \(t_l\) are algebraically independent and the
reciprocal sum in (2) must vanish separately for each distinct
monomial in the sum. There is no vanishing proper nonempty
subsum. Indeed this would give an additional relation on the
general marked normal \(v\) with constant coefficients, since
\(a_i/W_i=A a_i b_i/R\). The only linear relation on the
general \(b_i=\alpha_i(v)\) is \(\sum_i a_i b_i=0\).
Hence all the \(W_i\) are constants times a common monomial.
The product equation then makes the latter constant too,
contrary to \(j>0\). This proves \(b\ge j+1\).

In particular the [pinned-cycle estimate](A_STRICT_PINNED_CYCLES.md)
and its [independent review](A_STRICT_PINNED_CYCLES_REVIEW.md)
give these consequences with \(d\le n-2\). They apply to both
the original moving-family theorem and the
[full velocity theorem](A_STRICT_ALTERNATE_RADIAL.md)
when \(j>0\).

| Angular rank | Independent rows at least | Upper bound on every absolute entry |
| --- | ---: | ---: |
| \(j=k\) | \(k+1\) | \((k+1)(n-3)(n-2)\) |
| \(j=k-1>0\) | \(k\) | \(k(n-3)(n-2)\) |

For the second row take the original hypersurface prime dividing
a nonzero \(k\)-rowed minor, before taking any additional cut.
Both arguments use the projected target. No control of a free
radial coefficient on \(S\) is needed.

For an independent fallback in the full velocity theorem,
the permutation interpolation proof works verbatim with
\(N-1\) replacing \(n-2\). In that setting \(c\ge1\)
and the full gradient variation has order at least one,
so (4) follows immediately without a radial pairing.

These bounds give explicit finite integer tests. They do
not improve the existence of a finite exceptional set at
fixed rank already proved by the
[asymptotic argument](FINITE_EXCEPTION_MONODROMY.md).
The use of the bounds here is that they are small polynomials
in \(n\), apply to individual inputs without an unknown height
cutoff, and retain the angular rank. They are necessary tests
and often leave many possible relations.
