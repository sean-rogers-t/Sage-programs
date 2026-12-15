# The first bounded-gradient scale

These deductions use the [adjusted type A chart](A_STRICT_CONTACT_ADJUSTED.md)
for \(c=1+\rho>1,\ j=0,\ \lambda(w)=0,\ n\ge7\) in the
real strictly dominant comparison. The highest weight
\(\lambda\) is marked, so the actual gradient has generic
leading conormal in \(K=\lambda^\perp\). Keep the effective
torus and trace normalization there. Write \(C\) for the
largest angular elementary order at fixed radial parameter,
\(p\) for the maximum pin order or zero, and \(h=-\nu J\)
for the negative order of the Hessian at the center.
Define
\[
 B=\max_{m\ge2}\frac{-\nu D^m g(0)}{m-1}.
\]
The maximum exists by the finite exponential sum and
\(h\ge\rho>0\). This is the smallest displacement exponent
giving a bounded gradient in every spatial direction.

**Claim.** One has
\[
 \rho\le h\le\max(p,\rho),\qquad p\le B\le\max(C,p,\rho).
 \tag{1}
\]
Together with [the single-pin proof](A_STRICT_CHANGE_PIN.md)
this gives \(B\le\max(C,\rho)\). In particular for \(p\ge\rho\)
one has \(p\le B\le C\).

The first two inequalities follow by using the adjusted
equations on the angular columns \(u_i\) and radial
complement \(e\). They give
\[
  J e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
  J u_i=O(\epsilon^{1-C_i}),\qquad C_i<1+\rho .
\]
Thus \(h\ge\rho\) and \(U=\langle\bar u_i\rangle\subset K\).
For \(h>\rho\) the leading Hessian kills both \(U\) and
\(\bar e\), hence has rank one. It has nonzero trace by
reality. In the radial equation the drift has order at least
\(-p\) and the scalar and gradient are bounded. Thus \(h\le p\)
in that case. If \(B<p\), move by order \(p\) onto a maximal
root wall. The bounded-gradient property at the coarser scale
\(B\) forces the same reduced gradient \(\lambda\) there,
impossible because that gradient must annihilate the pin root.

Suppose \(B>\max(C,p,\rho)\). The polynomial
\[
 F(X)=\operatorname{res}\epsilon^{-B}
                     (g(\epsilon^B X)-g(0))
\]
has linear term \(L=\lambda(X)\), zero quadratic term by
\(B>h\), and nonzero nonlinear part by definition of \(B\).
It is harmonic by the scaled radial equation, since \(B>p\),
and depends only on \(E=U^\perp\) in the sum-zero space,
by differentiating the gradient along normalized angular
columns as in the single-pin proof. This is a real plane
containing \(\lambda\) and perpendicular to \(w\). The last
assertion follows from \(\rho>0\) since
\(\dot{\log s}=\sum a_i u_i+\epsilon^\rho e\).
Use \(\gamma=\nu g(0)\). When \(\gamma<B\), the
[binary degree proof](A_STRICT_CONTACT_BINARY.md)
at order-zero gradient variation shows \(\deg F\le3\).
The [binary cubic proof](A_STRICT_ALTERNATE_BINARY.md)
with \(b=B\) and its variation order zero excludes that
last degree. These two results apply to the polynomial
comparison with \(B>p\) regardless of which derivative
attains order zero.

## The smaller scalar via row grades

Suppose \(\gamma\ge B\). By the
[alternant lattice proof](A_STRICT_ALTERNATE_ALTERNANT.md)
the leading scalar, \(F\) plus a possible constant,
is a common-nilpotent determinant because the denominator
reduces to a nonzero constant. Let \(H\) be its highest
homogeneous part of degree \(d\ge3\). The
[row grades](A_STRICT_CONTACT_STATIONARY.md), §5, imply
there are integers \(p_i\) such that all exponent vectors
\(\mu\) of monomials in \(H\) have the same multiset
\(\{p_i+\mu_i\}\). Consequently fixing all but two
exponents leaves at most two possibilities.

In an orthonormal basis of \(E\), ordinary binary harmonicity
expresses \(H\) as a nonzero scalar times
\[
                   \operatorname{Re}\big((\zeta\cdot X)^d\big) ,
\]
where the notation means the real part of the \(d\)-th power,
with a common phase absorbed into the \(\zeta_i\). Their real
span has dimension two, \(\sum_i\zeta_i=0\), and at least
\(n-1\) are nonzero because \(\lambda\in E\). For two
nonparallel nonzero slots the coefficients without the
binomial factors are real parts of successive terms of a
geometric progression with nonreal quotient. No two
consecutive ones can vanish. Degrees at least five would
need at least three nonzero terms on that pair, impossible.

For \(d=4\) the only possible support on a nonparallel pair
uses exponents one and three. The directions are orthogonal
since the coefficients at exponents zero and two vanish.
The two grade assignments imply equal initial grades on
that pair. Every nonzero slot therefore lies in one of two
directions and all nonzero slots have the same initial
grade. Choose two parallel slots \(i,k\) and an independent
slot \(j\). The coefficient of \(X_i^2 X_k X_j\) is nonzero
by expanding the nonzero \(X_i^3 X_j\) term along the
parallel directions, contrary to the prescribed multiset.

For \(d=3\), first suppose a pure cube \(X_i^3\) occurs.
No other nonzero slot can be parallel to \(i\), since that
would require all four terms on the pair. Every other
nonzero slot is then perpendicular to \(i\). Indeed the
only choice with at most two monomials, no consecutive
missing exponents and a nonzero term at exponent zero
is the support at zero and two. The vanished terms at
one and three imply perpendicular directions by taking
the ratio of the two imaginary values. This contradicts
\(\sum\zeta_i=0\). So no pure cube occurs. All nonzero
directions are now among the three projective real zeros
of a harmonic cubic. Any independent pair gives both
mixed terms and hence equal initial grades, forcing the
grades equal across all nonzero slots. Again choose two
parallel slots \(i,k\) and an independent \(j\).
The coefficient of \(X_i X_k X_j\) is nonzero by expanding
the \(X_i^2 X_j\) term, contradicting the fixed multiset.
This proves (1).

The argument controls the maximum angular scale as a
bound on earlier divergence. It leaves the possibly
nonlinear restriction of the leading gradient **at**
that scale to be analyzed.
