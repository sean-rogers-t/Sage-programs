# The E8 comparison when the first surviving target term is quartic

This is a deduction for the D6 comparison on E8. Use the
[restricted spaces](E8_ALL_COMPETITOR_JETS.md) \(V_m\) of degree
\(m\), including \(V_m=0\) for \(m>38\). Write
\(N(Y)=\sum Y_i^2,\ M(Y)=\sum Y_i^4\).
When the quadratic term vanishes the [moment argument](E8_ALL_MOMENTS.md)
gives a nonzero term \(g_4=\alpha N^2+\beta M\). This notation
for \(\beta\) is local to the quartic tests.

Consider a nonconstant invariant repeated factor through zero of
\[
             Q(Z)-g(\nabla H(Z))+g(0).
\]
Here \(H,Q\) are real, without constants, each in the direct sum
of the \(V_m\), and \(H\ne0\). Set \(l=\operatorname{ord}_0 H\),
\(p=4l-4\). A nonzero term below \(p\) would give a repeated
factor in a nonzero radial harmonic by taking initial forms.
[This is impossible](E8_ALL_COMPETITOR.md), §2. The candidate in
degree \(p\) is therefore
\[
            F=Q_p-\alpha N(\nabla H_l)^2-\beta M(\nabla H_l).
\]
If it is nonzero, the initial form \(D\) of the factor satisfies
\(D^2\mid F\). It is enough for \(D\) to be invariant. The
quotient is automatically invariant by cancellation.

## Low degrees

**Claim for \(l=4,6,8,10\).** The polynomial \(F\) is nonzero.
The only possibilities for such a square are

* \(\beta=0,\ Q_p=0\), or
* \(\alpha+\beta=0,\ Q_p=0,\ l=6,10\), with \(H_l\) odd under
  one sign change and \(D\) a nonzero multiple of \(h=\prod Z_i\).

The first possibility uses the real sign test. The second
requires [the higher terms of the character](E8_ALL_AXIS_CONTACT.md).
The claim itself is an exact computation over \(\mathbb Q\)
which rules out even complex coefficients outside the indicated
conditions. We detail the certificate so its quantifiers can be
checked independently.

Use the polynomial ring on \(a,b,c,d,e,h\) of the restricted-space
calculation. Let \(I_i\) denote the elementary symmetric functions
of the squares, including \(I_0=1,\ I_6=h^2\). For \(f\) in that
ring put
\[
 T(t)=2\sum_{j=0}^4(-t)^j\sum_{i=j}^4 I_{i-j} f_{I_{i+1}} .
\]
Then \(\partial_i f=Z_i T(Z_i^2)+h f_h/Z_i\) by the chain rule.
Use Newton sums to expand \(M(\nabla f)\). In particular
\(h^4\sum_i Z_i^{-4}=e^2-2dh^2\), and
\(h^2\sum_i Z_i^{-2}=e\). The norm uses the invariant metric
of the restricted-space calculation.

For a basis of \(V_l\), with coefficient vector \(t\), take
the two lists of polynomials multiplying the monomials of degree
four in \(t\), respectively for \(N^2\) and \(M\) of the gradient.
They are recovered by evaluating at the tuples of nonnegative
integers of sum four and inverting the evaluation matrix. Append
a basis of \(V_p\). The ranks of these lists together are
\(5,13,5,30\) respectively, their full lengths. This proves
nonvanishing and makes the parametrization unambiguous.

Order the generators as \(a,b,c,h,d,e\). Let \(u\) be the
last one occurring in \(D\). For each monomial of the later
variables the remaining coefficient must have weight at least
twice the weight of \(u\), or be zero. Its polynomial degree in
\(u\) need not be at least two if that coefficient is zero.
The whole polynomial has degree \(k\ge2\) in \(u\), and its
degree-\(k\) discriminant is identically zero. Thus specializations
of this discriminant at any values of the other five generators
are necessary tests. They do not require a generic sample.

For \(l=4,6,8\) solve the linear low-weight constraints first.
In the kernel coordinates retain all quadratic identities between
products of entries of the two degree-four lists having the same
combined exponent and the same number of entries from the second
list. These follow just from the two vectors being proportional
to the fourth powers of the same vector \(t\). For every possible
degree \(k\ge2\) (at most three here), set all higher coefficients
to zero and adjoin 65 discriminant specializations at the fixed
points in the checker. The ideal contains the eighth powers of

1. all coordinates from \(V_p\),
2. all coordinates of the \(M\) list, except the last when \(l=6\),
3. for \(l=6\), the last \(M\) coordinate times the sum of the
   last \(M\) and last \(N^2\) coordinates.

In degree six that last monomial is the pure fourth power of
the parameter of \(h\). Thus if \(\beta\ne0\), all other
parameters vanish and \(\alpha+\beta=0\).

In degree ten \(V_p=0\). If \(\beta\ne0\) normalize it to one.
Take the three basis coefficients \(t_0,t_1,t_2\) in checker
order, the last for the odd vector. With \(L=1133t_0-9257t_1\)
the linear weight exclusions after substitution imply the
following ideal memberships.

| Latest possible variable | Powers in the ideal |
|---|---|
| \(d\) or earlier | \(L^{10}\) |
| \(h\) or earlier | \(t_0^{12},t_1^{12}\) |
| \(c\) or earlier | \(t_2^{12}\) |

Use the disjoint projective charts \(L=1\), then \(L=0,t_1=1\),
then \(t_0=t_1=0,t_2=1\). Only the last chart occurs for \(h\)
and only the last two for \(d\). For degrees above two the
leading coefficients in the other variables generate the unit
ideal, so the degree cannot drop. A drop below two would itself
exclude the divisor. The indicated discriminants specialized at
the fixed integer points, replacing each nonzero polynomial by
the product of its distinct irreducible factors, give the unit
ideal except for \(u=h\), where they imply \(\alpha+1=0\).

Finally for both odd vectors in degrees six and ten the gcd of
\(N^2-M\) of the gradient with its six invariant derivatives
is \(h\) up to a unit. Any repeated divisor divides this gcd.
This proves the claim.

~~~sh
sage -python tools/check_e8_all_quartic.py
~~~

This certificate proves only the stated low-degree implication.
In particular the exceptional hyperplane really does pass the
homogeneous test. Treating the fourth-order test as sufficient
by itself would lose this case.
