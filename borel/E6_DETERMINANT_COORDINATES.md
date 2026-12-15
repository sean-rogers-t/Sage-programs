# The only possible missing cubic on an E6 invariant line

Consider all strictly dominant E6 weights and the [one-coordinate theorem](INVARIANT_LINE_MONODROMY.md). Vary one basic invariant, keeping all others fixed at general values. Besides the nonconical branch and independent Weyl marking, one must check the hyperplanes carrying total rotations on the central triples.

**Sharp rule.** Every contributing hyperplane orbit survives this operation, with at most one exception. The exception must be the minuscule orbit with equation
\[
                     \Delta_{27}(y)=\det(d\pi_{\omega_1}(y)).
\]
It survives too unless the moving degree is 2 or 6 **and** this determinant is independent of the chosen moving coordinate. If it disappears, delete its column and retain the span of all the others. This may leave the same group. Otherwise the index is three.

The [independent invariant-line argument](INVARIANT_LINE_AUDIT.md) proves the all-orbits exclusion using the derivative of the invariant quotient along each root wall. The short reason is that its polynomial numerator on a root wall has room for at most ten additional linear factors. An entire contributing orbit tangent to that derivative needs more, except for the minuscule orbit. The restriction uses the nonzero central class of the primitive normal.

There are homogeneous generators \(X_d\) over the rationals and \(C\in\mathbb Q^\times\) such that
\[
            \boxed{\quad \Delta_{27}
                =C(X_9^3+X_5^2 X_8 X_9+X_5^3 X_{12}).\quad}            \tag{1}
\]
Thus degree 2 and degree 6 really can lose information. For example, for the label \((50,2,5,2,2,2)\) vary just \(X_2\). Its only total comes from this determinant by the [height rule](E6_HEIGHT_RULE.md), and now all rotations must add to zero. Varying \(X_8\) instead keeps the full group. In both cases one can move packets arbitrarily and still move the markings independently. A triangular change adding \(X_2^6+X_6^2\) to \(X_{12}\) makes either smaller coordinate sufficient as well.

## Direct proof of the cubic form

Take as initial generators the moments of the 27 forms in degrees \(2,5,6,8,9,12\), as checked in the [specialization proof](PRESCRIBED_CUBIC_SPECIALIZATION.md). Write them \(p_d\). Their common normalization may use three times the forms, which affects only nonzero rational constants in the argument. The determinant is an irreducible polynomial **in the invariant ring**, since its simple linear factors upstairs form one orbit. Its degree-twelve generator coefficient is nonzero by the same proof, or by the normalization argument in the line theorem.

In the [six coordinates](E6_HEIGHT_RULE.md) \(y_i\), set \(t=\sum y_i/3\) and consider the subspace \(y_1=0,\ y_2=t\). Three weights vanish there identically. The remaining 24 restrict in opposite pairs, directly from the list. Thus \(p_5=p_9=0\). The quotient map is finite, so this four-dimensional subspace maps onto that coordinate intersection. It meets the regular Cartan. Indeed the root forms are, up to sign,
\(y_i-y_j,\ t-y_i-y_j-y_k,\ t\)
and none vanishes identically. These follow from the cubic-surface root basis or by counting the 72 roots obtained by reflection.

Consequently the determinant lies in \((p_5,p_9)^3\). At a general intersection point one may check the order after the étale pullback to the Cartan, and these are polynomial coordinates downstairs. By weighted degree it has a nonzero \(p_9^3\) coefficient, since otherwise every term would contain \(p_5\). Divide by this constant and remove the quadratic term in \(p_9\) by adding a multiple of \(p_5p_2^2\) to \(p_9\), obtaining \(X_9\). The expression becomes
\[
                         X_9^3+p_5^2 B_8 X_9+p_5^3 B_{12},
\]
where subscripts denote weighted degrees. The coefficient \(B_{12}\) is a generator by its \(p_{12}\) term. It remains to show \(B_8\) has nonzero \(p_8\) coefficient.

Here is a small independent calculation, avoiding a full degree-27 expansion. Along the same subspace use the normal coordinates \(p_5,p_9\) at its generic point. The three linear factors have three slopes \(s_1,s_2,s_3\), the ratios \(dp_9/dp_5\) along their respective normal lines of vanishing. The depressed cubic coefficient there is
\[
                     B_8=\sum_{i<j}s_i s_j-\tfrac13(\sum_i s_i)^2 .
\]
This follows by taking the degree-three normal part. Without a \(p_8\) term this would be divisible by \(p_2\), since every decomposable monomial of degree eight contains it.

Use the integral forms multiplied by three. Over \(\mathbb F_{101}\) take \(y=(0,66,1,9,10,11)\). The restrictions give \(p_2=0\), precisely three vanishing forms, and the derivatives of \(p_5,p_9\) in the first two letters are \((3,20),(4,49)\). The three slopes are \(58,68,76\), with \(3B_8=59\) nonzero. For clarity the divisibility being tested in characteristic zero is that of the **cleared integer slope numerator** by the restricted integral quadratic, after parametrizing the subspace by the last four letters and clearing powers of two. Divisibility over the rationals would persist modulo 101 by Gauss's lemma, since the quadratic has nonzero reduction as a polynomial and the chosen slope denominators are units. Thus \(B_8\) is a generator, proving (1). See [the exact check](tools/check_e6_cubic_coordinates.py) and [a separate D5 restriction proving the same form](INVARIANT_LINE_AUDIT.md).

Every homogeneous generator change is triangular. Formula (1) forces dependence on degrees \(5,8,9,12\) in any such system. For instance \(X_{12}\) has no \(p_9\) term because there is no invariant of degree three, so it cannot cancel the mixed \(p_8p_9\) coefficient. The separate audit gives the full variable-change test.

## Interpretation and literature

This invariant also occurs as the constant term, up to sign, in the characteristic polynomial in the 27. Such spectral polynomials and the substitution in the highest Casimir are classical in the E6 spectral-curve literature. See [Lerche and Warner, §2](https://arxiv.org/abs/hep-th/9608183) and [Noguchi, Terashima and Yang, Appendix B](https://arxiv.org/abs/hep-th/9903215) for conventions and polynomial data. We derive the form needed here directly, with no priority claim for a rewriting of that polynomial. The new application within the project is its role as the only possible lost rotation column in the inverse Springer–Cayley family. A weight of the 27 labels a spectral eigenvalue. An inverse of the trace projection for a varying highest weight is a different object.

