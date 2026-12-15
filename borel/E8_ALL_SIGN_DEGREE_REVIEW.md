# Second proof checks for the E8 sign minimum

The [sign bound](E8_ALL_SIGN_DEGREE.md) uses leading
hyperplane multiplicities of one irreducible branch.
We check the orbit comparison and the angular tests
independently. The [script](tools/check_e8_all_sign_degree_review.py)
uses the following alternatives.

## A smaller comparison of directions

Use (1) of the proof, first with the orbit of 28. The
retained system is A6. Its height sum and the resonance
test are
\[
  h=(7,11,14,21,17,13,9,5)d,\qquad
  a_2-2a_8=(1,2,2,3,2,1,0,-1)d .
\]
If the support is contained in 28 with both letters
positive use 15 instead. The ratio \(a_1/a_5\) is
strictly between \(2/5\) and \(5/12\), so the perpendicular
roots are exactly A3 plus A3 by the highest-root coefficients.
This gives 604,800 lines and suffices. The two pure rays
are in the main comparison.

Otherwise 28 is allowed and \(3/2<a_2/a_8<3\).
Its only possible extra perpendicular roots occur at
ratio 2 by the coefficients 3 and 2 of the highest root.
Away from that ratio there are 69,120 lines, sufficient
for \(h\ge20\).

At ratio 2 the displayed relation determines \(d_8\).
If zero the support is 7. Otherwise, if a node among
\(1,3,4,5,6\) is active, take 27. The rows for \(a_2,a_7\)
on the remaining seven labels after substitution are
\[
           (8,14,16,24,18,12,6),\qquad
           (7,12,14,21,16,11,6).
\]
Their ratio lies strictly between 1 and \(3/2\). There
are no extra perpendicular roots since each coefficient
is at most three in the highest root. The group on the
perpendicular system A5 plus A1 thus gives 241,920
lines with height sum at least 15. If instead the only
possible positive labels are 2,7,8 with \(d_8=2d_2>0\),
deletion 15 works again, since the extra ratio from 7
is \(2/5\) and the actual ratio is still strictly larger.

It remains to test \(h\le19\) off resonance. Write
digits with repetition for the weight sum. The script
finds exactly
\[
              1,11,12,17,118,188,3,38,5,6,78,788.
\]
Keep \(1,11,6,78\) for the main proof. To 28 add 12
for \(3,17,118,188\) and add 18 for the others. For 12
the ratios avoid all quotients of two positive coefficients
bounded by 2 and 3 respectively. For 18 they lie strictly
between 1 and 2. These second directions give 69,120 or
15,120 lines respectively. Their primitive normals have
different squared norms from the primitive 28 normal,
so the orbits are disjoint. Each sum is strictly above
the required bound. This reduces the comparison to
the same ray and angular checks as the full enumeration.

## Two independent axial tests

Work over the prime 65,537 and only use *simple* roots
of a derivative numerator, with all other factors units.
Each such root over the algebraic closure of the residue
field lifts by Hensel's lemma, proving existence over
the algebraic numbers. Both approaches below yield the
entire set of inequalities required in (2).

**A6.** Set the first two letters to \(z\), the other
five to one, using the ordering in the checker.
For the polynomial Schur representative \(f\) of size
\(b\), use \(7D f-2bf\) to account for the determinant-one
lift. Each of the two terms of any first layer has the
same homogeneous degree. The transverse derivatives on
each equal-letter group are obtained from Jacobi–Trudi
using the [two derivative series](E8_ALL_SECOND_REVIEW.md).
This gives positive counts of good roots in all cases,
including one for \(\omega_6\) and two for \(\omega_7+\omega_8\).

**D6.** Use square roots of the vector letters, with
positive-spin end 2, opposite end 3, vector end 7.
The D6 Weyl alternant in these variables is proportional
to the sum of the determinants with entries
\(z_j^{u_i}\pm z_j^{-u_i}\), with the sign uniform
in each determinant. The exponents are twice the shifted
orthogonal weights. For \(a,b,c\) on the positive spin,
negative spin and vector nodes, respectively, these are
\[
        10+a+b+2c,\ 8+a+b,\ 6+a+b,\ 4+a+b,\ 2+a+b,\ a-b.
\]
Divide by the corresponding sum at \(a=b=c=0\).
Set \(z_j=z\exp(t v_j)\) for distinct integers \(v_j\)
with sum zero and nonzero sum of squares. For each sign
let \(A_I\) denote the determinant of log derivative
columns of orders in the list \(I\) at \(z\).

After removing the initial Vandermonde the value is
proportional to \(A_{012345}\). The first derivative
vanishes. The second coefficient is proportional, with
the same factor for numerator and denominator, to
\[
                    5A_{012347}-7A_{012356}.
\]
Indeed the two order-two Schur polynomials in \(v\)
satisfy \(h_2=-e_2\) and the factorial ratios for the column
changes are \(5!/7!\) and \(4!/6!\), in ratio \(5:7\).
Thus after the quotient rule we have a direct transverse
test. Multiply each column by the same power of \(z\)
after differentiating to use ordinary polynomials.
The resulting good-root counts at \(m=1,\ldots,10\)
are \(8,16,32,40,56,64,80,88,104,112\).
Only positivity matters, as different covers of the
axis parametrize the same points with different multiplicity.

~~~sh
sage -python tools/check_e8_all_sign_degree_review.py
~~~

These are checks of the numerical comparisons. The
identification of the branch in the full sign and the
projection to its leading hypersurface are separate
geometric inputs of the [main proof](E8_ALL_SIGN_DEGREE.md).
