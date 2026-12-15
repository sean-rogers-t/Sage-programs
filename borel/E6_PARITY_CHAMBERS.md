# E6 central totals from parity and two height tests

Here is a large class for which the one-orbit computation of [the stretch congruence, §4](STRETCH_UNIFORM_CONGRUENCE.md) reduces to linear inequalities. Throughout take the original Springer–Cayley map and the conventions of the [odd stretch calculation](E6_ODD_STRETCH.md), including the root metric and the oriented counts \(E_\lambda\).

## First theorem

Take any strictly dominant integral \(\eta\) in E6 and any odd \(m\) divisible by three. Use the irreducible of highest weight
\[
                    \lambda=m\eta-\rho .
\]
Assume
\[
                      \eta=\gamma\bmod 2P
\]
for a root \(\gamma\), with \(P\) the weight lattice. This covers 36 of the 64 parity classes. The pair \(\{\pm\gamma\}\) is unique.

Write \(\mathcal M=W\omega_1\), the 27 minuscule weights of one orbit. For each sign \(\epsilon=\pm1\), calculate just two extrema
\[
 \begin{split}
       a_\epsilon&=\max_{\mu\in\mathcal M}(\epsilon\eta,\mu),\\
       c_\epsilon&=\max_{\mu\in\mathcal M,\ (\mu,\gamma)=0}
                                      (\epsilon\eta,\mu).
 \end{split}
\]
Put \(d_\epsilon=a_\epsilon-c_\epsilon\), \(H_\epsilon=a_\epsilon-8/m\), and
\[
             J_\epsilon=
       \mathbf 1_{\,3d_\epsilon/2 < H_\epsilon\ \le\ 2d_\epsilon}.
\]
Then
\[
 \boxed{ E_\lambda(-\omega_1)-E_\lambda(+\omega_1)
                        \equiv -J_+ +J_- \pmod3 . }             \tag{1}
\]
Thus the **full central wreath product occurs exactly when one test succeeds and the other fails**. In all other cases only rotations of total zero occur. In both cases one has every symmetric permutation of effective points, over the ordered, Weyl quotient and Lie algebra bases. Indeed the possible totals have just one supporting orbit and the meridian there is given by (1), as explained in the odd stretch theorem and its cited results. Formula (1) keeps the sign for joint total comparisons.

This theorem and its proof are project deductions. The main classical inputs here are the Weyl character formula and ordinary root-system data. The geometric input is the odd stretch calculation. There is no smoothness assumption on the seed or any of its face characters. The subgroup alternatives still need the generic degree to specify their sizes.

### The elementary root data

The 64 classes in \(P/2P\) consist of zero, the 36 root pairs, and the 27 individual weights of \(\mathcal M\). Indeed a root has exactly 30 roots pairing evenly with it and perpendicular to it (an \(A_5\)), and the only other even pairings are with its own two signs. This set of 32 even pairings determines that pair, for instance as the isolated \(A_1\) in \(A_1+A_5\). A minuscule weight in \(\mathcal M\) instead pairs evenly just with its 40 perpendicular roots (a \(D_5\)). They determine it up to sign, and its negative lies in the other minuscule orbit. These counts exhaust the 64.

For a fixed root \(\gamma\), the subset \(\mathcal M\cap\gamma^\perp\) has size \(27\cdot40/72=15\) by double counting. In the \(A_5\) in this hyperplane it consists of a single minuscule orbit. Indeed each such weight has squared norm \(4/3\), pairs integrally and in \(\{0,\pm1\}\) with every root there, and so has to be of second or fourth fundamental type in \(A_5\). Either orbit already has size 15. Therefore the two restricted extrema \(c_\epsilon\) have unique maximizers, since \(\eta\) is regular. Further,
\[
                           c_\epsilon\ge4 .
\]
For instance sort the six sum-zero coordinates of the projection of \(\epsilon\eta\) to \(A_5\). Their successive gaps are positive integers. For the second fundamental orbit the maximum is the sum of the two largest, at least its value \(4\) with unit gaps. For the fourth orbit apply the same argument to their negatives. Thus \(H_\epsilon>d_\epsilon\) for both signs.

### Why the first nonzero constant occurs at this depth

We consider one sign at a time, using \(\eta\) or its dominant dual \(-w_0\eta\). This computes the opposed orders. In the negative case replace \(\gamma\) accordingly. Deleting node 1, compare powered residuals at the single point \(p\) in [§1 of the odd stretch calculation](E6_ODD_STRETCH.md). That proof works for arbitrary seeds. In particular all terms away from \(p\) agree modulo three when comparing the two signs. The choice multiplicities, angular variables \(A,B,C\) and outer Euler sign remain as there.

For the chosen sign write \(\eta'\) for the chosen dominant input, \(\gamma'\) for the corresponding root. Group the Weyl numerator by \(W(D_5)\backslash W\), indexed by the weights \(\mu=w^{-1}\omega_1\). Remove the common extremal monomial and split off the Levi denominator. The result for the normalized seed character is a unit times a sum of terms. Up to signs and local monomial units these terms are
\[
            T^{(\eta',\omega_1-\mu)}\chi_{(w\eta')_I-\rho_I},
                                                               \tag{2}
\]
where representatives are chosen \(I\)-dominant, \(I\) being the \(D_5\) deletion. This is the Weyl formula before specializing to the repeated vector letters. The exponents are nonnegative integers. The largest root omitted from the denominator is immaterial since every non-Levi denominator factor is a unit.

There are just two possibilities for the \(D_5\) frequencies \(z=(w\eta')_I\) in vector coordinates.

* If \(\mu\perp\gamma'\), the projection of \(w\gamma'\) is a \(D_5\) root. Hence \(z\) is integral with parities split \(2+3\). Adding twice a \(D_5\) weight preserves this split, possibly swapping the colors. Its character has nonzero value at \(p\) by the [confluent determinant test](STRETCH_UNIFORM_CONGRUENCE.md).
* Otherwise \(w\gamma'\) has pairing \(\pm1\) with \(\omega_1\). Its projection has squared norm \(2-1/(4/3)=5/4\). As a \(D_5\) weight it must have half-integer entries, hence \(z\) also has half-integer entries.

The first nonzero value at the angular point therefore occurs at radial depth \(d_\epsilon\), with no cancellation by the uniqueness just proved. At depth zero the top residual is a unit if \(d_\epsilon=0\). Otherwise the top has half-integer frequencies.

### One angular calculation for all half-integer frequencies

For every regular \(D_5\) frequency \(z\) with half-integer entries, the character at the point \(p\) has initial part
\[
                       b_1 A^3+b_2 B^2+b_3 C^2,\qquad
                        b_1 b_2 b_3\ne0,                        \tag{3}
\]
for weights \(1/3,1/2,1/2\) on the three parameters. Here is the reason both terms of the type-D alternant are needed.

First let the five vector letters vary independently around \((+,+,+,-,-)\), using log displacements \(u_i\) from these signs. Work on chosen local square roots. The Weyl denominator is, up to a unit, the product of the two within-block Vandermondes in the squares \(u_i^2\). Every numerator determinant has that factor by row parity in each block. Use their regular quotients **before** identifying the first three displacements.

Set \(\sigma_j=(-1)^{z_j-1/2}\) and \(h_j=\sigma_j z_j\).

* In the determinant with sums of opposite powers, the first three rows are even in \(u_i\), and the last two odd with frequency sign \(\sigma_j\), up to constant row factors. After removing the common Vandermondes its first possible term is \(u_4u_5\). Its coefficient is proportional to the determinant with rows \(1,z^2,z^4,\sigma z,\sigma z^3\). In the \(h_j\) these are just powers \(0,2,4,1,3\). The \(h_j\) are distinct, so this is nonzero.
* In the determinant with differences the parities reverse. Its first possible term is \(u_1u_2u_3\). Multiply each coefficient column by \(\sigma_j\). The powers in \(h_j\) are \(1,3,5,0,2\). Their determinant is a Vandermonde times \(\pm\sum h_j\), nonzero since a sum of five half-integers is nonintegral.

All higher terms in the respective quotients retain the indicated products and gain positive weight. On identifying the triple and substituting \(A,B,C\), the two products have leading terms proportional to \(B^2-C^2\) and \(A^3\) respectively. This proves (3).

### Conclusion

If \(d_\epsilon>0\), (2) and (3) give a nondegenerate diagonal initial form
\[
                 b_0 T^{d_\epsilon}+b_1 A^3+b_2 B^2+b_3 C^2,
                     \qquad \prod b_i\ne0
\]
with \(T\) assigned weight \(1/d_\epsilon\). Every term at intermediate depth has half-integer frequencies and already has angular weight at least one. No assertion about the rest of the zero scheme is used.

Compare each sign locally with a common unit model. The pole height is \(H_\epsilon\), and the unit contribution there is independent of positive height. Since \(H_\epsilon>d_\epsilon\), the calculation (7)–(8) and final sum of the odd stretch proof apply verbatim with its local exponent \(q\) replaced by \(d_\epsilon\). The resulting change from the unit model is \(-4J_\epsilon\), modulo three. For \(d_\epsilon=0\) there is no change and \(J_\epsilon=0\). Subtracting the two orientations now gives (1).

## Second theorem, covering the other 27 nonzero parity classes

Suppose instead that \(\eta=\mu_0\bmod 2P\) for \(\mu_0\in\mathcal M\). The notation \(a_\epsilon,H_\epsilon\) is unchanged. Sort the 27 possible \(\mu\)'s into three types using \(\mu_0\):
\[
 \begin{array}{c|c|c|l}
    \text{type}&(\mu,\mu_0)&\#& D_5\text{ frequency pattern}\\ \hline
    S&4/3&1&\text{integral, all same parity}\\
    Q&-2/3&10&\text{integral, four of one parity}\\
    L&1/3&16&\text{half-integral}.
 \end{array}                                                     \tag{4}
\]
For each sign use the type of the **maximizer** for \(a_\epsilon\). Calculate a new depth
\[
          d_\epsilon=a_\epsilon-
                  \max_{\mu\ \text{of type }L}(\epsilon\eta,\mu).
\]
When this is positive set \(x=H_\epsilon/d_\epsilon\). Use the following replacement for \(J_\epsilon\):
\[
 \boxed{
 \begin{array}{c|l}
    L&1\\
    Q&1+\mathbf1_{\,x\in(2,3]\ \cup\ (9/2,11/2]\ \cup\ (17/2,10]}\\
    S&1-\mathbf1_{\,x\in(3/2,17/10]} .
 \end{array}}                                                    \tag{5}
\]
Formula (1) holds with these replacements. The group is the full wreath product exactly for **unequal** answers on the two signs. If instead \(\eta=0\bmod2P\), the input has an even further stretch and zero total by the uniform theorem for multiples of six. Thus these rules treat **all E6 inputs with shifted labels divisible by three**. They concern the original map. No assertion here extends the parity tests to the additional affine walls for division by a shifted trace.

### Sorting the radial terms

For either sign use (2). Relative to one minuscule weight the other 26 have pairings \(1/3,-2/3\). For example the neighboring weight obtained at the omitted simple reflection has pairing \(1/3\) and projects to a spin weight. The opposite extremum \(-\omega_6\) has pairing \(-2/3\) with \(\omega_1\) and projects to a vector weight. Their \(W(D_5)\)-orbits already supply 16 and 10, respectively. This proves the counts in (4). To see the frequency patterns apply the same projection after carrying \(\mu\) to \(\omega_1\). The frequency is congruent, modulo twice the Levi weight lattice, to the corresponding projection of \(\mu_0\), namely zero, vector or spin. For the dual calculation use \(w_0\mu_0\) to label the parity class, since negation has no effect modulo two. This gives exactly (4) for the original \(\mu\)'s in both signs. Regularity makes the maximum **within each type** unique since these sets are single Weyl orbits for the stabilizer of \(\mu_0\).

If \(S\) is top, write \(d=d_\epsilon\) and \(k\) for the depth to the first \(Q\) term. We will need
\[
                  k>2d,\qquad H_\epsilon/d>4/3 .               \tag{6}
\]
To verify this let \(z_1>\cdots>z_4>|z_5|\) be the Levi frequencies for the maximum, with \(a=a_\epsilon\). The best spin projection contributes
\[
                   M=(z_1+z_2+z_3+z_4\pm z_5)/2\ge5.
\]
Use the sign selected by the relevant half-spin orbit. The full heights for the best spin and vector terms are respectively \(a/4+M\) and \(-a/2+z_1\), by orthogonal projection. Thus
\[
             d=3a/4-M,\qquad k=3a/2-z_1,\qquad
             k-2d=2M-z_1>0.
\]
Also \(H_\epsilon=4(d+M)/3-8/m>4d/3\), as claimed.

### Two integral angular germs

We work locally with angular **logs**
\[
   a=\log y,\qquad u=\log(-r),\qquad v=\log(-s),\qquad
                        b=u+v,\qquad c=u-v
\]
at the point \(p\) of the odd stretch proof. Thus the actual three angular coordinates \(A,B,C\) differ from \(a,b,c\) by units. Here \(a\) is an angular variable, distinct from \(a_\epsilon\). The letters \(u,v\) are local angular variables. Logs may equivalently be replaced by algebraic local coordinates \((z-1)/(z+1)\) on the positive-sign or sign-corrected letters. Indeed equalities of signed logs up to sign are equalities or inversions of those letters and remain linear in the replacement coordinates, with a common tangent scale. In particular all the local blowups below can use algebraic parameters on an étale neighborhood.

The \(S\) character has **exact** factorization up to a unit
\[
                     (u^2-a^2)^3(v^2-a^2)^3 .                 \tag{7}
\]
All its shifted Levi labels are even. Apply the Weyl stretch product with power two. The powered angular point has all roots equal to one, so the smaller residual is a unit by positivity. Exactly the roots between the two sign blocks give zeros, each a simple log factor.

Every \(Q\) character has the same first homogeneous part up to a nonzero constant:
\[
             P=3a^4-3a^2(u^2+v^2)+u^4+u^2v^2+v^4 .            \tag{8}
\]
Moreover it vanishes to order **at least two along every line**
\[
                          u=\pm a,\qquad v=\pm a .             \tag{9}
\]
Here is a derivation. For a frequency \(z\) with four equal parities put \(x_j=z_j^2\). In the sum determinant of the type-D alternant, the coefficient rows are \(x^h\) at the plus letters and \(\delta x^h\) at the minus letters, where \(\delta_j=(-1)^{z_j}\). Remove the common sign so \(\delta\) differs from one at a single column. A nonzero determinant must therefore use at least four distinct exponents \(h\), with at most one repetition. Within each cluster the exponents are distinct. The least possible sum is six, for the list \(0,0,1,2,3\). The two zeros lie in opposite clusters. Put \(l=1,2,3\) for the nonzero exponent in the minus cluster. Subtracting the ordinary zero row from the signed zero row leaves just the exceptional column. The four-column Vandermonde on the other columns is nonzero. All three coefficients agree up to the alternating sign from moving exponent \(l\) to its place. The Taylor factorial products are the same. After dividing out the two within-cluster Vandermondes the angular alternants on the plus triple give respectively \(3a^4,3a^2,1\). On the minus pair they give respectively \(1,u^2+v^2,u^4+u^2v^2+v^4\). The determinant with differences starts in degree at least \(1+3+5+1+3=13\), above the sum determinant's degree twelve. Removing the degree-eight denominator gives (8).

To verify the line assertion, work at a generic point of (9) with \(a\ne0\). Invert individual letters for the purpose of each determinant, multiplying entire rows by signs as needed. All five displacements now have the same magnitude with the same chosen sign. If \(R(t)\) is the row function at a plus letter, the corresponding minus-letter row is \(R(t)\delta\), also for the difference determinant. After confluent division within the triple and the pair we have rows of derivative orders \(0,1,2\) and \(0,1\) respectively. Replacing the signed rows by ordinary ones changes rank by at most one. Thus the matrix is singular. For first derivatives of these confluent quotients it suffices to translate each cluster as a whole, by symmetry within it. Differentiating rows either repeats a row or replaces the last derivative order of a cluster by the next. In the latter case the ordinary rows still involve at most three different orders, so all first derivatives vanish too. The similarly divided denominator is a unit generically there. This proves (9), also after multiplying by local units. The same vanishing holds for (7).

For the \(L\) terms the half-integer calculation already gives leading
\[
                          c_1 uv+c_2 a^3
\]
for weights \(1/2,1/2,1/3\) on \(u,v,a\), with nonzero coefficients. More precisely these terms have form \(uv\) times a unit plus \(a^3\) times a unit, by the exact parity factors in that calculation. All three types have a restriction to **each** separate \(a,b,c\) axis that is nonzero generically at radial depth zero when that type is top.

### Computation of the two singular tests

Use the [nearby Euler rule](E6_PIN_NEARBY.md), whose separate proof includes cancellation of mixed terms after summing the lift labels. The free angular subset there will be denoted by \(I'\) to avoid confusion with the type \(S\). The empty subset always contributes \(1\) to \(J_\epsilon\), since all three types vanish at the pinned point. Nonempty subsets use lift bits \(\beta_i\in\{0,1\}\) with weight \((-1)^{\sum\beta_i}\), adding multiplicities \(3\beta_A,\beta_B,\beta_C\) on \(a,b,c\).

If \(L\) is top, the angular family has the relative diagonal initial (3), uniform for \(T\) near zero. Indeed the integer terms have higher weight, and the top spin term is unique. Make the weighted angular blowup with ray \((2,3,3)\) in the full three-variable chart or its analogue on the chosen subset. The diagonal initial cuts every exceptional coordinate torus transversely, uniformly in \(T\), as in the odd stretch proof. Use a regular subdivision. Thus the angular boundary and removed zero set have relative normal crossings. No open radial divisor lies over the pin when \(I'\) is nonempty. This gives \(J_\epsilon=1\).

For \(Q\) or \(S\) top set \(d=d_\epsilon>0\). Separate the residual as \(F+T^d G\), omitting a common unit.
* For \(Q\) top put all integral terms in \(F\), and all half-integral terms on the other side.
* For \(S\) top use just the unique same-parity term as \(F\). Then \(G\) has spin terms and a correction by the quartic terms starting at radial order \(k-d>d\).

Thus \(F\) begins as (8) or (7), respectively. The first angular term of \(G\) is \(uv\) up to a unit, followed in the weighted initial by a nonzero \(a^3\). We apply the relative binomial calculation of the nearby Euler rule. In type \(S\) there are two further corners over
\[
                  a=u=0 \quad\text{or}\quad a=v=0
                                                        \tag{10}
\]
in projective direction, including when \(a\) is set identically zero. There (6) matters. The [separate corner calculation](E6_S_PIN_CORNERS.md) proves that these make zero contribution. Everywhere else the following relative angular calculation applies, with the open angular strata omitting (10).

The table gives all angular divisors required with nonzero Euler weight. Each row records the angular orders **already multiplied** by \(3,1,1\) on \(a,b,c\), restricted to \(I'\) in that order. The triples in the two last columns give \((p,h,\chi)\) for the respective models, with \(p,h\) the orders of \(F,G\), and \(\chi\) the compactly supported Euler number of the open angular section at \(T=0\). A row with two choices of subset is used twice.

| \(I'\) | weighted angular orders \(w\) | \(Q\) top | \(S\) top |
|---|---|---|---|
| \(A\) | \(3\) | \(4,3,1\) | \(12,3,1\) |
| \(B\) or \(C\) | \(1\) | \(4,2,1\) | \(12,2,1\) |
| \(BC\) | \(1,1\) | \(4,2,-6\) | \(12,2,-2\) |
| \(AB\) or \(AC\) | \(3,1\) | \(4,2,-2\) | \(12,2,-2\) |
| \(AB\) or \(AC\) | \(6,3\) | \(8,6,-1\) | \(24,6,-1\) |
| \(ABC\) | \(3,1,1\) | \(4,2,16\) | \(12,2,8\) |
| \(ABC\) | \(6,3,3\) | \(8,6,2\) | \(24,6,2\) |

Here are details of the resolution and these Euler numbers.

1. On the single axes use orders directly. Otherwise first blow up the angular origin along the radial line. On the exceptional projective coordinate torus remove the zeros of the first ordinary homogeneous forms of \(F,G\).
   * In the \(BC\) case for \(Q\), (8) has four distinct projective roots, disjoint from the two roots of \(uv\) and all in the torus. For \(S\) remove just the two directions of \(uv\), treated separately as corners.
   * In either \(AB\) or \(AC\) case the two removed projective torus points are \(u^2=a^2=v^2\). The same two lines remain multiple factors in the actual residual \(F\). For \(S\) this follows from (7). For \(Q\) it follows from (9) and the exact double zeros of (8) restricted to that slice. Thus even after all higher terms, in the blowup chart at each point \(F\) after monomial removal is a power of a smooth local parameter times a unit. The other factor \(G\) there is a unit after monomial removal.
   * In three variables the quartic (8) factors into two nonsingular conics by factoring \(X^2+XY+Y^2\) with \(X=u^2-a^2,\ Y=v^2-a^2\). Their intersections are four transverse points (9), outside the coordinate torus. Each conic loses six distinct points on deleting the coordinate axes, giving Euler number \(-4\). The two lines of \(uv\) have Euler zero on the torus and meet the conics in eight distinct transverse points there. Thus the remaining Euler number is \(16\). For \(S\) the four lines of (7) are pairwise disjoint in the torus and each has Euler number \(-1\). They meet the two \(uv\) lines transversely in a total of four torus points. The remaining Euler number is \(8\).
2. At the projective directions (9) in three variables the two branches of \(F\) and one angular coordinate line meet with distinct tangents. For (8), this follows by using \(X,Y\) as local coordinates. The line has \(X=Y\). For (7), use the same coordinates. These crossings persist along the entire corresponding radial and angular-radius parameters. Indeed all terms of \(F\) vanish at least doubly along the center by (9) in the quartic case. In its blowup the two distinct initial tangent directions persist and stay away from the third. For (7) use its exact factors with multiplicities. Blowing up along these lines gives relative crossings and introduces no new angular divisor centered over the angular origin. Every such new divisor maps along a line and meets the old exceptional section over the origin. The spin side is nonvanishing in the direction chart after removing its radial-independent angular order.
3. Apart from (10) in type \(S\), the only further resolution is at the \(a\)-axis when another letter is present. All the other projective intersections, including deleted coordinate points, are transverse wherever zeros occur, as seen from (7), (8) and \(uv\). At the \(a\)-axis the transform of \(F\) after monomial removal is a unit. Use \(a=z,\ b=zB',\ c=zC'\), omitting absent letters. The transform of \(G\) after removing \(z^2\) has first weighted terms
   \[
                        B'^2-C'^2+\kappa z,\qquad \kappa\ne0
   \]
   up to units, for weights \(1,1,2\) on \(B',C',z\). This is uniform near \(T=0\), including the higher quartic terms, which after division are divisible by \(z^2\). Use this weighted blowup and regularize. As for the diagonal model, the leading hypersurface is transverse to the coordinate strata and further subdivisions have zero open Euler weights on new angular divisors. With one primed variable the exceptional torus loses one point, giving \(-1\). With two, use coordinates \(B'/C',z/C'^2\) on the weighted projective torus. The removed locus is a one-torus minus two points, so the remaining Euler number is \(2\). This gives exactly the extra rows with first entry six in \(w\).
4. In these charts the modifications over ordinary angular punctured points are unnecessary. All centers used above are on the removed coordinate boundary, including the three-variable multiple points which lie on a coordinate line. Strict zero sections and all their intersections are relative once the indicated charts are resolved. For the auxiliary pieces where just \(F\) or just \(G\) vanishes, intersections with the fiber over the pin therefore require an angular boundary as well as \(T=0\). In one angular variable neither vanishes in the punctured product nearby after monomial removal. Thus the hypotheses of the relative binomial rule hold off the separately treated corners.

Each row contributes the finite sum
\[
       -(p-h)\chi\sum_{\beta\in\{0,1\}^{|I'|}}
                  (-1)^{\sum\beta_i}
                       \mathbf1_{\,x\le (p+w\cdot\beta)/(p-h)} .
                                                               \tag{11}
\]
Add the empty-subset value one. For clarity, the nonzero coefficients modulo three of indicators \(\mathbf1_{x\le t}\) after collecting rows are as follows.

| top | \(t\) in increasing order | coefficients in the same order |
|---|---|---|
| \(Q\) | \(2,3,9/2,11/2,17/2,10\) | \(-1,1,-1,1,-1,1\) |
| \(S\) | \(6/5,13/10,3/2,17/10\) | \(-1,1,1,-1\) |

In the second line the first two indicators vanish by (6). This proves (5), hence the claimed comparison by the nearby Euler rule.


## Reproduction and scope

For the [short 27-number implementation](E6_HEIGHT_RULE.md), take \(m=3\), apply the congruence for multiples of six when \(\eta\) is even, and otherwise use (1), (5) with the appropriate parity class. Multiplying all heights and depths by three preserves all the comparisons. In particular no assumption of primitivity of \(\eta\) has been made in this proof.

The [direct verifier](tools/check_e6_parity_chambers.py) forms the projected frequencies across all nonzero parity classes, checks the quartic using Taylor determinants with the triple confluence already imposed, and tests the threshold arithmetic at and between its breakpoints. As a separate control on the angular Euler counts it enumerates the coordinate complements over small splitting fields. In the split cases used there these line-and-conic counts are polynomials in field size of degree at most two, by inclusion-exclusion. The conics have rational points and count like projective lines. Evaluation of the same polynomials at one gives the complex Euler counts. This controls those small arrangements only.

~~~sh
python tools/check_e6_parity_chambers.py
~~~

These calculations use the full characteristic-zero arguments for angular transversality, Euler contributions and comparison with actual rotation totals. They give no general parity-only decision when the shifted labels are not all multiples of three.
