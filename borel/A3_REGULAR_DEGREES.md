# A closed degree and lift formula for every \(\mathrm{SL}_4\) highest weight

We compute the [isolated-facet polar invariants](ISOLATED_FACET_POLAR_FORMULA.md) in type \(A_3\), including which orientations contribute to a central lift total. Everything here applies to every nonzero dominant weight, allowing zero Dynkin labels. For strictly positive labels combine this with the [regular monodromy theorem](A3_REGULAR_MONODROMY.md) to get the whole group. We use the Weyl character formula, the elementary description of permutahedron faces and the project polar theorem. The explicit counts here are project deductions.

## Formulas

Write the ordinary Dynkin labels \(a,b,c\) and the shifted labels
\[
       A=a+1,\qquad B=b+1,\qquad C=c+1.
\]
Set
\[
 w=a+2b+3c,\quad q=4/\gcd(4,w),\quad
 H_3=w/4,\quad H_1=(3a+2b+c)/4,\quad H_2=(a+2b+c)/2.
\]
These \(H_i\) are heights on the original fundamental coweights. We tabulate **orders** \(L\) with their multiplicities \(n_L\), allowing the same order to occur in different rows. At node \(i\) form
\[
        D_i=\sum n_L\min(L,H_i),\qquad
        E_i=\sum_{L\ge H_i} n_L .
\]
Equality belongs in the second sum. Each \(E_i\) counts high polar roots in root-angular coordinates. \(D_i\) is a rationally scaled loss. The effective lattice is accounted for below.

Put \(g=\gcd(A,B)\), \(f=\gcd(B,C)\), \(t=\gcd(A,B,C)\). Define
\[
       l=3(A+B-2g+1),\qquad
       T=4(t-1)(t-2)+6(t-1)(g-t).
\]

**Node 3** (a small singleton compared to the other three letters).

| \(L\) | multiplicity |
|---|---:|
| \(C\) | \(l(g-t)\) |
| \(3C/2\) | \(4(g-1)(g-2)-T\) |
| \(\infty\) | \(l(t-1)+T\) |

**Node 1** uses the same table after reversing \(A,B,C\), including recomputing \(g,l,T\).

**Node 2** (two pairs).

| \(L\) | multiplicity |
|---|---:|
| \(B\) | \((A-g)(C-f)\) |
| \(B+C\) | \((g-t)(C-f)\) |
| \(B+A\) | \((A-g)(f-t)\) |
| \(A+B+C\) | \((g-t)(f-t)\) |
| \(\infty\) | \((A-1)(C-1)-(A-t)(C-t)\) |

With \(U(p,r)=p^2+4pr+r^2\), the effective degree is
\[
 \boxed{\displaystyle
 m=q\left[
 4\big(H_3 U(a,b)-D_3\big)+4\big(H_1 U(c,b)-D_1\big)
 +6\big(2ac H_2-D_2\big)\right].}                         \tag{1}
\]
The degree on the simply connected torus is \(4m/q\). The affine torus gradient is finite exactly when all three \(E_i\) vanish. For each \(E_i>0\) the nonproper locus includes the hyperplanes orthogonal to its Weyl orbit of normals. The union so obtained is the whole locus.

Here is the ordered **translation total subgroup** on simply connected lifts, in the sense of the polar theorem. The kernel is cyclic of order \(4/q\). Pairing by central twisted inversion occurs precisely for \(a=c,\ b\) odd.

* For \(q=4\) there is no kernel.
* For \(q=2\) the total is zero, except in the paired case with **all three ordinary labels odd**, when the full order-two translation total occurs. The inversion total in the paired convention is always zero.
* For \(q=1\) the total is generated in \(\mathbb Z/4\) by \(E_3-E_1\). This number is even. It can be two modulo four. For example at \((a,b,c)=(1,1,3)\) we get \(E_3=3,E_1=9\) and \(m=194\).

These are totals for the indicated translations and pairing. Singular highest weights may have other deck operations or different ramification. This result does not infer a full group for all singular labels.

## Why these normalizations work

In the permutahedron of the weight, a facet maximizes a sum on a proper coordinate subset. Indeed maximizing a general linear functional first sorts its equal-level blocks. The resulting face dimension is at most four minus the number of blocks. Equality in dimension two requires two blocks. On each block the face is a smaller permutahedron on the assigned consecutive parts. Thus the end faces have root-lattice normalized areas \(U(a,b),U(c,b)\), by the six vertices of the three-letter permutahedron (equivalently the Minkowski sum of the scaled fundamental triangles). The middle face is the rectangle of normalized area \(2ac\). The orbit sizes are \(4,4,6\). An area zero indicates an absent facet. Its entire corresponding multiplicity table also vanishes.

The effective character lattice has index \(q\) over the root lattice. If \(s_i\) is the reduced denominator of \(H_i\), the effective primitive normal is \(s_i\omega_i^\vee\) and the angular lattice has index \(q/s_i\) over the corresponding root-angular lattice. These follow by evaluating \(Q+\mathbb Z\lambda\) on \(\omega_i^\vee\). Thus orders in each row and the height are multiplied by \(s_i\) and every angular point occurs \(q/s_i\) times. The loss per facet is \(qD_i\), and the effective high count is \((q/s_i)E_i\). Summing normalized pyramids and subtracting the losses gives (1).

For clarity, the radial variables below measure order on the fundamental coweights, even if a ramified coordinate is required before taking the gradient. Ratios of letters are genuine root characters. One may fix local roots of the unit angular coordinates and lift the primitive radial loop after \(s_i\) turns. Keeping the angular ratios fixed gives an integral splitting on that local cover, since the primitive radial cocharacter is precisely \(s_i\omega_i^\vee\). The removed determinant power contributes its radial height and an analytic angular unit. In particular none of the computations requires ignoring an arbitrary additive term in the potential.

## A local observation and the determinant used below

For a node, a germ of the form
\[
 U(s,X,Y)\big(L_1(s,X,Y)L_2(s,X,Y)+s^d V(s,X,Y)\big)
\]
with units \(U,V\) and independent smooth angular parameters \(L_1,L_2\) vanishing at the central point has one polar value of order \(d>0\). In the moving coordinates \(L_1,L_2\), the critical point lies at \(O(s^d)\) by its invertible Hessian. The value therefore starts with the nonzero constant of \(UV\) times \(s^d\). If only the product is present the value vanishes identically. This argument includes the effect of an arbitrary angular unit.

On four letters \(z_i\), the character is
\[
  (\prod_i z_i)^{-w/4}\,
   \frac{\det(z_i^{A+B+C},z_i^{B+C},z_i^C,1)}
        {\prod_{i<j}(z_i-z_j)}.                              \tag{2}
\]
Use local lifts of determinant powers. The two types of expansion of (2) give the tables.

## End face

Use letters \(1,x,y,s\), with \(s\to0\). Remove \(s^{-H_3}\). The initial face up to units is the alternating determinant on the first three letters with exponents \(A+B,B,0\), divided by their Vandermonde.

### List of singularities

Factor the determinant quotient into
\[
 \prod_{i<j\le3}\frac{z_i^g-z_j^g}{z_i-z_j}
\]
times the analogous quotient on powered letters with coprime shifted labels \(A/g,B/g\), called the last factor. This last factor is smooth on its zero set by the [rank-two alternant proof](FACE_NONDEGENERACY_CLASSIFICATION.md). Each displayed pair factor is a disjoint collection of simple translated lines on the root-angular torus.

* If all three powered letters agree, the last factor does not vanish. Exactly two equal original letters give a node, represented by \(1,1,\zeta\) with \(1\ne\zeta\in\mu_g\), in three positions. Three distinct original letters give an ordinary triple, with all three lines present. All three equal give no zero.
* If only two powered letters agree, at most one pair factor vanishes. Normalize that pair to \(1,\zeta\), \(1\ne\zeta\in\mu_g\), fixing its index order to count each point once. Evaluating the last factor by confluent rows, its zero condition on the remaining letter \(r\notin\mu_g\) is
\[
             B r^{A+B}-(A+B)r^B+A=0.
\]
Indeed the vanishing tests whether the remaining point is on the tangent line at one to the powered monomial curve. The roots at \(\mu_g\) are exactly double. All other roots are simple by direct differentiation, none zero. Thus there are \(A+B-2g\) transverse intersections for each pair and each \(\zeta\).

This exhausts the list. There are \(l\) nodes per nontrivial choice of \(\zeta\), counting also the three repeated-letter positions. The triples number \((g-1)(g-2)\) since the first letter is fixed to one and the others ordered.

### Nodal orders

If \(\zeta^C=1\), the offending translated equality of two rows in (2) persists at every \(s\). In the repeated-letter configuration use one of the two pairs involving the distinct third letter, whose ratio is \(\zeta\) or its inverse. The line still divides the determinant quotient since it is a nontrivial translated equality. The other local factor has independent derivative at the node and hence meets it persistently. The critical value is zero.

Otherwise the term at order \(s^C\) is nonzero at the node, and there are no earlier perturbations other than a common unit. In fact expansion on the fourth row gives at that order the first-three alternant with exponents \(A+B,B,-C\), again up to units and the angular Vandermonde. At the transverse pair \(1,\zeta,r\) its determinant is proportional to \((\zeta^{-C}-1)r^B(r^A-1)\). If \(r^A=1\), the preceding trinomial implies \(r^B=1\) as well, excluded. At a repeated-letter node \(1,1,\zeta\), use the derivative row before dividing. The resulting test is a nonzero multiple of \(A(\zeta^{-C}-1)\). The nodal observation gives exact order \(C\). This leaves \(l(t-1)\) persistent nodes and \(l(g-t)\) of finite order.

### Triple orders

Let \(\xi_1=1,\xi_2,\xi_3\) be the three distinct \(g\)-th roots. If all three \(C\)-th powers agree, all three translated lines persist. Their product times a unit has the sole nearby critical point at the triple with multiplicity four and zero value. Indeed the two leading derivatives are quadrics without common projective root. Their local length four stays entirely there.

Otherwise use logarithmic displacements \(X,Y\) of the second and third letters. The top angular determinant has leading cubic proportional to \(XY(Y-X)\). The coefficient at \(s^C\) just used has linear term proportional to
\[
              (\xi_3^{-C}-1)X-(\xi_2^{-C}-1)Y.
\]
All later numerator minors have zero constant term at this triple, since at least two columns from the first three exponents remain and these give the same values there. Consequently under \((X,Y)=s^{C/2}(U,V)\), dividing by \(s^{3C/2}\) gives a regular germ with initial polynomial, up to a nonzero scalar,
\[
                  P(U,V)=UV(V-U)+\ell(U,V),
\]
where \(\ell\) is a nonzero multiple of that linear form. This scaling also accounts for all angular units multiplying the original expression. The initial derivatives are two quadrics with no common point at infinity, hence have four affine solutions counted with multiplicities. No other scaling is missed. The original critical scheme has length four in the special fiber, and the scaled equations lift flatly at each isolated limiting solution by the same complete-intersection argument as the polar formula. Alternatively a displacement larger than this scale would require a nonzero common zero of the two leading derivatives of the cubic.

A critical point of \(P\) has zero value only if both the cubic and the linear term vanish, by Euler. The origin is not critical. Thus when the three \(C\)-th powers are distinct, every polar value has order \(3C/2\), including the case of a repeated limiting critical root. When exactly two powers agree, \(\ell\) is proportional to the corresponding line among \(U,V,V-U\). On that line the residual conic has two simple transverse intersections, since it restricts to a nonzero multiple of a square plus a nonzero constant. These are the two simple critical points with zero value. The same translated line divides the full germ for all \(s\), so the two transverse intersections lift with **identically zero** values. The two remaining polar values have order \(3C/2\).

Of the triples, \((t-1)(t-2)\) have all powers equal and \(3(t-1)(g-t)\) have exactly two equal. Their respective contributions four and two give \(T\), as asserted.

## Middle face

Use \(1,x,s,sy\) and remove \(s^{-H_2}\). The singularities are the transverse nodes
\[
       (x,y)=(\eta,\xi),\qquad
       1\ne\eta\in\mu_A,\quad 1\ne\xi\in\mu_C .
\]
Thus all angular Vandermonde denominators are units here. Write \(U_d=1-x^d,\ V_d=1-y^d\). Expansion by pairs in (2) leaves, up to a common unit, the following exact polynomial.
\[
\begin{aligned}
 &x^{B+C}U_A V_C
 -s^B x^C U_{A+B} V_{B+C}
 +s^{A+B}x^C U_B V_{A+B+C}\\
 &\quad+s^{B+C} U_{A+B+C}y^C V_B
 -s^{A+B+C} U_{B+C} y^C V_{A+B}
 +s^{A+2B+C} U_C y^{B+C} V_A .
\end{aligned}
\]

If either letter is a common \(A,B,C\)-th root, its translated line divides every term. The node persists with value zero. Assume henceforth neither is common.

* When neither \(B\)-th power is one, the order-\(B\) term is already nonzero at the point. This gives order \(B\).
* If \(\eta^B=1\) but \(\xi^B\ne1\), all terms of order strictly below \(B+C\) have the first line \(x=\eta\) as a factor. The coefficient at order \(B+C\) is nonzero at the point, even if the term at \(A+B\) occurs there too. Thus the nodal observation gives \(B+C\). Reversal gives the other one-sided case.
* If both \(B\)-th powers are one, use \(X=x-\eta,\ Y=y-\xi\). The expression has form
\[
     UXY+s^{A+B}XV+s^{B+C}YW+s^{A+B+C}H,
\]
where \(U,H\) are units. Completing the product absorbs the two one-sided terms, adding a correction only at order \(A+2B+C\). The nodal observation gives \(A+B+C\).

Counting the roots in the corresponding intersections of cyclic groups gives exactly the middle table.

## Lift arithmetic

The polar theorem counts the total character valuation from each orientation. In simply connected lift coordinates the oriented contribution for node \(i\) is
\[
             -s_i\omega_i^\vee\,(q/s_i) E_i
                =-q E_i\omega_i^\vee\pmod{Q^\vee}.
\]
Use the center index convention \(\omega_i^\vee\mapsto i\) in \(\mathbb Z/4\). In the unpaired setting add opposite orientations. At the middle wall they cancel by Weyl conjugacy. The ends therefore generate the subgroup given by \(q(E_3-E_1)\) up to sign. In the paired setting take just one orientation. Here \(q=2\), the middle contribution vanishes, and inversion total is excluded by the polar theorem.

When \(q\le2\), \(A,C\) have the same parity. The triple contributions to \(E_3\) are even. The remaining parity is that of \(l(g-1)\) or \(l(t-1)\), according as \(C\ge H_3\) or not. Either is odd precisely when \(A,B,C\) are all even. The reversed end has the same parity. This proves all lift statements.

For the regular case I also checked the limiting normal comparison in the [monodromy proof](A3_REGULAR_MONODROMY.md). At a node the limiting Hessian has invertible angular block. At a triple its cubic tensor contracts invertibly with every nonisotropic real angular direction. When a linear perturbation is present, an angular displacement of order at least its radial exponent gives a leading target in the direction of that linear form, excluded by the phase test there. A displacement of smaller order has leading Hessian given solely by the cubic. Higher minors cannot supply a constant angular term, as checked above. This is compatible with having *both* finite-order and persistent polar values at the same triple. No reflection return introduces an escape translation in that comparison since every normal has only two coordinate levels.

## Independent checks

Run the [checker](tools/audit_a3_regular.py) from this directory.

~~~sh
sage -python tools/audit_a3_regular.py
sage -python tools/audit_a3_regular.py 1 1 3
~~~

The arguments on the second line are ordinary labels. The script checks degree against direct Laurent gradient ideals in the actual effective lattice at nine specializations over a prime field. It independently checks local polar lengths by **local** standard bases of the full Schur polynomial on translated coordinates over a second prime field. More precisely, it squares the radial parameter, imposes the two angular derivatives including the determinant normalization, and tests the order of the critical norm cut at two consecutive auxiliary integer thresholds. At cutoff \(N\) the predicted length is \(\sum_j\min(2L_j,N)\) at a general coefficient of the added radial power. The tests include the mixed triple, a repeated-letter node, an extra trinomial root, and the case where both middle \(B\)-th powers are one but neither line persists. Neither finite-field check is used to deduce the result in other ranks or characteristics. An independent characteristic-zero check of (1) uses the [alcove count](RHO_ESCAPE_AUDIT.md) on the first fourteen uniform labels.
