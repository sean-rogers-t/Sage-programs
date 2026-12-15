# All degrees and polar orders in types \(B_3,C_3\)

We compute the [isolated-facet formula](ISOLATED_FACET_POLAR_FORMULA.md) for every nontrivial dominant integral weight of the simply connected group. The answer below uses only integer arithmetic, gcds and at worst pairs of roots of unity tested by congruences. It gives the generic degree, all nonproper walls, and the remaining translation or inversion totals. The order counts include nonordinary polar *values* even where the leading singularity has distinct tangent lines.

These are project deductions. For strictly positive labels see the [fold comparison](BC3_REGULAR_SEPARATION.md), whose angular arguments are also checked below. Degree and lift totals alone do not imply the full group, particularly for singular labels.

## Input and assembly

Let \(a,b,c\) be ordinary Dynkin labels. Put
\[
   A=a+1,\quad B=b+1,\quad
   L_0=\begin{cases}1&B_3,\\2&C_3,\end{cases}
   \qquad L=L_0(c+1).
\]
Here the scalar \(B\) is a shifted label in either family. Use orthogonal coordinates
\[
   \lambda=(p,q_0,r),\quad r=L_0 c/2,\quad q_0=b+r,\quad p=a+q_0.
\]
The three shifted frequencies are
\[
  K=k+A,\quad k=l+B,\quad l=L/2 .
\]
Write \(q\) for the order of \(\lambda\) modulo the root lattice. This is two for odd \(c\) in B, respectively odd \(a+c\) in C, and one otherwise.

Use the following three lists of polar orders \(u\) with multiplicities, specified below. At node \(i\) write \(D_i\) for the sum of \(\min(H_i,u)\) and \(E_i\) for the number \(u\ge H_i\), retaining all multiplicities. An infinite order means an identically zero critical value.

| node and normal in vector coordinates | orbit | \(H_i\) | \(V_i\), normalized angular area |
|---|---:|---:|---:|
| 1, \((1,0,0)\) | 6 | \(p\) | \(8q_0^2-4b^2\) |
| 2, \((1,1,0)\) | 12 | \(p+q_0\) | \(4ar\) |
| 3, \((1,1,1)\) | 8 | \(p+q_0+r\) | \(a^2+4ab+b^2\) |

Then
\[
 \boxed{\displaystyle
 m=\frac{q}{L_0}
     \big[6(H_1V_1-D_1)+12(H_2V_2-D_2)+8(H_3V_3-D_3)\big].}
\]
This is the **effective** degree. Multiply by \(2/q\) for the simply connected degree. The nonproper locus is the union of hyperplanes perpendicular to normals in the displayed orbits with \(E_i>0\). In particular the affine map is finite exactly when every \(E_i=0\).

All heights, areas and angular counts in the table are deliberately computed in the **vector lattice** \(\mathbb Z^3\). The effective character lattice has reciprocal covolume \(q/L_0\) in these coordinates. This factor applies to every area times height and every total polar loss. Indeed on enlarging the character lattice, primitive radial orders multiply by the radial index, while angular counts multiply by the angular index. Their product is the lattice index. This comparison also works in reverse using a common lattice cover. It does not require that every individual exponent be a vector-lattice character. Fractional powers in local charts are taken on finite covers with the indicated order convention.

The normals exhaust the possible facet directions, by moving a supporting vector into the dominant chamber. To have a two-dimensional extremal Levi face one must omit just one node. The first face polygon is the signed permutation hull of \((q_0,r)\), a square with corners removed. The middle one is a rectangle of lattice side lengths \(a,2r\). The last is the three-coordinate permutahedron. This gives the stated normalized areas. A zero area means no such facet, and the corresponding list below is empty.

## Node 3

Use **exactly the node 3 order table** in the [type A calculation](A3_REGULAR_DEGREES.md), with its three shifted parameters replaced by \(A,B,L\). Use the signed height in the table here.

To verify this, the Weyl numerator has rows in \(t_1,t_2,t_3\) and columns
\[
             S_j(t)=t^j-t^{-j},\qquad j=K,k,l .
\]
The denominator uses the three frequencies of \(\rho\). Take \(t_i=s^{-1}z_i\) with one \(z_i=1\). The angular denominator after removing a monomial is the Vandermonde times a unit. The leading alternant has the same gaps as in type A. Negating the last column frequency gives the sole next numerator term, at order \(2l=L\), with exponents \(A+B,B,-L\) after removing the common \(l\). This gives the identical finite node test. If the root ratio at a node is killed by all \(A,B,L\), then all three signed columns change by the same scalar under that ratio, so the associated line persists. At a triple all signed alternatives have zero constant term, because each column is proportional there to one of just two vectors. The first linear perturbation and the persistent lines are again precisely those in type A. The triple scaling proof there now gives all the orders. Denominator corrections after removing the angular Vandermonde are units near the facet, including at a repeated-letter node after the numerator cancellation.

## Node 2

Put
\[
 g=\gcd(A,B),\quad h=\gcd(2B,L),\quad
 t=\gcd(g,L),\quad u_0=\gcd(h,2A).
\]

| order | multiplicity |
|---|---:|
| \(B\) | \((A-g)(L-h)\) |
| \(B+L\) | \((g-t)(L-h)\) |
| \(B+A\) | \((A-g)(h-u_0)\) |
| \(A+B+L\) | \((g-t)(h-u_0)\) |
| \(\infty\) | \((A-1)(L-L_0)-(A-t)(L-u_0)\) |

Indeed take \(t=(s^{-1},x/s,y)\). The face factors have transverse crossings at
\[
        x\in\mu_A\setminus\{1\},\qquad
        y\in\mu_L\setminus\mu_{L_0},
\]
using \(\mu_n\) for the \(n\)-th roots of unity. These are all singularities. If \(x^B=x^L=1\), its translated line persists. If \(y^{2B}=y^{2A}=1\), the last row vanishes persistently there. These give the infinite orders.

Otherwise the order at the node is
\[
     B+L[x^B=1]+A[y^{2B}=1].
\]
For detail, a pair of signed frequencies \(i,j\) chosen on the first two positions contributes the angular factor \((x^i-x^j)S_{k'}(y)\) up to sign, where \(k'\) is the remaining *unsigned* frequency. Its order is \(K+k-i-j\). The leading pair \((K,k)\) vanishes on both lines. The following four pairs govern the first term nonzero at the node.
\[
 \begin{array}{c|c|c}
 (i,j)&\text{order}&\text{test factor up to units}\\\hline
 (K,l)&B&(x^{A+B}-1)S_k(y)\\
 (k,l)&A+B&(x^B-1)S_K(y)\\
 (K,-l)&B+L&(x^{A+B+L}-1)S_k(y)\\
 (k,-l)&A+B+L&(x^{B+L}-1)S_K(y)
 \end{array}
\]
Any other pair using the last-row frequency \(l\) vanishes on the \(y\)-line. Among these extra terms only \((K,-k)\), at \(2B+L\), can enter before or at \(A+B+L\). The remaining pairs with a negative larger frequency and last row different from \(l\) are later by direct comparison.

If just one bracket in the order formula is true, all terms before the specified order vanish on the corresponding line and the displayed coefficient there is nonzero at the point. With both brackets true the translated local equations \(X=x-x_0,Y=y-y_0\) give an expression
\[
       UXY+s^{A+B}XV+s^{B+L}YW+s^{A+B+L}H
\]
with \(U,H\) units. In particular the possible extra \((K,-k)\) term belongs to the \(Y\) summand. Completing the product leaves the first nonzero constant unchanged. In all three situations, and when neither bracket holds, the local node argument from type A proves the exact orders. This yields the table.

## Node 1

Use vector coordinates \(x,y\) on the angular torus. The following recipe adds orders with the given multiplicities. Tests involving powers of roots of unity may all be performed on integer residues. Define
\[
 \begin{aligned}
 R&=\gcd(L,2B),& Z&=\mu_R,\\
 T&=\{x:x^L=-1,\ x^{2B}=1\},&
 g&=\gcd(L,B),\quad t=\gcd(g,A).
 \end{aligned}
\]
Count **ordered** pairs throughout. Say \(x\) is pinned if \(x^{L_0}=1\), and put
\[
       \delta=[x\ {\rm pinned}]+[y\ {\rm pinned}]
                     +[x=y]+[xy=1].
\]

### Table I. Neither angular sine column vanishes

Put \(n=2(B+L)-3R-|T|\). Add order \(A\) with multiplicity \(2n(g-t)\) and order \(\infty\) with multiplicity \(2n(t-1)\).

Also, for every \(x,y\in T\) with \(x^B=y^B\) and \(\delta=0\), add one order. It is infinite if either \((x/y)^A=1\) or \((xy)^A=1\). Otherwise it is \(A\).

### Table II. Exactly one column vanishes

For every unpinned \(x\in Z\), put \(R_x=\#\{v\in Z:v^B=x^B\}\). Add multiplicity
\(2(2B+L-R-2R_x)\), at order \(\infty\) if \(x^{2A}=1\) and at order \(A\) otherwise. The factor two includes exchanging positions.

### Table III. Both columns vanish

Run over \(x,y\in Z\), putting \(u=x^A,\ v=y^A\).

* If \(x^B\ne y^B\), use the pair only for \(\delta=0\). Add one order, infinite if \(u^2=1\) or \(v^2=1\), otherwise \(2A\).
* For \(x^B=y^B\) skip \(\delta\ge3\). If \(u^2=v^2=1\) and \(u=v\), add \((3-\delta)^2\) infinite orders. If \(u^2=v^2=1\) but \(u\ne v\), use the following table.

| \(\delta\) | finite orders | infinite multiplicity |
|---|---|---:|
| 0 | four at \(2A\) | 5 |
| 1 | two at \(3A/2\) | 2 |
| 2 | one at \(A\) | 0 |

It remains to take \(x^B=y^B\) with at least one of \(u^2,v^2\) different from one. Now \(\delta\le1\). If \(\delta=1\), add four orders \(A\). If \(\delta=0\), add six orders \(4A/3\) and three further orders as follows, taking the first applicable row.

| test | each further order |
|---|---:|
| \(u^2=1\), \(v^2=1\), \(u=v\) or \(uv=1\) (any one suffices) | \(\infty\) |
| \(u=-v\) or \(uv=-1\) | \(5A/3\) |
| otherwise | \(4A/3\) |

This finishes the numerical prescription. Enumerating torsion pairs is convenient but unnecessary for very large labels. Each disjoint case is a Boolean combination of monomial equalities on \((\mathbb C^\times)^2\) with constants \(1,-1\), and powers of each letter fixed. Expand inequalities by inclusion-exclusion. In each resulting system compute Smith form on the exponent matrix and transform the signs with its row operations. A nonidentity sign on a zero row means count zero. Otherwise the count is the product of the two nonzero Smith factors by surjectivity of complex power maps. Thus the number of integer matrix reductions can be bounded independently of the labels.

## Proof of the axis tables

In this proof a column is the pair \((S_k(x),S_l(x))\) at one angular point, transposing the earlier determinant convention. Its common zero set is exactly \(Z\). Squared powers and determinant vanishing do not depend on choices of local square roots. The angular numerator is the determinant \(D_{kl}\) of these two columns, and the angular denominator is a unit times \(\delta\) distinct linear forms in centered logarithms. In the full scaled character at \(t_1=s^{-1}\) the numerator is
\[
     (1-s^{2K})D_{kl}
       -s^A(1-s^{2k})D_{Kl}
       +s^{A+B}(1-s^{2l})D_{Kk}.
\]
After removal of the radial monomial the denominator is the same angular denominator times a unit. Thus only the three indicated minors matter, including where one must divide by one or more angular lines.

### Stationary columns

With neither column zero, a singularity before division needs the two projective ratios \(R_*(x)=S_k(x)/S_l(x)\) to agree and be stationary. Neither zero nor infinity can be stationary there by simplicity of the individual sine zeroes. Use angles \(x=\exp(iX)\) and similarly for \(y\), allowing complex angles. At a stationary point with nonzero finite ratio the second derivative is \(-(k^2-l^2)R_*\ne0\). Thus the singularity is a node, and after division it remains singular only at \(\delta=0\).

Stationarity and ratio \(r_*\) imply
\[
 \sin(kX)=r_*\sin(lX),\qquad
 k\cos(kX)=r_*l\cos(lX).
\]
Consequently \(\sin^2(lX)\) is determined by \(r_*^2\), by eliminating the two cosine squares using the sine-square identity. At the second point both sines therefore change by one common sign, and both cosines by another common sign. This remains true when both cosines vanish. Exponentiating gives precisely
\[
                     y=\eta x\quad\text{or}\quad y=\eta/x,
                     \qquad \eta\in\mu_g .
\]
Conversely these transformations preserve stationarity and equality of the ratios.

Here is a count including the exceptional overlap of those alternatives. The angular Wronskian equation is
\[
          B\sin((B+L)X)=(B+L)\sin(BX).
\]
It has \(2(B+L)\) nonzero roots with multiplicity in \(x\). The roots in \(Z\) are exactly triple, by the sine expansion. All other roots are simple by the ratio test above. Among these other roots the torsion ones are precisely \(T\), where both cosines vanish. Indeed, on a root of unity, if the two sines in the Wronskian equation are nonzero then the absolute ratio of the larger to the smaller is \((B+L)/B=p'/q'>1\) in lowest terms. Twice \(i\) times the larger sine is divisible by \(p'\) as an algebraic integer, by Bézout. Every conjugate has absolute value at most two. The field norm forces \(p'\le2\), hence the ratio must be two. But \(\sin(2z)=2\sin z\) would then force zero. Thus both Wronskian sines vanish. Outside \(Z\), this means exactly \(x^{2B}=1,\ x^L=-1\).

For each nontorsion stationary \(x\) the two alternatives for \(y\) are disjoint. Each excludes just \(\eta=1\) to avoid denominator cancellation. When \(\eta^A=1\), the translated proportionality persists for the full numerator, so the line meets the residual local factor persistently. Otherwise invert \(y\) if needed and take \(y=\eta x\). The next minor \(D_{Kl}\) is nonzero unless \(x^{2K}=-\eta^{-A}\), excluded by nontorsion. Thus each remaining node has order \(A\).

For \(x\in T\), all candidates are exactly the \(y\in T\) with \(x^B=y^B\), testing \(\delta=0\) separately. Indeed the ratio there is \(x^B\). Both \(\eta=y/x\) and \(\eta'=xy\) lie in \(\mu_g\). The additional possibility \(x^{2K}=-\eta^{-A}\) is now precisely \((\eta')^A=1\), again giving a persistent line. This proves Table I.

### Vanishing of one column

At \(x\in Z\), the first derivative column has projective ratio \((k/l)x^B\). With the other column nonzero, a singularity requires that ratio at \(y\). It cannot be stationary. Indeed the two sine and cosine identities just used would then imply both sines zero at \(y\). So the mixed derivative is nonzero, the coordinate line is a factor, and this is a node before division. An unpinned \(x\) suffices to avoid division here. The equation \(S_k-(k/l)x^B S_l=0\) has \(2k=2B+L\) roots in the vector coordinate after removing a monomial. At the common zeroes it has multiplicity three for matching sign, otherwise one. This gives the stated count. The full \(K\)-column sine vanishes at \(x\) precisely for \(x^{2A}=1\), hence either a persistent line or a nonzero order-\(A\) constant in the next minor. This proves Table II.

### Both columns zero

Use centered logarithms \(X,Y\) hereafter. When \(x^B\ne y^B\), the two first derivative columns are independent. Hence the leading term is a nonzero multiple of \(XY\), giving a node only if no division occurs. If either corresponding \(K\)-sine is zero, that coordinate line persists. Otherwise the first perturbation at order \(A\) is a linear form with both coefficients nonzero. There is no angular constant at any order. Scaling displacements by \(s^A\) reduces to \(XY+\alpha X+\beta Y\) up to nonzero scalars. Its unique critical point has nonzero value, giving order \(2A\).

Suppose now \(x^B=y^B\). The angular determinant is divisible by
\[
                            P=XY(X^2-Y^2).
\]
This follows by oddness on both displacements and row proportionality at \(X=\pm Y\), since the first derivative vectors match up to a common scalar and the two frequencies coincide between positions. Its leading coefficient on \(P\) is nonzero by the distinct squared frequencies. Removing the denominator leaves an ordinary \((4-\delta)\)-fold point when \(4-\delta\ge2\). The singular Milnor number is then \((3-\delta)^2\), by the regular sequence of the two homogeneous leading derivatives. Only the specified linear factors can be removed.

When \(u^2=v^2=1\) the new sines also vanish. For equal \(u,v\) the same divisibility by \(P\) holds for both other minors. The residual product of lines times a unit has all critical multiplicity at zero, giving infinite orders. For opposite signs the first perturbation is quadratic, a nonzero multiple of \(XY\), and both coordinate factors persist. Thus any denominator lines are among those two. With no division, scale by \(s^{A/2}\). The initial polynomial is proportional, after adjustment of constants, to
\[
                   XY(X^2-Y^2+\gamma),\qquad\gamma\ne0 .
\]
It has five transverse crossing critical points (including the origin) with zero value. Each persists since both axes persist. The four off-axis critical points have \(X^2=-\gamma/4,\ Y^2=\gamma/4\), with nonzero value and nonzero Hessian determinant \(2\gamma^2\). This gives order \(2A\). Dividing by one axis leaves two persistent crossings and two nonzero critical values at order \(3A/2\) by the same scaling. Dividing by both leaves a node with perturbing constant at order \(A\).

Finally suppose at least one new sine is nonzero. The first perturbation has linear part, up to a nonzero common factor,
\[
         \ell=(u-u^{-1})Y-(v-v^{-1})X.
\]
The other new minor has proportional linear part. Thus at most one line can divide from the denominator. With one division the residual point is a triple. The perturbation has a nonzero constant at order \(A\), so all four critical values have that order. In detail, by the leading binary cubic with no common derivative zero off the origin, any nonzero displacement of a critical point has order at least \(A/2\). Its cubic contribution is strictly higher.

Without division, scale by \(s^{A/3}\). The limiting polynomial after stripping order \(4A/3\) is \(P+\gamma\ell\), \(\gamma\ne0\), up to scalar. The two highest derivative forms have no common projective zero. Thus all nine critical points with multiplicity are accounted for by the affine limiting equations, using flatness at each isolated root. This same justification applies to the earlier scaled polynomials. A zero critical value in the limit forces \(P=\ell=0\) by Euler. The origin is not critical. So either there are none or \(\ell\) divides \(P\). In that latter case precisely three critical points have limiting value zero. They are the distinct transverse intersections of the line with the residual cubic, since on the line this restricts to a nonzero cube plus a nonzero constant.

For a coordinate line the vanishing persists, since that \(K\)-sine vanishes. For a diagonal or antidiagonal it persists when \(u=v\) or \(uv=1\), respectively, by proportionality of all three columns along the translated equality or inverse equality. If none of these holds, a dividing line requires \(u=-v\) or \(uv=-1\). The linear vanishing is now accidental. For example on \(X=Y\) the two normalized \(K\)-sines agree at the center but their first derivative coefficients differ, since
\[
       u-u^{-1}=v-v^{-1},\qquad u+u^{-1}\ne v+v^{-1}.
\]
Consequently the quadratic term of \(D_{Kl}\) restricts to a **nonzero** multiple of \(X^2\) there. On \(X=-Y\) the argument follows by inverting the second position. This gives order \(5A/3\) at each of the three transverse critical points, with the following precaution if \(B\) is small.

In scaled variables put \(\tau=s^{A/3}\). Before the angular unit, the scaled expression has the form
\[
       \ell\,Q(s,\tau,X,Y)+\tau\,H(s,\tau,X,Y),
\]
where \(Q(0,0,\cdot)\) gives the residual cubic and \(H(0,0,\cdot)\) restricts to the stated nonzero quadratic on the line. Indeed the entire leading minor is divisible by the line. All lower radial terms of angular degree one, including those suppressed only by \(s^B\), are proportional to it as well. All angular terms of degree at least two in the new minors supply a factor \(\tau\) after scaling. Thus these possibly earlier line terms merely move the transverse intersections. One may treat \(s,\tau\) first as independent after extraction because the leading minor uses its homogeneous divisibility by \(P\), and the other minors are divided only by their first displacement power, with the displayed radial coefficients. The node observation, or the implicit function theorem with the additional parameter, gives a value of exact order \(\tau\) times a unit at the moving critical point. Restoring the first \(4A/3\) gives the delayed order claimed in Table III.

For example take B with \((A,B,L)=(1,4,8)\), \(x=\exp(2\pi i/8)\), \(y=\exp(6\pi i/8)\). This pair has no denominator factor. Its nine values split as six of order \(4/3\) and three of order \(5/3\). Inferring persistence just from the initial tangent direction would be wrong.

## Lifts and a check on fold separation

There is no extra ordered total in these types. For \(q=1\) the opposite valuations cancel by inversion and self-duality. For \(q=2\) there is no translation kernel on the simply connected torus and twisted inversion has no divisorial inertia. These statements refer to the indicated translations or pairing. A vector model can have additional symmetries.

On changing the marking, the [signed transfer proofs](SIGNED_TRANSFER_AND_ESCAPE.md) give no enlargement of those totals in C, and the additional inversion sign in B with \(q=2\). For B with \(q=1\), the possible extra spin translation from short reflection return is detected by the parity of the oriented winding sum at the first-coordinate wall, hence by \(E_1\). Here it is always zero. Indeed inversion pairs all axis base points except possible binary ones. In this case \(k,l\) are half-odd-integral. The binary pair \(1,1\) loses all four denominator lines. A mixed pair has only one vanishing column and a denominator line, so cannot survive as a singularity. At \((-1,-1)\) both columns are nonzero and two denominator lines occur, again leaving no singularity. This checks the remaining total without any stable-rank assumption.

I also checked the competing-fold argument for **regular** labels in the [separation note](BC3_REGULAR_SEPARATION.md). The classification above verifies the list of angular singularities used there and the leading perturbations. In particular, at a triple with one denominator line removed and a linear pre-division perturbation, the angular constant at order \(A\) has nonzero radial derivative after restoring the original pole. Its radial exponent in the first vector coordinate is \(k-\rho_1>0\) for regular labels in both families. The angular derivative normal to the denominator line vanishes by reflection invariance on the actual torus. Thus it cannot yield a regular limiting direction when it dominates. At the coincident gradient orders in the undivided linear case, the leading angular Hessian is still the quartic Hessian, with kernel possible only for its two isotropic directions. In the quadratic case the off-origin stationary points are all Morse, including the on-axis intersections. Hence the delayed polar values found above produce no additional fold competitor. I find no gap in that separation argument. It remains distinct from determining the critical determinant's components.

## Reproduction and independent checks

Run the [Sage script](tools/audit_bc3_regular.py) with family and three ordinary labels to evaluate the formula, for example
`sage -python tools/audit_bc3_regular.py B 1 2 3`. Without arguments it runs these checks.

* Thirty-two regular degrees agree with the independent [alcove formula](RHO_ESCAPE_AUDIT.md) for the uniform and dual-scaled families.
* Thirty-two angular counts agree with saturated Tjurina lengths on the square-root torus in characteristic \(1000003\). The characteristic-zero local forms here are products of distinct lines up to units and analytic changes, so Tjurina and Milnor lengths agree.
* Ten local tests over \(\mathbb F_{1201}\) use the full translated numerator and denominator. They divide out common angular factors, impose the quotient-rule angular derivatives and a critical-value cutoff, and compute the lengths by ranks of monomial multiples in successive truncated local rings. Equality of successive lengths proves stabilization by Nakayama. Two cutoffs detect the delayed order \(5A/3\).
* Six direct fiber lengths on the torus in characteristic \(1000003\) check the effective degree, with both regular and singular labels.

These finite computations test the derivation. They do not establish genericity by specialization.
