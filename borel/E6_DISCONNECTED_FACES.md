# No affine escape over small disconnected faces

## A theorem in all types and its E6 consequence

Take a strictly dominant irreducible character of a complex simple group of rank at least four. Use the usual logarithmic gradient \(F=D\chi_\lambda\), so an invertible target conversion gives the Springer–Cayley problem. Write
\[
 m=\gcd_i(\lambda_i+1),\qquad P_i=(\lambda_i+1)/m,\qquad
 k_{ij}=-\langle\alpha_j,\alpha_i^\vee\rangle P_j
\]
for adjacent nodes \(i,j\). Let \(v\) be a primitive order vector, moved to the chamber in which \(w_i=\langle-\alpha_i,v\rangle\ge0\). Set \(I=\{i:w_i=0\}\). Suppose \(I\) is independent in the Dynkin diagram, \(|I|\le3\), and

1. \(\gcd(P_i,k_{ij})=1\) whenever \(i\in I\) and \(j\) is adjacent to \(i\).
2. If three nodes of \(I\) lie on one path with middle node \(l\), write \(j,k\) for its two neighbors on that path. Assume \(\gcd(k_{lj},k_{lk})=1\).
3. For \(m>1\) leave at least two nodes outside \(I\). This excludes only the possibility in \(D_4\) with all three leaves in \(I\).

Then
\[
                               E_\chi(v)=0 .
\]
Here \(E\) is the oriented sum of source orders over a generic affine hyperplane from the [boundary theorem](BOUNDARY_EULER_ROTATIONS.md). Thus **no escaping inverse over a generic hyperplane has this direction**. The conclusion does not require nonsingular restrictions of the character to faces. It allows any common stretch \(m\), including transformed labels \(P_i=1\). The proof also describes where coprimality is used. Some of those conditions are dispensable when the corresponding zero configurations do not occur.

**Application to E6.** Suppose consecutive reduced labels \(P_i,P_j\) are coprime on every edge and additionally \(\gcd(P_3,P_5)=1\) in Bourbaki order. Every independent set has size at most three. The only independent triple on a path is \(1,4,6\) with neighbors \(3,5\) about its middle. Combining this theorem with [the fixed-torus congruence](FIXED_EULER_ROTATIONS.md) shows that **all additive E6 central transfer tests for these root-lattice weights reduce to four-dimensional tori**. Indeed for each of the five adjacent pairs one can restrict the full character by setting both simple letters equal to one and use the oriented tests there. Conversely any nonzero difference modulo three on a relevant primitive ray there gives that same difference upstairs. Here relevant means outside the original coroot lattice. Both orientations of the same ray are fixed by the same adjacent-pair group, and an opposite chamber merely permutes diagram data. Only finitely many rays can contribute in each restricted calculation. This is a reduction in dimension, with no assertion that the reduced differences vanish.

These are project deductions. The representation-theoretic inputs are the Weyl character formula, simple root strings and the standard reduced-word formula for weight differences. For related path calculations with the Weyl numerator see the [determinant work](STRETCHED_ADE_DETERMINANT.md). The path matrix, critical elimination and three-string estimates below serve a different purpose.

## 1. Necessary orders and the height gap

An escaping divisor of orientation \(v\) gives a Laurent arc at its generic point, allowing residue field extensions. Use \(x_i=t^{-\alpha_i}\). Scale its valuation so that \(\nu x_i=w_i\); all comparisons work equally after clearing denominators. Put
\[
           \lambda=\sum_i a_i\alpha_i,\qquad h=\sum_i a_i w_i>0 .
\]
The scalar \(\chi_\lambda\) is bounded because its differential is a bounded linear combination of logarithmic character differentials. A pole would gain one order under differentiation in a uniformizer. Consequently \(f=t^{-\lambda}\chi_\lambda\) and all its logarithmic derivatives in \(x_i\) have order at least \(h\). The simple roots suffice as rational logarithmic coordinates even if there is an isogeny. This necessary estimate survives changing \(f\) by an analytic unit in the boundary chart or using local smooth coordinates for the unit letters. We use \(O_h\) for terms of order at least \(h\), and \(o_h\) for order strictly greater. Similar little-oh notation relative to other monomials means a strict increase in order.

One further obstruction will be used when \(m>1\). If \(f\) and \(x_j\partial_{x_j} f\) are \(o_h\) for every \(j\notin I\), the corresponding output components tend to zero. With at least two nodes outside \(I\) these simultaneous vanishings cannot hold at the generic point of a single hyperplane. This obstruction too is unaffected by units.

For any internal diagram node \(j\), meaning valency at least two,
\[
                         a_j>\lambda_j+1=mP_j.
                         \tag{1}
\]
Indeed take a connected four-node subtree keeping \(j\) internal. Its underlying simply laced graph is \(A_4\) or \(D_4\). The corresponding row of the inverse simply laced Cartan matrix has diagonal entry greater than one and row sum greater than two. It gives lower bounds for the full inverse entries used to compute \(a_j\). For either transpose convention write the Cartan matrix as \(2I-B\). The nonnegative series \(\tfrac12\sum_{r\ge0}(B/2)^r\) converges by positive definiteness after symmetrizing and the Perron eigenvalue bound. Every walk in the selected simple graph contributes at least as much to the full inverse. Now use \(\lambda_i\ge1\). In particular any product using \(x_j^{mP_j}\) at most once at each of some internal nodes has order **strictly below \(h\)**.

## 2. Separating common stretch factors

Set \(X_i=x_i^m\). Let \(N\) be the normalized Weyl numerator for shifted labels \(P_i\), written in these variables. Thus a term of the alternant for \(\Lambda=\sum_i P_i\omega_i\) has exponent vector \(\Lambda-w\Lambda\) in simple roots. A nonzero exponent at position \(j\) is at least \(P_j\). Indeed act by a reduced word from right to left. Each step adds a positive multiple of its simple root to the accumulated difference. At the first use of a node the increment is its own label plus the preceding neighboring differences times the nonnegative edge coefficients. In particular setting \(X_j=0\) splits the numerator into the product on the diagram with \(j\) deleted. The same identity holds modulo \(X_j^{P_j}\). For a subdiagram we always keep its own labels and normalize its numerator in the same convention.

At the boundary in question only simple roots from \(I\) can give vanishing denominator factors. The normalized character is therefore, up to an analytic unit,
\[
          \prod_{i\in I}\frac{1-x_i^m}{1-x_i}
                         \ \frac{N(X)}{\prod_{i\in I}(1-X_i)}.
                         \tag{2}
\]
The quotient involving \(N\) is regular, by alternation or the ordinary character formula. For \(i\in I\) call a zero of the first product **common**, and call an angular letter with \(X_i^{P_i}=1,\ X_i\ne1\) at the limit **active**. The two are disjoint. Each is simple on its own string. We need at least two zeros among these kinds, since the restricted product and all first derivatives vanish. This already treats \(|I|\le1\).

If there is a common zero and at most one active zero, (2) is a product of separate smooth coordinate factors up to a unit. Indeed the common factors give their own coordinates, and a single active zero of the second factor is simple there. In these coordinates all derivatives with respect to the vanishing factors are \(O_h\), so their product is \(o_h\). At fixed original unit letters an outside log derivative of a smooth factor tends to zero since it contains \(x_j\) with \(j\notin I\). Hence all outside log derivatives are \(o_h\), impossible.

## 3. Two active strings

Let \(i,k\) be the two active nodes. Any third \(l\in I\) is inactive in the second factor, including when it carries a common zero. Strip the first product temporarily. Work with \(N\), dividing by \(1-X_l\) if \(l\) is present. Such division is legitimate also when \(X_l\to1\). Write \(J\) for the positive-order internal nodes on the path from \(i\) to \(k\), in their path order. It is nonempty. Put
\[
                         M=\prod_{j\in J}X_j^{P_j}.
\]
We calculate a critical value in the two active variables. The following assertion allows multiplying the equation by a specified analytic unit and making separate coordinate changes in those two variables.

**Path calculation.** The resulting function \(G\) has a unique nearby simultaneous critical point in its two active coordinates, analytic in the other variables. Its value there is \(R=M H\). At the corner of the positive-order variables, \(H\) is nonzero unless there is a third letter. As a function of an inactive third letter it can have only simple zeros there. At \(X_l=1\) it is nonzero.

Here are the details. If \(j_1,j_s\) are the first and last nodes of \(J\), use the coordinates
\[
 U=\frac{1-X_i^{P_i}}{1-X_i^{P_i+k_{i j_1}}},\qquad
 V=\frac{1-X_k^{P_k}}{1-X_k^{P_k+k_{k j_s}}}.
\]
The denominators are units by the first coprimality hypothesis, since the immediate path neighbors lie outside \(I\). Divide the equation by these same denominators. Its leading part is \(U V\) times a unit independent of \(U,V\). This gives the critical point by the implicit function theorem. Modulo each \(X_j^{P_j}\), \(j\in J\), the numerator factors on separating the path. Its critical value is then zero, since the two simple factors live on opposite sides and have a simultaneous zero. The same reasoning applies after division by \(1-X_l\) in the component containing \(l\). Thus \(M\mid R\).

It remains to read exactly the coefficient of \(M\), specializing other positive-order variables to zero and working modulo \(X_j^{P_j+1}\) on \(J\). Selected nodes \(j\) with exponent \(P_j\) form an independent subset. The first-use bound above shows that each was used once and before all its neighbors in the reflection action. The remaining positions used are a subset of \(I\). They may be taken last since nonadjacent reflections commute. Conversely these choices give distinct terms, by the supports of the differences. Summing over the letters of \(I\) gives a two-state path expansion, with state \(a=0,1\) recording exclusion or inclusion of node \(j\).

* At \(j\) use the diagonal weights \(1,-X_j^{P_j}\).
* For consecutive nodes in \(J\) joined by an edge, insert \(\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\) between the diagonal matrices.
* If \(l\) is off the path it can be adjacent to at most one \(j\) there. Its scalar contribution in state \(a\) is
  \[
                (1-X_l^{P_l+a k_{lj}})/(1-X_l).
  \]
  With no such neighbor use only the state-zero scalar. The latter is a unit by inactivity.
* If instead \(l\) lies between \(j,k'\) on the path, insert the matrix with entries
  \[
              (1-X_l^{P_l+a k_{lj}+b k_{lk'}})/(1-X_l),
                    \qquad a,b=0,1 .
  \]

Multiply the matrices in path order, writing their product as \(Z\). Sandwiching between \((U,1)\) and \((V,1)^t\) gives precisely the truncated equation. Its critical value is \(\det Z/Z_{00}\), with \(Z_{00}\) a unit. Truncation commutes with solving the critical equations by the invertible linearization. Each simple-edge matrix has determinant \(-1\). In the off-path case the only possible extra zero is that of the state-one scalar, simple. In the internal case the inserted determinant is
\[
        -X_l^{P_l}\frac{(1-X_l^{k_{lj}})(1-X_l^{k_{lk'}})}
                            {(1-X_l)^2}.
\]
Its zeros away from one are simple by the second hypothesis, and its value at one is nonzero. This proves the calculation.

With no common zero the necessary \(O_h\) estimates apply to \(G\). Its active coordinates differ from the critical ones by \(O_h\), by invertibility of the gradient equations in those variables. Hence \(R\) and its third-letter derivative, if present, are \(O_h\). Indeed evaluate the corresponding derivatives of \(G\) at the critical point. This is impossible by the calculation and \(\nu M<h\).

If \(l\) is a common zero take \(L=1-X_l\) as its coordinate. We now have \(f=LG\) up to a unit and \(H\) is a unit. The displacement \(\Delta\) from the critical pair tends to zero and \(L\Delta=O_h\). Hence \(LG=LR+o_h\) by the quadratic Taylor remainder. In particular \(LM=O_h\). Multiplying the \(L\)-derivative of \(LG\) by \(L\) gives
\[
             o_h=LG+L^2 G_L=LR+L^2 R_L+o_h=LR+o_h.
\]
Here \(R_L\) is divisible by \(M\), and the error uses \(L\Delta=O_h\). Thus \(LM=o_h\). All outside log derivatives of \(LG\) are \(o_h\) too. At the critical point they are divisible by \(LM\), and changing the active coordinates incurs error \(O(L\Delta)\) times a vanishing outside letter. This contradicts the outside-component obstruction.

## 4. Three active strings

All three angular letters are active, so use \(N\) itself. We need two elementary consequences of cutting a diagram at a node. On deleting the node \(c\), an arm \(A\) containing one active letter has numerator \(U=N_A\) which serves as a local coordinate for that letter. Let \(p\) be the product of \(X_j^{P_j}\) over internal nodes between that letter and \(c\), possibly one.

**Arm divisibility.** The full numerator belongs to the ideal \((U,p)\). For each such \(j\), modulo \(X_j^{P_j}\) the numerator shares the cut-off active factor with \(U\) by splitting. All other factors of \(U\) are units there. Now intersect the ideals \((U,X_j^{P_j})\) in these independent coordinates. For different arms the resulting ideals use disjoint variables, so their intersection is their product by monomial membership.

**First layer.** The coefficient at \(X_c^{P_c}\) in \(N\) is minus the product of the arm numerators shifted by adding \(k_{jc}\) at each neighbor \(j\) of \(c\). Indeed reflection at \(c\) occurs once and first up to commutations. Equivalently use the Weyl coset for that reflection. Each shifted arm numerator \(\widetilde U\) has the form
\[
                  \widetilde U=B U+C p,\qquad C\ \text{a unit}.
                  \tag{3}
\]
For an adjacent active letter this holds with \(p=1,B=0\), by coprimality. Otherwise the same cut-off test gives membership in \((U,p)\) because the shift at the first node cannot change the cut-off component. To see the unit assertion, call the first node \(j\). On the smooth locus \(U=0\) the difference \(\widetilde U-U\) is divisible by \(X_j^{P_j}\). After dividing and setting \(X_j=0\), it equals the product of the next shifted arm numerators restricted to the unshifted active subarm's zero. Indeed the degree-zero terms coincide and only \(U\) has the layer \(P_j\). Other subarms are units. This proves (3) by induction after dividing by the remaining factors of \(p\), using the active coordinate \(U\) for the restriction. All these statements concern analytic germs near the indicated corner.

### Three separate arms

First the median node \(c\) of the three letters can be outside \(I\), with one active letter in each of three arms. Put \(t=X_c^{P_c}\), with arm coordinates \(U_i\) and products \(p_i\) as above. Then
\[
 N=U_1U_2U_3-t\prod_{i=1}^3(B_i U_i+C_i p_i)+t X_c\,J,
                 \qquad J\in\prod_i (U_i,p_i).
\]
The error divisibility holds by the arm test, since dividing by a power of the independent variable \(X_c\) preserves membership.

Along the arc choose a scale \(d_i\) equal to whichever of \(U_i,p_i\) has smaller order, choosing either in a tie. Write \(u_i=U_i/d_i\), \(r_i=p_i/d_i\). Their limits are never both zero. Put \(L_i=B_i u_i+C_i r_i\). Normalize the displayed equation by \(\prod d_i\), and its \(U_i\)-derivative by \(d_i/\prod d_j\) **after** taking that derivative. Since \(\nu(t\prod d_i)\le\nu(t\prod p_i)<h\) by (1), we obtain
\[
      u_1u_2u_3=t L_1 L_2 L_3+o(t),\qquad
      u_j u_k=t (\partial_{U_i}\widetilde U_i)L_j L_k+o(t)
\]
for each permutation \(i,j,k\). All three displayed derivative coefficients are bounded. The error estimates follow by differentiating the product ideal expression for \(J\). A derivative of an arm coordinate loses at most its one corresponding factor \(d_i\), restored in the indicated normalization.

At most one \(u_i\) has nonzero limit, by the pair equations. If all vanish, all \(L_i\) have nonzero limit, while \(u_1u_2u_3=o(t)\) by a pair equation. If just \(u_i\) has nonzero limit, the other two are \(O(t)\) and their \(L\)'s have nonzero limit. Now \(p_i\ne1\), since \(p_i=1\) would give \(d_i=1\) and \(u_i=U_i\to0\). Thus the shifted and unshifted numerators on that arm have the same leading angular factor, so \(\partial_{U_i}\widetilde U_i\to1\). The equation for \(u_j u_k\) has nonzero coefficient of \(t\), contradicting \(u_j u_k=O(t^2)\).

### Three letters on a path

Otherwise the median letter itself lies in \(I\). Write \(U,V\) for the two outer active arm coordinates, \(p,q\) for their path products up to the middle letter. These products have positive order by independence. The two arm tests give
\[
                       N=U V W+p V A+q U B+p q C.
\]
Here \(W\) is a smooth middle coordinate vanishing at the corner. Indeed setting all positive-order letters to zero gives \(U V\) times exactly the middle string numerator. The coefficients \(A,B\) are units. To check \(A\), first set all positive-order letters outside the \(U\)-arm path to zero, including those in the \(V\)-arm. Divide by \(V\) and fix its angular letter. The resulting two-active numerator has the form \(UW+p A\), in independent coordinates \(U,W\). Its active critical value has coefficient of \(p\) nonzero by the path calculation. Analytic units and changes of active coordinates in that calculation preserve this nonvanishing. In detail for \(\gamma(UW+p A)\), \(\gamma\) a unit, the critical coordinates lie in \((p)\) by implicit solution modulo \(p\). Its critical value modulo \(p^2\) is \(p\gamma A\) evaluated at \(U=W=0\). This proves the assertion for \(A\) and exchanging the arms gives it for \(B\).

Set \(u=U/p,\ v'=V/q\); these ratios can have poles. Differentiating first in \(W,U,V\), then dividing the three estimates by \(pq,q,p\) respectively gives
\[
 \begin{aligned}
 uv'&=O(1+|u|+|v'|),\\
 v'W+B&=O(p(1+|u|+|v'|))+o(1),\\
 uW+A&=O(q(1+|u|+|v'|))+o(1).
 \end{aligned}
\]
Absolute values here denote valuation sizes, and all differentiated coordinates are independent. The errors use \(\nu(pq)<h\). The first estimate forces at least one ratio bounded. If \(u\) is bounded, the last equation contradicts the unit \(A\), since \(qv'=V\to0\) and \(W\to0\). The other case is symmetric. This finishes the proof.

## Limits and checks

* In \(D_4\), \(\lambda=\rho\) is in the root lattice and gives the promised common-factor exception. The central pole height for weight one on the middle node alone is five. Take the middle inverse root letter \(x=t^2\) and the three leaf letters \(-1+t^5 u_i\) with the \(u_i\) independent. The doubled Weyl product makes the normalized character exactly a unit times the three factors \(t^5 u_i\). Hence the actual scalar tends to zero and so does its middle log derivative. The other three derivatives have limits proportional to \(u_2u_3,u_1u_3,u_1u_2\) with nonzero constants, giving dominant coordinates on the middle hyperplane. This gives a divisorial place over its generic point, since the valuation is discrete and the residue contains three independent functions. Thus the condition leaving two positive nodes matters.

* The argument needs an actual height gap. In \(A_3\) take \(\lambda=(1,2,1)\), which is in the root lattice with root coefficients \((2,3,2)\), and take \(w=(0,1,0)\). Coprimality holds but the middle path cost is **exactly** the pole height three. There really is escape. On the effective torus take \(x=x_2\to0\), \(1+x_1=x^3 u,\ 1+x_3=x^3 v'\), with \(u,v'\) algebraically independent. The normalized \(f\) equals the product of the two outer strings times a unit, plus \(x^3\) times a regular function, since the first positive numerator level is three. The unit is one at the corner. Hence the two outer logarithmic gradient limits are independent affine functions with exchanged linear terms in \(v',u\) and nonzero coefficients. The middle component tends to zero since the degree-three coefficient cancels against the pole exponent under \(x\partial_x-3\). The resulting divisorial place lies over the generic middle hyperplane and has nonzero positive middle order.
* If adjacent labels share factors, an active denominator in the two-state calculation or a first-layer unit in (3) can vanish. If the extra bridge condition fails, the determinant can have a double zero. For example take reduced E6 labels \((5,2,2,3,4,5)\), outer active letters at nontrivial fifth roots, and inactive middle \(X_4=-1\). All adjacencies satisfy coprimality but the bridge has exponents two and four. The path coefficient and its first middle derivative both vanish. These are failures of the indicated tests. They do not establish escape.
* Run the [independent checks](tools/check_e6_disconnected_faces.py). They enumerate unrestricted reflection orbits and compare the full low coefficient arrays on every E6 independent path, retaining every power of all zero-order letters. They also compare both central layers and check the double-root control. These finite calculations are separate from the tree and order proofs.
