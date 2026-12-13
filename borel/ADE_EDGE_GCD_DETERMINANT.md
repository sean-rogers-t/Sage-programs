# Regular weights with constant adjacent gcd in the simply laced types

This extends the [independent-support theorem](STRETCHED_ADE_DETERMINANT.md) to many strictly dominant weights without any nontrivial stretch. Let \(R\) be simply laced of rank \(r\ge4\), and let the irreducible highest weight \(\lambda\) have shifted labels \(P_i=\langle\lambda+\rho,\alpha_i^\vee\rangle\ge2\). Assume
\[
                 \gcd(P_i,P_j)=m\quad\text{for every edge }i\sim j.       \tag{1}
\]
Thus \(m=\gcd_i P_i\) and **\(m=1\) is allowed**.

**Theorem.** Put \(\Phi=\chi_\lambda\), and \(\Theta=\chi_{(m-1)\rho}\), with \(\Theta=1\) for \(m=1\). The log Hessian determinant of \(\Phi\) is \(\Theta^{r-2}\) times one reduced irreducible Laurent polynomial up to units. The residual divisor stays reduced irreducible on every connected torus cover. The removed strings have log gradient image in root lines.

In rank three the same assertion follows without (1) from the [regular A3 proof](A3_REGULAR_DETERMINANT.md). At any rank here, for the [Springer–Cayley map](https://arxiv.org/abs/math/0109066), separation of one nonconical branch into single effective folds modulo the deck group would now suffice for the effective group conclusion of the linked independent-support theorem. We do not deduce separation from (1). This note proves the determinant assertion as a project deduction.

For examples, any pairwise coprime shifted labels satisfy (1). The earlier independent-support statement follows for \(m\ge2\) since every edge has at least one shifted label exactly \(m\). Condition (1) also admits adjacent active nodes, such as consecutive coprime multipliers of \(m\).

## What needs checking

We use the notation, frame calculations, and proofs in [the independent-support note](STRETCHED_ADE_DETERMINANT.md), giving the changes needed when labels are arbitrary subject to (1). Put \(\nu=(\lambda+\rho)/m-\rho\), so the Weyl formula still gives \(\Phi=\Theta\chi_\nu(t^m)\). In all cases \(\nu\) is a dominant weight since the shifted labels are multiples of \(m\). The string, vertex, winding and edge arguments apply by strict dominance. They use \(P_i\ge2\) for the first layers. The case \(m=1\) simply removes no string. We must exclude candidate edge roots of any extra factor. As before they are the genuine roots \(x_0^{P_i}=1,\ x_0^m\ne1\) and the shared first layer \(-1\) with at least two neighbors.

At a genuine root, the path coefficient (2) there is nonzero on **every** path. Indeed for the first position \(v\), vanishing would require \(x_0^{P_v}=1\), hence \(x_0^m=1\) by (1). Costs are still \(s_j=\sum_{l} P_l\) along the path omitting the center, and each gap between distinct costs is at least one. We retain all the order and divisibility conclusions for path monomials. We will also use a strengthening. In **any** position \(l\), a positive exponent in the normalized Weyl numerator, if different from \(P_l\), is at least \(P_l+2\). Indeed if the first occurrence of the reflection has encountered a neighbor, its first deficit already has such an increase. Otherwise a repeated occurrence needs an intervening neighbor, whose first deficit after this occurrence is at least \(P_l+2\) if not used earlier. At the next occurrence of \(l\) the new increment is the shifted label minus twice its current deficit plus the sum of neighboring deficits, hence at least two. This proves the strengthening by the reduced-word computation. All products preserve the gap above \(P_l\) since \(P_l\ge2\). Thus the same holds at every transverse position for the implicit displacement \(X_0\) by inversion of the numerator. In particular a term using a given position cannot have degree exactly one above its path cost.

## Genuine zeros away from shared layers

Equations (3) and (4) of the linked proof apply. The simultaneous first positions at one cost can now include both immediate and more distant nodes. They are still incomparable under path inclusion, so every invertibility, pole and irreducibility test there applies with the following qualifications.

* The nonfinal trace numerator \(\sum b_jp_j\) is still nonzero. Two monomials in it can coincide only when both terminal exponents of the corresponding paths are two, because each uses the new direction to power \(P_j-2\) and none of the other simultaneous new directions. Then the preceding path monomials must agree, so the positions have the same parent. Their path coefficients and first layers are equal, by equality of shifted labels in the immediate case and by the common first position otherwise. Hence their contributions cannot cancel. The same comparison works for any number of simultaneous arrivals.
* The only possible final triple with all preceding paths equal is at the center of \(D_4\), and its common leaf exponent can now be any \(h\ge2\). Replace \(m\) by \(h\) in the nonzero test \(2+(-1/2)^{m-2}\). All triple tests otherwise use independence of a preceding monomial and the simple discriminant calculation, unchanged.
* In a two-position final tie with the same parent, again there is a diagram symmetry interchanging the two equal-label leaves. They may now be immediate neighbors of the active center, with an earlier third arm. Also earlier costs could differ from the final one by just one. We give the next-coefficient argument allowing both changes.

### A final pair of equal-cost siblings

Let \(Y,Z\) be their direction variables, \(b\) their common height, \(h\) their common shifted label. Write \(L=1+x_0\) for immediate leaves and \(L=1\) otherwise. This \(L\) is nonzero in the setting of this section. Apart from a common nonzero scalar times the preceding path monomial \(U\), the leading root at the final cost \(s\) is
\[
                       (Y^h+Z^h)/(L(Y+Z)).
\]
Thus only odd \(h\ge3\) needs more work. Write \(\gamma=(1+x_0^2)/2\) for immediate leaves and \(\gamma=1/2\) otherwise.

Use the shear and notation at (1)–(3) of the [row proof](STRETCHED_ROW_DETERMINANT.md), with the two leaves last. We compare the relative order-one numerator and denominator of this root. At \(Z=-Y\), a pole would be absent only if
\[
                      (h-1)L^2+2h b\gamma=0 .                      \tag{2}
\]
Here are details, especially for a gap of just one.

At \(w=\epsilon^{s-1}\) times the leading coefficient, the mixed column in the leaf positions, up to a common unit, has entries \(b-\epsilon LY,b-\epsilon LZ\) through order one. The leaf log derivatives of \(X_0\) start at order \(s\ge3\). On these directions the first correction from the angular Hessian of \(\log B\), where \(B=x\partial_x f\) at \(w=0\), comes from the regular denominator as far as leaf terms are concerned. Indeed no numerator or implicit shift term using a leaf has degree below three, and the implicit shift alone starts at degree at least two. In that Hessian divided by \(\epsilon\), the pure diagonal contributions are \(LY+4\epsilon\gamma Y^2,\ LZ+4\epsilon\gamma Z^2\). Terms pairing each leaf with earlier positions give common-coefficient linear corrections in \(Y,Z\) by the exchange symmetry. A possible mixed term in \(YZ\) from an interval joining the leaves is killed through the required order by the difference of the two log directions.

First omit elimination of earlier angular directions. By the shear formula the restricted determinant test on the leaf line perpendicular to the mixed column contracts \(X_0''\) and \((\log B)''\) against the same perpendicular. The former has only its leading diagonal path terms through the required order by the gap in numerator exponents just proved. The latter uses (2) of the row proof at \(w=0\), since \(T_*(w,0)=0\) in its notation for the sheared coefficient of \(w\), and \(w=O(\epsilon^2)\). Thus apart from the stated common factors and a harmless polynomial unit correction the quotient uses
\[
 \begin{aligned}
 N &=(b-\epsilon LZ)^2 Y^h+(b-\epsilon LY)^2 Z^h ,\\
 D &=(b-\epsilon LZ)^2(LY+4\epsilon\gamma Y^2)
                 +(b-\epsilon LY)^2(LZ+4\epsilon\gamma Z^2).
 \end{aligned}
\]
We suppressed terms vanishing at \(Z=-Y\) in the relative order-one coefficients. This includes the common-coefficient linear corrections just described. At \(Z=-Y\) the polynomial \(N_0/D_0\) has value \(hY^{h-1}/L\). Hence \(N_1-(N_0/D_0)D_1\) has coefficient
\[
             4b\left[L-\frac hL(2b\gamma+L^2)\right]
\]
at \(Y^{h+1}\), using subscripts for powers of \(\epsilon\).

To justify that the omitted eliminations do not change **this coefficient**, first pivot on the original first direction and the last leaf. The pivot is a unit since their mixed entry is nonzero. In angular coordinates take representatives perpendicular to the actual mixed column, subtracting multiples of the last leaf. The pivot Schur correction among these representatives is \(O(\epsilon^{2s})\) since the angular row of that leaf is \(O(\epsilon^s)\) after shear. In particular the remaining leaf difference now has exactly the scalar test above through relative order one. The earlier angular pivots and their inverse bounds remain valid, since the added leaf row has order at least \(s\). Precisely their entire block has inverse of order at worst \(\epsilon^{1-s}\), by the successive cost eliminations. Its coefficients have no poles in the leaf directions, as all earlier leading pivots are independent of them.

A mixed entry from the remaining leaf difference to an earlier direction is \(O(\epsilon^s)\). At \(Z=-Y\) its coefficient of \(\epsilon^s\) is \(O(Y^h)\) as \(Y\to0\) with the earlier directions fixed. The unperturbed contribution uses a path to a leaf, hence \(Y^h\). The perturbation uses the leading root, of order \(Y^{h-1}\), times the first layer pairing of the leaf difference with another direction, of order \(Y\). For this pairing both directions are on the height hyperplane in the limit, so only the diagonal first layers contribute. The Schur correction from the earlier block is consequently \(O(Y^{2h})\) at relative order one. Since \(2h>h+1\), it cannot remove the displayed term. This establishes the necessity of (2) for the root's next coefficient to be polynomial.

For nonimmediate leaves (2) is impossible by positivity. For immediate leaves it gives
\[
            \operatorname{Re}(x_0)=-\frac{h-1}{hb+h-1}.
\]
But \(2b=a_{\rm parent}+h-1>h-1\), so \(b>1\). The right side is rational strictly between \(-1/2\) and zero. Twice the real part of a root of unity is an algebraic integer. This contradiction proves the required pole.

Thus all ordinary genuine-root exclusions in the linked proof persist.

## Shared layers with unit transformed character

At \(x=-1\) suppose the normalized transformed factor is a unit. Use the local neighbor notation and tests of the independent-support proof.

* For **even** \(P=P_i\) this requires \(m\) even. The regular log square coefficients are still \(b_j=1-\mathbf1_{P_j=2}(1+2/P)\). The displaced test for two neighbors works, as does the displaced three-neighbor argument when an extra position exists. These tests need only that no shifted numerator exponent can be one, the regular logarithm at the central root after string division, and \(b_j\ne0\), all valid here. The three-neighbor case without extra positions is \(D_4\), where (1) forces either \(m>2\) and all \(b_j=1\), or \(m=2\) and \(c_j=4b_j+2\) equal to six or \(2-8/P\). We treat this below.
* For **odd** \(P\), the central string itself is a unit. With arbitrary labels the regular pure square coefficient is now one if \(P_j>2\), zero if \(P_j=2\), since the reflected numerator quotient \(-(1-x^{P+2})/(1-x^P)\) then gives \(-1\). Thus \(c_j=6\) or \(2\), and \(1<\tau=1+4/(P^2-1)\le3/2\). For two neighbors of heights \(a,b\), the required test is
  \[
                        c_1 a^2+c_2 b^2\ne\tau(a+b)^2 .
  \]
  It holds when both coefficients are six. If only the first is six, failure would require \(b=3a\) by the lower bound \((3a-b)^2/2\) on the difference. But \(a_i<2a\) at the center by strict dominance at that neighbor, while \(a+b<2a_i\) by strict dominance at the center. If both coefficients are two, failure would force \((a-b)^2/(a+b)^2=4/(P^2-1)\), impossible since \(P^2-1\) is nonsquare. This handles the case with two neighbors.

### An alternative three-neighbor test

For three neighbors consider the same initial quartic
\[
 Q=a^t\operatorname{adj}(B)a,\qquad
 B=V\operatorname{diag}(y)+C,\qquad
 C=\operatorname{diag}(c_j y_j^2)-\tau yy^t .
\]
As in the Weyl-vector calculation, any extra factor gives a monic homogeneous factor in \(V\) of degree one or two. To recall the order comparison with general extra positions present, scale them to zero with all variables. The full initial determinant is \(Q\) times their product, up to scalar. The proposed factor has initial degree at most its edge order \(b=1,2\). Its complement has initial degree at most the total degree of that displayed product minus \(b\), by the coefficient of a lowest transverse monomial in the edge formula. Hence its initial form contains the pure power \(V^b\). This comparison uses the exact edge multiplicity two beyond the ordinary transverse order. Here \(V=x+1-\sum y_j\).

A monic quadratic divisor requires the leading coefficient \(E=\sum_j a_j^2\prod_{l\ne j}y_l\) to divide \(Q\). This implies the stronger necessary condition
\[
                       c_j a_j=\tau\sum_l a_l\quad\text{for all }j. \tag{3}
\]
Indeed at a general point of \(E=0\) in the three-dimensional torus, the restriction of \(\operatorname{diag}(y)\) to \(a^\perp\) has rank one with kernel spanned by \(n=(a_j/y_j)_j\). The restricted determinant of \(B\) must vanish identically in \(V\) there. Its linear and constant coefficients force \(C(n,n)=0\) and then \(Cn\) orthogonal to the whole plane, by a two-by-two determinant. But \(Cn\) has entries \(y_j(c_j a_j-\tau\sum_l a_l)\). They cannot be proportional to \(a\) at all such points unless they vanish, as the ratios of the \(y_j\) vary. This proves (3).

For odd \(P\), a degree-one monic divisor is impossible by taking a coordinate section retaining two equal \(c_j=c_l\). The section's quadratic has rank three since \((c_j-\tau)^2\ne\tau^2\). For degree two, (3) would give \(\sum1/c_j=1/\tau\). The only candidate from \(c_j=2,6\) in the allowed range is \(5/6\), which requires \(P^2-1=20\), impossible.

For even \(P\) only \(D_4\) still needs checking. Use \(\tau=1\). If (3) held, every \(c_j\) would be positive. They cannot all be six. At least one is therefore strictly below two. They cannot all be below two by \(\sum 1/c_j=1\). Thus (3) forces a height ratio greater than three. But at a three-neighbor center, all three heights exceed \(a_i/2\) and their sum is below \(2a_i\), so every ratio is below two. This rules out degree two. For degree one, a coordinate section retaining two sixes has rank-three quadratic. A pair both with coefficient \(2-8/P\) also gives rank three unless \(P=4\). With \(P=4\) a mixed pair zero and six gives rank three. Thus the only remaining possibility is \(P=4\) and every neighbor of shifted label two. This is exactly the \(D_4\) face obstruction proved in the independent-support note, which excluded it as well.

## Shared layers at genuine roots

Here \(x_0=-1,\ P_i\) even, \(m\) odd. By (1) **every neighbor has odd shifted label**, so each is at least three. Consequently (7) of the independent-support proof applies with the sole modification of allowing different cubic coefficients at different neighbors:
\[
 H=a^t\operatorname{adj}
      \left(\operatorname{diag}
         (Y_j[Z^2+Z(6Y_j-S)-c_j Y_j^2])-ZYY^t\right)a,\qquad
        c_j=\mathbf1_{P_j=3}\,18/P_i ,
\]
where \(S=\sum Y_j\). Indeed by the path formula only cost-three immediate arrivals can contribute to the pure cubic terms and each has the same implicit coefficient. A nonneighbor may have shifted label two, but cannot affect these terms. At \(w=0\) it requires a whole path cost of at least five. In the terms involving \(w\) only through angular order two, pure nonneighbor terms are killed by the tested null directions and any term mixing two positions at exponent one each comes only from the denominator. The earlier order estimates and elimination therefore apply. It remains to exclude a positive-degree monic homogeneous divisor of \(H\) in \(Z\) coprime to \(Z\). Equivalently no prepared root selection can include order-one terms.

For two neighbors, the top two coefficients give the same nonpolynomial sum obstruction as before. With zero or two cubic terms the previous argument applies. If there is just one, say the first, a linear root would be a nonzero multiple of \(Y_1\) since it divides the constant cubic. Its product with the middle coefficient contributes a nonzero \(Y_1Y_2^2\) term which cannot cancel.

For three neighbors the same top two coefficients as in that proof rule out divisibility by the leading coefficient \(E\). With no cubic term the argument there already works. With at least two, take a coordinate section retaining two nonzero coefficients. This gives the irreducible quartic there and forces any monic divisor to have degree four, already excluded.

Suppose just \(c_1=c>0\) is present. Then \(Z\mid H\), since the matrix at zero has rank at most one. Set \(Y_3=0\). After dividing by \(Z\) and by the leading coefficient on the section we obtain the monic cubic
\[
    (Z^2+Z(4Y_1-Y_2)-cY_1^2)(Z+4Y_2-Y_1)-ZY_1Y_2 .
\]
It is irreducible. Otherwise a linear root divides the constant term, hence is proportional to \(Y_1\) or to \(4Y_2-Y_1\). For \(Z=uY_1\) the \(Y_1Y_2^2\) term forces \(u=0\), impossible. For \(Z=u(4Y_2-Y_1)\), divide by \(4Y_2-Y_1\) and set \(Y_1=4Y_2\). This gives \(-16c(u+1)-4u=0\), forcing \(-1<u<0\). But at \(Y_1=0\) the possible nonzero \(u\) are \(1/4,-1\). Thus no linear root exists. Consequently any positive-degree monic divisor coprime to \(Z\), which must divide \(H/Z\), would have degree three and again force \(E\mid H\), impossible.

We now apply the Newton degree obstruction of the independent-support proof. All possible extra roots are at \(-1\) on edges of even shifted label with \(m\) odd. Every neighbor of such an edge has odd label by (1), and hence has zero degree in the extra-product polytope. On the resulting triangular A2 face the extra product would retain exact degree equal to the positive edge degree on specializing \(x=-1\). But all selected roots have order strictly above one, and \(w=f(-1,\epsilon Y)=O(\epsilon^2)\). As proved there this forces vanishing beyond that degree on the same face, a contradiction.

This proves the theorem. A concrete limit of this method is that if two adjacent shifted labels have gcd larger than the global gcd, a genuine edge root can have **zero** first path coefficient on the entire neighboring arm. Formula (2) of the path identity shows exactly when. The ordinary simultaneous pivots then require further work.

## Independent checks

The [path checker](tools/audit_ade_path.py) includes unequal adjacent shifted labels and solves the low numerator equations over the rationals. The [alternant checker](tools/audit_stretched_determinants.py) includes two checks of the new \(m=1\) regimes by differentiating the actual Weyl quotient modulo 1009. At \(D_4\) shifted labels \((3,4,5,7)\) it checks the three-neighbor leading determinant with only one cubic entry, at six values of the scaled variable. At \((2,7,3,3)\) an ordinary seventh-root edge has equal final immediate leaves with a cost gap of one. The checker includes the explicit earlier-pivot correction and obtains next root coefficient \(789\) in its field at the chosen directions. Adding that term raises the order of the actual determinant. The checks passed. The all-rank pole and order arguments are separate from the tests.
