# The spin-square Springer–Cayley map in type B

Let \(G=\operatorname{Spin}_{2n+1}(\mathbb C)\), \(n\ge1\), and let \(S\) be its spin module. The representation \(S\otimes S\) descends to \(\operatorname{SO}_{2n+1}\). Its Springer–Cayley map is the generalized Cayley map of Kostant and Michor for this representation. Use the trace form to identify the target Cartan with its dual; an overall nonzero scalar does not affect generic monodromy. [Kostant–Michor](https://arxiv.org/abs/math/0109066)

**Theorem.** The generic fiber on the effective \(\operatorname{SO}_{2n+1}\) torus has \(2n\) points and geometric monodromy \(S_{2n}\). On the Spin torus there are \(4n\) points. Write \(m=2n\) and label them as two lifts of each of \(m\) effective points. Over the ordered target \(\mathfrak t\), the group on the Spin lifts is \(G(2,2,m)=(\mathbb Z/2)^{m-1}\rtimes S_m\), where the translations flip an even number of pairs. Over the invariant target \(\mathfrak t/W\) of \(T/W\to\mathfrak t/W\), and over the full Lie algebra for \(G\to\mathfrak g\), the group is the full \(G(2,1,m)=(\mathbb Z/2)^m\rtimes S_m\). The effective symmetric group is the same over all three target bases.

The ratio of these two lift groups reflects an actual Weyl action on the product of all effective sheets. This product is \((-1,\ldots,-1)\) on the effective torus, and its two Spin lifts are exchanged by every single-coordinate sign reflection. In rank two the effective character is precisely \(\chi_{\rm Ad}+\chi_V+1\) on \(\operatorname{SO}_5\), where \(V\) is the defining representation. This is the exceptional equal-multiplicity mixture in the [type B degree theorem](BC_MIXTURE_DEGREES.md).

## Recovering the torus from one scalar

Let \(z_1,\ldots,z_n\) be the signed-coordinate characters of the effective torus. The spin weights are all \((\pm e_1\pm\cdots\pm e_n)/2\), of multiplicity one. On the Spin torus, \(s=\chi_S\) and the half-sum character \(U=e^{(e_1+\cdots+e_n)/2}\) satisfy
\[
 U^2=\prod z_i,\qquad s=U^{-1}\prod_i(1+z_i),\qquad
 P=s^2=\prod_i(z_i+2+z_i^{-1}).
\]
The \(z_i\) generate the effective lattice of the square character, since the Laurent expansion contains each \(z_i\). Differentiating \(P\) gives the ordered target coordinates
\[
 c_i=P\frac{z_i-1}{z_i+1}.
\]
On the generic fiber \(P\ne0,\ P\ne\pm c_i\); solving gives
\[
 z_i=\frac{P+c_i}{P-c_i},\qquad
 Q(P)=\prod_{i=1}^n(P^2-c_i^2)-4^nP^{2n-1}=0.                    \tag{1}
\]
Conversely, a root with those units determines the \(z_i\) and recovers \(P\), since substituting the \(z_i\) into the product for \(P\) is exactly (1). For generic \(c\), zero is not a root and \(Q(\pm c_i)= -4^n(\pm c_i)^{2n-1}\ne0\). Each choice of \(s=\pm\sqrt P\) selects exactly one Spin lift by the formula for \(U\). The two lifts are distinguished by a Weyl-invariant character, so the same scalar \(s\) describes the unordered inverse problem. Indeed when the \(c_i^2\) are distinct and nonzero the stabilizer in \(W\) is trivial; changing the signed ordering of \(c\) changes the reconstructed point by that Weyl element.

Taking the product of \(z_i\) over all \(m\) roots gives \(Q(-c_i)/Q(c_i)=-1\). Directly on the Spin character lattice, a permutation fixes \(U\); changing the sign of the \(i\)-th coordinate sends \(U\) to \(U/z_i\). Over the product point \((-1,\ldots,-1)\), this multiplies \(U\) by \(-1\). The resulting character of \(W(B_n)\) records the parity of the number of sign changes. Even though the central kernel has order two and the Weyl group acts trivially on that kernel, it exchanges the two choices over the product point.

## Unordered monodromy

Assume \(n\ge2\). Use independent parameters \(b_j=(-1)^j e_j(c_1^2,\ldots,c_n^2)\). Invariant parameters thus give the polynomial
\[
 p^{2n}-4^n p^{2n-1}+b_1p^{2n-2}+\cdots+b_n .
\]
Its zero sets are the general hyperplane sections, in the monic coefficient chart, of the irreducible projective curve with parametrization
\[
 p\longmapsto [1,p^2,p^4,\ldots,p^{2n-2},p^{2n}-4^n p^{2n-1}].
\]
The indicated polynomials span an \((n+1)\)-dimensional vector space by their distinct leading degrees. The curve is nonlinear and nondegenerate in \(\mathbb P^n\). Its normalization is the \(p\)-line: from \(p^2\) and the last coordinate one recovers \(p^{2n-1}\) and then \(p\) rationally. The affine coefficient chart contains the general hyperplane, and infinity is excluded by its nonzero leading coefficient. Sectional monodromy in characteristic zero gives \(S_m\). A general tangent hyperplane has one simple contact at a smooth immersed point with \(p\ne0,\infty\) and avoids the finitely many singular or marked points. In particular this holds for the plane curve at \(n=2\). The section-degree and simple-contact facts are published inputs. [Pirola–Schlesinger](https://arxiv.org/abs/math/0312375) · [Entin](https://arxiv.org/abs/1805.05454)

On the Spin lifts the group embeds in the signed permutations of the \(m\) roots, surjecting onto \(S_m\). The simple contact lifts to a transposition exchanging two pairs with opposite color shifts, fixing all other labels; the local square root is unramified at a nonzero contact root. Conjugating provides such transpositions along a spanning tree; by adjusting the cyclic origins in succession one makes them plain transpositions. They generate a plain \(S_m\) inside the lift group.

A small positive circle around a general \(b_n=0\) has odd total color, since \(\prod p_j=b_n\) and \((\prod s_j)^2=b_n\). Furthermore it fixes at least one nonzero \(p\)-root and its chosen lift. Indeed \(p=0\) has exactly multiplicity two there for generic \(b_{n-1}\); the residual degree \(2n-2\) roots are generically nonzero and simple. To see the latter directly, after dividing by \(p^2\) the constant \(b_{n-1}\) varies freely, so a generic translate of the remaining nonconstant polynomial avoids all its critical values. Removing the permutation part by a plain permutation yields a pure translation \(v\) of odd sum with at least one coordinate zero. It has a unit coordinate as well. Subtracting its transposition between these coordinates gives \(e_i-e_j\) in the translation subgroup. Permuting gives the entire even subspace, and \(v\) supplies its other coset. This proves the full signed permutation group over invariant parameters.

## Ordering the target restricts the total flip

The ordered target adjoins the roots \(c_i^2\) of \(r^n+b_1r^{n-1}+\cdots+b_n\) and their square roots \(c_i\). Its \(W(B_n)\)-Galois field ramifies over the affine coefficient space only at the ordinary discriminant of this \(r\)-polynomial and at \(b_n=0\). It is unramified at the generic ordinary-contact divisor for the \(p\)-polynomial. For the latter claim the two curve duals can be compared in the same projective space. The \(r\)-curve is \([1,r,\ldots,r^{n-1},r^n]\); equality with the \(p\)-curve would force \(r=p^2\) in the shared affine coordinate and then equality of two different last coordinates. The dual hypersurfaces are therefore distinct by projective biduality. The \(p\)-dual is not a hyperplane, as its dual is a nonlinear curve rather than a point. Its ordinary-contact divisor also lies outside \(b_n=0\) generically. [Biduality, Theorem 1](https://doi.org/10.1016/j.jsc.2019.12.002)

Any common Galois subfield of the Spin splitting field and the ordered-parameter field kills inertia at this contact divisor. The normal closure of an ordinary lifted swap in \(G(2,1,m)\) equals the even-flip group: it is conjugate to a plain transposition, whose permutation conjugates generate \(S_m\); conjugating a transposition by a single flip and multiplying by that transposition generates a pair of flips. Every such generator has even total flip. Thus the intersection of the two fields has degree at most two. It contains the nontrivial quadratic extension \(\sqrt{b_n}\), since \(b_n=(-1)^n\prod_i c_i^2\) and \(\sqrt{b_n}=\prod_j s_j\) up to sign. The intersection is exactly this quadratic extension. The monodromy on the ordered Spin torus is precisely the index-two even-flip group, and it still surjects onto the full effective symmetric group.

Finally the adjoint quotient \(\mathfrak g\to\mathfrak t/W\) has a geometrically integral generic fiber, a regular semisimple conjugacy orbit after algebraic closure, so its function field extension is regular. Over the regular semisimple target the source commutes with its target and hence lies in its centralizing torus. A scalar root \(s\) selects one such source after diagonalizing the target, and the unique reconstruction descends under change of Cartan marking. The full Lie-algebra inverse problem therefore has the invariant-base splitting group. On an individual generic isospectral orbit, fixing each of these scalar roots gives a section.

## Finite locus and the two missing effective points

For \(n\ge2\), the largest finite open of either torus map is exactly \(\prod_i c_i\ne0\). There the monic equation (1) is finite over the base, and \(p,\ p+c_i,\ p-c_i\) are units in its algebra since \(Q(0)\) and \(Q(\pm c_i)\) are units. The reconstruction gives inverse morphisms of schemes; the Spin lift is obtained by a further monic equation \(s^2=p\).

On a generic single coordinate hyperplane \(c_i=0\), the other \(c_j\) are nonzero and \(p=0\) is a double root. The \(2n-2\) remaining roots are nonzero and simple, by the residual-polynomial argument above; none equals \(\pm c_j\) at \(j\ne i\). They give \(2n-2\) effective points or \(4n-4\) Spin points. An actual effective point with \(P=0\) maps to zero, because on the étale Spin cover \(P=s^2\) has vanishing differential wherever \(s=0\). Hence there are no further points over this generic nonzero target.

Transverse to the hyperplane let \(h=c_i\) with the other coordinates held at generic values. Putting \(p=h v\) and dividing (1) by \(h^2\) gives
\[
 (v^2-1)\prod_{j\ne i}(h^2v^2-c_j^2)=4^n h^{2n-3}v^{2n-1}.
\]
There are two unique holomorphic solutions with \(v(0)=\pm1\). On the positive branch \(v-1\) has exact order \(2n-3\), and on the negative branch \(v+1\) has that order. Thus \(z_i=(v+1)/(v-1)\) has a pole and a zero of that same order, respectively. Both effective branches escape, are unramified over the transverse \(h\)-disk, and admit one valuation place of index two each on the Spin cover \(s^2=p\). This accounts for the two effective or four Spin sheets lost. Closedness of the nonproper locus adds the whole hyperplane for each \(i\), yielding the asserted maximal open. At \(n=1\) both torus maps are finite everywhere.

## The same torus character in type D

Let \(n\ge4\), \(G=\operatorname{Spin}_{2n}(\mathbb C)\), and \(S=S^+\oplus S^-\) the sum of the two half-spin modules. Together their weights are all the half-sign vectors used in type B. The character of \(S\otimes S\) again descends to \(\operatorname{SO}_{2n}\), where it generates the full character lattice of its torus and equals \(\prod_i(z_i+2+z_i^{-1})\). Thus the same spectral equation, generic degrees \(2n\) and \(4n\), maximal finite torus open, and generic wall losses apply. On **each** of the ordered, invariant, and full Lie-algebra targets, the effective monodromy is \(S_{2n}\) and the Spin monodromy is \(G(2,2,2n)\).

Indeed \(W(D_n)\) is the subgroup of signed permutations with an even number of sign changes. Its invariant field is obtained from the type B invariant field by adjoining \(\prod_i c_i\), whose square is \((-1)^n b_n\). By the field-intersection calculation this is exactly the quadratic field that records the parity of the total flip. The invariant-base group in type D is consequently already the ordered-base group. Regularity of the adjoint-quotient function field extension then gives the same answer on \(\mathfrak g\). The two Spin lifts of the effective product \((-1,\ldots,-1)\) are fixed by \(W(D_n)\), since the number of factors \(z_i=-1\) in the Weyl transformation of \(U\) is even.

## Rank one and arithmetic controls

For \(n=1\), \(\operatorname{Spin}_3=SL_2\). Equation (1) reads \(P^2-4P-c^2=0\), giving effective \(S_2\) over both ordered and invariant bases. The Spin variable \(s^2=P\) satisfies \(s^4-4s^2-c^2=0\). Over \(\mathbb C(c^2)\), the order-four inertia at infinity and the simple swap at the nonzero finite branch of \(P\), together with odd total flip at \(c^2=0\), give the order-eight signed group. Equivalently repeat the spanning-tree argument directly on the quadratic cover: \(P=0,4\) at \(c^2=0\) gives a single flip of the zero root and one unramified lift. The ordered field adjoins \(\sqrt{c^2}\), exactly the total-flip quadratic. Its group is the order-four even-flip subgroup. This reproduces the adjoint \(SL_2\) result.

An [exact Sage checker](tools/check_b_spin_square_monodromy.py) differentiates the individual spin weights and uses multiplication determinants to check the fiber products in ranks one through six. Rank-two arithmetic specializations over \(\mathbb Q\) gave Galois orders 24 for the effective quartic, 192 for the ordered Spin lifts, and 384 for invariant Spin parameters. Those arithmetic calculations corroborate the characteristic-zero geometric argument.
