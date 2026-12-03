# Single type A Levi factors and a test of central multiplicities

Work over \(\mathbb C\), with the adjoint trace-projection map, a simple simply connected group \(G\), and a proper Levi \(K\). We study the actual \(\theta_{\mathrm{Ad}}^{-1}(h)\cap G_{\mathrm{reg}}\) over a generic \(h\in\mathfrak z(\mathfrak k)\) whose centralizer is \(K\). Let \(s=\dim Z(K)^\circ\). On the finite central isogeny cover of \(K\) use the fundamental characters of the derived group and central coordinates \(z\in T=Z(K)^\circ\). Write \(D\) for the log gradient on this torus. The regular quotient equations are the derived partials of the full restricted adjoint character \(\Phi\) and \(D\Phi=c\), where \(c\) is the Killing pairing with \(h\) on the chosen central cocharacters. Passing to a finite-index coordinate lattice makes an invertible linear change in \(c\). [Actual regular critical presentation](GENERAL_CAYLEY_FIBER_CRITICAL.md) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## A structural reduction for any single \(A_{m-1}\) in types A, D, E

Suppose the ambient root system is simply laced and \([K,K]\) has just one simple factor, of type \(A_{m-1}\), \(m\ge3\). Let \(x_i\) be the character of \(\bigwedge^i\mathbb C^m\), \(1\le i\le m-1\). Then the full character has the form
\[
 \Phi=x_1x_{m-1}+\sum_{i=1}^{m-1}P_i(z)x_i+C(z).
\]
Here the \(P_i\) are the central characters of the multiplicity spaces, and \(C\) includes the trivial derived constituents and the \(-1\) in the adjoint \(SL_m\) character. The polynomials can be read from the roots with no tensor-product decompositions: for an exterior root with *dominant* derived label \(\omega_i\), add its central monomial to \(P_i\); a label zero contributes to \(C\). The additional Cartan contribution gives \(C\) the appropriate constant.

Indeed, normalize all roots to have square length two. The weight on the derived factor of an exterior root is its orthogonal projection, of square length strictly less than two. The roots in the span of a standard Levi are exactly its subsystem roots. A nonfundamental nonzero dominant \(SL_m\) weight has square length at least two. To see this, it dominates coefficientwise in fundamental coordinates a sum \(\omega_i+\omega_j\) with \(1\le i\le j\le m-1\), and the fundamental Gram entries are positive. The square length of that sum is \(3i+j-(i+j)^2/m\), a concave function of \((i,j)\) whose minimum on the triangle is attained at a vertex. The vertex values are \(4-4/m,2,4-4/m\). Consequently all external irreducibles are trivial or fundamental. The exterior powers are minuscule, their weights have multiplicity one, and none contains zero. This proves both the stated form and its extraction from highest root weights.

Completing the product of the two endpoint coordinates is a global polynomial automorphism on the cover. With \(x'_1=x_1+P_{m-1},\ x'_{m-1}=x_{m-1}+P_1\), the character becomes
\[
 x'_1 x'_{m-1}+\sum_{i=2}^{m-2}P_i(z)x_i+Q(z),\qquad Q=C-P_1P_{m-1}.
\]
The derivative of a coordinate change depending on \(z\) adds multiples of the derived partials to \(D\Phi\). Hence the elimination \(x'_1=x'_{m-1}=0\) is valid in the original ideal, including the central equations. In particular the actual relative critical scheme is
\[
 \mathbb A^{m-3}\times V_T(P_2,\ldots,P_{m-2}).
\]

Here is the precise test in this family. On each irreducible component \(S\) of the indicated central zero scheme that has generic local length one, put \(b=\operatorname{codim}_T S\). Its generic central targets occur exactly when the graph of \(Q|_S\) has finite connected horizontal stabilizer, equivalently trivial identity-component stabilizer. It then contributes excess
\[
                           m-3-b .
\]
The generic local length condition is equivalently tested on a dense smooth open of the support by \(\operatorname{rank}(D P_i)=b\). The unreduced central scheme is used in this check. A component of a multiplier scheme with nilpotents at its generic point cannot be silently treated as a reduced component. The published elementary Jacobian criterion gives the rank test. The project's [generic adjoint smoothness and exclusion of dominant nonsmooth relative locus](ADJOINT_GENERIC_FIBER_THEOREM.md) and [critical-value image theorem](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) give dominance and exhaustiveness: the surviving component is \(S\times\mathbb A^{m-3}\), with critical value \(Q|_S\). Subtract the target dimension \(s\) to get the excess. The case \(m=3\) below has no central zero equations at all.

This gives a criterion from only the torus coefficient equations for single \(SL_m\) factors. For \(m>3\) it can still require finding components of their common zero set. It is not a closed support-only classification in that generality. In the \(E_6\) contact case \(m=6\) the three interior coefficients, in order, are \(0,z+z^{-1},0\). Its two simple central zeros are points, so the stabilizer is finite, \(b=1\), and \(m-3-b=2\). The two unused fundamental characters account for the excess. The central log derivative determines the remaining interior character. Simultaneous descent through the finite central cover does not change this dimension. [Contact calculation and global scheme check](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md)

## A complete prediction before solving any equations for single \(A_2\)

For \(m=3\), \(V_T(\varnothing)=T\) and the potential after elimination is just \(Q=C-P_1P_2\). The answer is \(\{0\}\) exactly when the nonzero Laurent exponents of \(Q\) span \(X^*(T)_\mathbb Q\); otherwise it is empty. In the first case the generic group fiber is smooth of pure dimension six. In the second case there is no regular preimage of a generic centralizer-exact target. This support must be taken **after coefficient cancellation** in \(C-P_1P_2\). Indeed the actual quotient is \(DQ=c\); the logarithmic Hessian criterion characterizes dominance by the asserted support span. A dominant map between these smooth varieties of equal dimension is generically finite and étale on a dense target open, where all its fibers are nonempty. This follows by target localization in coordinate rings, generic separability and dominance. [Fassarella, *Logarithmic Hesse's Problem*](https://arxiv.org/abs/1102.1659)

One gets the following all-rank result for every proper single-\(A_2\) derived Levi in simply laced simple groups.

| Ambient type | Generic regular fiber | Excess |
|---|---|---|
| \(A_n\) | empty | empty set |
| \(D_n,\ n\ge4\) | nonempty, pure dimension 6 | \(\{0\}\) |
| \(E_6,E_7,E_8\) | nonempty, pure dimension 6 | \(\{0\}\) |

In \(A_n\), write the traces of the defining matrix and its inverse as \(zx+T\) and \(z^{-1}y+T^\vee\), where \(T,T^\vee\) are the singleton traces. Their product minus one gives \(Q=-1\) identically, including the central determinant constraint. Thus no nonzero target can occur. This recovers the classical excluded three-block case.

In \(D_n\), let \(W\) be the defining residual \(2(n-3)\)-dimensional orthogonal torus representation with trace \(T_0=\sum_{j=1}^{n-3}(u_j+u_j^{-1})\). The full defining restriction is \(zV_3\oplus z^{-1}V_3^\vee\oplus W\); the adjoint is its exterior square. Taking the packets gives
\[
 P_1=z^{-2}+zT_0,\quad P_2=z^2+z^{-1}T_0,\quad C=\chi_{\wedge^2 W}.
\]
Consequently the mixed terms of \(Q\) include every \(-z^{\pm3}u_j^{\pm1}\); the others have no \(z\) dependence. Their exponents span all \(n-2\) central directions, also at \(n=4\). This recovers the classical nonempty three-block answer directly from the same subtraction that gives emptiness for \(SL\).

For \(E_6,E_7,E_8\), take the full-rank regular products \(A_2\times R\), where \(R=A_2\times A_2,\ A_5,\ E_6\), respectively. The connected central torus in question is isogenous to a maximal torus of \(R\). The outside branching is \(V_3\otimes V + V_3^\vee\otimes V^\vee\), with \(V\) respectively a tensor of two defining three-dimensional representations (dual conventions do not matter), \(\bigwedge^2\mathbb C^6\), or the minuscule \(27\). Hence, up to a constant, \(Q=\chi_{\mathrm{Ad}R}-\chi_{V\otimes V^\vee}\). An extremal weight of \(V\otimes V^\vee\) is \(\nu=\lambda-w_0\lambda\) for the highest weight \(\lambda\) of \(V\). In each case it has square length four: for \(A_2\times A_2\) it is the sum of highest roots on both factors; for \(A_5\) it is \(\omega_2+\omega_4\); for \(E_6\) it is \(\omega_1+\omega_6\), with Gram entries \(4/3,4/3,2/3\) on those two nodes. None of its Weyl orbit can cancel against an adjoint root. The orbit spans the reflection representation on each factor because \(\nu\) has nonzero projection to every factor; subtracting reflections on just that factor isolates its span. Thus \(Q\)'s support spans the center. The branching input can be read from [Slansky's branching tables](https://doi.org/10.1016/0370-1573(81)90092-2); the separate simple-reflection audit below derives the result without invoking those decompositions.

To check every embedding, any closed \(A_2\) root subsystem is a Levi subsystem after choosing a generic real vector orthogonal to its span. The ambient roots within that span are exactly its six roots, by the simply laced planar classification. Every Levi is conjugate to a standard Levi. Standard \(A_2\) subsets are diagram edges. Consecutive edges lie in a standard \(A_3\), and its \(S_4\) Weyl group conjugates the corresponding triples. Since the Dynkin diagram is a connected tree, all edges are conjugate. This also covers embeddings related by diagram symmetries in type \(D_4\), without identifying isogeny forms.

**Independent arithmetic check.** The [native exact checker](tools/audit_single_a_branching.py) enumerates roots by simple reflections for all 18 standard exceptional edges. In the coordinates of the omitted simple-root coefficients it groups the roots by derived Dynkin label, verifies the three weights of each standard packet, forms \(Q\) by Laurent convolution, and computes its Hessian at \(z=1\) over the integers. These central coordinates can be implemented using nonzero integer multiples of the fundamental coweights; the coordinate rescaling is a torus isogeny preserving rank. Results:

| Ambient group | Edges | Perpendicular roots | Multiplicity-space dimension | Nonzero, nonconstant exponents of \(Q\) | Hessian at \(1\) |
|---|---:|---:|---:|---:|---|
| \(E_6\) | 5 | 12 | 9 | 48 | negative definite, rank 4 |
| \(E_7\) | 6 | 30 | 15 | 120 | negative definite, rank 5 |
| \(E_8\) | 7 | 72 | 27 | 342 | negative definite, rank 6 |

In particular the identity is an étale point of \(DQ\). It need not itself give a centralizer-exact target. Its role is to certify dominance, after which one intersects the target open with \(Z_K^\circ\). The [prior program](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) establishes nonemptiness for all simply laced single \(A_1\) Levis and several further small families. Its generic-smoothness result covers the quadratic \(A_2\) potentials. Here the explicit support classification and the uniform \(E_6,E_7,E_8\) nonemptiness and purity assertion for all single \(A_2\) Levis are the additional deductions. We make no claim of literature priority.

## A complete positive-excess classification for single \(A_5\) Levis

Let \(G\) be **any** complex simple simply connected group and \([K,K]\) have just one factor, of type \(A_5\). For the adjoint map the complete answer is the following. Number the exceptional diagrams as in Bourbaki; the retained nodes are those in the derived Levi.

| Ambient group and embedding | Excess set over a generic exact target | Dimension when nonempty |
|---|---|---:|
| Classical \(A,B,C,D\) | empty | |
| \(E_6\), all single \(A_5\) | \(\{2\}\) | 32 |
| \(E_7\), retained \(24567\) or conjugate | \(\{1\}\) | 31 |
| \(E_7\), retained \(13456\) or \(34567\), or conjugate | empty | |
| \(E_8\), all single \(A_5\) | \(\{0\}\) | 30 |

The other exceptional groups do not contain a Levi of this type. In fact these emptiness and dimension statements hold for **every** \(h\) with the indicated centralizer. Every nonempty quotient fiber on a finite torus cover is a disjoint union of affine spaces of the asserted excess dimension. The group fiber statement asserts purity and smoothness and does not specify the number of components after descent.

To prove the table in the exceptional series, take the five \(SL_6\) characters \(x_1,\ldots,x_5\). Eliminate the endpoint pair as above. There are always three interior multipliers \(x_2,x_3,x_4\), with coefficients \(P_2,P_3,P_4\). In the nonempty cases the active coefficients, on finite torus covers, are assembled from
\[
 W(t)=t+t^{-1},\qquad
 S(a,b)=a+b+(ab)^{-1},\qquad
 T(a,b)=a^{-1}+b^{-1}+ab .
\]
The three packets in order are
\[
 (0,W,0)\quad(E_6),\qquad (S,0,T)\quad(E_7),\qquad
 (S,W,T)\quad(E_8).
\]
These identities allow interchanging the dual pair \(S,T\) and Weyl permutations. The active variables give a full-rank isogeny on the central torus; \(t\) is independent of \(a,b\) in \(E_8\). The character \(Q\) that remains after completing the endpoint product need not be constant.

The equation \(W=0\) has two simple roots on \(\mathbb C^\times\). The two equations \(S=T=0\) specify ordered determinant-one triples with characteristic polynomial \(u^3-1\). They are its six orderings, all with distinct entries. The elementary-symmetric map on the determinant-one torus is étale there by the Vandermonde determinant. Thus in every displayed model the common central zero scheme is finite étale, nonempty, and the gradients of the \(s\) active coefficients span all central cotangent directions. This remains true after any torus isogeny. At each such point the central equations
\[
              \sum_{i=2}^4 x_i\,DP_i=c-DQ
\]
solve uniquely for all \(s\) active multipliers, for **each** \(c\). The others are free. This is elimination over the product of residue fields of the reduced central zero scheme and gives the actual equations with multiplicities. Exactly \(3-s=2,1,0\) independent coordinates remain. The regular conjugacy-orbit dimension is \(30\) throughout. In both other \(E_7\) restrictions the packet \(P_2\) is a single Laurent monomial with coefficient one. It is a unit everywhere, so the critical ideal is the unit ideal. The embeddings cannot be identified by comparing just the abstract derived Dynkin diagram.

Here are two checks on the branching data. The \(E_6\) adjoint restricts to \(A_5\times A_1\) as the two adjoints and \((20,2)\), where \(20=\bigwedge^3 6\). For the indicated regular \(A_5\times A_2\) in \(E_7\) the remaining terms are \((15,3)\) and its dual, with \(15=\bigwedge^2 6\). In \(E_8\) one may first restrict to \(E_6\times A_2\), then use \(E_6\supset A_5\times A_1\). Besides the three adjoints, the result has \((20,1,2)\), \((15,3,1)\) and its dual, and a defining \(6\) tensored with \(3\) or \(3^\vee\) and \(2\), together with its dual. The latter two terms affect only the eliminated endpoint coefficients. This reproduces the displayed active packets. [Branching tables, Slansky](https://doi.org/10.1016/0370-1573(81)90092-2)

Independently, the [simple-reflection checker](tools/audit_single_a_branching.py) traverses **every** standard path of length five vertices in \(E_6,E_7,E_8\). It reads the exterior highest weights from every ambient root in every center degree; this does not assume two embeddings with equal abstract types are conjugate. The counts of the three multiplier weights are \((0,2,0)\) on one \(E_6\) path, \((3,0,3)\) on \(24567\) and \((1,2,1)\) on the two remaining \(E_7\) paths, and \((3,2,3)\) on all four \(E_8\) paths. Every triple in \(P_2\) sums to zero, two of its weights are independent, and \(P_4\) is its dual. Every two-element \(P_3\) in the nonempty models is an opposite nonzero pair independent of that triple when present. These exact rank checks give the finite isogenies used in the proof. For instance the three exponent vectors of \(P_2\) on \(E_7\)'s retained \(24567\) in omitted-coefficient coordinates are \((-1,-1),(0,-1),(1,2)\). No numeric evaluation is needed to infer dominance.

In a classical group a single \(A_5\) factor is a defining \(GL_6\) block, allowing the dual choice in even orthogonal type. In type A the adjoint is the product of the two defining traces minus one, so completing the endpoint product leaves a constant and forces all central targets to zero. In \(B,D\) the exterior square of this \(GL_6\) block contributes a single central monomial times \(x_2=\chi_{\wedge^2 6}\). No other summand supplies \(x_2\): the dual square uses \(x_4\), and the cross terms use endpoints or their product. In \(C\) the symmetric square gives \(x_1^2-x_2\) with the same monomial coefficient, again with no other \(x_2\) term. Thus the \(x_2\)-derivative is a unit in all three types, even in the presence of singleton blocks. This verifies the classical exclusion on the same family directly from branching. The [previous classical classification](CLASSICAL_ADJOINT_FIBERS.md) gives the same results.

The \(E_6\) outcome is the earlier contact theorem. The previous [all-simple generic smoothness proof](ADJOINT_GENERIC_FIBER_THEOREM.md) includes the \(E_7,E_8\) quadratic models without deciding their classification here, and the [subsequent critical-value theorem](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) did not supply this single-\(A_5\) family calculation. The multiplier identities predict both the additional exceptional excess-one family and its disappearance in \(E_8\).

## Equal central characters with different answers

Consider two proper maximal Levis in rank five. In \(B_5\) take the inverse image in \(\operatorname{Spin}_{11}\) of \(GL_4\times SO_3\). In \(C_5\) take \(GL_3\times Sp_4\) in \(Sp_{10}\). In the primitive connected central parameter \(z\), **the entire central adjoint character is the same**:
\[
          19+12(z+z^{-1})+6(z^2+z^{-2}).
\]
Indeed the \(B\) block cocharacter has ambient coordinates \((1,1,1,1,0)\), primitive in the even-sum coroot lattice of simply connected type \(B_5\). The \(C\) cocharacter \((1,1,1,0,0)\) is primitive in \(\mathbb Z^5\). In both cases the successive multiplicities are the dimensions of the zero-grade Levi, the defining tensor block, and either the exterior or symmetric square block. Thus the central weights including their multiplicities and zero term, the ambient rank and dimension, the central rank, and the expected orbit dimension all agree.

Nevertheless the generic \(B_5\) regular fiber is nonempty and pure of dimension 14, while the \(C_5\) regular fiber is empty. Here is a direct verification, independent of looking up the two outcomes in the [classical block theorem](CLASSICAL_ADJOINT_FIBERS.md).

For \(B_5\), use the \(SL_4\) exterior characters \(x,y,v\) in increasing degree and write \(t\) for the defining \(SL_2\) trace, \(w=t^2-1\) for the defining \(SO_3\) trace. From the exterior square of the eleven-dimensional defining orthogonal representation,
\[
 \Phi_B=xv+w+w(zx+z^{-1}v)+(z^2+z^{-2})y.
\]
Eliminating the endpoint pair leaves \(w-w^2+a(z)y\), where \(a=z^2+z^{-2}\). The derived equations are \(2t(1-2w)=0,\ a=0\). They have simple zeros. At \(a=0\), \(Da=2(z^2-z^{-2})\ne0\), so the central equation uniquely fixes \(y\) for every target. Thus the cover has a finite reduced nonempty quotient fiber. For a centralizer-exact \(h\), passage to the group adds \(19-5=14\) dimensions. In particular no positive-excess component was discarded.

For \(C_5\), write \(x,y\) for the standard and dual \(SL_3\) characters, \(t,v\) for the fundamental \(Sp_4\) characters. From the symmetric square of the ten-dimensional defining symplectic representation,
\[
 \Phi_C=xy+(t^2-v-1)+t(zx+z^{-1}y)
               +z^2(x^2-y)+z^{-2}(y^2-x).
\]
Its \(v\)-derivative is the constant \(-1\). No regular point exists over a centralizer-exact target. Taking just dimensions of the graded pieces has lost the \(Sp_4\) fundamental-coordinate obstruction, as well as the linear multiplier in the orthogonal example. The test using the full branching character distinguishes the pair.

All computations use the smooth fundamental-character quotient on the group regular locus. The surjectivity and smooth relative dimension \(\dim K-\operatorname{rk}G\) and the centralizer-exact identification are supplied by the [actual critical presentation](GENERAL_CAYLEY_FIBER_CRITICAL.md). The finite central isogenies are étale in characteristic zero. The arguments solve the quotient critical scheme before taking its regular group lift; they do not demand that representatives be semisimple or that the central source stay away from the zeros of a packet coefficient.
