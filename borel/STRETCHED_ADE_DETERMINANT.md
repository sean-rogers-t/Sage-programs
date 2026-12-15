# A uniform determinant theorem for independent sets of labels

Let \(R\) be irreducible simply laced of rank \(r\ge4\). Write \(D\) for log differentiation on a torus, and \(\omega_i\) for the usual fundamental weights. Fix an integer \(m\ge2\) and
\[
 \nu=\sum_i d_i\omega_i,\qquad d_i\in\mathbb Z_{\ge0},
 \qquad d_i d_j=0\quad\text{on every Dynkin edge}.
\]
Thus the support of \(\nu\) is any independent set of nodes, with unrestricted multiplicities. Consider the irreducible character of highest weight \(\lambda=(m-1)\rho+m\nu\). By the Weyl formula it is
\[
 \Phi=\Theta\,\chi_\nu(t^m),\qquad
 \Theta=\chi_{(m-1)\rho}
    =t^{(m-1)\rho}\prod_{\beta>0}S_{m-1}(t^{-\beta}),
 \qquad S_l(x)=1+\cdots+x^l .
\]

**Theorem.** The Hessian determinant \(\det D^2\Phi\) is \(\Theta^{r-2}\) times **one reduced irreducible component**, up to units, even on the simply connected torus. This holds likewise on every connected torus isogeny above the effective torus, removing Laurent units where appropriate. Every string divisor removed in \(\Theta\) maps into a root line.

This is a project deduction. It includes every single stretched fundamental multiple in A,D,E, every combination of terminal labels in these ranks, and other supports with no adjacent active nodes. The proof combines a path identity from the Weyl numerator with a comparison of local orders against entire two-variable Newton polygons. We do not assume generic weight coefficients.

**Use in geometric monodromy.** The [Springer–Cayley construction](https://arxiv.org/abs/math/0109066) takes the [torus form](https://arxiv.org/abs/1701.01538) \(F=D\Phi\), up to scalar in compatible coordinates. Whenever [stretched vertex separation](STRETCHED_VERTEX_SEPARATION.md) or its [exterior node extension](STRETCHED_COLUMN_NODES.md) applies, the theorem gives the unique nonconical branch and the effective group on \(M\) inverse points. This is \(S_M\), except in the self-dual case with central character of order two. There the group allows all permutations of the central twisted inversion pairs with even total flips. The deduction uses the [nonproper locus bound](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) and the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md), as detailed for [stretched rows](STRETCHED_ROW_DETERMINANT.md). As there, on any connected torus cover one gets all deck-orbit permutations and all shifts with trivial abelianized total, up to the choice of origins. Additional totals require separate work. This includes the D exterior columns under the stated residual node hypotheses, **including length \(r-1\)** with its two active fork leaves. The determinant theorem does not itself separate simultaneous folds for general inputs.

## Reduction and conventions

Write \(P_i=\lambda_i+1=m(1+d_i)\) for the shifted **Dynkin labels** and \(a_i>0\) for the coefficients of \(\lambda\) in simple roots. A position with \(d_i>0\) is active. For empty support use the [Weyl-vector theorem](RHO_MULTIPLE_MONODROMY.md). In all cases use its vertex and winding arguments, or their formulation in the row proof. Strictly positive labels give the same vertex initial polynomial in \(x_i=t^{-\alpha_i}\), proportional to
\[
                         \sum_i a_i^2\prod_{j\ne i} x_j .
\]
The determinant after the asserted string division and monomial removal is polynomial in these coordinates. Indeed the root strings give rank at most two on their simple zero components, and every monomial of the original normalized determinant uses at least \(r-1\) distinct variables by the independent-column expansion. Division by strings of constant term one preserves the latter condition. The initial polynomial singles out one distinguished factor common to all chambers, of multiplicity one. Any further factor must have a nonzero root along an edge, possibly at another chamber. Once such extra factors are excluded in the root-coordinate ring the winding loops at the vertex prove the conclusion also on every connected cover.

Use \(x=x_i\) along an edge, \(y_j=x_j,\ j\ne i\) transverse to it. Write
\[
        f=\Phi/t^\lambda,\quad
        L_j=1+x\quad(j\sim i),\qquad L_j=1\quad(j\not\sim i).
\]
As in the row proof \(f=S_{P_i-1}(x)(1+\sum_j L_j y_j)+O(y^2)\). The edge determinant form and the local argument excluding roots of the central log curvature off the unit circle apply unchanged. They leave two possibilities for an additional root.

1. A **genuine transformed zero**, with \(i\) active and
   \[
                   x_0^{P_i}=1,\qquad \xi=x_0^m\ne1 .
   \]
2. A **shared layer** root \(x_0=-1\) where \(i\) has at least two neighbors.

We first develop a path calculation at genuine zeros, treating the shared root last. All coordinates are local at this edge and all estimates below are in characteristic zero.

## A path identity for arbitrary shifted labels

The identity here only requires \(P_i\ge2\). Let \(N\) be the Weyl numerator with leading monomial removed. For each \(j\ne i\) put \(Y_j^*=y_j^{P_j}\). On the graph obtained by deleting \(i\), use the signed independence polynomial
\[
                A(Z)=\sum_{S\ {\rm independent}}(-1)^{|S|}\prod_{j\in S} Z_j .
\]
Then, **modulo the ideal generated by all \(y_j^{P_j+1}\) for \(j\ne i\)**,
\[
      N=A(Y^*)-x^{P_i} A\big((x^{\mathbf1_{j\sim i}P_j}Y_j^*)_j\big).       \tag{1}
\]
Indeed apply the reflections of a reduced word in order to \(\lambda+\rho\). At each step the deficit increases in the reflected coordinate by a strictly positive integer, by positivity of the corresponding inverse image of the simple root. At first use of \(j\) the increase is \(P_j\) plus all accumulated deficits at its neighbors. Thus every transverse position used within the bound is used exactly once and has no earlier neighbor. These used positions form an independent set. The free reflection \(i\), if present, can be put last. Indeed all neighbors used must precede it, and two uses would need an intervening neighbor. This gives exactly the two terms indexed by each independent set in (1), with the indicated signs.

The squarefree coefficient of \(\log A(Z)\) on any nonempty simple path is \(-1\). To see this restrict to the path, numbered in order, and write \(A_j=A_{j-1}-Z_j A_{j-2}\) for the polynomial on the first \(j\) vertices, with \(A_0=A_{-1}=1\). The first power of the last variable in the logarithm has coefficient \(-A_{j-2}/A_{j-1}\). Iterating the quotient recursion gives coefficient \(-1\) for the whole path.

Fix a nontrivial root \(x_0\) of \(x^{P_i}=1\), and use the analytic coordinates
\[
        w=f,\qquad x=x_0\exp X(w,y),\qquad X_0(y)=X(0,y).
\]
The edge root is simple and the Weyl denominator is a unit. For \(j\ne i\) put
\[
        U_j=\prod_{l\ {\rm on\ the\ path}\ i\to j,\ l\ne i} y_l^{P_l}.
\]
Every term of \(X_0\) involving \(j\) is divisible by \(U_j\). Indeed setting any intervening variable to zero splits the normalized Weyl numerator into independent parabolic factors by the reduced-word description. The implicit root then depends only on the component containing \(i\), since the others are units. Also no exponent strictly between zero and \(P_l\) occurs at \(l\) in the numerator, hence none in the implicit solution.

Let \(v\) be the **first** position after \(i\) on the path to \(j\). Then
\[
                      [U_j]X_0=\frac{x_0^{P_v}-1}{P_i}.              \tag{2}
\]
Indeed at \(N=0\), (1) gives \(P_i X_0\) as the difference of the two log independence polynomials to the indicated precision. When computing the path coefficient one may replace the \(x\)'s in the second polynomial by \(x_0\). Any occurrence of \(X_0\) using \(j\) already requires the entire path. If the explicit monomial uses \(j\) instead, any connected-support log term that depends explicitly on \(x\) and reaches \(j\) must also contain the entire path. Here log coefficients vanish on disconnected support by factorization. Thus the replacement introduces no contribution, and the path coefficient \(-1\) gives (2).

In our setting at a genuine transformed zero every immediate neighbor of \(i\) has shifted label \(m\). Hence **all** the path coefficients in (2) are the same nonzero number \((\xi-1)/P_i\). Positions farther along a path may themselves be active and have larger shifted labels. Formula (2) handles them without any ordinary character multiplicity assumption.

## Genuine zeros away from shared layers

Take \(y=\epsilon Y\) with independent directions. Use the following local consequence of (1)–(4) of the row proof and its [simultaneous extension](STRETCHED_A_COLUMN_DETERMINANT.md). We spell out how it works with arbitrary path costs, and then give the additional polynomial arguments needed at a fork.

Put
\[
 \begin{gathered}
 B_*=(x\partial_x f)(x_0,0),\quad s_j=\deg U_j,\quad
 c_j=B_* P_j^2[U_j]X_0,\quad D_j=L_j(x_0)Y_j,\quad N_0=r-1 .
 \end{gathered}
\]
At an attained cost \(s\), let \(T=\{j:s_j\ge s\}\), \(A_s=\{j:s_j=s\}\). Set \(w=\epsilon^{s-1}Z\). If \(|T|\ge2\), after earlier pivots the limiting determinant, up to a nonzero factor and a parameter power, is
\[
      \sum_{j\in T}a_j^2\prod_{l\in T,\ l\ne j}g_l,\qquad
       g_j=ZD_j-\mathbf1_{j\in A_s}c_j U_j(Y).                     \tag{3}
\]
Indeed in the log frame keeping \(f\) fixed the sheared angular block is of the form \(-B X_0''+wT_*\) as in the row proof. Here \(B=x\partial_x f\) tends to \(B_*\), the derivatives are angular log derivatives, and \(T_*/\epsilon\) on the height hyperplane tends to the restriction of \(\operatorname{diag}(D_j)\). This last assertion uses just the first layers of \(f\). Each earlier pivot sees the diagonal from its path monomial. Terms reaching a later position already have at least that later cost in \(X_0\), and positions of equal cost are incomparable along paths. Thus the leading earlier blocks are invertible diagonal by (2), and eliminating them preserves the subsequent leading terms, the correction having strictly higher order. The mixed column with the first direction tends to a nonzero multiple of the tail heights. Expanding by that direction gives the restriction of the displayed diagonal \(g\) to their orthogonal hyperplane, which is (3).

At most one \(D_j\) is zero here. A zero requires \(i\) terminal with \(x_0=-1\), and then it occurs at the unique first position. After removing the common \(\epsilon^{N_0-1}\) the edge expansion gives exactly \(N_0-1\) small roots in \(w\) by preparation. Every simple nonzero root of (3) yields an actual small root with that leading coefficient at order \(s-1\). An extra factor with this edge zero would also prepare as a monic polynomial in \(w\) of positive degree with analytic coefficients in \(y\), selecting some of the small roots. Every coefficient of the sum of selected roots as a series in \(\epsilon\) must thus be polynomial in the \(Y\)'s. Moreover at the earliest selected scale the nonzero leading terms selected must form the roots of a monic polynomial over the direction field. This follows from scaling the prepared polynomial, taking its limit and dropping any zero roots. These arguments may be made over the formal direction field.

### Nonfinal scales

Here \(T\setminus A_s\ne\varnothing\). In the single case with \(D_j=0\), (3) gives one simple nonzero root \(c_j U_j(Y)\sum_{l\ne j}a_l^2/D_l\,/a_j^2\), which has a later-coordinate pole. Otherwise put
\[
             p_j=c_j U_j(Y)/D_j\quad (j\in A_s),\qquad
             b_j=a_j^2/D_j,\qquad W=\sum_{j\in T\setminus A_s}b_j .
\]
After discarding zero roots the polynomial is
\[
       W\prod_{j\in A_s}(Z-p_j)
           +Z\sum_{j\in A_s} b_j \prod_{l\in A_s,\ l\ne j}(Z-p_l). \tag{4}
\]
It has degree \(|A_s|\) and is irreducible over the direction field. Indeed \(W\) can replace a free later direction by an invertible rational substitution and the equation is primitive linear in \(W\), by evaluating at the distinct nonzero \(p_j\). They are distinct since each uses a positive power of its own new direction and none of the others. Thus all these roots are simple, and any earliest selection here takes all of them. Their sum has a pole at \(W+\sum b_j=0\), with sums outside \(W\) over \(A_s\). Its numerator there equals \(-\sum b_j p_j\), which is nonzero. Indeed \(L_j(x_0)\) is common among the simultaneous positions. All immediate neighbors arrive together, and every later layer is one. Hence the scalar coefficients of the monomials in this sum are positive real multiples of a common nonzero number by (2). The pole occurs with all directions nonzero by solving for a later variable generally. This excludes selection here.

### Final scale with two positions

The final positions are leaves. If there is only one there is no new root. For two, number them \(1,2\) locally. The unique simple root is
\[
             (a_2^2 c_1 U_1+a_1^2 c_2 U_2)/(a_2^2 D_1+a_1^2 D_2).
\]
It has a pole by the independence of preceding monomials, unless the leaves have the same parent. Indeed setting the denominator to zero relates only the two leaf directions, which occur in neither preceding path.

If the leaves have the same parent they have equal shifted labels \(h\) by the tie. The whole diagram with labels is symmetric under exchanging them. Their heights therefore agree, say \(b\), and their layers are one, since a final pair cannot both be immediate neighbors in the present ranks. Apart from a scalar and the common preceding path monomial the root is
\[
                      (Y_1^h+Y_2^h)/(Y_1+Y_2).
\]
For even \(h\) there is a pole. For odd \(h\) use the next coefficient argument for the D fork in the row proof. Here \(m\) is odd, hence at least three. All cost gaps are at least three and every exponent in \(X_0\) is divisible by \(m\) since it is obtained from the transformed character. Thus earlier Schur corrections and higher implicit terms are negligible through relative order one. Just as there, the tail mixed column is proportional to \((b-\epsilon Y_1,b-\epsilon Y_2)+O(\epsilon^2)\), and the angular log Hessian of \(B\), divided by \(\epsilon\), on those two positions has diagonal
\[
           Y_l+\epsilon(2Y_l^2+\gamma Y_l)+O(\epsilon^2),
\]
with off-diagonal of order at least two. Indeed the angular Weyl numerator and the implicit shift give no corrections in degree two, so only denominator terms contribute. There is no mixed leaf term of degree two since their common parent is a transverse position. The coefficient \(\gamma\) from other positions is common by the exchange symmetry. The quotient calculation of the row proof now uses \(h\) as the leaf exponent. On \(Y_2=-Y_1\) the numerator before dividing by the leading denominator for the next quotient is \(4b(1-h(b+1))Y_1^{h+1}\ne0\). The common unit and path monomial do not remove this pole. Thus no selection works here either.

### Final scale with three positions

There are at most three leaves in these diagrams. In a triple tie the equation after discarding units is
\[
                 H(Z)=\sum_{j=1}^3 b_j \prod_{l\ne j}(Z-p_l)
\]
using the same notation as (4). This quadratic is irreducible over the direction field. Here is a local test proving that its discriminant is nonsquare.

Fix general nonzero earlier variables and \(Y_2\). Choose a nonzero \(Y_1\) with \(p_1=p_2\), which is possible with simple dependence since \(p_1\) uses a positive power of \(Y_1\) and \(p_2\) is independent. Put \(t=p_1-p_2,\ s=Y_3,\ u=Z-p_2\). Multiply \(H\) by \(1/b_3\). Since \(p_3=0\) at \(s=0\), its quadratic initial part in \(u,t,s\) is
\[
               u(u-t)+s(\alpha u+\beta(u-t))
\]
with \(\alpha,\beta\ne0\), using the simple zero of \(1/b_3\). The leading discriminant is \((t+(\beta-\alpha)s)^2+4\alpha\beta s^2\), a product of distinct linear forms. It cannot be the leading term of a square, even in the local fraction field. One may equally take the earlier variables and \(Y_2\) as indeterminates and make the simple choice of \(Y_1\) over their algebraic closure. This proves irreducibility.

The sum of both roots has a pole on \(\sum b_j=0\) unless \(\sum b_j p_j\) vanishes identically there. If the preceding monomials are not all the same at least one is distinct from both others, so varying the earlier positions rules this out. If all are the same the three leaves have a common parent. It must be the active center of \(D_4\). All three shifted labels are \(m\), their heights agree and the layers are the same. At \(Y_1=Y_2=1,\ Y_3=-1/2\) one has \(\sum b_j=0\) while \(2+(-1/2)^{m-2}\ne0\). This proves the pole also in the triple case.

Counting \(|A_s|\) simple nonzero roots per nonfinal scale and \(|A_s|-1\) at the final one exhausts \(N_0-1\). The coefficient tests exclude every extra factor here.

## Shared layers with unit transformed character

Now take \(x=-1\) with \(p=2\) or 3 neighbors, and suppose the normalized transformed character is a unit. Let \(P=P_i\). The pure square coefficients \(b_j\) in the regular logarithm \(\log(f/S_{P-1})\), at the point with all transverse variables zero, are
\[
                  b_j=1-\mathbf1_{P_j=2}(1+2/P).
\]
As in the [B,C unit test](STRETCHED_BC_DETERMINANT.md), this follows from denominator strings and the two reflected numerator terms at transverse exponent two when present. In that case \(m=2\) and \(P\) is even. Set \(\tau=1\) for even \(P\), \(\tau=1+4/(P^2-1)\) otherwise, and \(c_j=4b_j+2\).

For two neighbors use exactly the B,C unit test with no double bond. For odd \(P\), \(c_j=6\) and its test is positive for all positive heights. For even \(P\), keep the extra variables general and vary a single extra node adjoining one neighbor. Such a node exists since \(r\ge4\). The derivative of the rescaled pure square coefficient is \(-2b_j\ne0\), and the rescaled mixed coefficient is unchanged through first order. Indeed just an A3 path is involved to that order, even in a larger branched diagram. The same displaced primitive quadratic excludes the extra root.

### Three neighbors

Use local names \(1,2,3\) for the neighbors and \(a\) for their height vector. Recall the calculation at (6) of the Weyl-vector proof. Eliminate the other (ordinary first-layer) positions and the central direction. In displacement \(w=x+1\) and neighbor variables \(y\), the resulting initial form, after their pivot factors and up to scalar, is
\[
 Q=a^t\operatorname{adj}(B)a,\quad
 B=\operatorname{diag}\big(y_j(V+c_j y_j)\big)-\tau yy^t,\quad
 V=w-\sum y_j.                                                     \tag{5}
\]
The undivided terms through quadratic neighbor order generating (5) are \(w\sum y_j+\sum b_j y_j^2-\sum_{j<l}y_j y_l\) in the regular logarithm. The root spanning two neighbors through the center is their three-node interval. Terms with one neighbor and one extra position cancel in degree two by central reflection. Thus these inputs hold in every diagram here. For \(m\ge3\) one has \(c_j=6\) and the three-neighbor proof there applies for all heights.

For \(m=2\) we give the local factor test in detail. Keep all other positions small and generally nonzero, including the possibility that none exist. At \(y=0\) the center separates from these other variables. Its double log pole is canceled by the two remaining string factors, and the other log Hessian block is generically invertible. The first layers \(w T_j y_j\) of the regular logarithm use units \(T_j\) independent of \(x\), by central reflection and absence of exponent one in numerator deficits. Rescale \(y_j\) by \(T_j\). The quadratic neighbor coefficients now depend regularly on the other variables and at their origin recover (5) with \(\tau=1\). The three-neighbor form at these displaced points is obtained, just as for two, by contracting the adjugate of the neighbor Hessian of the \(w y_j\) and quadratic log terms. The mixed entries into other variables from neighbors have order at least two, those from the center at least one, so this leading calculation is unchanged. We keep using \(Q\) for this varying quartic form. Its \(w^2\)-coefficient is
\[
                         E(y)=\sum a_j^2\prod_{l\ne j} y_l .
\]

A proposed extra factor must give a monic-in-\(w\) homogeneous factor of \(Q\) of degree one or two at these points. Here is the order argument. At the original edge the extra factor has order \(b=1\) or \(2\) in \(w\), by the edge formula. The distinguished factor vanishes to order at least two in the ideal of the three neighbors, since the residual determinant does and all extra factors are units at the chamber vertex. This ideal order follows by comparing coefficients near the vertex and extends identically along the slice. Thus the proposed factor restricted to \(y=0\) divides all coefficients of degree two in \(y\) of the full residual determinant. There, away from the central root at first, each coefficient for a pair of neighbors comes from the two first layers, the missing height squared and the log Hessian determinant in the center and other directions, along with the character powers and string division. This is again the missing-row adjugate calculation. Canceling the central double pole gives exactly \(w^2\) times a unit in \(w\) near zero, up to nonzero factors independent of \(w\) at general other variables. Thus all \(b\) zeros persist precisely at zero as the other variables vary. At a displaced point the proposed factor has total initial order at most \(b\), and its complement at most \(4-b\), by this degree-two coefficient and the neighbor ideal order. Their orders must sum to four since the leading determinant is \(Q\) up to a unit. Hence the extra factor has an initial form containing a pure \(w^b\), as asserted.

On a coordinate section \(y_l=0\), after the monomial and scalar, (5) gives the quadratic
\[
        (V+(c_i-1)y_i)(V+(c_j-1)y_j)-y_i y_j
\]
for the other two local indices \(i,j\). It has rank three if \((c_i-1)(c_j-1)\ne1\). A single such section rules out a degree-one monic factor. If a degree-two one exists, the complementary form must be exactly \(E(y)\) since it is the top coefficient in \(w\). At (5) divisibility by \(E\) would require
\[
                   \sum (c_j-1)a_j^2=2\sum_{j<l}a_j a_l.            \tag{6}
\]
Indeed in the monic quotient the \(V\)-coefficient is \(\sum(c_j-1)y_j\) by the coordinate sections. Compare \(V y_1 y_2 y_3\).

Whenever an extra position exists, vary the one immediately beyond some neighbor \(j\), specializing all other extra positions to zero **in the coefficients**. The rescaled \(b_j\) then has nonzero derivative \(-2b_j\) at the origin and all other rescaled coefficients are unchanged to first order. As in the two-neighbor calculation this uses only single-bond paths. In particular each pairwise mixed coefficient stays \(-1\) through first order. Thus (6) cannot persist, by differentiating its coefficient comparison. Also some coordinate section has rank three generically. Indeed if the two involving \(j\) had rank less than three even at the origin, each corresponding \(c_l-1\) would be nonzero, and the variation of \(c_j\) alone makes the rank determinant have nonzero derivative. This excludes both degrees at general displaced points.

### The central edge of \(D_4\) at stretch two

There are no extra positions. For inactive center \(c_j=6\) at every active leaf and \(-2\) at the others. Every pair section has rank three. If none or all are active then (6) fails by sign or the elementary square bound. With a single active leaf the two other heights coincide and (6) would force the rational ratio \(t\) of the active height to that common height to solve \(5t^2-4t-8=0\), impossible. With two active leaves their heights \(a,b\) exceed the inactive height \(h\) since for any leaf \(l\), \(2a_l-a_{\rm center}=\lambda_l\). Thus \(5a^2+5b^2-2ab>3h^2+2ah+2bh\), contradicting (6).

For active center, all leaf heights are equal, and \(c_j=c=2-4/(1+d_i)<2\). Equation (6) would require \(c=3\), so only degree one remains. The sections exclude it too unless \(c=0\), that is, \(d_i=1\).

In this last case only the center is active. All other possible edge roots have already been excluded, since \(m=2\) precludes any shared genuine zero. Take the product of **all** additional factors, with multiplicities. The degree-two exclusion applies to the product too. Thus its only edge degree is one at the center, all others zero. As in the Newton degree argument of the B,C proof, the exponent polytope centered at its barycenter is the orbit hull of the corresponding fundamental weight. Indeed the product is Weyl stable up to a monomial, has a unique maximum throughout the chosen chamber, and its edge degrees are the labels by reflection. In this \(D_4\) case the weight is the highest root. Up to a monomial the product is Weyl invariant since its values on vertex coefficients include a fixed vertex for each simple reflection except possibly the center. For the central reflection the two endpoint coefficients agree since the normalized degree-one edge polynomial is \(1+x\).

Restrict to any A3 face containing the center and two leaves. The face orbit hull is that of the middle fundamental weight of A3, since the maximizing chambers give precisely the orbit for the three reflections. Its only lattice points in the corresponding weight coset are the orbit itself, as seen from the zero-one vectors of sum two. Thus the proposed product restricts, up to scalar and monomial, to \(e_2(t_1,t_2,t_3,t_4)\), using the four vector letters on this face.

This contradicts a direct rational evaluation. On setting the missing leaf variable to zero, the original determinant up to monomials is proportional to
\[
             f_{\rm face}^4\det D^2\log f_{\rm face}.
\]
Indeed the log Hessian of the normalized character has zero missing row there and the missing component of the log gradient of the full character is the nonzero negative height. The face character, up to a monomial, is
\[
                  \prod_{j<l}(t_j+t_l)\ e_2(t_1^2,t_2^2,t_3^2,t_4^2).
\]
At \((1,2,3,-11/6)\), \(e_2(t)=0\) but this expression is \(-302575/324\). Its logarithmic Hessian determinant on the first three log directions, freezing the fourth, is
\[
                    -24296184352934412336/39098314029604375 .
\]
These directions are a basis modulo common dilation. The strings are nonzero. Thus the proposed factor cannot divide the restriction. This finishes the unit cases.

## Shared layers at genuine zeros

Here \(m\) is odd, \(i\) active, \(d_i\) odd and every neighbor inactive. Thus the cases below have \(m\ge3\). Put \(D_0=P_i/2\), and scale \(w=f=D_0\epsilon Z\). Use \(Y\) just for the \(p=2\) or 3 neighbor directions in the following matrix, and \(a\) for their heights. Put \(S=\sum Y_j,\ c=9/D_0\) if \(m=3\), \(c=0\) otherwise. Define
\[
 H(Z,Y)=a^t\operatorname{adj}
       \left(\operatorname{diag}
          (Y_j[Z^2+Z(6Y_j-S)-cY_j^2])-ZYY^t\right)a .            \tag{7}
\]
The full limiting determinant at this scale, up to a nonzero factor independent of \(Z\), is
\[
                             Z^{N_0-p}H(Z,Y) .
\]
Here the extracted power of \(\epsilon\) is \(2(N_0-p)+3(p-1)\).

For clarity, this is the two-neighbor calculation (8) in the B,C proof with all \(p-1\) null directions retained. In the expansion of \(X\) the terms involving these neighbors through order three at \(w=O(\epsilon)\) are
\[
 (w/D_0)^2\sum y_j
   +(w/D_0)\left(\sum y_j^2-\sum_{j<l}y_j y_l\right)
   -\mathbf1_{m=3}\sum y_j^3/D_0 .
\]
Indeed (2) gives the pure terms at \(w=0\), as \(P_j=m,\ \xi=-1\). The other terms follow by implicit inversion of the edge string with regular denominator factors through quadratic order. The numerator has no transverse exponent below three. In that regular log expansion the neighbor linear coefficient is \(x+1\), and the mixed terms with nonneighbors cancel at \(x=-1\). These are the same interval counts as for (5). Angular log differentiation preserves the omitted orders.

Use the sheared Hessian frame of the row proof and pivot on the first direction and a neighboring direction not in the height hyperplane. This pivot is a unit. On the \(p-1\) dimensional space supported on neighbors and perpendicular to their heights the mixed column with the first direction has order at least two by vanishing first layers. The sheared angular block is of order two and rows from this subspace have order at least three. Its restriction there through order three is the log Hessian in the last display times a unit, since the shear terms in the corresponding entries have order at least \(w\epsilon^4\) by these same first-layer vanishings. The pivot correction has higher order there and mixed entries with the other remaining directions stay of order at least three. This follows also directly from the two-by-two inverse, whose first diagonal entry has order at least two. On the \(N_0-p\) complementary directions of the height hyperplane projecting onto the nonneighbors, the leading angular block has order two with diagonal proportional to \(Z\) times the corresponding free directions. Thus the leading determinant uses just the restricted order-three block and this further diagonal. Taking its adjugate contraction gives (7).

After removing the edge power \(\epsilon^{N_0-1}\), preparation gives \(N_0+p-2\) small roots, by the common layer multiplicity \(p-1\). This is also the degree of the displayed limit and the difference of the extracted powers. Hence every root is of order at least one, as in the B,C proof. Any proposed analytic factor selecting even one root of order exactly one gives a nonconstant **monic** polynomial factor in \(Z\) of (7) with coefficients polynomial in \(Y\), after dropping zero roots. Indeed scale its prepared polynomial by \(\epsilon\) and take the leading equation. Polynomiality in all directions follows from analyticity at the origin, and a factor of a polynomial independent of the other directions is itself independent of them. We exclude any such factor coprime to \(Z\).

* For \(p=2\) this is exactly the ordinary single-bond version of (8) in the B,C proof. The sum obstruction and, for \(m=3\), the linear-root test there apply unchanged.
* For \(p=3,\ c=0\), after removing \(Z^2\) this is (5) with \(V=Z-S,\ c_j=6,\ \tau=1\). The irreducible quadratic coordinate sections and (6) rule out every monic factor.
* Suppose \(p=3,\ c>0\). On setting \(Y_3=0\) and dividing out \(a_3^2 Y_1Y_2\), (7) restricts to
  \[
  T=(Z^2+Z(4Y_1-Y_2)-cY_1^2)
       (Z^2+Z(4Y_2-Y_1)-cY_2^2)-Z^2Y_1Y_2 .
  \]
  This quartic is irreducible. Indeed in the symmetric variables \(s=Y_1+Y_2,\ t=Y_1Y_2\) it is quadratic in \(t\) with leading coefficient \(c^2\), and the discriminant in \(t\) has a simple factor \(Z\), with coefficient of \(Z\) equal to \(-4c^3s^3\). Hence it is irreducible there. In the resulting quadratic field over \(\mathbb C(s,Z)\), \(s^2-4t\) is nonsquare. Its norm, up to a nonzero scalar, is the specialization at \(t=s^2/4\), proportional to
  \[
             (4Z^2+4sZ-cs^2)(4Z^2+8sZ-cs^2),
  \]
  which has four distinct linear factors since \(c>0\). Adjoining the ordered variables therefore leaves an integral domain, by the monic quadratic for their difference. This proves irreducibility also after returning to \(Y_1,Y_2\).

  A monic factor of (7) would thus have degree four. The leading coefficient of (7) is \(E(Y)\) from the unit test. For a degree-four monic factor to exist, \(E\) must divide also the coefficient of \(Z^3\). But these top two coefficients are exactly those of \(Z^2\) times (5) with \(V=Z-S,\ c_j=6,\ \tau=1\), since the \(c\)-terms enter only at lower powers. Divisibility at this next coefficient would already give (6) by the coordinate-section comparison. It is impossible since \(5\sum a_j^2>2\sum_{j<l}a_j a_l\).

## Conclusion by a face comparison

All remaining candidate edge roots are shared genuine zeros at \(-1\) on active edges. Suppose the product of all extra factors is nonconstant. Use the same Weyl orbit description of its exponent polytope as for the \(D_4\) face test. Some centered highest label \(l\) at an active node \(i\) is positive, and the edge restriction has just the root \(-1\) of multiplicity \(l\). Choose any neighbor \(j\) of \(i\). Its label for this polytope is **zero**, by the independent support hypothesis and the unit exclusions. Thus the two-variable face in \(x,y_j\) has triangle of exponents
\[
                  (0,0),\qquad(l,0),\qquad(l,l)
\]
by the A2 parabolic orbit. At \(x=-1\) the product on this face has exact degree \(l\) in \(y_j\), since there is only one top monomial.

Yet (7) proved that each of the \(l\) prepared roots selected by this product has order strictly greater than one, allowing fractional orders. Since \(w=f(-1,\epsilon Y)=O(\epsilon^2)\), the value of the product there has order strictly greater than \(l\) in general directions. Its coefficients through degree \(l\) therefore vanish identically, including on the two-variable face. This contradiction completes the theorem.

## Independent checks

Run both scripts in this directory.

~~~sh
sage -python tools/audit_ade_path.py
sage -python tools/audit_stretched_determinants.py
~~~

The [path checker](tools/audit_ade_path.py) enumerates the relevant low terms by Weyl matrices in A5, D5 and E6 through E8, including a case of adjacent support for (1)–(2). It compares the full low numerator with (1) and solves its implicit equation degree by degree in a square-zero variable algebra over the rationals, testing (2) along every path from the indicated centers. It also calculates the rational \(D_4\) face obstruction directly and checks the symbolic discriminant and norm used for (7). The [alternant checker](tools/audit_stretched_determinants.py) uses the original Hessian modulo 1009. Its D4 cases now include both branch-point pencils in (7), the triple final tie in (3), and the next coefficient of the two-leaf pole. The checks passed. They test identities underlying the proof and do not replace its generic irreducibility or order arguments.
