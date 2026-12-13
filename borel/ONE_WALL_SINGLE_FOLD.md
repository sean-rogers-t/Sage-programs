# A single folded inverse along every simply laced one-wall family, up to finitely many weights

## Statement

Fix a simply laced irreducible root system of rank \(r\ge5\). Take all dominant integral weights with **exactly one zero Dynkin label**. Apart from a finite set, the vertex branch constructed below has one ordinary fold over a general value, counting on the effective torus modulo deck. In precise terms, the actual critical fiber over such a value consists of this fold, with one extra central twisted inverse precisely when the weight is self-dual of even order modulo the root lattice.

This project deduction extends the [finite-exception theorem](SINGLE_FOLD_SURROGATE.md) to interior walls where the weight polytope has a nonsimple vertex. It leaves the possible finite exceptions unenumerated. It produces a genuine transposition on the packets of inverses. Propagating that transposition to all packets, or identifying a sufficiently large permutation subgroup by another method, is a separate problem on walls.

A terminal zero is covered by the [tangent root basis argument](SIMPLE_VERTEX_SINGLE_FOLD.md). Let \(i\) now be a nonterminal zero. Write \(J\) for all other nodes, \(N\subset J\) for the neighbors of \(i\), and \(L=J\setminus N\). The proof only needs \(|N|\ge2,\ |L|\ge1\), so it also applies to the corresponding rank-four diagrams. In the stated ranks these inequalities hold for every interior zero.

We use the torus logarithmic gradient \(F=D\chi_\lambda\), omitting its fixed trace normalization. Write \(\lambda=\sum a_j\alpha_j\) in simple-root coordinates, \(q=\operatorname{ord}(\lambda\bmod Q)\), and put
\[
    A=\sum_{j\in J}a_j,\qquad B=\sum_{j\in N} a_j=2a_i,\qquad
    \gamma=\alpha_i/2,\qquad
    \beta_j=\alpha_j+{\bf1}_{j\in N}\gamma .
\]
Thus \(\lambda=\sum_{j\in J}a_j\beta_j\). We can assume \(A>1\), excluding at most finitely many weights. Normalize roots to squared length two. The weight \(\lambda\) is not parallel to any root. Indeed a dominant root has at most two positive labels by pairing its simple-root expansion with itself.

## 1. The first two layers

Give \(\alpha_i\) degree zero and the other simples degree one. Use \(x_i=s\) and \(x_j=\epsilon z_j\) for \(j\in J\), with \(x_j=t^{-\alpha_j}\). Also denote \(z_i=s\). The normalized character starts with
\[
   \chi_\lambda/t^\lambda =
        1+\epsilon\left(\sum_{j\in L}z_j+
                             (1+s)\sum_{j\in N}z_j\right)+O(\epsilon^2).
                                                               \tag{1}
\]
The degree-one positive roots are the active simples and \(\alpha_j+\alpha_i\) for \(j\in N\), by the simple bond root string. In the normalized Weyl numerator the degree-zero part is \(1-s\), and every other term has degree at least two. In a reduced word the first active reflection contributes its shifted label at least two times a root of degree one, and all other contributions have nonnegative degree. This proves (1) away from \(s=1\) by the Weyl denominator. As a polynomial identity for the first layers it holds at every \(s\).

Use \(K=\ker\lambda\) in the source, choose \(\nu\) with \(\lambda(\nu)=1\), and write bars for projection onto \(K^*\), realized as the target complement annihilating \(\nu\). In the targets
\[
                    \epsilon^{-A}(R\lambda+\epsilon Y),\qquad Y\in K^* ,
\]
the parameter-zero vertex map from the \(z\)-torus with a local power choice is
\[
 \begin{aligned}
  R&=\prod_j z_j^{-a_j},\\
  U_j&=R z_j(1+s)^{{\bf1}_{j\in N}}\quad (j\in J),\qquad
  S=\sum_{j\in N}U_j,\qquad w=(s-1)/(s+1),\\
  T&=w S,\qquad
  Y=-\sum_{j\in J}\bar\beta_j U_j-\bar\gamma T .
 \end{aligned}                                                     \tag{2}
\]
The first equation means \(R^q=\prod_j z_j^{-qa_j}\), with the power lift recording exactly the value of the vertex monomial on the effective torus. The linear equation for \(Y\) fixes \(T\) and all \(U_j\) up to a common displacement \(U_j\mapsto U_j+a_j d\). Work where \(S\ne0,\ w\ne\pm1\) and all displayed denominators are nonzero. Then \(w=T/S\) determines \(s\), and the leading inverse equations reduce to one equation on this line
\[
           \prod_{j\in J} U_j^{qa_j}
                    \left(\frac{1-w^2}{4}\right)^{q a_i}
                              = R^{q(A-1)}.                           \tag{3}
\]
Indeed \(s/(1+s)^2=(1-w^2)/4\). Conversely (3) and (2) recover exactly the leading inverse, including its power lift. These are local analytic isomorphisms of the corresponding graph, with source and target dimensions both \(r\).

The log derivative of (3) in the displacement parameter, divided by \(q\), gives the critical equation
\[
       \sum_{j\in J}\frac{a_j^2}{U_j}
              +\frac{B^2w^2}{S(1-w^2)}=0 .                           \tag{4}
\]
At \(w=0\), choose general real nonzero \(U_j\) with \(\sum a_j^2/U_j=0\), \(S\ne0\), and the ratios \(U_j/a_j\) for the neighbors not all equal. These choices are possible by solving in a nonneighbor. Choose a nonzero \(R\) by (3). The second log derivative divided by \(q\) is \(-\sum a_j^3/U_j^2\ne0\). Since (3) is smooth also by its radial derivative, projection is an ordinary fold there and on a nearby open with \(w\ne0\).

The full limiting branch normal in coordinates \((R,Y)\) is
\[
  n=((A-1)/R,v),\qquad
  \beta_j(v)=a_j/U_j+{\bf1}_{j\in N}\frac{B w^2}{S(1-w^2)},\qquad
  \gamma(v)=-\frac{B w}{S(1-w^2)}.                                   \tag{5}
\]
This follows by differentiating (3). In particular \(v\in K\) by (4), \(v(Y)=-A\) in pairing notation and \(n(R,Y)=-1\). The actual scaled vertex map extends analytically to this leading map. Its simple fold and the smooth branch germ continue. The normal in the original target frame, normalized to tend to \(v\), has nonzero pairing of exact order \(1-A\) with that target. Indeed use \(v_\epsilon+\epsilon n_{\epsilon,R}\nu\) for the continued scaled normal \((n_{\epsilon,R},v_\epsilon)\). This proves nonconicality.

## 2. The leading support in the \(z\)-coordinates

Clear the denominators in (4), substituting (2), and put \(P_N=\sum_{j\in N} z_j\). The critical equation becomes
\[
  Q_a(z)=P_N\left[
          \sum_{j\in N}a_j^2/z_j+(1+s)\sum_{j\in L}a_j^2/z_j
                 \right]+\frac{B^2(s-1)^2}{4s}=0 .                   \tag{6}
\]
We will also need this formula for positive real limiting tuples \(a\) with \(B=2a_i\). For every such tuple the Laurent polynomial is irreducible of Newton dimension \(r-1\). Indeed choose \(k\in L\) and read it as a linear polynomial in \(1/z_k\). Its coefficient is \((1+s)P_N a_k^2\). Neither \(P_N\) nor \(1+s\) divides the constant term. For the latter test use that
\(P_N\sum_{j\in N}a_j^2/z_j-B^2\)
is not identically zero when there are at least two neighbors. The dimension follows from the differences in the active exponents and the extra \(s\) direction. Thus we have one rational hypersurface in these coordinates. We do not need irreducibility of its finite lift by \(R\).

The directions of \(v\) on this support span \(K\), for every positive tuple just described. To avoid any power choices, set \(\widetilde v=R v\), given by (5) with \(U_j\) replaced by \(z_j(1+s)^{{\bf1}_{j\in N}}\) and likewise for \(S\). At \(w=0\) its \(\beta_j\) evaluations fill an open in the hyperplane defined by the single reciprocal relation, while \(\gamma(\widetilde v)=0\). At general \(w\) the last evaluation is nonzero. In particular on our open fold germ we may take \(v\) killing no root. We can also avoid any prescribed finite list of nonidentical zeros of rational functions on (6). The open conditions may be imposed on the initial limit since that hypersurface is irreducible and (3) imposes only the local power lift in source coordinates. In particular we work with variable limiting \(R\), not a fixed radial slice.

## 3. Which inverse arcs can compete?

Follow a general vertex arc through these open choices, allowing finite parameter changes. The usual [escape result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) means every generic critical competitor is an actual point over the general nonconical branch. It can be followed by Puiseux expansion. The log Hessian kills the prescribed moving normal by tangency and separability. Let \(h\) be its competing growth height. Necessarily \(h\ge A\) by the target pole.

At \(h>A\) the competing leading face gradient is zero. By the edge test for reducedness, its zero set lies in the singular locus of the face polynomial and has codimension at least two in the translated source. This is exactly the dimension loss needed in the bounded-curve proof.

At \(h=A\) the competitors over a single monomial face are decided explicitly below. **A nonmonomial face either is impossible or gives the same dimension loss.** We prove this first, since equality of heights no longer determines all exponents as it did in the simple vertex chart.

### Nonmonomial faces

Let \(f\) be the top face polynomial, including its monomials in the original frame. It can be translated by the leading Puiseux units. Every exponent pairs to \(h=A>0\) with the exposing growth vector \(b\). On the relevant open \(R'\ne0\) the limiting condition is
\[
                              Df=R'\lambda .                         \tag{7}
\]
If \(b(\lambda)=0\), this implies \(f=0\). A hypersurface satisfying (7) would have constant log conormal \(\lambda\), hence would be a component of a level of \(t^\lambda\). Indeed that character has zero differential on its smooth tangent. This would give a binomial factor of the face in direction \(\lambda\). Every such direction must be an edge direction by the Minkowski sum rule, impossible since the edges have root directions.

If \(b(\lambda)\ne0\), put \(\tau=h\lambda/b(\lambda)\). This is rational since \(b\) is a rational Puiseux order vector. On a finite cover, (7) implies \(D(t^{-\tau} f)=0\). A hypersurface component would have a constant nonzero critical value, so \(f-c t^\tau\) would have a repeated nonunit factor for some \(c\ne0\).

For a face of dimension at least two, the latter is impossible. Here is the Newton polytope detail, including deletion of a vertex.

* Every unchanged edge carries a simple string. For a repeated Laurent factor its own exposed vertex must consequently be constant along any connected network of unchanged edges of the sum polytope. Indeed a vertex of a Minkowski sum has a unique decomposition into vertices, and a nonpoint summand on a simple edge would give a repeated nonunit edge factor.
* If the exponent \(\tau\) is outside the original polytope, all edges of the enlarged polytope away from that vertex are unchanged. If \(\tau\) is an existing vertex and its coefficient does not cancel, all edges away from it are also unchanged. Removing a vertex from the graph of a convex polytope of dimension at least two leaves a connected graph. For instance maximize a generic functional minimized at that vertex by increasing edge paths. A pair of opposite generic functionals can both be chosen to expose vertices away from that one (its normal cone is pointed in the affine span). A common maximizing vertex for the supposed repeated summand in both directions is impossible by genericity.
* If \(\tau\) lies inside the polytope without being a vertex, at worst one edge is affected. Its deletion does not disconnect the graph, since the edge lies on a polygonal face.
* Finally suppose a vertex coefficient cancels. The new polytope is the old one cut at the first lattice step from that vertex along its edges. To see this, move the vertex to dominant position. Use the integral functional giving height one on the active simples and zero on inactive simples in deficit coordinates. Every incident primitive edge has height one (the edge is a stabilizer translate of an active simple edge), and the only weight at height zero is the vertex. Restrict to the face in question. The cut has all its vertices present because the old edges have complete strings. Every new vertex not already an old neighbor is linked to its old neighbor by a shortened string edge, again simple. Together with the graph away from the deleted vertex these edges connect all vertices. Thus again there is no repeated summand.

The remaining possible face is a single edge. Write it, up to translation and prefactor \(t^\eta\), as \(S_m(y)=1+\cdots+y^m\) in a root letter \(y\) (the argument of this letter includes the translation). Equation (7) with \(b(\lambda)\ne0\) gives a nonzero face value and a **rational** log slope \(c=D_yS_m/S_m\). Indeed the logarithmic gradient of \(f\) is \(\tau\), and its decomposition into \(\eta+c\alpha\) uses a root \(\alpha\) and rational \(\eta\). The limiting full Hessian kills \(v\) by the common conormal equation. Since \(v\) kills \(\lambda\) but no root, the log curvature \(D_y^2\log S_m\) must vanish.

For completeness curvature cannot vanish at a rational slope. At one it is a positive variance. Else let \(u=(y+1)/(y-1)\), \(v'=(y^{m+1}+1)/(y^{m+1}-1)\) and \(d=2c-m\). Nonzero face value makes these expressions defined. Then
\[
   d+u=(m+1)v',\qquad
   (m+1)^2((v')^2-1)=u^2-1.
\]
Thus \(d^2+2du=(m+1)^2-1\), so \(d\ne0\) and \(y\) is rational. The numerator \(S_mD_y^2 S_m-(D_y S_m)^2\) divided by \(y\) has integral coefficients and constant and leading coefficients one. For \(m=1\) it is constant. The only rational possibilities are therefore \(1,-1\). At minus one the string either vanishes or the curvature equation above fails. This excludes the edge.

### Monomial faces

A monomial face must be an orbit vertex parallel to \(\lambda\). First assume it is \(\lambda\). Move its growth vector by the stabilizer into the closed chamber. The active simple orders are positive since the face is a vertex. Denote all simple orders by \(b_j\ge0\). The normalized moving normal pairing \(l\), after division by the competing vertex monomial, has order exactly one. Stationarity gives
\[
                   x_j\partial_j l=a_j l .
\]
Since \(l\) is polynomial in all simple-root lowering letters, each \(b_j\le1\).

If the inactive order were positive, every order would be positive. Take an active simple of minimum order. Its first lowering is the only lowest term involving that coordinate, with coefficient tending to a nonzero value since \(v\) kills no root. Stationarity then gives this minimum equal to one. All active orders would be one and the extra inactive order would make the height too large. Hence the inactive order is zero. Now height forces every active order to be one. We are back in (2) with an a priori different limiting \(s,U\).

The competitor cannot have \(s=-1\), since then all neighboring \(U_j\) would vanish and the original ratios \(U_j/a_j\) on the neighbors would be equal. Also \(T\ne0\) is fixed, so \(S\ne0\). The scaled conormal persists on the limiting differential and hence (4)–(5) apply there. At all these points the graph presentation (3) is smooth with nonzero radial derivative. Thus the limiting conormal is unique up to scale even if the competing critical restriction has not been shown simple. Its radial component \((A-1)/R\) fixes the scale. For any \(k\in L\), (5) now fixes \(U_k\) and therefore the common displacement, all other \(U_j\), and then \(w,s,z_j\). The lift is fixed by \(R\). Since this leading fold is simple, a nearby critical inverse is unique by the implicit theorem on the critical restriction. Changes by the vertex stabilizer in the choice of chamber merely reparametrize the same source computation. More precisely the dominant face vertex here is already \(\lambda\), so one can read (2) in the original chart after determining the orders. The reflection fixing \(\lambda\) preserves these orders and no change of target coordinates is needed.

An opposite vertex requires self-duality. Invert the competitor and compare to \((-R,-Y)\) with the same normal line. The normalization of the normal now changes sign, hence \(U\) changes sign by the very same nonneighbor test. Then \(w,s,z_j\) remain unchanged while the lift must negate \(R\). This requires even \(q\) and gives precisely the indicated mate by the same unique local lifting.

## 4. The bounded curve and successive numerator comparisons

Thus any additional inverse beyond the expected ones forces the **dimension loss** of the [bounded graph proof](SINGLE_FOLD_GENERIC_WEIGHTS.md). Apply its construction unchanged, restricting near a nonzero radial coordinate as needed. In the equality case (7) holds on the full nearby special graph with nonzero radial coordinate, so the nonmonomial argument bounds the dimension of its projection onto the translated torus there by \(r-2\). In either case select a nearby general point of the special component on the prescribed sheet and take its fixed-source target fiber. The uniform restricted-analytic chart estimates bound the degree of the resulting target curve independently of the weight. The scaled target scheme used for this step is the same as before, and the Weyl expression on the competing side still has boundedly many terms.

The lift of that curve by (2) has bounded degree in the coordinates \((R,Y,U,s,z)\). Indeed the common displacement satisfies (4), a rational equation of bounded degree after the substitution \(w=T/S\). At the original ordinary fold it is simple and not identically zero. Use this equation, (2) except for its first power relation, and the equations of the bounded-degree curve. The lifted curve carrying our chosen branch is a full component by local finiteness. Bézout gives the required bound. The large power relation (3) is true on it by construction from the selected branch, but is unnecessary in this degree estimate.

We give the precise changes in [the successive truncations](SINGLE_FOLD_SURROGATE.md). Start the limiting comparison generally on (6), away from the inactive denominator \(D_0=1-s\). For a local vertex lift use \(x_i=s V_i,\ x_j=\epsilon z_j V_j\) for \(j\in J\), the \(V\)'s near one, and use leading radial monomial coefficient \(R\prod V_j^{-a_j}\) with product over **all** nodes. Keep the full Weyl denominator and include the normalized numerator terms successively in order of active height. The degree-zero terms are \(1-s\) (evaluated at the current inactive variable). Every truncation has the same limiting fold (2).

For a degree \(h\ge2\) let
\[
       d(w')=\lambda+\rho-w'(\lambda+\rho),\qquad
       B_h(z)=\sum_{\operatorname{ht}_J d(w')=h}
                       \det(w')\,z^{d(w')}.
\]
Using the normal (5) and output correction direction \((R/(A-1),0)\) gives the leading discrepancy
\[
                    g_h=-D_{\widetilde v}(B_h/D_0) .                 \tag{8}
\]
Here \(D_{\widetilde v}\) differentiates the root-letter monomials by
\(D_{\widetilde v}z^d=d(\widetilde v)z^d\), holding the displayed vector fixed before restriction to (6). Indeed the first missing term in the normalized character is of order \(\epsilon^h\) with coefficient \(B_h/D_0\) at \(V=1\). Dividing the transverse gradient by \(\epsilon\), pairing with \(v\), and keeping the factor \(R\) gives (8) for the order \(h-1\) correction. The analytic interpolation in the earlier proof shows this even for punctured targets approaching the chosen limit at an unspecified rate.

The slicing and isolated-approximation proof there gives bounded pole degree of \(g_h\) on the lifted curve once each lower numerator monomial \(z^{d(w')}\) has bounded pole degree. In particular the variable \(s\) need not shrink. It and the retained lower monomials are coordinates on the bounded graph curve, while all large powers of relative units \(V\) still use shrinking charts. The recovery of general affine-section points by the **full** special closure applies here too, since the lift and the correction are algebraic.

## 5. Propagation with a new critical hypersurface

Here are details ensuring that the [unit propagation proof](SINGLE_FOLD_UNIT_PROPAGATION.md) works for (6).

* Multiply (8) by \(-D_0\). Each monomial now has factor
  \[
                      d(\widetilde v)-D_{\widetilde v}D_0/D_0 .
  \]
  These are rational functions of bounded degree in the coordinates. Their pole degrees on the lifted curve are bounded. Choose the original point generally enough to avoid every subsum zero not identical on (6), including singleton tests, at every numerator degree. All these functions depend only on \(z\) and no power lift is required to perform this test.
* The curve unit estimate bounds each monomial in visible groups. Any minimal invisible group is a genuine identity on (6). For groups of size greater than one use the rational chart solving for \(z_k\), \(k\in L\). Restrict the identity to a general affine line in the remaining \(r-1\) variables \(s,z_j\) with \(j\in J\setminus\{k\}\). All factors multiplying the monomials have uniformly bounded rational degree on the line. Every monomial is a unit away from the zeros and poles of boundedly many rational functions of bounded degrees. As before, proper subsums remain nonzero by generality, and the curve estimate bounds all monomial ratios there. At \(s=-1\), \(z_k\) has a simple zero while the other coordinates are units, by the nonvanishing test after (6). This bounds the individual exponent difference at \(k\). Dividing its factor out, the other differences are bounded at the distinct zeros of the remaining affine coordinates.
* For any putatively unbounded sequence choose fixed differences in the invisible group, including singleton possibilities. Factor the signed numerator group as \(z^{d_0}B_0\) with \(B_0\) a fixed nonzero Laurent polynomial. Normalize \(a\) by \(A\) and pass to a limit \(a^*\), still strictly positive by inverse Cartan positivity, with \(2a_i^*=\sum_N a_j^*\). The Weyl elements in this group agree on that limiting weight. Thus the bounded exponent differences belong to a Weyl translate of a proper parabolic root span and have active height zero. Their span has dimension at most \(r-2\), since the active height vanishes on roots only in the rank-one inactive subsystem. Hence \(B_0\) cannot vanish identically on the limiting (6), by its irreducibility and Newton dimension \(r-1\).
* In tuple coordinates write \(d_0=t a+b\), \(b\perp a\), \(t\) bounded. Suppose \(\|b\|\to\infty\). The invisible group identity is
  \[
    (B_0/D_0)\, b(\widetilde v)+D_{\widetilde v}(B_0/D_0)=0
                            \quad\text{on (6)},
  \]
  because \(\lambda(\widetilde v)=0\). Divide by \(A\|b\|\) and take a limit with \(b/\|b\|\to b^*\). The chart solving for \(z_k\) allows passage to the limit on a dense open. The vector \(\widetilde v/A\) is precisely the formula for the normalized tuple \(a/A\). The derivative term therefore disappears and \(b^*\) annihilates every limiting \(\widetilde v\) on a dense open. But these directions span \(\ker\lambda^*\) by the test after (6), where here \(\lambda^*\) means the **limiting normalized weight**. This contradicts perpendicularity and unit norm.
* Thus \(b\) is bounded. The product
  \(R^q\prod z_j^{q a_j}=1\)
  on the lifted curve bounds pole degrees of \(z^{d_0}\) by taking orders. This handles all invisible groups, including terms whose derivative alone vanishes identically.

Induct over the bounded number of Weyl heights. Every monomial \(z^{d(w')}\) then has bounded pole degree. At least one \(z_j\) is nonconstant, since otherwise \(R\) and \(Y\) would be constant. Taking a nonzero order vector and an unbounded-weight limit contradicts orbit spanning exactly as in the strict chamber. This proves the theorem.

The argument uses the explicit one-wall rational hypersurface (6) and one nonneighbor for the visible comparison. It gives no automatic extension to intersecting interior walls.

