# Higher vertex coefficients and a single fold outside a finite set

**Claim.** Fix an irreducible root system of rank at least three. For all but finitely many strictly dominant integral highest weights the general vertex branch of the torus Springer–Cayley map has exactly one critical inverse on the effective torus modulo deck. It is an ordinary fold.

This note gives the comparison with successive truncations of the Weyl numerator. It uses the graph construction in [generic weights](SINGLE_FOLD_GENERIC_WEIGHTS.md) and the separate [unit propagation argument](SINGLE_FOLD_UNIT_PROPAGATION.md). All three are project deductions. The conclusion strengthens the codimension-two statement there, with no classification or useful size estimate for the finite exceptions. It concerns the specified branch. For simple simply connected groups apply the same normalization and restore the translation kernel as in that note.

The key issue is high degree. A uniform bound on the degree of the limiting target curve alone permits resonances between large powers. We obtain a separate bound on each *successive correction to the branch*, in a way that still uses a fixed family of restricted analytic functions. The actual branch of large degree is never used to define this family.

## 1. Input from a hypothetical additional inverse

Use \(a_i,A,q,\lambda,\epsilon\) and the scaled target \((R,Y)\) of the [graph construction](SINGLE_FOLD_GENERIC_WEIGHTS.md). Write \(K=\ker\lambda\) in the source log space, choose \(\lambda(\nu)=1\), and identify \(K^*\) with the target complement annihilating \(\nu\). A weight with its bar is its projection to this complement. Thus the actual target is \(\epsilon^{-A}(R\lambda+\epsilon Y)\).

Suppose there is an additional generic critical inverse beyond the vertex lift and any deck mate. Recall the following consequences from Sections 1–4 of the graph construction.

* Over a smooth parameter curve through parameter zero we have an algebraic moving source \(s\) on the punctured curve. The powers of \(\epsilon\) used here are regular or meromorphic at the chosen place after a finite cover. Take the closure of the graph of the **full critical locus**, in coordinates \((\epsilon,u,R',Y')\), where the actual torus point is \(s(\epsilon)u\). We use \(\epsilon\) as shorthand for the chosen parameter curve when taking algebraic closures. Its chosen local parameter can be used to select one positive punctured approach. Work in a fixed torus coordinate lattice, using a finite cover if needed.
* On a special graph component of dimension \(r-1\), a relatively open analytic piece comes from a total graph component whose targets satisfy the local equation of the ordinary vertex branch. Over a fixed nearby general torus point \(u_*\), there is a positive-dimensional special target component of uniformly bounded degree. Near the general point used to obtain it, it lies in the preceding analytic piece, in the smooth part of the reduced special graph and away from other special components.
* Take an irreducible curve through that open piece by general slicing of the target component, and adjoin the leading vertex lift, choosing the one giving the local branch. On the resulting base curve \(C\) we have coordinates \((R,Y,X_1,\ldots,X_r)\) with
  \[
    R\ne0,\qquad X_i\ne0,\qquad
    Y=-\sum_i X_i\bar\alpha_i,\qquad
    \sum_i a_i^2/X_i=0,\qquad
    \prod_i X_i^{q a_i}=R^{q(A-1)}.
  \]
  We freely restrict to nonempty open sets and can retain coordinates of the scalar in the linear lift equation as well. Write \(z_i=X_i/R\) throughout **this** note. Then
  \[
            \sum_i a_i^2/z_i=0,\qquad
            \prod_i z_i^{q a_i}=R^{-q}.                             \tag{1}
  \]
  The projective degree in these affine coordinates including the \(z_i\) is uniformly bounded. Indeed the scalar lift has degree at most \(r-1\) over a curve of bounded degree. Each coordinate has bounded pole degree on its smooth complete model by the monic homogeneous equation there and (1). A graph embedding by finitely many such functions has degree at most the sum of their pole degrees, using a general affine hyperplane. This observation will apply repeatedly to enlarged graph embeddings.
* The initial limiting fold point may be chosen generally on the reciprocal hyperplane in (1), projectively. The product relation at a fixed nonzero \(R\) fixes only the scale. Thus the curve can be required to avoid *identical* vanishing of any prescribed finite list of homogeneous expressions that do not vanish identically on that reciprocal hyperplane. Indeed start the whole comparison at a point avoiding their zeros and keep that open condition on the analytic piece and the lift. We apply this to the finitely many subsums in Section 4, for the given weight.

Here and below a uniform bound depends only on the fixed root system and bounds at previous stages. In particular it is independent of the choice of algebraic moving source. The base \(C\) may of course depend on the weight.

## 2. Actual and truncated vertex maps

Use simple-root lowering coordinates \(x_i=t^{-\alpha_i}\) at the original vertex. The Weyl formula gives
\[
 \chi_\lambda=t^\lambda\psi(x),\qquad
 \psi=N/D_0,\qquad
 D_0=\prod_{\alpha>0}(1-x^\alpha),\qquad
 N=1+\sum_{\mu\ne0} c_\mu x^\mu .
\]
Here \(\mu=(\lambda+\rho)-w(\lambda+\rho)\) is in simple-root coordinates, \(c_\mu=\det w\), and the terms are distinct by regularity. Write \(|\mu|=\sum_i\mu_i\). All nonzero degrees are at least two. For one occurring degree \(h\), let \(\psi_{<h}\) retain all terms of degree less than \(h\) in \(N\), with the **whole** denominator.

At a point \(p\in C\), put
\[
      x_i=\epsilon z_i(p)V_i,\qquad
      L=R(p)\prod_i V_i^{-a_i},\qquad V_i\ \text{near }1.
\]
Use the lift of the powers equal to one there. Then \(t^\lambda=\epsilon^{-A}L\) by (1). For a potential factor \(\varphi=\psi\) or \(\psi_{<h}\), define the following map from \(V\) to scaled target coordinates:
\[
 \begin{aligned}
 M_\varphi&=L\Big(\lambda\varphi(x)
                  -\sum_i\alpha_i x_i\partial_i\varphi(x)\Big),\\
 {\cal F}_\varphi&=\left(M_\varphi(\nu),\ \epsilon^{-1}\overline{M_\varphi}\right).
 \end{aligned}                                                        \tag{2}
\]
The map extends analytically to parameter zero because \(\bar\lambda=0\). For \(\psi\) it is the actual scaled vertex map. For all truncations its reduction is
\[
             \left(L,-L\sum_i z_i V_i\bar\alpha_i\right).
\]
At \(V=1\) this has value \((R,Y)\) and a simple fold on our open base, as seen in the graph construction. The reduction, including the simple fold, is independent of \(h\).

Define \(v\in K\) by \(\alpha_i(v)=a_i/X_i\). It lies in \(K\) by the reciprocal equation. A normal to the full limiting branch in \((R,Y)\) is
\[
             n=\big((A-1)/R,\ v\big).
\]
For example differentiating the reduced map gives zero after pairing with \(n\), since \(dL=-R\sum a_i\,dV_i\) at \(V=1\). Take the radial output direction
\(\xi=(R/(A-1),0)\), so \(n(\xi)=1\).

For targets \(P'=(R',Y')\) near this value solve
\[
        \det d_V{\cal F}_\varphi=0,\qquad
        {\cal F}_\varphi(\epsilon,V)=P'-d_\varphi\xi .               \tag{3}
\]
At the base point the solution \(V=1,\ d_\varphi=0\) is simple. This is the invertibility of the critical restriction onto the branch tangent, together with transversality of \(\xi\). Hence the solution is analytic locally in all parameters.

**Leading discrepancy.** Suppose \(P'\to(R,Y)\) on the actual lifted branch, so \(d_\psi=0\). Then
\[
       \frac{d_{\psi_{<h}}}{\epsilon^{h-1}}
         \ \longrightarrow\
       g_h(p)=-\sum_{|\mu|=h}c_\mu\, z^\mu
                                  \sum_i\frac{\mu_i a_i}{z_i}.       \tag{4}
\]
No rate of approach of \(P'\) to the special target is needed.

Indeed interpolate \(\varphi=\psi_{<h}+t(\psi-\psi_{<h})\), \(0\le t\le1\). The implicit solutions are uniform on this compact interval because the parameter-zero maps agree. Differentiate (3) in \(t\), pair with the current critical normal normalized to take value one on \(\xi\), and integrate. The motion of \(V\) contributes zero. Thus \(d_{\psi_{<h}}-d_\psi\) is the integral of the normal applied to \(\partial_t{\cal F}_\varphi\). Its radial part starts at order \(h\). Its transverse part divided by \(\epsilon^{h-1}\) tends to
\[
                    -R\sum_{|\mu|=h} c_\mu z^\mu \bar\mu .
\]
This uses \(D_0(0)=1\). Pairing with \(v\) gives (4). The derivative contraction in (4) matters. A bound on the uncontracted numerator has not been assumed.

## 3. Why the discrepancy has uniformly bounded degree

**Lemma.** Assume the \(z^\mu\) from degrees strictly below \(h\) have uniformly bounded pole degrees on the smooth model of \(C\). Then \(g_h\) has uniformly bounded pole degree there as well.

The main point is to select a **full curve component** of a limit of a fixed definable family. Just writing the true vertex correction would reintroduce the very powers we wish to bound.

### Pin down the punctured comparison

Include all previously bounded monomials as coordinates on the base curve. Denote this graph embedding by \(C'\). It has bounded degree. Use one fixed general linear map \(\pi\) on the graph coordinates \((u,R',Y')\) with \(r-1\) outputs. It gives local coordinates on the smooth reduced special graph at a general point of the chosen piece. Shrink the piece about that point. For \(p\in C'\) impose the slice
\[
                \pi(u,R',Y')=\pi(u_*,R(p),Y(p)).                       \tag{5}
\]
Here \(u\) can use ordinary algebraic coordinates in the torus, for example a basis of characters.

On an analytic open of \(C'\), for fixed \(p\) the punctured critical graph has **isolated** points on (5) approaching \((u_*,R(p),Y(p))\) along the actual vertex branch. For detail, on the special graph the sliced germ is isolated because \(\pi\) is a coordinate system on the reduced germ. The map of the total graph given by the local parameter and \(\pi\) is therefore finite locally (the analytic finite mapping criterion). On the selected analytic component of dimension \(r\) its image contains the base germ, by finiteness and equality of dimensions. Thus the chosen slice lifts for small punctured parameters, with isolation in the full graph. This conclusion can equally be obtained by local dimension and curve selection, retaining the component on which the branch equation holds. The vertex solution used to define that equation continues the chosen leading lift near our base point. In particular \(d_\psi=0\) there.

Now append only the **truncated** equations (3), with
\(d_{\psi_{<h}}=\epsilon^{h-1}g\), to the sliced punctured graph. Include \(L\) as a variable with the algebraic relation
\(L^q=R^q\prod V_i^{-q a_i}\)
and require nonzero chart denominators. Derivatives of the map at fixed \(p,\epsilon\) take account of the derivative of this lift. In the algebraic system allow all its sheets. Retain points isolated in the fiber over the fixed punctured parameter and \(p\). This is constructible, using the local fiber dimension criterion. On our local solutions it holds by the preceding paragraph and by the implicit test for (3).

The resulting algebraic constructible set has dimension at most two, since the punctured parameter and \(p\) each vary in a curve. This dimension bound still holds on projecting to the parameter and \((p,g)\). In either closure no component is confined to parameter zero, so both special fibers have dimension at most one. These closures for an individual weight need not have bounded complexity.

By (4), the **full** closure before projection contains at parameter zero
\[
   \bigl(p,\ u=u_*,\ (R',Y')=(R(p),Y(p)),\
         V=1,\ L=R(p),\ g=g_h(p)\bigr).                                \tag{6}
\]
Initially this holds on an analytic open of the curve. By algebraicity of the displayed data it holds for general \(p\) on the irreducible graph curve. Thus the graph of \(g_h\) on \(C'\) gives a full curve component in the special fiber of the projected closure. Keeping (6) before projection is important for the chart control below.

### Use one bounded family

For punctured parameters take the projections to \((p,g)\) only from small **open** charts centered at \(u_*\) and \(V=1\), with the chosen lift of \(L\). These projected sets belong to one definable family in the restricted analytic structure, uniformly under the lemma hypothesis.

* On the actual competing-source side use the bounded-frequency log chart from [the uniform degree lemma](SINGLE_FOLD_GENERIC_WEIGHTS.md). Even with the full Weyl formula, the source log frequencies are bounded by scaling the chart, and translating by the *fixed* center \(s(\epsilon)u_*\) costs only constant parameters. Use graph closure of the derivatives before imposing criticality as in that proof. The algebraic coordinates \(u\) for (5) are also definable there.
* The curve \(C'\) and the relevant dense open of it can be presented using boundedly many bounded-degree equations and nonzero coordinate tests. For the closed curve, a projective curve of degree \(b\) is cut out set-theoretically by forms of degree at most \(b\). For any exterior point a general projection to a plane separates it from the curve, and the plane image has degree at most \(b\). Use a basis in the finite-dimensional spaces of equations. Only the nonvanishing tests for the displayed coordinates and denominators are needed. We need no equations selecting the earlier analytic open or a distinguished sheet on the actual side.
* In the truncated numerator a retained term has the form
  \[
              \epsilon^{|\mu|}\,[z^\mu]\,(p)\prod_i V_i^{\mu_i}.
  \]
  The bracketed function is already a coordinate on \(C'\). Its power is never evaluated anew on a variable \(z_i\). Restrict \(V\) to an open chart about one small enough that every high power of \(V\) in (2) and its derivatives can be evaluated using bounded complex log and exponential:
  \(\exp(\sum_i\mu_i\log V_i)\), and likewise for the power defining \(L\). For example bound each \(|\log V_i|\) by a small constant divided by one plus the largest absolute exponent times \(r\). The radius is a scalar parameter. The denominator \(D_0\) is a fixed polynomial, and differentiation uses only additional scalar exponents and ordinary rational operations. The number of terms is bounded by \(|W|\).
* Factors such as \(\epsilon^{h-1}\), coefficients of linear maps, and weight components are just parameters for **each punctured set**. There is no requirement that they vary definably with the weight. Fiberwise isolation is expressible by a neighborhood condition. On the actual parameters it agrees in the open charts with local algebraic isolation, since the chosen power sheet is locally open in the finite étale lift and the coordinate charts are local isomorphisms. Projection and intersection with an open tube around any complex affine hyperplane preserve fixed-format definability.

The use of open charts about \(V=1\) together with the old monomial coordinates is essential. Restricting the *base* \(z\) to a single exponentially small chart would not justify the degree bound.

### Recover degree globally

Take a general affine hyperplane in \((p,g)\)-space. It meets the graph curve of \(g_h\) in its degree many distinct affine points over general \(p\). These points are isolated in the intersection with the entire projected special fiber by its dimension bound. Use disjoint small closed balls about them with boundaries missing that intersection.

For all sufficiently small punctured positive parameters and sufficiently small tube radius, the definable projections in the tube miss every ball boundary. Otherwise taking a limit in the projected closure gives a forbidden boundary intersection. On the other hand for any sufficiently small **fixed** positive radius, every ball interior is met simultaneously for all sufficiently small positive parameters. Indeed (6) lies in the full closure. Algebraic curve selection there supplies punctured points of the constructible set approaching that full tuple. They enter the fixed open source chart around \(u_*\) and the open unit chart around \(V=1\), however small these are for the given weight. The lift \(L\to R(p)\) is the specified one, since \(R(p)\ne0\). Thus these approximants are in the uniformly definable family. Passing to the projection puts them in the desired balls and tube. This argument works on one chosen local parameter curve by Puiseux lifting, as in the earlier uniform degree proof.

The uniform connected-component bound therefore bounds the graph degree. Its coordinate \(g_h\) has pole degree at most that degree. This proves the lemma, including when the discrepancy vanishes identically.

## 4. Induction over the finite Weyl numerator

At the first nonconstant numerator degree the lemma has no prior monomial requirement. At degree \(h\) it bounds the pole degree of
\[
                      -g_h=\sum_{|\mu|=h} c_\mu\,\partial_a z^\mu,
      \qquad \partial_a=\sum_i a_i\,\partial/\partial z_i .
\]
Here the formal polynomial derivative is taken **before** restricting to the curve. Choose the initial point generally enough to avoid the zero loci of every subsum not identically zero on the reciprocal hyperplane, at every occurring degree. These homogeneous tests are finite for each weight.

The [unit propagation lemma](SINGLE_FOLD_UNIT_PROPAGATION.md) then bounds the pole degrees of **each** \(z^\mu\) in this degree, including identically canceling groups. Append these coordinates and continue. There are at most \(|W|-1\) steps, so the final bound depends only on the root system.

For clarity, once all the monomial heights are bounded, at every place the integers \(d_i=\operatorname{ord}z_i\) satisfy bounded pairings with every Weyl deficit \((\lambda+\rho)-w(\lambda+\rho)\). If \(\|\lambda+\rho\|\) were unbounded among weights with a competitor, take a subsequential limit of the normalized shifted weights. Some place has a nonzero order vector, since if all \(z_i\) were constant then \(R\) would be constant by (1) and the whole target curve constant. These vectors have bounded integer entries by the initial curve bound, so take a further subsequence with a common nonzero vector. It annihilates all orbit differences of the limiting nonzero weight. They span weight space by irreducibility and vanishing of the orbit average. This contradiction proves finiteness.

## Boundary of the argument

No numerical weight threshold follows here. The proof treats a fixed root system and bounds the exceptional **set of weights**, without assuming that any exception actually occurs. It does not show that every ramification component of every representation is geometrically simple, nor decide the cases with zero Dynkin labels.

