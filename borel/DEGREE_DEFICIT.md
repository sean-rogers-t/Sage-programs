# Where the missing Newton degree goes

Let \(F=D\chi_\lambda\) be the torus formula of a nontrivial irreducible of a simple group, on the effective torus of rank \(r\ge3\). Use the original additive gradient. Write \(V\) for normalized weight-polytope volume in the effective lattice and \(d\) for the effective degree. Multiplying both by the central covering degree converts to the simply connected scale. The [weight matrix formula](WEIGHT_MOMENT_ROTATIONS.md) determines \(d\) and all affine escape orders. The [independent audit](WEIGHT_MOMENT_AUDIT.md) gives a sharper bound by measuring poles of a general Laurent polynomial on the same polytope.

Here we complete that bound geometrically, including the part not detected by looking over divisors of the target. The first drop has a uniform explanation from the deleted-node Levi diagrams. The formulas hold with all base multiplicities.

## 1. Two visible contributions

On the cocharacter space put \(h(v)=\max_{\mu\in W\lambda}\langle\mu,v\rangle\). Use the following nonnegative integers.

* For every oriented primitive order vector \(v\) above an **affine** prime, let \(E(v)\) be the sum of positive order magnitudes on that ray with residue degrees, as in the [boundary theorem](BOUNDARY_EULER_ROTATIONS.md). Set \(B_{\rm aff}=\sum_v h(-v) E(v)\).
* At the generic projective hyperplane at **infinity**, let \(J\) run over the places in the finite torus field extension, with full torus order vector \(v_J\), ramification index \(e_J\) and residue degree \(f_J\). Set \(B_\infty=\sum_J f_J(h(-v_J)-e_J)\). Here the vector need not be primitive. This is nonnegative since \(F_i\) has poles of order at most \(h(-v_J)\), and general affine coordinates have pole order \(e_J\).

Put \(B=B_{\rm aff}+B_\infty\). Then
\[
 \boxed{\quad d\big((V/d)^{1/(r-2)}-1\big)\ \le B\ \le V-d .\quad}        \tag{1}
\]
In particular all the missing degree vanishes precisely when **both** visible contributions vanish. For rank three the upper bound is an equality. For a strictly dominant weight of rank greater than three the upper bound is **strict**. The full volume is never attained at a strict weight in these ranks, even if there are no net rotation shifts.

## 2. The exact remainder

Take the normal projective toric variety \(X\) of the weight polytope with its ample polytope divisor. Let \(Y\) be the normalization of the closure of the graph of \([1:F]\) in \(X\times\mathbb P^r\). On \(Y\) denote the pullbacks of the polytope divisor and target hyperplane by \(H,D\). Both are nef and globally generated. By the graph description of the blowup of the base ideal,
\[
                 H=D+Z,\qquad Z\ge0 ,
\]
where the base ideal pulls back to \(\mathcal O_Y(-Z)\). This also follows by comparing local generating sections of the two bundles. Every intersection number below is on this projective graph, or computed after a common resolution. Write \(a_i=H^iD^{r-i}\), so \(a_0=d\), \(a_r=V\). Standard toric volume and intersection facts may be found in [Fulton](https://doi.org/10.1515/9781400882526).

The successive differences are
\[
                   a_{i+1}-a_i= Z H^i D^{r-1-i}\ge0 .
\]
The first one is exactly \(B\). Indeed only components over divisors of the projective target contribute to \(ZD^{r-1}\). Over each generic prime, properness and normalization give just the extension places with their residue degrees. At such a place the full polytope sections have minimum order \(-h(-v_J)\) in the torus trivialization. The subsystem \(1,F_i\) has minimum zero over affine primes and \(-e_J\) at infinity. The difference is the coefficient of \(Z\). Affine primes with nonzero contribution have degree one by the logarithmic residue identity. This proves the exact formula
\[
                 V-d=B+\sum_{i=1}^{r-1} Z H^i D^{r-1-i}.                \tag{2}
\]
It agrees with the leading-coefficient valuation calculation for a generic linear combination of vertex monomials in the independent audit.

The largest \(i\) with a positive difference is precisely the dimension of the support of the base scheme on \(X\), if nonempty. Indeed the intersection vanishes above that dimension by projection to \(X\). At a maximal-dimensional component \(S\) of that support, some prime of \(Z\) maps onto \(S\). On a general fiber there \(D\) is ample because \(Y\) is finite over the graph. Cutting first by \(\dim S\) general \(H\)'s and using this ampleness gives strict positivity. In particular equality on the right of (1) holds exactly for empty or zero-dimensional base. In that case the remainder in (2) vanishes even for a nonreduced base.

More precisely if the maximal dimension is \(b\), the positive difference at \(b\) is the sum
\[
              \sum_{\dim S=b}
               \deg_H(S)\ e(\mathcal I_{S};\mathcal O_{X,S}) .          \tag{3}
\]
Here \(\mathcal I_S\) is the localized **base ideal** at the generic point of the reduced support component and \(e\) denotes Hilbert–Samuel multiplicity. To see the multiplicity, localize the blowup there. Its exceptional scheme is the projective associated graded algebra of the ideal, with relative degree computed by the tautological bundle, equal to \(D\) on this fiber. Its degree is the leading multiplicity of the graded lengths, hence the displayed \(e\). Finite birational normalization makes no change to the cycle with its multiplicities by the projection formula for the exceptional Cartier divisor. This explains why simply counting singular points or using reduced ideals can undercount the first deficit.

## 3. Why two entries always equal the full volume before the first possible drop

On the torus orbit of a proper face the base is exactly the singular-zero set of its face polynomial, after removing a monomial. Pairing \(F\) with an exposing normal gives a nonzero multiple of the face value, and tangential derivatives give its other equations. The section \(1\) vanishes on the boundary since zero is interior. All proper face polynomials are reduced. One elementary argument uses their simple-root edge strings (up to Weyl action), which become squarefree geometric sums even on a finite cover. A repeated factor of positive width would give a repeated edge factor by taking an exposing direction of a summand edge, general in its normal wall so that the sum face is still an edge. See also the [face argument](UNIVERSAL_TORUS_DECK_THEOREM.md).

Thus the singular set on each orbit has codimension at least two within it. This gives
\[
                          a_{r-2}=a_{r-1}=a_r=V .
\]
Apply log concavity of the mixed degrees of nef divisors, the [Khovanskii–Teissier inequalities](https://arxiv.org/abs/math/0608260), to \(a_0,a_1,a_{r-2}\). Since \(a_1=d+B\), this gives the left inequality of (1).

For strict weights delete an internal node of the Dynkin tree. Its facet is the product of the orbit polytopes of the remaining components. Up to monomial the face polynomial is the product of their nonconstant Levi characters, in independent variables up to finite étale cover. Choosing a simple zero in each of two factors produces a singular set of dimension \(r-3\) on the facet. Such zeros exist because nonconstant factors with more than one monomial have zeros on the torus and are reduced. Consequently \(b=r-3\), and
\[
                         d\le a_{r-3}<V .
\]
This proves the strict assertions. In particular the visible orders do not exhaust the deficit in strict E6, E7 or E8. Orders with opposite signs might moreover cancel completely in a central product.

## 4. A numerical lower bound for the first loss

A computable contribution to \(V-a_{r-3}\) comes from **every disconnected deletion** \(i\), still at strict weights. Use one term per actual facet, including all Weyl translates. Let \(c_i\omega_i^\vee\) be the primitive outward normal in the effective lattice dual, let
\[
 h_i=c_i(\lambda,\omega_i^\vee),\qquad p_i=l_i+1,
\]
where parentheses here mean evaluation and \(l_i\) is the ordinary label. Write \(V_i\) for the normalized \((r-1)\)-volume of the facet in its actual parallel lattice. If the component ranks are \(n_1,\ldots,n_s\), the contribution is at least
\[
 \boxed{\displaystyle
        \min(h_i,c_i p_i)\ V_i
           \sum_{j<k}\frac{n_j n_k}{(r-1)(r-2)} .}                    \tag{4}
\]

For the degree factor take the two vanishing factors in components \(j,k\). In the toric facet variety their zero divisors have the classes of the two respective polytope summands with monomial translations removed. They cut properly, with reduced generic intersection in the open orbit. Indeed on every boundary orbit the restricted equations still split in independent variables and each either has a divisor or is a unit. Thus no codimension-two component is confined there. One can pull back from the product of the toric component varieties through the finite lattice cover, since the fan is the product fan. Expanding the two summand classes times \(H^{r-3}\) by the multinomial formula gives exactly \(V_i n_j n_k/((r-1)(r-2))\). Three factors vanishing or singularities within one of the chosen factors do not occur at the generic points used here. Components from different pairs are therefore counted separately.

For the multiplicity work at a generic point of this intersection. The toric variety is smooth along the open facet orbit. Take radial parameter \(x\) and two local angular parameters \(u,v\) given by the vanishing factors. The chamber-normalized scalar has the form
\[
                 U(x,u,v)\,uv + O(x^{c_i p_i}),\qquad U\text{ a unit},
\]
with other angular variables suppressed. Indeed group the Weyl numerator by left Levi cosets. The first nonidentity coset loses at least \(p_i\) in the omitted simple root by the first outside reflection in a reduced lowering path. Divide out the Levi denominator before evaluation. The outside denominator is a unit along that orbit. Local monomial choices affect only units. The normalized gradient sections are logarithmic radial and regular angular derivatives with additional constant multiples of the scalar, from its monomial. The constant section in the polytope system has order \(h_i\). Hence the base ideal there is **contained in**
\[
                      (u,v,x^{\min(h_i,c_i p_i)}) .
\]
Its multiplicity is at least that of this parameter ideal by monotonicity, giving (4) by (3). The estimate needs no assumption on whether the next numerator layer vanishes.

If that next normalized numerator coefficient is a unit at the generic point and \(c_i p_i<h_i\), the multiplicity there is exactly \(c_i p_i\). Indeed eliminate \(u,v\) by two angular gradient equations, which have invertible linear part in those two variables. Their solutions have order at least \(c_i p_i\) in \(x\). The radial equation then has that exact order, with coefficient proportional to \(c_i p_i-h_i\). The remaining ideal in the transverse one-variable ring is generated by this power. If \(h_i\le c_i p_i\), the constant section gives equality in the same way. These arguments can be made in the completed regular local ring, choosing the other coordinates as independent parameters over the generic residue field. Other strata can still enter (3).

In fact there is an exact truncated rule at every such generic pair. Choose coordinates using the two *angular* derivatives of the scalar numerator \(G=x^{h_i}\chi\). Use the true radial parameter and a torus chart so no extra monomial needs to be removed. Solve \(G_u=G_v=0\) formally and call the resulting critical scalar \(S(x)\). Its coefficients are in the generic residue field, allowing differentiation in the other angular variables after a separable extension if needed. The remaining ideal is generated by \(x^{h_i}\), \(xS'-h_iS\) and those angular derivatives of \(S\), by the chain rule. It is precisely the power of \(x\) with exponent \(\min(h_i,\operatorname{ord}_x S)\), since differentiation in the other angular variables cannot lower this order. Thus that minimum is the exact multiplicity. For instance if one of the two smooth factors persists as a fixed angular factor of \(G\), the critical point is still their crossing, allowing the second factor to deform. Then \(S=0\) and the multiplicity is \(h_i\). Only coefficients below \(h_i\) can matter.

## 5. Consequences and checks

For each E6 triple entry with nonzero total the affine part alone satisfies
\[
               B_{\rm aff}\ge27\min\{(\lambda,\omega_1),
                                                (\lambda,\omega_6)\}.
\]
See the [independent argument](WEIGHT_MOMENT_AUDIT.md). For strict rank at least four, (4) and this bound apply to **different** terms of (2), so the two lower bounds can be added. There is also a [uniform affine contribution](STRETCH_FACET_INERTIA.md) from common shifted divisors in every simple type.

For example take type A3 with \(\lambda=\rho\) and work on the root coordinates with the needed effective central extension. On either end deletion the angular A2 product consists of the three hypertori for root value \(-1\). They have three transverse double intersections in root coordinates. On the middle deletion the two independent factors give one double intersection. Every intersection persists exactly and no triple occurs. At such a point the two gradient equations remove the angular parameters by their invertible Jacobian, leaving only the radial power given by the height. Thus (3) is exact. The two end orbits have four facets each, height three and angular cover index one. The middle orbit has six facets of height two and angular cover index two. This gives loss \(8\cdot3\cdot3+6\cdot2\cdot2=96\). The root-lattice normalized volume of the A3 Weyl permutohedron is \(3!\cdot4^2=96\) by its spanning-tree zonotope decomposition. The effective volume is therefore **192**, giving \(d=96\). On the simply connected torus both numbers double. The [separate exact test](tools/check_degree_deficit.py) directly takes the effective inverse algebra at one target modulo 65,537. It finds dimension 96 and the Jacobian ideal test proves every point simple. Lifting each simple point to characteristic zero and varying its target independently of the reduction gives the same lower bound for generic degree, agreeing with the geometric upper bound. The test also compares the angular chamber formula.

These are deductions from the geometry of the actual scalar gradient, ordinary toric degrees, Hilbert–Samuel multiplicities and nef intersection theory. They give bounds and a first mixed loss in arbitrary rank. Computing all remaining mixed intersections from labels alone calls for additional work.

