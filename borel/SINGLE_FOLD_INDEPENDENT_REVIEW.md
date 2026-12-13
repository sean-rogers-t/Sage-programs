# Review of the finite-exception argument and an effective version

## Verdict and scope

I checked the [generic-weight graph construction](SINGLE_FOLD_GENERIC_WEIGHTS.md), [successive numerator comparison](SINGLE_FOLD_SURROGATE.md) and [unit propagation lemma](SINGLE_FOLD_UNIT_PROPAGATION.md). I found no unresolved step in their conclusion under the stated hypotheses. This is an internal review. It includes a different argument bounding the contributions invisible in the derivative sum, and an independent formal calculation testing the discrepancy equation.

**Effective consequence.** Fix a reduced irreducible root system of rank \(r\ge3\). There is a **computable** bound, depending only on that root system, on the strictly dominant integral weights for which a general vertex branch value can have an additional critical inverse beyond the stated deck orbit. Below “computable” means an upper bound can in principle be obtained by finite operations and effective published estimates. No practically useful numerical value is claimed here. No actual exception is known from this argument. The statement concerns that branch and permits further critical phenomena over special targets or other branches.

The geometric proof only requires ordinary uniform finiteness. The effective strengthening uses an extra published input on restricted Pfaffian families, identified below. In particular effectiveness does not presume an algorithm for detecting all identities among arbitrary restricted analytic functions.

## 1. Why an extra inverse supplies a curve

Use the notation of the three proofs. Coordinates \(a_i>0\) express \(\lambda\) in simple roots, \(A=\sum a_i\), \(q\) is the order modulo the root lattice. At the vertex use the scaled target \((R,Y)\), corresponding to \(\epsilon^{-A}(R\lambda+\epsilon Y)\) in unscaled coordinates. In the reduced critical equations put \(X_i=R z_i\), with \(R,X_i\ne0\). One has
\[
 \sum_i a_i^2/z_i=0,\qquad
 R^q\prod_i z_i^{qa_i}=1,\qquad
 Y=-\sum X_i\bar\alpha_i .
\]
Here a bar is projection along \(\lambda\). The generic directions of the reciprocal hyperplane really occur. Indeed prescribe \(1/z_i\) projectively on it and solve for the common scalar at any fixed \(R\ne0\). The open fold and nonvanishing conditions can be imposed together. A strictly dominant weight in irreducible rank at least three cannot be parallel to a root, as is seen from the highest long and short roots. Thus a generic vector in its kernel kills no root, as required in the [height comparison](STRETCHED_VERTEX_SEPARATION.md). In particular chamber height equal to \(A\) already gives only the expected points.

Suppose there is a further generic competitor. Follow it by an algebraic punctured arc \(s\), allowing finite extensions. The unscaled branch is nonconical, and finiteness at its general point follows from the escape hyperplane theorem. Near the moving general point the critical germ maps to that branch. One may first remove intersections with the other branch images, since the critical components through a finite point have hypersurface images there. After target scaling the continued vertex germ has a smooth analytic equation extending to the chosen limiting point.

Write the competing source as \(s(\epsilon)u\) and close the whole critical graph over the parameter curve. The total dimension is \(r\). The selected analytic branch equation holds on a total component through the limiting arc. For detail, take a local component carrying the punctured critical germ. The algebraic branch equation holds on it by continuation. Near a general punctured point on the arc the smooth continued factor is the required one, since the other local factors miss that point. The identity theorem on the chosen analytic component extends the factor equation. Equivalently the continued equation contains a dimension-\((r-1)\) germ in each of the punctured slices along the arc, so its zero set has a dimension-\(r\) component there and at the limit. Purity and the principal parameter cut give a dimension-\((r-1)\) special component. All statements about local coordinates here may use reduced supports.

The competitor's greater height forces the projection of the special graph to the \(u\)-torus into the singular set of the leading face zero scheme. Vanishing of the leading gradient also kills the value, by pairing with the exposing vector. A repeated irreducible nonunit Laurent factor would give a repeated edge factor. Indeed expose one edge of its Newton polytope by a general vector in the relative interior of the edge cone. Simultaneously exposed summand faces have dimension at most one and are parallel in the one-dimensional case, by genericity in that hyperplane. The resulting edge of the whole Newton sum contains the repeated nonunit factor in its initial polynomial. This contradicts the simple extremal root string. Passing to a finite torus cover preserves reducedness. The projected dimension is therefore at most \(r-2\).

On a general smooth open of the selected special component away from other components, the projection has constant rank locally. A fixed source \(u_*\) there gives a positive-dimensional fiber germ open in a component of the actual algebraic special target fiber. This uses the freedom to pick \(u_*\) near the arc. A distinguished point on a smaller subvariety of an uncontrolled fiber would not suffice. The limiting vertex equations and finite open conditions hold on an analytic piece. They persist on a general slice curve meeting that piece, choosing the indicated leading lift.

The bounded-degree proof for the special fiber in the graph note is justified by the separated-ball argument reviewed below. For the lift, the extra scalar \(z\) in \(X_i=a_i z-Y_i\) solves the cleared reciprocal equation. This is degree \(r-1\) with nonzero constant leading coefficient and homogeneous in \(z,Y\). Hence the lift costs degree at most \(r-1\) as a function field extension. The poles of \(z\) are bounded by the pullback of the hyperplane at infinity by comparing the leading term at each place. If the target curve has degree at most \(B\), put \(H=(r-1)B\). Then \(R,X_i\) have pole degrees at most \(H\), and \(z_i=X_i/R\) at most \(2H\). A degree bound for the graph curve in all these coordinates is the sum of the individual bounds by the divisor of a general affine linear combination. These estimates work through singularities by using the smooth complete model.

## 2. Checking the higher comparison

### Sign, power and choice of lift

In the vertex chart \(x_i=t^{-\alpha_i}=\epsilon z_i V_i\), the leading factor of the highest monomial is \(L=R\prod V_i^{-a_i}\) with the lift at \(V=1\) equal to \(R\). The reduced map is
\[
                 (L,-L\sum_i z_i V_i\bar\alpha_i).
\]
Let \(\alpha_i(v)=a_i/X_i\). The radial differential at \(V=1\) is \(-R a\cdot dV\). Pairing the transverse differential with \(v\) gives \((A-1)a\cdot dV\). Thus the normal is \(n=((A-1)/R,v)\). The critical restriction is an immersion at the ordinary fold. The critical equations augmented by the single radial displacement \(d\,\xi\), with \(\xi=(R/(A-1),0)\), consequently have invertible linearization.

Removing all Weyl numerator terms of height at least \(h\) preserves the leading fold since \(h\ge2\). Along interpolation from truncated to actual, differentiating the equation \(\mathcal F=P'-d\,\xi\) at a critical point eliminates all motion of that point after pairing with the instantaneous normal. The signed difference \(d_{\rm trunc}-d_{\rm actual}\) has **positive** sign against the derivative of the map. The new monomial derivative in that map has **negative** sign because \(x_i=t^{-\alpha_i}\). Division by the transverse scale costs one power of \(\epsilon\). The radial term therefore disappears and the first possible correction is
\[
     -\sum_{|\mu|=h}c_\mu z^\mu\sum_i\mu_i a_i/z_i
\]
at order \(h-1\). This applies also when the displayed value cancels. One needs \(P'\to(R,Y)\) on the actual continued branch in order to set \(d_{\rm actual}=0\). One does not need rates of convergence for its coordinates. The implicit solution is common locally at parameter zero for the whole compact interpolation interval.

As a separate check, [the replay](tools/check_single_fold_review.py) expands the full denominator reciprocal directly and computes **both** critical germs independently with exact power-series arithmetic. It holds the transverse target fixed, solves the determinant equation together with the transverse equations by coefficient lifting, and subtracts the radial displacements. This tests the same leading difference without differentiating an interpolating family. Dividing both targets by the constant \(R\) permits rational arithmetic even when the highest power has a nontrivial lift. All tested levels through height six pass, including equal-height sums and both orientations of the double edge. This is a regression check. The uniform argument is mathematical.

~~~sh
sage -python tools/check_single_fold_review.py
~~~

### Why extraneous branches do not invalidate the degree estimate

I checked in particular whether the correction graph could hide inside a larger-dimensional special projection, whether a bound from tiny charts really controls its global degree, and whether closure at a zero of the Weyl denominator introduces false critical points.

1. At a smooth point of the chosen reduced special graph piece use a general linear projection \(\pi\) with \(r-1\) coordinates, giving a local coordinate system on that germ. Cutting by its value isolates that point in the whole special germ. By the local finite mapping criterion the total graph map given by the parameter and \(\pi\) is finite near the point. On the chosen total component it is onto a base germ by dimension. Thus for each fixed nearby point \(p\) of the lifted curve the prescribed slice has isolated punctured lifts on the continued branch. The implicit truncated equations isolate the appended solution, even if other algebraic solutions are allowed.
2. Retaining all **fiberwise isolated** solutions is constructible by the local dimension criterion. Over punctured parameter and \(p\) this gives dimension at most two. Its projection has the same bound. Taking either closure introduces no component wholly over parameter zero, so the projected special fiber has dimension at most one. The actual correction graph is a whole component, by the discrepancy limit on an analytic open of the irreducible curve.
3. There is a stronger fact before projecting. The full special tuple with \(u=u_*\), \(V=1\), \(L=R(p)\), limiting target \((R(p),Y(p))\) and the claimed correction belongs to the full closure for general \(p\). The formula for this tuple is algebraic and the analytic open is dense. This controls the centers of the source and surrogate charts even over distant intersections with a general hyperplane. A statement only in the target projection would not ensure this.
4. The competing-source chart is fixed around \(u_*\), and the surrogate chart is fixed around \(V=1\). Their radii can depend on the weight. The earlier bounded monomials are coordinates on the base curve. **The point \(p\) ranges globally.** Restricting the base variable to one tiny log chart would be a real error. For instance the graph of \(z\mapsto z^M\) has unbounded degree although on a single shrinking chart \(z=\exp(Z/M)\) both coordinates have bounded frequencies.
5. On the actual side take closure of the derivative graph *before* imposing criticality at a removable denominator. For genuine punctured parameters the complement is dense and all derivatives extend analytically. This fiberwise operation recovers exactly the full derivative graph in the open chart. On the surrogate side the chosen analytic power sheet is locally open in the algebraic lift, since \(R\ne0\) and all \(V_i\ne0\). Thus isolation on this chart agrees with algebraic isolation in that fiber. Every sequence of full lifted solutions approaching the tuple of point 3 enters this sheet, because the other possible limiting ratios \(L/R\) are separated roots of unity.

### The uniform connected-component step

Intersect with a general hyperplane in the projected correction coordinates. It meets the graph component in its degree many points, isolated even in the entire projected special intersection. Surround them by disjoint small balls with boundaries missing the intersection. For all sufficiently small positive punctured parameters and sufficiently thin open tubes about the hyperplane, their chart projections in the tube miss every ball boundary. Otherwise pass to a convergent subsequence on a boundary and obtain a forbidden special point. Conversely, fixing one such tube, algebraic curve selection at each full tuple in point 3 gives punctured points in every ball simultaneously for all sufficiently small positive local parameters. This is because a nonconstant algebraic parameter on a curve germ takes all small values, as seen also on its Puiseux lift. Isolation is retained by selecting from the indicated constructible set. The resulting projected points lie in distinct connected components. The same argument for the first, uncorrected graph bound uses a complementary linear slice and additionally shrinks the \(u\)-chart for the boundary avoidance test, since \(u_*\) there is fixed only at specialization.

This explains the direction of the inequalities. It does not assume semicontinuity of component counts in arbitrary Hausdorff limits. The general finite bound follows from van den Dries, [*O-minimal Structures and Real Analytic Geometry*](https://archive.intlpress.com/site/pub/files/_fulltext/journals/cdm/1998/1998/0001/CDM-1998-1998-0001-a004.pdf), Example 1.6 and Corollary 3.3 on p. 130. The argument only needs definability of each punctured set as a fiber of **one fixed formula**, which is checked more precisely next.

## 3. Effective bounds for all the real-geometry steps

Binyamini and Vorobjov, [*Effective cylindrical cell decompositions for restricted sub-Pfaffian sets*](https://arxiv.org/pdf/2004.06411), §§1.1–1.4, Theorems 1–2, give effective cell bounds for sets defined by quantified restricted sub-Pfaffian formulas of bounded format and degree. The convention on p. 2 makes the constants computable from the chain and complexity data. Counting cells suffices for connected components. Here is why these stronger hypotheses hold.

* Use real and imaginary parts. The only transcendental operations needed are on small bounded charts, which can be shrunk by another fixed factor as necessary. Write the chart letters as \(\exp(Z/M)\), with each relevant frequency divided by \(M\) small enough that the complex arguments have real and imaginary parts in \([-1,1]\). For powers of \(V\) use this same parametrization, selecting the branch at one. No unrestricted logarithm or trigonometric function is needed anywhere. The graph for a bounded-argument complex exponential is restricted sub-Pfaffian. Use \(\exp x\) and \(u=\tan(y/2)\), with \(u'=(1+u^2)/2\), and express \(\cos y,\sin y\) rationally in \(u\). These functions are analytic on neighborhoods of the indicated intervals. One can introduce the bounded arguments as separate variables with fixed unary graph predicates, including when forming the lifted power.
* The two Weyl sums have uniformly bounded numbers of terms. Coefficients, derivative multipliers, linear equations, chart scales and powers of the *fixed punctured parameter* are real parameters. All other operations are fixed arithmetic formulas. Large old powers on the variable base are individual coordinates. No arbitrary label appears as an unbounded degree of a polynomial in variables of the formula. The denominator in the truncated map has a fixed root-system degree. Fiberwise closure, local isolation, tube membership and projection are first-order conditions with bounded numbers of variables and logical operations. They keep the chosen parameters fixed inside the relevant neighborhood tests.
* A projective curve of bounded degree \(b\) has bounded-complexity set-theoretic equations. For a point outside it, a general codimension-two linear space through that point misses the curve. Project to a plane with that space as a fiber, choosing the center disjoint from the curve and point. The projected curve has degree at most \(b\) and misses the projected point. Pulling back a separating equation suffices. A basis of all such forms in degrees up to \(b\) has computably bounded size. One can work on the resulting affine graph with just the required nonzero tests, with no need to encode an arbitrary analytic open on the curve.
* For application on unit boxes, replace each unbounded real variable by the image of \((-1,1)\) under \(t\mapsto t/(1-t^2)\), a semialgebraic homeomorphism. Clear denominators or use graph equations. This applies also to unbounded quantified variables. Treat parameters as coefficients or as additional bounded coordinates with fiber equalities. The metric tests are written in the original coordinates via this change. Thus formula sizes, degrees and Pfaffian chains admit explicit upper bounds from the graph templates and the previous curve degree. Nothing requires deciding which real parameters actually occur for moving arcs.

Consequently both the initial graph degree bound and each subsequent discrepancy degree bound can be taken effective, provided the step that recovers old monomials is also effective. We verify this now.

## 4. Effective propagation, including an exactly vanishing correction

Use the unit propagation notation \(d=\lambda+\rho-w(\lambda+\rho)\) in simple-root coordinates and \(L_d=\sum_i d_i a_i/z_i\). On the lifted curve the function bounded at this step is
\[
                   F_J=\sum_{d\in J} c_d z^d L_d .
\]
The \(d\)'s here have one common height \(\sum_i d_i\). Assume the curve meets the generic subsum conditions of the propagation note.

### Unit argument

The elementary Wronskian proof in that note suffices. In a minimal constant linear dependence of \(k+1\) functions supported off a finite set \(S\) in the sense that their zeros and poles lie in \(S\), omit a minimum-order function at each place. The possible Wronskians differ by nonzero constants as \(k(k-1)/2\)-fold differentials. Their degree bounds every pairwise ratio height by
\[
        \binom{k}{2}\max(0,2g-2+|S|).
\]
The denominator order minus the minimum order bounds each local pole of the ratio. For any minimal vanishing sum of at most \(m\) terms, the linear-dependence circuits connect the terms. Otherwise the component spans form a direct sum by taking bases and looking for a circuit across them, contradicting minimality. Thus a factor \(m-1\) times the preceding bound with \(k=m-1\) suffices. This is a weak form of the [function-field unit bound](https://doi.org/10.1017/S0305004100066184).

The stage bounds on heights of the \(z_i,F_J\) give an explicit bound on \(|S|\) after adjoining all nonzero \(L_d\), since every \(L_d\) has pole degree at most the sum for the \(z_i\). Curve genus is bounded by general birational plane projection from the initial lifted graph and the plane genus bound. Decompose the nonzero terms with \(-F_J\), if present, into minimal vanishing sums. Those in the group containing \(-F_J\) have bounded heights by ratio comparison, then divide by \(L_d\). A term identically zero has \(d\) proportional to \(a\) by the reciprocal generality condition. Its height follows from the product relation and a bound on that scalar, immediate from the fixed Weyl matrices and the bounded ratios of entries of \(a\).

Any remaining minimal identity holds identically on the reciprocal hyperplane by generality. Restrict to a general affine line in the reciprocals. All \(r\) coordinate roots are distinct since \(r\ge3\), using general intercept and slope on the hyperplane. No proper subsum becomes identically zero there. The unit argument on this line uses at most \(r+|W|+1\) exceptional points, including infinity. Dividing out the at-most-linear \(L_d\)'s adds at most two to a ratio bound. Reading orders at the distinct roots gives a **computable** bound \(D\) for every coordinate of \(d-d'\) within this invisible group.

### An alternative to passing to subsequences

Fix \(d_0\) in the invisible group, from \(w_0\), and put \(e=d-d_0\). All these small differences have height zero. The linear span of the \(e\)'s has dimension at most \(r-2\) as long as at least one Dynkin label is larger than a computable threshold. Indeed put \(\sigma=w_0^{-1}w\) and write \(\ell_j\) for the labels. Then
\[
 \operatorname{ht}(w_0^{-1}e)
     =\sum_j(\ell_j+1)\operatorname{ht}(\omega_j-\sigma\omega_j).
\]
The left side is bounded in absolute value by \(D\) times a fixed computable matrix constant. Every height on the right is a nonnegative integer and vanishes only for a fixed fundamental weight. Thus all such \(\sigma\)'s fix a common fundamental weight if its label is sufficiently large. Their differences lie in the translate by \(w_0\) of the proper root span omitting that node, by the chamber stabilizer description. The further height-zero condition lowers its dimension, since no root has height zero. If no label is sufficiently large the original weight is bounded already.

Here is a uniform linear algebra argument on a **fixed** hyperplane. Substitute \(u_i=a_i^2/z_i\), so \(\sum u_i=0\). After clearing the same monomial denominator the small Laurent powers \(u^{-e}\) become ordinary monomials. Eliminate \(u_r=-\sum_{i<r}u_i\), obtaining polynomials \(T_e\) with integral coefficients of degree at most \(2rD\). These polynomials are linearly independent. Any nonzero Laurent combination before restriction has Newton dimension at most \(r-2\), so cannot be divisible by the irreducible defining linear form of Newton dimension \(r-1\). This uses the Minkowski formula for Newton polytopes.

Set \(q_e=c_d\prod_i a_i^{2e_i}\) and \(P=\sum q_e T_e\). Factoring off \(z^{d_0}\) in the derivative identity gives
\[
 P\,L=-\sum_e q_e T_e\sum_i(e_i/a_i)u_i,\qquad
 L=\sum_{i<r}\left(\frac{d_{0,i}}{a_i}
                     -\frac{d_{0,r}}{a_r}\right)u_i .
\]
Use the coefficient maximum norm. The coefficient matrix of the \(T_e\)'s has a computable left inverse. There are only finitely many possibilities to check given \(D,r\). In particular \(\max|q_e|\le C_1\|P\|\) effectively and the right side has norm at most \(C_2\|P\|/\min_i a_i\).

For completeness, multiplication by \(L\) costs only a computable factor in this estimate. If \(L\ne0\), normalize its largest coefficient to one and write the result as \(x+\ell\) in the corresponding variable. For \(P=\sum_j p_j x^j\), recover \(p_j\) from the coefficient of \(x^{j+1}\) in the product by subtracting \(\ell p_{j+1}\). Since \(\|\ell p_{j+1}\|\le(r-2)\|p_{j+1}\|\), this descending recursion yields
\[
        \|P\|\|L\|\le
           \left(\sum_{i=0}^{2rD}(r-2)^i\right)\|P L\|.
\]
Hence \(\|L\|\le C_3/\min_i a_i\). The conclusion is automatic for \(L=0\).

It follows that \(d_0=t a+b\) with \(t=d_{0,r}/a_r\) bounded and every entry of \(b\) effectively bounded. Indeed all ratios \(a_i/a_j\) have bounds from the strictly positive inverse Cartan entries. The product identity now gives
\[
         \operatorname{ord}z^{d_0}
              =-t\operatorname{ord}R+\sum_i b_i\operatorname{ord}z_i
\]
at every place. Taking half the sum of absolute orders bounds its height, and the other powers in this group have small differences from it. This proves the effective propagation step even for complete cancellation. For weights below the label threshold one could also bound monomial heights directly by the bounded exponents times the earlier coordinate bounds.

### Finishing the quantitative argument

The number of positive numerator heights is bounded by \(|W|-1\). Iterate the degree and unit bounds, using sums of pole degrees for each enlarged graph. At the end let \(H'\) bound all the monomial heights. Some place has nonzero integral order tuple \(b=(\operatorname{ord}z_i)\) by nonconstancy and the product relation. View this tuple as a covector on the root span, with a fixed rational Weyl metric and dual norm. For \(P_0=\lambda+\rho\),
\[
 (H')^2\ \ge\
     \frac1{|W|}\sum_w|\langle b,P_0-wP_0\rangle|^2
   =|\langle b,P_0\rangle|^2+
                      \frac{\|b\|^2\|P_0\|^2}{r}.
\]
The orbit has zero mean and scalar second moment by irreducibility and symmetry. The nonzero integral covector has norm bounded below by a positive computable lattice constant. This gives the desired bound on \(P_0\) and hence on all labels.

The large constants have not been evaluated. A finite reduction alone does not verify the exceptional inputs. In particular neither the effective version nor the formal replay proves that the set of genuine exceptions is empty.
