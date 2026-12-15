# Polar rotation sums for shifted traces

## What changes at infinity

Use Bourbaki numbering over \(\mathbb C\). For an irreducible character \(\Phi=\chi_\lambda\), put \(F=D\Phi\), with logarithmic torus derivatives. In the [shifted trace problem](SHIFTED_TRACE_MONODROMY.md) the map is
\[
                 y=\frac{F}{a_\lambda(\Phi-c)}
\]
on the torus, where \(a_\lambda>0\) is the trace normalization and \(c\) is general. This is a rational variant of the original [Springer–Cayley construction](https://arxiv.org/abs/math/0109066), using [Rogers's formula](https://arxiv.org/abs/1701.01538). The shift can give **new central rotations even for self-dual characters**. At a finite escape wall for the original map one subtracts opposite orientations. At a pole the shifted problem places these orientations on different affine hyperplanes.

Here is an exact classification for a family containing every stretch of a full-volume input in exceptional simply laced type. We also give a sufficient test for full rotations on arbitrary weights, reducing the top pole tests to at most three variables in E6 and E7. The argument for smooth residuals works in general root systems.

Let
\[
       \lambda=(m-1)\rho+m\nu,\qquad m\ge1,\quad\lambda\ne0,
\]
where \(\rho\) is the Weyl vector. In the following table take simply connected \(G\). The integer \(d\) is the generic degree on the effective torus. If the representation kernel \(K\) is trivial, shifted monodromy is symmetric. The middle column records when \(K\ne1\), then of order three in E6 and two in E7. The last column applies under that condition.

| Type and \(\nu\) | Nontrivial \(K\) | Exactly when the total is zero |
|---|---|---|
| E6, \(0,3\omega_1,3\omega_6\) | always | \(m=1\bmod 6\) |
| E6, \(\omega_1,\omega_6\) | \(3\mid m\) | never |
| E6, \(2\omega_2\) | always | \(m=4\bmod 6\) |
| E7, \(0,2\omega_7\) | \(m\) odd | always |
| E7, \(3\omega_1\) | \(m\) odd | never |

**Theorem.** For the displayed zero-total cases the group on actual inverses is the subgroup of \(K^d\rtimes S_d\) with sum zero in \(K\). In all remaining cases it is the full wreath product. This is the individual shifted answer over the ordered Cartan, simultaneous Weyl quotient and Lie algebra bases, using the [projection monodromy theorem](SHIFTED_TRACE_MONODROMY.md). E8 has trivial center. The table includes the unstretched nonzero inputs \(m=1\). The [E6](E6_FULL_VOLUME.md) and [E7/E8](E78_FULL_VOLUME.md) degree theorems say precisely these nonzero inputs have full polytope degree. Stretches themselves for \(m\ge2\) do not have full degree.

For example the self-dual E6 adjoint highest root is \(\omega_2\). For \(2\omega_2\) already, the additive torus map is finite, yet shifting its trace denominator unlocks the full rotation total. Another example is \(\lambda=\rho\) in E6. In contrast \(\lambda=6\rho\) retains the zero-total constraint even after the shift.

These classification statements and pole arguments are project deductions. We use the earlier results linked here, the classical Weyl character formula, elementary lattice and fixed-point arguments, and [Huh, Theorem 1](https://arxiv.org/abs/1207.0553) for the signed Euler count on smooth very affine varieties. No priority claim is intended.

## 1. The largest pole in a given direction

Let \(M\) be the effective character lattice and \(N=M^\vee\). A valuation at infinity with torus orders \(-b v\), for \(v\in N\) primitive and \(b>0\), has pole order of \(\Phi\) at most \(bh\), where \(h=\max_\alpha\langle \alpha,v\rangle>0\) over its weights. We call equality a *top pole*. Write \(f_v\) for the face character at height \(h\), divided by one of its monomials to become a Laurent polynomial on the angular torus \(T_0\) of lattice \(M_0=M\cap v^\perp\). For rank \(n\), define
\[
                g_v=(-1)^{n-1}\chi_c(T_0\setminus V(f_v)).
\]
Here \(\chi_c\) denotes compactly supported Euler characteristic. This works for any face, including a nonreduced zero divisor. At a nonfacet \(g_v=0\), since a positive-dimensional torus factor is unused.

**Top pole rule.** The shifted hyperplane
\[
                 a_\lambda\langle y,v\rangle=h
\]
has rotation entry **\(-g_v v\)** modulo the original cocharacter lattice. For several maps, entries sharing that affine hyperplane must be collected together. For any one map no lower pole or finite escape can affect this entry.

Indeed use an inward radial coordinate \(t\) and angular coordinates \(z\). Locally
\(\Phi=t^{-h}z^\gamma(f_v(z)+O(t))\). At a top pole the angular values are units and the residue of \(f_v\) is nonzero. The tangential shifted map there is a translate and rescaling of \(D\log f_v\). Its degree is exactly \(g_v\) by applying Huh to the closed graph of \(f_v\) in \(T_0\times\mathbb C^\times\), allowing nondominance. For that valuation to dominate the hyperplane, its angular residues must have full transcendence degree. Thus the only possible prime is the ordinary toric divisor \(t=0\), whose orders are \(-v\) and whose residue degree is \(g_v\) when positive. Equivalently the local ring of the generic toric divisor is a DVR and admits no further nontrivial normalized discrete valuation dominating it in the same field. By the [shifted rule](SHIFTED_TRACE_MONODROMY.md), proportionality of hyperplane equations would require another prime to have exactly the same order vector divided by pole order, hence itself be top in the same direction. This proves the formula. A nonzero rotation here suffices for full shifted totals when the kernel has prime order.

### A small-dimensional test even without smooth faces

In exceptional simply laced type one only needs this test in E6 or E7 when \(M=Q\), the root lattice. The relevant facet normals up to Weyl conjugacy are fundamental coweights outside the coroot lattice. The angular lattice on omitting a node is just the retained root lattice. Up to a monomial, use the irreducible character with the retained labels. If the retained character does not descend to the root torus, divide by its highest monomial first. This makes no change to the zero test.

The signed Euler characteristic modulo the center prime \(p\) can be evaluated on the fixed locus of any \(p\)-subgroup acting on the angular open. Indeed for an order-\(p\) action the free locus is a degree-\(p\) covering of its quotient. Iterate along a central series. For A chains use letters modulo common scaling. Products over disconnected diagrams separate. The following reductions leave at most **three variables**, with no assumptions on multiplicities.

* In E6 omit 3 or 5. The diagram is \(A_1+A_4\). For \(A_1\) the answer is the retained label by the root string. For \(A_4\) a three-cycle sets three of the five letters equal, leaving two ratios. It fixes the other two letters, so cannot act by nontrivial rescaling.
* In E6 omit 1 or 6. The diagram is \(D_5\). Lift to the vector torus, a degree-two cover of the root torus. Divide Euler characteristics by two modulo three. A three-cycle sets the first three letters equal, leaving three variables.
* In E7 omit 2. The diagram is \(A_6\). A four-cycle and disjoint transposition set the letters equal in blocks of sizes \(4,2,1\), leaving two ratios. Omitting 5 instead gives \(A_4+A_2\), reducing to blocks \(4,1\) and \(2,1\), respectively. Each factor then uses only one ratio. Count distinct nonzero roots on each one-dimensional torus.
* In E7 omit 7. The retained \(E_6\) reduces to **one variable**. Inside its Weyl group take the even sign changes of the \(D_5\) on omitting 1. On vector letters the projection of the E6 simple root \(\alpha_1\) to \(D_5\) is minus a spin weight \(-(\epsilon_1,\ldots,\epsilon_5)/2\), \(\epsilon_j=\pm1\). A pair sign change adds \(\epsilon_i e_i+\epsilon_j e_j\) to \(\alpha_1\). Thus a fixed point has vector letters \(z_i\) with \(z_i^{\epsilon_i}z_j^{\epsilon_j}=1\) for every pair. They are therefore all \(1\) or all \(-1\), precisely the identity on the \(D_5\) root torus. Conversely that identity restriction suffices. The E6 root torus leaves the coordinate on \(\alpha_1\) arbitrary there. Again count distinct nonzero roots for parity.

For example these tests give full shifted rotations for further strictly dominant families with arbitrary omitted label in an allowed congruence class.

* In E7 retain all labels \(m-1\) off node 2 with \(m\) even. Give node 2 any positive even label.
* In E6 retain all labels \(m-1\) off node 3 with \(3\mid m\). Give node 3 any positive label congruent to \(-1\bmod3\).

The central kernel conditions follow by the inverse Cartan matrices. On each retained A chain the Weyl product excludes ratios in \(\mu_m\setminus\{1\}\). In E7 take the transposition-fixed locus successively, merging two letters while at least three remain. The restriction is always the same exclusion on the remaining letters. For the last two the fixed ratios are \(1,-1\) and only \(1\) survives, giving odd Euler characteristic. In E6 the \(A_1\) count \(m-1\) is nonzero modulo three. On the \(A_4\) chain merge three letters, then use a three-cycle on the three remaining letters. Only the all-equal point survives out of the cube-root progressions. These reductions involve the open complement only and require no smoothness of the deleted divisor.

When all top tests vanish there could still be horizontal totals or lower poles. We next explain why the stated stretch table is exhaustive.

## 2. No lower poles for smooth residuals

Take \(\lambda=(m-1)\rho+m\nu\). Assume the retained residual characters of \(\nu\) on **every proper face** have smooth torus zero schemes, allowing the empty scheme. A trivial input \(\nu=0\) also works. More precisely test all proper subsets of simple nodes, including faces unchanged by some inactive nodes. The Weyl character identity is
\[
             \chi_\lambda(t)=\chi_{(m-1)\rho}(t)\,\chi_\nu(t^m).
\]
We work on a finite torus cover as needed. The first factor is, up to a monomial, the product of simple factors \(t^\alpha-\zeta\) over positive roots and \(\zeta\in\mu_m\setminus\{1\}\).

Suppose a valuation at additive infinity contributes a shifted affine hyperplane. Then the vector \(F/\Phi\) remains finite at its general point by the infinity rule. In the above radial chart all roots outside the retained Levi contribute only units after removing monomials. The active angular root factors are independent of the radial parameter. The other possible zero comes from the residual factor, whose leading term is the powered retained character times a monomial.

At an angular limit every active root has powered value one. Reflection in each such root fixes that powered point. This holds also on a weight-torus lift because the action changes each weight by an integral multiple of the root. At a zero the logarithmic differential of the retained character, normalized by a monomial, is therefore perpendicular to all active roots. It is nonzero by smoothness and independent of their span, since the real root metric restricts nondegenerately there. Passing to powers is étale. Hence one can use as local normal coordinates independent active wall logs, together with the **moving** residual equation itself if active. With the radial coordinate fixed the unit-normalized character is a product of a unit and homogeneous linear forms \(\ell_j\) in those coordinates. The root walls are log-linear and any extra equation gives an independent coordinate.

If any form is active, the angular logarithmic derivative has a pole. Indeed among the denominators in \(\sum_j d\ell_j/\ell_j\) take those of largest positive order. Pair the leading covector sum with the coefficient of the normal displacement at that order. The result is their positive number, so there is no cancellation. This works over completed valuation rings after a finite extension and the angular coordinate changes have invertible Jacobian. The unit has bounded log derivative. This contradicts finiteness of \(F/\Phi\).

Thus every relevant limit has nonzero leading value. It is top, and only facets contribute. For \(m=1\) inactive Levi components can leave a face of smaller dimension. The formula then returns zero as required.

## 3. A projected-volume formula

Work in the case \(M=Q\). Omit a simple node \(i\). The angular lattice is the root lattice \(Q_I\) of the retained nodes \(I\), of rank \(q\). Write \(R_I^+\) for their positive roots. In the angular open first exclude
\[
                    z^\alpha\in\mu_m\setminus\{1\}
                       \qquad(\alpha\in R_I^+).
\]
Also exclude zeros of the powered residual \(f_I(z^m)\), with \(f_I\) the retained character of \(\nu\) divided by a highest monomial.

For disjoint subsets \(A,B\subset R_I^+\), let
\[
 L=\operatorname{sat}\mathbb Z(A\cup B)\subset Q_I,\qquad
 s=q-\operatorname{rank}L .
\]
Project the Newton polytope of \(f_I\) to the quotient lattice \(Q_I/L\). Write \(V(L)\) for normalized \(s\)-volume, using \(V=0\) in deficient dimension and \(V=1\) for \(s=0\). Then the weight for \(v=\omega_i^\vee\) is
\[
 \boxed{\displaystyle
 g_v(m)=\sum_{A\cap B=\varnothing}
 (-1)^{q+s+|B|}
 [L:\mathbb ZA+m\mathbb ZB]\,m^s V(L).}
 \tag{1}
\]

To prove this, expand the indicator for each root as \(1+\mathbf1_{z^\alpha=1}-\mathbf1_{z^{m\alpha}=1}\). Impose the middle term for \(A\) and the last for \(B\). Their common locus has the displayed number of connected components, each a translated torus of dimension \(s\). On taking powers every imposed root has value one.

The residual on each such component has Newton polytope the full projected polytope dilated by \(m\), and all its faces, including the whole, have smooth zeros. To see both claims expose a projected face by a covector annihilating \(L\) and use the corresponding original face. Its polynomial is reflection invariant up to monomials for all imposed roots, since those reflections preserve that exposing covector. At a zero its nonzero angular differential is perpendicular to the imposed span and hence survives restriction. This also rules out identically zero restriction, including cancellation of an exposed projected vertex. When \(s=0\) it forces nonvanishing. In deficient positive dimension there is an unused torus direction and Euler characteristic zero. Otherwise the complement has Euler characteristic \((-1)^s m^s V(L)\). Indeed its signed Euler count from Huh equals the degree of the log derivative. Intersect the \(s\) generic log-derivative equations as sections on the Newton toric compactification. Smoothness excludes base zeros. On a boundary orbit their solvability at a nonzero face value would require the prescribed log derivative to lie in that face's proper affine span. The general intersection thus has degree the normalized volume, by toric intersection theory. This proves (1).

On each residue class (1) is an integer-coefficient polynomial of degree at most \(q\). A period divides the least common multiple of the exponents of torsion in quotients by root subsets. Indeed first take the index of \(\mathbb Z(A\cup B)\) in \(L\). The remaining factor is the size of
\[
  H/mH,\qquad H=\mathbb Z(A\cup B)/\mathbb ZA.
\]
Its free part supplies \(m^{\operatorname{rank}L-\operatorname{rank}\mathbb ZA}\) and its torsion supplies periodic gcd factors. For A roots the exponent is one. For D roots it divides two, by signed connected blocks as in [the stretch proof](E6_STRETCH_TOTALS.md). In particular E6 top weights are polynomials per parity since only proper diagrams occur.

## 4. Deducing the table

The center and effective lattices follow directly from the Cartan matrices. In E7 the nontrivial fundamental classes occur at \(2,5,7\), so \(\rho\) has nontrivial class. In E6 they occur at \(1,3,5,6\), with opposite classes exchanged by duality, and \(\rho\in Q\).

For every input with a nontrivial kernel in the table the **additive** rotation totals vanish. For self-duals this follows by inversion, which pairs opposite valuations over negated targets and preserves their residue degrees. For \(m=1\) the effective torus map is finite. The remaining cases use the [E6 additive stretch calculation](E6_STRETCH_TOTALS.md). Therefore the shifted theorem reduces the whole question to the pole entries. The Weyl and Lie tests add no extra constraints in these types.

### E7

Only odd \(m\) matters. For \(\nu=0\) the angular arrangement complement is invariant under inversion. Modulo two reduce to the fixed two-torsion. All its \(2^6\) points survive because \(m\) is odd, giving zero.

For \(\nu=3\omega_1\), omit node 2. Formula (1) has period one here. Its parity at odd \(m\) equals that at \(m=1\), the angular \(A_6\) endpoint simplex volume \(3^6\). This is odd.

For \(\nu=2\omega_7\), omit 2 or 5. Both diagrams have only A components. The same argument reduces to \(m=1\), with respective volumes \(2^6\) and zero (inactive component). Omitting 7 instead leaves trivial residual, already covered by inversion. This exhausts the relevant normals.

### E6

We give the needed Euler residues for the two retained diagram types. Here entries are **ordinary compactly supported Euler characteristics of the angular open**. Multiply by \((-1)^5\) to obtain \(g_v\). The \(D_5\) entries distinguish trivial residual and twice-spin residual.

| \(m\bmod6\) | 1 | 2 | 3 | 4 | 5 | 0 |
|---|---:|---:|---:|---:|---:|---:|
| \(D_5\), trivial | 0 | 1 | 2 | 2 | 2 | 1 |
| \(D_5\), twice-spin | 1 | 2 | 2 | 0 | 0 | 1 |

In \(A_1+A_4\) for \(\nu=2\omega_2\), the residual is trivial on \(A_1\) and twice an endpoint on \(A_4\). The \(A_1\) Euler factor is \(1-m\). The \(A_4\) factor is always \(1\bmod3\). We prove these finite residue calculations below.

* For \(\nu=0\), the \(D_5\) test already gives a nonzero total unless \(m=1\bmod6\). In that residue all relevant tests vanish by (1) evaluated at \(m=1\), when the arrangement is empty.
* For \(\nu=\omega_1\) or \(3\omega_1\), omit 1 to get the trivial \(D_5\) residual again. Dually omit 6. The minuscule case requires \(3\mid m\) for the kernel. For the cubic and \(m=1\bmod6\) evaluate (1) at \(m=1\). Only the opposite \(D_5\) face has full dimension among the center-relevant ones. Its vector cubic polytope is a radius-three crosspolytope of normalized root-lattice volume \(16\cdot3^5\), zero modulo three.
* For \(\nu=2\omega_2\) both \(D_5\)'s are twice-spin. Their row and the \(1-m\) test leave precisely \(m=4\bmod6\) with no nonzero total.

This proves the classification given the residue calculations.

## 5. Exact residue calculations and independent checks

Here are two computations, one reducing by order three and one on all root intersections. Both use the elementary projection observation in the proof of (1), which also works on finite covers.

### Projecting the twice-spin polytope

Lift \(D_5\) to the vector torus, a twofold cover of the root torus. The twice-spin weight polytope is the convex hull of sign vectors in five coordinates with prescribed product. Intersections of root equalities \(z_i z_j^{\pm1}=1\) consist of pinned blocks at \(+1\) or \(-1\), and free blocks where the letters are identified up to inversion. This follows by choosing a spanning tree per component. An inconsistent sign cycle pins that component. Let \(b_1,\ldots,b_s\) be the positive free block sizes. In these vector coordinates the normalized projected volume is
\[
 V=s!\,2^s\prod b_i-
 \begin{cases}
     2^{2s-1}&\text{if }\sum b_i=5,\\
     0&\text{otherwise}.
 \end{cases}
\]
Indeed the projection sums signed coordinates in each block. A dropped coordinate can adjust parity, giving the full box. Otherwise at least one block is odd. Exactly half the corners are missing, and at each such corner a simplex of side two must be cut off. Every projected weight satisfies each cut inequality since changing one sign moves inward by two. All new edge endpoints are realized by just such a change. The cuts have disjoint interiors since two forbidden corners differ in blocks of even total size at least two, hence have one-norm distance at least four. This proves the volume formula. For trivial residual replace \(V\) by the indicator of \(s=0\).

### The three-cycle calculation

Set the first three vector letters equal. After deleting repetitions and trivial equations the remaining angular arrangement tests are on the seven vectors
\[
       2e_1,\quad e_1\pm e_2,\quad e_1\pm e_3,\quad e_2\pm e_3 .
\]
The projected-volume argument applies exactly as before since the initial identifications are also root equalities. Count a free first letter with block size three before merging other letters. In each of \(3^7\) assignments to the unused, unpowered or powered constraint lists, take the torsion index by the gcd of the maximal minors of the rows, multiplied by \(m\) for each powered row in that minor. Multiply by \((-1)^{|B|}(-m)^s V\) and sum. The resulting fixed-locus Euler characteristics are

| Residual | \(m\) odd | \(m\) even |
|---|---|---|
| trivial | \(-4(m-1)(5m^2-5m+1)\) | \(-2(10m^3-20m^2+12m-1)\) |
| twice-spin | \(-4(108m^3-102m^2+23m-1)\) | \(-2(216m^3-204m^2+46m-1)\) |

Four evaluations per parity suffice since degree is at most three. The period divides two by the same signed-block proof (the row \(2e_1\) imposes a pin). Divide by two modulo three for the covering. This gives the displayed residues on the root torus.

For the \(A_4\) factor merge three letters. On three letters modulo scaling there are three ratio tests. Use the same expansion. If the unpowered graph has rank \(a\) and the combined graph has rank \(r\), the index is \(m^{r-a}\) by saturation. The free dimension is \(s=2-r\). The projected endpoint simplex has normalized volume \(2^s\), since merging letters preserves every pure square. Thus sum \((-1)^{|B|}m^{r-a}(-2m)^{2-r}\) over the 27 assignments. This gives \(12m^2-9m+1\).

### Independent calculation without reducing by symmetry

Instead of expanding indicators, stratify the **powered** torus by the exact set of root equalities. For each connected root intersection, take the Euler characteristic of the residual complement on the whole intersection, namely \((-1)^s V\), then subtract the corresponding open-stratum counts on all stricter connected intersections. This gives the open-stratum Euler characteristic by ordinary downward subtraction.

Over each stratum the allowed lifts are precisely the \(m\)-th roots satisfying *all the same root equalities*. Indeed equal powered letters along a root must already be equal there for the lift to avoid the forbidden ratios. Count lifts and multiply by the open-stratum Euler characteristic, using Euler multiplicativity for finite covers.

For the vector torus enumerate signed partitions as above. The pinned sets at each sign must be empty or have size at least two. Every such prescription occurs by using both signs of a root equality to pin a pair and then adjoining the other pinned letters. Free blocks have relative signs up to simultaneous reversal inside each block. This gives 599 connected intersections including the whole space. For odd \(m\) each pin has a unique allowed lift at the same sign. For even \(m\) a negative pin has none and a positive pinned block has two. The free blocks contribute \(m^s\) in all cases. Summing and dividing by two for the covering gives on \(D_5\)

| Residual | \(m\) odd | \(m\) even |
|---|---|---|
| trivial | \(-480m^5+1440m^4-1600m^3+800m^2-171m+11\) | \(-480m^5+1440m^4-1600m^3+800m^2-141m+1\) |
| twice-spin | \(-28800m^5+50880m^4-30240m^3+7080m^2-595m+11\) | \(-28800m^5+50880m^4-30240m^3+7080m^2-535m+1\) |

For \(A_4\) use ordinary set partitions, with \(m^s\) lifts and \(s\) one less than the number of blocks. This gives \(360m^4-600m^3+300m^2-45m+1\). All three results agree modulo three with the independent fixed-locus calculations, accounting for the vector cover.

The [checker](tools/check_polar_rotation_test.py) replays both exact computations and optionally recomputes all needed demicube volumes directly from projected vertices. It supplements the all-\(m\) proof and the separate smoothness checks in the full-degree notes.

~~~sh
python tools/check_polar_rotation_test.py
sage -python tools/check_polar_rotation_test.py --polytopes
~~~

## What this leaves open

For characters outside the given families the top pole rule still applies. In general it can miss contributions of smaller pole order, where the leading character vanishes. The [shifted projection theorem](SHIFTED_TRACE_MONODROMY.md) gives an exact test using the entire norm, as well as the rule for coincident hyperplanes in a joint problem. Formula (1) makes the smooth-residual individual test depend only on root intersections and polytope volumes. Extending a comparably small test to lower poles would require controlling the moving singularities of the face characters.
