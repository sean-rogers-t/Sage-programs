# A height test for joint shifted monodromy in E6

This complements the [27-number rule for the original map](E6_HEIGHT_RULE.md). Keep **every** strictly dominant E6 highest weight \(\lambda\) with all shifted labels \(\lambda_i+1\) divisible by three. Use
\[
           \Phi=\chi_\lambda,\qquad
           y=\frac{D\Phi}{a_\lambda(\Phi-c)}
\]
on the torus, with the trace normalization \(a_\lambda\) and one common general \(c\) of the [shifted trace problem](SHIFTED_TRACE_MONODROMY.md). Work over \(\mathbb C\), with root lengths squared two, and write \(\omega_i\) also for the corresponding coweights.

**Every individual shifted group is the full central wreath product** in this family. For a finite list of distinct inputs, the following small matrix over \(\mathbb F_3\) gives the entire space of possible **joint** rotation totals. In each input use the same central generator, the class of \(\omega_1\) in the coweight lattice modulo coroots. If the effective degrees are \(d_j\), start with the product
\[
          \prod_j\left((\mathbb Z/3)^{d_j}\rtimes S_{d_j}\right).
\]
Retain exactly those permutations whose vector of rotation sums belongs to the column span of the matrix. This gives the geometric monodromy on actual inverse points. The answer is the same on the ordered Cartan base, after forgetting the Weyl marking and on the Lie algebra base. We use a common general parameter and the common target normalization as in the shifted theorem. For group sizes the generic degrees are computed separately.

## Instructions

Use one row per input. There is one column for the orbit of the original wall and there are affine columns labeled by
\[
                       (i,z),\qquad i\in\{1,3,5,6\},\quad z>0 .
\]
Only finitely many columns occur. Add all entries having the **same** label, keeping the inputs in their own rows. A common positive renormalization of all \(z\)'s makes no difference. For instance by Weyl dimension and the trace of the Casimir one can use
\[
       a_\lambda=\dim V_\lambda\,(\lambda,\lambda+2\rho)
\]
up to such a factor.

For each input:

1. Put \(h_i=(\lambda,\omega_i)\). For each \(i=1,3,5,6\), add \(s_i\) at \((i,h_i/a_\lambda)\), where
   \[
                     (s_1,s_3,s_5,s_6)=(1,-1,1,-1).
   \]
2. Use the [height rule](E6_HEIGHT_RULE.md) for \(J_+,J_-\). Add \(J_+-J_-\) in the original wall column. This sign uses the positive generator specified above.
3. Do the following for \(i=1\) with the 27 signed heights of the positive pass, and \(i=6\) with those of the negative pass. In the table \(d\) is the **gap from the largest signed height to the largest signed height of opposite parity**. Use it only in the rows where such an odd or even height is needed. These are integer gaps in heights of \(\lambda+\rho\), without division by three. The type of the largest among eleven even heights, when that is the overall maximum, is called distinguished if it equals minus one quarter of the sum of the eleven even heights. Equivalently use the singleton test of the height rule.

   Read each pair \((l,c_l)\) as follows. If \(l<h_i\), add
   \[
                        s_i c_l
                         \quad\text{at}\quad
                        (i,(h_i-l)/a_\lambda).
   \]
   **Skip equality** and all larger \(l\). Empty rows add nothing.

| number even | largest | extra pairs \((l,c_l)\) |
|---|---|---|
| 27 | any | none |
| 15 | even | \((0,1)\) |
| 15 | odd | \((d,1),(3d/2,-1),(2d,1)\) |
| 11 | odd | none |
| 11 | distinguished even | \((6d/5,-1),(13d/10,1),(3d/2,1),(17d/10,-1)\) |
| 11 | other even | \((2d,-1),(3d,1),(9d/2,-1),(11d/2,1),(17d/2,-1),(10d,1)\) |

This is a column test, so full monodromy for each input separately does not suffice to infer the joint product. If, for example, all \(h_3/a_\lambda\) are distinct across the list, the shifted groups form the whole product, since already the \(i=3\) columns span everything. This gives a useful contrast with the original problem.

**Consequence for arbitrarily long chains.** If the list is totally ordered by componentwise comparison of the six labels, the joint shifted group is the **whole product**. This includes every finite list of distinct stretches along any one direction. The original maps in the same list have at most one common total parameter.

Indeed put \(P_j=\lambda_j+1\ge3\) and extend all formulas on these real coordinates. Writing \(b_j=(\omega_3,\omega_j)\), one has \(h_3=\sum b_j P_j-15\) with \(\sum b_j=15,\ \max b_j=4\) by the inverse Cartan matrix. In particular \(h_3>b_jP_j\) for each \(j\). On the other hand \(\partial_{P_j}\log a_\lambda\ge1/P_j\) by the simple-root factor in the Weyl dimension formula, since all other factors and the positive Casimir factor are nondecreasing. Thus \(h_3/a_\lambda\) strictly decreases separately in every label.

## Proof

These are project deductions. The prior inputs are the [projection and transfer theorem](SHIFTED_TRACE_MONODROMY.md), the [top pole interpretation](POLAR_ROTATION_TEST.md), the [uniform congruence argument](STRETCH_UNIFORM_CONGRUENCE.md) and the [E6 parity comparison](E6_PARITY_CHAMBERS.md), with their classical ingredients. We explain why the same local analysis computes *all* polar columns, including their positions.

### Which polar meridians can matter

Use stretch \(m=3\) and \(\eta=(\lambda+\rho)/3\), even when the input admits a further stretch. In the [fixed resolution formula](STRETCH_QUASIPOLYNOMIAL.md), a polar vector has just the open-divisor contribution (6). A divisor with powered order \(u\) gives first projection
\[
          (-1)^{n-1}\chi_c(E^\circ)\,(C/m)\,u
\]
when the scalar has strictly negative order there, on the hyperplane specified by that pole order relative to the torus order. The arrangement choice count \(C\), made before quotienting by radial ramification, is the one in that formula. Here \(n\) denotes torus dimension. We reduce the first projection modulo the coroot lattice. Thus only rank \(n-1\) root equalities in the inclusion-exclusion for \(C\) can matter, as in the uniform congruence. This applies to each affine wall separately. On the full torus these equalities require a fundamental coweight direction. Up to Weyl action the possible noncentral-zero orientations are
\[
                      v=-\omega_i,\qquad i=1,3,5,6.
\]
They have \([-v]=s_i[\omega_1]\) by the inverse Cartan matrix.

When all the powered tied root values are one, the seed residual is a unit after normalization. Use the product model of the uniform congruence. In an open divisor contributing at that point there can be no angular boundary. Hence the tied values must be identically one on the powered stratum, since additional root equations through the point would give an angular boundary there. The relevant open divisor is just the point at the radial end of the one-dimensional equality torus. Indeed the retained root lattice splits off, and its common identity point is unique. On the restricted torus used below the projected tied roots also generate its whole angular lattice. To give a pole, the identical root equalities must all lift to one. This leaves exactly \(m\) radial choices and their maximal pole height \(h_i\) on unpowered coordinates. The Euler sign is minus, so this gives \(-v\), precisely step 1. One takes a smooth fan with this primitive ray. For \(i=3,5\) the tied systems are \(A_1+A_4\). A full-rank subset generates their whole root lattice, so this is the only surviving contribution. In particular **each individual row has a nonzero entry**, proving the individual statement.

### The fixed torus also computes each polar slope

For \(i=1,6\), apply the order-three [fixed torus proof](FIXED_EULER_ROTATIONS.md) used in the odd stretch calculation. It works slope by slope at poles as well. Indeed choose the equivariant smooth boundary model with scalar extending to the projective line. On an open pole divisor, the reciprocal scalar is a local defining power times a unit. For a source order \(b v\) with \(3\nmid b\) an invariant character pairing to a unit modulo three forces every fixed point on the open divisor to be transverse to that divisor in the fixed torus closure. This is exactly the normal-character argument of the fixed torus proof. Consequently both the radial order and the pole order restrict unchanged. Conversely the open divisors in that closure are the transverse restrictions there, and a pole on one requires a pole upstairs. Euler reduction to the fixed locus thus respects each slope. The dimension drops by two so the Euler sign stays minus.

Work now on the rank-four fixed torus. The only surviving location besides the identity of the angular torus is the mixed point \(p\) of [§1 of the odd stretch proof](E6_ODD_STRETCH.md), by the same projected-root rank test. Use the dual input when reading the second orientation. Inversion reverses both source and target, preserving the relative positive pole height.

### Reading the affine heights from the local cumulative function

At \(p\) keep a variable threshold \(t\ge0\) in **unpowered** units. For the given orientation let
\[
                         C(t)=J(f,t/3)
\]
in the notation of [the nearby Euler rule](E6_PIN_NEARBY.md), with \(t=0\) defined by the same formula. This is computed before the common outer sign. The letter \(C(t)\) here denotes a cumulative Euler sum, separate from the earlier lift count \(C\). More concretely each entry of that sum has a threshold
\[
             l=3\frac{\operatorname{ord}_E (f\prod A_j^{b_j})}
                         {\operatorname{ord}_E T}
                \in[0,\infty],
\]
where \(T\) is powered radial and the \(A_j\) are powered local angular parameters. An identically zero scalar gives \(+\infty\). A finite threshold contributes its signed open order multiplied by \(\mathbf1_{t\le l}\). This follows from the open-divisor proof of the nearby rule, including \(t=0\). Since all the angular functions vanish or stay bounded at the mixed point, there are no negative thresholds. The three lift multiplicities become exactly the alternating signs modulo three. Cases with a positive bit outside the free angular subset have identically zero scalar, hence no polar weight.

The actual scalar also contains the pole factor of powered height \(h_i/3\). Thus a term contributes to the polar part exactly when \(l<h_i\). Its affine hyperplane is
\[
                  \langle y,\omega_i\rangle=(h_i-l)/a_\lambda
\]
by the shifted meridian theorem. Its order vector modulo the coroot lattice is the jump \(C(l)-C(l+)\) times \(-v\), where \(l+\) denotes the right-hand limit. Indeed on the mixed fiber the powered torus order is \(v\,\operatorname{ord}_E T\), the radial choices cancel the radial denominator, and the outer sign is minus. This argument uses no mixed **pair** terms, since there are none at a strict pole.

The table is exactly the jump list of this function.

* For a unit residual, the empty subset gives one only at zero. The other subsets give zero. Thus the extra zero-height **deficit** duplicates the top entry.
* With fifteen even heights and an odd maximum the diagonal calculation in the parity proof has radial term of depth \(d/3\). Keep all thresholds, including those below the attained pole-height range. The empty subset contributes \(\mathbf1_{t\le d}\). Every subset containing the cubic axis has zero jump modulo three by the product factor three. The two quadratic singletons together contribute \(-4\mathbf1_{t\le d}+4\mathbf1_{t\le3d/2}\). Their pair contributes \(4\mathbf1_{t\le d}-8\mathbf1_{t\le3d/2}+4\mathbf1_{t\le2d}\). These are the exceptional open-order terms of the diagonal blowup, before any mixed pair is added. They give precisely the stated three jumps modulo three.
* With eleven even heights the empty subset contributes the constant one. An odd maximum gives no further term by the relative spin calculation. For even maxima use (11) of the parity proof **before dropping any indicators by inequalities on the actual pole height**. That computation is valid for the variable threshold \(t\), with ratio \(x=t/d\). Its two coefficient lists give the remaining rows, including the two small thresholds in the distinguished case.
* With 27 even heights the shifted seed \(\eta\) is even. Its residual therefore factors by the stretch-two product. At the mixed point this is exactly the angular product (7) in the parity proof times a unit, since the squared angular point has all roots equal to one and the normalized smaller residual is nonzero there. This remains true throughout a neighborhood in the radial coordinate. Resolve that fixed angular arrangement independently of the radial variable. For nonempty angular subsets every boundary point over the pin is on an angular boundary as well as the radial section, so gives no open radial order. The empty subset has identically zero scalar. Hence there is no finite jump.

Finally the original meridians contribute step 2 by the [parity rule](E6_PARITY_CHAMBERS.md). These are through the origin and cannot coincide with polar walls. Positive heights allow unique identification of the dominant normal direction, and the Weyl action preserves positive meridians and the center classes. Therefore the affine coincidences are exactly the equal labels prescribed above. The shifted transfer theorem gives the joint group including all zero-total permutations. No Weyl discrepancy can add order-three totals, since the Weyl group is generated by involutions.

## Checks and scope

The [verifier](tools/check_e6_shifted_height_rule.py) compares all listed jumps against direct residue sorting and uncollected weighted angular contributions, including jumps beyond the actual height. It tests three lists of fifty stretches and a collision for two unrelated weights. For example the two inputs with \((\lambda+\rho)/3\) equal to
\[
                  (1,4,1,5,4,2),\qquad(1,2,1,6,3,4)
\]
have an identical normalized height at node 3. Their full two-row matrix still has rank two. A single coinciding column therefore need not impose a relation. The [separate degree checks](STRETCH_DEGREE_CONGRUENCE.md) also compare top residues for pure stretches by counting signed arrangements.

~~~sh
python tools/check_e6_shifted_height_rule.py
~~~

This proves a finite decision for arbitrary lists in the specified sublattice. Whether a deficient joint rank occurs there is a separate question.
