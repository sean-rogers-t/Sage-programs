# One fixed resolution computes entire stretch families

## Main results

Fix a simple simply connected complex algebraic group of rank \(n\), a positive system of roots, and a dominant integral weight \(\nu\), possibly zero. Consider the irreducibles with highest weights
\[
             \lambda_m=m(\nu+\rho)-\rho,\qquad m\ge1,\quad
                        \lambda_m\ne0 .
\]
Here \(\rho\) is half the positive root sum. The term *stretch* will always mean this operation. We impose **no smoothness condition on the face characters**, including those of \(\nu\).

Let \(D\) denote logarithmic-coordinate differentiation on a torus, without taking the logarithm of the function. The original [Springer–Cayley problem](https://arxiv.org/abs/math/0109066) is the inverse problem for \(D\chi_{\lambda_m}\), up to the [fixed linear identification for each representation](https://arxiv.org/abs/1701.01538). Use the actual simply connected torus of weight lattice \(P\) first. Its generic degree is also the generic group degree, by restriction to regular semisimple targets. Write
\[
       A_\eta(x)=\sum_{w\in W}\det(w)x^{w\eta},
                 \qquad \eta=\nu+\rho
\]
for a fixed Weyl alternant. Its gradient is taken on this same actual torus.

**Theorem.**

1. The generic degree \(d_m\) is eventually a quasi-polynomial of **exact degree \(n\)**. The leading coefficient is the same on every residue class. More precisely
   \[
             \boxed{d_m=m^n\deg(D A_\eta)+O(m^{n-1}).}
   \]
   One fixed geometric calculation below gives \(d_m\) for **every** \(m\). The only breakpoints come from signs of explicit affine functions of \(m\). The effective degree is obtained by dividing by the periodic order of the central kernel.
2. For all sufficiently large \(m\) the same calculation gives every oriented source-order sum over finite escape walls and over radial infinity. Its output is a **bounded number** of rays whose directions before making them primitive are affine in \(m\). The total integral vector on each oriented ray is polynomial on residue classes, after eventual merging of identical rays. In particular the possible rotation totals in both the original and [shifted trace](SHIFTED_TRACE_MONODROMY.md) problems over the ordered target are eventually periodic. This remains true jointly for any fixed finite list of inputs stretched by the same integer. Here rotations mean the sums for the central cover from the actual torus to the effective torus. Inversion-paired conventions can additionally need finer data. For a joint calculation use common trace normalization.
3. In **E6 and E7** the total subgroups in part 2 eventually depend **only on \(m\bmod6\)**. This includes joint constraints and holds also on forgetting the marking and over the Lie algebra base. Combined with the [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md), this determines the form of the original generic permutation group in the whole family from six eventual total tests and the degree formula. The shifted theorem gives the corresponding shifted result. The packet sizes and degrees are of course allowed to vary.

One consequence for weights divisible by three is a finite reduction **along each such stretch family**. For instance \(\lambda_m\in3P\) is tested by \(m(\nu_i+1)=1\bmod3\) at every node. Whenever this is possible it fixes \(m\bmod3\), leaving two eventual total tests. This does not identify their outcomes without the geometric data, and it does not assert that arbitrary Cartan cubes have vanishing additive total. The analogous shifted vanishing already fails at \(\lambda=3\rho\), by the [smooth-residual classification](POLAR_ROTATION_TEST.md).

These statements are project deductions, without a priority claim. We use the Weyl character formula, characteristic-zero resolution, elementary toric intersection theory, the standard relation between simple normal crossings boundaries and Chern–Schwartz–MacPherson (CSM) classes, the [scalar comparison](SCALAR_PROJECTION_THEOREM.md) and [oriented escape formula](BOUNDARY_EULER_ROTATIONS.md). The CSM comparison uses [Esterov, Theorem 1.1](https://arxiv.org/abs/2408.06270) on the whole smooth graph. We spell out the local toric and Euler accounting because modifying a possibly singular zero set in the torus without a correction can give wrong answers.

## 1. Which vectors to compute

Let \(M\) be the actual character lattice \(P\) or a fixed intermediate lattice between \(Q\) and \(P\), with \(Q\) the root lattice. Use \(M\) only at values of \(m\) with \(\lambda_m\in M\). Write \(N_P,N_Q\) for the duals of \(P,Q\), respectively. Let \(N=M^\vee\), \(T=\operatorname{Hom}(M,\mathbb C^\times)\), and \(\Phi=\chi_{\lambda_m}\). Use vanishing-positive orders. For general \(c\) form the closed graph
\[
       U=\{(x,u):u=\Phi(x)-c\ne0\}\subset T\times\mathbb C^\times.
\]
Over a generic affine target line take the inverse curve of \(D\Phi\) in \(U\). Its weighted tropicalization consists of rays with order vectors in \(N\oplus\mathbb Z\). Store a ray by its **whole vector**, the sum of orders on the normalized curve with that oriented direction. This equals the primitive ray generator times its tropical multiplicity. We need the horizontal rays \((v,0)\) and the poles \((v,k)\), \(k<0\).

By the [pencil theorem](ADDITIVE_TROPICAL_PENCIL.md) the following rules apply.

* The negative sum of the last coordinates at the poles is the degree on \(T\).
* For \(M=Q+\mathbb Z\lambda_m\) effective, reduce \(v\) modulo \(N_P\subset M^\vee\) for a rotation entry. A horizontal ray attaches to the target wall \(\langle y,v\rangle=0\) in both problems. Thus opposite orientations add there. For the shifted problem a pole gives one further entry at \(a_m\langle y,v\rangle=k\), where the normalized original output is \(y=D\Phi/a_m\). Distinct polar orientations need not combine. Use the sign of \(k\) as written.
* For several representations collect all entries on each common hyperplane before taking the subgroup generated by those columns.

One may transfer the whole vectors from \(P\) to the effective lattice by restriction of cocharacters and division by the covering degree \([P:M]\). Indeed taking inverse curves commutes with pulling back by this finite étale torus map, and on normalized completions the local ramification degrees over any point sum to the covering degree. Equivalently apply the construction directly on the effective lattice, which takes only finitely many values in the family.

## 2. A boundary rule that permits stratification

The inverse-curve class in every smooth complete ambient toric compactification is
\[
                         (-1)^{n-1}c^{\rm SM}_1(U)
\]
by the [scalar theorem](SCALAR_PROJECTION_THEOREM.md). The subscript is dimension. Thus one can partition \(U\) into **locally closed** smooth pieces, compute their CSM classes separately and add. Use the *same* outer sign even for smaller pieces.

Here is a convenient rule for a piece \(V\). Take a smooth complete model of \(V\), unchanged over \(V\), with simple normal crossings (SNC) boundary. For every boundary divisor \(E\) let \(w_E\) be its order vector on the ambient torus characters, and \(E^\circ\) its complement of all other boundary divisors. Add on its positive ray the signed vector
\[
                   (-1)^{n-1}\chi_c(E^\circ)\, w_E .
                   \tag{1}
\]
Discard zero vectors. Here \(\chi_c\) is Euler characteristic with compact supports. Sum by oriented ray, even when individual terms are negative. A zero-dimensional piece contributes nothing.

For justification, choose a smooth complete toric target fan containing all the nonzero order rays and all rays of the inverse curve. One may take a common projective refinement. The ambient character functions are monomials in boundary coordinates times units. Subdivide their order cones to map into that fan, then take a smooth subdivision. These ordinary toroidal modifications do not change (1). Indeed new boundary divisors over codimension at least two have open parts locally given by positive-dimensional torus fibers, of Euler characteristic zero. Old open divisors are unchanged. This argument uses Euler pushforward, so local torus coordinates suffice.

On the modified model push forward the logarithmic tangent Chern class to get \(c^{\rm SM}(V)\) in the target. This follows from inclusion-exclusion on the SNC boundary, the smooth CSM normalization and the adjunction formula, giving \(c(TX)/\prod(1+[E])\) on the model. Pair its dimension-one part with the invariant divisor of each chosen target ray. Pullback to a boundary divisor uses the toric support function of that ray divisor, with value one on its own primitive generator and zero on the other ray generators. Thus for each original boundary divisor it gives exactly the order magnitude on that ray. The degree of the logarithmic tangent class restricted to the divisor is \(\chi_c(E^\circ)\) by logarithmic adjunction or the residue sequence and the same inclusion-exclusion. New divisors make zero contribution even when their order maps inside a higher cone. Finally on the normalized inverse curve the same pairings measure its order magnitudes by toric coordinates. Naturality and additivity give (1).

This use of CSM is important. Resolving the zeros and root equations *inside* the original torus may change its topology. We will compactify individual strata and keep their own boundaries. No interior resolution is silently treated as an isomorphism of the whole torus.

## 3. Fixed input data on the powered torus

Use \(X=x^m\), and let \(f=X^{-\nu}\chi_\nu(X)\) be the normalized residual. It is Laurent on \(Q\) even if \(\nu\notin M\). The character identity is
\[
        \Phi(x)=x^{\lambda_m} f(X)
                 \prod_{\alpha>0} H_m(x^{-\alpha}),\qquad
                      H_m(z)=1+z+\cdots+z^{m-1}.
                     \tag{2}
\]
The formula is also valid for \(m=1\).

Partition the powered \(M\)-torus into finitely many smooth connected locally closed strata \(Z\). On each, \(f\) is identically zero or nowhere zero, and there is an exact set \(B\) of positive roots with \(X^\alpha=1\). Take the open where \(f\ne0\) and \(B=\varnothing\) as one stratum.

For each \(Z\) fix a smooth complete SNC compactification. Arrange that all \(X^\alpha\) extend to the projective line for all roots by choosing a compatible toric compactification of the powered torus, closing \(Z\), and resolving. In particular at a boundary point the order vectors on \(X\) lie in a common closed Weyl chamber. Include graphs of other functions as needed, in particular extend \(A_\eta\) on the main open stratum when \(M=P\). For dimension zero no boundary data are needed.

We will use just open boundary strata \(S\) of codimension one or two, taking connected components separately. Let \(E_i\), \(1\le i\le s\), be exactly the incident boundary divisors, so \(s=1\) or \(2\). Record

* the integer \(\chi_c(S)\),
* the order \(u_i\in N\) of the powered torus coordinates \(X\) at \(E_i\), possibly zero,
* when \(f\ne0\) on \(Z\), its order \(f_i\) on \(E_i\),
* the set \(R_S\supset B\) of positive roots with \(X^\alpha=1\) on \(S\), and, for \(\alpha\in R_S\setminus B\), the integers \(r_{i\alpha}=\operatorname{ord}_{E_i}(1-X^{-\alpha})\ge0\).

The root condition is constant on each such \(S\). For roots outside \(B\) the rational function \(1-X^{-\alpha}\) has divisor supported on the boundary, and the root itself has compatible orders at a corner. Thus the root value is one everywhere there or nowhere. A root in \(R_S\) annihilates all the \(u_i\).

### Counting limiting root choices

Take local equations \(y_i\) at \(S\). Strip \(X\) of its monomials \(\prod_i y_i^{u_i}\) and denote its unit part at a point by \(\xi\in T\). For every \(A\subseteq R_S\) count
\[
 C_A(m)=\#\{\zeta\in T:\zeta^m=\xi,\
                  \{\alpha\in R_S:\zeta^\alpha=1\}=A\}.
 \tag{3}
\]
These are counts of local root choices, including all sheets, before any boundary ramification quotient. They are independent of the point of \(S\) and of the local equations. Here is the lattice calculation.

For each \(J\) with \(A\subseteq J\subseteq R_S\) first require equality on \(J\). Write \(L=\operatorname{sat}_M\mathbb ZJ\). Every character in \(L\) annihilates each \(u_i\), so \(\xi|_L\) equals the restriction of the limiting powered coordinates. It is a character of the finite group \(L/\mathbb ZJ\), constant on connected \(S\). Write \(\kappa_J(m)\) for the number of its \(m\)-th roots as a character of this finite group. These integers are periodic with period dividing its exponent. The count requiring \(J\) is
\[
                       m^{n-\operatorname{rank}L}\kappa_J(m).
\]
Indeed the saturated lattice splits off in \(M\). Inclusion-exclusion on \(R_S\setminus A\) gives (3). If the \(u_i\)'s span dimension \(l\), each polynomial for \(C_A\) on a residue class is divisible by \(m^l\) in \(\mathbb Z[m]\).

## 4. The formula

For each \(S,A\) write \(C=C_A(m)\) and
\[
                      D=(-1)^{n-1}\chi_c(S).
\]
Omit \(C=0\). If \(f\) vanishes on \(Z\) or \(B\not\subset A\), then (2) vanishes identically on the selected lifts over \(Z\). In this case add
\[
                         D\,\frac{C}{m}(u_1,0)
                  \quad\text{for }s=1,                             \tag{4}
\]
with no term for \(s=2\).

In the remaining case \(f\ne0,\ B\subseteq A\), put
\[
\begin{aligned}
 h_\rho(u)&=\frac12\sum_{\alpha>0}|\langle\alpha,u\rangle|,\\
 b_i&=\langle \eta,u_i\rangle+f_i
         -\sum_{\alpha>0}\max(0,\langle\alpha,u_i\rangle)
         +\sum_{\alpha\in R_S\setminus A}r_{i\alpha},\\
 k_i&=m b_i+h_\rho(u_i).
\end{aligned}                                                       \tag{5}
\]
For all sufficiently large \(m\), add the following terms.

* If \(s=1\), add
  \[
                       D\,\frac{C}{m}(u_1,\min(0,k_1)).
                       \tag{6}
  \]
* If \(s=2\) and, after possibly interchanging the indices, \(k_1<0<k_2\), add
  \[
                  -D\,\frac{C}{m^2}
                            (k_2 u_1-k_1 u_2,\,0).
                       \tag{7}
  \]
* There are no other terms.

In these expressions use the oriented ray **before** multiplying by \(D\) or \(-D\). Omit rays with zero first projection, including the ordinary upward ray. The only exceptional integers requiring an extra horizontal calculation can occur when \(k_i=0\) at \(u_i\ne0\). Formula (5) excludes all but finitely many such integers because \(h_\rho(u_i)>0\). Crucially this intercept is fixed and strictly positive, even if the coefficient of \(m\) vanishes. When \(u_i=0\) the potential has no pole since it is Laurent in the torus letters. In all cases the **pole terms** in (6) hold at every \(m\). Thus the exact degree on \(T\) at every allowed integer is
\[
         \boxed{\displaystyle
             d_{M,m}=\sum_{\substack{s=1,\ f\ne0,\ B\subseteq A\\
                                     k_1<0}}
                         (-1)^{n-1}\chi_c(S)\,
                               \frac{C_A(m)}m(-k_1).
              }                                                     \tag{8}
\]

### Deriving the rules, including the mixed correction

The inverse image of \(Z\) by \(x\mapsto X\) is a finite étale cover. On it the subset of roots in \(B\) with \(x^\alpha=1\) defines open and closed pieces, since these root values belong to \(\mu_m\). Thus either \(\Phi\) vanishes identically on such a piece or it is nowhere zero. For the graph \(U\) we will remove the general level \(\Phi=c\) as well.

Normalize the compactification of \(Z\) in these covers. Here and in the proof allow \(S\) of arbitrary positive codimension \(s\) to see why deeper strata drop out. At each geometric point of \(S\) use an étale or analytic neighborhood and extract \(m\)-th roots of the units in \(X\). The remaining local cover is the monomial cover of the punctured coordinate orthant, with order lattice
\[
   \Lambda=\{e\in\mathbb Z^s:\sum_i e_i u_i\in mN\},
        \qquad d=[\mathbb Z^s:\Lambda].
\]
One sees this directly by looping around each coordinate \(y_i=0\). The loop translates the \(m\)-th roots by \(u_i\bmod mN\), so each orbit has \(d\) choices, and it preserves the label \(A\). Hence the normalized local model has \(C/d\) copies with that label. In each copy the cone is the positive orthant in the lattice \(\Lambda\), since normalization of the monomial cover saturates its monoids. The torus orders on an integral ray \(e\) are
\[
                         U(e)=\sum_i e_i u_i/m .
\]

In the nonzero case the scalar itself is a local monomial times a unit, of order
\[
                         K(e)=\sum_i e_i k_i/m .
\]
To check (5), the highest monomial contributes \(\langle\lambda_m,u_i\rangle/m\) per unit \(y_i\)-order. A root tending to infinity in \(x^{-\alpha}\) contributes \(-(m-1)\max(0,\langle\alpha,u_i\rangle)/m\) from \(H_m\). A root with limiting \(X^\alpha=1\) contributes zero when the lift tends to one, and otherwise contributes the order of \(1-X^{-\alpha}\). The identically equal roots in \(B\) contribute constants \(m\). All remaining factors are units. Substituting \(\lambda_m=m\eta-\rho\) gives precisely \(k_i/m\). In particular \(K\) is integral on \(\Lambda\).

Refine the local cones by \(K=0\) in the nonzero case, and take smooth compatible subdivisions. Then the scalar maps to the projective line. The toroidal facts used here are the ordinary subdivision and desingularization theorems of [Kempf, Knudsen, Mumford and Saint-Donat, *Toroidal Embeddings I*](https://doi.org/10.1007/BFb0070318). To clarify their application, local unit roots only change translates of the monomial coordinates. The incident axes are labeled by the distinct SNC divisors on the base. On overlaps any permutation of local sheets preserves the order lattices and scalar order maps with their labels transported. The subdivisions by the scalar sign agree on faces, equivalently one can normalize the graph of the scalar projective map, locally the graph of a monomial ratio up to a unit. Regular subdivisions of the resulting toroidal complex, separating strata if needed, retain all existing rays. Everything takes place outside the smooth open cover. The same argument applies to the graph character subdivisions used for (1). The only fiber geometry needed below is the ordinary toric orbit over a point of an open base stratum. Its unit translations and monodromy do not change the Euler pushforward.

Take \(c\ne0\) general, so its level is smooth transverse to the boundary strata wherever present. Remove that level. A divisor of the level itself has zero first projection in (1). For each earlier boundary component the Euler calculation now uses its open part with this level deleted.

Over a point of \(S\), open parts of boundary divisors are indexed locally by rays in the relative interior of the base orthant. Each has a torus fiber of dimension \(s-1\). This is because we have included **every missing divisor of \(Z\)** in the boundary, even those having zero original torus order.

* If the scalar vanishes identically, the level is absent. Only \(s=1\) contributes. Its primitive ray in \(\Lambda\) is \(d\) times the base ray. Multiplying by \(C/d\) gives (4).
* Otherwise on a ray \(e\) with \(K(e)\ne0\) the scalar goes to zero or infinity. Its shifted order is \(\min(0,K(e))\), and there is no level cut. Again the torus fiber has nonzero Euler characteristic only for \(s=1\), giving (6). This proves the all-\(m\) assertion about poles.
* On a ray \(e\) with \(K(e)=0\), the scalar on that fiber is a nonzero constant times the character induced by \(K\) on \(\Lambda/\mathbb Ze\). If this character is trivial, either the whole fiber or none of it is deleted. This contributes nothing unless \(s=1\). For \(s=1\) there is no horizontal contribution at \(U(e)=0\). The remaining possibility requires one of the exceptional integers with \(u_1\ne0,\ k_1=0\). At such an integer one may apply (1) with the actual Euler characteristic of the lifted open divisor minus the general scalar level. The [all-level refinement](STRETCH_ALL_LEVELS.md) gives a simpler alternative handling these exceptional equalities by the adjacent-corner rule.
* If the character is nontrivial, removing the level still gives zero Euler characteristic for \(s>2\), since each nonempty level then consists of positive-dimensional torus cosets. For \(s=2\), a ray in the interior with this property exists precisely for strictly opposite signs. It is the unique primitive ray \(e\) on the cut. Complete \(e\) to a basis \(e,e'\) of \(\Lambda\). Deleting the level subtracts \(|K(e')|\) points. Since \(|\det(e,e')|=d\) and \(e\) points along \((k_2,-k_1)\) under the indicated ordering, one has
  \[
                   |K(e')|e=(d/m)(k_2,-k_1).
  \]
  Multiplying \(U(e)\) by \(-|K(e')| C/d\) gives the vector in (7) before \(D\).

Euler integration over \(S\) now proves the formulas. In particular merely counting sign changes without their lattice determinant would give a different answer.


## 5. Polynomiality and the leading degree

The coefficients of \(C_A\) are integers on each residue class for a fixed period dividing the least common multiple of the torsion exponents from (3). The eventual sign of every \(k_i\) follows from (5). Formula (8) is then polynomial of degree at most \(n\) on each residue class. Indeed a nonzero term requires \(u_1\ne0\), hence the factor \(m\) in \(C_A\). The formula works before the last sign change by keeping the inequalities as given.

Use \(M=P\) to identify the top coefficient. Only terms of degree \(n\) in \(C_A\) can contribute to it. These occur just for \(A=\varnothing\), with coefficient one, from the empty set of imposed root equations. Since poles require \(B\subseteq A\) and \(f\ne0\), only the single main open stratum contributes. That stratum is
\[
      \{A_\eta\ne0\},\qquad
        A_\eta(X)=X^\eta f(X)\prod_{\alpha>0}(1-X^{-\alpha}).
\]
Here \(b_1=\operatorname{ord}_{E_1}A_\eta\) exactly. This follows by summing the orders in that factorization. Therefore the leading coefficient is
\[
        (-1)^{n-1}\sum_{\operatorname{ord}_{E} A_\eta<0}
                \chi_c(E^\circ)\,(-\operatorname{ord}_{E}A_\eta)
\]
on the compactified main stratum.

This number is the actual degree of \(D A_\eta\). For the graph of \(A_\eta-c\), the piece over the zeros of \(A_\eta\) has constant scalar coordinate and contributes no poles. On the main stratum the scalar extends to the projective line by construction, so each pole divisor contributes its full open Euler characteristic with the indicated order. Apply (1) and sum pole orders. The gradient is dominant. Indeed the Weyl orbit spans, and the log Hessian determinant of a Laurent polynomial with spanning support is nonzero by Cauchy–Binet. A generic real linear order on the exponents gives a unique maximum-weight basis by the greedy algorithm. Its exponent sum cannot occur from a different basis, hence its nonzero coefficient survives. Thus the leading coefficient is positive. This proves the claimed asymptotic with no dependence of the leading term on the congruence class.

### An independent size check

The lower bound of order \(m^n\) can alternatively be seen analytically. Choose a unit torus point \(t_0\) with \(A_\rho(t_0)\ne0\), and \(z_0\) with invertible derivative of \(D A_\eta\). The Weyl formula gives
\[
 \frac1m D\Phi(x)=
       \frac{D A_\eta(x^m)}{A_\rho(x)}
        -\frac{A_\eta(x^m)}{m}
                   \frac{D A_\rho(x)}{A_\rho(x)^2}.
\]
For each \(m\)-th root \(t\) of \(z_0\) near \(t_0\), put \(x=t\exp(v/m)\). The equation with right target \(D A_\eta(z_0)/A_\rho(t_0)\) has a simple solution near \(v=0\) by the implicit function theorem with independent local parameters \(t,1/m\), replacing \(x^m\) by \(z_0\exp v\). Shrink the fixed neighborhood so \(|\operatorname{Im}v_j|<\pi\) in lattice coordinates. The solutions for the different roots are then distinct. A positive fraction of the \(m^n\) roots lies in that neighborhood for all sufficiently large \(m\), by their grid of arguments and absolute values tending to one. These simple inverses persist under target perturbation. This check gives the growth rate independently of the Euler calculation. It does not identify the leading coefficient by itself.

## 6. Entire vectors, directions and eventual rotation totals

Consider the first projections of (4), (6), (7). In the first two formulas nonzero terms use \(C/m\). In (7), if \(u_1,u_2\) are independent, \(C\) is divisible by \(m^2\) on each residue class. Otherwise
\[
 h_\rho(u_2)u_1-h_\rho(u_1)u_2=0
\]
because the vectors lie in a common pointed chamber, including the possibility of a zero vector. This cancels one factor in the denominator and \(C\) supplies the other when needed. Hence **all** these first projections are polynomial vectors of degree at most \(n-1\) eventually on residue classes. They vanish if both orders vanish.

There are finitely many candidate rays before merging. Use their displayed affine directions to compare by minors and signs. Coincidences and oriented equality stabilize outside finitely many integers. The resulting total vectors, including the last coordinates on poles, are polynomial on the residue classes. If desired, the integral ray **weights** also have eventual quasi-polynomial formulas. For an integral affine direction with two independent vector coefficients, the gcd of its coordinates divides a fixed nonzero two-row minor and thus depends periodically on \(m\). A rational polynomial vector always parallel to that direction is a polynomial scalar times it, since the direction's coordinates have gcd one over \(\mathbb Q[m]\). Clear common scalar denominators first. A fixed direction has a fixed primitive generator. These observations convert whole vectors to weights without any hypothesis of primitivity in the mixed correction.

On the effective lattice reduce the first projections modulo \(N_P\). Rational polynomials with bounded denominators, integral on the specified progressions, give periodic residues in this finite quotient. For example one can shift the variable by a common multiple of the coefficient denominators times the quotient exponent while keeping the same progression. Thus the subgroup generated by the columns is eventually periodic.

This reasoning applies jointly to any fixed finite list. One must check coincidence in the target after trace normalization. In a fixed invariant metric that scalar is a constant multiple of
\[
          \dim V_{\lambda_m}\,
                    (\lambda_m,\lambda_m+2\rho),
\]
by taking the trace of the quadratic Casimir. It is polynomial in \(m\) by Weyl dimension. Therefore the affine hyperplane comparison, too, stabilizes by polynomial identities. Extra common hyperplanes for isolated integers are possible.

### Period six for E6 and E7

In both types take \(Q\) whenever there is a nontrivial central kernel. In the other cases there is no entry to compute. Whether the kernel is nontrivial depends only on \(m\) modulo the prime center order \(p\). The following argument gives an eventual period dividing six for the total tests in **both** types.

First consider the torsion periods in (3) that can affect a first projection. At least one nonzero \(u_i\) annihilates every imposed root. Move this \(u_i\) to a closed chamber. The roots perpendicular to it belong to a proper parabolic root system, whose root lattice is saturated in \(Q\). For E6 those systems have only A or D components. For A, difference roots span saturated lattices on the connected index blocks. For D, join indices for roots \(e_i\pm e_j\). Change signs along spanning trees to get ordinary differences. On each connected block these generate the zero-sum lattice. Any additional sum enlarges it to the even-sum lattice. Thus twice each vector in the saturation belongs to the generated lattice. This works also inside the D root lattice.

For E7 there can additionally be an E6 component. A subset of E6 roots of deficient rank lies in a proper parabolic after conjugacy by the same perpendicular-vector argument. For full rank it generates a simply laced root subsystem (close under its reflections, leaving the lattice unchanged). If its index is \(k\), then \(3k^2\le2^6\) by the Cartan determinant and Hadamard. The only rank-six simply laced diagram of determinant \(48\) is \(A_2+4A_1\), by the ADE determinants. It cannot occur, since E6 contains no five mutually orthogonal roots. Indeed all roots are conjugate and those perpendicular to its highest root form \(A_5\), with at most three mutually orthogonal roots. Hence \(k\le3\). This proves that the torsion periods divide two in E6 and six in E7.

On each class modulo six, \(C/m\) or \(C/m^2\) in the indicated cases is an integer-coefficient polynomial. For dependent \(u_i\)'s in (7) the extra factor after cancellation is integral, since
\[
            \langle\eta,u_2\rangle u_1-
                           \langle\eta,u_1\rangle u_2=0 .
\]
For independent orders, changing \(m\) to \(m+6\) changes \(k_2 u_1-k_1 u_2\), modulo \(N_P\), by the class of
\[
               6(\langle\eta,u_2\rangle u_1-
                              \langle\eta,u_1\rangle u_2).
\]
This class is zero. Indeed \(u\mapsto p\langle\eta,u\rangle\bmod p\) is a linear functional on the **one-dimensional** space \(N_Q/N_P\) over \(\mathbb F_p\), where here \(N_Q=\operatorname{Hom}(Q,\mathbb Z)\) denotes the coweight lattice and \(N_P=\operatorname{Hom}(P,\mathbb Z)\) the coroot lattice. The alternating expression made with this functional and the two classes vanishes, and \(p\mid6\). This step is needed since \(\eta\) itself need not belong to \(Q\). Thus every grouped column in both types is unchanged modulo the central kernel.

Finally the [shifted](SHIFTED_TRACE_MONODROMY.md) and [strict exceptional](STRICT_EXCEPTIONAL_MONODROMY.md) comparisons add no extra total on the Weyl quotient or Lie base in these types. For the original E7 problem the ordinary central total is already zero by self-duality when there is a kernel. The faithful twisted-inversion case has its separate flip rule in the strict theorem. In particular the assertion about E6 is unaffected by those conventions.


## 7. Checks with different mechanisms

### A2 and the importance of keeping smaller strata

Take \(\nu=0,\ M=Q,\ m>1\) in A2. There are six Weyl chamber rays. At each, the main powered stratum has open boundary a one-torus minus the identity, of Euler characteristic \(-1\). Indeed the retained simple root is a primitive angular character, and only its equality is removed there. Take the smooth chamber fan, resolving the interior arrangement at the triple point if needed. There is no change near the boundary. The pole has \(k_1=1-m\) and \(C=m^2\). Formula (8) first gives \(m(m-1)\) per ray.

The stratum on which the retained powered root equals one has a boundary point at that ray. Its \(m\) lifts with the unpowered root equal to one give \(C=m\) and the same scalar order parameter \(1-m\). The Euler sign in (8) subtracts \(m-1\) per ray. All other strata give no pole there. The answer \(6(m-1)^2\) agrees with normalized hexagon volume since all edges have simple zeros. Simply using the top-dimensional open stratum throughout would overcount.

### A3 with a singular residual and a genuine lower pole

Take \(\nu=a\omega_1+b\omega_3\), \(a,b>0\), and \(m\ge2\). Put
\[
 \begin{aligned}
 H_1&=m(3a+b+6)/4-3/2,&
 H_3&=m(a+3b+6)/4-3/2,\\
 H_2&=m(a+b+4)/2-2,\\
 G(x)&=m^2x^2+3m(m-1)x+2m^2-3m+1,\\
 G_2&=(m(a+1)-1)(m(b+1)-1).
 \end{aligned}
\]
The actual degree is
\[
     4\big[4H_1 G(b)+4H_3G(a)+6H_2G_2+
                                6(H_2-m)m^2ab\big].                 \tag{9}
\]
The last term inside the brackets is from lower poles. It would be lost by using only the top pole of each ray.

Here is a local derivation. Use the root-angular torus for each facet and measure heights on the fundamental coweights. Its angular count times height gives the contribution in root units. Converting to the actual lattice multiplies by four. Indeed if the actual primitive normal is \(s\) times the coweight, the actual angular degree gains the other factor \(4/s\), also for tangentially varying lifts of a radial local parameter.

* The two end types have four facets each. The retained input has an A2 endpoint label \(x=b\) or \(a\). Its complete symmetric polynomial is smooth on its zeros and on faces. Thus only top poles contribute there by the [smooth-residual argument](POLAR_ROTATION_TEST.md). Applying its inclusion-exclusion formula gives \(G(x)\). Before removing root equalities the powered endpoint simplex volume is \(m^2 x^2\). Each of the three single-root exclusions adds \(m(m-1)x\), by identifying two powered letters. The rank-two remainder is the arrangement-complement contribution \(2m^2-3m+1\), by expanding the three indicators as in that proof. This also applies on all lower-dimensional faces of those facets.
* The middle type has six facets. Its angular polynomial is a product of two root strings, giving top count \(G_2\) by the signed Euler rule. Its proper subfaces are smooth on zeros. At a crossing involving one of the permanent \(m\)-string walls the two vanishing factors are smooth and transverse. That permanent factor is independent of the radial variable, and the other one either is permanent too or comes from a smooth moving residual there. A bounded angular log derivative is impossible in those coordinates.
* At a crossing of the other kind both powered letters are nonidentity, respectively of orders dividing \(a+1,b+1\). There are \(m^2 ab\) such crossings. The leading Weyl numerator in the root letters \(x,z\) is
  \((1-x^{m(a+1)})(1-z^{m(b+1)})\).
  The next term, in the inward radial letter \(t\), comes from reflection at the omitted node and its angular Weyl coset. It is
  \(-t^m(1-x^{m(a+2)})(1-z^{m(b+2)})\),
  with nonzero coefficient at these crossings. Thus after removing the pole monomial the moving function has an invertible nodal Hessian and stationary value of exact order \(m\). To see the lower pole directly, prescribe the two general angular entries of \(D\Phi/\Phi\). Writing the normalized moving function as \(S\), one solves the angular equations \(D_{\rm ang} S=\beta S\), absorbing the fixed monomial shift into \(\beta\). The implicit function theorem gives a single solution near the crossing. The displacement is \(O(t^m)\), preserving the leading value order. The radial log derivative then limits to the signed slope of magnitude \(H_2-m>0\). Thus there is one unit of oriented order in root units at this lower pole per crossing. These equations count primes over the generic projective direction at infinity, equivalently one may fix tangential entries of the shifted output and solve \(D_{\rm ang}\Phi=\beta(\Phi-c)\). The extra term after pole removal has order \(H_2>m\) and preserves the implicit test. Fractional heights are handled on a local radial cover before converting lattices.

For the fixed alternant \(A_{\nu+\rho}\) the same analysis gives the leading coefficient of (9). At the middle type retain \(a+1,b+1\) roots in each respective string, including the root one, and \(ab\) transient crossings. Root one now gives a permanent denominator wall of the alternant. For clarity at crossings with that wall, factor the ordinary Weyl denominator out of the alternant. The remaining endpoint strings on the face have nonzero value at one and simple zeros elsewhere, giving the same transverse test. At the two end types the retained angular counts become \(x^2+3x+2\) by removing the ordinary three root equalities from the endpoint complement. All heights use \(m=1\) without the subtraction by \(\rho\), and the transient depth is one. These are precisely the leading terms in (9).

### Replay

The [checker](tools/check_stretch_quasipolynomial.py) compares (9) with the separate [A3 isolated-singularity formula](A3_REGULAR_DEGREES.md), checks its leading coefficient against the alternant calculation, and compares the two-dimensional Kummer determinant calculation with direct lattice enumeration, including nonprimitive and collinear cases. In the last check it also includes the equality case of the [all-level refinement](STRETCH_ALL_LEVELS.md).

~~~sh
python tools/check_stretch_quasipolynomial.py
~~~

The all-rank argument uses the fixed strata and Euler formulas. It gives no practical bound on the size of their resolutions. Even a complete count of the order vectors does not by itself recover the separate cycle lengths at each boundary prime.
