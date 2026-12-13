# An odd packet meridian on every E7 weight and every self-dual E6 weight

## The result

Take any nonzero dominant integral highest weight in type E7, or any nonzero self-dual one in E6. On the ordered Cartan the geometric inverse group of the [Kostant–Michor map](https://arxiv.org/abs/math/0109066) contains an **odd permutation of packets** around a nonconical irreducible branch divisor. There is no strictly dominant or large-label hypothesis. The permutation persists on the simultaneous quotient and Lie algebra bases by restriction to the ordered Cartan as in [the E8 extension](WALL_FOLD_E8_PARITY.md).

Packets have the following meaning here.

* In E7, a root-lattice weight gives central pairs. Work on the effective torus obtained by quotienting by the kernel. For a weight outside the root lattice the representation is faithful and each packet consists of \(t\) and \(j(t)=z/t\), where \(z\) is the nontrivial central element.
* In self-dual E6 the central character is trivial, since it is its own inverse and the center has order three. Packets consist of the three central translates. Work on the effective torus.

Consequently in these ranges **alternating containment on packets suffices** for the full symmetric action on packets. In particular this supplies the sign in the [end-ray argument](WALL_DET_END_ALTERNATING.md). The theorem by itself does not count the number of transpositions in its meridian, prove primitivity, or decide the full group of translations over the packets. The non-self-dual E6 end rays use a separate [fixed-plane proof](WALL_DET_E6_RAY_PARITY.md).

This is a project deduction, extending [the E7 compact proof](E7_REGULAR_SYMMETRIC.md) and [the self-dual E6 folding proof](E6_SELF_DUAL_SYMMETRIC.md). We use the Weyl formula and basic invariant theory, including the degrees in [Talamini](https://doi.org/10.1016/j.jalgebra.2018.01.017), and [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) for reduction to the torus log gradient \(F=D\chi\). Fixed invertible trace normalization has no effect on the permutations. The proof has two independent ingredients. First we certify the unique compact maximum and its derivatives in every representation. Then we analyze the possible limits of symmetry-fixed packets, including limits at infinity and extra compact circles for faithful E7.

## 1. Scalar theorem and normalizations

Use the highest root \(a=\omega_1\) of E7, or \(a=\omega_1+\omega_6\) in E6, with squared root length two and Bourbaki labels. In E7 the perpendicular system is D6. In E6 fold by the diagram automorphism and use three commuting sign changes in the folded F4, lifted to E6. The [folding calculation](E6_SELF_DUAL_SYMMETRIC.md) shows that together with the diagram automorphism they have fixed line \(a\) and fixed effective subgroup the single torus with that axis. This calculation of symmetries needs only self-duality. The E7 fixed subgroups are discussed below. The gradient on the circle \(\exp(i\theta a)\) lies along that axis by invariance, and the mixed Hessian entries between the axis and its perpendicular vanish.

Choose a weight \(\mu\) with probability its multiplicity divided by the dimension. Put
\[
 X=(\mu,a),\quad \sigma^2=E X^2,\quad U=X/\sigma,\quad
 M_{2j}=E U^{2j},\qquad t=\sigma\theta,\quad f(t)=E[U\sin(tU)].
\]
The spectrum is symmetric. In each case \(f\) is a positive multiple of the axial gradient divided by \(i\). The axis is primitive, so \(0\le\theta<2\pi\) gives the compact circle once.

**Scalar assertion.** The positive maximum of \(f\) on the full circle is attained at a unique point \(0<t_*<1.35\), with \(f''(t_*)<0\). The full transverse log Hessian there is positive definite. In the ranges \(\sigma^2\ge4\) for E7 and \(\sigma^2\ge7\) for E6 the maximum is greater than \(0.605\) and \(t_*<1.07\). The claim of uniqueness concerns the positive maximum. Oddness gives the corresponding negative minimum.

The transverse check uses the full Weyl group. The invariant quartic is a multiple of the squared norm in either type. For a transverse weight coordinate \(V\) scaled to variance one this gives \(E[V^2 U^2]=M_4/3\). Thus
\[
 E[V^2\cos(t_*U)]\ge1-t_*^2 M_4/6.
\]
We certify positivity below. In particular the scalar critical point is an ordinary fold of the **ambient** map, by eliminating the transverse coordinates. The axial normal pairs nontrivially with the image, so the branch is nonconical.

## 2. Uniform polynomial inequalities

Write \(x=\lambda+\rho,\ Q=(x,x)\). The [E7](E7_AXIS_MOMENTS.md) and [self-dual E6](E6_AXIS_MOMENTS.md) alternant calculations give
\[
 \sigma^2=(2Q-399)/133\quad(E_7),\qquad
 \sigma^2=2Q/39-4\quad(E_6)
\]
and raw even moments polynomial in the labels through degree ten. The polynomial formulae hold at zero labels by their derivation from the shifted regular \(x\). We use fresh coefficient comparisons that permit all such labels. In E7 the verifier reconstructs the moment input both from axis alternants and independently from the radial Laplacian method in the moment note. In E6 it uses the exact invariant-dimension check in that note, and reconstructs the interpolation inputs both by alternants and by weight multiplicities.

Set \(h=1.07,\ c=0.605,\ T=2.22\), all exact. For \(j=3,4\) put
\[
 p_j(t)=\sum_{k=0}^{j}
           \frac{(-1)^k M_{2k+2}t^{2k+1}}{(2k+1)!}.
\]
Let \(p_+\) be \(p_4\) with its degree-seven coefficient multiplied by \(0.87\) and its degree-nine coefficient halved. The sine majorant used in the E7 compact proof is valid for all \(y\ge0\),
\[
 \sin y\le y-y^3/6+y^5/120-0.87y^7/5040+y^9/725760.
\]
Indeed on \([0,7]\) subtract the global Taylor upper polynomial of degree 25 and divide by \(y^7\). The resulting polynomial has strictly positive Bernstein coefficients on each of sixteen equal subintervals. Beyond seven subtract one from the proposed bound and expand in \(y-7\) with positive coefficients. The [original verifier](tools/audit_e7_peak.py) checks this again during both runs.

The following comparisons hold on **all** the nonzero label tuples in the two respective ranges of representations, before imposing any variance cutoff.
\[
 \begin{gathered}
 p_3(1)>c,\qquad M_4-h^2M_6/6>0,\qquad 1-h^2M_4/6>0,\\
 -p_4'(t)>0\quad(h\le t\le1.5),\qquad
 c-p_+(t)>0\quad(1.5\le t\le T).
 \end{gathered}
\]
Here is the exact finite verification. Multiply by \((\sigma^2)^5\). For each possible positive independent label, write that label as one plus a nonnegative variable and every other independent label as a nonnegative variable. There are seven choices in E7 and four in self-dual E6. For the last two tests convert to Bernstein coefficients on their respective intervals, using \(t^2\) as the variable for the even derivative. For \(0\le b\le1\) the coefficients of \(b^i\) at degree \(n\) are \(\binom{k}{i}/\binom n i\), after the usual affine interval substitution. Each resulting polynomial in the label variables has nonnegative coefficients and a strictly positive constant. The [common inequalities](tools/check_wall_fold_compact.py) and the two type scripts below verify every one over \(\mathbb Q\).

Taylor inequalities on \(t|U|\) now give \(f(1)>c\), \(f'(0)=1\) and
\[
 \begin{aligned}
 f''(t)&\le-t(M_4-t^2M_6/6)<0 &&(0<t\le h),\\
 f'(t)&\le p_4'(t)<0 &&(h\le t\le1.5),\\
 f(t)&\le p_+(t)<c &&(1.5\le t\le T).
 \end{aligned}
\]
On the same initial range \(f(t)\ge-t/4>-c\) by \(\sin y\ge-y/4\) on the positive half-line. The scalar and transverse tests are therefore proved in this range of circle parameters.

## 3. The remainder of the circle at large variance

Assume \(\sigma^2\ge4\) in E7 or \(\sigma^2\ge7\) in E6. For \(T/\sigma\le\theta\le\pi/2\) use the root \(SU_2\) in E7 or the diagonal of the two commuting root groups in E6 from the folding proof. In each case the restricted normalized character is a convex combination of normalized \(SU_2\) characters \(p_d(\theta)=\sin(d\theta)/(d\sin\theta)\). By the [sine kernel estimate](WALL_FOLD_E8_PARITY.md),
\[
 |f(t)|\le\frac{1.08}{\sigma\sin\theta}<c .
\]
Indeed \(\sigma\sin(T/\sigma)\ge2\sin(T/2)>1.08/c\) by monotonicity of sinc and the degree-seven Taylor lower bound.

For \(\pi/2\le\theta\le\pi\) in E6 use the [eight projected half roots](E6_SELF_DUAL_SYMMETRIC.md). The argument there bounds the axial derivative of the normalized character by \(1.60\), without dividing by \(\sigma\), using two commuting lifts for each half root. Hence \(|f|\le1.60/\sqrt7<c\).

For the corresponding range in E7 use four orthogonal half roots summing to \(2a\). More generally at any compact point \(s\) with \(|1-s^\beta|\ge\sqrt2\) for such a frame, the derivative along \(a\) of the normalized character divided by \(\sigma\) has modulus at most
\[
 \max_{1\le k\le4}
      \frac{1.08\,k}{\sigma\,2^{k/2}} < c.
\]
Restrict to their commuting root groups and a complementary compact torus. The complementary phase stays constant and each normalized root character moves at speed \(1/2\). A nontrivial factor is bounded by \(1/\sqrt2\) and its first derivative by \(1.08\sqrt2\). The displayed estimate follows for a product with \(k\) nontrivial factors. On the stated circle range every root in the frame evaluates to \(e^{i\theta}\). The same bound will exclude extra fixed limits. Oddness handles the other half circle.

## 4. Exact comparison at smaller variance

Strict positivity of the inverse Cartan entries permits exhaustive recursion adding independent labels in nondecreasing index order and stopping at the variance cutoff. In E6 a single increment includes the matching opposite increment. The resulting lists contain 243 E7 weights (\(\sigma^2\ge3/7\)), 116 of them faithful, and 21 self-dual E6 weights (\(\sigma^2\ge16/13\)).

Compute the circle character by transverse alternant cancellation as in the moment proofs. If \(m_j\) is its multiplicity at frequency \(j\), set
\[
 P(x)=\sum_{j>0}j m_j U^{\rm Ch}_{j-1}(x),\quad
 H(x)=xP(x)-(1-x^2)P'(x),\quad G(x)=(1-x^2)P(x)^2,
\]
with \(U^{\rm Ch}\) the second-kind Chebyshev polynomials. Then half the axial component of the unnormalized gradient divided by \(i\) is \(\sin\theta\,P(\cos\theta)\). Its derivative is \(H(\cos\theta)\). Among roots of \(H\) in \([-1,1]\), exact comparison gives a unique maximizer \(x_*\) of \(G\) with strictly positive value, \(P(x_*)>0,\ H'(x_*)>0,\ |x_*|<1\). This gives a unique positive maximum over the whole circle and negative second derivative. The scripts also check \(M_4<3\) and
\[
 x_*>1-w/2+w^2/24,\qquad w=1.35^2/\sigma^2<\pi^2.
\]
Thus \(t_*<1.35\) by the cosine upper bound, enough for the transverse test. The E7 comparison isolates roots by rational intervals and evaluates by interval Horner bounds, while E6 uses real algebraic arithmetic.

### A second character calculation for the faithful E7 case

Take any root \(b\) perpendicular to \(a\), and insert the factor \(\exp(i\pi b)\) on the compact circle. These roots are conjugate in \(D_6\). If \(m_j'\) are the signed frequencies of the twisted character, all 116 faithful small weights satisfy the strict inequality
\[
                 \left(\sum_j|j m_j'|\right)^2<4G(x_*).
\]
It bounds the entire twisted axial derivative by something strictly below the untwisted peak.

Here is a reproducible derivation without expanding the full weights. In the simple-root lattice enumerate the orbit of \((a,b\bmod 2Q_{\rm root})\). For each pair \((u,v)\) let
\[
 L(u,v)=\{\gamma>0:(u,\gamma)=0,\ (v,\gamma)\ \text{even}\}.
\]
There are 3780 pairs, each with 14 positive roots in \(L\). Starting with sign \(+1\), keep the sign under a simple reflection at a root in \(L\), and reverse it otherwise, with the membership test at the current pair. For shifted weight \(\xi\) form
\[
 N_\xi(Y)=\sum_{(u,v)}
   \operatorname{sign}(u,v)(-1)^{(v,\xi)}Y^{(u,\xi)}
                   \prod_{\gamma\in L(u,v)}(\gamma,\xi).
\]
Then \(\sum m_j'Y^j=N_{\lambda+\rho}/N_\rho\). Indeed the reflections of \(L\) fix the pair. The subsystem is \(D_4+A_1+A_1\) by the perpendicular root model. Its Weyl order equals the full stabilizer order \(2903040/3780=768\), so alternating in the stabilizer and taking the leading transverse coefficient gives precisely this root product times a common factor. More explicitly perturb by a general transverse exponential and take the first alternating term of degree 14. As in the Weyl denominator formula it is divisible by the product of the positive linear roots in each argument, hence proportional to their product. The proportionality is nonzero by the denominator identity on that subsystem. A simple reflection reverses only its own positive root, giving the sign update above. The proof for the untwisted frequency calculation is identical with \(b=0\), 126 pairs and 30 perpendicular positive roots. The verifier independently checks both denominator polynomials against the Weyl product, and the signed multiplicities against ordinary bounds and congruences modulo two.

## 5. From the maximum to oddness, including paired limits

For self-dual E6 use the fixed circle of Section 1. For E7 in the root lattice use even changes of sign in the six perpendicular coordinates of \(D_6\). On the effective torus their difference lattice equals the perpendicular \(D_6\) lattice, as seen by changing pairs of signs on half roots. The quotient of the E7 root lattice by it is infinite cyclic. Thus the entire fixed subgroup is again the one circle complexified. In both cases apply the [weighted compact parity argument](WEYL_PARITY_AUDIT.md), as recalled in the [E8 extension](WALL_FOLD_E8_PARITY.md). The prescribed fold is unique among compact fixed points above its value. The normal pairs nontrivially with the target, and nonconicality excludes divisorial escape over a general point. Specializing over the specified smooth germ, nonfixed field factors come in orbits of even size, with constant ramification weight \(e-1\). A fixed factor cannot escape, since the first nonzero order would be invariant on the axis and would annihilate the final target by the residue of \(d\chi=F\cdot d\log t\). Its compact fixed limit must be the chosen fold, contributing exactly one by simple lifting. This proves oddness without any assumption on other branch multiplicities.

### Faithful E7

Use the [paired specialization proof](E7_REGULAR_SYMMETRIC.md), attaching weight \(e-1\) to each generic ramified **pair**. Since \(j\) has only finitely many fixed points in the torus, the ramification index on the packet cover at a general branch point is the same as upstairs. Nonconicality excludes escape over that general point. Here are the specialization checks, including the extra small-variance argument.

In the Euclidean model \(a=e_7-e_8\), write a weight as \((v,r)=v+(r/2)a\) with \(v\) in the first six coordinates. The weights \(\eta=((1/2)^6,0)\) and \((e_i,1)\) are odd on the center. Split the six coordinates into blocks of sizes four and two. Take the commuting group of block sign reversals, the regular Klein four permutations of the first block and the interchange on the second. Write \(s_0\) for reversal of all six signs. Include compact conjugation separately.

Take simultaneous sign parameters on the branch germ and use the iterated Laurent valuation in the paired proof. Each invariant factor of the generic pair algebra gives a lift whose order tuple is preserved or negated by every symmetry, since the only ambiguity is \(j\). This follows from uniqueness of each successive valuation extension, transporting embeddings of the same factor back to one another. Thus all rows of a nonzero order tuple lie in one simultaneous sign eigenspace. The eigenspaces are the axis or lines supported on a single block with equal absolute entries on that block. The residue argument excludes the axis. On a block line \(s_0\) negates orders, so its comparison must use \(j\). Take \(\eta\) with an even number of signs reversed so it pairs to zero on the block line, balancing signs on the supporting block and correcting parity on the other. Its character has a nonzero final residue. The comparison equates the inverse of that residue with its negative, impossible.

Hence an invariant pair has a torus limit with lift \(s\). The same test at \(\eta\) forces \(s_0s=s\) and \(s^\eta=\pm1\), which also excludes compact conjugation exchanging its pair. Thus \(s\) is compact. In a finite over-lattice write \(y_i=s^{e_i}\). Evaluation on \((e_i,1)\) shows \(y_i^2=1\), and \(\prod y_i=(s^\eta)^2=1\).

* If all six signs agree, \(s\) kills \(D_6\). It is on the axis circle or its translate by the center, since the quotient of the full weight lattice by \(D_6\) has free coordinate \(r\) and order-two torsion generated by \(\eta\). The map \(j\) exchanges the circles, so the unique maximum gives just the indicated pair.
* Otherwise two signs differ from the other four. Up to a coordinate permutation the restriction to \(D_6\) is exactly evaluation by \(\exp(i\pi b)\) for \(b=e_1+e_2\). Thus \(s\) lies on the twisted circle of Section 4, possibly centrally shifted. The central sign does not change absolute values. Below the variance cutoff the signed inequality excludes the target.
* At or above the cutoff, pair the six positions so each pair has equal signs. Choose six starting signs of odd minus parity and multiply them entrywise by the four rows
  \[
                  (p,p,q,q,pq,pq),\qquad p,q\in\{\pm1\}.
  \]
  Append \(1,-1\) and halve. This gives four orthogonal roots summing to \(2a\). All four evaluations agree, since their differences change signs on whole pairs. Reversing one starting sign in each of two pairs having opposite \(y_i\)'s negates the common evaluation. Thus some frame has \(|1-s^\beta|\ge\sqrt2\) for all four members. Section 3 excludes the target.

This reasoning treats every compact lift of an invariant pair, even if a generator exchanges its members. The sole possible limiting pair consists of distinct folds. The transverse equations together with the Jacobian have invertible linearization at each, so successive simple lifting gives exactly one generic pair reducing there, of weight one. The other factors contribute evenly. This proves the asserted sign.

## Verification

Run from the borel directory. All tests use characteristic-zero arithmetic.

~~~sh
sage -python tools/check_wall_fold_e7_bounds.py
python tools/check_wall_fold_e7_small.py
sage -python tools/check_wall_fold_e6_selfdual.py
~~~

The scripts verify the [E7 moment inequalities](tools/check_wall_fold_e7_bounds.py), [E7 small ordinary and twisted circles](tools/check_wall_fold_e7_small.py) and [both E6 ranges](tools/check_wall_fold_e6_selfdual.py). The paired specialization is a geometric argument, independent of these inequalities once their conclusions are known.
