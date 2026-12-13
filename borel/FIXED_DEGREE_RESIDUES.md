# Recovering the next degree residue by fixed tori

These tests work on **every nonzero dominant weight**, subject only to the indicated choice of lattice. No shifted-label divisibility or face smoothness is required. They supplement the [degree congruence](STRETCH_DEGREE_CONGRUENCE.md). As there, write \(d\) for the effective generic degree. Normalize roots to squared length two and identify weights and coweights in E6, E7 and E8.

* **E6, root-lattice input.** Restrict the character to the two-torus where the simple letters \(1,3,5,6\) equal one. Let \(d_2\) be the ordinary generic degree of the two-variable logarithmic gradient there. Then
  \[
               9\mid d,\qquad 6\mid d_2,\qquad
                          d/9\equiv -d_2/6\pmod3 .              \tag{1}
  \]
  Below a single local polynomial length calculation computes the requisite two-variable degree.
* **E7, root-lattice input.**
  \[
                2\mid d,\qquad
                          d/2\equiv(\lambda,\omega_1)\pmod2.    \tag{2}
  \]
  With a faithful input instead, \(4\mid d\).
* **E8.** Write \(h_i=(\lambda,\omega_i)\). In the character set the first simple root letter to \(-1\), letters 2 through 7 to one, and letter 8 to \(X^{-1}\). Let \(h_8^-\) be the pole order at \(X=0\), using zero when there is no pole, including identically zero. Then
  \[
                240\mid d,\qquad
                          d/240\equiv h_1+h_8+h_8^-\pmod2 .      \tag{3}
  \]

These are project deductions, using the cited scalar and fixed-torus machinery. They are congruences for the number of inverse points and make no new claim about how these points are permuted. In particular the rank-two reduction in (1) is for **degree**, independently of whether a central rotation comparison admits a similar reduction.

## A fixed-torus lemma for scalar pole orders

Fix a nonzero oriented source ray \(\mathbb R_{>0}v\) on a character torus. On a smooth complete model with simple normal crossings boundary and the scalar \(\Phi=\chi_\lambda\) extending to the projective line, sum over boundary components on this ray where the scalar has a pole. Use
\[
            K(v)=\sum_E (-1)^{n-1}
                    \chi_c(E^\circ)\,(-\operatorname{ord}_E\Phi),
                         \qquad n=\dim T .                       \tag{4}
\]
Use the whole pole order. One may dominate a complete toric model, and resolve preserving the original torus, since \(\Phi\) is regular there. By the [scalar theorem](SCALAR_PROJECTION_THEOREM.md) and [boundary formula](STRETCH_QUASIPOLYNOMIAL.md), (4) counts the pole orders on the inverse of a general affine line, grouped by source ray. Indeed in the graph computation deleting a general finite level has no effect on any open pole divisor. The sum over rays is \(d\). All such sums are taken on the effective torus.

Suppose a finite \(p\)-subgroup of lattice automorphisms preserves the scalar and fixes the ray. Then, modulo \(p\), (4) is the sum of the corresponding pole counts on the components of the fixed torus, with restricted scalar. A zero or constant scalar contributes nothing. In rank one we simply use actual pole orders on the compactified curve. **No extra invariant torus character pairing to a unit modulo \(p\) is required.**

For the proof use the equivariant model of the [fixed Euler lemma](FIXED_EULER_ROTATIONS.md), separating distinct translates of any one boundary divisor by subdivision. Components in nontrivial orbits contribute zero modulo \(p\). For each stable divisor in (4) replace the Euler weight by the Euler characteristic of the fixed part of its open locus. Ignore pole orders divisible by \(p\). At a fixed point in the remaining open part, a suitable invariant local function with the requisite order is already present: \(1/\Phi\). It is a defining power times a unit since the scalar extends and no other boundary passes there. Therefore the action on the normal line is trivial. A fixed transverse germ follows by linearization. Conversely the closures of the fixed torus components meet the boundary transversely in the induced simple normal crossings boundary by the fixed Euler lemma. The pole order and the torus order vector restrict unchanged on open boundary divisors. The dimension signs agree modulo \(p\), since for odd \(p\) the fixed subspace has even real codimension (on the real cocharacter space). This proves the assertion.

In all the applications the positive restriction to the identity component has dominant logarithmic gradient: its Hessian at the identity is positive definite by spanning and positivity of the projected support. For the other components used here there is only a univariate order calculation. Sign cancellation on such a component is possible.

## Applying the lemma

For reference these are the sizes of the orbits of the fundamental coweights. They follow by dividing the Weyl order by the order after the relevant node deletion.

| type | \(o_i\), in Bourbaki order | gcd \(g\) |
|---|---|---:|
| E6 | \(27,72,216,720,216,27\) | 9 |
| E7 | \(126,576,2016,10080,4032,756,56\) | 2 |
| E8 | \(2160,17280,69120,483840,241920,60480,6720,240\) | 240 |

Move each ray to the closed **negative** chamber. In calculating \(d/g\) modulo \(p\), drop any orbit whose multiplier (orbit size divided by \(g\)) is a multiple of \(p\). Thus if node \(i\) is in the support of the ray we can only keep it when \(p\nmid o_i/g\), since the point stabilizer lies in that maximal parabolic.

### E6

For \(p=3\) the only allowed support is in the pair \(2,4\). Interior directions there have point stabilizer \(W(A_2)^2\), giving orbit size 1440. Use the two commuting order-three products of simple reflections \(s_1s_3,\ s_5s_6\). On the root lattice their difference images generate the lattice on \(1,3,5,6\): each pair already generates its two nodes by taking differences at an outside neighbor and its orbit. Thus the fixed torus is exactly the connected two-torus in the statement.

On this torus the restricted scalar has dihedral symmetry. The reflection \(s_2\) and the longest element of the \(A_5\) after deleting 2 preserve the cocharacter plane. They restrict to reflections fixing the two bounding lines. For the latter assertion the longest element negates the \(A_5\) component of \(\omega_4\), a multiple of the middle fundamental weight, and fixes \(\omega_2\). The angle between the two rays is \(\pi/6\) by the inverse Cartan matrix. Accordingly this plane has a dihedral group of order 12 with this sector as chamber. Its interior orbit multiplier after division by six is two, and the two end rays each have multiplier one. In the original group the three corresponding multipliers after division by nine are
\[
                       160,\quad 8,\quad 80 ,
\]
the negatives modulo three of the dihedral multipliers. Apply (4) at each representative and add. This proves (1).

### E7

For \(p=2\) only node 1 survives. Its parabolic system is \(D_6\). Use the subgroup of even sign changes in the vector coordinates. The lattice of differences contains the whole \(D_6\) root lattice. Indeed the projection of the omitted simple root to this system is a negative spin weight, and flipping a pair of signs gives all signed pair sums with one fixed convention of individual signs. They generate the even-sum lattice. Conversely the differences lie in the parabolic root lattice also when acting on full weights.

On the root torus this leaves one fixed radial line with tied roots all one. Here and below a torus line means a one-dimensional torus or translate. The pole height on this line is \(h_1\) by positivity. On the weight torus there are instead two translates, since the quotient by the parabolic root lattice gains torsion of order two: \(\omega_1\) pairs integrally with every weight by the inverse Cartan matrix, so the radial height lattice does not enlarge. Both fixed lines still have tied roots all one, so the entire leading face evaluates with one common phase. Both give \(h_1\). Since \(126/2\) is odd this gives (2) and the faithful alternative.

### E8

For \(p=2\) only nodes 1 and 8 can occur. Strictly between them the stabilizer is \(W(D_6)\), and its orbit multiplier is even. Both end multipliers are odd. At node 1 use the even sign changes of \(D_7\), with the same spin projection argument as above. This gives just \(h_1\).

At node 8 use the \(D_6\) on nodes 2 through 7 inside \(E_7\). Adjoin to its even sign changes the reflection in the highest \(E_7\) root \(\theta=(2,2,3,4,3,2,1,0)\) in simple roots. This is a 2-group because \(\theta\) is perpendicular to the \(D_6\). The difference lattice is generated by the \(D_6\) root lattice and \(\theta\). For the former use the spin projection of node 1 as in E7. For the latter use \((\theta,\alpha_8)=-1\). Therefore one has the two radial lines with all \(D_6\) letters one and first simple letter \(\pm1\). Applying (4) gives \(h_8+h_8^-\) there and proves (3).

## Computing the E6 term by local lengths

Use \(X=x^{-\alpha_2}, Z=x^{-\alpha_4}\) on the fixed two-torus. Write \(h_i=(\lambda,\omega_i)\), and put
\[
 P(X,Z)=X^{h_2}Z^{h_4}\Phi|_{T^{\rm fixed}},\qquad
                         w=2h_4-3h_2 .
\]
Then \(P\) is polynomial. Its specialization \(P(0,Z)\) has nonzero end coefficients and exponents from zero up to \(w\), allowing gaps. Indeed the highest face after deleting 2 is the \(A_5\) character. The longest element sends \(\omega_4\) to \(3\omega_2-\omega_4\), so the two extremes differ by \(w\). All projected coefficients are positive. Similarly \(P(X,0)\) has width \(2h_2-h_4=\lambda_2\), the ordinary label at node 2. Here the projection retains just the rank-one string on the separate \(A_1\), with the other components evaluated at identity. Thus up to a positive constant \(P(X,0)=1+X+\cdots+X^{\lambda_2}\).

Let \(b,c,c'\) be independent transcendentals and use an algebraically closed field \(k\) containing them over the field of definition. Form
\[
 A=ZP_Z-h_4P-b(XP_X-h_2P)-c X^{h_2}Z^{h_4},
                     \qquad B=P-c' X^{h_2} Z^{h_4}.
\]
Use lengths only at nonzero finite roots \(z\) of \(A(0,Z)\), taking each location once. Then
\[
 \boxed{\displaystyle
       d_2/6=h_4\lambda_2+h_2 w-
         \sum_z\dim_k\frac{k[[X,Z-z]]}{(A,B)} .}               \tag{5}
\]

To prove it use the inverse of a general affine line of logarithmic gradient values. Its equation on the torus is \(A=0\). Interior directions of the dihedral chamber cannot give poles: after removing the leading monomial the limit there is a nonzero constant. Hence the limiting projective gradient direction would be the single exponent of that monomial, impossible for a general target line at infinity. There are just the two endpoint orbits, of size six each.

At the first endpoint \(X=0\) and \(Z\) is a unit. The polynomial \(A(0,Z)\) has width \(w\), with nonzero extreme coefficients since \(h_2>0\). Count the \(w\) Puiseux roots with finite nonzero limit, with multiplicity. General affine slicing gives a reduced inverse curve in the torus by generic smoothness. The pole count on its normalized completion equals
\[
     \sum_{Z(X)} \max(0,h_2-\operatorname{ord}_X P(X,Z(X))),
\]
using rational orders with \(\operatorname{ord}_X X=1\). Indeed a place ramified to degree \(e\) gives \(e\) conjugate roots after a local parameter choice. This counts the full pole order. A branch with the scalar going to infinity also has a pole in the gradient, by differentiating the scalar and using the logarithmic character differentials, which have at most simple poles. The independent \(c'\) gives
\[
     \operatorname{ord}_X B(X,Z(X))
                 =\min(h_2,\operatorname{ord}_X P(X,Z(X))).
\]
No shared component remains. Summing these orders gives the displayed sum of lengths. In detail the local quotient by \(A\) is finite free over \(k[[X]]\) by Weierstrass preparation, of rank the root multiplicity at \(z\). The order of the determinant of multiplication by \(B\) is both the length of its cokernel and the sum over the geometric generic roots by the norm. This also proves finiteness. Thus the first endpoint contributes \(h_2 w\) less that sum.

The second endpoint contributes \(h_4\lambda_2\) in the same computation. Indeed there is no common root of the nonzero leading string and its angular logarithmic derivative, since its zeros are simple. When the string is constant the width and contribution are both zero. This proves (5).

### An explicit E6 family with a gcd term

Take all shifted labels equal to \(m\) off node 2, and shifted label \(q\) at node 2, with \(m,q\ge1\) and \((m,q)\ne(1,1)\). The weight is in the root lattice. Write \(s=\gcd(m,q)\). Then
\[
 \begin{aligned}
 d_2/6&=h_4(q-1)+h_2(m-1)+8(h_2-q)(m-s),\\
 d/9&\equiv -(1-q)(m-1)+(1+q)(m-s)\pmod3 .
 \end{aligned}                                                    \tag{6}
\]
Here \(h_2=9m+2q-11,\ h_4=18m+3q-21\). This illustrates why a common-divisor-free congruence in the labels alone would need care beyond a fixed stretch.

Indeed the leading face at node 2 is the \(A_5\) stretch with equal shifts. On setting three vector letters equal and the other three equal, exactly nine positive roots retain the ratio \(Z\). The leading polynomial is proportional to \((1+\cdots+Z^{m-1})^9\). Let \(z\) be any of its \(m-1\) distinct zeros.

* If \(z^q=1\), all shifts are multiples of its order. The common Weyl product then gives nine factors \(Z-z\) on the whole restricted torus near the point. After division the residual is a unit since the leading coefficient has order exactly nine. The local length in (5) is \(8h_2\). Indeed \(A(0,Z)\) has multiplicity eight there, and on each nearby branch \((Z-z)^8\) has order \(h_2\) by the displayed affine-line equation. Therefore \(P\) has order greater than \(h_2\).
* Otherwise the first inward layer of the grouped Weyl numerator has order \(X^q\), and after dividing by the Levi denominator its value at \(z\) is nonzero. To check this, the next left coset after the identity is the omitted simple reflection, increasing the middle shifted \(A_5\) label by \(q\). This follows by the reduced-word argument in [the odd stretch proof](E6_ODD_STRETCH.md). In the six vector frequencies of this coset, each of the two consecutive triples has common residue modulo the order of \(z\), with distinct residues for the two triples. In the confluent type-A alternant at letters \(1,1,1,z,z,z\), use logarithmic derivatives of orders zero through two at each of \(1,z\). The two sets of rows differ by multiplication of columns by the two distinct phases. By row subtraction the determinant splits up to a nonzero scalar into the two three-frequency Vandermondes. The confluent denominator is nonzero at these distinct cluster values. The remaining non-Levi denominator is a unit. Thus \(P\) has local form
  \[
                          U(Z-z)^9+X^q V
  \]
  with \(U,V\) units. This case requires \(m\ge2\), so \(q<h_2\). At every branch of \(A=0\) through the point, the order of \((Z-z)^8\) is at least \(q\). Indeed its coefficient in the derivative term is nonzero, and all remaining terms have an extra factor \(Z-z\) or order at least \(q\). Hence \(P\) has order exactly \(q\), giving length \(8q\).

Away from those zeros there is no length. There are \(s-1\) and \(m-s\) points in the respective cases. Since \(w=9(m-1)\), substitution in (5) gives (6).

For example no single fixed modulus on the two shifted labels determines \(d/9\bmod3\) on this family. Given any candidate modulus \(M\), choose a prime \(p>3\) not dividing \(M\), with \(p=2\bmod3\). Such primes follow even by the ordinary Euclidean argument using prime divisors of a number one below a multiple of three times all previously listed primes. Take \(m=p,\ q=3p\), then change \(q\) to \(3p+3M\). The two gcd values are \(p,1\), and (6) distinguishes the two residues. This obstruction concerns degrees. It does not itself give a counterexample to a proposed rotation test.

## Independent controls

The [checker](tools/check_fixed_degree_residues.py) verifies orbit sizes, fixed-lattice indices and signs. It compares the congruences against the [separate E6 and E7 computations](EXCEPTIONAL_DEGREES.md), the [E8 adjoint degree](E8_ADJOINT_TORUS_DEGREE.md) and the full E6 pure-stretch arrangement counts.

An optional Sage replay computes the entire restricted E6 character from the 51,840 Weyl terms by taking the first normal coefficient at the four tied simple letters. There are six tied positive roots, so the derivative of order six suffices. The script then computes ordinary resultants of the two restricted gradient equations at two targets modulo 1009, with no local length input. Their spans in the remaining variable are as follows.

| \(m,q\) | observed span, also predicted \(d_2\) |
|---|---:|
| \(1,2\) | 18 |
| \(2,2\) | 192 |
| \(2,3\) | 846 |
| \(3,2\) | 2202 |
| \(3,3\) | 768 |

These are finite-field consistency tests. The proofs concern characteristic zero.

~~~sh
python tools/check_fixed_degree_residues.py
sage -python tools/check_fixed_degree_residues.py --resultants
~~~
