# E7 Lie-path specialization – second tensor and differential check

This is an internal derivation for the intransitive-packet part
of the [specialization argument](E7_ALL_SPECIALIZATION.md).
The algebraic input is the Weyl character and dimension formulas.
The geometric group and the interpolation lemma are project
inputs. The numerical checks below run with SymPy.

```sh
python -B tools/check_e7_all_skew_review.py
```

## A second realization of the tensor

Use the sum-zero space in eight letters. The simple roots in
order \(1,3,4,5,6,7\) are \(e_i-e_{i+1}\) for \(1\le i\le6\),
with node 2 given by \((-1,-1,-1,1,1,1,1,-1)/2\). The roots
are the ordered differences and the 70 balanced half-signs.
The orbit of \(\omega_7\) consists of the 28 centered pairs
and their negatives. Write \(I_j\) for the degree-\(j\)
power sum on this orbit.

The [checker](tools/check_e7_all_skew_review.py) computes
the following integral determinant, independent of any
choice of coordinates in the seven-space:
\[
     \det\begin{pmatrix} A B-B A & V\\-V^t&0\end{pmatrix},
     \quad
 V=[\mathbf1,\nabla I_2,\nabla I_6,\nabla I_8,\nabla I_{10},
                       \nabla I_{12}],\quad A=\nabla^2 I_6.
\]
Here \(B\) is symmetric on the seven-space and extended
by zero on constants. Nonvanishing is equivalent to the
required volume. Indeed it requires rank six for \(V\) and
then exactly the nonvanishing of the skew form on
\(\ker V^t\), which is two-dimensional. This test uses
unreduced integers. To reproduce the reported residues,
scale all weights by four, suppress the derivative factors
in the invariant sums, and use unnormalized moments.

For a wall test take \(r=e_1-e_2,\ s=e_3-e_4\),
\(h=(1,1,3,3,5,7,11,-31)\), \(B=rs^t+sr^t\).
This gives residue 5139 modulo 10007. The two commuting
reflections ensure that the functional on \(B\) on the
wall intersection is a multiple of \(r^tBs\), since only
this off-diagonal coordinate is odd under each reflection.
Ordered orthogonal pairs are conjugate. After fixing the
first root to \(e_1-e_2\), the roots perpendicular to it
form an irreducible simply laced system. They consist of
the differences on letters 3 through 8 and the half-signs
agreeing on 1 and 2. Each such half-sign couples to some
difference on the six remaining letters.

For the four small characters choose the torus evaluation
\(t^\nu=2^{4(\nu,d)}\) with \(d=(0,1,2,4,7,11,16,22)\).
In the first and second character moments subtract the least
exponent from every exponent to clear denominators, and use
these moments for \(h,B\). This common scaling does not affect
nonvanishing by homogeneity.

| Weight | Dimension | Least exponent | Determinant modulo 10007 |
|---|---:|---:|---:|
| \(\omega_1\) | 133 | –98 | 7195 |
| \(\omega_2\) | 912 | –139 | 1342 |
| \(\omega_6\) | 1539 | –158 | 3617 |
| \(\omega_7\) | 56 | –89 | 6895 |

The weights here come from explicit orbits. Use the adjoint
and minuscule characters directly. The exterior square of the
56 contains the weight \(\omega_6=2\omega_7-\alpha_7\)
as highest weight by wedging a highest vector with its first
lowering. The dimensions leave one trivial summand. For
the 912 the higher orbit consists, in fourfold coordinates,
of the permutations and negatives of
\[
       (7,-1,-1,-1,-1,-1,-1,-1),\qquad
       (5,1,1,1,1,-3,-3,-3).
\]
The sets are checked together for simple-reflection stability
and a unique dominant element. The only possible lower
dominant weight is \(\omega_7\), by testing nonnegative
Dynkin labels with integral nonnegative simple-root deficit.
The dimension forces its orbit multiplicity to be six.

## Eleven root pairs for the perturbations

Use the [edge and square construction](E6_ALL_SKEW.md), §3,
with E7 indices. The following list suffices for every support.
In each row retain the one or two active nodes in the first column.
The two roots are written in simple coordinates. The final column
counts supports using this row first. Use the all-ones lower
labels on the support except on the four isolated nodes
\(1,2,6,7\), for which the lower label here is two.

| Retained | \(r\) | \(s\) | Count |
|---|---|---|---:|
| 1 | 1011000 | 1111100 | 13 |
| 15 | 1011110 | 1112211 | 28 |
| 6 | 1011110 | 0111110 | 15 |
| 7 | 1123211 | 1111111 | 8 |
| 3 | 1122211 | 1122110 | 10 |
| 5 | 1112211 | 0112210 | 12 |
| 1 | 1112111 | 1111110 | 7 |
| 7 | 1112111 | 0111111 | 9 |
| 4 | 1112110 | 0112100 | 10 |
| 2 | 0111111 | 0101110 | 5 |
| 27 | 0111100 | 1111111 | 10 |

Let \(X\) be the retained nodes, \(R\) the inactive nodes
not adjacent to \(X\), and \(D\) the rest. For one retained
node the difference \(s-r\) is supported on \(R\), so both
wall equations agree when the lowering letters of \(R\)
are one. For two nodes \(i,j\), they have no common inactive
neighbor and are nonadjacent. The first root evaluates to
\(1,0\) on \(\alpha_i,\alpha_j\) and the second to \(1,1\).
The coefficients of \(s-r\) at all active nodes are nonnegative,
with positive coefficient at \(j\). The tests on \(r\)
and, where used, \(s-r\) against the minimum labels therefore
imply the required inequalities for every larger label.
The checker tests these facts as well as orthogonality.

Here is an alternative to the PBW argument at order one.
Grade in letters of \(D\), so the normalized character at
degree zero is \(\prod_{i\in X} S_{d_i}(x_i)\), with
\(S_d=1+\cdots+x^d\). In degree one at \(k\in D\), enumerate
the positive roots restricting to the single letter \(k\)
on \(D\). They are exactly
\[
               w\alpha_k + \sum_{i\in L}\alpha_i,
       \qquad w\in W_R,\quad L\subseteq X\cap N(k)
\]
with duplicates discarded. The \(W_R\) orbit has the dimension
of the \(R\)-representation of highest weight
\(-\alpha_k|_R\), checked by the dimension formula. Hence
the orbit supplies the entire character. These checks are
on 407 root sets, with no choice of highest labels involved.

The reciprocal Weyl denominator now contributes the degree-zero
product times \(\prod_{i\in X\cap N(k)}(1+x_i)\) and the
indicated \(R\)-character, with the lowering at \(k\) understood.
For the numerator use the left cosets of \(W_{X\cup R}\).
A simple reflection outside this Levi adds a positive multiple
of its simple root to the deficit at each use in a reduced
word, applied from right to left to \(\lambda+\rho\).
For degree one only \(s_k\) can occur outside, and only once.
A minimal left representative must begin on the left with \(s_k\).
If any Levi reflection remains to its right, the immediately
following one cannot commute with \(s_k\) by minimality. Its
positive increment would increase the coefficient at \(k\)
above one. Thus the only new representative is \(s_k\)
for an inactive \(k\). The negative term then subtracts the
Levi character of highest weight \(\lambda-\alpha_k\).
At its unique retained neighbor this leaves precisely
\(S_d(x)(1+x)-S_{d+1}(x)=x S_{d-1}(x)\).

Consequently the first perturbation polynomials used in the
PBW computation agree including their multiplicities. For
each support the checker tests the rank of all \(w\alpha_k\)
together with the retained simple roots. It is seven. At
the selected edge zeros the retained factors are nonzero.
Choosing the exterior amplitudes to cancel these factors
leaves a positive combination of squares on the complement
of the degree-zero span. The order-zero span itself has
invertible block by the simple edge derivatives, and the
mixed blocks contribute only in order two to the Schur
complement. Thus the regular points on the two walls used
for nonvanishing persist under the perturbation.

## Differential and arithmetic review

I checked the following steps separately in
[the path proof](E7_ALL_SPECIALIZATION.md), §§3–5.

* On a twisted packet \(B\) and its determinant both change
  sign because the rank is odd. The ratio \(B/J\) is unchanged.
  The character changes sign, so its square descends. For
  central pairs both are already unchanged. The determinant
  of a Weyl return cancels the positive root product's sign.
* One can check that \(\chi^2\) is outside the ordered base
  without knowing any pole multiplicities. The differential
  \(d\chi=B_\lambda(h,d\log t)\) bounds the character's pole
  order by that of the target, including escaping places.
  If the square came from the affine target, these orders
  would force a polynomial of degree at most two. Weyl
  invariance and irreducibility leave only a constant and an
  invariant quadratic form. Compare the coefficients at
  \(2\lambda\) and \(2\lambda-\alpha_i\) for any active \(i\)
  on the torus. In \(\chi^2\) these are 1 and 2, whereas
  the unnormalized gradient norm gives
  \((\lambda,\lambda)\) and \(2((\lambda,\lambda)-d_i)\).
  The exponents are nonzero and the coefficients cannot be
  proportional.
* The required logarithmic six-forms are regular at finite
  places. In a radial basis at an escaping divisor their
  possible pole has residue involving five angular log
  differentials. The six angular residues satisfy the top
  face equation and its first derivatives. This follows by
  comparing highest orders of the gradient, with the radial
  order nonzero. The face polynomial is reduced, since any
  repeated factor would give a repetition on an exposed edge,
  whereas every edge is a simple string. Thus the singular
  zero set has dimension at most four, so these residues
  vanish. Unit changes by a finite character lattice do not
  affect the argument. This proves the finite order bound
  \(-(e-1)\) for \(B/J\) after expressing the six-forms in
  target coordinates at transverse index \(e\).
* A transverse Lie discriminant crossing first introduces
  a square root to mark the Cartan wall. The further loss
  of \(e\) there from the pole of \(1/\Phi\) still leaves
  order at least \(1-2e\) over the original parameter.
  At infinity \(6+63-(1+5+7+9+11+4)=32\) gives the
  vanishing per unit of pole multiplicity and index.
  Strict inequalities against minus the finite index survive
  both summing over packets and descent. This treats the
  branch divisors without choosing just one ramifying sheet.
* With twists \(32,30,28\), the double-pole cancellation
  has bound \(2d-60m<0\). The interpolants on two pairs
  sharing a prime have difference of pole degree at most
  \(2m+2d-32m<d\). Both tests are strict. The argument uses
  primes with unchanged field of definition over the parameter
  and does not control arbitrary points on the coset curve.
* The commutators in the transitive projection test work on
  linked subgroups. Taking the commutator with an element
  supported in one factor kills all other coordinates.
  If the full flip group at this entry lies in the subgroup
  it also lies in every conjugate, so one can discard the
  extra flips in the three-cycle calculation. A fixed set
  of a three-cycle modulo those flips has proportion at most
  \((k-1)(k-2)/((p-1)(p-2))\) for equal component size
  \(k\le p/2\). For singleton components use proportion zero.
  Without all flips the analogous pair-flip bound is
  \((k-1)/(p-1)\). These imply the stated \(1/8\) lower
  bound on the moved fraction.

This confirms the intransitive Lie-path comparison and the
transitive estimate using the project's geometric and degree
inputs. It does not remove the need for a separate argument
for the pure Weyl marking.
