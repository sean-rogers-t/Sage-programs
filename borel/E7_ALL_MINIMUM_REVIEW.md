# Independent separation of the first two E7 degrees

For the simply connected torus, write \(N(d)\) for the actual
generic degree of the trace projection attached to the irreducible
with highest labels \(d\ne0\). I recover
\[
 N(\omega_7)=7272,\qquad N(\omega_1)=33664,\qquad
 N(d)>33664\quad(d\ne\omega_1,\omega_7).
\]
The two exact values are [existing inputs](EXCEPTIONAL_DEGREES.md).
This review proves the strict separation independently of the
label truncation in [the main proof](E7_ALL_MINIMUM.md). It also
uses different stationary solutions to estimate \(N(\omega_2)\).
It does not rerun the original exact degree calculations.

## 1. A quadratic cutoff on unbounded labels

Use the E7 Cartan matrix \(C\), \(a=C^{-1}d\), and write
\(I_j\) for the diagram with \(j\) deleted. Let \(o_j\) be the
size of the orbit of the fundamental facet normal at \(j\).
The [facet and restriction argument](E6_ALL_MINIMUM.md), §2,
gives
\[
 N(d)\ \ge\ \sum_{j\ {\rm usable}} 2a_j o_j D_{I_j}.
\]
Here usable means every retained component meets the support
of \(d\). The angular degree \(D_{I_j}\) is computed on the
root torus by logarithmic derivatives of the logarithm of the
retained character. Removing its highest monomial translates
these derivatives. We use this result for actual points, for
which the extension index is
\([P:Q_{I_j}+\mathbb Z\lambda]=2a_j\). Indeed
\([P:Q]=2\) and the last column \(\lambda\) beside the six
retained simple roots has determinant of absolute value \(a_j\)
in simple-root coordinates. Even a half-integral \(a_j\) gives
an integer index. The normal leading equation fixes the highest
monomial after the angular solution. The resulting torus
isogeny is étale, so simple general angular solutions give this
many distinct lifts. Different facets have different valuation
vectors. The proof needs no assertion that these lifts exhaust
the degree.

For an active connected retained subdiagram the same argument
by restriction gives a lower bound for \(D_{I_j}\). The crucial
point about extending angular solutions is triangularity.
At a node omitted from the smaller diagram the first nonzero
layer uses a shortest path to an active omitted node or to
the smaller diagram. It is linear in this node's letter and
otherwise uses only nearer omitted letters. The resultant
coefficient is nonzero by positivity before division. Thus
the extended outputs can be solved in increasing distance
for general scaled directions. In a component disjoint from
the smaller diagram one starts at a retained active node.

In rank one \(H=1+z+\cdots+z^d\) gives the rational map
\(zH'/H\) of degree \(d\), since \(H\) has simple nonzero
roots. Hence \(D_{I_j}\ge\max_{i\ne j}d_i\).
If \(i\) is active, every deletion usable at \(\omega_i\)
also works at \(d\) and retains \(i\). Distribute the factor
\(2a_j\) among the individual labels, discard nonnegative
terms and apply the rank-one inequality to each remaining term.
This gives the independent global bound
\[
 \begin{aligned}
 N(d)&\ge\sum_{i=1}^7 c_i d_i^2,\qquad
 c_i=\sum_{j\ {\rm usable\ at}\ \omega_i}
             o_j(2C^{-1})_{ji},\\
 c&=(2416,672,5588,8256,6220,4184,1980).
 \end{aligned}
\]
In particular a facet used for two different \(i\)'s is charged
against two different terms of its height, with no double
counting. The checker builds \(o_j\) by simple reflections,
giving \(126,576,2016,10080,4032,756,56\).

There are 1022 nonzero integral nonnegative labels in the
ellipsoid with this bound at most 33664. Applying the literal
rank-one maximum to all usable facets leaves 53. Below we
improve each angular estimate using at most one more chain,
even when the retained diagram is disconnected.

## 2. Only A4 and A5 are needed beyond rank one

The following tests take place in defining letters modulo
common scaling. All are invariant under reversal by duality.
For an end label \(d\ge2\) alone on a chain of \(k=4,5\)
nodes, the angular degree is at least \(2^k\). To recheck
the end-label estimate, in the chart where the first letter equals
one, choose a nonempty subset of \(b\) of the remaining letters,
set them equal to \(x\), and set the rest zero. Let
\(P=h_d(1,x^b)\), where \(x^b\) in the argument means
\(b\) copies. Then
\[
 (1-x)P'=bP-(b+d){b+d-1\choose d}x^d .
\]
Every root of \(P'\) is simple and avoids zero and one.
At such a root \(P\) and \(h_{d-1}(1,x^b)\) are nonzero by
the displayed identity. The ordinary Hessian in the varying
letters is \(P''(I+\mathbf1\mathbf1^t)/(b(b+1))\), as the
diagonal second derivative of the complete-function generating
series is twice the mixed one at equal letters. The equations
for their log outputs have derivative \(x/P\) times that
matrix. The outside zero letters contribute the invertible
diagonal \(h_{d-1}/P\) in ordinary coordinates and have zero
mixed derivatives there in their own output rows. All these
points and the coordinate vertex give the same angular output.
A general perturbation moves every solution into the torus.
Even one root for each subset gives the required bound.

For A4 with labels \(0100\), the character \(e_2\) has the
stationary tuple \((1,1,1,-2,-2)\). The value is \(-5\),
the five first log derivatives are \(-2\), and the second
log-coordinate moments on the sum-zero space have eigenvalues
\(-3,-3,-6,6\). Thus the ten projective permutations and
the all-equal tuple give 11. At the latter use positive
covariance.

For A4 with \(p100,\ 1\le p\le3\), count semistandard tableaux
of shape \((p+1,1)\) directly. Let \(H\) be the resulting
character, \(F(x)=H(x,1,1,1,1)\), and \(B(x)\) the same
sum weighting each tableau by the square of the difference
of its second and third letter counts. Set
\(R=5xF'-(p+2)F\). Up to constant and the factor \(x-1\)
the three successive \(R\)'s are
\[
 7x+15,\qquad 11x^2+35x+45,\qquad
                   3x^3+11x^2+21x+21 .
\]
The checker verifies \(\gcd(R,xFR'B)=1\) in each case. A root
gives equal log outputs, the simple derivative controls the
axial direction, and \(B\ne0\) controls the standard module
on the other four letters by symmetry. Thus there are at least
\(5p+1\) simple inverse points including the all-equal tuple.
The root-torus chart has no further quotient by permutations.

Taking the largest of these and the rank-one bound on each
facet, the four smallest estimates within the ellipsoid are

| Highest weight | Lower bound before the next test |
|---|---:|
| \(\omega_2\) | 672 |
| \(\omega_7\) | 1980 |
| \(\omega_1\) | 2416 |
| \(\omega_1+\omega_2\) | 35848 |

These are bounds only. For comparison I also checked the
A2, A3 and A6 two-label tests of the main proof by tableaux,
using the cubic relation at the two A2 stationary points and
the same axial gcd check in four and seven letters.

## 3. The last candidate by finite root-torus moments

For \(\omega_2\) use the deletions 1 and 7, with multipliers
\(504\) and \(168\). The retained highest weights are D6
half-spin and E6 adjoint. Their characters have respectively
the single orbit of 32 weights and the 72 roots together
with zero of multiplicity six. Use simple-root coordinates
and evaluate D6 on the \(2^6\) points of order dividing two,
E6 on the \(3^6\) points of order dividing three. For D6
divide all monomials by the highest one before evaluating,
and use twice the weights when taking moments. This makes
the calculation independent of a choice of square roots.
Indeed the normalized first moment vanishes exactly at
angular output equal to minus the highest weight for the
character with highest monomial removed. At such a point
the Hessian of the logarithm is the second moment divided
by the value and by the square of the weight scale. In E6
the root weights themselves are integral.

For each test store sums by exponent residue. Vanishing of
the first moment is just equality of its two or three residue
sums. The E6 second moments in residues one and two agree
by negation, so the determinant can be computed with integers
in both cases. Here are the nonzero character values with
zero first moment and nonsingular second moment.

| Diagram | Character value in this convention | Second moment determinant | Count |
|---|---:|---:|---:|
| D6 | \(32\) | \(32^6/4\) | 1 |
| D6 | \(8\) | \(-2^{23}\) | 10 |
| D6 | \(-8\) | \(-2^{23}\) | 6 |
| E6 | \(78\) | \(24^6/3\) | 1 |
| E6 | \(6\) | \(62208\) | 90 |
| E6 | \(-3\) | \(243\) | 80 |

These points are simple, and within each diagram they share
one angular target. Perturbing that target gives
\[
              N(\omega_2)\ge504\cdot17+168\cdot171
                         =37296>33664 .
\]
This completes the separation. For the alternative D6
calculation in the main proof, the derivative of
\(u_i+v/u_i\) in log \(u_j\) at its specified solutions is
\(u_i(2\delta_{ij}-1)\), invertible in rank six. The global
change of signs of the six vector letters acts freely by
reciprocation of the \(u_i\)'s. Thus its stronger bound of
49 also checks out. At all 80 E6 points with value \(-3\)
the second moment times the E6 Cartan matrix is \(-3I\).
There is no need for a completeness assertion about stationary
points in either angular system.

For actual generic pairs, multiplying by the nontrivial central
element preserves the map for a trivial central character.
For a nontrivial central character one combines this
multiplication with inversion, since the character is self-dual.
Both involutions are free generically. Thus the corresponding
pair counts are \(3636\) and \(16832\) in the same order.
This last interpretation alone does not prove the full
permutation groups.

~~~sh
python -B tools/check_e7_all_minimum_review.py
~~~

The [checker](tools/check_e7_all_minimum_review.py) requires
SymPy and reads no computed table or certificate.
