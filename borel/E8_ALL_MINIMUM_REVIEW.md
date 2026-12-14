# A uniform gap above the E8 adjoint degree

**Theorem.** Let \(N_\lambda\) be the generic degree of the
Springer–Cayley morphism of the nontrivial irreducible of
highest weight \(\lambda\) for the complex group of type E8.
Then
\[
      N_{\omega_8}=328\,320,\qquad
      N_\lambda\ge 1\,140\,480 \quad(\lambda\ne\omega_8).
\]
In particular every competitor has more than three times the
adjoint degree. The lower bound is not asserted to be sharp.
The [separate second-degree proof](E8_ALL_SECOND.md) later
identifies the sharp value and its unique minimizer.

This project deduction independently recovers the
[minimum calculation](E8_ALL_MINIMUM.md). We use the same
facet and restriction principles. A single weighted A7
inequality handles most of the labels. Two exceptional
weights are handled on E7 by nontorsion angular inverses.
The argument uses no monodromy classification. We compare
irreducible trace projections, with a fixed nonzero scale
immaterial. The Cayley degree of the group allows a larger
class of rational maps.

## 1. Degrees and facets

Use Bourbaki labels \(d\), Cartan matrix \(C\) with root
norm squared two, and \(a=C^{-1}d\).
The [weight formula](https://arxiv.org/abs/1701.01538)
identifies the ordered torus map, up to an invertible change
of frame, with the logarithmic gradient \(D\chi_\lambda\).
Its derivative at the identity is positive definite since the
weights span. Equivariance gives the same generic degree on
the group and simultaneous Weyl quotient, as in
[Kostant–Michor, Corollary 3.3](https://arxiv.org/abs/math/0109066).

The angular map of a retained character \(f\) is \(D\log f\)
on the root torus. First divide by a highest monomial if
necessary. This translates the target, so one can also
compute using \(D f/f\) on local character lifts. Positivity
of covariance on the positive torus gives angular degree
at least one for any connected nontrivial module.

Delete \(j\), retaining \(I\), provided every component
contains a positive label. The retained angular degree
\(D_I\) is the product over the components. The facet orbit
gives the lower bound
\[
                  N_\lambda\ge o_j a_j D_I,
          \qquad o_j=[W:W_I].
\]
One may add the bounds from distinct usable deletions.
Here \(o_1,o_2,o_3,o_5,o_8\) are respectively
\(2160,17280,69120,241920,240\).
We recall why both the index and the angular map matter.

As the target tends to infinity along a general ray, scale
by the exposing coweight divided by the height \(a_j\).
The normal component of the leading system determines the
value of the top character. The other components divided
by that value give the retained angular map. Prescribing the
seven root letters and the highest monomial gives \(a_j\)
choices by \([Q:Q_I+\mathbb Z\lambda]=a_j\), as \(P=Q\)
in E8. Generic angular inverses are simple and the normal
direction has nonzero derivative. Each lifts by the implicit
function theorem after taking a parameter root. Different
facets give distinct scaling vectors. This supplies actual
inverse points even if other boundary charts have cancellations.

We may replace the angular degree of a component by that on
any active connected subdiagram. The proof in
[the facet lemma](E6_ALL_MINIMUM.md), §2, scales the omitted
lowering letters as \(\epsilon u_i\). For each omitted letter
the first nonzero order in the normalized character containing
it is its shortest paid path length from an active vertex or
the retained set, the latter free. At that order it occurs
once and only earlier omitted positions can occur with it.
Path lowering and positivity ensure a nonzero coefficient.
Scaling its angular output to this order gives a triangular
extension with nonzero diagonal for general data. Thus the
restricted nonsingular solutions persist.

## 2. Counting the adjoint independently

For \(\omega_8\) only deletions 1 and 2 give facets. To see
exhaustion move a facet normal into the dominant chamber.
If two independent fundamental rays have positive coefficients
in the normal, both individually attain their maxima on the
face, contradicting codimension one. With just one positive
label, each component of the retained diagram must meet it
to span seven affine dimensions. This gives precisely the
two deletions above.

In deletion 1 the D7 module is the vector representation.
In vector letters its character is \(\sum(s_i+s_i^{-1})\).
All \(s_i=\pm1\) give zero derivative and invertible diagonal
second derivative. Their character values are nonzero since
seven is odd. The D7 root lattice has index two in the vector
lattice, identifying exactly the common reversals of all
seven signs. This gives 64 simple angular inverses on the
root torus. The second facet carries the A7 defining character
or its dual, so is good for at least one. Since \(a_1=2,a_2=3\)
we get
\[
             N_{\omega_8}\ge 2160\cdot2\cdot64+17280\cdot3
                              =328320 .
\]

For the reverse inequality use the standard
[Newton volume bound](GENERAL_CAYLEY_DEGREE.md).
The polytope is tiled by the cones from zero to the two
facet orbits. In the integral lattice of a facet the D7
angular polytope is the vector crosspolytope up to translation.
Its normalized volume is \(2^7/2=64\), dividing the vector
lattice volume by the root index. The angular translation
may be made by the negative of a vector vertex, so all
differences are in the D7 root lattice. The A7 polytope is
a unimodular simplex in the analogous translated coordinates
since the differences from one vertex form a root basis.
Multiplying by lattice heights gives the same total as the
lower bound. This checks the generic count of the
[adjoint calculation](E8_ADJOINT_TORUS_DEGREE.md) without
requiring the global flatness assertion there.

## 3. A single weighted A7 inequality

Delete node 2. Order the remaining chain by
\[
             (1,3,4,5,6,7,8),\qquad
             c=(5,10,15,12,9,6,3).
\]
Write \(b\) for its Dynkin labels, \(H=c\cdot b\), and \(D\)
for its angular degree. Thus \(a_2=H+8d_2\).

**Claim.** If \(b\) is nonzero and is not one end label one
alone, then \(H D\ge66\).

Here are the angular lower bounds used on intervals, allowing
reversal. Section 4 supplies the checks.

| Interval labels | Bound |
|---|---:|
| End \(p>0\), other \(k-1\) labels zero | \(1+(2^k-1)(p-1)\) |
| \(11\) | 3 |
| \(21,31\) | 7 |
| \(010,110\) | 4, 5 respectively |
| \(0100,110000\) | 11, 8 respectively |
| \(1000001\) | 9 |

Let \(p=\max b_i\), so \(H\ge3p,\ D\ge p\).

* For \(p\ge5\) the two immediate bounds suffice. At \(p=4\)
  only a label four at node 8 could give \(H<20\). A positive
  neighbor gives \(H\ge18\) and an inactive neighbor gives
  \(D\ge10\).
* At \(p=3\), a neighboring zero or one gives \(D\ge7\).
  This suffices unless \(H=9\), when only node 8 is used
  and the three-node end bound gives 15. If all neighbors
  of the maximum are at least two, \(H\ge21\). The only
  possibility below 22 is \(d_7=2,\ d_8=3\) in node notation.
  On nodes \(6,7\) we then have \(D\ge4\).
* At \(p=2\) adjacent \(2,1\) gives \(D\ge7,\ H\ge12\).
  Otherwise a maximal string of twos has a neighboring zero
  unless it fills the chain. The full chain is immediate.
  In the other case \(D\ge4\), enough for \(H\ge17\).
  For \(H\le16\) only nodes \(1,7,8\) can carry a two.
  A two at 1 or 7 admits two consecutive zeros toward node
  4 by the costs, giving \(D\ge8\) and \(H\ge10\).
  If only node 8 carries a two then 7 is inactive. If 6
  is active it has label one and nodes \(4,5,6,7\) give
  \(0010\). Otherwise \(D\ge8\), enough unless only node
  8 is active. In that case four nodes give \(D\ge16\).
* At \(p=1\), an adjacent pair gives \(D\ge3\), enough
  for \(H\ge22\). Below that height a string of adjacent
  ones has a neighboring zero, giving \(D\ge5\). If
  \(H<14\) the only such pattern has just \(7,8\) active.
  Then \(D\ge8\) on six nodes and \(H=9\).
  In the absence of an adjacent pair any active internal
  position gives \(D\ge4\). For \(H\le16\) choose a position
  two steps from it whose cost together with its own is at
  least 18. For internal nodes \(3,4,5,6,7\) one can use
  \(5,1,3,4,5\), respectively. That position is inactive,
  so \(0100\) or its reversal occurs and \(D\ge11\) while
  \(H\ge6\). If no internal position is active the only
  remaining case is \(1000001\), with \(H=8,\ D\ge9\).

This proves the claim for unbounded integral labels. The
[checker](tools/check_e8_all_minimum_review.py) also verifies
the inequality separately by replacing the labels by their
minima with four on this chain only. The end bound and the
heights are monotone. Every other bound in the table uses
only exact labels below four, so a capped entry introduces
no spurious pattern. The smallest lower product in that test
is 66, for a single one at node 7. No assertion of monotonicity
of the actual angular degree is used.

## 4. Interval computations

Use defining letters modulo common scaling. For a degree-\(m\)
homogeneous character \(f\), write \(G_i=t_i\partial_i f/f\)
with \(\sum G_i=m\). Simple points at the same output contribute
independently after perturbation. At the uniform output the
log-coordinate Hessian of \(f\) restricted to the sum-zero
subspace suffices when \(f\ne0\), because the rank-one
correction from \(\log f\) vanishes on that subspace.
The all-equal tuple is simple by covariance.

For the first row \(f=h_p\), the complete symmetric polynomial
in \(k+1\) letters. Use the [vertex construction](E6_ALL_MINIMUM.md),
§3. Set the first letter to one, \(b'\) of the others to
\(x\) and the rest to zero, for a nonempty chosen subset.
For \(P=h_p(1,x,\ldots,x)\) with \(b'\) copies of \(x\), use
the roots of \(P'\). They are simple and avoid \(0,1\) and
\(P=0\) by
\[
       (1-x)P'=b'P-(b'+p)\binom{b'+p-1}{p}x^p .
\]
The Hessian in the nonzero varying letters has diagonal twice
the off-diagonal by the generating series of \(h_p\), and its
sum is \(P''\ne0\). This also handles \(b'=1\) directly.
The remaining diagonals in the ordinary letter variables are
\(h_{p-1}/P\ne0\), as
\(h_{p-1}=P-\binom{b'+p-1}{p}x^p\) and the identity applies.
Together with the first vertex these are simple preimages of
\((p,0,\ldots,0)\) in the chart. General nearby targets make
all letters nonzero. This gives the stated lower bound.

For \(11\) use \(s_{(2,1)}=((\sum t_i)^3-\sum t_i^3)/3\)
at the projective permutations of \(1,\zeta,\zeta^2\),
\(\zeta\) a primitive cube root. These give two further
simple uniform inverses with value \(-1\) and Hessian
\(-3I\). For \(010,0100\) use \(f=e_2\) at the projective
permutations of
\((1,1,-1,-1)\), \((1,1,1,-2,-2)\).
The additional counts are 3 and 10. The checker evaluates
the Hessians on the sum-zero subspace. For \(1000001\) the
adjoint character is \((\sum t_i)(\sum t_i^{-1})-1\).
At the eight positions of one negative sign among seven
positive ones its value is 35, the derivative is zero, and
half the Hessian is
\((\sum t_i)\operatorname{diag}(t)-t t^{\mathsf T}\),
of rank seven with scaling kernel.

For the other four interval patterns take \(m\) letters,
labels \(p,1,0,\ldots,0\), and character
\(h_{p+1}h_1-h_{p+2}\) by Jacobi–Trudi.
Put \(F(x)=f(x,1,\ldots,1)\). Use the following factors of
\(m x F'-(p+2)F\).

| \((m,p)\) | Factor used | Count with identity |
|---|---|---:|
| \((3,2)\) | \(5x^2+9x+6\) | 7 |
| \((3,3)\) | \(7x^2+8x+10\) | 7 |
| \((4,1)\) | \(5x+8\) | 5 |
| \((7,1)\) | \(11x+35\) | 8 |

For each factor the roots are simple in the stationarity
equation. They avoid \(0,1\), the zeros of \(F\), and those
of the second derivative varying two of the equal letters
by \(\exp(u),\exp(-u)\). The checker forms the complete
symmetric polynomials and their second derivatives by
enumerating multisets and takes the gcd directly. By symmetry
the Hessian splits into the axial direction and the irreducible
sum-zero subspace on the equal positions. Thus the roots
and all \(m\) positions for each give simple inverse points.
For \((3,3)\) the discarded root \(-1\) has zero character
value. These checks also recover the relevant interval
tests of [the E7 minimum proof](E7_ALL_MINIMUM.md).

## 5. The exceptional restrictions

The claim gives \(N_\lambda\ge17280\cdot66=1\,140\,480\)
whenever it applies. If the retained A7 labels consist of
one at node 1 or 8 and \(d_2>0\), deletion of 3 or 5,
respectively, gives
\[
             69120(7+10)=1\,175\,040,\qquad
             241920(12+5)=4\,112\,640
\]
already with angular degree one. If all A7 labels vanish
and \(d_2\ge2\), deletion of 1 followed by restriction to
the chain \(2,4,5,6,7,8\) gives
\(2160\cdot10\cdot64=1\,382\,400\) or more.

It remains to check \(\omega_1,\omega_2\) beyond the known
adjoint. Delete node 8. On the E7 root torus set just the
letter of node \(j\) equal to \(t\), all others to one,
and \(z=t+t^{-1}\). We use real nontorsion \(t\) with
\(z<-2\). For the character at retained weight \(\omega_i\)
write \(F(z)\) for this restriction. Each indicated exponent
is integral. For \(i=2,j=3\) this follows from the integral
third row of the E7 inverse Cartan matrix. The \(\omega_2\)
character itself is taken on a local lift, as its log
derivative descends.

| \(i,j\) | \(F(z)\) | \(z\) | \(F\) there |
|---|---|---:|---:|
| \(1,3\) | \(2z^3+15z^2+24z+9\) | \(-4\) | 25 |
| \(1,2\) | \(7z^2+35z+35\) | \(-5/2\) | \(-35/4\) |
| \(2,3\) | \(6z^4+40z^3+84z^2+72z+16\) | \(-3\) | \(-38\) |

All three satisfy \(F'(z)=0\). The retained reflection
subgroup away from \(j\) fixes the point. The first derivative
is thus zero in every direction, since its only possible
component is on the fixed line. In the local-lift case the
subgroup fixes the cocharacter itself, and the same calculation
applies on a lift along it. The second derivative splits into
that line and the inequivalent irreducible factors of the
retained subgroup. The entries below are the axial second
derivative \((z^2-4)F''(z)\), then the scalar of the Hessian
on each simple factor with root norm squared two.

| \(i,j\) | Axis | Retained factors and scalars | Orbit size |
|---|---:|---|---:|
| \(1,3\) | \(-216\) | \(A_1:-108,\ A_5:36\) | 2016 |
| \(1,2\) | \(63/2\) | \(A_6:-27/4\) | 576 |
| \(2,3\) | \(480\) | \(A_1:-400,\ A_5:-25\) | 2016 |

To check the table, the code expands both E7 characters
by Demazure operators along a decreasing path from
\(\rho\) to \(-\rho\). The resulting first character has
126 roots and seven zero weights. The second has the
576-element orbit of \(\omega_2\) once, and six copies of
the 56-element orbit of \(\omega_7\). For the scalar at a
retained simple root \(k\) sum
\[
   \tfrac12\sum_{\nu}m_\nu
     \langle\nu,\alpha_k^\vee\rangle^2\,t^{[\nu]_j},
\]
with \([\nu]_j\) the corresponding simple-root coefficient.
Opposite powers combine by \(T_{m+1}=zT_m-T_{m-1}\)
for \(T_m=t^m+t^{-m}\). The checker evaluates these moments
for every retained simple direction. It separately computes
the entire \(7\times 7\) Hessian in simple coroot directions,
checks its determinant, and checks vanishing of the seven
first moments by combining opposite powers with
\((t^m-t^{-m})/(t-t^{-1})\). The Hessians are
invertible at nonzero character values, giving simple angular
inverses. Since \(t\) has infinite order the Weyl stabilizer
on the root torus fixes the coweight exactly. The orbit size
therefore agrees with the computed coweight orbit size.

The two adjoint-character orbits are disjoint by their
distinct values. All their points have the same angular
output. We obtain
\[
 N_{\omega_1}\ge240\cdot2(2016+576)=1\,244\,160,\qquad
 N_{\omega_2}\ge240\cdot3\cdot2016=1\,451\,520.
\]
This completes the gap proof.

## Reproduction and scope

~~~sh
python -B tools/check_e8_all_minimum_review.py
~~~

The checker uses SymPy. The two finite ingredients are
the small interval identities and the two E7 characters.
The additional capped A7 check corroborates the direct
inequalities in §3. Standard inputs include the Weyl
representation and Demazure formulas, the Newton bound,
and the degree comparison. The gap, the nontorsion
witnesses as used here, and the deductions for the
irreducible family are internal calculations. They do
not classify rational equivariant maps or determine the
exact degrees of the other irreducible Springer morphisms.
