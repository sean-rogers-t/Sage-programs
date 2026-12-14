# One general fold for every full-volume E6 map

Use complex simply connected E6, Dynkin edges \(13,34,45,56,24\),
roots of squared length two, ordered Cartan and trace-normalized
irreducible Springer–Cayley maps. Put \(M=Q+\mathbb Z\lambda\),
where \(Q\) and \(P\) denote the root and weight lattices. Use
the **effective** torus of character lattice \(M\). Its inverses
are called packets. We may suppress the fixed invertible trace
normalization and use \(F=D\chi_\lambda\) with logarithmic
gradient and log Hessian \(B=D^2\chi_\lambda\).

**Theorem (project deduction).** In every full-volume case the
reduced affine branch is irreducible. Over its general point
there is exactly one ramified packet, an ordinary fold. The
degree of the branch on the ordered target is \(6p\), with
\(p\) the packet degree.

| Highest weight | \(p\) | Branch degree |
|---|---:|---:|
| \(\omega_1,\omega_6\) | 1080 | 6480 |
| \(3\omega_1,3\omega_6\) | 262440 | 1574640 |
| \(2\omega_2\) | 179712 | 1078272 |

Use [the full-volume classification](E6_FULL_VOLUME.md) for
the list, the degrees and smoothness of every proper face
zero. The first row is the
[known minuscule calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md).
Duality exchanges 1 and 6, so we treat \(3\omega_1,2\omega_2\).
Both have \(M=Q\). On the actual weight torus each ramified
packet in these two rows has three lifts.

## 1. What the vertex comparison must still prove

The [end determinant theorem](WALL_DET_END_RAYS.md) gives a
reduced irreducible critical divisor. The map is finite in
the cases under discussion. In fact the toric compactification
defined by the weight polytope maps finitely to projective
space by \([1:F]\), by the absence of base points and ampleness
as in the [path review](E6_ALL_PATH_REVIEW.md), §3. In particular
on the torus of **each** proper face, the projectivized face
gradient has finite fibers. The face torus here uses the affine
dimension of the face. Changing to another full-rank lattice
on that face changes angular points only by a finite isogeny.

Write \(\lambda=d\omega_i\), \(c=\omega_i^\vee\),
\(A=c(\lambda)>1\), and consider the chosen first-layer fold
in the degeneration
\[
            F=\epsilon^{-A}(R\lambda+\epsilon Y),
                   \qquad Y\in\lambda^\perp .
\]
Use the [leading fold and conormal](FIRST_LAYER_TRANSFER.md),
§2, and [exact same-order comparison](WALL_FOLD_FUNDAMENTAL.md).
We recall the precise inputs.

* On the chart of order \(c\) there is an ordinary limiting
  fold continuing to an ordinary fold for the full map.
  In the original target coordinates the conormal, up to
  a scalar, tends to a nonzero \(v\in\lambda^\perp\). Indeed
  a normal with nonzero transverse part on \((R,Y)\) has
  transverse part larger by \(\epsilon^{-1}\) on returning
  to the original coordinates. The limiting directions on
  the chosen irreducible fold family span \(\lambda^\perp\)
  by the inactive Weyl action. At a general member \(v\)
  therefore avoids any prescribed finite union of proper
  linear subspaces of this hyperplane.
* The resulting target is generic on the actual critical
  image over the punctured parameter field. The rank on
  the limiting critical restriction is five in scaled
  coordinates, and we keep the radial variable. A hypothetical
  extra general critical inverse can thus be taken over
  Puiseux series with algebraically closed coefficient field.
  It has the same actual conormal by smoothness of the
  general image and generic separability of the critical
  restriction. Since \(B\) is symmetric, its Hessian kills
  that common conormal.
* The only critical inverse with the selected vertex and
  its orders, or the opposite vertex and opposite orders,
  is the initial one on the effective torus. This uses the
  exact comparison at fixed \(d\), including the second-layer
  test for the residual signed mate at \(2\omega_2\).
  There is no effective twisted inversion in E6.

The remaining task is to rule out every different order.
The [alternating-group argument](WALL_DET_END_ALTERNATING.md),
§2, by itself controls the log residues of such competitors.
A zero residue still leaves open an extra critical inverse.
Here finiteness gives a stronger test.

## 2. The two ways to have the prescribed growth

Write \(t=\epsilon^{-b}(t_0+\cdots)\) for a competitor
in torus letters, and \(H_b=\max b(\mu)\) over the weights.
Then \(H_b\ge A\). Strict inequality would force the entire
gradient of the leading face sum \(f\) to vanish. Pairing
with \(b\) gives \(H_b f=0\), contrary to smoothness of
proper face zeros. Thus \(H_b=A\) and \(Df(t_0)=R\lambda\).

**Positive-dimensional face.** There are only finitely many
possibilities for its angular point over \([\lambda]\), by
§1. After a fixed choice of angular point the unprojected
face Hessian changes only by a scalar as the remaining
leading letters vary. Its kernel must contain the limiting
\(v\). It follows by generality of \(v\) and finiteness of
the faces that the only possible matrix has kernel containing
all of \(\lambda^\perp\). Hence
\[
                     D^2f(t_0)=a\,\lambda\lambda^t .
\]
It has rank one, since \(D^2 f(t_0)b=A R\lambda\).
In particular \(b(\lambda)\ne0\) and
\(f(t_0)=R b(\lambda)/A\ne0\).
Thus \(D^2\log f(t_0)=0\), using the same Euler identity.
Sections 3–5 exclude this **zero matrix** condition with the
specified first moment.

**Vertex.** The face is \(\lambda\) or its opposite by the
direction of the gradient. Invert at the opposite vertex
and negate the target when necessary. After an inactive Weyl
action assume \(b\) dominant, with \(p_0=b(\alpha_i)>0\).
The equality \(b(\lambda)=A\) gives \(p_0\le1\), with equality
only at the selected order. Suppose \(p_0<1\). The first
lower terms of the character relative to the vertex are then
\(\epsilon^{p_0} U\) where
\[
                       U=\sum_\gamma t_0^{-\gamma}.
\]
The roots \(\gamma\) have coefficient one at \(i\) and avoid
the inactive nodes of strictly positive cost. At least one
such inactive node exists. The leading transverse output
forces \(DU\) parallel to \(\lambda\), hence zero since the
missing coordinate of \(DU\) vanishes and every simple-root
coordinate of \(\lambda\) is positive. The active coordinate
now gives \(U=0\).

The retained sum is a proper face of the residual minuscule
character up to a monomial, as in the alternating-group proof.
For \(2\omega_2\) it comes from the third exterior power in
type \(A_5\). A nonconstant face up to a monomial is an
elementary symmetric function, smooth at every torus zero.
Indeed vanishing of all derivatives of \(e_j\) gives vanishing
of \(e_{j-1}\) on all one-letter deletions and, by summation,
on the full list. Subtracting the two identities gives vanishing
of all derivatives of \(e_{j-1}\) on the torus. Recursion forces
\(e_0=0\), impossible. For \(3\omega_1\) the residual character
is half-spin in \(D_5\). The proper active subdiagrams are
of type A with the same elementary-symmetric test, or \(D_4\)
with a minuscule label. By triality the last character is
\(\sum_{\ell=1}^4(z_\ell+z_\ell^{-1})\). Its singular zeros
are isolated in these four angular coordinates: all letters
are pinned at \(\pm1\), with balanced signs. Their log
Hessians are diagonal and nonsingular.

In this last case project the Hessian equation to
\(\lambda^\perp\) in the output, killing the vertex term
identically. At order \(p_0\), since \(U=DU=0\), it requires
the angular Hessian of \(U\) to annihilate the restriction of
\(v\) to the four retained directions. This is impossible
for general \(v\) by the just-proved nonsingularity and the
span in §1. Only the selected vertex orders remain.

## 3. Possible face moments and the A cases

Move a positive-dimensional face to the dominant position,
with connected active diagram \(I\) containing \(i\).
Write \(f\) as a monomial times the corresponding Levi
character \(H\). Restricting the equation of §2 to the Levi
gives
\[
                    D\log H=\tau,\qquad D^2\log H=0.            \tag{1}
\]
Here the finite list of \(\tau\)'s must include the effect
of allowing the prescribed target direction to move by the
same Weyl change.

Concretely let \(\nu\in W\omega_i\) be the transformed
direction. The full log gradient lies in the affine span of
the face weights, and is proportional to \(\nu\). Thus the
ratios of the simple-root coordinates of \(\nu\) to those
of \(\omega_i\) at every omitted node must have the same
nonzero value \(a\). The moment \(\tau\) has Levi labels
given by \(d\nu/a\) on \(I\). Use the Levi Weyl group to
make these labels dominant. The following list follows
by [finite Weyl enumeration](tools/check_e6_all_full_folds.py).
Use strings to denote sets of nodes. Every face allows the
original label restricted to \(I\). The last column shows
the only additional possibilities in Levi fundamental labels,
subscripted by the original node.

| Ambient | \(I\) | Additional \(\tau\) |
|---|---|---|
| \(3\omega_1\) | \(1,13,134,1345\) | none |
| | \(1234\) | \(6\omega_4\) |
| | \(13456\) | \(3\omega_6\) |
| | \(12345\) | \(0,\ 6\omega_5\) |
| \(2\omega_2\) | \(2,24,234,245,1234,2456\) | none |
| | \(2345,12345,23456\) | none |

The type A cases have \(H=h_d\) in \(n\) defining letters
\(x_j\) ordered from the active end. Use homogeneous coordinates
so the components of \(\tau\) sum to \(d\). The log Hessian
in all \(n\) letters then vanishes since it vanishes in the
product-one torus and kills the simultaneous scalar direction.
The ordinary moment is \((d,0,\ldots,0)\). For \(d=2\)
and any \(j>1\) the two equations
\(D_jH=D_j^2H=0\) would give \(2x_j^2=0\).
For \(d=3\), put \(V=\sum x_i\). The same two equations give
\[
         h_2+x_j V+x_j^2=0,\qquad V+2x_j=0 \qquad(j>1).
\]
Thus all \(x_j=-V/2\) for \(j>1\), \(x_1=(n+1)V/2\), and
\(h_2=V^2/4\). This contradicts
\(2h_2=V^2+\sum x_i^2\), since the indicated ratios to the
nonzero \(V\) are real.

The other A moments are \((3,3,3,-3,-3)\) on \(1234\)
in chain order \(1,3,4,2\), and \((1,1,1,1,1,-2)\)
on \(13456\). Write \(F(t)=h_2+Vt+t^2\). The mixed
equations of (1) are
\[
            F(x_i)F(x_j)=H(V+x_i+x_j),\qquad i\ne j .
\]
Equating the products for two different pairings of any four
indices forces \((x_i-x_j)(x_k-x_l)=0\) for distinct indices.
In particular some two letters are equal to \(t\). Comparison
of their mixed and diagonal equations gives
\(F(t)^2=H(V+2t)\) and \(tF(t)+t^2(V+2t)=0\).
The moment \(tF(t)/H\) is nonzero, hence equals \(-1\).
Neither list permits it.

## 4. Orthogonal vector faces

Use \(x_i=z_i+z_i^{-1},\ y_i=z_i-z_i^{-1}\) and
\(V=\sum x_i\) in the orthogonal coordinates. Recall
\(y_i^2=x_i^2-4\). Call \(y_i=0\) a pin. The face characters
used here and in §5 are the ones derived in
[the full-volume computation](E6_FULL_VOLUME.md).

**The \(D_4\) on \(2345\).** Use triality to take the active
label at the vector end, so \(H=h_2(x)-5,\ \tau=2e_1\).
For \(i>1\), (1) requires
\[
       y_i(V+x_i)=0,\qquad x_i(V+x_i)+2y_i^2=0 .
\]
Thus all three \(x_i=-V\) are equal pins. After simultaneous
negation take these equal to two. Then \(x_1=-8\), and the
first moment \(y_1(V+x_1)/H\) is irrational, since
\(y_1^2=60,\ H\) is rational and nonzero. This contradicts
the specified moment.

**The \(D_5\) on \(12345\) for \(3\omega_1\).** Here
\[
       H=h_3(x)-7V,\qquad F(t)=h_2(x)+Vt+t^2-7 .
\]
The target moment is zero, \(3e_1\), or has every entry
equal to \(\pm3\). Wherever \(\tau_i=0\), the equations
are
\[
           y_i F(x_i)=0,\qquad
           x_i F(x_i)+2y_i^2(V+2x_i)=0 .
\]
All such coordinates satisfy \(F(x_i)=0\). A free one
would equal \(t=-V/2\) and make \(F(X)=(X-t)^2\),
so all the zero-moment coordinates would then be free
and equal. If they are pinned they all have the same
sign, since both signs would require \(V=0,\ h_2=3\),
impossible with at least four pins and at most one other
coordinate. With moment zero in all five positions the
free case would give \(t=0,\ F(0)=-7\), and the common-pin
case also fails \(F(t)=0\).

With moment \(3e_1\) write the letters as \(u,t,t,t,t\).
For free \(t\) we have \(u=-6t,\ t^2=1/3,\ H=-70t^3\)
and \(F(u)=49t^2\), contradicting
\((u^2-4)F(u)^2=9H^2\). For a pin take \(t=2\) by
simultaneous negation. Then \(F(t)=u^2+10u+53=0\),
while \((u^2-4)F(u)^2-9H^2\) has remainder
\(12544u+121324\) modulo that irreducible quadratic.

Finally suppose every component has absolute value three.
No letter is pinned. The mixed equations give
\(F(x_i)F(x_j)=H(V+x_i+x_j)\). Equating the products
for four distinct indices as in §3 shows that all but at
most one of the five \(x_i\)'s agree. Indeed two disjoint
pairs of unequal entries would violate that test. Write
the letters as \(u,t,t,t,t\). For \(x_i=t\) the mixed
and diagonal equations give
\[
      F(t)^2=H(V+2t),\qquad tF(t)+y_i^2(V+2t)=0 .
\]
Thus \(t+y_i\tau_i=0\), giving \(t^2=9/2\), and
\(F(t)=-(t/9)(u+6t)\). Setting \(z=u/t\) gives
\(9z^2+46z+127=0\). In particular \(u\ne t\).
But the mixed equation with \(u\) gives
\[
       F(u)(u+6t)=F(t)(2u+5t).
\]
Since \(F(u)-F(t)=(u-t)(2u+5t)\), it follows that
\(F(t)=(2u+5t)(u+6t)\). The factor \(u+6t\) is nonzero
since \(F(t)\ne0\). Thus \(z=-23/9\), impossible.

## 5. The two \(D_5\) spin faces for \(2\omega_2\)

Choose the sign convention giving highest weight
\((1,1,1,1,1)\). The only target is this same vector.
Using the notation of §4,
\[
           2H=\prod x_i+2e_3(x)+6e_1(x)+\prod y_i .
\]
In each \(z_i\) the possible powers are \(1,0,-1\).
Equation (1) gives \(D_iH=D_i^2H=H\), so both the constant
and the negative layer must vanish at the other four letters.
Dropping position \(i\), denoted by a hat, this requires
\[
 \begin{split}
   G_i&=e_3(x_{\hat i})+3e_1(x_{\hat i})=0,\\
   \prod_{j\ne i}x_j+2e_2(x_{\hat i})+6
                            &=\prod_{j\ne i}y_j .            \tag{2}
 \end{split}
\]
We solve the first row. Whenever \(x_i\ne x_j\), subtracting
the two equations gives \(e_2(x_{\widehat{ij}})=-3\).
If three distinct values occur at three positions, the
remaining pair has sum zero and product \(-3\), by applying
this last test to all pairs in the triple. Four distinct
values are impossible by varying the omitted triple. With
three values, multiplicities \(3,1,1\) are impossible since
the remaining pair would be equal. Thus the letters are
\(a,a,-a,-a,c\) with \(a^2=3\).

For two distinct values \(a,b\), four \(a\)'s would require
both \(4a(a^2+3)=0\) and \(3a^2=-3\), impossible. With
three \(a\)'s and two \(b\)'s we have
\[
      a^2+2ab=-3,\qquad a^3+3ba^2+9a+3b=0 .
\]
Eliminating \(b\) gives \((a^2-3)^2=0\), hence \(b=-a\).
This is again the preceding paired list. Finally five equal
\(a\)'s require \(a^2=0\) or \(-3\).

In the paired list drop the last letter \(c\). The left side
of the second row of (2) is \(9-12+6=3\) and the right
side squares to one. In the equal list, putting \(w=a^2\),
the squared sides are \((w^2+12w+6)^2\) and \((w-4)^4\),
different for both \(w=0,-3\). Thus no spin face works.

This finishes the exclusion in §2. The only remaining general
critical inverse is the fold selected in §1. Since the critical
divisor is irreducible, this counts all critical packets over
a general branch point. On a general ordered affine line the
finite ramification sum is \(6p\) by the full-volume equality
in the path review. With one transposition per intersection,
this is the reduced branch degree. This proves the theorem.

## 6. Consequence for intransitive subsets on ordered paths

Use the split number-field setting of the
[interpolation theorem](E6_ALL_INTERPOLATION.md), with
\(Y\) a smooth projective geometrically integral curve and
\(A\) an effective divisor of degree \(m>0\) with
base-point-free complete system. Take a general ordered
Cartan path given by coordinates in \(H^0(Y,\mathcal O_Y(A))\).
Suppose a subgroup preserves some \(k\)-subset of one of the
full-volume packet sets with \(2\le k\le p-2\). Its coset
curve has only finitely many points of degrees
\[
                           d<9m
\]
with the same residue field as their projections. Other
entries in the joint list can be arbitrary. It suffices to
work on the subset curve, an intermediate cover, and one
can first take constants as in the cited theorem.

For a subset \(I\) put \(q_i=\chi_\lambda(t_i)\),
\(J_i=\det B(t_i)\), and
\[
             q=\sum_{i\in I}q_i,\qquad
             U=\sum_{\{i,j\}\subseteq I}
                       \frac{(q_i-q_j)^2}{J_i J_j}.
\]
Both descend to the subset curve. The character argument
of the interpolation theorem gives a nonbase \(q\) with
pole bound \(f^*A\). Every pair summand is nonzero as a
function since the individual characters have distinct
values generically. The sum cannot vanish identically.
Otherwise by the full symmetric action the sums for all
\(k\)-subsets vanish. Subtracting two sums differing by
a single exchange \(i\leftrightarrow j\) says that for the
pair entries \(u_{ab}\), every \((k-1)\)-sum of
\(u_{il}-u_{jl}\) on the other \(p-2\) letters is zero.
Since \(1\le k-1<p-2\), exchanging one letter forces all
these differences equal, hence zero in characteristic zero.
All pair entries are then equal and must be zero, impossible.

At a finite branch value exactly two packet letters come
together, with one ordinary fold and no escape. Use the
local double cover making the inverses single valued.
Each critical \(J_i\) has a simple zero there. If a pair
uses both such letters the numerator vanishes to order at
least two. If it uses just one, at most a simple pole remains.
Thus each summand has order strictly greater than minus the
ramification index relative to the original parameter.
This survives extension, summation and descent. Above each
pole of order \(a\), the two reciprocal determinants have
orders at least \(6ae\) each on the splitting curve of local
index \(e\), and each character costs at most \(ae\), by
the log estimates of the interpolation theorem. Consequently
\(U\) gives a nonzero inclusion
\[
                    f^*\omega_Y(10A)\hookrightarrow\omega_X
\]
on the subset curve. Applying the two-curve interpolation
lemma with 10 in place of 6 proves the strict \(9m\) range.
The argument requires the general single fold and does not
extend by this calculation to a packet point stabilizer.

## Reproduction and limits

The checker uses Python and SymPy.

~~~sh
python -B tools/check_e6_all_full_folds.py
~~~

It verifies the angular target enumeration, vector cubic
remainders and spin eliminations with integer and rational
arithmetic. The generic conormal argument, the passage
to actual branch degree and the specialization deduction
are separate mathematical steps. Finiteness of every face
map is essential for reducing the possible leading kernels
to a finite list. No conclusion about uniqueness for all
other highest weights follows from this proof.
