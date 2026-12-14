# Independent checks for the 3875 in E8

I obtain the same ordered torus degree \(9\,778\,560\),
reduced branch degree \(81\,454\,080\), and genus
\(33\,540\,481\) for the smooth completion of the inverse
of a general line as in the [single-fold proof](E8_ALL_3875.md).
The arguments below use a different half-spin witness,
a uniform rank test for all tangent solutions on the
two-distance faces, an elementary classification of the E6
ridge points, and adjunction on the blowup. These are project
deductions. The final section lists the inputs retained from
earlier work.

## 1. A 1+6 half-spin test

The E8 highest weight is \(\lambda=\omega_1\), of squared
length four. On the D7 residual torus use square roots \(z_i\)
of the vector letters and the even half-spin sum
\[
            P=\frac12\left[
                \prod(z_i+z_i^{-1})+\prod(z_i-z_i^{-1})\right].
\]
At \(z_1=1,\ z_2=\cdots=z_7=z\) put
\(x=(z-z^{-1})/(z+z^{-1})\). Choose any root of
\[
               q=1+6(x^2+x^4+x^6+x^8).
\]
It avoids \(0,\pm1\), so the letters exist and \(P\ne0\).
All derivative tensors in this section are logarithmic
and divided by the value of \(P\) **after** differentiation.

The Hessian has diagonal entries one, mixed entries \(x^5\)
meeting position 1 and \(x^2\) between other positions.
Its transverse eigenvalue is \(1-x^2\) on the five-space
of contrasts in the last six positions. Its other block has
determinant \(1+5x^2-6x^{10}=(1-x^2)q\), with kernel
\(v=(-6x^5,1,1,1,1,1,1)\) at the test point. The first
derivative on \(v\) is \(g=6x(1-x^{10})\).
The third tensor contracted with \(v\) has diagonal \(g\)
and corresponding mixed entries
\[
                   b=5x^4(1-x^2),\qquad c=2x+4x^3-6x^9 .
\]
Expansion over the 64 signs verifies these formulas. The
following factors are all coprime to \(q\) over \(\mathbb Q\):
\[
     g,\quad g-c,\quad g(g+5c)-6b^2,\quad
                  36x^{10}g-72x^5b+6(g+5c).
\]
The middle two check invertibility of the contracted tensor,
and the last checks the cubic on the kernel line. This is an
ordinary fold with nonzero normal pairing. Solving
\(D^2P(z)v=0\) for the seven log letters proves dominance
of the normal map on this fold component. The previous
[half-spin result](SPIN_MINUSCULE_MONODROMY.md) supplies
irreducibility, so the normal is general at the generic
residual fold. Working on a finite torus cover does not
affect these ranks or dominance.

## 2. Leading orders

Keep the full notation \(F=D\chi_\lambda\) of the main proof,
suppressing the trace constant. In the leading chart
\(\chi=r^{-4}(1+rP+O(r^2))\) use the radial direction
\(-r\partial_r\). The first Hessian row after stripping
is \((16+O(r),3rDP+O(r^2))\). Thus its kernel vector
with angular limit \(v\) has radial term
\(-3rDP(v)/16+O(r^2)\). The stripped gradient paired with
it has first term \(rDP(v)/4\). The unstripped target
therefore has pole order four and its pairing with the
moving normal has pole order **three**. Both facts are
needed. The [transfer construction](FIRST_LAYER_TRANSFER.md)
gives a dense branch chart by the ordinary fold test.

For a competitor move its order vector into the dominant
chamber. Denote the simple costs by \(p_i\ge0\), the
greatest height by \(h\ge4\) and the transported leading
target by \(w\), of squared length four. The Hessian kills
the common normal by separability over the branch. Growth
\(h>4\) requires a singular face zero, hence an E6 ridge
point by the [face calculation](E8_ALL_SECOND.md). At such
a point the rank is six and there are finitely many
projective Hessians by §4 below. Their kernels cannot
contain the general line in \(\mathbb P(w^\perp)\).

For \(h=4\) divide the normal pairing by the leading
monomial. This gives a polynomial \(L\) in the lowering
letters \(x_i\) of order one, with coefficients bounded
along the arc. Stationarity differentiates **only** the
letters, freezing the moving normal at its parameter
value, and gives
\[
             x_i\partial_i L=a_i L,\qquad
           (a_i)=(4,5,7,10,8,6,4,2).
\]
As all \(a_i\) are positive, \(p_i\le1\). An E7 facet
would need \(p_8=2\). The connected zero-cost component
meeting node 1 otherwise gives a simplex, D5 vector,
E6 minuscule, or a vertex. This follows directly from
the fork at node 4 and the three arm lengths.

At a vertex the gradient line forces the signed vertex
\(\pm\lambda\) before transport. After inversion if needed,
write \(s=p_1>0\). Every nonconstant lowering uses node 1.
For \(i\ne1\) the same stationarity identity then gives
\(p_i+s\le1\). Thus
\[
                \sum_{i\ne1} a_i p_i=4(1-s).
\]
If \(s<1\) the projected first layer is a proper D7
half-spin face. Its gradient and Hessian times \(v\)
must vanish at cost \(s\), and its value vanishes by
homogeneity along a nonzero exposing direction. A D6
half-spin face would require only \(p_8\) positive
among the other costs. It would have \(2p_8=4(1-s)\),
impossible. In D4 or D5 the two product terms of the
half-spin sum must both vanish. Indeed otherwise the
logarithmic derivatives in one free variable of those
two terms differ, contradicting stationary cancellation.
Each product needs at least two zero factors. One product
has exactly two. The corresponding Hessian rows consist
of their common nonzero off-diagonal pair and vanish
elsewhere. This excludes a general normal, including
when the fifth letter varies. Simplex sums cannot have
stationary zeros.

At \(s=1\) the [equal-order comparison](WALL_FOLD_FUNDAMENTAL.md)
requires precisely the residual D7 half-spin input.
Its scalar stabilizer is the group of fourth roots of
unity and there is one general residual critical inverse.
Opposite vertex orders would need a scalar with fourth
power \(-1\). With the same vertex the compatible central
lifts fix the first-layer monomials and therefore the
original E8 point. Ordinary lifting leaves that same
section uniquely.

## 3. A common argument on the remaining faces

Write \(b_i\) for the vertices of a remaining nonvertex
face, \(u_i\) their nonzero monomial values, and
\[
           S=\sum_i u_i,\quad
           w=\sum_i b_i u_i,\quad M=\sum_i b_i b_i^t u_i .
\]
For a simplex the \(b_i\) are linearly independent. The
target fixes the \(u_i\), and the matrix has rank equal
to the number of vertices, at least two. Thus no general
normal is in its kernel.

Now take either D5 vector or E6 minuscule. Center the face
at \(b\), its barycenter, and pass to a finite angular cover
if needed. Let \(f\) be its centered sum in \(d=5,6\)
variables. Its proper faces have no singular torus zeros.
Consequently
\[
                          z\longmapsto (f(z),Df(z))
\]
is finite onto its image. Indeed \([1:f:Df]\) has no
base point on the projective toric compactification,
since a boundary base point would be a singular zero
on a proper face. The pulled back hyperplane bundle is
ample. Its affine chart is exactly the torus as the
origin lies in the interior of the centered polytope.

If \(S\ne0\), the angular condition is \(Df=\tau f\)
with \(\tau\) fixed and rational. In fact \(S=(p,w)/4\)
and the angular slope is the angular part of \(w/S\).
Any positive-dimensional component would give a curve
mapping finitely to this line. On its closure in the
torus the ratio \(f^l/z^{l\tau}\) is constant and nonzero
by differentiation, for \(l\) clearing the denominators.
But a finite curve map onto the line has a point above
the origin. This proves finiteness, including for
nongeneric slopes.

A general normal now forces rank one. From \(Mp=4w\)
this gives \(M=ww^t/S\). Taking traces gives
\(4S=4/S\), so \(S=\pm1\). In either configuration each
distinct vertex pair has inner product 2 or 3, as checked
directly in the doubled Euclidean shell. Thus
\[
                 q_i(X)=\tfrac12((b_i,X)-2)((b_i,X)-3)
\]
interpolates the \(i\)-th vertex indicator. The zeroth,
first and second moment identities give \(u_i/S=q_i(w/S)\).
Each number on the right is a nonnegative integer by
integrality in E8. The nonzero numbers cannot sum to
one, a contradiction.

**Tangent case with a uniform rank improvement.** If
\(S=0\), the angular map has image constrained to a
line \(f=0,\ Df=cw\). The finite map above bounds its
dimension by one. We claim \(\operatorname{rank} M\ge3\)
at **every** such solution. Indeed, \(p^t M p=0\) but
\(Mp=4w\ne0\), giving rank at least two. If the rank
were exactly two, pass to the nondegenerate plane modulo
the radical. The image of \(p\) is isotropic there, so
its orthogonal is its own line. Consequently
\[
                   z^t M z=0\quad\text{for all }z\perp w .
\]

The centered vertices are an irreducible Weyl orbit in
their angular subspace. In D5 their squared norm is one
and their number ten. In E6 their squared norm is \(4/3\)
and their number 27. The uncentered vertices still pair
with \(w\) as the centered ones do, because \(S=0\) puts
\(w\) in the angular span. Scalar averaging therefore gives
\[
    \sum_i (b_i,w)^2=
      \begin{cases}
            10\cdot4/5=8&\text{in D5},\\
            27\cdot(4/3)\cdot4/6=24&\text{in E6}.
      \end{cases}
\]
These integral pairings must include a zero. At any such
\(i\) the same interpolation yields
\[
           2u_i=b_i^t M b_i-5(b_i,w)+6S=0 ,
\]
which is impossible. This proves the claim. The projective
kernel union now has dimension at most \(1+7-3=5\) in
the ambient eight-space. It cannot contain the general
line of \(\mathbb P(w^\perp)\).

These cases exclude every competing critical inverse
over a general point of the chosen branch. The
[end-ray determinant](WALL_DET_END_RAYS.md) gives the
single reduced critical component needed to conclude
birationality onto the entire branch.

## 4. The E6 ridge by three copies of A2

Here is a direct classification of the singular zeros
needed at the ridge, independent of the quotient ideal
used in the [earlier computation](EXCEPTIONAL_DEGREES.md).
On a finite cover take three determinant-one triples
\(x,y,z\). Write \(a=\sum x_i,\ A=\sum x_i^{-1}\) and
similarly \(b,B,c,C\) for \(y,z\). The minuscule character
and the height-one correction from E7, up to monomial
factors, are
\[
         P=aB+bC+cA,\qquad Q=aA+bB+cC-2+abc+ABC .
\]
Indeed in three orthogonal A2 spaces use the three standard
weights in each, of norm squared \(2/3\). Take the 18
A2 roots and the 54 signs \(\pm(u_i,v_j,w_k)\) with a
common sign. This gives the E6 roots. The 27 weights
\(u_i-v_j,\ v_j-w_k,\ w_k-u_i\) give one minuscule
orbit, and \(Q\) is the adjoint plus one. The dual choice
amounts to inversion. The three A2 weight lattices modulo
their root lattices give \((\mathbb Z/3)^3\). The extra
E6 roots add the diagonal class of order three. Hence
the cover of the E6 **root** torus has degree nine.
Dividing the minuscule sum by one of its monomials
makes it a function on that torus, preserving the rank
at singular zeros.

We now solve \(P=DP=0\).

**At least one triple has distinct letters.** Take it
to be \(x\). Then \(a,A\) give local coordinates on its
torus and \(B=c=0\). If \(y\) is also distinct, \(C=a=0\)
and \(z\) has \(c=C=0\), so is distinct too. The same
argument holds starting with \(z\). Otherwise \(y,z\)
must both be repeated but nonscalar. They have \(b,C\ne0\)
since a triple with both traces zero is distinct. This
would give \(P=bC\ne0\). Thus all triples are permutations
of the three cube roots of unity. These \(6^3=216\)
points have \(Q=-2\) and invertible Hessian because
\(a,A,b,B,c,C\) are local coordinates.

**No distinct triple.** Up to permutation write the
triples as
\[
          (u,u,u^{-2}),\quad (v,v,v^{-2}),\quad(w,w,w^{-2}).
\]
Set \(U=u^3,V=v^3,W=w^3,p=uvw\). Call a triple scalar when
its cube parameter is one. For a nonscalar first triple
its derivative condition is \(B+uc=0\) by subtracting
the two unequal letter derivatives. Thus for each
nonscalar triple impose the corresponding equation in
\[
        V+2+p(2+1/W)=0,\quad W+2+p(2+1/U)=0,\quad
                         U+2+p(2+1/V)=0.                       \tag{1}
\]
For a scalar triple its derivative condition is automatic.

* All scalar gives \(P=9(u/v+v/w+w/u)=0\) exactly when
  \(p\ne1\), giving 18 choices.
* Only the first nonscalar gives \(p=-1,\ U=-1\). The
  three summands of \(P\) have absolute values \(3,9,3\).
* If the first two are nonscalar then
  \(W=1,\ V=-2-3p,\ U=-p/(3+2p)\).
  From \(UV=p^3\) we get \(p=1,-1/2,-2\).
  The values of \(P/(v/w)\) are respectively
  \(9,-9/2,9/4\), all nonzero.
* When all are nonscalar, \(U,V,W\) cycle under
  \(M(X)=d-p/X,\ d=-2(1+p)\). A genuine three-cycle
  would give \(M^3=1\) projectively, so
  \(d^2=p\) and the matrix cube is \(-dp\,I\).
  The product of the three denominators is
  \(UVW=p^3=-dp\), hence \(p^3=1\), incompatible with
  \(4(1+p)^2=p\). Therefore \(U=V=W=h\), with
  \(p=\eta h,\ \eta^3=1\). Equation (1) becomes
  \(h+2+\eta(2h+1)=0\). If \(\eta=1\), then \(h=-1\)
  and the three ratios \(u/v,v/w,w/u\) coincide,
  so \(P\ne0\). Otherwise \(h=\eta,\ p=\eta^2\), and
  the ratios are the three different cube roots, so
  \(P=0\). These give \(2\cdot3^2=18\) repeated-parameter
  triples and \(18\cdot3^3=486\) ordered points.

In both surviving cases \(Q=-2\). In the scalar case
the sum \(aA+bB+cC=27\) cancels \(27(p+1/p)\).
In the repeated case it is nine and the other cubic
terms sum to
\(\eta^2(2+\eta^2)^3+\eta(2+\eta)^3=-9\).

At scalar triples the Hessian splits into three invertible
blocks. The first is a nonzero multiple of the A2 metric
with scalar \(uB+c/u=3(u/v+w/u)\), and the other two
are cyclic. At repeated nonscalar triples the three
antisymmetric log directions decouple by the three
transpositions. The first has second derivative
\(2(uB+c/u)=2c(1-u^3)/u\ne0\), and cyclically for the
others. On the symmetric three-space the Hessian is
the Jacobian of (1) times invertible diagonal factors
since the first log derivative is
\(2(u-u^{-2})(B+uc)\). Its first row on logarithmic
increments \(\xi,\upsilon,\zeta\) is, up to a unit,
\[
        3\eta(\upsilon-\zeta)
             +\eta^2(2+\eta^{-1})(\xi+\upsilon+\zeta).
\]
The cyclic matrix is invertible on the sum-zero plane and
the common line. Thus all the zeros have full-rank Hessian.

This proves the count \((216+18+486)/9=80\) on the ridge
torus with the required nonzero correction at every point.

## 5. Intersections after blowing up the base points

Use the [volume and face count](E8_ALL_SECOND.md), verified
separately in the [second-degree audit](E8_ALL_SECOND_REVIEW.md).
The 240 E7 facets of height two and 17,280 A7 facets of
height five give volume \(10\,316\,160\). The E7 adjoint
has no singular torus zero. The only base points therefore
lie on the E6 ridges, numbering
\[
                        R=(240\cdot56/2)\,80=537\,600 .
\]
At a ridge the primitive normals
\(\omega_8^\vee,\omega_7^\vee-\omega_8^\vee\) extend
to a lattice basis. In the smooth chart
\(\chi=(st)^{-2}(P+sA+tB+\cdots)\) the corrections are
units by §4. The two radial equations have normal block
of determinant \(-3AB\) and zero angular derivative.
Together with the angular Hessian this gives a regular
parameter system of eight cleared gradients. The affine
target enters with factor \((st)^2\). Consequently at
every finite target the boundary point is an isolated
simple solution of the cleared equations. In a neighborhood
of that point the implicit solution as the target varies
is the constant boundary section. There is no escaping
inverse at a finite value. The torus map is proper by the
projective graph criterion and finite by affineness.

Blow up the \(R\) reduced base points of this linear
system on the projective toric variety. Write \(L\) for
the pulled-back polytope bundle and \(E\) for the total
exceptional divisor. The induced morphism to
\(\mathbb P^8\) has hyperplane bundle \(H=L-E\), and each
exceptional divisor maps isomorphically onto the target
hyperplane at infinity by the independent linear parts.
Thus \(H^8=L^8-R=9\,778\,560\) and \(E H^7=R\).

The cleared Jacobian has order two at every blown-up point.
The angular block is invertible, the mixed blocks vanish
there, and the linear radial block is
\[
              sA(1,2)^t(1,2)+tB(2,1)^t(2,1).
\]
Its determinant is \(9ABst\). Higher terms and the
mixed-block Schur correction cannot alter this quadratic
term. The original Jacobian section has no facet component
by positivity of the vertex second moment at the identity.
Its strict transform therefore has class \(8L-2E\).
As its image is birational by §§1–3, the branch degree is
\[
                      (8H+6E)H^7=81\,454\,080 .
\]

Let \(C\) be the smooth inverse curve of a general projective
line. The line avoids images of all the lower-dimensional
strata, including the singular locus, and the system is
base point free after the blowup. Bertini irreducibility
applies successively since the morphism to the current
linear subspace has image of dimension at least two until
the last step. The simple facet and exceptional intersections
give one branch at each point at infinity. The strict
transforms of the A7 facets meet \(C\) in
\(n_5=17\,280\) points. Each E7 facet contributes its
normalized volume minus the number of base points on it,
by restriction of \(H\) to that facet. This gives
\(n_2=240(21\,312-56\cdot80)=4\,039\,680\).
Each base point lay on two facets, so the strict
transforms of the facets have the old pole orders five
and two, whereas the exceptional pole order is
\(2+2-1=3\).

Finally the toric canonical divisor is minus the sum of
the boundary divisors by the logarithmic volume, and
blowing up a smooth point adds seven times its exceptional
divisor to the pullback of the canonical class. Thus along
the smooth neighborhood of \(C\) the canonical class is
minus the strict facet sum plus \(5E\). Adjunction gives
\[
       2g(C)-2=7H^8+5R-n_2-n_5=67\,080\,960 .
\]
This agrees with Riemann–Hurwitz at all finite folds and
the three orders at infinity. These intersection
calculations require smooth charts along \(C\), without
assuming smoothness of the entire toric compactification.

## 6. Reproduction and scope

~~~sh
python -B tools/check_e8_all_3875_review.py
~~~

The [independent checker](tools/check_e8_all_3875_review.py)
builds the doubled Euclidean shell of squared length four,
checks the two moment inequalities, reconstructs the
A2-cubed root model, verifies the repeated-letter identities,
and tests all 720 lifts at a prime containing ninth roots
of unity. The count and nonsingularity in characteristic
zero follow from §4. A separate exact calculation uses
the 64 spin signs to check the 1+6 normal witness. The
last part compares adjunction with the ramification count.

This review uses the earlier E7 facet test, the toric
intersection conventions, the irreducibility of the
determinant and the D7 half-spin comparison. It concerns
the ordered torus map for this single highest weight.
It does not infer simple branching for unrelated weights
from their symmetric monodromy groups.
