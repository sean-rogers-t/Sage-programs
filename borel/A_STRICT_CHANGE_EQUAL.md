# Excluding a pin exactly at the largest angular order

These are project deductions under the [adjusted hypotheses](A_STRICT_CONTACT_ADJUSTED.md)
for \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\).
We use the actual trace-normalized type A character and the
effective torus of [the strict comparison](A_STRICT_SECOND_SESSION.md).
All letter displacements may be taken in \(n\) independent variables,
by common translation invariance. Unless indicated, weights are in
the vector-letter basis and have pairwise distinct entries with
at most one zero.

**Theorem.** In a competing real family one cannot have
\[
                         p=C\ge\rho .
\]
Here \(p\) is the largest pin order and \(C\) the largest
elementary order of the angular velocities with the radial
parameter held fixed. This argument makes no assumption on
how many letters coincide to that order.

## 1. The angular family and a linear space at infinity

Suppose \(p=C\ge\rho\). The [bounded-gradient scale](A_STRICT_CHANGE_SCALE.md)
is \(C\). Put
\[
  F(X)=\operatorname{res}\epsilon^{-C}
           (g(\epsilon^C X)-g(0)),\qquad
  L(X)=\lambda\cdot X,\qquad K=\{L=0\}.
\]
The linear part is \(L\) and \(F\) has degree \(d\ge2\)
with top part \(H\). It is invariant under the affine
reflections in the maximal pin walls
\[
 x_i-x_j+\delta_{ij}=0,\qquad
       \delta_{ij}=\operatorname{res}
                    \epsilon^{-C}\log(s_i/s_j)
\]
where \(x_i=X_i\). By the radial equation and scaling,
\[
  \Delta F+2\sum_{\alpha=ij}
       \frac{\partial_iF-\partial_jF}{x_i-x_j+\delta_{ij}}=0,
                                                        \tag{1}
\]
summing once over maximal pins. Indeed only these roots
contribute to the scaled drift, the scalar eigenvalue term
vanishes, and interchanging the two letters acts by the
stated affine reflection at bounded displacement. Equivalently
\(\Omega H\) is ordinarily harmonic for
\(\Omega=\prod_{\alpha=ij}(x_i-x_j)\), because the product of
the Vandermondes on the maximal pin clusters is harmonic.
Its Laplacian would be alternating in each cluster of degree
less than their minimum total alternating degree.
Thus \(H\) cannot vanish identically on any maximal pin
hyperplane \(x_i=x_j\). Otherwise \(\Omega H\) would have
that real hyperplane as a repeated factor, impossible also
directly by taking the lowest power of its normal variable
in the harmonic equation.

Let \(U\) be the angular residue span in the sum-zero space.
By symmetry in (1) of the scale proof it is perpendicular
to \(\lambda\). The reduced displacements from the angular
family at scale \(C\), including translations in the slower
angular directions and in the common-letter direction, satisfy
\[
                         L(X)=0,\qquad \nabla F(X)=\lambda .
                                                        \tag{2}
\]
For precision, the derivations \(\epsilon^{C-C_i}D_i\)
preserve order, keep \(\epsilon\) fixed and move the log
point by \(O(\epsilon^C)\). Their flows have reduced scaled
displacements of rank \(n-3\) by the independent normalized
residues. The reduced velocity pairing with \(\lambda\)
vanishes as an identity in the angular parameters, hence
throughout the flows. The leading actual gradient is fixed.
Common translation raises this rank to \(n-2\).
All statements apply to formal series over the algebraic
closure of the angular coefficient field.

The closure \(S\) of these displacements misses every
affine pin wall, since its gradient would have to annihilate
the corresponding root there. Thus \(S\) is a proper
irreducible hypersurface in \(K\), by (2), the rank and
the independence of the pin root and \(\lambda\).
Let \(P\) be its irreducible equation in \(K\). Restricted
to any affine pin wall in \(K\), \(P\) is a nonzero
constant, since it has no zero over the algebraic closure
there. Hence the top part of \(P\) on \(K\) is divisible by
every \(x_i-x_j\) for a maximal pin. By (2) and taking
highest degrees, at each such pin \(ab\) the subspace
\[
                        B_{ab}=\{L=0,\ x_a=x_b\}
\]
satisfies \(H=\nabla H=0\). This conclusion also holds where
a highest-degree restriction to \(K\) vanishes identically.

Fix one maximal pin \(ab\), and put
\[
        R=H|_{x_a=x_b=0},\qquad
        L'=\sum_{i\ne a,b}\lambda_i x_i .
\]
By common translation and the preceding facts,
\[
                           R\ne0,\qquad (L')^2\mid R.         \tag{3}
\]

If the leading Hessian of \(F\) at the original center has
rank at most one (including zero), then
\[
                            (L')^3\mid R .                    \tag{4}
\]
Indeed the rank bound persists on \(S\) since the Hessian is
the reduction of the scaled actual Hessian on the same
fixed-radial family. The \(2\)-rowed minors pass to the top
part along \(B_{ab}\) by taking leading degrees as before.
Thus \(H''\) has rank at most one on \(B_{ab}\). At a general
real point of this linear space all other pin differences
are nonzero, since no other root lies in the span of
\(e_a-e_b,\lambda\). In the highest-degree version of (1)
the other drift terms vanish by \(\nabla H=0\) there.
For \(e=(e_a-e_b)/\sqrt2\) the remaining equation is
\[
                         \operatorname{tr}H''+2H''[e,e]=0
\]
by reflection symmetry. A nonzero rank-one real symmetric
matrix cannot have this weighted trace. Thus \(H''=0\) on
this space, proving (4).

## 2. Two restrictions at a pin

Write \(\gamma=\nu g(0)\). If \(\gamma\ge C\), the initial
scalar times the reduced denominator is, up to scalar, the
initial Weyl numerator. Thus its top part \(\Omega H\)
has the [nilpotent determinant row grades](A_STRICT_CONTACT_STATIONARY.md),
§5, by the [alternant lattice lemma](A_STRICT_ALTERNATE_ALTERNANT.md).
Fixing all exponents except two therefore leaves at most two
monomials. Take
\[
           Q=\left.\partial_a(\Omega H)\right|_{x_a=x_b=0}.
\]
It is a nonzero multiple of \(R\) by a polynomial, since
no other factor of \(\Omega\) vanishes identically on the
slice. Fix two remaining active slots \(i,j\), meaning both
entries of \(\lambda\) are nonzero. Take the least total
degree in all variables of \(Q\) other than \(i,j\). Each
nonzero binary coefficient at that degree is divisible by
\((\lambda_i x_i+\lambda_j x_j)^2\) by (3), contradicting
the two-monomial property. Indeed a binary form with at most
two monomials has no repeated nonzero ratio root.

Consequently \(\gamma<C\). We use the [pair identities](A_STRICT_CHANGE_PAIR.md)
at scale \(C\) with \(\delta=C-\gamma>0\). For a second
maximal pin \(ij\) disjoint from \(ab\), the last of (3)
in that proof gives
\[
                 \partial_i^2\partial_j^2
                      ((x_i-x_j)R)=0.                        \tag{5}
\]
Here we took highest degrees and then set \(x_a=x_b=0\).
Thus in every term of \((x_i-x_j)R\), at least one
of the two exponents is at most one. However \(R\) is
symmetric in \(i,j\). It is divisible by both
\((L')^2\) and its transposition. These distinct linear
forms are relatively prime, since some other remaining entry
is nonzero and \(\lambda_i\ne\lambda_j\). Taking least
total degree outside \(i,j\) as before, a nonzero binary
coefficient in (5)'s polynomial must be divisible by
\[
      (\lambda_i x_i+\lambda_j x_j)^2
      (\lambda_j x_i+\lambda_i x_j)^2.
\]
With an omitted entry this requires both exponents at
least two. Otherwise it supplies four roots with multiplicity
on a common real half-axis, also when they coincide.
A polynomial with at most four monomials cannot have
that many roots on the same half-axis, by Descartes' rule
after changing sign if needed. This proves there are no
disjoint maximal pins. In particular the remaining slots
after deleting \(a,b\) have **no maximal pin pair**.
There may still be a third letter in the cluster of \(a,b\).

## 3. The three-slot orientation

In this section assume \(d\ge3\). For two remaining slots
call \(ij\) crossing if \(2u_{ij}\ge\delta\), and low
otherwise. The reference orders \(u_{ij}\) in the
[pair argument](A_STRICT_CHANGE_PAIR.md) are all strictly
positive among these slots. Low pairs form disjoint cliques
by the ultrametric property. For a polynomial \(Q\) and slots
\(i,j\), use
\[
     \mathcal M_{ij}(Q)=Q\,\partial_{ij}Q
                             -(\partial_i Q)(\partial_j Q).
\]
The highest total degrees in (3) of the pair proof give
\[
 \begin{cases}
      \mathcal M_{ij}(H_{ij})=0 & ij\text{ crossing},\\
      H_{iijj}=0            & ij\text{ low}.
 \end{cases}                                                 \tag{6}
\]
In particular a crossing threshold constant disappears
since \(d>2\).

Suppose \(ik,jk\) are crossing and \(H_{ijk}\ne0\), for
three distinct remaining indices. Then either
\[
            \mathcal M_{ik}(H_{jk})=
            \mathcal M_{ij}(H_{ik})=0                         \tag{7}
\]
or the two corresponding equations interchanging \(i,j\).
We verify the orientation. At a generic displacement the
two numerator pair products on \(ik,jk\) have order exactly
\(\delta\), since their leading discrepancies are nonconstant
by \(H_{ijk}\ne0\). The two oriented triangles have sum
of order exactly \(\delta\), by the squarefree third
log derivative, with the reference terms canceling.
Their product has order strictly above \(2\delta\)
because the third pair has positive cost. Thus just one
orientation has order \(\delta\), the other strictly higher.

Write \(B_{ij}\) for the numerator evaluation matrix entries
and \(T_{ijk}=B_{ij}B_{jk}B_{ki}\) as in
[the pin calculation](A_STRICT_CHANGE_PIN.md). Suppose
\(T_{ijk}\) has order \(\delta\).
For a crossing arrow \(v\to w\) of this cycle and its
third vertex \(l\), we have
\[
       \partial_l\log B_{vw}
             =-T_{vlw}/(B_{vw}B_{wv})=o(1).
\]
The other entry \(B_{wv}\) has by Cramer's rule numerator
independent of \(x_w\). Therefore
\(\partial_w\partial_l\log B_{wv}=B_{wl}B_{lw}=o(1)\).
Taking the logarithmic derivative of the pair product,
its leading coefficient has zero mixed log derivative
in \(w,l\). Clearing denominators and taking highest
degrees gives
\(\mathcal M_{wl}(H_{vw})=0\).
For the two arrows \(j\to k,\ k\to i\) this gives (7).
This proof uses no distinctness among the growth orders
within one low clique.

In particular on any three-variable specialization
\(x_i,x_j,x_k\) setting the others to zero, the identities
(6)–(7) persist. A nonzero homogeneous polynomial \(Q\) on
those three variables with
\(\mathcal M_{ij}(Q)=\mathcal M_{ik}(Q)=0\)
has a fixed exponent of \(x_i\). Indeed
\(\partial_i Q/Q\) depends only on \(x_i\). By homogeneity
it is a constant times \(1/x_i\), proving the assertion
term by term. The same argument on two variables uses
just one identity.

## 4. Omission and pure powers

If among the remaining letters one is omitted, say
\(\lambda_h=0\), we claim that \(R|_{x_h=0}\ne0\).
Suppose the contrary and take the leading term at \(x_h=0\),
\[
                    R=x_h^m R_*+\cdots,\qquad m>0 .
\]
Then \((L')^2\mid R_*\), and \(w_h=w_a\).
To justify the latter, \(H\) is killed by the growth
direction \(w\), by differentiating the scaled gradient
in direction \(\dot{\log s}\). This derivative equals
\(\epsilon^C\) times a valuation-preserving radial
derivative with scalar and Euler corrections, so it reduces
to zero. Thus the directional derivative of \(F\) in that
direction is constant, and \(\partial_w H=0\).
Since \(w_a=w_b\), translation invariance gives the direction
\((w_i-w_a)_{i\ne a,b}\) on \(R\). Its action on \(x_h^m\)
at order \(m-1\) forces \(w_h=w_a\).
There must be at least two active remaining letters \(i,j\)
of different growth from \(a\), since \(w\) is nonconstant
and \(\lambda(w)=0\). Both \(ih,jh\) are crossing.

Write \(R_*=(L')^e R_0\) with \(e\ge2\) and \(L'\nmid R_0\).
Then \(\partial_iR_*,\partial_jR_*\) have order \(e-1\)
along \(L'=0\), and \(\partial_{ij}R_*\) has order \(e-2\).
Thus \(H_{ijh}\ne0\). Apply (7) with \(k=h\).
One of \(\mathcal M_{ij}(H_{ih}),\mathcal M_{ij}(H_{jh})\)
vanishes. Restrict to \(x_a=x_b=0\) and extract the
lowest possible order \(2m-2\) in \(x_h\). This says
one of
\[
             \mathcal M_{ij}(\partial_i R_*),\qquad
             \mathcal M_{ij}(\partial_j R_*)
\]
vanishes, impossible. Each logarithmic mixed derivative
has a double pole with coefficient
\(-(e-1)\lambda_i\lambda_j\) on \(L'=0\).
This proves the claim.

Now discard the omitted slot if present by setting it to
zero. Continue to write \(R\) for the resulting nonzero
homogeneous polynomial on the active remaining slots.
There are at least \(n-3\) of them, and (3), (6) and
the applicable (7) still hold.

Some pure power must occur. Otherwise take a nonzero
monomial of smallest support and set all other slots
to zero. Every surviving monomial uses every slot of
that support. For two slots \(i,j\) there, take terms
of minimum total degree outside \(i,j\), with these
other variables as coefficients. The resulting binary
form \(Q\) is divisible by
\((\lambda_i x_i+\lambda_j x_j)^2\), and every term
is mixed. If the pair is low there are at most two
possible mixed terms by (6). If it crosses then
\(\mathcal M_{ij}(Q_{ij})=0\), by taking lowest exterior
orders in (6). Over the field of the other variables,
\(Q_{ij}\) is a nonzero homogeneous binary form with a
fixed exponent of \(x_i\), so only one term is possible
in \(Q\). Both bounds contradict the repeated factor.

The active remaining slots cannot all form one low
clique. At a slot with a pure power the
[one-letter estimate](A_STRICT_ALTERNATE_BINARY.md), (5),
would bound \(d\le2\), since the clique would have size
at least \(n-3\) and a different growth exists.
Explicitly at a sufficiently small positive displacement
exponent \(b_0\), the degree \(d\) coefficient has order
\((1-d)C+d b_0<0\), strictly earlier than all lower
coefficients by the scale-\(C\) bounds. Hence the
one-letter initial polynomial would have degree at
least \(d\).

Any crossing pair whose binary restriction contains a
pure power must have both pure powers and exactly one
mixed monomial. By (6) its mixed derivative has at most
one term, while (3) requires at least three terms.
The crossing graph is connected since it is complete
multipartite on at least two low cliques. Thus **all**
pure powers occur.

## 5. The restriction to three active letters

Suppose \(d\ge4\). Choose three active remaining slots
\(i,j,k\) with \(ik,jk\) crossing. Such a choice exists
by the clique description and the number of slots.
Set all other variables equal to zero. Rescale by writing
\(x=\lambda_i x_i,\ y=\lambda_j x_j,\ z=\lambda_k x_k\).
Write \(Q(x,y,z)\) for the resulting homogeneous polynomial
of degree \(d\). It is divisible by \((x+y+z)^2\).
Consequently on \(x+y+z=0\),
\[
                      Q_{xy}=Q_{xz}=Q_{yz}.                  \tag{8}
\]
The coefficients of \(x^d,y^d,z^d\), denoted \(u,v,w_0\),
are nonzero. Each pair \(xz,yz\) has exactly one mixed
monomial supported on that pair.

If no term uses all three variables, \(Q_{xz},Q_{yz}\)
are monomials. Their equality on the plane forces both
to be multiples of \(z^{d-2}\), since \(x,y,z\) restrict
to distinct linear factors there. But \(Q_{xy}\) is
either a single monomial, if \(ij\) crosses, or a linear
combination of \(x^{d-2},y^{d-2}\), if \(ij\) is low.
Neither can equal a nonzero multiple of
\((-x-y)^{d-2}\) for \(d\ge4\).

If a term uses all three variables, apply (7), interchanging
\(i,j\) if necessary. Then \(Q_{xz}\) has fixed exponent
of \(x\) by (6) and (7). Also \(Q_{yz}\) has fixed exponent
of \(z\). Thus there is exactly one three-variable term
and the relevant terms are
\[
              A x^a z^{d-a},\qquad
              B y^{d-c}z^c,\qquad
              D x^a y^b z^c,
      \qquad a,b,c\ge1,\quad a+b+c=d,\quad ABD\ne0 .
\]
Compare \(Q_{xz}=Q_{yz}\) at \(x=0,\ y=-z\ne0\).
If \(a\ge2\), the left hand side vanishes and the term
with \(B\) gives a nonzero right hand side. Thus \(a=1\).
Similarly if \(b\ge2\), the right hand side vanishes
at \(y=0,\ x=-z\ne0\) and the term with \(A\) gives
a nonzero left hand side. Hence \(b=1,\ c=d-2\ge2\).

Now \(Q_{xz},Q_{yz}\) both vanish at \((1,-1,0)\).
If \(ij\) crosses, \(Q_{xy}\) there is nonzero by the
unique mixed term of that pair. Otherwise the mixed
terms on \(z=0\) have the form \(C x^{d-1}y+D'xy^{d-1}\).
Equation (8) yields \(C+(-1)^{d-2}D'=0\).
The equality \(Q(1,-1,0)=0\) then gives
\(u+(-1)^d v=0\).

For a binary polynomial
\(r x^d+s x^e z^{d-e}+t z^d\) divisible by \((x+z)^2\),
evaluation and first differentiation at \((1,-1)\)
give \(t/r=(-1)^d(d-e)/e\) if \(r\ne0\).
Applying this to the two crossing pairs yields
\[
       \frac{w_0}{u}=(-1)^d(d-1),\qquad
       \frac{w_0}{v}=(-1)^d\frac{d-2}{2}.
\]
Thus \(v/u=2(d-1)/(d-2)>1\), contradicting the equality
at \((1,-1,0)\). This excludes all \(d\ge4\).

## 6. Quadratic and cubic responses

These last degrees can be handled without the determinant
identities. First suppose the scaled Hessian at the center
has rank at most one. By (4), \(d=2\) is impossible and
\(d=3\) requires \(R\) to be a nonzero multiple of
\((L')^3\). The proof above also excludes this special
cubic. Indeed it has a nonzero pure power on every active
slot, so some active pair crosses by the one-letter bound.
That pair would contain two mixed monomials, contrary to
(6).

Thus \(F''(0)\) has rank two. It has rank at most two
since it kills \(U\), and rank two implies \(v\in U\)
by the exact conormal equation. In particular \(S\)
cannot be linear. If it were, it would be a hyperplane
through zero in \(K\) missing the affine pin wall.
It would be parallel to the wall in \(K\), forcing
\(\alpha(v)=0\) for that pin, contrary to genericity.
Hence \(\deg P\ge2\).

By (2), \(P^2\) divides \(F|_K\). Therefore \(F|_K=0\)
for \(d\le3\). Write \(F=L(1+Q_*)\).
On \(K\), \(Q_*\) vanishes on \(S\) and cannot vanish
identically, since then the whole of \(K\) would have
gradient \(\lambda\), including at the pin wall. Thus
\(Q_*|_K\) is a nonzero multiple of \(P\), of degree two.
This is a smooth affine quadric. Indeed restriction to
one affine pin wall gives \(Q_*=-1\) there by reflection
and the nonzero root pairing. Thus on \(K\)
\[
             Q_*=(x_a-x_b+\delta_{ab})\,M(X)-1
\]
for an affine linear function \(M\). Its linear part
must be independent of the pin difference, since otherwise
the quadratic would split over the algebraic closure.
This gives smoothness on the entire level.

For clarity, the final geometric input is the
[smooth-quadric argument](A_STRICT_CONTACT_QUADRIC.md)
from “A smooth level and two eliminations” onward. We
check its hypotheses here. Let \(l\) count angular
orders equal to \(C\), let \(T\) span the slower angular
residues in the sum-zero space, and work in \(T^\perp\)
there. Its intersection \(W\) with \(K\) has dimension
\(l+1\). Differentiating the scaled gradient along a
slower normalized column shows \(F\) is independent of
\(T\), since its linear part kills \(T\). The equation
\(Q=Q_*|_W=0\) is still irreducible and smooth by this
independence and common translation.

Project the fast angular motions to \(T^\perp\) by
correcting with the slower columns at fixed \(\epsilon\),
as in §1 of [the angular quadric proof](A_STRICT_ANGULAR_QUADRIC.md).
The correction coefficients have orders at least \(C-C_i\)
on the slower \(D_i\). The reduced displacement fills
the smooth quadric in \(W\), by rank \(l\), and the
projected first output has rank \(l\) in a translate of
\(W\). The latter uses the symmetric Hessian pairings
of slow with fast columns, of relative order \(C-C_i\).
The generic projection of the moving marked normal to
\(W\) is nonzero by strict curvature. Use the normalized
potential
\[
          \epsilon^{-C}(g(\epsilon^C X)-g(0))-L(X)
\]
on \(T^\perp\), whose gradient on the family is the
projected first output at order \(\epsilon\).
Its leading term is \(L Q_*\). The two directions given
by a coordinate \(L\) and an affine transversal with
\(dQ\) equal to one have mixed Hessian entry one and
second transversal entry zero on the quadric. Such a
polynomial transversal exists on this smooth level.
The first diagonal entry need not vanish. The determinant
is still \(-1\), and the tangent mixed entries vanish.
Thus the two implicit lifts and extraction of the
order-one critical value in the cited proof work with
\(\eta=1\), producing its equation (4). The leading
conormal equation gives \(dQ(v'_W)=0\), which gives
its equation (5). The constant-direction or bordered-
determinant argument there now excludes the smooth
quadric. In the present case the affine product form
also gives a constant tangent direction when
\(\dim W>2\), and a rational smooth conic when
\(\dim W=2\). This concludes the proof.

The use of a maximal wall at exactly this scale is
substantive. For \(p<C\) the angular family need not
avoid an affine pin wall at that scale, and the passage
to (3) is unavailable without a new argument.

## Exact independent controls

Run the [integer and polynomial checks](tools/check_a_strict_change_equal.py)
from this directory with

    python -B tools/check_a_strict_change_equal.py

For three independent nonlinear columns they differentiate the
two-column identity and the oriented triangle product directly,
checking all six orderings. Separately they reduce the columns
of the plane jets of every allowed three-letter support in
degrees 4 through 16, permitting any single mixed exponent
on a crossing \(xy\) and both boundary exponents on a low
\(xy\). All 1,235 low and 14,391 crossing supports are
independent over the rationals. Allowing the extra terms
needed by \(x^2(x+y+z)^2\) gives a dependence as a negative
control. These are finite checks on the formulas. The
uniform degree exclusion is §5.
