# All three-label E directions

**Extension.** The [four-label proof](WALL_FIELD_FOUR.md) also
covers four nodes containing at least two diagram ends. It uses
the transport lemma in §10 here.

## Theorem

Take any three nodes in E6, E7 or E8. Allow arbitrary nonnegative
integral Dynkin labels there and fixed bounds on the remaining
labels. Outside an unspecified finite set the individual and joint
Springer–Cayley groups are exactly the ones in the
[large E theorem](PRIMITIVITY_SUFFICES_E.md), on genuine inverse
points, with the same central and joint norm conditions. Equivalently
one can fix a bound on the fourth largest label. The proof also
adds every dominant direction supported on three nodes to the
[specialization theorem](WALL_FIELD_SPARSE.md).

This is a project deduction for review. The literature inputs and
passage from phase determinants to monodromy are as in
[the three-label proof](WALL_FIELD_THREE.md), abbreviated **III**.
That note proves the result if one of the nodes is an end. We treat
the remaining 1, 4 and 10 supports respectively. The new difficulty
is real reducibility on the path face. Some exact factors remain
even after the mirror degenerations. We show that they cannot
stay separate on adding the third active node.

## 1. A common kernel on a path

Use III §§1–3 throughout, in particular its arbitrary dominant
background, weight-lattice phase torus, derivatives in the first
torus alone, indexing \(P,Q,R\) of the two poles and the returning
regular terms, its mirror coordinate \(h\), its scaled pole matrices
\(M_v\), and its projected moments
\(\gamma_v,E_v,L_v=E_v+\gamma_v\gamma_v^t\).
We prove all three polynomial claims of III §1.

Each support admits the following choice, specified exactly by the
[checker](tools/check_wall_field_interior.py). Take one pair \(i,j\)
on a path avoiding the third node \(k\). This last node has an
inactive tail cut off by deleting it, of length one except at E8
support \(4,5,6\) (Bourbaki), where \(k=6\) has tail \(7,8\).
The path reflections fix the tail simple roots. Let \(W_0\) be the
space varying just the log simple-root coordinates of \(k\) and
its tail. It is tangent to the chosen mirror. Write
\(t=\dim W_0,\ m=t-1\).

For every path vertex \(v\), the restriction of \(D\log f_v\)
to \(W_0\) is the same covector \(c\). Indeed the tail alternant
factors out of the alternating numerator over the inactive Levi
stabilizer and every other exponent change is a combination of
simple roots outside \(W_0\). Equivalently average first over the
other inactive components and use commutation with the tail.
Consequently the columns of \(D^2\log f_v\) on \(W_0\) are also
common. These statements persist on taking leading mirror terms
and rescaling inputs after differentiation.

Put \(V=\ker(c|W_0)\), generically of dimension \(m\), and let
\(\Phi=\sum f_v U^v\) be the path polynomial. On \(V\) its
Hessian has columns divisible by \(\Phi\), since the log-gradient
square terms kill \(V\). Write \(G\) for the common log Hessian
restricted to \(V\times V\). It follows that
\[
            \det D^2\Phi=\Phi^m J .
\]
Our first step proves that \(\Phi\) and \(J\) are irreducible up
to Laurent units over the coefficient field \(\mathbb C(x)\).

## 2. The two-pole pencil

Every nonpoint path summand reaches the chord by the width argument
of III §2. For the scalar the chord is \(1+u\) with
\(u=(A_Q/A_P)z^d\), irreducible by exactly that section's unit
multiplicity test. Thus \(\Phi\) is irreducible. On the mirror put
\[
 l(w)=(c(w),w),\qquad C=D_P|_{W_0}+cc^t .
\]
Here \(D_v\) denotes the log Hessian of the mirror coefficient as
in III. For both poles \(M_v l(w)=(c(w),D_vw)\), so the form on
this common plane is \(C\). A returning regular matrix has zero
normal row and tangent block \(D_R+g_Rg_R^t\). Its form there
is again \(C\). Generically \(C,G\) are invertible by the real
positive limiting matrices. The chord of \(J\) is therefore
\[
 (1+u)K(u),\qquad K(u)=\det(M_P+uM_Q)/(1+u)^t.
\]

We claim \(K\) is irreducible even after the power substitution.
Use \(x'=\exp(\epsilon y)\) along the mirror, with its tangent
inputs scaled by \(\epsilon\). Thus \(D_v=E_v+O(\epsilon^2)\)
and \(g_v=\gamma_v+\epsilon t_v+O(\epsilon^2)\), with
\(T=t_P-t_Q\) as in III. Delete the \(W_0\) coordinates using a
subscript \(0\) and put \(B=(E_P-E_Q)_0,\ Y=y_0\). At the limit
the Euler vector \(e=(1,-y/N)\) has common image \((b,0)\)
where \(N\) is the original root list length and \(b=(N+1)/N\).
In particular the limit of \(K\) is proportional to
\[
               (1+u)\det(L_P+uL_Q)/(1+u)^t .
\]
The last quotient is geometrically irreducible of degree
\(r-1-t\ge3\), with the same simple zero and nonvanishing cubic
tests as in III. We detail all new finite tests in §8.

To rule out separation of the linear factor use the projected
Euler vector as in III §7. There is a test point with
\(B,C,L_P,L_Q\) invertible,
\[
                    b\, c^t C^{-1}c=1,\qquad T(y)\ne0
\]
at the limit. At \(u=-1\) the full difference kernel is exactly
\(l(W_0)+\langle e\rangle\). Indeed completing the normal square
by the mean gradient on the difference gives on the remaining
coordinates the matrix
\[
       \begin{pmatrix}0&-d_*^t\\-d_*& B_*\end{pmatrix},
 \quad d_*=(g_P-g_Q)_0=-BY+\epsilon T_0+O(\epsilon^2),
 \quad B_*=(D_P-D_Q)_0=B+O(\epsilon^2).
\]
The other \(t\) coordinates are zero rows and columns. The
identity \(Y^t B Y=0\) follows by counting projected poles.
In the complement orthogonal to \(l(W_0)\) under \(M_P\), the
projection of \(e\) spans the limiting kernel and has norm
\(b-b^2c^t C^{-1}c=0\). Hence \(\partial_u K=0\) there.
The \(\epsilon\)-derivative is nonzero. Contract on \(e\), since
the subtracted directions persist in the difference kernel, to
get \(2T(y)/N^2\). Normality now rules out a series root reducing
to \(-1\) as in III §3. More explicitly a separation would give
such a root over the Laurent series field by integral reduction.
Every coefficient is regular at the chosen point, by integral
closedness of the local power series ring where the leading
coefficient of \(K\) is a unit. Differentiation contradicts the
two derivative tests. The simple zero at \(u=0\) and lifting
argument of III §3 give irreducibility after powering.

## 3. A second-order coefficient from returning regular terms

We need the following calculation twice. Use the weighted mirror
limit (1) of III, with \(H\) its independent returning parameter,
\(a_R=U^{R-P} A_R/A_P\), and scalar coordinate
\[
                  \delta=1+u+H\sum_R a_R .
\]
This is a local coordinate near every nonzero root on \(H=0\).
Take small nonzero \(\epsilon\) and a point with \(B\) invertible
and \(T(y)\ne0\) in the limit. The displayed bordered matrix
is invertible since
\(d_*^t B_*^{-1}d_*=-2\epsilon T(y)+O(\epsilon^2)\).
Thus at \(\delta=H=0\) the kernel is just \(l(W_0)\).

Along \(\delta=0\) the perturbation kills \(l(V)\) exactly. On
\(l(w)\) its linear coefficient is
\[
                  c(w)\sum_R a_R(-1,g_R)
\]
by subtracting \(M_Q\) from each returning matrix. The restriction
to two vectors in \(l(W_0)\) vanishes identically on \(\delta=0\).
Consequently the second-order Schur correction there is \(-cc^t\)
times the contraction of the displayed sum against the inverse
difference on any complement. We claim this contraction can be
made nonzero in both applications.

For one summand set \(L=(g_R-(g_P+g_Q)/2)_0\). Its contraction
without the scalar coefficient is
\[
 L^tB_*^{-1}L-
 \frac{(1-d_*^tB_*^{-1}L)^2}{d_*^tB_*^{-1}d_*}.
 \tag{1}
\]
This is direct bordered inversion in the same mean-gradient shear.
The second term is \(O(\epsilon)\) because at the limit
\(L(Y)=-1\), by counting roots. For an adjacent pair take the
mixed contraction by polarization. A nonzero leading mixed term,
checked below, suffices for some choice of \(z\) over \(u=-1\).
Indeed the ratio of the two regular coefficients runs through a
coset of roots of unity of order at least two (III §2). A quadratic
with nonzero middle coefficient cannot vanish at all these ratios,
even for an opposite pair. With just one regular term we also
test the leading contraction, except in the two cases below.

### The two vanishing leading contractions

In E8 with support \(3,4,6\) or \(4,6,7\), put
\(H_0=(\gamma_R-\gamma_P)_0,\ X=B^{-1}H_0\),
\(V_1=(t_R-t_P)_0\). Here the differences of the projected lists
\(P-R,\ Q-R\), cancelling common lines with multiplicity, occupy
complementary covector spaces on the retained coordinates. Each
has signed size \(-1\). Thus \(X\) is the projection of \(Y\)
on the first block (dual splitting), since multiplying the first
block of \(B\) by \(Y\) gives \(H_0\). In particular
\(H_0^t X=-1\). In these coordinates
\[
 V_1=A v,\qquad T_0=-A v-A' w
\]
with positive correction labels \(A,A'\) and \(v,w\) in the first
and second blocks respectively, both lines of the regular list.
All these rational root statements are checked in the script.

Replacing \(L\) by \(L-d_*/2=(g_R-g_P)_0\) on the right of (1)
decreases its value by one. The constant term of (1) is thus zero.
Its first-order coefficient times \(2T(y)\) is
\[
 4 V_1(X) T(y)+(V_1(Y)-T_0(X))^2
                  =-4AA'v(Y)w(Y)\ne0 .
\]
This computation also works as \(y\) moves analytically with
\(\epsilon\), since the zero constant term is an identity.

## 4. Joining the last scalar on the path quotient

Choose a smooth zero of \(\det C\) with \(G,B,L_P,L_Q\)
invertible and \(T(y)\ne0\) in the limit. Keep \(\det C=0\)
by implicit variation for small nonzero \(\epsilon\). The weighted
matrix acts on \(l(V)\) by \(\delta\) times common columns. Split
off this block using \(G\), so its complementary determinant is
the weighted path quotient up to a unit. At \(\delta=H=0\)
this complement has kernel line \(l(w)\), with \(w\) generating
the radical of \(C\). Necessarily \(c(w)\ne0\).

Use a transverse coordinate \(s\) for \(\det C=0\).
The lowest nonzero homogeneous term of the complementary
determinant at the crossing is an irreducible quadratic in
\(\delta,H,s\). Indeed the restriction to the kernel gives zero
linear terms. On \(\delta=H=0\) it vanishes identically in \(s\).
There the \(H\)-derivative also vanishes identically, by equality
of the forms on \(l(W_0)\). The \(\delta\)-derivative vanishes
simply in \(s\) since the metric remaining after splitting \(G\)
is \(\det C/\det G\) up to a basis unit. Finally the \(H^2\)
coefficient is nonzero for a suitable root by §3. Hence the
quadratic contains \(\delta s,H^2\) with nonzero coefficients
and no \(s^2,sH\), giving rank three.

A separation of \(1+u\) and \(K\) would survive to this weighted
quotient by III §2, applying that order argument also to the
already divided scalar factors. The resulting factors can be
taken regular in the transverse parameter by Gauss normalization,
varying the other mirror coordinates generically. Their restrictions
on \(H=0\) retain exactly the two factors up to units since both
chord polynomials keep their extreme coefficients, so no scalar
order in the transverse parameter can be lost. Both vanish at the
crossing by the vanishing \(\delta\)-derivative. This contradicts
the irreducible quadratic. Thus \(J\) is irreducible. Its chord
includes \(K\) just once.

## 5. The first layer off the path

Expose the larger face on the path and \(k\), also including node
7 in the case \(t=3\). Divide by a common monomial and use
\(Y_k=U^{-\alpha_k}\) as transverse parameter. Here and below take an integer \(D>0\) clearing
the inverse Cartan matrix and embed the weight lattice in
\((1/D)Q_{\rm root}\). Thus the independent Laurent variables
on the covering phase torus are \(U^{-\alpha_j/D}\). The map on
exponents is injective and linear, so face extraction commutes
with this pullback, including all endpoint coefficients. We
pull back any proposed factors *whole*. No irreducibility after
pullback is required. In particular a path factor restricting to
a unit times \(\Phi^j\) still restricts to that power times a
unit. It keeps exact order \(j\) wherever \(\Phi\) is a local
coordinate, since the cover of tori is étale. Only transverse
orders are multiplied by \(D\) in using \(Y_k^{1/D}\). Write \(e_k=\langle\sigma,\alpha_k^\vee
\rangle>0\). The new Hessian starts with
\[
               D^2\Phi+Y_k^{e_k} J_1+\cdots ,
\]
where any common monomial removed here is independent of \(x\).
The indicated layer consists exactly of the path orbit of
\(s_k\sigma\), and for \(t=3\) its translate by \(s_7\).
Indeed in a reduced word adding \(s_i\) on the left increases
just deficit \(i\), by a nonnegative amount. Use a shortest word
for each orbit point, so these increments are positive. At the
first use of \(k\), its label has increased from \(e_k\) by the
sum of neighboring deficits. To stay at \(e_k\), the preceding
letters must therefore commute past \(k\), and no subsequent use
is possible. Conversely every displayed orbit point is in the layer.

We will produce an actual point in the coefficient and phase tori
where the following hold simultaneously.

* \(\Phi=0\) is smooth in a phase coordinate and \(D^2\Phi\)
  has kernel exactly \(V\).
* \(G\) has corank one with generator \(n\) of the radical.
* The polynomial \(\det(zG+J_1|_V)\) is a **nonzero constant**
  in \(z\). For \(t=2\) this requires \(J_1(n,n)\ne0\). For
  \(t=3\) we make \(J_1(n,n)=0\) and \(J_1(n,V)\ne0\), giving
  the claim in a basis starting with \(n\).

Here is why this suffices. A different factor from the owner of
\(J\) meeting the path in positive width would restrict there to
\(\Phi^j,\ 1\le j\le m\), up to coefficient and monomial units.
On the larger face substitute the local phase coordinate
\(\Phi=Y_k^{e_k} z\) near our point. By splitting off an invertible
complement of the kernel, the coefficient at order \(m e_k\)
is up to a unit exactly \(\det(zG+J_1|_V)\), and all lower orders
vanish. Indeed in a fixed basis containing \(V\) the path columns
there are exactly proportional to \(\Phi\), so the cross correction
starts at twice the indicated first layer. This works in a whole
neighborhood of the scalar locus. If a root cover is used multiply
all orders by its ramification index.

To make the divisibility argument precise, take factors regular
near the chosen coefficient point. This is possible by Gauss
normalization in the local factorial ring, with primitive product
since the displayed coefficient is nonzero. Normalize the
\(Y_k\)-orders separately so that their constant terms multiply
to the path determinant. The latter is nonzero even after coefficient
specialization. To see this one can retain the extreme \(P\) term,
whose matrix remains invertible in the construction below. Thus
the proposed path factor specializes to a unit times \(\Phi^j\)
and keeps this exact multiplicity in the local phase coordinate.
At generic nearby coefficients \(G\) is invertible. Along
\(\Phi=0\) the path determinant then has exact multiplicity \(m\)
by the same complement computation. For each factor of path
multiplicity \(j'\), its order in the substitution is at most
\(e_k j'\) by its term in \(z^{j'}\). These upper bounds sum
to \(m e_k\), so each is attained. The corresponding lower-order
vanishings persist at our point, by regularity (the implicit
coordinate chart allows independent variation of coefficients).
For the proposed factor the coefficient there at order \(e_k j\)
still has degree \(j\) with nonzero leading coefficient. It must
divide the nonzero constant above. This contradiction will force
every path edge to belong to just one global factor, once.

## 6. Constructing the point

Start now at a smooth zero of \(\det G\), with \(C,B,L_P,L_Q\)
invertible and \(T(y)\ne0\) in the limit. Keep \(\det G=0\)
for small nonzero \(\epsilon\). On \(\delta=0\) take \(H\)
small and nonzero near a root giving the nonzero contraction of
§3. The weighted matrix has kernel exactly \(l(V)=0\oplus V\).
Indeed on \(l(W_0)\) the first Schur correction lifts one direction
since \(c\ne0\), and \(l(V)\) persists. The same scalar and rank
conditions now lift to the actual path. To see this, undo the
weighted degeneration with a small nonzero score parameter,
simultaneously keeping \(\det G=0\) and the normalized \(\Phi=0\)
by the implicit function theorem in one mirror coefficient and
the chord phase. At parameter zero the metric equation has a
transverse derivative and is independent of the chord phase,
and the normalized scalar equation is \(\delta=0\) with nonzero
chord derivative. The common columns and metric on \(V\) extend
regularly from the pole term, using a moving basis of \(\ker c\).
The indicated rank minor persists, as does invertibility of the
extreme \(P\) term. At nonzero parameter all matrix rescalings
are invertible. We use generic perturbations here and below,
avoiding other roots or coefficient poles. In particular no
additional nonunit denominator is needed on the lifted locus.
For clarity, leading denominators through the mirror point are
the projected root values for the terms in use. Other path
vertices use only a finite further set of roots. One may avoid
those zeros in the initial choice of \(y\) as explained in §8.

It remains to check the first-layer form. In the weighted limit
evaluate the new leading terms on \(V\times V\), ignoring their
common scalar orders. A pole contributes its residue times
\(D_v+g_vg_v^t\), and a regular term its value times the same
form, since all vectors here are tangent. After the identity
limit the scalar is the **signed** reciprocal projected root
product up to common factors, and the form is \(L_v\).
Indeed each Levi numerator has the same dimension factor at the
identity. Retain the sign of the removed normal root. Below
we compare only terms of equal weight. Powers of \(\epsilon\)
between regular and pole scalars can equivalently be absorbed
by rescaling \(H\).

We need nonvanishing generically on the weighted scalar relation.
This also suffices near the particular root used for the rank
test. After absorbing a regular monomial into \(H\), the relation
is linear in \(H\), and parametrized by the phases wherever the
coefficient is nonzero. For adjacent nodes let \(q=(a+b)/\gcd(a,b)\).
There are \(q\) different ratios of regular coefficients at the
starting roots. The contraction excludes at most two ratios, and
the returning coefficient at most one. For \(q\ge4\) this suffices.
For \(q=2,3\) we check below that the returning coefficient never
vanishes, and use the mixed-contraction argument of §3.
For a longer path the unique returning coefficient is a unit.
All stated nonvanishings by leading values persist through small
deformations in the reverse order, finally through the lift to
the actual path. In particular tests after elimination of \(H\)
are identities in the surviving free phases before choosing
them generically.

### Adjacent path

Take phase slots 2 and 3 equal to \(1,z\), absorbing slot 1 into
the returning parameter. With signed pole coefficients \(A,B'\)
and regular coefficients \(C',D'\) at \(13,12\), the scalar
equation after clearing powers reads
\[
             A+B'z^{a+b}+H(C'+D'z^b)=0.
\]
Here \(a,b>0\) are the original two labels. We write subscript 1
for the corresponding first-layer coefficients, now including
the new restricted forms. All individual coefficients on \(n,n\)
used below for \(t=2\) are tested nonzero.

* If \(k\) neighbors the first endpoint, the first label increases
  by \(e_k\). Only the two returning terms lead. The same occurs
  if \(k\) neighbors the inactive mirror root, since both returning
  terms then gain a pole. Their two distinct phase powers cannot
  cancel identically.
* If \(k\) neighbors the second endpoint the second label becomes
  \(b+e_k\). All four terms still lead. Eliminate \(H\) by
  cross multiplication. The coefficient of \(z^b\) is
  \(A_1D'\), which is nonzero.
* If neither label nor the pole pattern changes, the coefficient
  of \(z^b\) after elimination is \(A_1D'-AD'_1\), tested nonzero.

When \(t=3\) the second label increases. Treat separately the
two copies of the first layer, related by \(s_7\). For **each**
copy the constant term \(A_1 C'-A C'_1\) after elimination
vanishes identically at the homogeneous identity limit.
Indeed the signed projected lists at \(P,13\) have exactly the
same multiset difference in the old and both new copies, using
only covectors vanishing on \(W_0\). This gives identical scalar
ratios and equal restricted forms within each copy. Thus the
first coefficient is \(A_1D'\) at \(z^b\). The two resulting
rows on \((n,V)\) are independent and both nonzero on \(n\),
by the tests. Hence the same holds generically and after lifting.
Their relative weight \(U^{-e_k\alpha_7}\) is a free nonzero
parameter, independent of the path. Choose it on the actual
lift to cancel the value on \(n,n\). Independence gives a nonzero
mixed entry, exactly as required.

### Longer path

These have \(t=2\). If neither label changes, the tested three
coefficients including the values on \(n,n\) are nonproportional
to the original three scalars. Thus they do not vanish identically
on the scalar equation. If one label increases, the returning
vertex and just one of the two poles lead. This follows by the
same score gaps as in III §2 since the two poles now have unequal
scores and the returning term keeps its gap to the better pole.
For detail, in the three longer paths there are four slots with
scores \(s_3>s_1>s_4>s_2\). A pole still means one of slots
1 and 4 occurs, since this tests the pairing with \(e_1-e_4\).
For arbitrary new labels \(a',b'>0\), the score of \(uv\) is
\(a's_u-b's_v\) up to translation. Among poles with \(u=1\)
or \(u=4\), vertex 12 scores strictly highest. Among poles
with \(v=1\) or \(v=4\), vertex 34 scores strictly highest.
Among regular vertices only 32 maximizes score. Its gaps to
12 and 34 are \(a'(s_3-s_1)\) and \(b'(s_4-s_2)\).
These gaps were equal to the common score cost of a regular
term in the old relation. Increasing exactly one label therefore
retains 32 and just one pole, as asserted. Their two leading
coefficients are nonzero, so eliminating the returning term with
the scalar equation cannot give identical zero.

## 7. Propagating ownership

The proved owner of the whole path is shared at all vertices
as in III §7. In these triples \(k\) has at least one of the
chosen pair as a nonneighbor. This permits transport across a
\(k\)-edge by a rectangle. The inactive triangles work unchanged.
Any additional summand therefore uses only \(k\)-edges.
For a nonadjacent nearest active node the longer-path contradiction
of III §7 applies verbatim.

For an adjacent nearest node use its chain argument. Choose a
consecutive supported chain of length \(l=2\) or \(3\) ending at
\(k\), with an inactive neighbor \(p\) prepended. The argument
constructing this chain used only interiority of the other two
nodes. Any additional summand gives a simplex indexed by the slot
of the lowest value. The same successive limits, collapsing slots
\(0,\ldots,l-1\), expose its edge on slots \(l,l+1\) in the
chord of the full determinant. As there, collapsing also slot
\(l\) makes the full chord monomial. We need an additional point
because the original ordinary edge roots need no longer be constant.

Before those collapses, after the homogeneous identity limit,
expose an **ordinary** edge with highest value in slot 1 and
the two lowest values in slots \(l,l+1\). Its determinant includes
exactly the same simplex edge factor. We claim its two extreme
coefficients stay nonzero after scalar normalization through
*all* the same successive limits, including the final one. Thus
this simplex factor keeps its two endpoints by uniqueness at
extremes. Its initial on these two slots is the same up to
monomial units whichever of the two full polynomials is used.
It cannot divide the final monomial on the chord.

To prove the claim, the two original lists on this subsystem
both omit just \(e_0-e_1\) up to signs (III §7). Thus in the
first collapse all denominators are generically units, and the
unscaled matrices retain full rank by positivity and spanning.
In the second collapse the new internal roots \(e_0-e_2,e_1-e_2\)
span the first two coordinates. Scale **both** rows and columns
by the new shrinking coordinate. Both terms have the same scalar
pole order and retain positive definite scaled matrices at generic
real costs. At all later collapses one new coordinate is scaled
as in III. Each step has identical pole counts at both vertices,
a surviving root for the new direction, and remaining projections
spanning by original spanning. These congruences change determinants
only by common scalar powers, proving the claim.

We have proved global irreducibility. The kernel cubic now lifts
from the simple root of the tangential quotient exactly as in
III §5, and the three-column rank test gives the kernel pairing
as in III §1. The specialization and monodromy deductions follow
therefore as in that note.



## 8. Exact finite tests

Run the [interior checker](tools/check_wall_field_interior.py) under
ordinary Python with SymPy. The default checks saved witness seeds.
The optional flag `--discover` searches again. Its four-digit IDs
give the rank followed by three **zero-based** node indices, so
8345 means E8 at Bourbaki \(4,5,6\). All root lists are generated
directly. The signed list at a vertex consists of all roots pairing
positively with it, taking representative active labels 1 to
determine signs. The first reflected layer prepends \(k\) in
order of action. The other copy at 8345 appends node 7 (Bourbaki).
The projector checks at 8235 and 8356 and the equality of signed
list differences at 8345 use rational arithmetic. In the last
check, common factors cancel as actual projected roots including
their signs. The scalar binomial test compares multiplicities
up to proportionality, also over the rationals.

The remaining tests use the prime 257. The cubic and simple-zero
tests on the degree \(r-1-t\) quotient, the three squarefree
factor patterns, and the inverse-gradient rank test are those
of III §6 with the indicated extra powers of \(1+u\) divided out
of the tangential pencil. The symmetric-group argument there
works unchanged in degree three. In the three crossing tests
(Euler norm, \(\det C\), \(\det G\)), denominators used there
are units and a nonzero derivative in a \(y\)-coordinate is
checked. For the metric tests this uses the derivative of the
form on the radical by corank one, differentiating the basis
as well in the constrained form \(G\). Thus witnesses lift to
characteristic zero by simple-root lifting as in III. Whenever
the two columns for \(T\) are independent the script exhibits
two witnesses per test with independent evaluations at \(y\).
In all other cases the columns agree and the labels are positive.
Consequently the condition \(T(y)\ne0\) can be imposed for
every allowed correction, separately in each test.

The last test also requires every projected ambient root except
the removed mirror to have nonzero value. This justifies the
denominator condition during the actual path lift. In the adjacent
case it verifies
\[
           (-A/B')^p\ne(-C'/D')^q,\qquad
             (q,p)=(2,1),(3,1),(3,2)
\]
on the signed leading scalars. These inequalities persist and
exclude common zeros of the two binomials in §6 when
\((q,p)=((a+b)/\gcd(a,b),b/\gcd(a,b))\) is among those pairs.
All further contraction and layer tests are the exact nonzero
comparisons specified above. The primary checker passes all
15 supports.

### Independent check

Run the [second implementation](tools/check_wall_field_interior_sage.py)
under Sage's Python. It uses Bourbaki numbering directly, Sage
root lattices, a different mirror basis, the full normal-plus-tangent
pencils and fresh witnesses at the prime 173. In particular it
differentiates on the projected Euler vector, solves directly on
the singular full difference for the limiting Schur contraction,
and in the two zero-limit cases fixes the free Euler coefficient
by solvability of the differentiated full linear system. In those
cases it checks the rational subspace decomposition independently
as well as the first coefficient at modular witnesses. The two
short-order binomial comparisons are checked by polynomial gcd.
It passed all 15 supports. These are separate checks of finite
root statements. The deformation, factor ownership and passage
to groups still require the arguments above and in the cited
project notes.

~~~sh
python tools/check_wall_field_interior.py
sage -python tools/check_wall_field_interior_sage.py
~~~

## 9. Dimension bound for larger supports

More generally allow \(s\ge3\) variable labels and fixed bounds
on all other labels. The possible failures lie in a finite union
of rational affine sets of dimension at most \(s-3\).
Here is the argument, since relative rates of growth can be
arbitrary. Freeze bounded labels. Start in the rational affine
space of dimension \(s\) and descend recursively to proper
rational affine subspaces as in the specialization theorem.
As long as the dimension exceeds \(s-3\), intersect with the
nonnegative orthant. If the recession cone does not span the
direction space, project modulo its rational span. The projection
is bounded by polyhedral decomposition and meets the projected
lattice in finitely many points, giving the desired further
dimension drop. Otherwise use the extremal rays of the recession
cone. Each uses at most three labels. Indeed this cone is the
nonnegative orthant cut by at most two homogeneous equations,
so a vector of larger support admits an independent perturbation
of both signs. After clearing denominators the rays are dominant
integral directions. They cover every varying label because
they span. Apply the specialization theorem with these directions,
using the new three-label result together with the one- and
two-label ones. It gives just finitely many further proper affine
subspaces to consider. This proves the dimension bound without
an effective cutoff. In particular, an infinite exceptional
family would have to leave every bounded fourth-label region.
This does not exclude such families or classify individual small
weights.



## 10. General transport lemma

There is no three-label restriction on the last ownership argument.
In the same E phase setting, suppose *one* path face with two
active endpoints and inactive interior has all its edges owned in
full by a common factor. Require either a nonempty interior or
an inactive neighbor of one endpoint. Then the whole determinant
is irreducible.

Indeed III §7 transports the owner through the stabilizer and all
vertices. The rectangle needed to cross any other active edge
exists because a node off the path cannot neighbor both endpoints
in a tree. The secured set of active nodes now contains the two
endpoints. Each secured node is reachable from some inactive
node by a chain whose nodes after the first are all secured.
This is immediate at the start, using the extra hypothesis for
adjacent endpoints.

Join active nodes in an auxiliary graph if the intervening path
has only inactive interior. This graph is connected. To extend
the secured set to any neighboring unsecured node \(k\), consider
a putative different owner with positive displacement on a simple
edge of type \(k\), changing chamber if necessary. If the intervening
path has nonempty interior the longer-path simplex contradiction
of III §7 applies, since only the endpoint \(k\) can contribute
to this summand there. The new node is reachable as required,
starting at its last inactive neighbor. Otherwise append \(k\)
to the chain reaching its secured neighbor. This is still a
simple path. Expose just the consecutive active chain, with the
initial inactive node serving as \(p\) in §7. The same simplex
argument and successive collapses work for *any* chain length.
Only the last label could contribute to the other summand, so its
edge factor on the ordinary edge survives every collapse, again
a contradiction. The extended chain gives reachability. Induction
secures every edge in full. All remaining summands are points,
proving the lemma.

This narrows a possible larger-support proof to forcing the
ownership of one entire path. It leaves open how to join its
scalar factors in general.
