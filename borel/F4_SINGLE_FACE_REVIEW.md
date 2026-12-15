# Competing vertex folds in type \(F_4\)

## Scope and reduction

Work over \(\mathbb C\), on the simply connected torus of \(F_4\) whose
character lattice is the root lattice. Use Bourbaki numbering and the map
\(F=D\chi_\lambda\) in logarithmic coordinates, omitting the common
trace normalization as in the [explicit torus formula](https://arxiv.org/abs/1701.01538).
Throughout this note **all four Dynkin labels \(d_i\) are positive**.
Write \(n_i=d_i+1,\ \lambda=\sum a_i\alpha_i,\ A=\sum a_i\). Then
\[
(a_i)=
\begin{pmatrix}2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2\end{pmatrix}(d_i),
\quad
A=11d_1+21d_2+15d_3+8d_4 .
\]
These are local deductions about the number of folds on a general
branch fiber, independent of the calculation of the permutation group.

**Reduction.** Any additional critical inverse at a general value of the
nonconical vertex branch must escape on a **connected rank-three
facet**, of type \(B_3\) or \(C_3\). Sections 1–4 prove this, including
simultaneous perturbations in two radial variables and singular angular
limits on disconnected facets. Section 5 gives a further obstruction on
the remaining facets. The reduction by itself does not give a
single-fold theorem.

We use the [vertex comparison](STRETCHED_VERTEX_SEPARATION.md), the
[cubic obstruction](CUBIC_VERTEX_OBSTRUCTION.md) and the elementary
angular calculations in [type A](A3_REGULAR_MONODROMY.md) and
[signed rank three](BC3_REGULAR_SEPARATION.md). These are project inputs.
The [finite check](tools/audit_f4_single_face.py) uses integer arithmetic
on the root system, with no character-degree cutoff.

## 1. Coordinates and the first perturbation

Follow the general vertex branch with
\[
 F=\epsilon^{-A}(\lambda+\epsilon Y),\qquad
 v\longrightarrow v_0\text{ general in }S=\ker\lambda,\qquad
 D F\,v=0.
\]
Here \(v\) is the common conormal. The normalization of the radial target
can be made by a Puiseux unit. In a chamber for the competing growth
vector, continue to denote the original target direction by \(\lambda\)
even if its coordinates have been Weyl transformed. Chamber heights
and the numbers \(a_i,n_i\) always refer to the dominant representative.
Let \(p_i\) be the simple gap orders, zero on retained nodes \(I\),
positive on omitted nodes. The quoted vertex comparison gives
\[
 h=\sum a_i p_i>A,\qquad D_0=h-A>0.
\]
Indeed equality of heights would make the vertex-normalized \(v\cdot F\)
have order one. Its stationarity forces each gap order at most one,
hence exactly one. The unique small root-coordinate solution gives the
known fold. At the opposite vertex inversion negates the target and
there is no effective center to change that sign. At higher height the
angular face must have zero value and gradient.

Use orthogonal angular and radial log frames. Radial coordinates
\(u_i\) are the exponentials for the negatives of the orthogonal
projections of the omitted simple roots to the radial space, on a
finite cover if needed. Thus \(\operatorname{ord}_\epsilon u_i=p_i\).
By the Weyl formula, after removal of the radial monomial
\(\prod u_i^{-a_i}\) the character is a unit times
\[
 \sum_{w\in{}^I W}\det(w)\prod_{i\notin I}u_i^{r_i(w)}
                    \,\psi_{w,I},\qquad
 r_i(w)=[\lambda+\rho-w(\lambda+\rho)]_{\alpha_i}.                 \tag{1}
\]
Here the representatives are dominant on \(I\) for the shifted weight.
The angular factor is the Levi alternant divided by its Weyl denominator,
with frequencies given by the retained labels of \(w(\lambda+\rho)\).
The other denominator factors are units with constant limit one.
The logarithmic gradient after removing the radial monomial has order
\(D_0\), with leading direction \(\lambda\). Likewise remove the
monomial **after** differentiating twice for the Hessian. In particular
radial differentiation in (1) preserves the indicated orders, and
an angular derivative can lower the displacement degree by one.

A regular \(F_4\) weight lies in no plane spanned by two roots.
The finite check enumerates the 48 doubled roots (integer vectors of
squared norm \(4\) or \(8\)) and finds a common perpendicular root
for every pair. Hence the projection of \(v_0\) to any such angular
plane is general. Its component along every root is nonzero. Edges
are simple strings, and nodes of a two-dimensional face have an
invertible fixed angular Hessian, so neither gives a competitor.
Only finitely many such angular nodes occur by reducedness. The product
of two strings is included here.

For an \(A_2\) angular factor label the diagram locally \(a,b,i,h'\)
in order, with \(a,b\) the retained \(A_2\), \(i\) the connector, and
\(h'\) the opposite end, retained for a disconnected facet. Put
\(c=-\langle\alpha_i,\alpha_b^\vee\rangle\). At an ordinary \(A_2\)
triple, the three distinct angular phases \(\xi_j\) have common powers
for both gaps \(n_a,n_b\). Say an exponent is trivial if the three
powers of that exponent agree. The first term in (1) with a nontrivial
\(A_2\) gap has the following description.

* If \(c n_i\) is nontrivial it is \(s_i\), at order \(n_i p_i\).
* Otherwise, if \(c n_{h'}\) is nontrivial, it is \(s_i s_{h'}\), at
  order \((n_i+n_{h'})p_i+n_{h'}p_{h'}\), taking \(p_{h'}=0\) on the facet.
* Otherwise every term retains the triple.

In each finite case the first term is unique, and changes only the
\(b\)-gap of \(A_2\). On the disconnected facet write that first
order as \(kp_i\). **Every term of radial exponent \(<2k\) has zero
angular \(A_2\) constant at the triple.** Here is the finite
verification criterion. In (1) each \(r_j\) is a nonnegative integral
row in the \(n_l\). Both retained gaps involve \(n_i,n_{h'}\) only
with coefficients divisible by \(c\). A contribution from either
requires \([r_i]_{n_i}\ge1\), and a contribution from \(n_{h'}\)
requires \([r_i]_{n_{h'}}\ge1\) as well as
\([r_{h'}]_{n_{h'}}\ge1\) if the end is omitted. The minimal rows are
unique as asserted. When \([r_i]_{n_i}=1\), at least one gap has both
coefficients zero. When \([r_i]_{n_{h'}}=1\), at least one gap has
the end coefficient zero. On the facet
\([r_i]_{n_i}\ge[r_i]_{n_{h'}}\). These checks give the last assertion
in the two respective cases, since one trivial gap already makes two
alternant columns proportional at the point. The script generates
\(W\) by reflecting each Dynkin matrix on the left, adding the
corresponding row to the simple-root deficit at each step. It checks
all 96 facet and 192 plane representatives in each orientation.

## 2. The signed angular plane

Here \(I=\{2,3\}\). Use the local sine coordinates \(x,y\) and
frequencies \(k=n_2+n_3/2,\ l=n_3/2\) of
[the signed angular calculation](BC3_REGULAR_SEPARATION.md).
The only cases beyond nodes come from a numerator quadruple,
with both sines zero at both phases, and the same ratios of
derivative signs between phases for the two frequencies. In centered
angular displacements \(X,Y'\), the leading polynomial before division is
\[
 P_4=XY'(X^2-Y'^2).
\]
The angular denominator removes either zero or one of these lines
in the cases left to treat. To recall why the list is complete, away
from zero sine columns simultaneous stationary equal ratios have
nonzero second derivatives by the sine equations. With just one zero
column the required ratio at the other is nonstationary by the
sine-square identity. Two zero columns with independent derivatives
also give only a node. With proportional derivatives the first and
third derivative columns at either point are independent, giving
precisely the displayed quartic.

The two radial perturbations must be compared together. For node 1
the first new pair is \(k+n_1,l\). For node 4 pass to the rotated
coordinates \((x+y)/2,(x-y)/2\) and frequencies \(k+l,k-l\).
It changes the first of these frequencies by \(n_4\). The two sine
determinants agree up to sign and a constant by expansion. The old
quadruple is again a quadruple in the rotated frame. In either frame,
if the new frequency has a nonzero sine at either phase the new
minor has a nonzero linear term. If both sines vanish with incompatible
derivative signs it has a quadratic leading term given by the product
of the two displacements in that frame. Otherwise it retains the
entire quartic factor. Thus the possible quadratics are respectively
\(XY'\) and \(X^2-Y'^2\).

For precision, let \(U\) be the minimum of \(n_jp_j\) among the
changes not retaining the quartic, or infinity if absent. All lower
terms retain the quartic. At order \(U<\infty\) the only terms losing
it are the indicated first changes attaining the minimum.
Indeed the quadruple condition for a pair with shifted labels
\(b_2,b_3\) says
\[
 b_2(x\pm y),\quad 2b_2 x,\quad 2b_2 y,\quad b_3x,\quad b_3y
                 \in2\pi\mathbb Z.
\]
This is equivalent to the zero and sign conditions above. Retention
by the first change for node 1 adds the same conditions on \(n_1\)
as on \(b_2\), and for node 4 the same on \(n_4\) as on \(b_3\).
A new short label uses only even coefficients of the long labels.
When the deficit at an end is zero neither angular label uses that
end. Otherwise the deficit includes at least its own \(n_j\).
Equality with only this deficit nonzero occurs only for \(s_j\).
These row tests on all 144 representatives are in the script.
The full local divisibility in the retaining case follows from
oddness and proportional rows on the four lines. This proves the
assertions also with simultaneous ties in the orders.

Write \(q\) for the smaller displacement order, allowing infinity.
If the denominator removes one line, the remaining binary cubic is
squarefree. At \(q<U\) its leading angular Hessian at a nonzero
displacement cannot kill a general angular vector. Indeed the
Hessian pencil of a squarefree binary cubic is injective and has
only finitely many projective kernel directions, as is seen by
sending its three roots to any chosen triple. At \(q\ge U\) finite
perturbation order, there can be a constant after division. The
radial gradients of the constant terms cannot cancel, since their
directions are \((a_1-n_1,a_4)\) and \((a_1,a_4-n_4)\), independent
by \(n_j/a_j<1/2\) for \(j=1,4\). Their angular normal derivative
at the removed reflection wall vanishes by reflection invariance.
Thus the leading direction would be on that wall. If there is no
constant, there is just one possible quadratic before division at
this order, since the two distinct quadratics have no common line.
Its gradient after division is purely angular, also impossible.
Identically zero displacements with infinite perturbation order give
zero target.

Now suppose there is no denominator line. At \(2q<U\), the leading
Hessian of \(P_4\) again excludes a general angular vector, since
in the two coordinates \(X\pm \mathrm iY'\) the quartic splits as a
nonzero scalar times the difference of fourth powers. For \(2q\ge U\)
with \(U\) finite, any linear terms at that order must cancel since
the gradient would otherwise be purely angular. The radial rows of
the Hessian applied to the conormal then force their individual
pairings with the angular conormal to vanish, by the same independence
of radial directions. This is impossible. Only quadratics remain.
At \(2q>U\) these give a nonzero diagonal Hessian in the split
coordinates, which cannot kill the general angular conormal.
At equality the leading angular gradient of the quartic plus those
quadratics must vanish, since the radial gradient has higher order.
This step requires checking a possible
**later linear term** of order \(3q\). The opposite radial Hessian
row excludes it, as proved in the
[polar audit, §1](F4_POLAR_REVIEW.md). With that term excluded,
the Hessian of this sum is diagonal and must vanish too. In each
split coordinate \(z\), vanishing of the first and second derivatives
of \(b z^4+c z^2\) with \(b\ne0\) forces \(z=0\), contradicting the
choice of \(q\). This exhausts the signed plane.

## 3. Ordinary alternants and the disconnected facet

On an \(A_2\) factor the only singular zeros are nodes and triples,
as proved in the [three-letter calculation](A3_REGULAR_MONODROMY.md).
At a node the quadratic is the product of two distinct real line
equations up to a nonzero scalar. One case is the
intersection of a translated root wall with a smooth zero pulled
back from the powered torus, where its differential is invariant
under that reflection. The other is two root factors surviving
division by a pinned root in the Vandermonde. In this latter case
the two lines are themselves roots. At a triple, write \(Z\) for
the centered sum-zero angular pair, and \(P\) for its Vandermonde
cubic. The first changed term from Section 1 begins with a nonzero
linear form \(\ell(Z)\), from the three columns consisting of the
constant column, the displacement column, and the changed phase
column. All earlier terms are divisible by \(P\). Write \(U\) for
the first changed order and \(q\) for the minimum order of \(Z\).
The Hessian \(P''(z)\) at any nonzero \(z\) cannot kill a general
angular vector. In orthonormal coordinates \(P\) is proportional
to \(X^3-3XY'^2\) after a rotation, so its possible kernel lines are
the isotropic ones.

For the \(A_2\) plane, at \(q<U\) apply this Hessian test. At
\(q\ge U\) the leading target at finite \(U\) is purely angular in
\(A_2\), impossible by the root-plane test. With infinite orders
the target vanishes. On the disconnected facet these arguments
apply also when the \(A_1\) factor is a unit at the limit, with
one qualification. The first changed term might have a simple
\(A_1\) zero. Then at \(q\ge U\) the \(A_1\) row of the Hessian at
order \(U\) pairs the nonzero form \(\ell\) with the general angular
conormal, again impossible. A node with a unit \(A_1\) factor
is excluded by its fixed angular Hessian.

For a simple \(A_1\) zero, a smooth \(A_2\) zero gives a mixed
Hessian that cannot kill the nonzero \(A_1\) component of \(v_0\).
A node gives the cubic \(xP_2(Z)\), with \(x\) the \(A_1\) displacement
and \(P_2\) the nodal quadratic. This cubic satisfies the
[cubic test](CUBIC_VERTEX_OBSTRUCTION.md) after restriction to \(S\).
Indeed if the three angular variables stay independent the cubic is
a product of three independent linear forms. Otherwise
\(x=L(Z)\) on \(S\) for a nonzero real form \(L\). This uses the
nonzero \(A_1\) component of \(\lambda\). The form \(L\) is neither a
root direction (by the root-plane test) nor perpendicular to a root
(by regularity). Thus \(LP_2\) is squarefree and has nonzero Hessian
determinant polynomial. The essential spaces are real and the possible
cubics form a finite list up to scalar. The cubic test needs only
\(\min a_i>1\), the stated conditions on the cubic, and the simple
first lowerings at the selected vertex, all satisfied here.

## 4. A simple zero times a triple

This is the remaining case of a disconnected facet. Use a radial
coordinate \(u=u_i\) and \(p=p_i=h/a_i>A/a_i>1\). If \(U\) is
finite write \(U=kp\). The first modified \(A_2\) term at order \(U\)
has \(A_1\) factor either a unit or a simple zero. Collect all terms
retaining the triple and write their sum as
\(\xi P(Z)\), where \(\xi=\xi(u,x,Z)\) has nonzero \(x\)-derivative
at the origin. This is possible by the simple \(A_1\) zero of the face.
Its derivative in \(Z\) tends to zero there, and its radial log
derivative is \(O(u)\). We continue to omit an overall analytic unit.
Put \(r=\operatorname{ord}\xi\). General conormal components in these
coordinates will be denoted \(v_x\ne0,v_Z\), keeping the harmless
constant change in the first coordinate.

First suppose \(q<\infty\) and
\(\min(2q,r+q)<U\). The leading Hessian of \(\xi P\) suffices,
since the gradient has higher order and second derivatives of the
coordinate changes are bounded. For \(r<q\) use the angular Hessian
test on \(P\). For \(r>q\) the mixed block contains
\(\nabla P(z)v_x\ne0\), with \(z\ne0\) the leading displacement.
For equality \(r=q\) the equations are
\[
 \nabla P(z)v_Z=0,\qquad aP''(z)v_Z+v_x\nabla P(z)=0
\]
where \(a\ne0\) is the leading \(\xi\). Pairing the second equation
with \(z\) forces \(P(z)=0\) by homogeneity. Then \(v_Z\) would be
on that root line. These contradictions also dispose of \(U=\infty\),
since \(Z=0\) identically would give zero target.

It remains that \(2q,r+q\ge U\). A unit in the first modified
\(A_1\) factor would give the forbidden pure \(A_2\) direction at
order \(U\). Thus the first perturbation is a nonzero multiple of
\(u^k x\ell(Z)\) to leading displacement degree. Its mixed Hessian
forces \(2q=U\), using the \(x\)-row if \(2q>U\).
In particular \(r\ge q\) and \(q=kp/2>1\). Use \(u^{k/2}\) as
displacement scale, and denote the leading \((\xi,Z)\) by \((a,z)\)
at this scale, allowing \(a=0\). Now \(z\ne0\). Normalize the
coefficient into \(\ell\). At Hessian order \(2q\) we have
\[
 M=\nabla P(z)+\ell,\qquad Mv_Z=0,\qquad
 v_x M+aP''(z)v_Z=0 .                                             \tag{2}
\]
In deriving (2), replacing \(x\) by \(\xi\) in the perturbation may
create terms depending just on \(u,Z\) and of higher radial order.
These do not affect (2), but matter for the gradient.

Here are the orders needed to control that gradient. Through order
\(3q\) its \(A_1\) component starts no earlier than \(3q\) and has
coefficient proportional to \(P(z)+\ell(z)\) there. Consequently
\(D_0\ge3q\) by regularity of \(\lambda\). Indeed all terms losing
the triple with radial exponent below \(2k\) vanish at \(Z=0\) by
Section 1. Thus aside from \(\xi P+u^k\xi\ell\) the only terms
of the potential of weight below \(4q\), assigning weight \(q\)
to both \(\xi,Z\), are linear forms \(u^j\ell_j(Z)\)
with \(k<j<3k/2\). All these terms must be zero after collection by
\(j\). Otherwise the first gives an \(A_2\) gradient earlier than
\(3q\). This weight accounting can be done in the \((\xi,Z)\)
coordinates with the unit retained, since the changes are analytic
in \(u\). More explicitly, additional terms of displacement degree
two at radial exponent \(k\) have already been included in
\(u^k\xi\ell\), and higher powers in \(u\) of any such quadratic
have weight greater than \(4q\).

The radial component of the gradient in the original orthogonal
coordinates consequently has order at least
\(\min(4q,3q+p)>3q+1\), the second bound allowing for the radial
log derivative of \(\xi\). On the vertex branch this component has
order \(D_0\) if \(\lambda\) is nonzero radially, and \(D_0+1\)
otherwise. In the latter case the general transverse support has
nonzero pairing with this fixed direction, by the support formula
of the [vertex comparison](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md).
Hence \(D_0>3q\). At gradient order \(3q\) we now obtain
\[
             P(z)+\ell(z)=0,\qquad aM+C=0                       \tag{3}
\]
where \(C\) is a fixed vector from a possible \(u^{3k/2}\ell_{3k/2}\).
It is fixed because the scale was \(u^{k/2}\), and the initial
angular phases are on a finite list. Pairing with \(v_Z\) in (2)
forces \(C=0\). Then \(a\ne0\) would give \(M=0\) and
\(P''(z)v_Z=0\), impossible. Thus \(a=0\) and \(M=0\) by (2).
By (3) and homogeneity, \(P(z)=\ell(z)=0\). In particular \(z\)
lies on a root line.

We are back in the setting of the cubic test after shrinking all
logarithmic displacements at the competitor by \(\epsilon^q\).
Indeed write \(f(\epsilon,X)=\epsilon^h\chi_\lambda(s\exp X)\)
at the moving competitor \(s\). In
\[
          \epsilon^{-4q} f(\epsilon,\epsilon^q X)
\]
one can discard the constant and retain the linear term, whose
gradient is \(\epsilon^{D_0-3q}(\lambda+\epsilon Y)\).
The quadratic coefficients tend to zero by (2) and \(a=M=0\)
(the entire leading Hessian vanishes). The cubic reduces to a
nonzero scalar times \(x P''(z)[Z,Z]\), since only the third jet of
\(\xi P\) contributes to that order. All higher coefficients are
bounded. The quadratic \(P''(z)[Z,Z]\) at a nonzero point on a
root line is a product of the root line equation and its perpendicular,
as is also seen in \(X^3-3XY'^2\). This gives exactly the fixed
squarefree cubic situation of Section 3, including the dependent
case on \(S\). The exponent replacing \(D_0\) is positive.
All substitutions are invertible over the Puiseux fraction field,
so the repeated branch pullback in the cubic test is preserved.
This proves the disconnected-facet exclusion.

## 5. The angular critical-value obstruction

Let \(e\) be the growth direction of a facet normalized so the omitted
simple gap on \(e\) is one. For the two connected facets \(e\) is
proportional to a root, hence \(\lambda(e)\ne0\). Temporarily assume
only this last inequality and that the limiting angular point is
**fixed** as the vertex normal varies generally. Choose its fixed
torus lift \(t_*\) and use the angular complement \(S=\ker\lambda\).
In this section the radial coordinate and angular frame are chosen by
\[
        s=u^{-e}t_*\exp Z,\qquad Z\in S,\qquad Z\longrightarrow0.
\]
This is available on a finite cover since \(\lambda(e)\ne0\).
Write \(a\) for the chamber height on \(e\), \(p=\operatorname{ord}_\epsilon u\),
\(\delta=1/p\). Put \(K=\mathbb C(v_0)\) with \(v_0\) a general vector
of \(S\), including an arbitrary scalar on the normal. Consider the
regular angular function
\[
  L(u,Z)= u^a v_0\cdot F(u^{-e}t_*\exp Z),\qquad
  L(0,Z)=v_0\cdot D\chi_{\rm face}(t_*\exp Z).                     \tag{4}
\]
The face here includes its monomial. Since \(v_0\in S\) this last
expression is a directional derivative of the translated restriction.

**Necessary condition.** If \(d_ZL(0,Z)=0\) has an isolated root at
zero of local length \(\mu\) over \(K\), a competing inverse requires
\[
                \mu\ \ge\ \frac A{\gcd_i a_i}\ \ge\ 55 .            \tag{5}
\]
The bound uses the degree of a critical **value**. It does not count
the sheets of the original torus map. We give the proof including
the approximation step.

### Fixing the radial coefficient

Use Puiseux series in \(u\) with coefficients algebraic over \(K\),
writing \(\epsilon=b u^\delta(1+o(1))\). One can take the family over
the general point of the normal space by the vertex implicit equations,
then adjoin a competitor in a finite extension. Changing from
\(\epsilon\) to \(u\) is ordinary Puiseux inversion. Write a dot for
the log \(u\)-derivative at fixed parameters. Differentiating the
character along the competing arcs gives
\[
 \dot\chi=F\cdot(-e+\dot Z),\qquad
 \chi\sim\frac{\lambda(e)}{A\delta}\, b^{-A}u^{-A\delta}.
\]
At fixed \(u\), differentiating instead in the normal parameters gives
\(d\chi=F\cdot dZ=o(u^{-A\delta})\), because \(Z=o(1)\).
Consequently \(b\) is a nonzero **constant**. Derivations of the
coefficient field extend across the finite extensions in characteristic
zero. Vanishing of all the parameter derivatives of an algebraic
function implies constancy here.

The transverse target has limiting support
\(P(v_0)=C\prod_j\alpha_j(v_0)^{a_j/A}\), with nonzero constant \(C\)
and a local choice of powers, as in the
[limiting support calculation](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md).
In particular \(v_0\cdot Y\to P(v_0)\) by Euler's identity. Here the
simple roots in the product come from the original vertex chamber.
The restriction of each to \(S\) is nonzero and no two are proportional.
Hence the degree of \(P\) over \(K\) is \(A/\gcd_i a_i\).
For example the valuation denominators at the four distinct linear
factors force this least common multiple, since adjoining a root of
a monomial over \(\mathbb C\) gives a cyclic extension. The upper
bound follows by taking the indicated power. The integral Cartan
matrix is unimodular, so \(\gcd_i a_i=\gcd_i d_i\), proving the
numerical lower bound in (5).

### An approximate critical point with constant normal parameter

Write the moving conormal as \(v=v_S+\sigma e\) with
\(v_S\to v_0,\ \sigma=O(u^\delta)\), by the vertex equations.
The exact identities
\[
 DF(v_S+\sigma e)=0,\qquad
 \dot F=DF(-e+\dot Z)
\]
give \(DF(v_S+\sigma\dot Z)=\sigma\dot F\).
The vector \(v_S+\sigma\dot Z\) is in \(S\) and equals \(v_0+o(1)\).
Use it as the new independent normal parameter, again called \(v_0\).
This change is permissible formally. After clearing fractional powers
it is the identity on reduction and can be inverted successively in
the parameter series, lifting the finitely many algebraic coefficient
functions on a general étale chart. The displayed identity was formed
**before** this change, so its right side is substituted as a series,
without taking a new parameter derivative. Symmetry of \(DF\) gives
at the moving point, with \(\gamma=a-(A-1)\delta>0\),
\[
 L(u,Z(u))\sim b^{1-A} P(v_0)\,u^\gamma,\qquad
 d_Z L(u,Z(u))=O(u^{\gamma+\delta}).                              \tag{6}
\]
Indeed \(\dot F|_S\) has order at least \(-(A-1)\delta\).
This use of the log derivative removes the unknown radial motion from
the polar equations.

### Critical-value comparison over a formal disc

We include the algebraic justification since closeness of the
gradient alone need not give a simple critical point. Clear all
powers by \(u=t^m\). In a formal neighborhood of the isolated angular
root the equations \(d_Z L=T\), with independent entries of \(T\),
give a finite free algebra of rank \(\mu\) over \(K[[t,T]]\).
Indeed the special quotient has length \(\mu\), giving finiteness by
complete local preparation. The source is the regular series ring
\(K[[t,Z]]\), since \(T\) can be eliminated. The parameters \(t,T\)
are a system of parameters there, hence a regular sequence. A lifted
basis of the special quotient is free, by the regular-sequence
criterion for flatness over a regular local ring (equivalently apply
the Koszul resolution and Nakayama to its relation module).

Substitute \(T=\tau T_*(t)\), where \(T_*\) is the actual gradient
in (6) and \(\tau\) an indeterminate. The characteristic polynomial
of \(L\) in the free algebra has coefficients in
\(\overline K[\tau][[t]]\). Over the Puiseux field with algebraically
closed coefficient field \(\overline{K(\tau)}\), each of its roots
is \(L\) at a solution, counted with length. Every coordinate of
that solution has positive order since the special algebra is local
at zero. Differentiation in \(\tau\) now gives
\[
            \partial_\tau L=\tau T_*(t)\cdot\partial_\tau Z
                         =o(t^{m\gamma}).
\]
Thus the coefficients of every root through order \(m\gamma\) are
independent of \(\tau\). Substitute \(t^{m\gamma} X\) into the
characteristic polynomial. By factoring over the Puiseux field, its
first nonzero coefficient in \(t\) is a nonzero polynomial in \(X\)
independent of \(\tau\), of degree at most \(\mu\). This coefficient
is unchanged at \(\tau=0,1\), and at zero it is defined over \(K\).
At one it vanishes at \(b^{1-A}P(v_0)\) by (6). This proves (5).

The same proof works after a normal-independent angular substitution
\(Z=Z_*(u)+u^\eta X\), \(\eta>0\), with bounded moving \(X\).
Suppose the first nonconstant coefficient of the transformed \(L\)
is at order \(\ell\), and its gradient has an isolated root at the
limiting \(X\), of total length \(\mu\) including the conjugates of
this root over \(K\). Then (5) holds again. If \(\ell>\gamma\) the
value coefficient would already belong to \(K\), impossible.
Otherwise use the gradient divided by \(u^\ell\) for preparation.
Its error is of positive order by (6), while the derivative of the
original value in \(\tau\) is still \(o(t^{m\gamma})\). Taking the
product of the characteristic polynomials at conjugate roots descends
the leading coefficient to \(K\). In this variant the center and the
choice of scale are fixed over the constants, as opposed to the roots
of the limiting gradient equations.
