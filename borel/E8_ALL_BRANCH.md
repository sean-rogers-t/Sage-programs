# Mixed walls in E8. From one critical prime to symmetric monodromy

## Statement and dependencies

Work over \(\mathbb C\) with the irreducible representation of
the simply connected simple group of type E8 of highest weight
\(\lambda=\sum d_i\omega_i=\sum a_i\alpha_i\ne0\).
We use Bourbaki numbering, with node 2 joined to 4. Write \(S\)
for the nodes with \(d_i>0\). A mixed support has at least two
active nodes and is outside the simple-vertex family of
[the face analysis](WALL_FACE_SIEVE.md). Equivalently the set
\(\Gamma\) of positive roots of total active degree one has
more than eight elements. There are 225 mixed supports.

Use the [trace projection of Kostant and Michor](https://arxiv.org/abs/math/0109066)
and [Rogers' torus formula, Theorem 1](https://arxiv.org/abs/1701.01538).
The ordered map after a fixed invertible change of target is
\(F=D\chi_\lambda:T\to V=Q_\mathbb C\), with \(D\) logarithmic
differentiation. The character lattice of \(T\) is the root
lattice \(Q\), equal to the full weight lattice. The generic
degree \(p\) counts actual inverse points. We use neither a
pairing nor an isogeny in this count.

**Width implication.** For every mixed support and arbitrary
positive integral labels on it the geometric inverse group over
\(V\) is \(S_p\), given the following two inputs.

1. With \(U=\sum_{\gamma\in\Gamma} x^\gamma\),
   \(W_1=DU\), \(M_1=D^2U\), the determinant
   \(\lambda^t\operatorname{adj}(M_1)\lambda\) has a simple
   irreducible factor \(K_0\) on the root torus carrying all
   nonconical divisorial branching of the slices in (1).
   This is irreducibility before slicing.
2. Let \(K\) be the product of the distinct Weyl translates of
   the critical prime of \(J=\det D^2\chi_\lambda\) carrying \(K_0\)
   in its initial. For some \(u\ne0\),
   \[
       w_u(\mathcal N(K))\ge 7w_u(P),\qquad
       P=\operatorname{conv}(W\lambda).
   \]
   Here \(w_u\) is width and \(\mathcal N\) denotes Newton polytope.

The implication is a project deduction. It uses the
[adjunction theorem](WALL_ADJUNCTION.md),
[finite group argument](REGULAR_ALTERNATING_THEOREM.md) and
[odd-meridian theorem](WALL_FOLD_E8_PARITY.md).
It gives the same answer over the simultaneous Weyl quotient
and Lie algebra by ordered pullback and equivariance over
regular semisimple values. The proof distinguishes uniqueness
of a critical inverse on the **first layer** from the actual
permutation of all inverses by a meridian. Only the former
uniqueness is needed.

## 1. The leading systems and the reciprocal-mass fold

Let \(\ell(\alpha_i)=1_{i\in S}\), \(H=\ell(\lambda)\),
\(g=\gcd_i a_i\), \(\nu=\lambda/g\), \(H_0=\ell(\nu)\).
Here \(a_i>0\) by the inverse Cartan matrix. Write a bar for
projection along \(\lambda\), and choose a complement representing
\(\bar V=V/\mathbb C\lambda\). In lowering letters
\(t^{-\alpha_i}=\epsilon^{\ell_i}x_i\) the
[first-layer expansion](WALL_DET_NEWTON.md) gives
\(t^{-\lambda}\chi_\lambda=1+\epsilon U+O(\epsilon^2)\).
In the Weyl formula the inactive roots cancel from the initial
numerator and denominator, and a shifted numerator using an
active reflection costs at least two. Thus each root of
\(\Gamma\) occurs once. After stripping \(t^{8\lambda}\)
from \(J\), the order-seven coefficient is a nonzero constant
times the determinant in input 1. Indeed the highest-weight
column supplies one dimension and the remaining seven are
taken modulo \(\lambda\). The first roots span, since the
prefixes of shortest paths from active nodes to any inactive
node are first roots, whose successive differences recover
the simple roots. Positivity at the identity gives the required
nonzero determinant.

For the target \(\epsilon^{-H}(\lambda-\epsilon Y)\) divide
the projected equations by \(\epsilon\) after scaling. The
leading equations are
\[
              x^\nu=\eta,\qquad \overline W_1=Y,\qquad
                          \eta^g=1\ \text{or}\ -1.            \tag{1}
\]
At the positive vertex the leading coefficient of \(t^\lambda\)
is one. Inversion, which negates \(F\) since \(-1\in W\), gives
the other chart with coefficient minus one and the same
projected equation. These \(b=2g\) slices are disjoint connected
translated tori. Scaling every active letter by \(c\) multiplies
\(x^\nu\) by \(c^{H_0}\) and \(W_1,M_1\) by \(c\), so the slice
degrees are the same. Denote this degree by \(m\).

For an active \(i\) let \(\beta_i\) be the orthogonal projection
of \(\alpha_i\) off the inactive span. Use centered active
letters \(p_i=x^{\beta_i}\), passing to a finite monomial cover
for calculations. Group the first roots by their unique active
index \(i\), obtaining
\[
 \lambda=\sum_{i\in S}a_i\beta_i,\qquad
 U=\sum_{i\in S}B_i,\quad B_i=p_iP_i,\qquad
 P_i=\sum_{\gamma\in\Gamma_i}x^{\gamma-\beta_i}.
\]
The \(P_i\) involve only inactive letters, called angular below.
Their first moments vanish at the identity by inactive Weyl
invariance. The masses \(B_i\) are the active entries of \(W_1\)
in this frame. When all \(P_i\) are nonzero, the masses and
inactive **root** letters determine \(x\), since each mass is
\(x_i\) times a polynomial in the inactive root letters.

At angular identity with \(B_i=a_i\) we have \(W_1=\lambda\)
and the log Hessian is positive definite. Restricting to
\(\ker\lambda\) and scaling gives an étale point above zero
on each slice. Thus the slice maps are dominant. Each is a
log gradient of the restricted \(U\). By
[the residue argument for log gradients](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
escape over finite targets can only contribute on linear
hyperplanes through the origin. In particular over the general
point of a nonconical branch, meaning one not invariant under
scalar dilation, all inverses stay in the torus.

Now use very general nonzero masses with
\[
                          \sum_i a_i^2/B_i=0                   \tag{2}
\]
at angular identity. There \(M_1\) is block diagonal with
mass diagonal and angular block \(C_B=\sum B_i C_i\),
\(C_i=D^2\log P_i(1)\). On each inactive connected component
the covariances are scalar in the invariant metric and strictly
positive at each attachment. Invariance gives zero cross terms.
For three or more active nodes (2) implies no nontrivial linear
relation on the masses. It is irreducible by taking reciprocals.
One chosen mass can tend to infinity with the others bounded
by solving for another mass. Thus one may avoid simultaneously
all nontrivial algebraic-number linear relations. With two
active nodes and two positive covariance scalars, resonance
would require \((a_i/a_j)^2=c_j/c_i\). The
[exact checker](tools/check_e8_all_branch.py) computes these
scalars directly from the first roots. Every unequal ratio up
to inversion is one of
\(4/3,3/2,8/5,9/5,5/4,5/3,2\), none a rational square.
For equal scalars the two inverse Cartan rows restricted to the
active nodes are weakly ordered and distinct, so \(a_i\ne a_j\).
This proves invertibility of \(C_B\) in every case.

Put \(Z=M_1^{-1}\lambda\). At (2) it has active entries
\(a_i/B_i\) and zero angular part. It spans the kernel of the
slice Hessian. The derivative of \(\lambda^t M_1^{-1}\lambda\)
along \(Z\) is \(-\sum_i a_i^3/B_i^2\), generically nonzero
by real choices. This gives an ordinary fold. Its normal \(Z\)
pairs to \(H\ne0\) with \(W_1\), since \(M_1\ell=W_1\).
Hence the fold gives nonconical branching. By input 1 it lies
on \(K_0\). Each irreducible component of the intersection of
\(K_0\) with any fixed nonzero level of \(x^\nu\) sweeps a
dense part of \(K_0\) by active scaling, by dimension and the
positive level weight. Thus the fold is ordinary generically
on all these components.

## 2. A comparison over a common leading branch

Suppose two distinct critical inverses in (1), possibly on
different slices, lie over a general point of a nonconical
branch. The differential at the second point has the branch
tangent as image by separability on a dominating critical
component and the rank bound. Thus the normal of the first
point annihilates the second differential too. With \(x,y\)
the two points and primes denoting data at \(y\),
\[
       y^\lambda/x^\lambda=\pm1,\qquad W'_1-W_1=\kappa\lambda,
                      \qquad M'_1 Z=\lambda.                 \tag{3}
\]
Indeed the last equation first holds up to scale. Pair with
\(\ell\) and use \(W'_1\cdot Z=W_1\cdot Z=H\) to fix that
scale. Simultaneous active scaling preserves (3) and lets the
first point vary densely on \(K_0\).

### An active edge

For the 176 supports containing an active edge, cut the tree
there into two blocks \(B\). Each first root stays in one block
by connected support. Use the block coordinates in the simple
basis and write \(\lambda_B\) for the part of \(\lambda\) in
block \(B\). Then \(M_1\) splits and
\[
             \sum_B h_B=0,\qquad
             h_B=\lambda_B^t M_{1,B}^{-1}\lambda_B .
\]
Generically \(h_B\ne0\). For instance at identity choose
\(B_i=c_Ba_i\) in each block with opposite real scales satisfying
\(\sum_B \ell(\lambda_B)/c_B=0\). This is an ordinary fold by
§1 since both angular blocks are definite up to sign. On the
open with invertible moments and \(h_B\ne0\), the equation
fixes just one relative scale by homogeneity. In particular
the intrablock mass ratios and angular root letters are
independent generic tuples across blocks. Pair the last equation
in (3) with active height on just one block. This gives
\(W'_{1,B}\cdot Z=W_{1,B}\cdot Z=\ell(\lambda_B)\),
so \(\kappa h_B=0\). All masses therefore agree, and all
factors are nonzero generically.

For each block put \(Q_B=\prod_{i\in B\cap S} P_i^{a_i}\).
This is integral in the inactive lattice because
\(\sum_{i\in B\cap S}a_i\beta_i=\lambda_B\).
The logarithmic gradients of the \(P_i\), weighted by the
masses in their block, have identical sums at the two angular
tuples by (3). Each second tuple is algebraic over its own
block's data, by generic invertibility of this weighted
gradient at the identity. Moreover
\(\prod_B Q_B(y)/Q_B(x)=\pm1\) by equality of masses and
(3). Independence of block parameters forces each individual
quotient to be a complex constant.

Apply the [weighted derivative separation lemma](ADJACENT_ACTIVE_SINGLE_FOLD.md),
§1, to each block. The \(P_i\) have positive coefficients,
centered first moments, and differences generating the inactive
root lattice by the path argument of §1. The lemma gives
equality of both angular root tuples, hence \(y=x\).
Here we use only the lemma on the leading system. The
finite-exception statement in that note about **actual**
single meridians is unnecessary. This handles even the E6
angular orbit at support 78, without hypotheses on its
stationary values or its behavior at infinity.

## 3. No active edge. Specialization without compactness assumptions

The remaining 49 supports have no adjacent active nodes.
Each \(P_i\) is a product of the attachment characters \(P_{hi}\)
on the inactive components \(h\) meeting \(i\). An A component
of rank \(n-1\) uses the elementary sums \(e_k\) on \(n\)
determinant-one letters. Simultaneous inversion replaces \(k\)
by \(n-k\). Call a component defining if all its attachments
are \(e_1\) in one orientation. A D component uses vector
letters \(s_j\), their inverses and the half-spin character
of one chirality. The [root check](tools/check_e8_all_branch.py)
verifies these products from actual weights. The possibilities
after removing defining components are as follows.

* On an A component \(3\le n\le7\). For two parents the degrees
  are \(1,k\) after orientation. For three they are \(1,1,n-1\)
  or \(1,2,n-1\). The only single attachment is \(e_2\) on
  five letters.
* On D of rank 4, 5 or 6 there are vector and half-spin
  together, or just the half-spin in rank 5 at support 68.
  In rank 4 use triality.
* There is at most one such component except at 58, 158 and
  1258. There the right component on nodes 6 and 7 is A2,
  with parents 5 and 8 carrying \(e_1,e_2\) respectively.
  Its sole common parent with the left component is 5.

### Passing to the reciprocal-mass point

Choose a component of the pairs in (3) dominating \(K_0\),
compactifying the second torus. Properness supplies a point
above the chosen very general specialization (2). Take a curve
through that point with generic point in the original open,
and a uniformizer on its normalization, allowing a finite base
change to define the centered letters. Write \(\operatorname{ord}\)
for orders along the curve. We first control the centered
active letters of the second point.

Since \(U'-U=H\kappa\), differentiation of (3) gives
\[
            H\,d\kappa=W_1\cdot d\log(y/x)
                         +\kappa\,\lambda\cdot d\log x .       \tag{4}
\]
A pole of \(\kappa\) of order \(d>0\) gives a pole of order
\(d+1\) on the left and order at most \(\max(1,d)\) on the right.
Thus every \(B'_i=B_i+\kappa a_i\) stays bounded. Residues then
give \(\sum_i B_i\operatorname{ord}(p'_i)=0\) at (2).
For three or more masses this forces every order to be zero
by the very general choice. For two masses use also
\(\sum_i a_i\operatorname{ord}(p'_i)=0\) from (3). The two
rows are independent by (2) and positivity of \(a_i\).
Hence each \(p'_i\) is a unit and each **product** \(P'_i\)
is bounded.

### Defining components

On a defining component with \(n\) letters \(u_l\) let \(I\)
be its set of parents, \(T_I=\sum_{i\in I}B_i\),
\(a_I=\sum_{i\in I}a_i\), \(L_l\) the angular entries of \(W_1\)
with sum zero, and \(r_l=T_I/n+L_l\). Define \(T'_I,r'_l\)
likewise with the same \(L_l\). For \(\xi_l\) the angular
entries of \(Z\) on this component,
\[
              r'_l(\xi_l+c')=r_l(\xi_l+c)=a_I/n
\]
with scalars independent of \(l\). Indeed grouping the
monomials containing letter \(u'_l\) gives total \(r'_l\)
equal to a common factor times \(u'_l\). The common factor
is nonzero generically, since otherwise every \(L_l=0\).
The part of their \(Z\)-moment from outside the component
also has a common factor times \(u'_l\), and the full moments
are equal with sum \(a_I\) by the last equation of (3).
This argument requires no division by the defining character.

The \(L_l\) are generically pairwise distinct since a nonconical
branch sweeps dense target directions by scaling. Subtract the
equations divided by \(r_l,r'_l\) at two different letters.
This gives \(r'_lr'_k=r_l r_k\) for all \(l\ne k\). Hence
\(T'_I=T_I\) for \(n\ge3\) and \(T'_I=\pm T_I\) for \(n=2\).
In the first case the alternative of simultaneously negating
all \(r_l\) contradicts distinct \(L_l\). As (2) is approached,
\(T_I\) has nonzero limit by angular invertibility and
\(L_l\to0\). Therefore \(u'_l/u'_k=r'_l/r'_k\to1\).
By determinant normalization every defining letter and
character is a unit.

### Two nondefining components sharing one parent

For 58, 158 and 1258 write \(r=(r_1,r_2,r_3)\) for the
second point's determinant-one letters on the right A2,
and \(P\) for the left attachment at 5. Absorb any defining
factors into units \(c_i\). The masses at 5 and 8 are
\[
                   c_5 P\sum r_j,\qquad c_8\sum r_j^{-1}.
\]
If \(r\) has a nonzero order vector, boundedness of the second
sum forces two letters of equally smallest size, leaving just
one largest. Thus \(\sum r_j\) has a unique leading pole.
The first mass being bounded, its angular gradient on this
A2 is bounded as well. But the reciprocal sum has unbounded
gradient, since its leading two terms have a nonzero contrast
on their two coordinates. This contradicts (3).

Now \(P\) is bounded too. If \(\sum r_j\to0\), the gradient
of this defining character at the limit is nonzero, and
the bounded A2 gradient forces the same assertion about
boundedness of \(P\). Row 8 of \(M'_1 Z=\lambda\) gives
\(B'_8\to B_8\) because every term in that row is bounded
and \(Z\) has zero angular limit. Hence \(\kappa\to0\),
and \(B'_5\to B_5\ne0\). Both \(P\) and \(\sum r_j\) are
therefore units. This justifies treating the left component
alone in the next step.

### Excluding remaining poles

All individual attachments are now bounded. Suppose the
remaining component has a nontrivial order vector. In every
attached character the largest monomial pole order is positive
because the centered hull has the origin in its interior.
At the largest order among all parents, the exposed face sum
of each contributing character vanishes by boundedness.
The leading angular gradients, including unit prefactors,
sum to zero by (3). They also sum to zero with weights
\(a_i/B_i\), by \(M'_1 Z=\lambda\), since the angular part
of \(Z\) tends to zero and no entry in those angular rows
has a worse pole. If at most two parents contribute, their
leading gradients must vanish separately. Indeed their
weights are distinct by (2) and the very general choice,
including the opposite signs of the ratio for two masses.

On type A no proper exposed face sum can have a stationary
torus zero. Up to a monomial it is an elementary sum on tied
letters, of degree at most three after taking complements.
At a zero, homogeneity restores the omitted radial derivative
from the trace-zero directions. The linear case is immediate.
For a quadratic sum the partials equal the total minus each
letter, so they cannot all vanish. For a cubic sum every
letter is a root of \(X^2-e_1 X+e_2=0\) by the derivative
equations. Equal letters give nonzero value. With two different
values \(a,b\) and multiplicities \(d,e\), remove one of each.
The remaining elementary sums of degrees one and two vanish,
by the quadratic's two roots. This gives
\((d-1)a+(e-1)b=(d-1)a^2+(e-1)b^2=0\), impossible for
distinct nonzero \(a,b\) with \(d+e\ge3\).

For three parents of degrees \(1,2,n-1\), boundedness of
\(e_1\) forces at least two letters at the largest positive
pole order \(L\). Then \(e_2\) has monomial pole order \(2L\)
so at most two parents attain the maximum. For \(1,1,n-1\)
the only remaining possibility is a tie of all three. The
reciprocal sum has exposed support on the smallest letters,
disjoint from the support of either defining face. Its
gradient has a nonzero contrast there because its exposed
terms sum to zero. Cancellation is impossible.

In D the vector has simplex proper faces. For half-spin,
maximizing the signed orders with parity fixed gives either
one sign pattern or a simplex from changing one of the signs
of smallest magnitude if no order vanishes. With zero orders
it gives a half-spin set on the free positions, a simplex
through three free positions. A simplex has no stationary
torus zero by affine independence. With four or more free
positions and the vector present, a single divergent
coordinate gives a unique vector pole, impossible. The only
other possibility is D6 with two divergent positions. Their
absolute orders must agree by vector boundedness. Then both
the vector and spin have the same largest pole order, so the
vector gradient already gives a contradiction.

In the lone D5 spin case 68, four free positions leave one
divergent vector letter \(s\). The spin gradient tends to
zero by (3), since its external prefactor is a unit.
After inversion if necessary \(|s|\to\infty\), and the spin
character has the form \(s^{1/2}f+s^{-1/2}h\) for bounded
\(f,h\) independent of \(s\). Its \(s\) log derivative tending
to zero implies that the character tends to zero. Yet the
active row 6 of \(M'_1 Z=\lambda\) requires \(B'_6\to B_6\ne0\).
Indeed its entries use just that bounded character and its
bounded first derivatives times bounded defining factors and
their derivatives. This excludes the last pole.

### The finite limit

Now \(M'_1 Z=\lambda\) gives \(B'_i\to B_i\) for all \(i\),
so no attachment vanishes at the limit. On each remaining
angular component let \(m_i=D\log P'_{hi}\) at that limit,
zero when absent. Comparing the angular equations in (3) gives
\[
                         \sum_i B_i m_i=\sum_i a_i m_i=0.      \tag{5}
\]
For at most two distinct attachments these force separate
stationarity, grouping repeated characters before taking
the two rows. Independence follows as in the pole test,
using the absence of nontrivial linear relations when there
are at least three masses.

For three distinct degrees \(1,2,n-1\), (5) forces the three
gradients to be proportional, either all zero or all nonzero
by the nonzero two-column minors. In the second case each
reciprocal letter is the same affine function of the
corresponding letter by the trace-zero projections. There
are exactly two letter values. Fix their positions and vary
the ratio with determinant normalization. The second equation
of (5) requires stationarity of \(\prod_i P_{hi}^{a_i}\)
on this one-dimensional torus. It is a nonconstant Laurent
polynomial by positivity and the defining factor. Thus there
are just finitely many possible ratios, all algebraic over
\(\mathbb Q\). At each, the first equation would impose a
nontrivial algebraic-number linear relation on the masses.
This proves separate stationarity here too.

A stationary defining sum gives all root letters one. In D
with both attachments, stationary vector letters are signs.
Nonvanishing of the half-spin character forces all signs
equal, since the character is half the sum or difference of
\(\prod_j(s_j^{1/2}+s_j^{-1/2})\) and
\(\prod_j(s_j^{1/2}-s_j^{-1/2})\). Thus every D root letter
is one.

This leaves just the single \(e_2\) on five letters or
the single D5 half-spin. In either case the modulus of the
character at the limit must equal its identity value. Indeed
all other attachments have trivial root letters and hence
their original moduli, while
\[
        |x^\lambda|=\prod_i |B_i/P_i|^{a_i}
\]
has the same limit at both points by (3).

* For \(e_2\), stationarity says \(x_j(\sum x_l-x_j)\)
  is constant. If two distinct nonzero values occur, their
  multiplicities are at least two by subtracting the equations.
  With five letters the tuple up to scale is \(1,1,1,-2,-2\).
  Its normalized value has modulus \(5/4^{2/5}<10\).
* Choose chirality by inverting one D5 coordinate as needed.
  Write \(P=(A+B)/2\) with the two products above in order.
  If exactly one product vanishes, the derivative at each
  other letter forces the same sign as at a vanishing factor,
  giving trivial root letters. Otherwise set
  \(u_j=(s_j-1)/(s_j+1)\), \(v=\prod_j u_j\). Stationarity
  requires \(u_j^2=-v\), hence \(v^3=-1\), \(v\ne-1\).
  Since \((s_j^{1/2}+s_j^{-1/2})^2=4/(1-u_j^2)\), this gives
  \(|P|=16|1+v|^{-3/2}<16\).

We have proved that the second point tends to the first on
the root torus. The negative ratio in (3) is impossible.
With equal radial coordinate \(x^\lambda\), the critical
restriction of \((x^\lambda,\overline W_1)\) is locally
injective at the ordinary fold by its local normal form.
This rules out distinct points on the curve. Consequently
over a general value on any nonconical branch of (1) there
is exactly **one** critical inverse across all \(b\) slices.

## 4. A uniform lower bound by approaching the toric boundary

Here is a local proof of the needed inequality from the
[E7 facet argument](E7_ALL_BRANCH_REVIEW.md). It avoids the
problem of enumerating all stationary angular tuples.

Let \(u\) be a primitive integral covector nonnegative on
\(\Gamma\), such that the roots with \(u(\gamma)=0\) span
\(\ker u\) and \(u(\nu)>0\). Each such covector contributes
at least \(u(\nu)\) to \(m\), additively over distinct \(u\).
Indeed use monomial coordinates \((z,w)\) in which
\(x^\gamma=z^{u(\gamma)}w^{\gamma_0}\), splitting the
lattice by a vector pairing to one with \(u\). Set \(z=0\).
Then the angular derivative of \(W_1\) has rank seven at
\(w=1\) by the positive moment matrix on the roots in
\(\ker u\). Projection along \(\nu\) identifies that span
with \(\bar V\). Thus at general \(Y\) one can solve
\(\overline W_1=Y\) near such a boundary point by \(w=w(z)\)
with all letters units. On this disk \(x^\nu=z^{u(\nu)}\)
times a unit. For a small general level it has \(u(\nu)\)
distinct solutions. Distinct primitive covectors give distinct
valuation directions, so these sets are disjoint for small
level. Equivalently their orders in the level are \(u/u(\nu)\).
The degree at general level is \(m\) by active scaling. One
may choose \(Y\) general for the finitely many boundary maps
and the generic finite étale open of the combined system.

Take each coordinate covector \(\epsilon_i\) for which the
roots of \(\Gamma\) omitting \(i\) span dimension seven,
and all distinct images under the inactive Weyl group.
The first layer is invariant under this group and \(\nu\)
is fixed. Therefore the contribution of an orbit is its
size times \([\alpha_i]\nu\). Writing \(c_j\) for the
coefficient of active Dynkin label \(j\) in the resulting
bound, the [checker](tools/check_e8_all_branch.py) verifies
the two inequalities
\[
       c_j\ge25,\qquad
       \operatorname{ht}(\omega_j)/c_j\le91/48<2,
\]
where height uses **all** simple roots. Since \(\nu\) has at
least two positive integral Dynkin labels,
\[
                 m\ge50,\qquad
                 \operatorname{ht}(\lambda)<2gm=bm.           \tag{6}
\]
This bounds a leading slice degree, independently of the
number of other full inverses.

## 5. From the leading folds to ordered-pair orbits

Apply [conical inertia](CONICAL_INERTIA_THEOREM.md) on each
connected slice with its étale section at zero. The conjugates
of nonconical meridians act transitively there. Each such
meridian is a single transposition on that slice by §§1–3,
and is trivial on every other slice. It follows by the
connected graph of these transpositions that the simultaneous
action is \(S_m^b\). One can work throughout on a common
smaller good open by perturbing paths. Choose finitely many
compact based paths generating the product. The selected
sheets lift along all these paths for one sufficiently small
nonzero \(\epsilon\), by the analytic implicit theorem on (1)
after solving the radial equation and dividing the projected
equations by \(\epsilon\). Arbitrarily small perturbations in
the full target avoid further bad loci and preserve the
selected permutations. Hence a subgroup of actual monodromy
preserves \(b\) disjoint sets of \(m\) points and acts by the
whole product on these sets. Other points may move too.

### The top-form test

Use the [orbital method](DOUBLE_TRANSITIVITY_THEOREM.md), §1.
An orbital is a monodromy orbit on ordered pairs. Its incidence
matrix acts by a constant scalar on the column of inverse
pullbacks of an invariant top form \(\Omega\) on \(T\).
Here is a direct verification for this degree, valid on walls.
For a fixed first point, sum the pullbacks on its orbital
partners, viewing the sum as a differential on the first
torus. It is rational by invariance under the point stabilizer
in the normal closure. At any divisorial valuation it has
at most log poles, since each summand is a wedge of log
differentials over the extension field. This descends through
finite separable extensions by the uniformizer and residue
calculation in [the log trace proof](BLOCK_LOG_TRACE_THEOREM.md).

Over a torus prime the target is finite. A partner with
nonzero order vector has leading coefficients on which the
exposed face gradient vanishes. That face has strictly positive
height because the orbit hull contains zero in its interior.
At least one gradient entry gives a nontrivial equation
invariant in its zero set under the order scaling. Thus
the leading units **modulo that scaling** have transcendence
degree at most six. The top log residue needs seven independent
angular differentials, so vanishes. A partner with all
coordinates units is regular already. Hence the sum is regular
on the first torus. Its coefficient in the invariant volume
is Laurent, with no poles on coordinate boundaries since the
volume is a log frame there. The coefficient is constant, as
claimed. Transposes are orbital matrices as well.

Pull the column back to the scaled target of §1 and take
the \(d\epsilon/\epsilon\) residues in a common Puiseux field
over general \(Y\). For each inverse write
\(t=\epsilon^{-v}(u+\cdots)\) and \(h=\max_\mu v(\mu)\)
over the weights, so \(h\ge H\). A nonzero residue again
requires seven independent angular units modulo \(v\)-scaling.

* If \(h>H\), the exposed face gradient vanishes and the same
  argument kills the residue.
* If \(h=H\) on a positive-dimensional face, its gradient must
  be parallel to \(\lambda\). At least one weight on that
  face is outside this line since the weights have equal
  nonzero height. Thus the projected gradient gives a nonzero
  homogeneous constraint, again killing the residue.
* At an equal-height vertex its weight must be \(\pm\lambda\)
  by the leading gradient and Weyl lengths. Orient by inversion
  and put \(v\) in the nonnegative chamber by the inactive
  Weyl group. All active costs are positive. If their minimum
  \(s<1\), the first projected correction at cost \(s\) has
  to vanish. It comes from the terms of \(U\) with that cost.
  It includes a minimum active simple lowering, since the
  active label is positive. Its gradient modulo \(\lambda\)
  is a nonzero polynomial because that root omits another
  active node. This is another homogeneous constraint.
  If \(s\ge1\), height equality forces \(v=\ell\) since every
  \(a_i>0\). The inactive Weyl group fixes \(\ell\), giving
  exactly the selected orders of (1) in the original chart.

Thus outside the selected systems every residue entry is
zero. Within them, continuation about a general nonconical
branch changes just two entries. These differ since contraction
of the top form with \(\ell\) gives a nonvanishing volume on
the slice, where \(\ell\) is transverse. In fold coordinates
the inverse pullbacks have opposite nonzero leading terms of
order \(-1/2\) in a transverse target coordinate. Subtracting
the continued residue column yields a nonzero multiple of
\(e_i-e_j\) for these two labels. It remains an eigenvector
for every orbital matrix and its transpose with the respective
constant eigenvalues. The line projector commutes with each
matrix. Hence swapping the two labels preserves every orbital.

### Why the pair belongs to the actual critical prime

For precision about labels, take a small simply connected
general parameter patch off the limiting branch and its other
bad loci, near a general fold. A primitive element for the
generic inverse and rational expressions for all letters and
their inverses give a common punctured \(\epsilon\)-disk
after shrinking the patch. Avoid zeros of the leading
discriminant and denominator norms. A finite power change
kills monodromy around the puncture, and the root bound for
the coordinate polynomials gives at most pole growth. Thus
one may use convergent Laurent expansions on this patch.
The orbital identities hold there with constant matrices
and continue as identities of the residue coefficients. This
step uses no assumption about actual monodromy on the
discarded labels.

Solving the radial equation and six nonsingular slice equations
near the selected fold leaves a simple double root, persisting
as a moving ordinary fold. Its two nearby inverse branches are
the two implicit lifts just identified. They can be transported
inside this degree-two neighborhood along a path avoiding all
omitted values up to a punctured disk about a general point
of the actual branch. A meridian there exchanges them. The
moving fold has six parameters and \(\epsilon\). It sweeps
a divisor because
\((\epsilon,Y)\mapsto\epsilon^{-H}(\lambda-\epsilon Y)\)
is locally invertible for \(\epsilon\ne0\). At the general
limiting point only the initial factor \(K_0\) vanishes, with
multiplicity one. Taking initials in the full determinant
therefore identifies the genuine critical prime in input 2.
For this identification use a positive vertex slice, available
by the scaling argument in §1.

### The orbital graph

Join labels when their individual swap preserves every orbital.
The graph is invariant under ordered monodromy and Weyl
transport, which normalizes that group by equivariance.
Its connected components define a Weyl-stable intermediate
field \(L\) of \(\mathbb C(T)/\mathbb C(V)\). At the actual
fold, cyclic inertia has orbit length two on the selected
sheet and one on its component. Multiplicativity of indices
thus gives index two of that source prime over \(L\), even
if other sheets ramify simultaneously. The same holds for
each Weyl translate.

If disconnected, the graph would give
\(L\supsetneq\mathbb C(V)\), so the
[adjunction theorem](WALL_ADJUNCTION.md) would put a translate
of \(\mathcal N(K)\) inside \(\operatorname{int}(7P)\),
contrary to input 2. The graph is connected. Its swaps
generate the symmetric group preserving every ordered orbit,
so the monodromy group is doubly transitive.

## 6. From double transitivity to symmetry

By the [configuration bound](REGULAR_ALTERNATING_THEOREM.md),
a doubly transitive group with these actual disjoint subset
actions contains \(A_p\) or satisfies
\[
                            p\ge7\cdot2^{b(m-1)-5}.
\]
This step uses the published finite doubly transitive
classification, as in [Cameron, Chapter 7](https://www.cambridge.org/core/books/abs/permutation-groups/tables/AE6E9C25412917E510F18055816F8E52)
and [Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
Indeed the isolated actions are excluded by order, and the
rank-one actions with solvable stabilizers by fixing one
selected point. The other affine, projective and binary
symplectic alternatives require vector dimension at least
\(b(m-1)\) in their projective realizations.

The [toric degree bound](FACE_NONDEGENERACY_CLASSIFICATION.md)
gives \(p\le 8!\operatorname{vol}_Q(P)\).
The simple-root coordinates of \(P\) lie in the intervals
\([-a_i,a_i]\) by self-duality and dominance. The arithmetic
and geometric mean inequality and (6) give
\[
    p\le8!\left(\frac{\operatorname{ht}(\lambda)}4\right)^8
       <8!\left(\frac{bm}4\right)^8<7\cdot2^{b(m-1)-5}.
\]
At \(b=2,m=50\) the final comparison is \(8!\,25^8<7\cdot2^{93}\).
Increasing \(m\) multiplies the polynomial side by at most
\((51/50)^8<4\), and increasing \(b\) by at most
\((3/2)^8<2^{49}\). This forces alternating containment.
The [E8 odd-meridian theorem](WALL_FOLD_E8_PARITY.md) supplies
an odd element on the same ordered base, proving the claim.

## Reproduction and scope

~~~sh
python -B tools/check_e8_all_branch.py
~~~

The finite checks cover support partition, angular products,
covariance, first-layer facet contributions and numerical
inequalities. They require only Python's standard library.
The two determinant inputs and the geometric deductions
above are separate. The result does not assert that an actual
local meridian acts as just one transposition, or compute the
exact full degree \(p\) for every weight.
