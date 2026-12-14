# Growth orders of a competing critical inverse in E7

Work over the complex numbers at a mixed support of
[the E7 branch proof](E7_ALL_BRANCH.md). We compare actual
critical inverses over its selected moving fold. These
are project deductions. The first theorem strengthens a dimension
bound to an exclusion, without any condition on the sizes of
the positive labels.

**Theorem.** If a competing valuation exposes a single vertex
of the character polytope, its order is the selected one up
to sign. It gives the very same packet. Thus any second
ramified packet over the general moving branch would have to
expose a face of positive dimension.

**Further theorem (§§4–7).** At equal height \(H\), every
competitor with a gap of at least one to the next lower
weight is excluded. This covers every equal-height integral
simple-cost vector. The [no-line theorem](E7_ALL_LOCAL_LINES.md)
is used here in addition to the leading branch results.

**Combined theorem (§§8–17 and linked arguments).** The
equal-height exclusion holds even without the gap. The
combined scope at the end lists the dependencies, including
the separate D and moment-projection arguments.

This concerns a moving meridian at infinity. The packet
group theorem uses the weaker residue argument and does not
need uniqueness of the full local exchange.

## 1. The normals and a budget

Write \(S\) for the active support and \(\lambda=\sum a_i\alpha_i\).
Set \(\ell(\alpha_i)=\mathbf1_{i\in S}\), \(H=\ell(\lambda)\).
In log torus coordinates put \(F=D\chi\).
The moving branch has target
\[
               h=\epsilon^{-H}(\lambda-\epsilon Y+
                                   O(\epsilon^2)).
\]
Here the transverse coordinate of \(Y\) is general on the
selected leading branch. Write \(v\) for the limiting normal,
scaled by \(M_1 v=\lambda\), so \(\lambda(v)=0\) and \(Y(v)=H\).
The actual normal \(v_\epsilon=v+O(\epsilon)\) satisfies
\[
          \lambda(v_\epsilon)=\epsilon(H-1)+O(\epsilon^2),
          \qquad
          h(v_\epsilon)=\epsilon^{1-H}(-1+O(\epsilon)).
 \tag{1}
\]
Indeed the chosen Hessian divided by \(t^\lambda\) is
\[
  (1+\epsilon U)\lambda\lambda^t-
    \epsilon(\lambda W_1^t+W_1\lambda^t)+\epsilon M_1+O(\epsilon^2)
\]
and kills this normal. Analytic continuation of the simple fold
gives these expansions in the scaled coordinates. At a general
critical competitor, separability on its dominating critical
component implies the same normal is killed by its Hessian.
The relevant point is general on the actual branch by the rank
argument in §5 of the branch proof.

In fact \([v]\) is **general in** \(\mathbb P(\lambda^\perp)\).
On the uniform angular locus with \(\sum a_i^2/B_i=0\), the
active entries \(a_i/B_i\) vary over an open in the active
hyperplane. The inactive variation there is invertible by
\(-C_B^{-1}\sum a_i C_i\) in §2 of the branch proof. Thus the
normal map has full differential before radial restriction.
Active homotheties change only the scalar. This proves the claim
also on the selected radial component, since its homotheties
sweep a dense set. In particular we may avoid any prescribed
proper **algebraic** conditions on the normal.

Take a Puiseux competitor with a unique maximizing weight.
The leading gradient forces that weight to be \(\lambda\) or
\(-\lambda\), with height \(H\). In the latter case invert
and negate the target. A stabilizer action lets us take the
simple costs \(p_i=\operatorname{ord}(t^{-\alpha_i})\) all
nonnegative, positive on \(S\). They satisfy \(\sum a_i p_i=H\).
Use lowering letters \(x_i=t^{-\alpha_i}\), and put
\[
     f=t^{-\lambda}\chi,\qquad
     P=t^{-\lambda}D_{v_\epsilon}\chi .
\]
Here we evaluate derivatives with \(v_\epsilon\) fixed in the
torus variables. By (1) \(P\) has order exactly one and
\(x_i\partial_{x_i}P=a_i P\) at the competitor, by the Hessian
equation. Every nonconstant lowering uses at least one active
letter. Thus with \(s=\min_{i\in S}p_i\),
\[
                 p_i\le1\quad(i\in S),\qquad
                 p_i\le1-s\quad(i\notin S).
\]
If \(s\ge1\), the height gives exactly the desired order.
Otherwise put
\[
   M=\{i\in S:p_i=s\},\quad C=\{i:p_i=0\},\quad
   B=\{i\notin S:p_i>0\}.
\]
Here \(B\ne\varnothing\) and
\[
            \sum_{b\in B}a_b\ \ge\ \sum_{i\in M}a_i.          \tag{2}
\]
Indeed the inactive gain is at most \((1-s)\sum_B a_b\)
and must pay at least \((1-s)\sum_M a_i\) of active loss.

## 2. Necessary angular cancellations

The first lowering sum of \(f\) is at cost \(s\),
\[
          U_s=\sum_{i\in M} x_i\prod_D P_{iD}
\]
in leading units. The product uses adjacent components \(D\)
of \(C\) with normalized fundamental characters. Equivalently
one may center the masses and use ordinary characters.
This follows by retaining the grade-one roots of least cost.
The projected target forces \(DU_s\) parallel to \(\lambda\),
hence zero by a missing coordinate in \(B\). The Hessian
equation at cost \(s\) consequently gives
\[
                           D^2 U_s\,v=0.                       \tag{3}
\]
Here and below log differentiations of lowerings use the
corresponding signs on \(v\), immaterial to vanishing.

Every product has a zero factor by its active row. There are
at most four zero-cost nodes since \(|S|\ge2,\ |B|\ge1\).
On chains the angular factors are elementary functions,
with smooth torus zeros. To check this, at a stationary zero
of \(e_k\), homogeneity supplies the radial derivative and
each deletion has \(e_{k-1}=0\). Summing gives \(e_{k-1}=0\)
on the full list. Subtracting gives its derivatives zero too,
ending in a contradiction. The other possible component is
D4, where the attaching node is outer. By triality the sum
is \(\sum(z_j+z_j^{-1})\). Its stationary zeros are isolated
balanced signs, with invertible angular Hessian.

If a minimizing vertex has one vanishing factor, its derivative
along \(v\) vanishes by the active row of (3). Thus that factor
cannot have rank one. If smooth at its zero it must be shared
with a second minimizer by \(DU_s=0\). For a lone minimizing
vertex a stationary D4 zero also fails (3). If there are
exactly two vanishing factors with no other minimizer, the
cross Hessian requires both directional derivatives to vanish,
so both ranks are at least two. The angular components here are
independent and rank-one derivatives are nonzero for general
\(v\). The same test applies to an isolated product with no
factor shared with another minimizer.

## 3. The three arms

Normalize \(a_4=1\) just for comparisons. Positivity of the
labels on \(S\) gives
\[
\begin{array}{c|rrrrrr}
i&1&2&3&5&6&7\\ \hline
\text{lower}&1/3&1/2&2/3&3/4&1/2&1/4\\
\text{upper}&1/2&7/12&3/4&5/6&2/3&1/2 .
\end{array}
\]
These follow by comparing rows of the inverse Cartan matrix
with row 4, or by linear interpolation on each of the arms
of lengths \(1,2,3\). The lower bound is strict at each
active node off the center. When an entire arm is inactive
its lower bounds are equalities.

**One minimizer.** Three factors require node 4, with
\(B\subset\{1,6,7\}\) of size at most two. A single node
cannot pay its cost in (2). For the pair \(1,6\) use
\(a_1=1/3,\ a_6<2/3\) since only \(4,7\) are active.
For \(1,7\) use \(a_1=1/3\). For \(6,7\) use the inactive
long arm. Two factors of rank at least two require node 4 or
5 with \(|B|\le1\). At node 5 both \(6,7\) are in \(C\), and
\(B\subset\{1,2,3\}\) has sum at most \(3/4<a_5\). All
possibilities fail (2).

**At least three minimizers.** At least two zero-cost nodes
are necessary. For \(|B|\le1\) use the three smallest lower
bounds, whose sum exceeds one. Otherwise there are exactly
three minimizers, two nodes in \(B\) and two in \(C\). The
latter must be one shared edge touching all three minimizers.
For \(C=\{3,4\}\) the minimizers are \(1,2,5\) and \(B=\{6,7\}\).
For \(C=\{4,5\}\) they are \(2,3,6\) and \(B=\{1,7\}\).
For \(C=\{2,4\}\) there are only two outside contacts. No
other edge has three, and both triples violate (2).

**Two minimizers.** They must share a component of \(C\).
Otherwise each isolated product needs at least three nodes,
impossible. If \(|B|\le1\), only the pairs
\(12,16,17,27,37,67\) can have sum at most one by the table.
The pair \(67\) is adjacent. For the other five the path
between the two vertices lies internally in \(C\), so an
outside node in \(B\) has coefficient at most
\(5/6,7/12,7/12,3/4,7/12\), respectively. Each is smaller
than the active pair's sum.

Thus \(|B|\ge2,\ |C|\le3\). A shared singleton cannot suffice.
Indeed if just one minimizer has nonzero angular gradient
in its product, \(DU_s\ne0\). If neither has nonzero gradient,
both need at least two vanishing factors and the three
available nodes would have to be singletons. The mixed row on
either private singleton then violates (3). Consequently the
shared component has rank two or three, both products vanish
there, and any other factors are nonzero.

If both attach at the same node and have no further factor,
the sum is \((x_i+x_j)P_*\) in uncentered letters. The
angular gradient gives \(x_i+x_j=0\), then (3) gives
\(v_i=v_j\), impossible. With an extra factor the shared
node must be 4 and the common component has two nodes.
The minimizing pair is \(23,25\) or \(35\), the other
neighbor of 4 is in \(C\), and \(B\) is \(67\) or \(17\).
Its sum is at most \(7/6\), less than each pair's sum.

For distinct attachments one end is defining. Orient it as
\(e_1\). At a common zero the two angular gradients must be
proportional. For \(e_1,e_2\) they are represented by
\((z_j),(-z_j^2)\), already of sum zero. This is impossible.
For \(e_1,e_{d-1}\) on \(d\) letters the vectors are
\((z_j),(-z_j^{-1})\), so all letters agree up to sign.
Only finitely many angular ratios remain, and the active row
in (3) excludes their nonzero defining gradients for general
\(v\). This completes the exclusion of \(s<1\).

The same-order comparison in §3 of the branch proof now
applies to the leading points. The general leading fold has
a unique continuation on the critical locus by the implicit
theorem there. The opposite order gives the same packet when
twisted inversion is present. Otherwise the opposite radial
sign was already included in that comparison.

The [second check](tools/check_e7_all_local.py) enumerates all
supports of size at least two and uses weaker conditions than
the arm argument. It applies (2) coefficientwise in the labels.
After excluding solitary singleton factors, lone minimizing
products covered by §2, and two identical single attachments,
it leaves just eight incidences of opposite defining endpoints
on A2 and one on A3. These all fail the last gradient test.
No table of highest weights is needed.

```sh
python -B tools/check_e7_all_local.py
```

## 4. What the differential identity gives for other orders

We use the full log torus again, and take an arbitrary fixed
Weyl coordinate frame. Write the competitor and its target
\[
 t=\epsilon^{-p} u_\epsilon,\qquad
 \epsilon^H h=\eta+\epsilon y+O(\epsilon^2),\qquad
 u_\epsilon=u+o(1),
\]
where \(\eta\) is the transformed \(\lambda\). Modulo \(\eta\),
the vector \(y\) ranges over the leading hypersurface \(\mathcal Y\)
with general projective normal \([v]\in\mathbb P(\eta^\perp)\).
These leading coefficients can be taken over a finite extension
of the hypersurface field. We use \(d\) for differentiation
over the constants in that field, fixing \(\epsilon\), and
a dot for \(\epsilon\partial_\epsilon\). Put
\(G=\epsilon^H\chi(t)\) and \(L=\log(u_\epsilon/u)\).
From \(d\chi=h\cdot d\log t\) we have
\[
 (\dot G-HG)=(\eta+\epsilon y+\cdots)\cdot(-p+\dot L),
 \qquad dG=(\eta+\epsilon y+\cdots)\cdot(d\log u+dL).
\]
Thus \(G\) has no negative powers, \(G_0=\eta(p)/H\) and
\(\eta\cdot d\log u=0\). The coefficient of order one gives
\[
                d(G_1-\eta\cdot L_1)=y\cdot d\log u .
 \tag{4}
\]
This works with fractional powers and even when the exposed
height is strictly greater than \(H\).

Let \(S_0\) be the image closure of \(u\) and let
\(T_u\subset\eta^\perp\) be its log tangent space at the
general point. If \(\dim S_0=d_0<5\), each general fixed-\(u\)
fiber projects to a \((5-d_0)\)-dimensional variety on
\(\mathcal Y\) in a translate of the \((6-d_0)\)-space
\(T_u^\perp\) in the quotient by \(\eta\). Indeed (4)
gives \(dy\wedge d\log u=0\) with the pairing understood.
Taking one fiber tangent and one arbitrary tangent proves
the affine-space assertion by separability.

### A stronger consequence with a gap in the heights

Suppose the exposed height equals \(H\) and every lower
weight has height at most \(H-1\). This includes all
equal-height integral simple costs. In the fixed log source
chart write
\[
     \epsilon^H\chi(\epsilon^{-p}x)=
        \psi_0(x)+\epsilon\psi_1(x)+o(\epsilon),
        \qquad g_j=D\psi_j .
\]
Then \(g_0(u)=\eta\) and
\(g_0(u_\epsilon)-\eta=O(\epsilon)\). Along the arc, the
log gradient of \(\psi_0-\eta\cdot\log(x/u)\) has order at
least one. Its dot derivative along the arc has order
strictly larger than one since \(\dot L=o(1)\).
The same argument applies to \(v\cdot g_0\), by
\(D^2\psi_0(u_\epsilon)v=O(\epsilon)\) from the common
Hessian kernel. Taking the order-one coefficients yields
\[
         G_1-\eta\cdot L_1=\psi_1(u),\qquad
                  v\cdot y=v\cdot g_1(u).
\]
Consequently \(r=y-g_1(u)\), read modulo \(\eta\), is in
\(T_u^\perp\) by (4) and satisfies \(v\cdot r=0\).

If \(v\notin T_u\), the tangent space of the projected fiber
is exactly \(T_u^\perp\cap v^\perp\) by dimension, and contains
\(r\). Thus the Euler vector field centered at \(g_1(u)\)
is tangent along an open of that fiber. Its closure is a cone
about that point. For instance the centered Euler derivation
preserves the vanishing ideal and separates homogeneous terms
by interpolation. Since the fiber is positive dimensional,
\(\mathcal Y\) contains a line through its general point.

For an exposed face of dimension \(c\ge2\), let \(J\) be its
space of weight differences. The [face bound](ONE_WALL_SINGLE_FOLD.md)
used in §5 of the branch proof makes the condition
\(g_0\in\mathbb C^\times\eta\) of codimension at least two.
This uses the fact that a mixed E7 weight is not parallel
to a root. The condition only constrains the \(c\) angular
letters of \(J\). Fixing the scale to \(g_0=\eta\) removes
another dimension by homogeneity, so \(d_0\le4\).
The angular image of \(S_0\) has dimension at most \(c-2\).
The union of its log tangent spaces has dimension at most
\(2(c-2)\). But \(v\) restricts to a general direction in a
space of dimension \(c-\mathbf1_{\eta\in J}\). In particular
\(v\notin T_u\) is guaranteed for \(c=2\), and for \(c=3\)
when \(\eta\notin J\).

## 5. The leading branch has no covering lines for defining attachments

This statement applies to the 60 mixed supports with only
defining components in the [attachment table](E7_ALL_BRANCH.md).
It uses their simultaneous orientation. Use the leading map
\(W_1=DU\) on one fixed radial level and identify the
projected branch with \(\mathcal Y\), allowing the harmless
overall sign. A line through its general point lifts rationally
to the critical slice on the root torus, by generic uniqueness
and separability in §3 of the branch proof. In particular the
root letters are rational in an affine line parameter \(t\).
The **unprojected** \(W_1\) on that lift is affine linear too.
Indeed
\[
            dU=W_1\cdot d\log x=\overline W_1\cdot d\log x
\]
because \(x^\nu\) is constant. The right side has at most
simple poles at finite points, where the exact differential
has zero residues, and at most a double pole at infinity.
Thus \(U=\ell(W_1)\) is affine linear, giving the missing
radial coordinate.

Write \(a_h=\sum_{i\in I_h} a_i\) on a chain with \(n_h\)
letters and parents \(I_h\). In the linear coordinates of
the branch proof set \(T_h=\sum_{i\in I_h} B_i\) and
\(\sum_l r_{hl}=T_h\). Near the general critical point
these linear forms are nonzero and their ratios reconstruct
the root letters. The logarithm of the radial monomial
\(x^\nu\), up to the common positive factor between \(\nu\)
and \(\lambda\), has the differential of
\[
       \sum_i a_i\log B_i-\sum_h a_h\log T_h+
                       \sum_{h,l}(a_h/n_h)\log r_{hl}.
\]
Differentiate along the ambient direction \(\lambda\). The
critical condition becomes
\[
        \Phi=\sum_i a_i^2/B_i-\sum_h a_h^2/T_h+
                      \sum_{h,l}(a_h/n_h)^2/r_{hl}=0.          \tag{5}
\]
Combine terms with identical denominators and discard zero
coefficients. In particular a single private chain at \(i\)
cancels the corresponding \(B_i\) term.

There is no proper, nonempty identically zero subsum on the
general selected component of (5). In fact every linear
relation with constant multipliers is proportional to (5).
By scaling we may work on the full first critical component.
At angular identity, \(r_{hl}=T_h/n_h\) and
\(\sum_i a_i^2/B_i=0\). The unprojected \(W_1\) gives local
coordinates there, since \(M_1\) is invertible at the general
reciprocal point. A relation vanishing on this component has
differential proportional to \(d\Phi\). Varying contrasts at
fixed \(B\) first forces equal multipliers within each chain.
Then use a contrast with nonzero square sum. Its second
derivative in (5) is nonzero. Since the two equations vanish
on the same smooth germ, their second derivatives on this
tangent agree up to the same proportionality factor as their
first differentials. Thus the multipliers agree across all
chains. After subtracting this multiple of (5), only a
function of \(B\) remains. The projection to \(B\) is
dominant since the angular part in (5) varies and its second
derivative is nonzero at the reciprocal point. The remaining
reciprocals of distinct linear forms in \(B\) are independent
by their poles. This proves the assertion.

On the proposed line every denominator in (5) is affine
linear. Grouping by its logarithmic slope at the general
point gives a vanishing subsum for each slope by partial
fractions, including the constant part. Thus all remaining
denominators have one slope. Every \(r_{hl}\) occurs and hence
every \(T_h\) scales by that common affine function. Any
canceled \(B_i\) equals the \(T_h\) of a private chain.
Therefore all of \(W_1\) scales. The level \(x^\nu\) would
scale by its strictly positive degree \(H_0\), forcing the
line to be constant. This proves the no-line assertion.

The [remaining no-line argument](E7_ALL_LOCAL_LINES.md)
covers the other 43 mixed supports using rational valuations of
the lifted line. Thus §4 excludes equal-height competitors on
**every mixed support** with a gap of at least one and
\(v\notin T_u\), in particular the indicated two- and
three-dimensional faces.
The equal-height edge is separately excluded by the rational
string test in §5 of the branch proof, since its two-letter
Hessian is nonsingular and a general \(v\) does not annihilate
the edge span.

## 6. Excluding the tangent alternative with a gap

**Theorem.** On every mixed support the extra critical inverse
of §4 is impossible if its exposed height is \(H\) and every
weight off that face has height at most \(H-1\). In particular
this deals with all equal-height integral simple costs.

Move its valuation \(p\) to the dominant chamber, keeping
\(\eta\) as the transformed leading target. The vertex, edge
and nontangent cases are already settled. Write \(C\) for
the zero-cost nodes. The active components of \(C\) are those
containing a node of \(S\). Their simple roots span \(J\), the
space of face differences, of dimension \(c\). The face
character is a monomial times the product of the corresponding
Levi characters.

All positive simple costs are one. In fact as in §1, after
dividing by the highest monomial the scalar \(D_{v_\epsilon}\chi\)
has order one. Its \(i\)-th log derivative in lowering letters
at the competitor equals \(a_i\) times that scalar. For each
positive-cost node \(i\) there must therefore be a lowering
involving \(i\) at cost one. Each connected component of the
lowering support contains an active node, by restriction to
that subdiagram. Follow a simple path from one such node to
\(i\) in this support. The prefix ending at the first positive
cost is itself an available lowering. Indeed this path sum is
a positive root pairing positively with \(\lambda\). By the
gap that cost is at least one, so the first such node must
be \(i\). Thus an inactive positive-cost node neighbors
an active component of \(C\).

### A dimension constraint from the order-one coefficient

Set \(V_0=\operatorname{ann}(J,\lambda)\) of dimension \(6-c\).
All top weights kill \(V_0\), so \(g_0\) takes values in
\(V_0^\perp\) and \(\eta\) does too. In the notation of §4,
\[
               y|_{V_0}=g_1(u)|_{V_0}.
\]
The left side is dominant in \(V_0^*\), since the projective
normal is general in \(\mathbb P(\eta^\perp)\). The right
side thus defines a map of generic rank \(6-c\) on \(S_0\).
In the tangent case \(v\in T_u\) its derivative kills \(v\).
Indeed pair the full Hessian equation against \(V_0\) and
take its first coefficient, using that the zeroth Hessian
kills \(V_0\) identically. Over a fixed general \(u\), the
projective directions \([v]\) therefore lie in a projective
space of dimension \(d_0-(6-c)-1\). They have dimension
\(5-d_0\) since the projective normal map is generically
finite. Hence
\[
              c\ge 12-2d_0.
\]
With \(d_0\le4\) the only possibilities are \(d_0=3,c=6\)
and \(d_0=4,c\ge4\). This uses the full order-one equation,
which is stronger than closedness in (4).

Here is the complete diagram input for these possibilities.
Write \(S@C\) with digits denoting nodes. Impose
\(\sum_{i\notin C} a_i=\sum_{i\in S}a_i\) with all active
labels positive and the neighbor condition above. In the
[checker](tools/check_e7_all_local.py) equality is possible
exactly when the linear difference on active Dynkin labels
has both signs or all its coefficients are zero. The counts
by \(c\) and number of active components are

| \(c\) | one | two | three |
|---|---:|---:|---:|
| 4 | 7 | 19 | 7 |
| 5 | 2 | 11 | 5 |
| 6 | 0 | 1 | 0 |

The row of rank six is \(17@123467\), with components \(1234,67\).
Both are chains with a single active endpoint. The connected
active cases are given below. A listed single component can
coexist with unused zero-cost nodes.

| Face character up to monomials and duality | Configurations |
|---|---|
| complete homogeneous | \(13@3456,67@12456,27@34567\) |
| D4 vector multiple | \(127@2345\) |
| D5 spin multiple | \(27@12345\) |
| A4 supported at 2 | \(57@3456\) |
| A4 supported at 1,2 | \(137@1345\) |
| A4 supported at 2,4 | \(57@14567,157@4567\) |

The A4 indices in this table are local chain positions.
No bound is placed on either positive label.

### The zero value

Suppose \(\psi_0(u)=0\). Exactly one factor \(H_*\) vanishes,
and its gradient is nonzero since \(g_0(u)=\eta\ne0\).
The target \(\eta\) lies in that component's difference space.
Its rank \(m\) is at least two, since \(\eta\) is not
root-parallel. An endpoint chain of rank at least two cannot
serve here in the tangent case. Indeed the character is a
complete homogeneous function \(h_d\), with all zeros on all
faces smooth. For this last statement use
\[
     \sum_j\partial_j h_d=(d+n-1)h_{d-1},\qquad
     \partial_j h_d=h_{d-1}+x_j\partial_j h_{d-1}
\]
on \(n\) nonzero letters and descend in degree. Faces use
subalphabets. The projectivized gradient thus has finite fibers
on the face torus. The weight evaluations give a base-point-free
linear subsystem on its projective toric closure, since on
each stratum the radial and angular rows detect value and
derivatives. Finiteness follows by ampleness. The angular point
would be fixed, incompatible with the general restriction of
\(v\) to the component being tangent. This handles \(c=6\)
when \(\psi_0=0\).

For \(d_0=4\), the angular locus on this vanishing component
must have dimension at least \(m-2\), allowing every other
angular variable and removing the radial scale. On it \(H_*=0\)
and its differential is nonzero in direction \(\eta\) as a
covector. Thus the monomial in direction \(\eta\) is constant
there by differentiation. More explicitly, pass to a lattice
containing the angular weights and take its primitive vector
in the direction of \(\eta\). Its log differential annihilates
all tangents to the angular locus. In characteristic zero
the corresponding monomial is constant on each irreducible
component. On this coset of a torus of dimension \(m-1\) all
tangent derivatives of \(H_*\) vanish along a locus of
dimension at least \(m-2\). If the restriction is nonzero
this requires a repeated factor in its Laurent polynomial.
The simple projected edges below ensure nonvanishing as well.
The arguments apply on finite isogenies by étaleness.

Unless \(\eta\) lies in a root plane this is impossible.
Project the component weight polytope modulo \(\eta\).
An edge of the projection lifts to a face of dimension at
most two, which must be an edge since a two-face contains
two independent root directions. Vertices lift uniquely
since \(\eta\) is not root-parallel. Thus every projected
edge polynomial is a simple string also after the nonzero
coefficient rescaling from the monomial level. This excludes
a repeated Laurent factor by the edge test. Here a root
plane means the span of two roots.

The only mixed supports in a root plane are 13 and 16.
Indeed in an A2 or orthogonal root plane put the vector
between two successive root rays, choosing the nearer one
first. Its expression is \(s\alpha+t\beta,\ s\ge t\ge0\)
for these roots. Send \(\alpha\) to the highest root
\(\omega_1\), then make \(\beta\) dominant off node 1.
The resulting second root has fundamental coordinates
\(-\omega_1+\omega_3\) or \(-\omega_1+\omega_6\),
respectively, as checked over all 126 roots. Thus the vector
is already dominant. In a mixed support \(s>t>0\).

The inventory at \(c\ge4\) for those two supports is
\(13@3456,16@12456,16@123567\). Only the last has a
non-endpoint possibility, the middle label of the A3 on
\(567\). Use A3 as D3, with this label the vector one.
The roots of the plane inside this component must be
orthogonal by the support test. In three vector coordinates
the direction is therefore proportional up to signs and
permutations to \((a,b,0)\) with \(a>b>0\) integral.
On its monomial level put
\(z_1=c_1 t^b,\ z_2=c_2 t^{-a}\) and use \(z_3\) free.
The character of vector multiple \(d\) is a polynomial
in \(X_i=z_i+z_i^{-1}\) with top homogeneous part
\(h_d(X_1,X_2,X_3)\). Indeed its generating series is
\((1-u^2)/\prod_i(1-uX_i+u^2)\), by symmetric traceless
tensors. As \(t\to\infty\), putting \(X_3=X_2 Z\) and
dividing by \(X_2^d\) gives the simple string \(h_d(1,Z)\)
in the limit. Hence all \(X_3\) roots are generically simple
and avoid \(\pm2\). The coefficient at \(z_3^d\) is one,
so there is no parameter-only factor. This again excludes a
repeated factor. It finishes the zero value.

### The nonzero value

Now every angular factor \(H_*\) has a fixed log moment
\(D\log H_*=\tau\), with rational \(\tau\), since
\(\psi_0(u)=\eta(p)/H\). A rank-one component costs at least
one dimension, and every component of rank \(m\ge2\) costs
at least two by the unchanged-edge argument in
[the one-wall proof](ONE_WALL_SINGLE_FOLD.md). Indeed a
hypersurface fiber would force a repeated factor after
subtracting a single monomial, since \(H_*/x^\tau\)
would be constant there. The angular constraints on different
components are independent, and the radial scale is fixed too.
This rules out \(d_0=4\) with several components.
At \(c=6\) both endpoint moments have finite fibers by the
gradient argument above. Thus only the connected column
remains, requiring a fixed-moment locus of dimension \(c-2\ge2\).

We give a useful **boundary criterion**. On an irreducible
fixed-moment locus of dimension at least two, with \(H_*\ne0\),
take the projective closure in the weight monomials and
normalize it. Passing to the lattice generated by differences
only costs a finite isogeny. At a general point of a boundary
divisor, the face value is nonzero unless the point is a
singular zero of the face character. Indeed the moment equations
\(\sum_\mu (\mu-\tau)m_\mu x^\mu=0\) extend as linear
equations in projective coordinates. A finite set of singular
zeros cannot contain the image of a divisor since normalization
is finite. If every proper face has only finitely many singular
zeros, all ratios \(x^\mu/H_*\) are then regular at every
prime divisor. For the torus itself, the identity
\(H_*^N=c_\tau x^{N\tau}\) with \(c_\tau\ne0\) precludes
any limiting zero after clearing denominators. In projective
coordinates divide both sides by the same monomial of degree
\(N\) and increase \(N\) so the right side uses only weight
differences. Thus the identity persists on the torus of the
closure. All the ratios are then constant by normality and
properness, impossible in positive dimension.
The same proof works if any larger singular strata can be
shown separately to avoid the general boundary divisors.

For D4 vector multiples and D5 spin multiples all proper
active diagrams are endpoint chains or D4 with a multiple
of a vector label after triality. The singular zeros of a
D4 vector multiple are finite. In the \(X_i\) above, pin the
coordinates with \(z_i=\pm1\). On every other coordinate
the ordinary partial derivative must vanish. Their top parts
are the derivatives of \(h_d\) in just the free variables.
They have no common projective zero by the preceding
complete-function argument applied on the nonzero subalphabet.
Thus the affine system is finite. This reasoning works for
D3 as well.

For the three A4 rows, a proper connected face of rank at
most two has finite singular locus by reducedness. Rank-three
chains have one or two positive labels. Single labels give
complete functions or D3 vector multiples. The next section
proves finiteness for two labels. A product of two rank-one
strings has only finitely many singular zeros. The remaining
product case occurs at support \(2,4\) on A4 with node 3
removed. Its boundary is treated below.

## 7. Two A-type boundary checks

### A3 with two labels

On four letters the alternating numerator of the Schur
character has two consecutive exponents because one label
is zero. Shift all exponents by the same integer to make
a consecutive pair \(0,1\), using duality if necessary.
Write the set as \(0,1,k,l\), where \(k\ge2\) and either
\(l>k\) or \(l<0\). Up to a unit the character is the
determinant of the four evaluation columns divided by
Vandermonde. At coincidences use consecutive derivative
rows at a repeated letter, as follows by Taylor expansion.
Equivalently the columns are the four Laurent monomials
modulo the monic polynomial with the letters as roots counted
with multiplicity. We prove finiteness of singular zeros
modulo overall scaling.

At rank three let \(F\) be the unique projective combination
vanishing on those four letters with their multiplicities.
At any simple letter where \(F'\ne0\), the left kernel
coefficient of that row must vanish. Indeed vary that one
letter in the confluent determinant and use singularity
of the character. If there were at most one multiple root
among the letters, of multiplicity at most two in \(F\), the
left kernel could be supported on at most the value and
first derivative rows at that letter. Those rows are independent
by \(1,x\). Thus \(F\) has a triple root or at least two
distinct multiple roots. The triple-root equations have rank
three at any prescribed letter by the Vandermonde in the
exponents, leaving at most one parameter. For two distinct
multiple roots the differential of a varying projective \(F\)
vanishes in value at both roots, by differentiating the
root identities. These are two independent conditions by
\(1,x\). In characteristic zero this again gives dimension
at most one in projective coefficient space. In this argument
the map from combinations with marked roots to combinations is
generically separable with finite fibers, so the two linear
conditions really do bound the dimension of the image. The
letter choices over any \(F\) are finite, so scaling leaves
dimension zero.

At rank two, all letters are roots, with multiplicities, of
\(x^k-Ax-B\), and \(x^l\) agrees with an affine function on
them. A positive-dimensional family modulo scaling would give
general \(A,B\), since the fibers over \(A,B\) are finite.
Then \(k\ge4\) and the roots are distinct. The polynomial has
full symmetric monodromy. At fixed general nonzero \(A\) the
map \(x\mapsto x^k-Ax\) is connected and has distinct simple
finite branch values, so finite loops give a transitive group
generated by transpositions. Thus the affine agreement on
four roots holds on every four roots, and consequently on all
roots together. For \(l>k\) this is impossible by reduction
modulo \(x^k=Ax+B\). All contributions have positive integral
coefficients in \(A,B\), and some term has degree at least
two in the remainder. Write \(l=qk+r\) with \(0\le r<k\).
If \(r\ge2\) use \(B\) for all reductions. If \(r=1,0\)
use \(Ax\) once or twice respectively. For \(l<0\), let
\(B\to0\) with fixed nonzero \(A\). Two distinct nonzero
limiting roots bound the affine function while the power
diverges at the root tending to zero. This proves finiteness.

### The product face in A4

Write its two factors as \(f=h_d\) on three letters and
\(g=h_e\) on two letters in suitable orientations, \(d,e>0\).
The only positive-dimensional singular locus is the union
of curves \(f=g=0\). With lowering variable \(\delta\)
at node 3 the normalized A4 character begins
\[
            fg+\delta\big(Lfg-h_{d+1}h_{e+1}\big)+O(\delta^2).
\]
Highest monomials are stripped in this formula. The Weyl
numerator through one use of the missing inactive node has
just the identity and its reflection in the relative expansion,
which raises each adjacent label by one. The denominator gives
the multiple \(Lfg\).

If a boundary divisor maps to a curve of singular zeros,
its general point is general on one of these curves.
The moment equations in the two tangential systems force
\(f,g=O(\delta)\). For example differentiating in a direction
where the derivative of \(f\) is a unit gives
\(g=O(\delta)+O(fg)\), and likewise for \(f\).
Here local coordinates can use the Levi letters and the
primitive missing lowering, since these span the root lattice.
The next two complete functions are generically nonzero on
the curve. In two letters the adjacent strings have no
common zero. In three letters \(h_d=0\) is a smooth irreducible
projective curve, and \(h_{d+1}\) does not vanish identically
there, as seen at any point on a coordinate line.
The constant \(H_*/x^\tau\) on the original fixed-moment
locus now forces \(h_{d+1}\) to be a monomial times a constant
on that curve in the torus, after clearing rational powers.
Indeed the missing-letter order is exactly one and cancels
on both sides, and the two-letter ratio is fixed.
But \(h_{d+1}\) has a zero there by projective intersection,
with none of its intersections on a coordinate line by the
adjacent strings. This is impossible. The boundary criterion
therefore applies also in this last case. This finishes §6.

## 8. Two restrictions without the gap

The next arguments use both the no-line theorem for \(\mathcal Y\)
and [the no-line theorem for its normalized dual](E7_ALL_DUAL.md).
Keep the normalization of §4, write \(T=T_u\), and let \(H'\)
be the maximum competitor height. The normal is normalized by
\(y(v)=-H\). We need the same distinction between \(v\in T\)
and \(v\notin T\), but no longer have the order-one identities
from the gap.

* If \(v\in T\), then \(d_0\ge4\). Over a general fixed \(u\)
  the covector \(y|_T\) is fixed by (4), so \(v\) lies in an
  affine space of dimension \(d_0-1\) in \(T\). It varies in
  dimension \(5-d_0\) there. For \(d_0=3\) this would fill an
  affine plane through the general point of the normalized
  dual, excluded by the dual theorem. Lower dimensions are
  impossible already by counting.
* If \(v\notin T\), the vectors \(v\) at fixed \(u\), together
  with \(T\), span **all** of \(\eta^\perp\). Indeed for
  \(d_0<5\) the fixed-\(u\) fiber in §4 is a hypersurface
  in an affine space directed by \(T^\perp\), with normal
  the restriction of \(v\) to that space. These normal directions
  are dominant in \(\mathbb P(\eta^\perp/T)\). Otherwise a
  general fiber of the projective Gauss map is positive
  dimensional and open in a linear space, giving lines
  through general points of \(\mathcal Y\). To see linearity,
  choose local normal representatives \(n\) on the image
  of rank \(r\). The support value \(n(y)\) is constant along
  a general Gauss fiber by differentiation, so locally it is
  a function \(b(n)\). The \(r+1\) independent affine equations
  \(n(y)=b,\ dn(y)=db\) then cut a space of exactly the fiber
  dimension. All derivatives here are taken on the affine
  span using a fixed origin. For \(d_0=5\) the span follows
  immediately from \(v\notin T\).

Here is the derivative consequence in the second case. Pair
\(F\) against any fixed log direction \(w\). For a height
\(h>H-1\) assume \(w\) kills all weights of height strictly
above \(h\). Write \(G_h\) for the unscaled log gradient
of the character sum of height exactly \(h\).
Then
\[
     w\cdot G_h(u)=
         \begin{cases} w\cdot\eta&h=H,\\0&h\ne H,\end{cases}
       \qquad
           D(w\cdot G_h)(u)\in\mathbb C\eta .                  \tag{6}
\]
The first equality is coefficient comparison, with
\(w\cdot\eta=0\) necessarily if \(h<H\).
It implies that the derivative kills \(T\). The leading
Hessian equation paired against \(w\) says that the same
derivative kills each \(v\) over \(u\), proving (6).
In particular \(D G_{H'}(u)=c_*\eta\eta^t\). Euler's
identity gives
\[
             c_*\,\eta(p)\,\eta=H'G_{H'}(u).
\]
At excess height \(H'>H\) this forces a **zero** leading
Hessian whenever \(\eta(p)\ne0\). At equal height it forces
\(\eta(p)\ne0\), with nonzero leading character value, and
the entire logarithmic Hessian of that face character vanishes.
Indeed its value is \(\eta(p)/H\) and \(G_H(u)=\eta\).
Furthermore, at equal height the intermediate rows
\(H-1<h<H\) in (6) have **zero derivative**, by pairing
with \(p\).

## 9. The tangent case cannot occur at equal height

Assume \(H'=H\). An edge was already excluded by its
two-letter Hessian and a vertex by §§1–3. Thus \(c\ge2\)
and the face bound from §4 gives \(d_0\le4\). If \(v\in T\)
we have \(d_0=4\). The arguments of §6 about the leading
angular moment locus still apply, but the list of supporting
diagrams must be justified anew.

### Zero leading value, by a root-plane argument

As in §6, the singular locus on a monomial level would require
a repeated factor after projection along \(\eta\). There is
a useful strengthening of that argument. A mixed \(\eta\)
lies in **at most one** plane spanned by roots. Indeed two
distinct such planes through it would generate a rank-three
root subsystem. In \(A_1^3\) or \(A_2+A_1\) their nontrivial
intersection is root-parallel. In A3 use the sum-zero
realization with roots \(e_i-e_j\). The planes are the
triples with one coordinate zero, or opposite-pair planes
indexed by partitions into two pairs. The only nonroot
intersection comes from two different partitions. It has
coordinates proportional to \((1,1,-1,-1)\) up to permutation,
an equal sum of orthogonal roots. Its dominant E7 support
is the single node 6 by the calculation of §6.

Thus all possibly nonsimple projected edges have the **same**
direction, the projection of that unique plane. The projected
polynomial is nonzero since vertices lift uniquely. Each
edge of a repeated factor's Newton polytope must contribute
an edge in its direction to the projected sum. Indeed choose
a general functional in the relative interior of the normal
cone of that edge, so other summands expose only points or
parallel edges. The sum's edge polynomial would then have a
repetition. Hence a repeated factor can only have a segment
as Newton polytope. An irreducible such factor is a binomial,
so it imposes a second constant monomial independent of
\(\eta\) on the angular locus. Its differential must annihilate
\(v\in T\), impossible for general projective \(v\) in
\(\eta^\perp\). This proves the zero-value exclusion at
every equal-height order.

### Nonzero leading value, by path capacities

The angular moment constraints and \(d_0=4\) force a single
active component of \(C\), of rank \(c\), with angular
locus of dimension \(c-2\). Its tangent directions have to
supply the general restriction of \(v\) in dimension \(c\)
since \(\eta(p)\ne0\). Thus \(c\ge4\).

To bound the possible labels on that component, use
\(P=t^{-\lambda}D_{v_\epsilon}\chi\) in the dominant frame.
As before, each positive-cost letter is used in some lowering
of cost at most one, so every such cost is at most one.
A positive-cost active node with no zero-cost neighbor has
cost **exactly one**. Its earliest lowering sum is \(x_i\)
times the entire face sum, since it is isolated from \(C\).
In the \(i\)-row of the equation \(D_i P=a_i P\), the
corresponding earliest scalar coefficient, apart from the
nonzero lowering and the highest monomial, is
\[
                    v\cdot G_H(u)-\alpha_i(v)\psi_0(u)
                       =-\alpha_i(v)\psi_0(u)\ne0 .
\]
Here \(\psi_0\) denotes the leading character as in §6.

For each positive-cost inactive letter take a path inside
such a lowering to the nearest used active node, with no
intermediate active node. The sum of the positive costs on
that path is at most one. It therefore cannot end at an
isolated active node of cost one. Take also the singleton
budgets for positive active nodes. Any subcollection of the
chosen paths and singletons covering all positive nodes gives
the necessary inequality
\[
                   H\ \le\ \sum_D \max_{i\in D} a_i ,
\]
with \(D\) the positive nodes in each chosen budget.
The checker upper-bounds each maximum separately in every
Dynkin-label coefficient and tests **all choices** of the
paths. This is a necessary test only, allowing extra rows.
It retains the following active components.

| Rank and number of labels | Number retained | Possibilities |
|---|---:|---|
| 4, one | 57 | A4 or a D4 outer label |
| 4, two | 7 | A4 at 1,2 or 2,4 up to reversal |
| 5, one | 8 | A5 at 1 or 2 up to reversal, D5 vector or half-spin |

Every row except A5 at 2 has already been excluded by
the boundary criterion of §§6–7. D5 vector multiples have
only endpoint-chain proper connected faces. In the A5
case the angular moment locus would have dimension three,
so it suffices that the singular zeros on proper faces
have dimension at most one. The only additional face to
check is an A4 rectangle at node 2, up to reversal.

Here the five-letter exponents of §7 are \(0,1,2,k,k+1\)
with \(k\ge4\). At evaluation rank at most three, the
residues of the last two monomials modulo the five-letter
root polynomial must have degrees at most two. Thus the
residue of \(x^k\) has degree at most one by multiplication
by \(x\), and the letters are roots of \(x^k-Ax-B\).
This gives dimension at most one after scaling.
At rank four, let \(F\) be the unique combination as in §7.
If it has two distinct marked multiple roots, their two
independent value conditions on differentials give projective
dimension at most two. A single marked triple or higher
root gives the same bound by three independent confluent
conditions with the root allowed to move. If neither occurs,
the left-kernel support argument of §7 is impossible, since
even the first two monomials give independent rows at a
double letter. In every case scaling leaves dimension at
most one. This proves the last required boundary bound.

Thus **all** equal-height tangent cases are excluded, including
fractional costs. The additional finite checks of §§8–9 use
the same script as §3.

## 10. Two further exclusions for non-tangent equal-height orders

At this point \(d_0\le4\) still holds. The annihilator of
the weights **strictly above \(H-1\)** must lie in \(T\).
Indeed any such \(w\) lies in \(\eta^\perp\), and at order
one \(w\cdot y=w\cdot G_{H-1}(u)\). If \(w\notin T\), this
equation on the translated affine space of §4 fills out
a hyperplane by dimension, contradicting the no-line result.
We cannot infer that the annihilator is zero when \(T\ne0\).

### Complete functions at a real log moment

In fact a connected component of the exposed face cannot be
an A-chain with one positive label at an end, in any orientation.
For two letters this is the edge test. Here is a new argument
for \(N\ge3\). Write \(h=h_d(x_1,\ldots,x_N)\) for the complete
function, \(d>0\), and suppose \(h\ne0\), its log moment \(\tau\)
is real and its log Hessian is zero. It suffices that these hold
on the determinant-one torus, since homogeneity fixes the total
moment at \(d\) and kills the radial Hessian rows. The hypotheses
hold here by (6) and rationality of the leading moment.

For \(x_i\ne x_j\), the complete-function generating series gives
\((x_i-x_j)\partial_{ij}h=\partial_i h-\partial_j h\).
The Hessian condition thus reads
\[
                x_i(1+\tau_i)\tau_j=x_j(1+\tau_j)\tau_i .
\]
This holds also for equal letters by symmetry. A zero moment
entry forces all zero and a \(-1\) entry forces all \(-1\),
both impossible. Equal letters give \(\partial_{ii}h=2\partial_{ij}h\)
by the same series, hence \(\tau_i(\tau_i+1)=0\), also excluded.
Rescale to get distinct nonzero real letters
\(x_i=\tau_i/(1+\tau_i)\).

Put \(D(t)=\prod_i(t-x_i)\). The polynomial part at infinity
of \((1-t)t^{N+d-1}/D(t)\) is
\[
                   R(t)=(1-t)h_{d-1}(x,t)-h_d(x).
\]
Indeed the quotient \(t^{N+d-1}/D(t)\) starts with
\(h_{d-1}(x,t)+t^{-1}h_d(x)\). But
\(\partial_i h=h_{d-1}(x,x_i)=h/(1-x_i)\), so \(D\) divides \(R\).
It follows that \((1-t)t^{N+d-1}-J(t)\) with \(\deg J<N\)
is divisible by \(D^2\), taking \(J\) to be the remainder.
This real polynomial has at most \(N+2\) nonzero real roots
counted with multiplicity. Indeed add Descartes' variations
for the polynomial and its reflection. Within degrees \(0\)
through \(N-1\) the sum is at most \(N-1\), since an odd gap
contributes one and an even gap at most two. The next gap
contributes at most two and the final adjacent pair one.
This contradicts \(2N>N+2\).

## 11. Mixed A2 with a stationary inactive arrival

Let \(s\) be a Schur character on three letters with
\(\mu=(a+b,b,0)\), where \(a,b\) are positive integers.
Assume \(s\ne0\) and its log Hessian is zero. Then
\[
                        e_1-s_{\mu+(1,0,0)}/s
\]
**cannot have a stationary zero** there, without any
restriction on the log moment. This is the ratio appearing
in a first lowering at an adjacent inactive node on the
first side, by the same Weyl expansion as in §7.
Duality handles attachment at the other end. It is enough
to assume both conditions on the determinant-one torus
since the first has zero radial rows and the difference
is homogeneous of degree one.

### Distinct letters

Put \(m=b+1,\ n=a+b+2\) and
\(A=(1,x_i^m,x_i^n)_{i=1}^3\) in row notation. Define
\(M=A\operatorname{diag}(0,m,n)A^{-1}\), and \(L\) by the
same recipe with exponents \(0,1,2\). Write \(w\) for the
last row of \(A^{-1}\). The log derivative of the determinant
at row \(i\) divided by the determinant is \(M_{ii}\).
The mixed log Hessian entries are \(-M_{ij}M_{ji}\),
by differentiating the inverse. Thus the Weyl determinant
quotient and the hypothesis give
\[
           M_{ij}M_{ji}=L_{ij}L_{ji}
                    =-x_i x_j/(x_i-x_j)^2\qquad(i\ne j),
\]
the last equality by the ordinary Lagrange basis.

Set \(X=\operatorname{diag}(x_i)\) and let \(z=(x_i^{n+1})\)
be a column. The shifted quotient is \(R=wz\) by Cramer's
rule. Since \(D_i R=x_i\) at a stationary zero,
\[
                    x_i=w_i\left((n+1)z_i-(Mz)_i\right).
\]
In particular every \(w_i\ne0\). Put
\[
   B=\operatorname{diag}(w_i) M\operatorname{diag}(w_i)^{-1},
   \qquad P_i=w_i x_i^n,\qquad C=I+B-X^{-1}BX .
\]
Then \(\sum P_i=1,\ BP=nP\), and the displayed derivative
equation says \(CP=\mathbf1\). The entries of \(C\) are
reciprocal, with \(C_{ii}=1,\ C_{ij}C_{ji}=1\).

Consequently \(C=\mathbf1\mathbf1^t\). Indeed writing
\(r,s',t\) for its entries in cyclic positions \(12,23,31\),
\[
      0=\det(C-\mathbf1\mathbf1^t)
        =(r-1)(s'-1)(t-1)(1-1/(rs't)).
\]
If any off-diagonal entry is one, the row equation
\(CP=\mathbf1\), all \(P_i\ne0\), and reciprocity give
the claim. Otherwise \(rs't=1\) gives rank one, hence the
claim by \(CP=\mathbf1\) and the diagonal. Thus
\(B_{ij}=x_i/(x_i-x_j)\) for \(i\ne j\). But the column
sums of \(B\) are \(n\) since \(wM=nw\). Summing all
entries gives \(3n=m+n+3\), or \(2a+b=0\), impossible.

### Repeated letters

All equal is excluded by the positive real variance at
identity after common rescaling. Otherwise take letters
\(e^t,e^{-t},u\) with \(u\ne1\), and evaluate at \(t=0\).
Write \(V=u^n,\ W=u^m\), and
\[
 D=m(V-1)-n(W-1),\quad
 Q=(u+2)D-\{m(uV-1)-(n+1)(W-1)\}.
\]
Indeed the Schur character on these letters is
\[
        \frac{[m]V-[n]W+[n-m]}{u^2-2u\cosh t+1},
                  \qquad [j]=\sinh(jt)/\sinh t
\]
by the alternating determinant. Hence \(D\ne0\) and
\(Q=\dot Q=0\), where dot now means \(u\partial_u\)
including the powers \(V,W\). Flatness in the \(u\)
and \(t\) directions gives respectively
\[
 \begin{split}
 H_1&=(u-1)^2(D\ddot D-\dot D^2)+2uD^2=0,\\
 H_2&=(u-1)^2\{m(m^2-1)V-n(n^2-1)W\\
    &\hspace{37mm}+(n-m)((n-m)^2-1)\}+6uD=0 .
 \end{split}
\]

Here is the full elimination certificate. The determinant
for \(V,W\) in \(Q,\dot Q\) is \(2mL\) with
\(L=an(u+1)+m\). Cramer's relation gives
\(L(W-1)=m(u-1)\), so \(L\ne0\). Substitute the two
linear solutions into \(H_1,H_2\) and multiply by
\((2L/(m(u-1)))^2,\ 2L/(m(u-1))\), respectively.
The two resulting cubics in \(u\) have nonzero resultant.
The [checker](tools/check_e7_all_local_a2.py) factors it in
\(\mathbb Q[a,b]\) into a constant and six distinct factors
of degrees \(1,1,1,1,2,10\). At \(a=1,\ b=1+B\), and
at \(a=2+A,\ b=1+B\), each factor has nonzero constant
term with all nonzero coefficients of its sign. These
polynomial checks cover every pair of positive labels.

```sh
python -B tools/check_e7_all_local_a2.py
```

### Incidence consequence

Suppose an active component of \(C\) is a mixed A2.
The path test of §9, after excluding A-chain endpoint
components by §10, leaves 65 pairs \((S,C)\). In 64 the
mixed A2 is the sole active block. There is one with two
mixed A2 blocks. All have at least two positive-cost nodes.
Call a positive-cost node *direct* if active or adjacent
to an active block. At each direct node there are at most
two adjacent zero-cost components. When there are two,
at least one is inactive. There is at most one such double
attachment in each pair, occurring in 17 of the 65 pairs.
All attached inactive blocks are A-chains met at an end.
These implications, allowing unrealizable pairs, are
checked in the [diagram script](tools/check_e7_all_local.py).

We show
that **none** of these pairs occurs. By the gapped exclusion
there is a direct node of cost \(s<1\), minimal among such
nodes. Every lowering of cost \(s\) uses just one direct
node once, and no other positive letter. This follows by
the path argument of §9. In the following paragraph \(b\)
ranges over these minimizing nodes. Write \(A_b\) for the
sum of the unscaled character terms of cost \(s\) using \(b\).

Here is the requisite first-arrival argument, included to
make the treatment of ties explicit. For \(0<s<1\) the two
differential identities in §4 give
\[
         dG_s=\eta\cdot dL_s,\qquad (s-H)G_s=s\eta\cdot L_s .
\]
Thus \(G_s\) is constant. Let \(w_b\) be the coweight dual
to \(\alpha_b\). In \(\epsilon^H(a_b\chi-D_{w_b}\chi)\)
the coefficient of order \(s\) equals both \(A_b(u)\) and
\(a_bG_s\). Consequently \(DA_b(u)\) kills \(T\). It kills
\(v\) too by the Hessian equation and (1), applying
\(D_{v_\epsilon}\) to this same difference. By §8 it is
proportional to \(\eta\). If \(A_b(u)\ne0\), pairing with
\(w_b,p\) gives
\[
                  a_b-1=(H-s)\frac{\eta(w_b)}{\eta(p)}
                        =(H-s)a_b/H
\]
using the top gradient equation. But \(sa_b=H\) is impossible
since at least one other positive cost contributes to \(H\).
So \(A_b(u)=0\) and \(DA_b(u)=0\), the latter by pairing
with \(p\).

After division by units and by the nonzero face character,
\(A_b\) is a product indexed by adjacent zero-cost blocks.
For an active \(b\) each factor is the defining character
in an orientation of its chain. Indeed only the Weyl
denominator contributes in degree one at an active node.
For an inactive \(b\) its unique adjacent active block gives
the difference treated in this section, by the Weyl numerator
reflection. The other factor, if present, is again defining.
Thus all factors have smooth zeros. A stationary zero requires
two factors, both zero. In particular there is a unique
minimizer, so the full layer at height \(H-s\) equals \(A_b\).
A log direction \(w\) along the inactive factor annihilates
all higher weights. Choose it to differentiate that factor
nontrivially. Then \(D(D_w A_b)(u)\ne0\) by independence
of the blocks, contradicting the intermediate-height
conclusion of (6).

Thus every equal-height competitor with any mixed A2
component has been excluded.

## 12. Two-label A3 and A4 at distinct letters

The reciprocal argument of §11 goes further. Suppose a Schur
character \(s_\mu\) on \(N=4\) or 5 **distinct** nonzero
letters is nonzero and its log Hessian vanishes. Assume
exactly two Dynkin labels are positive. Then
\(e_1-s_{\mu+(1,0,\ldots,0)}/s_\mu\) cannot have a stationary
zero. This test remains conditional on distinct letters.

Subtract a common determinant power, so the increasing
alternant exponents form three consecutive blocks beginning
with zero, meaning that there are two gaps in the list.
Write \(n\) for the highest exponent. Define \(A,M,w,P,C\)
as in the distinct-letter part of §11 using these exponents,
and put \(D=C-\mathbf1\mathbf1^t\). The proof there gives
\[
          C_{ii}=1,\quad C_{ij}C_{ji}=1,\quad
          DP=0,\quad \sum_i P_i=1,\qquad P_i=w_i x_i^n\ne0.
\]
For every exponent \(r\) with \(r+1\) also in the list, set
\(U(r)_i=w_i x_i^r\). Then
\[
                      D U(r)=0,\qquad \sum_i U(r)_i=0 .
\]
Indeed \(B U(r)=rU(r)\) and \(XU(r)=U(r+1)\) in §11.
Together with \(P\) these vectors span an \((N-2)\)-space.
Thus \(D\) has rank at most two. Rank zero is impossible
since summing the entries of \(B\) would give
\(Nn=\sum_{r\ \text{in list}}r+\binom N2\), whereas
the gaps make the right side strictly smaller. Any nonzero
off-diagonal entry supplies an invertible principal
two-row block, so rank is two.

Factor \(D_{ij}=u_i^tv_j\) in dimension two. Delete indices
with zero row, equivalently zero column by reciprocity,
and call the remaining set \(S_*\). On this set the two
vectors at each index are nonzero and perpendicular by
\(D_{ii}=0\). Consequently we may write
\[
          D_{ij}=z_i\det(v_i,v_j),\qquad z_i\ne0 .
\]
Group indices by the lines of \(v_i\). Between different
groups, reciprocity gives \(C_{ij}=z_i/z_j\). Inside a group
\(C_{ij}=1\). Every index must have at least two neighbors
in other groups by \(DP=0\). In particular \(|S_*|\ge3\).

If there are three or more groups, \(z_i\) is constant on
each. Indeed for \(i,j\) together and \(k,l\) in two other
groups, the two-by-two minor on these rows and columns is
zero by proportionality. Expanding with \(D_{ik}=z_i/z_k-1\)
gives \((z_i-z_j)(z_k-z_l)=0\), and \(z_k\ne z_l\).
With just two groups the same calculation forces constancy
on at least one of them.

* If every group is constant, then \(C\) restricted to
  \(S_*\) is a rank-one ratio matrix. Hence the indicator
  of \(S_*\) is in the row space of \(D\), by subtracting
  the all-ones matrix and using rank two. So \(P\) sums
  to zero there, and the omitted indices cannot be empty.
  They cannot form a singleton either since each \(U(r)\)
  sums to zero on them. Only \(N=5,\ |S_*|=3\) remains.
  On these three rows \(P\) and the two \(U(r)\)'s are
  proportional since the restricted \(D\) has rank two.
  The two shifted columns \(XU(r)\) are then proportional
  too. If either shifted column belongs to the first
  three, then \(XU(r)\) is proportional to \(U(r)\) on
  the three rows, impossible at distinct letters with all
  entries nonzero. Otherwise these columns together include
  all five columns of the row-rescaled evaluation matrix.
  Its three rows would have rank at most two, also impossible.
* Otherwise there are two groups, \(A_0\) with constant
  \(z_*\) and \(B_0\) with nonconstant \(z\). Their sizes
  are both at least two. The rows of \(D\) span the
  indicator of \(A_0\) and the vector
  \((z_*/z_j-1)_{j\in B_0}\) extended by zero. If
  \(|A_0|\ge3\), the complement has size two and equals
  \(B_0\). A vector \(U(r)\) sums to zero there and is
  killed by the second row vector too, impossible.
  Thus \(|A_0|=2\). Write \(l_1,l_2,l_3\) for the block
  lengths in increasing order. The zero sums on \(A_0\)
  hold on \(l_1-1,l_2-1,l_3\) consecutive powers in the
  respective blocks, using \(P\) as well. Two consecutive
  powers on two distinct letters with nonzero coefficients
  cannot both sum to zero. Since a nonconstant \(B_0\)
  of size two cannot be the entire complement by the same
  zero-sum argument, the only possibility is \(N=5\),
  lengths \(2,2,1\).

  Let \(r\) start the second block. On the three-element
  complement of \(A_0\), \(U(0),U(r)\) are killed both
  by summation and by the nonconstant second row vector.
  They are proportional there. Thus \(x_i^r\) is constant
  there, and also on \(A_0\) by the two zero sums.
  These constants differ by invertibility of the evaluation
  matrix. But \(U(1),U(r+1)\) both sum to zero on all five
  rows, since neither exponent is highest. It follows that
  \(U(1)\) sums to zero on \(A_0\), the same two-letter
  contradiction.

### Incidence and the triple attachment

With the path and endpoint exclusions as in §11, a chain
of rank at least three with exactly two active labels leaves
49 pairs, 42 in A3 and seven in A4, each the only active
block. At a direct node there is at most one attachment
to each chain. There is at most one direct node with
multiple attachments per pair. The [diagram check](tools/check_e7_all_local.py)
finds just one interior attachment, node 2 of
\(137@1345\), and just one triple attachment, node 4 of
\(167@23567\). Thus with **distinct letters on the active
chain**, the preceding theorem and §11 exclude all these
pairs apart from those two. In the interior case they
require node 2 to be a minimizing node.

The triple attachment can also be excluded, as follows.
The positive costs are \(p_1,p_4\). The arrival at 1 has
only a defining factor on the singleton 3, so \(p_1=1\)
by [the arrival lemma](E7_ALL_RECTANGLE.md), §4. In fact
the first-arrival calculation of §11 works for any direct
cost below one, since the derivative difference there
kills every earlier layer missing that one letter.
Consequently
\[
                       s=p_4=(a_6+a_7)/a_4,\quad 1/2<s<1
\]
by the arm bounds and the gap exclusion. The first layer
\(A_4\) is a product of three factors up to units. The
singletons 2 and 3 give defining factors, and the chain
gives the difference just treated. All three must vanish.
Indeed two vanishing factors would include a singleton,
and differentiating along it contradicts (6) as in §11.

The only layers through cost one are now \(0,s,1\), the
last from node 1 alone. Differentiate along the coroot at
2, which annihilates every top weight. The target equation
implies \(D_{\alpha_2^\vee} A_4(u_\epsilon)=O(\epsilon^{1-s})\).
This differentiates the factor at 2 with a unit coefficient
and does not change the other two factors, apart from the
overall monomial. Thus their product is \(O(\epsilon^{1-s})\).
It follows that \(A_4(u_\epsilon)=o(\epsilon^{1-s})\);
also \(A_1(u)=0\) by the vanishing factor at 3.
Pair the gradient equation with
\(a_4 w_1-a_1 w_4\) in the coweight notation of §11.
This kills the top weights and acts by scalars on each
of the other two layers. Their contributions are now
\(o(\epsilon)\), forcing the pairing with \(y\) to vanish,
impossible by generality of its projective normal.

Hence only the interior case \(137@1345\) remains in
this two-label inventory at distinct letters. Neither
arbitrary repeated letters in these ranks nor arbitrary
additional positive labels are settled by this argument.

## 13. A3 with one pair of equal letters

The endpoint obstruction of §12 holds also for two positive
labels on A3 when the four letters have exactly three distinct
values. In particular the result on A3 holds at **every
vertex moment**, since the shifted Schur highest weight then
has just one pair of equal entries and equal letters give
equal moments.

### Keeping the repeated point in the reciprocal identity

Let \(\mathcal E\) be the four increasing exponents with
maximum \(n\), and let \(r\) be the unique exponent also
followed by \(r+1\). Denote the three block ends by \(a,b,n\).
Use the algebra \(\mathcal A=\mathbb C[X]/P\), where
\(P(X)=\prod_i(X-x_i)\). The monomials with exponents in
\(\mathcal E\) are a basis since their change-of-basis
determinant is the nonzero Schur character, by polynomial
continuity from distinct letters.

For an endpoint \(j\) write \(R_j(X)\) for the expression
of \(X^{j+1}\) in this basis and \(G_j=(X^{j+1}-R_j)/P\).
Let \(H_j(s)\) be the coefficient at exponent \(j\) in
the basis expression of \(P(X)/(X-s)\) for each letter
value \(s\). Thus for distinct letters \(H_n(x_i)=w_iP'(x_i)\).
The shifted quotient \(R\) is the coefficient of \(X^n\)
in \(R_n(X)\). At distinct letters, with \(D_i=x_i\partial_i\),
\[
   D_i R=x_i H_n(x_i)G_n(x_i),\qquad
   C_{ik}=\frac{H_n(x_i)}{H_n(x_k)}
          \sum_{j=a,b,n}G_j(x_i)H_j(x_k).
\]
Indeed differentiate the interpolation of \(X^{n+1}\).
For the second formula, \(X-[M,X]\) in evaluation coordinates
with \(X\) now diagonal acts on exponent column \(j\)
by the evaluation of \(X(X^{j+1}-R_j)'\), zero on the
nonendpoint column. Apply the rescaling of §11. The first
identity extends to all letters by continuity. Stationarity
therefore gives \(H_n(s)G_n(s)=1\) for every letter value,
so the second formula also extends. In particular the
matrix \(C\) on the three **distinct values** still has
diagonal ones and reciprocal entries by flatness.

The matrix with rows \(H_j\), \(j=a,b,n\), on those three
values is invertible. Indeed the three polynomials \(P/(X-s)\)
are independent modulo \(P\) by partial fractions. If their
combination had just exponent \(r\) in the basis, evaluating
at the repeated point would force zero. Now
\[
                C_{st}-1
                   =H_n(s)\sum_{j=a,b}G_j(s)H_j(t)/H_n(t)
\]
has rank at most two as a matrix in \(s,t\).
It is nonzero. Otherwise \(G_a\) would vanish at all three
values, so \(P\mid X(X^{a+1}-R_a)'\) including multiplicities.
Subtracting \((a+1)(X^{a+1}-R_a)\) then contradicts basis
independence, since \(a+1\notin\mathcal E\) and \(R_a\ne0\).
Thus \(C-\mathbf1\mathbf1^t\) has rank two. By the three-row
determinant identity in §11 some off-diagonal entry of
\(C\) must equal one. Indeed otherwise \(C\) has rank one.
The displayed factorization of \(C\) through the invertible
\(H\) matrix then forces the rows
\((H_n(s)G_a(s),H_n(s)G_b(s),1)\) to be identical, which
would make \(C\) all ones.

For a pair with both entries one, the corresponding two
columns of \(C-\mathbf1\mathbf1^t\) are dependent, being
supported on the remaining row. Since its two-column
left factor has rank two, the two columns of \(H_a,H_b\)
on this pair are dependent. Hence a nonzero combination
of the corresponding \(P/(X-s)\)'s is represented by
a binomial supported in \(r,n\). This must still vanish
at the remaining letter with its full multiplicity.
Binomials have simple torus roots. Thus the repeated
letter is in the pair. Scale it to 1 and denote the
other member by \(v\), the remaining single letter by
\(u\). The binomial vanishes also at 1, giving
\(u^{n-r}=1\).

### The last derivative

Shift all exponents by \(-r\), allowed because a common
monomial leaves the log Hessian and shifted quotient
unchanged. The normalized \(C\) is unchanged too, since
the evaluation matrix is rescaled on the left and \(M\)
changes by the same conjugation and a scalar diagonal
shift. The exponents are now \(0,1,p,q\), where
\(q=n-r\ge3,\ p\notin\{0,1\},\ q-p\ge2\). Indeed
\(q=2\) would give another consecutive pair. We allow
\(p<0\). Use evaluations of value and ordinary derivative
at 1 and values at \(u,v\). Write \(w_\partial,w_v\)
for the coefficients of the derivative and the value at
\(v\) in interpolation of the highest coefficient. They
are nonzero by the preceding \(H_n\) calculation. In
particular the polynomial representing the derivative
coordinate is a nonzero multiple of \(P/(X-1)\).

Set \(\ell=(u^p-1)/(u-1)\). The cardinal Laurent polynomial
for \(v\) is
\[
 F_v(X)=w_v\left[X^q-1-
             \frac q{p-\ell}\big(X^p-1-\ell(X-1)\big)\right].
\]
The value conditions at \(1,u\) and derivative at 1
give this formula and force \(p-\ell\ne0\).
Interpolating \(X^q-1\) and \(X^{q+1}-X\) successively,
using \(R=2+u+v\), gives
\[
      1=q w_\partial+(v^q-1)w_v,\qquad
      R=1+(v-1)(v^q-1)w_v,\qquad
      w_\partial=-\frac{2+u}{q(v-1)} .
\]
Now \(C_{1v}=1\) gives
\[
             (2+u)\left(q-1-\frac{p(p-1)}{p-\ell}\right)=2.
\]
To see the factor two, split the double letter as
\(1\pm\delta\). The top coefficient weight at \(1+\delta\)
is \(w_\partial/(2\delta)+O(1)\). The derivative of the
moving cardinal polynomial for \(v\) at \(1+\delta\) is
\(\delta F_v''(1)+O(\delta^2)\) by symmetry. Thus
\(C_{1v}=(1-v)w_\partial F_v''(1)/(2w_v)\).

Put \(A=(q-1)(2+u)-2\), \(B=p((q-p)(2+u)-2)\).
The last equality gives \(A\ell=B\), \(A\ne0\).
Taking squared absolute values of
\(A u^p=A+(u-1)B\), using \(|u|=1\), yields
\[
             (p-q+2)((p-q)(5+4\Re u)+3)=0.
\]
For \(q-p\ge3\) this forces \(q-p=3,\ u=-1\).
For \(q-p=2\) substitute \(\ell=-(u+1)/u^2\).
Unless \(u=-1\) this gives
\(u+u^{-1}=-(q-1)/(2(q-2))\), impossible since \(q\ge4\)
here and the right side is rational but not an integer.

We have \(u=-1\), \(q\) even. Put \(l=q-p-1\), equal to
1 or 2. Substitute \(F_v(v)=1\) in \(R-2-u-v\).
Up to a nonzero factor at the marked point this gives
\[
             (q-2l)(v^q-1)-q(v^{q-l}-v^l).
\]
In fact \(\ell=0,1\) respectively, and multiplication
by \(1/w_v\) clears the denominator. Stationarity would
make \(v\) a multiple root. Put \(Z=v^l,\ W=v^q\).
Multiplying the value equation by \(Z\) and its log
derivative equation by \(Z/q\), their resultant in \(W\)
is \(-Z(q-2l)(q-l)(Z-1)^2\). None of its factors vanishes
since \(p\notin\{0,1\}\) and \(v\ne1,-1\).
This proves the claim. The [algebra check](tools/check_e7_all_local_a2.py)
includes the modulus and resultant steps.

In particular the distinct-letter argument for A3 in §12
can fail only with at most two distinct letters. This does
not settle the other collision patterns in A3 or A4.

## 14. All remaining collisions for two-label A3

At a single letter value the log Hessian is nonzero by the
positive variance of a noncentral weight direction at identity.
The remaining partitions are \((3,1)\) and \((2,2)\).
We give an exact finite polynomial check valid for **arbitrary**
positive labels. In particular the endpoint test of §12 is now
proved at all letters for A3 with two labels.

Scale the repeated value to 1 and let the other be \(u\ne0,1\).
Write \(h=3,2\) for the multiplicity at 1. After a common shift
and reordering of the exponent columns, the possibilities are

| exponents \(E\) | values \(U=u^E\) | constraints |
|---|---|---|
| \(0,1,p,q\) | \(1,u,v,w\) | \(p\ge3,\ q\ge p+2\) or \(p\le-2,\ q\ge3\) |
| \(0,p,q-1,q\) | \(1,v,w,uw\) | \(p\ge2,\ q\ge p+3\) |

These distinguish whether the unique adjacent pair ends at
the highest exponent. The overall shift is harmless as in §13.
Take the determinant \(D\) of rows \(1,E,E^2,U\) if \(h=3\),
or \(1,E,U,EU\) if \(h=2\). These are the confluent numerator
rows up to units, so \(D\ne0\). Use \(D_+\) for the same determinant
with the final exponent raised by one and its value multiplied
by \(u\). Dots mean log derivatives in \(u\), remembering that
each component of \(U\) has exponent given by \(E\).
The endpoint equations give
\[
    Q=(h+(4-h)u)D-D_+=0,\qquad \dot Q=0.
\]

For \(h=3\) expand \(D\) by its last row and let \(D_s\)
be the sum with each term weighted by
\(i^2+j^2+k^2-ij-ik-jk\) for the three complementary exponents.
Flatness gives
\[
 (u-1)^2(D_s-3D)+12uD=0,\qquad
 (u-1)^2(D\ddot D-\dot D^2)+3uD^2=0.
\]
Indeed split the triple as \(1,e^s,e^{-s}\), using the
two normalized difference rows
\(E+s^2E^3/6+\cdots,\ E^2+s^2E^4/12+\cdots\).
The corresponding three-column Vandermonde has relative
quadratic coefficient equal to the stated weight divided by 12,
by the alternants for \(h_2-2e_2\). The denominator has relative
coefficient \(1/4-u/(u-1)^2\). The other equation uses the
unsplit denominator proportional to \((u-1)^3\).

For \(h=2\) expand by the two pairs of rows. For either pair
let \(D_s\) weight the terms by the squared difference of
its two exponents. Flatness for splitting that pair gives
\[
          (u-1)^2(D_s-D)+12uD=0
\]
for each choice. A two-row normalized determinant has relative
coefficient the squared exponent difference divided by 6.
The denominator has coefficient \(1/6-2u/(u-1)^2\).

**Elimination.** Take the linear equations in the displayed
order (first \(Q,\dot Q\), then the split equation or equations)
as rows of a square matrix on monomials \((1,v,w)\) for the
triple and \((1,v,w,vw)\) for two pairs, replacing the latter
by \((v,w,vw,w^2)\) for the second exponent list. Its determinant
vanishes. Take the signed vector of maximal minors of the
matrix without its last row. For the triple, substitute this
vector into the remaining quadratic equation and for two pairs
into \(J_1J_4-J_2J_3=0\). These equations still hold in a rank
drop since a zero vector satisfies either homogeneous equation.

The [exact calculation](tools/check_e7_all_local_a3.py)
divides the determinant and quadratic by specified nonvanishing
factors and forms their resultant in \(u\). For the two
exponent lists the residual degree pairs in \(u\) are
\((3,3),(3,3)\) for the triple and \((2,6),(2,5)\) for
two pairs. The maximal total degrees of irreducible resultant
factors in \(p,q\) are respectively \(11,10,9,6\).
Every factor is nonzero. For the first list split off
\(q=p+2\) in the positive range and \(q=3\) in the negative
range. For the second split off \(3\le q-p\le7\).
On these lines test rational roots for nonnegative integers
after translating to the lower endpoint. In each remaining
two-dimensional range translate the two free nonnegative
parameters to start at zero. Each polynomial has a nonzero
constant term and all nonzero coefficients have the same sign.
This proves the obstruction, with no bound on either label.

## 15. A4 two-label endpoint obstructions

The seven A4 pairs of §12 have only two exponent lists
when oriented towards an inactive endpoint arrival. They are
\[
  E_1=(0,p,q,q+1,q+2),\qquad E_2=(0,p,p+1,q,q+1),
  \quad p\ge2,\quad q-p\ge 1+i\text{ for }E_i.
\]
Indeed \(E_1\) has labels at the two farthest vertices,
\(E_2\) at the farthest and second nearest. We exclude
all collisions for \(E_1\), and all but three distinct
letter values for \(E_2\). The interior arrival at 2 in
\(137@1345\) is outside this endpoint test.

### At two distinct values

Use §14 with \(h=4,3\) letters at 1 and \(g=5-h\) at \(u\).
The determinant uses rows \(1,E,\ldots,E^{h-1}\) and
\(U,EU,\ldots,E^{g-1}U\). Expand by the last \(g\) rows.
For a block of \(r\) exponents \(I\) in a summand put
\[
 V(I)=12\left(r\sum_{i\in I}i^2-(\sum_{i\in I}i)^2\right)
                      -r^2(r^2-1).
\]
For \(r\ge2\), weight each summand by \(V(I)\) for the
chosen block, giving \(D_s\). The split equation is
\[
      (u-1)^2D_s + 12u(5-r)r(r^2-1)D=0 .
\]
Indeed the degree-two terms after dividing
\(\det(e^{y_i E_j})\) by the two Vandermondes and the
leading constant are
\(h_2(y)h_2(E)/(r(r+1))+e_2(y)e_2(E)/(r(r-1))\)
by expanding the exponential and taking the two next
alternants of that degree. On \((s,-s,0,\ldots,0)\)
these give the variance in parentheses divided by
\(r(r^2-1)\), times \(s^2\). Subtract the same for ordinary
exponents \(0,\ldots,r-1\) and include the \(5-r\)
cross terms of the denominator, giving the equation.

Use \(Q=(h+gu)D-D_+\), its derivative, and both available
split equations. For \(h=4\) take \((1,v,w)\), with
\(v=u^p,w=u^q\). Impose determinant zero and substitute
the vector of minors of the first two rows in the axis
equation \((u-1)^2(D\ddot D-\dot D^2)+hguD^2=0\).
For \(h=3\) use \((v,w,vw,w^2)\), adding \(v^2\) in
case \(E_2\). In case \(E_1\) impose determinant zero
and use minors of the first three rows in the monomial
relation \(J_1J_4=J_2J_3\). For \(E_2\) take minors
of all four rows. Impose that relation, \(J_2J_5=J_1J_3\),
\(J_4J_5=J_3^2\), and the axis equation on these minors.
Everything survives rank drops as in §14.

The [Sage check](tools/check_e7_all_local_a4.py) takes
resultants in \(u\) after stripping nonvanishing factors.
In the first three cases nonvanishing follows by signs
of all nonzero coefficients after shifting to the indicated
quadrant, allowing a further shift by 10 in \(q-p\) and
testing the omitted ten lines for rational roots. For
\(h=3,E_2\), take each monomial relation against the axis
equation. After the sign test there remains one possible
factor per resultant, of total degrees \(28,27,38\).
Projecting the first against the other two in \(q\)
gives univariate degrees \(511,765\) in \(p\), with gcd
degree 159 and only rational roots \(-2,1\), both impossible.
This last projection is important since simply taking
a bivariate gcd could miss isolated common zeros.

### The rank obstruction

At three or more distinct values use §13, with the following
details. The three-row matrix \(H\) consists of the two
lower endpoint rows and the highest row. Denote by \(T\)
its first two rows after dividing each column by its
highest entry, a unit. Suppose \(H\) has rank three.
Then \(D=C-\mathbf1\mathbf1^t\) has rank two and
row space equal to that of \(T\), as in §13. In particular
\(C\) cannot have rank one, since in its factorization
through the rescaled \(H\) the last coefficient in every
row is one.

For \(E_1\) any three columns of \(H\) are independent and
any two of \(T\) independent. Indeed dependence in \(H\)
would give a nonzero combination of three \(P/(X-s)\)
represented by \(X^q\) times a polynomial of degree at
most one, vanishing at the two remaining letters counted
with multiplicity. For \(T\) the degree bound is two
and three letters remain. Both are impossible. Hence
any two columns of \(D\) are independent. There are no
zero off-diagonal entries of \(D\), since an off-diagonal
zero in a rank-two determinant factorization as in §12
would force dependence of those two columns. Reciprocity
on every triple now forces \(C\) to be rank one, impossible.
This finishes \(E_1\).

### Four distinct values for the second list

Scale the repeated letter to 1. Shift by \(-q\) and put
\(m=q-p\ge3\), so the exponents are
\[
             -q,\ -m,\ 1-m,\ 0,\ 1.
\]
Use the unshifted exponents for the polynomial arguments
involving \(H,T\); the shifted cardinal weights differ
by a nonzero diagonal rescaling. Then \(H\) has rank three:
a combination of the four \(P/(X-s)\) in its kernel is
represented in the two nonendpoint powers, with value
zero at 1. This gives kernel dimension at most one.
Write \(\mathcal L\) for interpolation of the coefficient
at exponent 1 in the shifted list. Write \(w_s\) for its
weight on the value at a single letter \(s\), and \(w_1\)
for its weight on the derivative at 1. These weights
are nonzero by \(H_nG_n=1\) in §13. For a function \(J\)
vanishing at 1 use \(J_s=J(s)\) at singles, \(J_1=J'(1)\).
Put
\[
               F=X^{-m}-1,\qquad G=X-1,\qquad t_s=F_s/G_s.
\]
The kernel of \(T\) has basis \((w_sF_s),(w_sG_s)\).
Indeed after the shift these are normalized coordinates
of interpolants supported on exponents \(-m,0,1\),
hence the lower endpoint coefficients vanish. Explicitly
multiply the interpolant by \(X^q\) and expand on
\(P/(X-s)\) by evaluating at singles and differentiating
at 1. Multiplying these expansion coefficients by \(H_n(s)\)
gives exactly those coordinates. The two vectors are
independent by the basis property. Also
\[
           \sum w_sF_s=0,\qquad \sum w_sG_s=1,\qquad
           \mathcal L(FG)=-1.
\]

We claim that the four indices split into a nonempty
set \(A\) with \(t=0\) and a set \(B\) of size two or
three with \(t=-m\), necessarily containing 1.
Use the line groups of the nonzero columns of \(D\)
from §12. At least three columns are nonzero since a
full-support kernel vector exists. With a zero column
the other three therefore lie on three different lines,
again by that vector. Their submatrix of \(C\) has rank
one, and the indicator of the three indices belongs to
the row space of \(D\), as in §12. The kernel on those
three indices is one-dimensional, so \(t\) is constant
there. With no zero column there can be at most two
line groups, else \(C\) would have rank one. Both have
size two by the same kernel vector. Again \(t\) must
be constant on each by the independent lines, and the
indicator of one group is in the row space by §12.
In either case denote the set with that indicator by
\(B\). The two displayed sums force \(t=0\) on the
complement. Since \(t_1=-m\), this proves the claim.
Thus \(z^m=1\) for \(z\in A\), while singles \(v\in B\)
satisfy
\[
              v^{-m}=1-m(v-1),\qquad |v|<1 .
\]
Indeed if \(|v|\ge1\) then
\(|1-v^{-m}|\le m|v-1|\) by the geometric sum, with
strict inequality unless \(v=1\).

For the following computations, a cardinal interpolant
\(J_s\) with value 1 at a single \(s\) and all other
data zero gives
\[
 C_{is}=(i-s)w_i J_s'(i)/w_s \quad (i\ne1,s),
 \qquad C_{1s}=(1-s)w_1J_s''(1)/(2w_s)
\]
by §13. Here \(i\) denotes a single letter value.

* If \(B=\{1,v\}\), then \(J_v=-FG/(m(v-1)^2)\),
  \(w_v=1/(m(v-1)^2)\) and \(w_1=-1/(m(v-1))\).
  For \(z\in A\), \(C_{zv}=m w_z(z-v)(z-1)/z\).
  Since \(C_{v1}=1\) within its line group, applying the
  \(v\)-row of \(C\) to \((w_sG_s)\) yields
  \(\sum_{z\in A} z/(z-v)=m\).
  The same sum over **all** nonidentity \(m\)-th roots
  is \(m/(1-v^m)-1/(1-v)=m\) by the equation for \(v\).
  Every term has positive real part, so \(m=3\).
* If \(A=\{z\}\), then \(J_z=(G+F/m)/(z-1)\),
  \(w_z=1/(z-1)\). Its column of \(C\) is all ones. Hence
  \(w_1=2/((1-z)(m+1))\) and for the other two singles
  \(b=v,w\), \(w_b=b/((m+1)(b-z)(b-1))\).
  Applying \(\mathcal L\) to \(F,FG\) gives
  \[
        \frac{2}{1-z}+\frac v{v-z}+\frac w{w-z}=0,
        \qquad s=v+w=-1+1/m,\qquad
        vw=\frac{3sz-(2+s)z^2}{4-2z}.
  \]
  The product \(vw\) is rational. Indeed fix any prime
  dividing \(m\) and extend its valuation to the algebraic
  closure. Of the roots of
  \(mX^{m+1}-(m+1)X^m+1\) just one has negative valuation.
  Its valuation must equal minus that of \(m\) by the
  two lowest terms, and the polynomial's product of roots
  forces precisely one (all other roots have valuation
  zero by the unit constant term). Every Galois conjugate
  of the pair \(v,w\) must include this root since its sum
  is the nonintegral \(s\). Thus the pair is invariant.

  If \(z=-1\), then \(m\) is even and at least four.
  The formula gives \(|vw|=(2-4/m)/6<1/3\), whereas
  \(|vw|\ge(2m+1)^{-2/m}\ge1/3\) by the two root equations.
  Otherwise the formula's imaginary part gives
  \(\Re z=(-5m+7)/(4(m+1))\). Twice this number is a rational
  algebraic integer strictly between \(-2\) and zero since
  \(z\) is nonreal. Thus it is \(-1\) and \(m=3\).

Finally \(m=3\) would give \(q\ge5\). The nonidentity roots
are \(z,z^2\) for a primitive cube root \(z\), and the two
possible \(B\)-singles solve \(3v^2+2v+1=0\). Interpolating
\(X^{-q}-1\) gives
\[
                 \sum_{b\ne1} w_b(b^{-q}-1)=q w_1 .
\]
If \(A\) has two letters, their weights follow from
\(\mathcal L(G)=1,\ \mathcal L(G^2)=\sum_{b\ne1} b\)
(the latter by \(R=e_1\) in shifted exponents). For
\(A=\{z\}\), use the equation and its conjugate fixing
the two \(B\)-singles and interchanging \(z,z^2\),
possible since their quadratic fields differ. Solving
for \(v^{-q}\) in either case gives its squared norm
\[
 |v^{-q}|^2=
 \begin{cases}
 2q^2+8q/3+1 & q\equiv0\pmod3,\\
 2q^2-16q/3+19/3 & q\equiv1\pmod3,\\
 2q^2-40q/3+83/3 & q\equiv2\pmod3.
 \end{cases}
\]
The [field calculation](tools/check_e7_all_local_a4.py)
checks these three expressions for both sizes of \(A\).
Each is strictly below \(3^q\) for \(q\ge5\), contradicting
\(|v|^2=1/3\). This finishes four distinct values.

## 16. A4 with paired vertex moments

Here is an independent use of the full character. For
\[
        \mu=(A,A,b,b,0),\qquad A=a+b,\quad a,b>0
\]
integral, let \(H=s_\mu\) and \(R=s_{\mu+(1,0,0,0,0)}/H\).
At a nonzero value with **vertex moment** and vanishing log
Hessian, \(e_1-R\) has no stationary zero. By §15 and
the distinct-letter case, only three distinct values need
proof. Equal letters give equal moments, so at three values
there must be two equal pairs and a single. Number the
letters to make \(\tau_i=D_i\log H=\mu_i\), and normalize
them to \(x,x,y,y,1\).

### A quadratic Pieri projector

Use the ordinary \(\mathfrak{gl}_5\) generators \(E_{ij}\)
on \(V_\mu\) and the elementary matrices \(e_{ij}\) on
the defining representation. The tensor operator
\[
                  S=\sum E_{ij}\otimes e_{ji}
\]
has three eigenvalues \(A,b-2,-4\), by the Pieri rule
and the quadratic Casimir. Indeed \(\sum E_{ij}E_{ji}\)
has eigenvalue \(\sum_i\lambda_i(\lambda_i+6-2i)\)
at highest weight \(\lambda\), by applying to a highest
weight vector, and \(2S\) is the difference between the
tensor Casimir and the two individual Casimirs. Thus the
projector to the highest summand is
\[
             \frac{(S-(b-2))(S+4)}{(a+2)(A+4)} .
\]
Its trace against the torus element divided by \(H\)
is \(R\).

In the normalized trace on the first tensor factor,
the \(ii\)-entries of \(S\) and \(S^2\) give \(\tau_i\)
and
\[
      B_i=\tau_i^2+
         \sum_{j\ne i}\frac{x_j(\tau_i-\tau_j)}{x_i-x_j}
\]
respectively. Here \(x_i\) denotes the individual letter.
Indeed \((S^2)_{ii}=\sum_j E_{ji}E_{ij}\); cyclicity and
the bracket give the off-diagonal terms. At coincidence
their removable values are
\(D_i^2\log H-D_iD_j\log H=0\); the diagonal term uses
the same flatness. Taking \(\sum_i B_i\) gives the Casimir,
and the projector gives the second equation below:
\[
 \frac{2ay}{x-y}+\frac A{x-1}+\frac b{y-1}=0,\qquad
 \frac{4b(y-x)}{y-1}=2a(A+6)y+A(a+6).
\]
For the first, subtract the highest-weight expression
from the sum and combine identical pairs. For the second,
set \(R=e_1\) and multiply by the projector denominator.
The diagonal polynomials at \(b,0\) fall short of that
denominator by \(a(A+6),A(a+6)\), respectively. The
remaining contribution is
\[
 2\left(\frac{4axy}{x-y}+\frac{2Ax}{x-1}+\frac{2by}{y-1}\right)
     =\frac{4b(y-x)}{y-1}
\]
by the first equation.

### Real positions and the missing column

Set \(t=2y+1,\ L=a(A+6)t+6b\). Then
\(x=y+(1-y)L/(4b)\); \(L=0,4b\) would violate
distinctness. Substitution gives
\[
 P(t)=a^2(A+2)(A+6)t^2+4ab(A+4)t-4b(4a+3b)=0 .
\]
The roots are real of opposite signs. At the positive
root \(0<t<3\), since \(P(3)>0\) by expansion in
\(a-1,b-1\). Thus \(x>1,\ -1/2<y<1\).
At the negative root
\[
           -6/a<t<-6b/(a(A+6))
\]
since \(P\) at the endpoints is
\(4(a+6)(9a+8b+18)\) and \(-16b(a+6)A/(A+6)\).
Here \(x<y<-1/2\). In either case \(|x|>|y|\).

Put \(m=a+2,\ q=A+3\). The shifted exponents are
\((-q,-m,1-m,0,1)\). The three-row matrix of endpoint
coefficients of §15 is invertible: a combination of the
three \(P_0(X)/(X-s)\), with \(P_0=(X-x)^2(X-y)^2(X-1)\),
supported on the two nonendpoint powers after shifting
would give a linear combination of \(1,X^{-m}\) vanishing
at \(x,y\), impossible by \(|x|>|y|\). As in §13 some
two columns of \(T\) are dependent. Therefore there is a
nonzero combination of \(1,X^{-m},X\) vanishing at
\(x,y\) and additionally at the omitted site with its
full multiplicity. This means either the graph of
\(F(X)=X^{-m}\) at \(x,y,1\) is collinear, or the tangent
at one of \(x,y\) passes through the other.

Tangency is impossible on the same side of zero by strict
convexity or concavity. On opposite sides, the ratio
\(u\) of the other letter to the tangent letter would
satisfy \(u^{-m}=1-m(u-1)\). As in §15, \(|u|<1\), hence
\(-1/2<u<0\) by the positive-root range. But
\(|u|^{-m}>2^m>1+3m/2\) for \(m\ge3\).

Collinearity requires equality of the two slopes
\((F(x)-1)/(x-1)\) and \((F(y)-1)/(y-1)\).
When \(x,y>0\) use strict convexity. When \(x>1>0>y\),
the first slope is negative of magnitude less than \(m\).
The second is positive for odd \(m\), and for even \(m\)
has magnitude greater than \((2^m-1)/(3/2)>m\).
For \(x<y<0\) and odd \(m\), the slope
\((1+|x|^{-m})/(1+|x|)\) is strictly decreasing in
\(|x|\). For even \(m\), if \(-1\le y<0\) the slopes
cannot agree either, by sign when \(x\le-1<y\) and
strict monotonicity of \((r^{-m}-1)/(1+r)\) on
\(0<r\le1\) otherwise (at \(y=-1\) its slope is zero).
Thus \(y<-1\), forcing \(a<6\) by the lower bound on \(t\).

For \(a=2,4\) substitute \(x,y\) as above into
\[
       (1-x^m)y^m(y-1)-(1-y^m)x^m(x-1).
\]
Clear denominators and take the resultant with \(P(t)\)
in \(t\). The degrees in \(b\) are 37 and 53, and the
only rational roots in each case are \(0,-a,-a-6\).
The [exact check](tools/check_e7_all_local_pieri.py)
reproduces both eliminations. It also checks the Casimir
and projector independently on characters computed by
interlacing, retaining second log derivatives before
imposing flatness and testing confluent letters.

The [moment projection](E7_ALL_LOCAL_PROJECTION.md)
supplies the vertex condition when the three remaining
two-label A4 endpoint rows have only three distinct values.
These are \(57@4567,\ 57@14567,\ 157@4567\).
The [interior analysis](E7_ALL_LOCAL_INTERIOR.md) treats
\(137@1345\) separately. Together with §§12–15 this
removes the two-label chains. The argument here alone
makes no assertion about general nonvertex moments.

## 17. Nonvertex rectangles with an interior attachment

Here we use \(j\) for the number of rows of the rectangle
and \(k\) for the attachment position. We need \(j=k=2\),
including cases dual to that choice.

### A criterion independent of the moment

Let \(H=s_{(A,B)}\) on \(N\) letters, \(A\ge B>0\).
At \(H\ne0\) with zero log Hessian, for \(2\le k<N\) the
difference
\[
          e_k-\frac{s_{(A,B)+(1^k)}}H
\]
has no stationary zero if there are at least \(k+2\)
distinct letter values.

Use \(P,V_i,M_i,a_i,b_i,u_i,F_i,Z\) from
[the two-row proof](E7_ALL_LOCAL_INTERIOR.md), §1.
The mixed-derivative reciprocity there needs neither
\(A>B\) nor a vertex moment. One just puts
\(u_i=\partial_i\log H\). Choose one index at each of
the distinct values, keeping the full alphabet in each
\(F_i\). The reciprocal rank argument applies since
there are at least four selected indices. Hence for
some common polynomial \(Q(X)=q_0+q_1X+q_2X^2\),
\[
 F_i(X)=Q(X)/Q(x_i),\qquad
 a_i=-\frac{q_1+q_2x_i}{Q(x_i)},\qquad
 1+x_i a_i=\frac{q_0}{Q(x_i)}.
\]
Indeed comparing coefficients gives
\(u_i=-Q'(x_i)/Q(x_i)\), \(b_i=-q_2/Q(x_i)\)
and \(a_i=u_i-x_i b_i\).

Write \(E_k(X)=\sum_{l=0}^k(-X)^l e_{k-l}\), so
\(E_k(x_i)=e_k(\widehat x_i)\). The Jacobi–Trudi
column formula of that proof gives \(Z_1=0\) and
\[
         0=\partial_i Z_1
          =(-1)^k a_i E_k(x_i)-(1+x_i a_i) Z_2.
\]
Thus \((q_1+q_2X)E_k(X)+(-1)^k q_0 Z_2\)
has at least \(k+2\) distinct roots, making it zero
identically. Its two highest coefficients force
\(q_2=q_1=0\) since \(k\ge2\). All \(u_i\) would
vanish by symmetry, contradicting homogeneity.

There is a useful extra case when \(k\ge3,\ N=k+2\)
and exactly \(k+1\) values occur. Denote the repeated
letter by \(s\). The same reciprocal argument still holds.
If \(q_2=0\) the polynomial already vanishes identically.
Otherwise up to the factor \((-1)^kq_2\) the polynomial
must be \(\prod_{\text{distinct }x}(X-x)\). Comparing
its coefficient at \(X^k\) forces \(q_1/q_2=s\),
since the sum of the distinct values is \(e_1-s\).
But at \(X^{k-1}\) this gives \(e_2-se_1\) whereas
the required coefficient is \(e_2-se_1+s^2\), impossible.

Thus for five letters in the two-row orientation,
attachments at either position 2 or 3 exclude every
four- or five-value candidate. For four letters and
attachment at 2, four distinct values are excluded.
These tests apply in the indicated orientations to
\(47@234,\ 47@2346,\ 467@234\) and the dual \(47@1345\)
under the [projection conditions](E7_ALL_LOCAL_PROJECTION.md).

### The projected positions for \(37@1234,\ 37@12346,\ 36@12347\)

Here the chain order is \(1342\). The rectangle
\((d,d)\) is at node 3 and the attachment at node 4,
i.e. \(j=2,k=3\). By the preceding result there remain
at most three distinct values. In the order chosen by
the projection, the Dynkin differences of \(\tau/d\)
and their lifts to moments of total sum 2 are

| Pair | Differences | \(\tau/d\) |
|---|---|---|
| \(37@1234,\ 37@12346\) | \(2,0,10,0\) | \(6,4,4,-6,-6\) |
| | \(0,0,24,0\) | \(10,10,10,-14,-14\) |
| \(36@12347\) | \(2,4,0,8\) | \(6,4,0,0,-8\) |
| | \(0,8,0,4\) | \(6,6,-2,-2,-6\) |

The third row is impossible since different moments
require distinct letters. For the others use
[the rectangular Lie identity](E7_ALL_RECTANGLE.md), §3.
Writing \(r_i=\tau_i/d\) gives
\[
 (d+3)r_i-dr_i^2=\sum_{j:r_j\ne r_i}
                    \frac{x_i(r_i-r_j)}{x_i-x_j}.
\]
For the second row neither of the two moment groups
can split over multiple values. Indeed the other group
would occur at a single value \(z\), and \(x/(x-z)\)
is injective. Scale the letters of moment \(10d\)
to one and let the others equal \(y\). Then
\(1/(1-y)=5(1-3d)/8\), hence \(y>1\).

In the first and last rows, the two repeated moments
must each have a common letter. Denote the three
ratios by \(a,b,c\) at letters \(1,y,z\), with \(z\)
the singleton. Then
\[
 (d+3)a-da^2=\frac{2(a-b)}{1-y}+\frac{a-c}{1-z},\qquad
 (d+3)b-db^2=\frac{2(b-a)y}{y-1}+\frac{(b-c)y}{y-z}.
\]
Clearing denominators and eliminating \(z\) gives,
apart from a nonzero constant and \(y-1\), the factors
listed below. The first equation determines \(z\)
uniquely. The [algebra check](tools/check_e7_all_local_pieri.py)
verifies the factors and the indicated solutions.

| \((a,b,c)\) | Factor | \(z\) |
|---|---|---|
| \(4,-6,6\) | \((6d-2)y-(6d+3)\) | \((6d+3)/(6d+2)\) |
| | \((7d-7)y-(7d+3)\) | \(d/(d-1)\) |
| \(6,-2,-6\) | \((3d-3)y-(3d+1)\) | \((3d+1)/(3d-1)\) |
| | \((5d-3)y-(5d+5)\) | \(5d/(5d-3)\) |

At \(d=1\) a zero leading coefficient leaves a nonzero
constant, hence no solution from that factor. Every
possible \(y,z\) is strictly positive. But a common
rescaling to positive real letters makes the log
Hessian a weight covariance with positive variance
in some direction, since the rectangle is noncentral.
This contradiction excludes the remaining positions.

### An independent check of \(16@24567\)

Orient by duality in order \(76542\), so the rectangular
character is \((d,d)\) on six letters and the attachment
position is \(k=4\). The projected differences in this
orientation are \((0,0,2,4,2)d\), giving
\(\tau/d=(3,3,3,1,-3,-5)\). The preceding polynomial test
excludes six and five distinct values. Four are necessary,
with precisely the triple at \(t=3d\) repeated. Scale that
letter to one. The reciprocal argument still supplies
\(Q\) and \(\tau_i=-x_i Q'(x_i)/Q(x_i)\).

Normalize \(Q(1)=1\). At a repeated pair \(i,j\) within
the triple, the complete functions give
\(\partial_{ii}P=2\partial_{ij}P\). Subtract twice the
ordinary mixed second log derivative of the determinant
from its ordinary diagonal second log derivative.
Flatness in log letters and \(M_i=M_j\) give
\[
              -t=\operatorname{tr}(M_i^2)=t^2+2b_i.
\]
Consequently \(Q=1-t(X-1)+t(t+1)(X-1)^2/2\).
At each other moment \(r=d,-3d,-5d\) the corresponding
letter satisfies \(XQ'+rQ=0\), of discriminant
\[
                     -t(r-t)(t+2)(r+t+2).
\]
If \(d>1\) exactly the last letter is nonreal. That is
impossible in the rectangular Lie identity at 1, since
only its summand then has a nonzero imaginary part. If
\(d=1\) the three polynomials up to scaling are
\(9X^2-15X+5,\ X^2-5X+5,\ (3X-5)^2\).
Every root is positive, contradicting the variance test.
This verifies the A5 exclusion without the additional
contact calculation of the projection proof.

## Combined scope and limits

For every mixed support **no second ramified packet of
equal exposed height occurs on the selected general
branch**. In the nontangent
case the face value is nonzero, its moment is rational, its
log Hessian vanishes, and §§6–7 require an intermediate
height. The following cases exhaust the zero-cost diagram:

* An active branching component is covered by the
  [D exclusions](E7_ALL_LOCAL_D.md), including the path
  test ruling out larger branching diagrams.
* An active chain with a single end label or a doubly
  labeled A2 is covered by §§10–11. The tests there include
  the possibility of more than one active component.
* The [joint path bound](E7_ALL_LOCAL_INTERIOR.md), §3
  excludes three or more positive labels on an active
  chain. Sections 12–16 here, [the interior test](E7_ALL_LOCAL_INTERIOR.md)
  and [the moment projection](E7_ALL_LOCAL_PROJECTION.md)
  cover every chain with two positive labels.
* The [single-label projection](E7_ALL_LOCAL_PROJECTION.md),
  §§3–4 and §17 here treat the remaining rectangles.

In these reductions the path checks count **all** positive
costs, including inactive nodes. In each surviving diagram
that needs the arrival lemma there are at least two positive
costs; this is checked before invoking that lemma.

At strictly higher exposed height the leading gradient
vanishes and the restrictions of §8 still apply. We have
not excluded such competitors. In particular these results
do not prove a single local transposition for every weight.
