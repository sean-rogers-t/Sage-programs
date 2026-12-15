# Triple character zeros and the angular dimension of a competing fold

## Results

For an irreducible character of a simply-laced semisimple
complex root system let \(Z_3\) be its locus of zeros of
order at least three on the torus. We can divide out the
highest monomial and use the root torus. Smooth monomial
covers and additional independent torus letters do not
affect the statements locally. A character always means
one irreducible representation, including products across
components. Write \(b_i=d_i+1\) for the shifted Dynkin
labels and \(m_D=\gcd_{i\in D} b_i\) on each connected
component \(D\).

**Triple-zero theorem.** The codimension-two components of
\(Z_3\) are precisely the following torus cosets. Take an A2
subsystem in \(D\), with simple roots \(\alpha,\beta\), and fix
\(u^\alpha,u^\beta\) so that
\[
              u^\alpha,\quad u^\beta,\quad u^{\alpha+\beta}
                 \ \in\ \mu_{m_D}\setminus\{1\}.
\]
In particular \(m_D\ge3\). At a general point of the coset
the first nonzero transverse Taylor polynomial is a nonzero
multiple of the A2 root product of degree three. There is
no assertion that all triple zeros lie on such cosets.

**Monomial subtraction.** For a nonzero monomial of
arbitrary rational exponent on a finite cover, subtracting
it from a simply-laced irreducible character leaves
no codimension-two triple locus if the character
polytope has dimension at least three. Section 5 gives
the stronger monomial constancy statement.

**Application to the mixed E8 branch.** Use the notation
of [the contact argument](E8_ALL_CONTACT.md). At a competing
critical inverse with exposed height strictly greater than
\(H\), the leading units, **including the action of the
order vector**, sweep dimension at most five. In particular
their angular rank modulo that order is at most four.
If the unit image itself has dimension five, it is stable
under this action and the transported target \(\eta\)
satisfies \(\eta(p)=0\). At equal height §6 gives a bound of four on the
unit image itself. Thus **angular rank is at most four
at either height**. This does not exclude competitors
of smaller angular rank.

These are project deductions. The inputs used below are the
Weyl character formula, the
[Newton–Puiseux theorem in characteristic zero](https://www.ams.org/proc/2001-129-12/S0002-9939-01-06001-4/S0002-9939-01-06001-4.pdf#page=1)
and the [subword property for Bruhat order](https://link.springer.com/article/10.1007/s00026-019-00485-0)
(Björner–Brenti, *Combinatorics of Coxeter Groups*, Theorem 2.2.2).
No claim of priority is made. See the [independent check](E8_ALL_CONTACT_REVIEW.md)
for a second proof of the path bound and the Taylor and
root computations.

## 1. A rank-two specialization

Let the rank be \(r\). No divisor lies in \(Z_3\). Every
edge has a simple complete string, and a repeated factor
would have a nontrivial edge appearing repeatedly on one
of the edges of the full product. The assertion also
holds for a monomial. Take any irreducible component of
dimension \(r-2\) and its generic point. Choose \(r-2\)
independent root coordinates there and give them independent
ordered values in \(\mathbb Z^{r-2}\) with lexicographic
order. For instance map the coordinates to successive series
variables and embed the finite extension to the generic
point field into an iterated Puiseux field. The field is
algebraically closed by applying Newton–Puiseux at each step.
The resulting valuations take values in
\(\mathbb Q^{r-2}\) and have residue field \(\mathbb C\).
For \(r=2\) use the trivial valuation. Our cost convention
assigns the orders to the **lowering** letters \(t^{-\alpha_i}\).

After a Weyl change of chamber all simple costs are
nonnegative, as can also be seen by choosing a real
functional preserving the signs of the finitely many root
costs. The map of the root lattice to the value group has
kernel of rank two. The exposed face character at the
leading units is a triple zero, since all derivatives
through order two of the original normalized character
vanish. This face has rank at most two and is the character
on the zero-cost nodes, up to a unit. This follows either
from lowering words or the initial Weyl formula. A monomial,
an edge or a product of two edge strings has order at most
two. Thus the zero-cost nodes are an adjacent pair \(R\),
and the other simple costs are independent over \(\mathbb Q\).

Write the A2 alternant using three nonzero letters \(x_i\)
and columns \(1,x^m,x^n\), with \(0<m<n\), divided by the
Vandermonde. Only ratios of the letters matter. All equal
letters give nonzero value. At two equal letters use the
value and derivative rows there, which are independent.
Varying the third gives a nonzero combination of
\(1,x^m,x^n\), of order at most two by the Wronskian,
divided by a local unit. At three distinct letters any
two independent rows give the same test. Therefore at a
triple zero the letters are distinct and both
\[
                       x_i^m=M,\qquad x_i^n=N
\]
are independent of \(i\). The subgroup of integers \(l\)
for which the three \(x_i^l\) are equal is \(q\mathbb Z\),
where \(q\ge3\) divides \(m,n\), hence both shifted
labels in \(R\). Conversely at such letters the determinant
starts with a nonzero multiple of the Vandermonde in the
three log changes. In the two differences \(a,b\) this
is \(ab(a+b)\), up to sign. This follows by taking Taylor
degrees \(0,1,2\) in the columns. The coefficient is a
nonzero multiple of \(mn(n-m)\).

## 2. The first shifted exponent changing these residues

Let \(D\) contain \(R\), and \(\nu=\lambda+\rho\).
Use the normalized Weyl numerator
\[
                  \sum_w (-1)^{\ell(w)} t^{w\nu-\nu}.
\]
Group terms by the orbits under left \(W_R\)-multiplication. A group is called
divisible if its three alternant exponents on \(R\)
are congruent modulo \(q\), equivalently both simple
pairings of \(w\nu\) on \(R\) are divisible by \(q\).
Each divisible group vanishes through order two along
the coset of the fixed ratios from §1. In fact it is
an alternant on three letters up to a monomial, and
the shifted weight is regular. The normalized Weyl
denominator is a unit at the leading point, since
the three ratios are nontrivial and all other roots
have nonzero cost.

Suppose some \(b_j\) on \(D\) is not divisible by \(q\).
For each such \(j\) take the path from \(R\) to \(j\),
excluding \(R\), in order \(i_1,\ldots,i_s=j\). Put
\(w_j=s_{i_1}\cdots s_{i_s}\), where \(s_i\) denotes
simple reflection. Then
\[
             \nu-w_j\nu=
                   \sum_{k=1}^s
                    (b_{i_k}+\cdots+b_{i_s})\alpha_{i_k}.
                                                               \tag{1}
\]
This is successive reflection from the far end. A
nondivisible group contains a word with one of these
path words as a reduced subword. Indeed for some
\(\alpha\) in the simple pair, \(w^{-1}\alpha\) must
use a letter \(j\) with \(q\nmid b_j\). Apply the
reflections of a reduced word from left to right to
compute \(w^{-1}\alpha\). A new node in the root support
can only enter next to the current support. First visits
along the path therefore occur in the indicated order.

By the subword property the cost of \(\nu-w\nu\) is
at least that of the path word. Equality forces the
same orbit under left multiplication by the zero-cost
Weyl group. Indeed in a chain of increasing reflection
steps the difference at each step is a positive multiple
of a positive root, by strict dominance of \(\nu\).
Every step of zero cost is a left reflection in the
zero-cost subsystem. If \(j\) is the first node on its
path with \(q\nmid b_j\), the corresponding path group
is itself nondivisible. It changes just one of the two
shifted labels in \(R\) by the sum in (1) at \(k=1\).
A later such \(j\) on the same path has strictly
larger cost. Distinct paths have distinct costs in
§1 by independence. Thus the first nondivisible group
is unique. Its alternant has two congruent exponents
and a third incongruent one. At the specified ratios
its value is zero but its derivative is nonzero. Indeed
after a common column shift one may take columns
\(1,x^m,x^l\), with \(q\mid m,\ q\nmid l\).
The second column is constant there and the third is
not, so differentiating the second gives a nonzero vector.

Let \(s>0\) now denote the cost of this group. Let \(z\)
be the displacement of the two angular ratios from their
fixed leading constants, using additive local coordinates.
Write \(a>0\) for the smaller order of its entries if
the displacement is nonzero. The leading alternant has
a Hessian whose first variation in \(z\) is injective,
since the Hessian of the polynomial \(ab(a+b)\) is linear with
independent diagonal entries. All other divisible
groups have positive cost and vanish through degree two
at \(z=0\). If \(a<s\), the Hessian of the full numerator
cannot vanish. Thus \(a\ge s\) or \(z=0\). But then its
gradient at order \(s\) comes solely from the first
nondivisible group, since \(2a>s\) if \(z\ne0\).
This is impossible. These are inequalities in the
ordered value group and require no Archimedean assumption.

Consequently \(q\) divides every shifted label on \(D\).
All groups are now divisible, and the same Hessian
argument forces **exactly** \(z=0\). We embedded the
generic function field, so this is an identity there.
The original component lies on the fixed-ratio torus
coset and equals it by dimension. Conversely, whenever
\(q\mid m_D\), the Weyl numerator on \(D\) contains
the denominator for the \(q\)-th power map, by applying
the Weyl formula to the strictly dominant integral
weight \(\nu_D/q\) as shifted weight. Here \(\nu_D\)
is the shifted weight restricted to that component.
This gives the required three vanishing factors on the
indicated coset. Its transverse cubic is generically
nonzero by the leading A2 calculation in §1, taking
positive costs on every other node. Every A2 subsystem
can be made standard by moving a general perpendicular
order into a dominant chamber. The roots in its real
span form exactly A2. This proves the triple-zero theorem.

## 3. The moving E8 kernel at an angular triple coset

Work in the dominant competitor frame with order \(p\),
zero-cost nodes \(C\), height \(h=H+\delta\), \(\delta>0\),
and transformed target \(\eta\). Use \(v\) and \(v_\epsilon\)
for the normals in this same frame. By §6 of the
[contact theorem](E8_ALL_CONTACT.md), the exposed character
\(\psi\) and all derivatives through degree two vanish on the
leading-unit image. This still holds after saturating that
image by \(p\)-scaling. Suppose the resulting closure has
dimension at least six. Then it is one of the codimension-two
cosets above for the Levi character on \(C\), since the
exposed monomial is a unit. Write \(R\) for its A2, moved
to a simple pair by \(W_C\), and \(D\subseteq C\) for
the component containing \(R\). Every \(b_i\) on \(D\)
is divisible by \(q\ge3\). In particular all these nodes
are active. The normalized Weyl denominator at the leading
point is a unit. Indeed other than \(R\) no root in \(C\)
is constant on the coset, and the test is homogeneous under
\(p\). We may use a generic point on this coset to test
any leading expression homogeneous under \(p\).

As in §2 group the **full** shifted Weyl numerator in
\(W_R\)-orbits. Suppose a shifted label on the full graph
is not divisible by \(q\). The minimum cost \(s\) of a
nondivisible group is positive. We claim the coefficient at
that cost, summing all groups there, has zero value on the
coset and a generically nonzero derivative in the plane \(R\).

To check this when positive costs tie and the zero-cost
system is large, take paths from **\(D\)** to nodes \(j\)
with \(q\nmid b_j\), stopping at the first such node along
each path and excluding the vertices in \(D\). Formula
(1) and its subword bound still hold, using \(D\) in place
of \(R\) for this bound. A path ending beyond the first
such node has strictly larger cost, since the first node
outside \(D\) already has positive cost and the extra
shifted labels increase its coefficient. Thus the
lowest possible cost is the minimum of these path costs.
Every term attaining this minimum and nondivisible must
be in \(W_C w_j\) for a minimizing path.

On the component \(D\) such a path changes the restriction
of \(\nu\) by adding a positive integer \(l\) times the
fundamental weight at the attachment, with \(q\nmid l\)
by (1). This weight is minuscule. In fact its pairings
with roots of \(D\) are the negative pairings of the
outside neighboring simple root with those roots, hence
belong to \(\{0,\pm1\}\). The same holds after any
\(W_D\)-action. The original shifted weight on \(D\)
still has all pairings divisible by \(q\) after that
action. On \(R\) a nonzero restriction of the minuscule
orbit has three letters with two equal and one differing
by one. Some such restriction occurs because the orbit
spans the connected root space. Hence the stated minimum
cost is attained. At that cost **every** nondivisible
alternant has two congruent exponents and the third
incongruent, so each value vanishes and its derivative
is nonzero in \(R\).

These derivatives do not cancel identically. Refine the
cost \(p\) by positive independent infinitesimal costs
on all simple nodes except the two in \(R\), keeping
these two at zero. Use lexicographic order, comparing by
\(p\) first. Now §2 applies and gives a unique first
nondivisible group. Thus even before refinement its
contribution cannot cancel as a Laurent polynomial on the
coset. In fact cancellation there would require another
term with the same exponent modulo the span of \(R\).
This proves the claim. Multiplying by the denominator
inverse and the highest monomial preserves the derivative
conclusion, since all earlier groups vanish through
degree two and the current value is zero.

In the actual arc put \(z\) equal to the displacement
of the two fixed ratios, of order \(a>0\) if nonzero.
The Hessian of the normalized-by-height character applied
to \(v_\epsilon\) is zero. Its exposed contribution at
order \(a\), if \(a<s\), is the polarization of
\(ab(a+b)\) in the displacement and in \(v\), times a
nonzero scalar. This cannot vanish. Its matrix in the
displacement is the Hessian of the cubic at the angular
projection of \(v\), whose determinant in coordinates
\((u,w)\) is
\[
                         -4(u^2+uw+w^2).
\]
The projective \(v\) is general in the kernel of the real
vector \(\eta\). Its angular projection fills at least
a real-defined line and the displayed quadratic does not
vanish identically there. Thus \(z=O(\epsilon^s)\).
If all shifted labels were divisible we would have the
same argument at every finite displacement order, forcing
exactly \(z=0\) and giving zero gradient, impossible.

It follows that the gradient at the competitor, scaled by
\(\epsilon^h\), starts in order \(s=\delta\), and its
leading direction \(\eta\) lies in \(R\). Indeed earlier
groups at the displaced point contribute only from
order \(2s\) on. This already rules out \(\eta(p)\ne0\).

## 4. The remaining plane direction

The roots perpendicular to the A2 in E8 include a system
of rank six. For example conjugate the pair to the final
two simple roots. Every adjacent pair is conjugate to this
one by successive reversals on three-node paths. In the
Euclidean realization the last two differences use the
three positions 5,6,7. The other five positions give
D5 of rank five and an all-positive half-root raises the
rank to six. Hence a weight in \(R\) has at most two
positive labels in its dominant frame. All the nodes of
\(D\) are active. They must therefore be exactly the two
in \(R\) and every other node is inactive.

Take any positive-cost outside node adjacent to this pair
and call it \(j\). Such a node exists by connectedness.
Its single-letter cost is \(p_j\), and its shifted label
is one. The corresponding nondivisible group makes
\(s\le p_j\). Choose a node attaining equality, possible
by the paths in §3 since all outside nodes are inactive.
In the expression \(\epsilon^h(a_j-D_{w_j})\chi\),
with \(a_j\) the simple-root coefficient of the dominant
highest weight and \(w_j\) the dual coweight, only terms
using this letter occur. At cost \(p_j\) write \(A_j\)
for their sum, with the original character exponents.
Taking its spatial derivative along the moving normal
and using the Hessian and normal equations gives
\[
       \epsilon^{p_j}\bigl(DA_j(u)(v)+o(1)\bigr)
                             =O(\epsilon^{1+\delta}).
\]
Here \(u\) is the leading unit. Thus \(DA_j(u)(v)=0\).

But on the two-node block, orienting the third column from
the attachment, the shifted numerator for this single
outside letter has exponents \(0,m,n+1\) in §1. Indeed
the shifted weight has changed by the corresponding
fundamental weight. The original alternant, arising also
from the denominator expansion, has zero derivative.
The remaining zero-cost factors multiply the shifted
term by generically nonzero characters on disjoint
inactive components. This follows by taking the
\(W_C\)-orbit of \(s_j\nu\) in the numerator. There is
no other orbit at that lowering, by the subword test
with a cost on just node \(j\) inside \(C\cup\{j\}\).
Only the middle column derivative contributes to the
shifted determinant, giving a nonzero multiple of
\[
                     (x_2-x_3,x_3-x_1,x_1-x_2).
\]
This vector has constant direction on the coset and is
not proportional to a real vector. The three distinct
letters lie on one circle and cannot be collinear.
Consequently the direction cannot be \(\eta\), contrary
to generality of the projective \(v\).

The saturated dimension is therefore at most five. If
the original unit image has dimension five it is already
stable under the \(p\)-action after closure. Since
\(u^\eta\) is constant there by the contact identity,
\(\eta(p)=0\). The angular rank bound follows because
the nonzero order gives a one-dimensional scaling.
This leaves higher faces over smaller angular images,
as well as the equal-height conditions in the contact
proof and [strict path bound](E8_ALL_CONTACT_GAP.md).

## 5. A companion result with a nonzero value

The same method gives a second general statement. Let
\(f\) be a simply-laced irreducible character up to a
monomial and extra torus variables, with weight set
\(\Lambda\) in that convention. Take any rational weight
\(\tau\) and \(c\ne0\), working on a finite monomial
cover where convenient. If \(f-c t^\tau\) has order at
least three along an irreducible locus \(Z\) of codimension
at most two, then **every** monomial \(t^{\mu-\tau}\)
for \(\mu\in\Lambda\) is constant on \(Z\). In particular
the weight polytope has dimension at most two.

Indeed suppose one is nonconstant. Use that monomial
as the first member of a transcendence basis from torus
monomials in the function field of \(Z\). Give it negative
order and the others independent orders as in §1.
Then the highest weight height of \(f\) exceeds that of
\(t^\tau\) by some \(l>0\) in the ordered value group.
The leading face character is again a triple zero. Thus
the kernel of the valuation has rank exactly two and
the leading face is the A2 of §1. In the normalized
numerator the extra monomial times the normalized
denominator has order \(l\), with nonzero coefficient
because that denominator is a unit. Let \(s\) be the cost
of the first nondivisible group in §2, or infinity if
there is none. The Hessian argument forces the angular
displacement to have order at least \(\min(l,s)\).
If \(l\le s\), the value at order \(l\) comes only
from the extra term. Indeed the first nondivisible
group has zero value at the fixed ratios. If \(s<l\),
the gradient at order \(s\) is supplied solely by
that first group. Both are impossible. This proves
constancy. The dimension assertion follows since the
ratio monomials among the weights are then constant too.

## 6. Four angular dimensions also at equal height

Suppose a competitor at equal height had a unit image
of dimension five. In the dominant competitor frame
\(\eta(p)\ne0\) by the
[log Hessian conclusion](E8_ALL_CONTACT.md), §6.
Consequently the fixed-\(u^\eta\) condition makes the
saturation under \(p\) six-dimensional. For
\(\tau=H\eta/\eta(p)\) the exposed character has
log gradient \(\tau\) and zero log Hessian there. Its
ratio to \(t^\tau\) is therefore constant on a chosen
lift to a finite cover, by the zero differential.
So the conclusion of §5 applies. The face has rank
at most two and all its root directions have fixed
letters. Here we use the complete strings to recover
the root letters, or their constancy after finite
powers. In fact it has rank two. Edges and vertices
are excluded in [the contact proof](E8_ALL_CONTACT.md),
and two independent strings are impossible by the
rational log-slope test in [the edge proof](ONE_WALL_SINGLE_FOLD.md),
§3. The sole active zero-cost component is A2.
Both its labels are positive, since the one-label
complete functions are impossible by
[the three-letter log Hessian argument](E7_ALL_LOCAL.md),
§10. All letters outside this pair are free on the
six-dimensional saturation.

Choose a positive-cost node \(j\) neighboring the pair,
with \(s=p_j\). Then \(0<s<1\) by the
[strict arrival bound](E8_ALL_CONTACT_GAP.md), §6.
There is another positive-cost node. Otherwise the A2
component after deletion is either \(13\) or \(78\),
with deletion \(4\) or \(6\) respectively. The
coefficient \(a_j\) at the deleted node in the dominant
vertex is strictly less than \(H\). If \(j\) is active
this is immediate. If it is inactive, on the two
positive labels its row is respectively \((10,20)\)
or \((8,4)\), versus the sum of the two active rows
\((11,21)\) or \((9,5)\). Thus \(a_js=H\) is impossible.
In particular in all cases \(a_js<H\).

Let \(A_j\) denote the first sum using the letter at
\(j\), as in §4. We claim \(A_j=DA_j=0\) at the unit.
For clarity write \(G=\epsilon^H\chi(t')\), and \(G_s\)
for its coefficient of order \(s\). Write \(L_s\)
for that coefficient in the logarithm of the varying
unit divided by its limit. The two chain rules in the
[contact proof](E8_ALL_CONTACT.md) imply
\[
               dG_s=\eta\cdot dL_s,\qquad
               (s-H)G_s=s\eta\cdot L_s.
\]
Thus \(G_s\) is constant. Taking the coefficient at \(s\)
in \(\epsilon^H(a_j-D_{w_j})\chi\) gives
\(A_j(u)=a_jG_s\), constant. Hence its derivative kills
\(T_u\), and also \(v\) by the exact same Hessian pairing
as in §4 since \(s<1\). The span statement of §6 of the
contact proof makes it proportional to \(\eta\).
If \(A_j(u)\ne0\), pairing with \(w_j,p\) then gives
\[
            a_j-1=(H-s)\eta(w_j)/\eta(p)
                                  =(H-s)a_j/H
\]
by the exposed gradient equation. This contradicts
\(a_js<H\). The derivative also vanishes by pairing with
\(p\). The zero and first derivative conditions persist
on the saturation by homogeneity.

Every attached inactive factor in the first sum is
generically nonzero there, since all letters outside the
pair vary freely. If \(j\) is active, only the Weyl
denominator contributes at one copy of its letter.
After dividing by units and the nonzero face character
the remaining A2 factor is the defining character or
its dual, with smooth zeros. If \(j\) is inactive,
the reflection at \(j\) in the shifted numerator removes
one summand. Orient the letters at the attachment.
The remaining factor is
\[
                        e_1-s_{\mu+(1,0,0)}/s_\mu ,
\]
with \(s_\mu\) the active A2 character on three letters
up to a monomial. The [stationary arrival lemma](E7_ALL_LOCAL.md),
§11, excludes a stationary zero of this factor when
\(s_\mu\ne0\) has zero log Hessian. Its hypotheses
include arbitrary positive labels and allow repeated
letters. This finishes the contradiction.

Together with §§3–4 this proves that **every** competing
critical inverse in the mixed E8 problem has angular
dimension at most four. At equal height the unit image
itself has dimension at most four as well. The existence
of competitors with these smaller ranks remains open.
