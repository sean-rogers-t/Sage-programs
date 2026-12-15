# Specializing on an ordinary Lie line in E6 through parameter degree twelve

## 1. The assertion and the division into subgroups

Take a split simply connected E6 over a number field \(k\),
and any finite list of distinct nonzero dominant integral highest
weights. Use the original trace-normalized Springer–Cayley maps
on the group \(G\). Work on a general affine Lie algebra line
\(x=a+s b\) over \(k\). This is an ordinary line in the full
Lie algebra. A line in the Cartan, in invariant coordinates or
in a principal slice is a different family.

**Theorem (project deduction).** For all but finitely many
algebraic parameters with
\[
                              [k(s):k]\le 12 ,
\]
one obtains the full arithmetic permutation group over \(k(s)\)
on the **actual** inverse points with an independent common
Weyl marking. Take the [geometric group](E6_ALL_CLASSIFICATION.md)
times \(W\) and include one simultaneous reversal just if there
are central triples and the actual field lacks the cube roots
of unity. For every fixed finite extension of the ground field
containing the forced constants one may require the geometric
group over that extension with the parameter adjoined, also up
to finitely many exceptions. The theorem is ineffective and
the open of lines depends on the list.

Write \(G_*=\Gamma\times W\) for the geometric group. Use packets
on the effective torus of lattice \(Q+\mathbb Z\lambda\), with
all lifts to the weight torus. A failure over a field containing
the forced constants gives a point with unchanged residue field
over the corresponding parameter on a proper coset curve, as in
[the arithmetic proof](E6_ALL_ARITHMETIC.md). There are finitely
many subgroups. The reduction to the geometric group and restoration
of the simultaneous reversal are exactly those of that proof.

Here is a more general statement used below. On a general
polynomial Lie path of degree \(m\), **if all packet projections
of the subgroup are transitive**, there are only finitely many
such points in degrees \(d<13m\). This holds as well on a general
path over \(\mathbb P^1\) with fixed allowed pole divisor of
degree \(m>0\), since the coordinates after clearing a common
denominator are full degree-\(m\) homogeneous polynomials. For
an intransitive packet projection on the line, apply the
[gonality theorem](E6_ALL_SPECTRAL.md). This suffices to prove
the assertion in §1. Additional estimates for higher degree paths
have separate proofs.

## 2. The transitive cases that follow directly

Use the general path theorem for the geometric group and
the notation of [the interpolation proof](E6_ALL_INTERPOLATION.md),
§4. In particular \(D_j\) is the subgroup of independent
alternating packet permutations and sum-zero shifts in entry
\(j\). The sign bound used here can be very weak compared
with [the sharp estimate](E6_ALL_SIGN_ORBITS_REVIEW.md).
The bound 2160 in its first four sections suffices.

* If a \(D_j\) is missing in the subgroup \(H\), every nonidentity
  packet action in that entry moves at least one third of the
  coset set, by the transitive subgroup estimate. Its sign has
  at least \(2160m\) ramification values in the ordered comparison
  and the finite index sum cannot decrease for a Lie path.
  Thus the finite ramification divided by the degree is at least
  \(360m\). Apply the strict [Song–Tucker criterion](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6),
  Proposition 2.3, equation (2.3.1).
* Otherwise the remaining group is the product of the packet
  signs, the total subgroup \(B\) and \(W\). If the projection
  of \(H\) to \(W\) is proper, it suffices to treat the
  corresponding marking subfield by §3. A point over its own
  parameter field on the larger cover projects to such a point
  on the smaller one.
* With full Weyl projection, \(H\) contains the derived Weyl
  subgroup in this product, by taking commutators. The remaining
  group is abelian with elementary binary and ternary parts.
  A proper image kills a nonzero prime-order character. A binary
  character must use a packet sign by full Weyl projection.
  It has at least \(2160m\) nonconical branch values, unaffected
  by twisting with the marking sign. A ternary character
  with support outside the minuscule orbit has at least
  \(216m\) branch values by the [orbit estimate](HIGHEST_LINE_PULLBACK.md),
  §2, counting hyperplanes in the ordered space and using
  their invariant degree on the Lie algebra. Both are more than
  sufficient by the strict criterion. The remaining ternary
  possibility is §4.

## 3. Pure marking fields

Suppose a proper marking subgroup \(H_0<W\) contains \(l\)
reflections. The ramification on the Lie path divided by the
degree is exactly \(m(36-l)\), by counting fixed cosets of a
reflection at the \(72m\) discriminant intersections. The poles
have regular semisimple leading direction with trivial marking
inertia. Thus \(l\le10\) is enough for the strict criterion.

The roots of reflections in \(H_0\) form a proper simply laced
subsystem \(\Psi\), normalized by \(H_0\). For \(l\ge11\)
the only possibilities are
\[
       D_5,\quad A_5,\quad A_5+A_1,\quad D_4
\]
and possibly a system containing \(A_4\) of rank at least five.
For precision, \(A_4+A_1\) has 11 reflections. Its \(A_4\)
component lies in the unique rank-four parabolic closure of
type \(A_4\), and any extra orthogonal \(A_1\) gives a unique
distinguished root line. The subgroup is then contained in the
stabilizer of that line. The systems of at least 12 reflections
are checked by [the root computation](tools/check_e6_all_spectral.py).
Use the determinant obstruction in rank six and the facts that
any D4 fills its rank-four parabolic closure and that no root
is perpendicular to the standard D4. A parabolic closure here
means all roots in the real span, conjugate to a standard diagram
by taking a general point of its orthogonal space. An \(A_5\)
also fills its parabolic closure, since it cannot lie in \(D_5\)
by the determinant ratio \(6/4\). Therefore it is conjugate to
the chain obtained by deleting 2, and its normalizer preserves
the perpendicular root line. For a \(D_5\) the normalizer fixes
a minuscule weight since this ray and its negative are in
distinct orbits.

Here are explicit functions on the three larger-subgroup
quotients just obtained. In a marking \(h\), take a product
\(D\) of one linear root form per root line whose reflection
is outside the indicated subsystem. Set \(U=1/D\).
The number of factors is \(M\). Take a function \(q\) of the
indicated homogeneous degree \(c\).

| Marking quotient | Subsystem | \(M\) | \(q\) | \(c\) |
|---|---|---:|---|---:|
| Minuscule weight \(w\) | \(D_5\) | 16 | \((w,h)\) | 1 |
| Root line \(\mathbb R\alpha\) | \(A_5+A_1\) | 20 | \((\alpha,h)^2\) | 2 |
| Normalizer of \(\Psi=D_4\) | \(D_4\) | 24 | squared norm of projection to \(\Psi^\perp\) | 2 |

For the first row orient the roots by pairing \(1\) with \(w\).
For the second orient by positive pairing with \(\alpha\).
The stabilizer of the line permutes these forms or negates all
20 at once. For the third the product is invariant under the
normalizer. One verification is the orbit traversal in the
checker. Starting from the central D4, carry the product of
positive complement roots to each new subsystem, keeping its
sign relative to the positive choice. Each simple reflection
changes sign exactly when its own root is outside the subsystem,
and every return to any subsystem has consistent sign. This
gives 45 conjugates and the normalizer order 1152. Its reflections
are just those in D4, since a reflection preserving the span
has root in that span or perpendicular to it.

In each row \(U\) has a pole of order one at each simple
ramification point and no other finite poles. Indeed reflection
fixation corresponds precisely to membership of the reflecting
root in the conjugate subsystem. At a pole of the path \(U\)
vanishes to order \(M\) times the pole multiplicity. Thus on
the corresponding marking curve \(f:X\to Y\) it gives the
inclusion \(f^*(\omega_Y(MA))\to\omega_X\). The function \(q\)
has poles bounded by \(f^*(cA)\) and is not from the base,
since its polynomial on the Cartan is not Weyl invariant
and the path is general.

Apply [the two-curve interpolation lemma](E6_ALL_INTERPOLATION.md),
§2, with \(6A\) replaced by \(MA\) and the pole cost \(A\) of
\(q\) by \(cA\). The three sections have orders prescribed by
\(S-(M-jc)A\) for \(j=0,1,2\), and the determinant is in
\(H^0(S-(2M-2c)A)\). The pole cost of a difference of interpolants
is at most \(cm+2d-Mm\). Thus both strict tests hold for
\(d<(M-c)m\). Each row suffices. This argument also applies
to arbitrary base curves as in the interpolation lemma.

## 4. The exceptional cyclic subfield on a Lie path

For support only on the minuscule hyperplanes the cubic field
has, over the algebraic closure of the constant field, equation
\[
                  z^3=P(s),\qquad P(s)=\det(d\rho_{27}(x(s))).
\]
Here \(x(s)\) is a general Lie path of degree \(m\) on
\(\mathbb P^1\), using homogeneous coordinates and clearing
a common pole denominator. Indeed the orders of the Kummer
class are constant modulo three on that orbit and all other
orders vanish modulo three. Clear a cube, take the inverse
if necessary, and use the determinant product on the Cartan.
A pole denominator contributes a 27th power. A constant twist
is immaterial for the geometric assertions to follow.

**Claim.** For this curve only finitely many points of degree
\(d<18m\) have the same field as their projection. This is
stronger than needed. The special cubic on a highest invariant
line instead has genus zero, so the path hypothesis matters.

### The roots over generic path coefficients

The homogeneous polynomial \(P\) has \(N=27m\) simple roots
generically. The hypersurface \(\det d\rho_{27}=0\) in the
Lie algebra is irreducible and reduced. Its Cartan equation
is the product of the distinct 27 weight hyperplanes, permuted
transitively. Any factor upstairs is invariant by connectedness
and absence of characters and would restrict to a factor
downstairs, impossible.

Over the function field of all path coefficients with
algebraically closed constants the group on the \(N\) roots
is doubly transitive. For any two distinct parameters the
evaluation at the two is surjective, since \(m\ge1\). The
incidence of paths with roots at two ordered distinct
parameters is thus irreducible by local trivialization over
the parameter pair, with fibers affine spaces times two
copies of the irreducible hypersurface. Restrict to paths
with simple zeros to get the asserted transitivity.

For an actual transposition choose a root \(\alpha\) and
minuscule weights \(\mu,\nu=s_\alpha\mu\) with
\((\mu,\alpha)=1\). Their span contains no third minuscule
weight by the [Gram test](tools/check_e6_all_spectral.py).
Choose a Cartan polynomial path with value at zero general
in their common kernel. The 27 scalar polynomials have only
one common collision, the two simple zeros there. Indeed
other zeros are simple and disjoint by independent generic
values and first derivatives away from zero, or directly
by taking linear polynomials for the degree-one case.
At zero the two derivatives are nonzero, and take a general
leading coefficient. In degree one independent slopes for
every pair follow from nonproportionality. All these are
finitely many open conditions. Vary this Lie path by adding
\(e_\alpha+t e_{-\alpha}\) in a normalized root triple.
The restriction of the 27 to the root \(\mathfrak{sl}_2\)
is a sum of doublets and trivial lines. In each doublet
the two weight factors \(a(s)b(s)\) are replaced by
\(a(s)b(s)-t\). Thus the single double root opens simply,
with the other roots remaining simple. A loop around \(t=0\)
gives a transposition. This also proves generic separability.
Consequently the generic root group is \(S_N\).

### Why a geometric generic calculation gives a Zariski open

Adjoin one root of \(P\) and send it to infinity in the base.
Since \(3\mid N\), after changing the cubic generator we
have a superelliptic polynomial of degree \(N-1\) with group
\(S_{N-1}\) on the finite roots. The prime three divides
neither \(N-1\) nor \(N-2\). By
[Zarhin, Corollary 1.8](https://arxiv.org/pdf/math/0605028#page=4),
using the doubly transitive simple alternating subgroup,
the geometric generic Jacobian has endomorphism algebra
\(\mathbb Q(\zeta_3)\). In particular it is simple. The
curve has genus \(27m-2\), by Riemann–Hurwitz.

We need **one open** with no positive-dimensional abelian
translates in \(W_d\subset\operatorname{Pic}^d\) for \(d<18m\).
Here \(W_d\) denotes the image of the degree-\(d\) symmetric
product. We do not assert simplicity of every Jacobian in a
Zariski open. At the geometric generic point the required
absence follows by simplicity and \(d<27m-2\). For its openness
use a smooth proper family of these curves over the simple-root
open and their relative Picard varieties. The relative \(W_d\)
is closed by properness. Over it parameterize one-dimensional
directions in the Lie algebra of the relative Jacobian, a
projective bundle. The condition that all successive derivatives
of the ideal of \(W_d\) in the indicated invariant direction
vanish at the point is closed. Locally choose generators and
a representative of the direction, extend it by translation
in the fiber, and impose each order of derivative. This
condition is independent of the choices by the product rule.

In characteristic zero this detects exactly the points and
directions whose formal one-parameter subgroup translate lies
in \(W_d\). Its Zariski closure is the translate of a positive-
dimensional subgroup. For instance, in formal parameters the
invariant derivation exponentiates using factorial denominators,
and the addition identity on two independent parameters shows
that the closure of the formal image is stable by addition
and inversion. Products of the formal images are dense in the
product of their closures, by applying linear independence of
functions successively in the two variables. Conversely an
abelian translate supplies a line of such tangent directions.
The closed incidence has proper projection to the family base.
Its image misses the generic point and can be excluded. This
works simultaneously for the finite set of degrees stated.

### Finiteness with unchanged residue field

On any such path use \(f:X\to\mathbb P^1\) for the cubic cover.
Its canonical bundle is \(f^*\mathcal O(18m-2)\), since
the ramification divisor is twice the zero divisor of the
cubic generator as a section of \(f^*\mathcal O(9m)\).
A degree-\(d\) prime divisor with unchanged residue field
projects to \(d\) distinct geometric points. These impose
independent conditions on the pullback of polynomials of degree
at most \(18m-2\), since \(d\le18m-1\). Thus by Riemann–Roch
the divisor is alone in its linear system. By Mordell–Lang
there are only finitely many rational classes in this \(W_d\)
since there is no abelian translate. As in §2 of the interpolation
proof one can translate the Picard torsor by any one of the
rational classes if they exist. This proves the claim, including
all constant twists, and finishes the theorem.

**Scope.** The arithmetic inputs here include Song–Tucker,
Zarhin and Faltings. The monodromy, gonality, openness argument
as used here and the resulting specialization bounds are
project deductions. We have not asserted priority or an optimal
range of degrees. See the [separate marking and cubic review](E6_ALL_LIE_REVIEW.md)
and the [path extension](E6_ALL_SPECTRAL_REVIEW.md).
