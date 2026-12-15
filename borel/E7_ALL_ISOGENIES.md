# E7 inverse monodromy after any connected torus isogeny

## 1. The two kinds of deck operations

Work over \(\mathbb C\) with the [E7 trace projections](E7_ALL_CLASSIFICATION.md)
for distinct nontrivial irreducibles on one ordered Cartan.
For each entry choose any connected torus isogeny
\[
 T'\longrightarrow T_M,\qquad
      M=Q+\mathbb Z\lambda,\quad N=M^\vee,\quad N'\subset N,
      \quad A=N/N'.
\]
Here \(N'\) has finite index, the dual denotes integral dual,
and the kernel of the isogeny is identified with \(A\) by
lifting loops. The resulting map is the displayed isogeny
followed by the effective character gradient in the original
trace frame. It has \(p\) packets in either of the following senses.

* For \(\lambda\in Q\) a packet is the fiber over one effective
  inverse, and \(D=A\) acts regularly. Call this a central entry.
* For \(\lambda\notin Q\) a packet lies over the pair \(t,z/t\)
  in \(T_P\). Choose a lift \(z'\) of \(z\). On \(T'\) put
  \(j(x)=z'/x\). Then \(D=A\rtimes\langle j\rangle\), with
  \(j^2=1\) and \(j a j^{-1}=-a\) in additive notation on \(A\).
  This group acts regularly in each generic packet. Call this
  a twisted entry.

The geometric group embeds in \(\prod D_i^{p_i}\rtimes\prod S_{p_i}\).
Use one origin per packet. Continuation sends origins to shifts
of origins and commutes with the deck action, hence acts by
right shifts in left deck labels. The sum of shifts in the
abelianization is independent of the origins. This means a sum in
\(A\) on a central entry and a translation sum in \(A/2A\)
together with a flip sum in \(\mathbb F_2\) on a twisted one.

For the twisted entries \(N=Q^\vee\) is common. For each
primitive \(v\in N\), take the oriented escape number \(E_i(v)\)
of [the boundary formula](BOUNDARY_EULER_ROTATIONS.md) on \(T_P\).
It counts places over \(v^\perp\) with order vector a positive
multiple of \(v\), weighted by that multiple and residue degree.
We identify \(V\) with its dual by the root form. The trace
scalar changes neither the wall nor this count. Twisted inversion
gives \(E_i(v)=E_i(-v)\). Set
\[
 B=\operatorname{span}_{\mathbb F_2}
        \left\{\big(E_i(v)v\bmod(N'_i+2N)\big)_i:\ v\right\}.
 \tag{1}
\]
Only finitely many vectors give nonzero columns. The scalar
compactification in the boundary theorem, or the square test
in §4 below, determines them for any input.

**Theorem (project deduction).** On the ordered Cartan the
group is exactly the subgroup specified by

1. total zero in every central entry,
2. even flip parity in every twisted entry,
3. vector of twisted translation totals belonging to \(B\).

In particular all packet permutations and all the compatible
internal moves are present. This is a statement about arbitrary
connected torus covers, not an assertion that every cover is an
isogeny of semisimple groups. In the original problem the central
entries use \(A=\mathbb Z/2\), and the twisted entries use \(A=0\).
The proof uses the individual and joint symmetric signed action
already established for that problem.

## 2. No hidden relative character

Write \(F=D\chi_\lambda\) up to the trace frame, \(K=\mathbb C(V)\)
and \(L=\mathbb C(T_M)\). For every prime \(\ell\),
\[
      t^\mu=f(F(t))u^\ell,\quad
 f\in K^\times,\quad u\in L^\times,\quad\mu\in M
                    \quad\Longrightarrow\quad \mu\in\ell M.
 \tag{2}
\]
For the facet estimate in [the E6 proof](E6_ALL_ISOGENIES.md), §2,
use a primitive facet normal \(v\) whose orbit differences
generate the coroot lattice. In the central case take any end
whose deletion leaves a positive label. In the twisted case
take node 1, whose deletion must leave a positive label since
\(\omega_1\in Q\). Its fundamental coweight belongs to \(Q^\vee\).
All indicated normals are primitive in \(N\), and reflection
at the deleted node gives one simple coroot. Indeed the facet
log gradient has dominant image by its positive second moment.
Hence the order of \(f(F)\) depends only on the facet height
and the numerator and denominator degrees. Comparing Weyl
translates of the facet in (2) gives \(\mu\in\ell P\).
This proves (2) in the twisted case.

For \(M=Q\) the only remaining possibility has \(\ell=2\)
and \(\mu/2\in P\setminus Q\). Then adjoining the square root of
\(t^\mu\) gives the simply connected torus field. Equation (2)
would produce a quadratic subfield over the base in that inverse
field. The [pair theorem](E7_ALL_CLASSIFICATION.md) excludes
this since its only strict intermediate field is the packet
field of degree \(p>2\). This proves (2) for both kinds.

## 3. Independent translations

For one entry let \(R\subset A^p\) be the translation kernel,
fixing all effective inverses. The quotient acting on effective
inverses is \(S_p\) for a central entry and \(V_p\rtimes S_p\)
for a twisted entry. We first prove that the coordinate
differences of members of \(R\) generate \(A\). If they did
not, reduce to a prime quotient of \(A\) annihilating the
differences. On the resulting connected cyclic isogeny the
kernel over the effective inverses consists of constant
vectors. Taking the image has not enlarged that kernel since
the effective points are still retained.

For a central entry apply [the constant shift argument](E6_ALL_ISOGENIES.md),
§3. Commuting disjoint transpositions and squaring a lifted
transposition give origins in which each permutation has one
common shift. Transitivity then produces a cyclic extension of
the target field inside the new one-inverse field and outside
\(L\). Its compositum with \(L\) gives the cyclic isogeny,
contrary to (2) by Kummer theory.

For a twisted entry with \(\ell\) odd, conjugating by two
independent sign changes shows that the constant kernel must
be zero. The new cover would then lie in the splitting field
of the effective inverses. The stabilizer of one effective
point there is \(V_{p-1}\rtimes S_{p-1}\), with abelianization
of order two. It admits no cyclic quotient of order \(\ell\),
a contradiction.

For a twisted entry with \(\ell=2\), the individual deck
group becomes \(\mathbb F_2^2\). Over the identity packet
permutation, translations modulo constants give a well-defined
\(S_p\)-equivariant linear map
\[
                  V_p\longrightarrow\mathbb F_2^p/\mathbf1 .
\]
Indeed different lifts of the same vector of flips differ by
a constant. The image of \(e_1+e_2\) must be zero or the class
of \(e_1+e_2\). To see this, take transpositions preserving
the pair. A vector fixed modulo constants by such a
transposition is fixed outright since there are untouched
coordinates. Differences generate \(V_p\). Thus changing \(j\)
by the nontrivial translation if necessary makes this map zero.
Now forget flips and keep the induced action on the two
translation labels per packet. This is still transitive and
its translation kernel over packet permutations is constant.
The central argument gives a common quadratic shift character.
It vanishes on the stabilizer of an individual lifted point
and is nonzero on the stabilizer of its effective point:
transitivity takes the lift to its translate with that effective
point fixed. This again contradicts (2).

We have proved the difference assertion. Conjugate a translation
by a lift of a transposition with no flips and subtract. This
produces the corresponding difference in any two positions.
Thus \(R\) contains all sum-zero vectors. In a twisted entry
reverse one such position and an unused one, then subtract.
This also supplies \(2a\) in any one position. We have obtained
the entire kernel of the translation sum in \(A\) or \(A/2A\),
respectively.

For a list, the full joint group maps onto the product of the
effective groups by the pair theorem. Lift a two-position
difference from a single entry to an element of the joint
group, with no requirement on its other entries. Commute it
with a lift of a pure transposition moving one of those
positions and fixing the other, identity on all other
effective sets. On the chosen entry this makes a new
difference, and in every other entry the result is a translation.
Commute once more with the same kind of element, removing all
other translations. This gives every independent difference,
and hence also each needed \(2a\). This works without assuming
that transpositions are individual local inertia elements.

## 4. The remaining totals

On central entries the product of all effective inverses is the
identity by [the norm proof](E7_ALL_CLASSIFICATION.md), §5.
Choose lifts with product one. This gives zero total for any
isogeny. On twisted entries the flip parity is already zero.
For a general meridian at a wall, each cycle of packets lifts
without a flip after its full traversal, as in
[the transfer proof](UNIFORM_MONODROMY_TRANSFER.md). At a finite
limit the translation around that cycle is zero. At escape
choose its member with positive order along \(v\). The translation
is that order vector modulo \(N'\), and replacing the member
negates it, irrelevant modulo \(2A\). Residue degrees count
the cycles over a general complex point. This proves (1)
since affine meridians normally generate. No other affine
divisor contributes by the logarithmic residue theorem.

After §3 the only possible coupling of totals with the
effective group is through its abelianization, the list of
packet signs. The sign meridians of
[the simultaneous sign proof](WALL_E7_LAST_RAY.md) are
nonconical and have zero totals. Their signs span all sign
vectors. Hence the effective group occurs with zero totals,
proving the theorem.

**A direct test for (1).** A character of \(A/2A\) is represented
by \(\beta\in M\) with \(\beta/2\in (N')^\vee\), modulo \(2M\).
Write \(c=(z')^{\beta/2}\). On one twisted entry form
\[
      R_\beta(h)=\prod_{\{t,z/t\}}
             \big(t^\beta+2c+z^\beta t^{-\beta}\big).
 \tag{3}
\]
The product is independent of the chosen representatives and
is rational over \(\mathbb C(h)\). It is the norm on the
packet algebra, the subfield fixed by twisted inversion in
the algebra of [§2 of the classification](E7_ALL_CLASSIFICATION.md).
A square root is the product of \(x^{\beta/2}+c x^{-\beta/2}\)
over chosen lifts. Changing a lift by \(j\) fixes the factor
and a translation acts by its character. For \(\beta=0\)
take the trivial test. Thus a tuple of characters annihilates
\(B\) exactly when the product of the corresponding (3) is a
square in the rational target field. This is also a finite
procedure using only the character equations, norms and
factorizations. Different lifts of \(z\) do not affect the
test because the total flip parity vanishes.

**What can occur before projection?** On the full double power
covers of the twisted entries put \(U=Q^\vee/2Q^\vee\) and
\(b=2\omega_7^\vee\bmod 2Q^\vee\). The radical of the Cartan
form on \(U\) is \(\mathbb F_2 b\). For
\(r(v)=(E_i(v)\bmod2)_i\) let \(J_0\) be the span of those rows
with \(v\bmod2\ne b\), and \(J_1\) the span of all rows. Then
\[
                   B=U\otimes J_0+\mathbb F_2 b\otimes J_1 .
 \tag{4}
\]
Indeed a primitive \(v\) is nonzero modulo two. Its orbit
span is the radical when its class is \(b\). Otherwise a
reflection difference gives a coroot and all its conjugates,
spanning \(U\). The rows are constant along Weyl orbits.
Other isogenies take the evident images of (4). In particular
a **single** full double cover has just three possible total
spaces by this test, \(0,\langle b\rangle,U\). This argument
does not claim that all three occur for irreducible characters.

## 5. Full logarithms

The same theorem holds for simultaneous logarithms on the
ordered complex Cartan, with \(A=N\), after dividing periods
by \(2\pi i\). In the twisted case choose a logarithmic lift of
\(z\) and use the affine reflection about its midpoint.
Modulo \(mN\) this is exactly the power cover for every \(m\).
The kernel over the effective inverses is a subgroup of the
finitely generated free abelian group \(\prod N_i^{p_i}\).
Every such subgroup is closed in the topology of simultaneous
congruences by Smith normal form. Taking the reductions for all
even \(m\) detects both the integral sums and the binary totals.
Each coset over an effective action is recovered by the same
argument after translating. Thus the conclusion is about
actual topological continuation, with no passage just to a
profinite closure.

When several isogenies of one original entry are requested,
first intersect their sublattices. The resulting action maps
faithfully to the combined actions, since the kernels of the
quotients of its translation group have trivial intersection.
