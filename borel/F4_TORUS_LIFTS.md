# Stability under all connected torus isogenies in type F4

These are consequences of the [F4 classification](F4_CLASSIFICATION_SESSION.md).
They concern auxiliary **torus** covers. The simply connected group of
type F4 has trivial center, so no such cover is needed in its ordinary
Springer–Cayley inverse problem. All groups below are geometric over
\(\mathbb C\).

Let \(M=X^*(T)=P=Q\), \(M^\vee=X_*(T)\), and let \(F=D\chi_\lambda\)
in logarithmic coordinates on \(T\) for any nonzero dominant integral
weight. A fixed invertible target change, including trace
normalization, has no effect on the individual ordered assertion.
Let \(N\) be its generic degree. Use the two conclusions of the
classification, with its notation
\[
  G_{\rm ord}=S_N,\qquad \det D^2\chi_\lambda
              =\text{unit}\cdot\Theta^2 K.
\]
Here \(N\ge 5\), \(K\) is a reduced Laurent prime, the only
nonconical branch hypersurface is the closure of \(F(K=0)\), and
each remaining critical divisor is contracted to a line.

**Theorem.** For every connected isogeny \(\pi:T'\to T\) with
kernel \(D_0\), the prime \(K\) stays reduced irreducible on \(T'\).
On the actual generic inverses of \(F\circ\pi\), choosing one
origin over each original inverse, the ordered group is exactly
\[
    A(D_0,N)\rtimes S_N,\qquad
    A(D_0,N)=\{(c_i)\in D_0^N:\ \textstyle\sum c_i=0\}.
    \tag{1}
\]
This does not require knowing the number of folds per value.
The first conclusion and the second have separate proofs.

## 1. A primitive critical edge or chord

We use the [Newton support theorem](WALL_DET_NEWTON.md), whose proof
is Cauchy–Binet with positive multiplicities. A strictly positive
cost vector \(c\) on the simple roots selects shortest inclusive
paths from the active nodes. Suppose these paths are unique, with
root sums \(\beta_j\) ending at \(j\). They give a unimodular basis.
The exposed vertices of the determinant are
\[
      4\lambda-\sum_{j\ne p}\beta_j
\]
as \(p\) varies over the most distant nodes. At such costs
\(\Theta^2\) contributes only a point, since every positive root
has positive cost.

Except on the end rays use the following costs, also reading each
row backwards for the reversed support. Reversal is used only
for graph distances.

| support | costs | distances |
|---|---|---|
| 2 | \(2,1,1,1\) | \(3,1,2,3\) |
| 12 | \(3,1,1,1\) | \(3,1,2,3\) |
| 13 | \(1,2,2,1\) | \(1,3,2,3\) |
| 14 | \(1,1,1,1\) | \(1,2,2,1\) |
| 23 | \(1,1,1,1\) | \(2,1,1,2\) |
| 123 | \(2,1,1,1\) | \(2,1,1,2\) |
| 124 | \(1,2,1,1\) | \(1,2,2,1\) |
| 1234 | \(2,1,1,2\) | \(2,1,1,2\) |

There is a unique shortest path to **each** node and exactly two
farthest nodes \(p,q\). The difference \(\beta_p-\beta_q\) is
primitive in \(M\).

On the ray 1, \(K=J\) up to a unit. Its vertex at positive cost is
\(4\lambda-3\alpha_1-2\alpha_2-\alpha_3\), pairing to one with
\(\alpha_4^\vee\). The difference from the reflected vertex is
\(\alpha_4\). The reversed calculation on 4 gives \(\alpha_1\).
It is important here that the terminal bond is simple. We conclude
in every case that the lattice of vertex differences contains a
primitive vector.

## 2. Irreducibility on arbitrary isogenies

For every prime \(p\), \(M/pM\) has no Weyl-stable line. In
characteristic two any such line would be fixed pointwise, so all
simple coroot pairings would vanish. This is impossible by the
unimodular Cartan matrix. For odd \(p\), if a simple reflection
acts nontrivially on the line then the line is spanned by its root.
Reflection in a neighbor does not preserve it, since the bond
entries are 1 or 2 in absolute value. Pointwise invariance is again
impossible.

A connected isogeny corresponds to a finite-index over-lattice
\(M'\supset M\). Pullback of the divisor is reduced by étaleness.
If it splits, translations by the deck group permute its components
transitively, by the torsor over its generic point. In the finite
abelian deck group choose a subgroup of prime index containing the
stabilizer of one component. On the corresponding intermediate
isogeny of degree \(p\) it still splits, into precisely \(p\)
components. Write \(M_1\) for its character lattice. All \(p\)
factors are translations of one polynomial up to Laurent units,
so have identical hulls up to shifts in \(M_1\). By Minkowski
addition every vertex difference of \(K\) belongs to \(p M_1\).
The image of \(pM_1\) in \(M/pM\) is a line since
\([M_1:M]=p\). The vertex differences span a Weyl-stable subspace
there, since \(K\) is Weyl-stable up to units. It is nonzero by
§1 and contained in that line, impossible. This proof did not
require that the original isogeny admit a Weyl action.

## 3. The total translation

Write \(t_1,\ldots,t_N\) for the underlying inverses of \(F\).
Their product is a rational torus point over the ordered target
\(V\). In fact
\[
                        \prod_i t_i=1.
                        \tag{2}
\]
For each character of the product, divisor support on \(V\)
can only come from divisorial escape of one of the inverses.
At such a valuation a nonzero toric order \(v\) must satisfy
\(\langle v,y\rangle=0\) on the target divisor by taking the
residue of \(d\chi=F\cdot d\log t\) above its generic point.
This is the [escape argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
All possible divisors are therefore homogeneous. Inversion on
the torus negates \(F\), since \(-1\in W\). Thus negating \(y\)
negates the divisor of the character of the product while fixing
each possible prime. Its divisor is zero. Rational functions with
zero divisor on affine space are constant, and the constant
product is Weyl fixed. Such a torus point is trivial because the
differences \((1-s_i)\omega_i=\alpha_i\) generate \(M\).

Choose one lift over each \(t_i\) with product one in \(T'\).
By (2) this is possible, and the product stays one under continuation
since it takes values in a finite set. This proves the inclusion
in (1).

## 4. Independent opposite translations

First take the power cover \([m]:T\to T\), whose deck group
\(D_0=T[m]\simeq M^\vee/mM^\vee\) carries its Weyl action. Write
\(H\) for the ordered group on the lifted fiber and \(B\) for
its kernel on the \(N\) positions. Then \(H\) is transitive
because the source is irreducible. It surjects on \(S_N\).
Furthermore paths to Weyl translates followed by the Weyl
identification give permutations normalizing \(H\), acting on
the deck coordinates by a permutation, translations and the
common Weyl linear part. Here we can restrict to a Weyl-stable
open, since deleting proper algebraic subsets preserves monodromy.

Let \(E\) be the subgroup of \(D_0\) generated by all differences
\(b_i-b_j\) over \(b\in B\). It is Weyl stable. Put \(Q=D_0/E\).
Modulo \(E\), each element of \(B\) now has a common shift.
We recall and adapt the [constant shift argument](ALTERNATING_DECK_LIFTS.md).

In additive deck notation let \(u_i(g)\in Q\) be the shift of
\(g\in H\) at the starting position \(i\). For \(g\) fixing two
positions \(i,j\) the difference \(u_j(g)-u_i(g)\) is a
homomorphism factoring through \(S_{N-2}\). Its value on odd
permutations is the same for every ordered pair by conjugating.
Lift a transposition fixing three distinct positions. Two successive
differences add to the third, so this common value is zero.
Transport a reference ordered pair to each \((i,j)\) and let
\(d_{ij}\) be the resulting difference at the reference pair.
The vanishing shows independence of transport and gives
\[
       d_{gi,gj}=d_{ij}+u_j(g)-u_i(g).
\]
The quantity \(d_{ij}+d_{jk}-d_{ik}\) is constant on distinct
triples. Subtract this constant from every \(d_{ij}\), making
that expression zero. The resulting entries are \(v_j-v_i\)
by the triangle identities. Compare the triples
\((i,j,k)\) and \((j,i,k)\) to obtain antisymmetry without
dividing by two. On changing origins by \(v_i\)
all shifts in \(Q\) are thus constant across positions.
This gives a homomorphism \(\beta:H\to Q\), onto by transitivity.

The common shift is intrinsic. Two such choices of origins would
differ by a function on positions whose change under every
permutation is constant. Each transposition has a fixed point,
so preserves that function, hence it is constant. Consequently
for each Weyl return \(r_w\) with linear part \(w\),
\(\beta(r_w g r_w^{-1})=w\beta(g)\). Indeed the transported
origins are another such choice.

The group \(H\) is generated by conjugates of meridians of
deleted affine divisors, by transversality of disks in affine
space. Every conical meridian has zero common shift because
the lift of the section near zero through the identity fixes
a sheet. Take a general smooth point on the cone arbitrarily
near zero and off the remaining deleted sets. All conjugates
then have zero common shift. Every meridian outside the cones and the single
nonconical branch is trivial, by the escape argument and the
determinant classification. The nonconical branch is irreducible
and Weyl stable. Its positive meridians are conjugate, and Weyl
return preserves their orientation by complex linearity. Thus
\(Q\) is generated by a single Weyl-fixed element, so its Weyl
action is trivial. But \(D_0\) admits no nonzero trivial Weyl
quotient, since the differences of fundamental coweights with
their reflected images are the simple coroots, a basis of
\(M^\vee\). Hence \(E=D_0\).

Conjugation by \(H\) permutes coordinates of \(B\) by all
permutations. Subtracting the image of each \(b\) under a
transposition gives its coordinate difference and the negative
in just two positions. These elements generate every sum-zero
tuple since \(E=D_0\). Together with the upper bound of §3
and the full position projection this proves (1) on power covers.

Every connected isogeny is dominated by a power cover, by clearing
denominators of \(M'\). Its deck group is a quotient of that of
the power cover. Every sum-zero tuple lifts to a sum-zero tuple
by choosing all but one lifts freely and compensating in the last
coordinate. This proves (1) in general.

## 5. Simultaneous versions

When \(M'\) is Weyl stable the simultaneous quotient of the
lifted torus problem adds precisely a common linear action of
\(W_{D_0}=\operatorname{im}(W\to\operatorname{Aut}D_0)\) to (1),
acting diagonally. Indeed the origins chosen in §3 still
have product one after Weyl return. All Weyl returns occur
on the regular open because the ordered base is connected,
and any permutation and any shifts of sum zero can be removed
using (1). This describes the group as a permutation group,
including possible kernels in \(W\to W_{D_0}\).

For finitely many original maps with [independent position groups](WALL_F4_JOINT_ALL.md)
one gets the direct product of (1) on the ordered base, using
arbitrary connected torus covers for the respective maps.
Indeed take the subgroup fixing all positions outside one
chosen factor. Its image there surjects on \(S_N\) at the
position level. Take the derived subgroup of the
subgroup fixing outside positions. This kills outside translations
and still realizes every alternating permutation in the chosen
factor. Commute these elements with arbitrary joint lifts of
opposite shifts there. A three-cycle moving one endpoint and
fixing the other supplies arbitrary opposite shifts confined to
the chosen factor. Doing this for each factor proves the direct
product conclusion. For Weyl-stable covers the simultaneous
quotient adds the common diagonal image of \(W\) on all deck
groups by the same product-one argument. For repeated copies of the same
original map (including changes of sign, after inversion),
take the common connected lift with character lattice
\(\sum_i M_i'\subset M\otimes\mathbb Q\) inside each repetition
class. The resulting deck group embeds in the product of the
individual deck groups, since the indicated lattices generate
its character lattice. The action just described for this
one cover induces the exact action on the union of the copies.
It is faithful there, by that embedding. This construction
also works for copies identified by Weyl relabeling, after
transporting the lattices accordingly.

## 6. Scope and checks

The mechanism in §2 applies to any Weyl-stable Laurent prime
having a primitive Newton difference on a lattice with no
invariant line modulo any prime. The group proof in §4 uses
a different hypothesis, absence of trivial Weyl quotients on
the cocharacter lattice, plus a single Weyl-stable nonconical
branch and a section near zero. These two tests must not be
interchanged in other types.

The [root calculation](tools/check_f4_torus_lifts.py) checks
the support witnesses independently by optimizing over full
first-layer triples and checking the lattices. The two general
arguments above are in characteristic zero and have no upper
bound on the labels or on the isogeny degree.
