# Inverses after taking powers in E8

The [classification](E8_ALL_CLASSIFICATION.md) describes the
ordinary Springer–Cayley maps. It also gives a classification
for the genuinely different rational inverse problem
\[
        \Theta_{\lambda,m}(g)=\theta_\lambda(g^m),\qquad m\ge1
\]
on the same simple group. The following are project deductions.
Taking powers before the map is different from replacing
\(\lambda\) by \(m\lambda\). Even the possible intermediate
fields change.

## 1. Rule for all powers on one target

Let \(\Lambda=X_*(T)\), the E8 lattice in the invariant metric,
\(A_m=\Lambda/m\Lambda\), \(N=N_\lambda\), and
\[
 V_N(A)=\{(a_1,\ldots,a_N)\in A^N:\ \textstyle\sum a_i=0\}.
\]
A generic inverse breaks into \(N\) packets of \(m^8\) points
each. On the ordered Cartan the geometric group is
\[
               V_N(A_m)\rtimes S_N .
\]
On the simultaneous Weyl quotient or full Lie algebra it is
\[
       V_N(A_m)\rtimes(S_N\times W_m),\qquad
         W_m=\operatorname{im}(W\to\operatorname{GL}(A_m)).
\]
A permutation sends the packets to each other, the same
Weyl operator acts inside every packet, and translations can
be chosen independently subject to vanishing total. When
\(m=1\) take \(W_m=1\). At \(m=2\) it is \(W/\{\pm1\}\);
at \(m\ge3\) it is \(W\).

For distinct \(\lambda_i\) and powers \(m_i\), use the product
of the ordered groups and adjoin just **one** diagonal Weyl
image \(W_M\) on the unmarked bases, \(M=\operatorname{lcm}(m_i)\).
For several powers on one original entry first use their least
common multiple, then project to each requested set of roots.
The simultaneous action on these sets is faithful, since their
congruence kernels intersect trivially on \(A_M\) for that
entry. The same rule applies to distinct pairs of weights and
positive scales.

Indeed \(g\) commutes with \(\theta_\lambda(g^m)\) by equivariance.
At a regular semisimple target it belongs to the centralizing
torus. There the problem is taking all \(m\)-th roots in the
torus of every original inverse. In particular the generic
degree is \(m^8 N\). Passage back to the Lie base uses
diagonalization and the geometrically integral generic orbit
as in the original theorem.

## 2. Products and relative roots

In fact on the ordered Cartan take any connected torus isogeny
with cocharacter image \(\Lambda'\subset\Lambda\) of finite
index, and use \(A=\Lambda/\Lambda'\). Identify this group
with deck translations by lifting loops at the identity. The
same ordered formula holds. Two facts eliminate the possible
ambiguities.

**Total.** Write \(P(h)=\prod_{i=1}^N t_i(h)\) for the product
in \(T\) of all original inverses. It is a rational torus
point, by symmetric descent. A nonzero divisor of a character
of \(P\) can occur only over a homogeneous hyperplane by
[log residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md):
nonzero order of some inverse gives an integral order vector
annihilating the limiting output. But \(F(t^{-1})=-F(t)\)
gives \(P(-h)=P(h)^{-1}\), so such an order is its own
negative. Thus \(P\) is constant, and it is Weyl fixed.
The only such point is 1 because reflections force every
root value to be one and \(P(E_8)=Q(E_8)\). Choose origins
in the packets whose product upstairs is one, adjusting one
origin if needed. Every continuation has translation sum zero.

**No hidden character from the target.** For every prime \(l\)
and \(u\in X^*(T)=Q\), with \(F=D\chi_\lambda/c\),
\[
       t^u=f(F(t))\,b(t)^l\quad\Longrightarrow\quad u\in lQ
\]
for nonzero rational functions \(f,b\) of the target and torus.
Use a fundamental coweight \(v\) at any end whose deletion
leaves an active node. The top face spans the ambient space
linearly since the retained diagram is connected and the
height \(a\) is positive. Its gradient is dominant by positive
second moment. Consequently the order of \(f(F)\) along the
weight valuation \(\operatorname{ord}_v(t^\mu)=-(\mu,v)\)
is \(-a\) times the numerator degree less the denominator
degree, using highest homogeneous terms. This is identical
for all \(wv\), so \((u,wv-w'v)\in l\mathbb Z\).
The differences contain a simple coroot and hence generate
all \(\Lambda\). This proves the implication. Unlike E6 and
E7 no residual central character requires a second test.

## 3. Obtaining every translation

Here is the argument of [the E6 lifting proof](E6_ALL_ISOGENIES.md),
adapted also to the relative fields. The ordered monodromy of
the connected lifted source acts transitively and lies in
\(A^N\rtimes S_N\). The packet group is \(S_N\).
Let \(R\) be the kernel over the packets. Suppose the coordinate
differences of all vectors in \(R\) generate a proper subgroup
of \(A\). Pass to a prime quotient \(\mathbb F_l\) killing
them. In this induced action every kernel vector is constant.

Lift any two disjoint transpositions \(\sigma,\tau\) with shifts
\(b_\sigma,b_\tau\). The difference of the two product shifts
is constant and supported on at most four points, hence zero
as \(N>4\). Thus \(b_\sigma\) is constant off the swapped
pair. Its square gives a constant vector, so on the pair its
entries differ from that constant by opposite amounts.
Changing origins using the star of transpositions through a
fixed packet makes these generators act by constant shifts.
The entire image now acts with a common shift, a character
onto \(\mathbb F_l\) by transitivity.

Let \(K=\mathbb C(V)\), \(L=\mathbb C(T)\) and \(L'/L\)
the prime isogeny field. The cyclic degree-\(l\) field cut
out by the common shift lies inside \(L'\), since a stabilizer
of one lifted point has shift zero. It is not contained in
\(L\): a packet stabilizer acts transitively on its \(l\)
points by transitivity of the whole action. Thus
\[
                   L'=L(\sqrt[l]{f})=L(\sqrt[l]{t^u})
\]
for some \(f\in K^\times,\ u\notin lQ\), the second description
by torus characters. This contradicts §2 by equality of the
Kummer lines. Subtracting transposed kernel vectors now gives
all opposite pair shifts, which generate \(V_N(A)\). Total
zero and surjectivity onto \(S_N\) prove the assertion.

For a list, lift an opposite pair translation on one entry,
allowing arbitrary motion elsewhere. Commute it with a joint
lift of a transposition supported in the chosen packet group,
moving one of that pair. The result is a translation in
every entry, with the desired opposite pair difference on
the chosen one. Repeat with a second such transposition.
All other entries now vanish since translations commute.
Conjugating recovers every independent pair translation.
Joint packet surjectivity then proves the ordered formula.

## 4. Why the unmarked answer is so constrained

Every Weyl-stable finite-index sublattice \(J\) of \(\Lambda\)
is \(m\Lambda\). Let \(m\) generate the ideal of all pairings
of \(J\) with roots. The reflection differences and root
transitivity give \(m\Lambda\subseteq J\). Conversely
\(J\subseteq mP^\vee=m\Lambda\). For the action modulo \(m\),
distinct roots differ by a vector of squared length at most
eight, whereas a nonzero element of \(m\Lambda\) has squared
length at least \(2m^2\). At \(m=2\) equality is possible
only for opposites. Preservation of inner products on a
connected simple system forces a common sign. This proves
the assertions about \(W_m\).

A Weyl return acts simultaneously by its linear action on
the packet differences. The product-one origins force the
same zero translation sums, since the Weyl action preserves
one. The ordered subgroup already realizes every shift with
those sums and every packet permutation. All Weyl returns
occur by connectedness of the marked open, giving precisely
the claimed group. The image on all the powers is the image
modulo \(M\), by the intersection of the congruence conditions.

**All intermediate fields of one powered inverse.** Over the
quotient or the Lie algebra, each strict intermediate field
is obtained by recording \(g^d\) for a divisor \(d\mid m\)
with \(d>1\), using its torus class over the quotient. For
\(d=m\) this is the original inverse before taking roots.
Indeed a point stabilizer is transitive on the points outside
its packet, by compensating a translation in a spare packet.
Any block containing that point and one outside therefore
contains more than half of all points, so is the whole set.
Inside the packet the induced stabilizer of the packet is
\(A_m\rtimes W_m\). Blocks through the origin are exactly
the Weyl-stable subgroups. The sublattice argument identifies
them as the kernels of raising to the respective powers.
The standard block–subfield correspondence proves exhaustiveness.
Thus a dominant generically finite factorization over either
unmarked base has exactly these possibilities up to birational
equivalence. On the ordered base take all subgroups of \(A_m\)
instead. The rational deck group on the unmarked bases is
trivial: a stabilizer can only fix another point in its own
packet, and \(A_m^W=0\) by the root pairings.

**Simultaneous logarithms.** Over the ordered complex Cartan
replace \(A_m\) by \(\Lambda\) in the rule for each entry
and take all logarithms with periods \(2\pi\mathrm i\Lambda\).
Choose origins with sum zero. Every reduction modulo \(m\)
is the finite power rule. The kernel over the packet permutations
is a subgroup of a finitely generated free abelian group,
hence is closed in the simultaneous congruence topology by
Smith normal form. The finite reductions give surjectivity
on kernels because the packets are retained. Therefore the
actual infinite topological continuation group is the full
integral version, with no density qualification. Over the
unmarked bases adjoin the common Weyl action on these lattices.

## 5. Arithmetic constants on power covers

For split data in characteristic zero assume the maps are
defined individually over \(k\). Put \(C\) equal to the
cyclotomic image of \(k\) modulo \(M\). Over the ordered
Cartan adjoin the common multiplier \(C\) to the geometric
group. Over the unmarked quotient and Lie bases the additional
quotient is
\[
                         C/(C\cap\{\pm1\}).
\]
In fact \(W_M\) already contains negation. Conversely a
Weyl element acting by a scalar modulo \(M\) commutes modulo
\(M\) with every reflection. For \(M\ge3\) faithfulness shows
it is central and therefore \(\pm1\) by irreducibility. For
\(M=1,2\) the multiplier group is trivial.

The arithmetic action has exactly the stated form because
the packet differences are torsion points, with Galois acting
through the cyclotomic character in a split frame. Product-one
origins keep translations in the augmentation kernel. The
arithmetic image on the ordered open realizes the entire
constant action by geometric integrality of the base. Removing
the geometric shifts and permutations then gives all pure
multipliers. This identifies the algebraic constant field of
the ordered normal closure as \(k(\mu_M)\), and of the unmarked
one as \(k(\mu_M)^{C\cap\{\pm1\}}\). In particular over
\(\mathbb Q\) the latter is the maximal real cyclotomic subfield.
The statements concern generic targets and do not assert
the same arithmetic image at every specialization.
