# Rational inverse counts and the two binary spaces in E7

## 1. What is observable

Fix a finite list of distinct nonzero dominant weights for split
simply connected E7 over \(\mathbb Q\). Take reductions of the
characteristic-zero trace maps away from a finite set of primes
depending on the list. We consider uniformly sampled targets over
\(\mathbb F_q\) on the common finite étale open of the ordered
Cartan, simultaneous Weyl quotient or Lie algebra. Here \(q\)
denotes field size. Each original generic fiber consists of
\(p_i\) pairs with the involution of the
[group theorem](E7_ALL_CLASSIFICATION.md). For each faithful
entry we also consider the extra map on the ordered torus
\[
                 t\longmapsto F_{\lambda_i}(t^2)
\]
and its Weyl quotient. The corresponding Lie target problem on
the regular semisimple locus is taking square roots **in the
centralizing torus** of the actual inverses. Equivalently it is
the inverse problem for \(g\mapsto\theta_{\lambda_i}(g^2)\),
since \(g\) centralizes this output. This extra map has
\(256p_i\) geometric points over a general target. It is
important to specify which cover is observed.

**Results of these notes.** All probabilities below have error
\(O(q^{-1/2})\) for fixed data. For the extra maps take a fixed
residue class \(q\bmod4\) when discussing limiting laws.

* On the original maps, rational inverse counts are asymptotically
  independent, also conditional on the conjugacy class of the
  Weyl return when present. For each map the count is twice a
  count of rationally split pairs. Its exact limiting generating
  polynomial is (1) below.
* On the extra maps the [isogeny theorem](E7_ALL_ISOGENIES.md),
  §4, gives two nested binary spaces \(J_0\subseteq J_1\) on
  the faithful entries. On the **unmarked** quotient and the
  Lie algebra, the limiting probabilities that every entry
  of a specified sublist has **no rational inverse** determine
  both spaces, for either residue class. No observation of the
  type of the centralizing torus is needed. Both spaces in turn
  suffice to compute the entire joint cycle law.
* For **ordered** targets the same determination holds for
  \(q\equiv1\bmod4\). For \(q\equiv3\bmod4\) the probabilities
  determine \(J_0\). In that residue class the entire ordered
  cycle law depends only on \(J_0\), even on any fixed finite
  family of further torus isogenies, with all their projections.
  This includes counting solutions over all extensions of the
  same sampled targets.
* The [independent analysis](E7_ALL_FINITE_REVIEW.md) gives
  the more detailed conditional rule for each Weyl type.
  The two unmarked conclusions also follow by averaging that
  rule, with an additional injectivity argument in §5.

These are identifiability statements in the limiting model
with known degrees. Conditioning at a fixed Weyl type can lose
information. There is no assertion of a practical statistical
procedure at the large degrees here, or that all pairs of nested
binary spaces occur.

## 2. Good reduction and the probability space

Use the [arithmetic group](E7_ALL_ARITHMETIC.md), including
the Weyl marking when applicable. Its action on geometric
components is through the cyclotomic constants. Spread a
simultaneous labeling torsor on a good affine open, its finite
group, the inverse schemes on that open and their identification
with the associated permutation covers, over a localization of
the integers. For the ordered case one may use any finite
collection of torus levels, taking one common refinement for
each weight. The trace denominators and level primes are
inverted. After adjoining the requisite roots of unity each
geometric component stays geometrically integral away from
finitely many further characteristics by
[Stacks, Lemma 37.27.5](https://stacks.math.columbia.edu/tag/0553)
and smoothness. All isomorphisms used here are on a finite open
and spread by finite presentation. With any fixed geometric
labeling, the Frobenius coset on this open is therefore
represented by the cyclotomic multiplier \(q\) times the
geometric group. We use the action raising constants to \(q\).

For a conjugacy-invariant test take a uniform element of this
coset. The error in the probability is \(O(q^{-1/2})\) by the
twist argument of [Meagher, Theorem 1.1 and §2](https://doi.org/10.1017/S0004972718000448),
as detailed for components in the [E6 calculation](E6_ALL_FINITE.md),
§2. Indeed on a chosen geometric component each element \(g\)
of that coset supplies a geometrically integral twist with
Frobenius corrected by \(g^{-1}\). Its point count in dimension
\(d\) is \(q^d+O(q^{d-1/2})\) by Lang–Weil. The bounds can be
taken uniform for fixed data using a finite group stable space
of generators of the affine coordinate ring and descent of the
corresponding linear space. Summing over suitable \(g\) counts
each passing target once per labeling on the chosen component.
This gives the formula also when the cover has constants.
An excluded target has probability \(O(q^{-1})\), so the same
limiting event probabilities apply to unrestricted samples.
We make no moment assertion for exceptional fibers.

## 3. Original inverses

For each \(p=p_i\) choose a uniform permutation of the pairs
and a uniform even vector of flips. The entries are independent
and so is any Weyl marking. Each cycle of length \(l\) on pairs
lifts to two cycles of length \(l\) for zero cycle sum and one
of length \(2l\) otherwise. The vector of cycle sums is uniform
subject to total zero. In particular a single \(2p\)-cycle
is impossible. If \(N\) counts rational points, set
\(z=(x^2-1)/2\). Its limiting law has
\[
                   \mathbb E x^N
              =\sum_{j=0}^p\frac{z^j}{j!}+\frac{z^p}{p!}.
                  \tag{1}
\]
For a proper selection of \(j\) pairs the flips are independent,
and the probability of fixing their packet labels is
\((p-j)!/p!\). Multiply the expansion in \(x^2-1\) by the
number of selections. For all \(p\) the all-zero flip event
has twice the unconstrained probability, yielding (1).
For \(j<p\) the \(j\)-th factorial moment of \(N/2\) is
\(2^{-j}\). In particular the expected count is one and as
\(p\to\infty\) the probability of at least one inverse tends to
\(1-\exp(-1/2)\) in these limiting laws. These are successive
limits. No bound uniform in growing weights as a function of
\(q\) is needed.

## 4. Extra double levels

Write \(U=Q^\vee/2Q^\vee,\ c=\omega_7^\vee,\ b=2c\bmod 2Q^\vee\).
The vector \(b\) spans the radical of the Cartan form on \(U\).
In each enlarged packet the regular deck group is the vector
space
\[
                      D=U\oplus\mathbb F_2 j
\]
where \(j\) denotes a chosen lift of twisted inversion. Take a
uniform vector of translation totals in
\[
               B=U\otimes J_0+\langle b\rangle\otimes J_1
                                 \ \subseteq U^I
\]
for the set \(I\) of faithful entries. Both spaces are defined
by the oriented orders in [the isogeny theorem](E7_ALL_ISOGENIES.md).
The flip totals are zero. The packet permutations are uniform
and independent. Conditional on the totals, the individual
shifts in \(D\) are independent between entries and uniform
with the prescribed sum in each one.

For the quotient and Lie cases draw an independent uniform
\(w\in W\), using the convention of
[the marking calculation](E7_ALL_MARKING.md). Use \(w=1\) for
the ordered base. Frobenius acts between packet labels by the
linear part
\[
     T(a)=wa,\qquad T(j)=j+(qwc-c)\pmod{2Q^\vee}
\]
followed by the individual shifts. Put
\[
 R=(T-1)D\subseteq U,\quad C=U/R,\quad
 h=|D/R|=|\ker(T-1)|,\qquad \bar b=b\bmod R .
\]
A packet fixed by its permutation has \(h\) rational points
if its shift is zero in \(D/R\), and none otherwise. Write
\(u_i\in C\) for its entry's projected total. Conditional on
these projected totals the formula for entry \(i\), with
\(p=p_i\), is
\[
   \mathbb E[x^{N_i}\mid w,u_i]
      =\sum_{j'=0}^p\frac{z^{j'}}{j'!}
            +(h\,{\bf1}_{u_i=0}-1)\frac{z^p}{p!},
                  \qquad z=\frac{x^h-1}{h}.                    \tag{2}
\]
The same expansion as in (1) proves (2). Proper selections of
shifts are uniform, and the full projected assignment can be
zero just when \(u_i=0\), with probability \(h^{1-p}\) then.

In fact the whole conditional cycle law depends only on the
projected totals. For fixed permutations one can change origins
in one packet by \(a\in D\). This changes the total by
\((T-1)a\), and bijects the uniform shift assignments with
their new total, preserving cycle type. Thus no additional
information is available inside a projected fiber. The
projected vector is uniform in
\(C\otimes J_0+\langle\bar b\rangle\otimes J_1\).

## 5. Determining the spaces without seeing the torus type

For \(S\subseteq I\) let \(r_j(S)=\dim(J_j|_S)\), the rank
of the projection on those positions. Conditional on \(w\),
\[
 \Pr(u_i=0\text{ for }i\in S\mid w)
     =2^{-a_w r_0(S)-b_w r_1(S)},\quad
 b_w={\bf1}_{\bar b\ne0},\qquad a_w=\dim C-b_w .                 \tag{3}
\]
This follows by splitting off the line of \(\bar b\) if present,
using \(J_0\subseteq J_1\). At \(x=0\) write (2) as
\(A_i(w)+L_i(w)\,{\bf1}_{u_i=0}\), with
\[
  A_i(w)=\sum_{j'=0}^{p_i-1}\frac{(-1/h)^{j'}}{j'!},
    \qquad L_i(w)=\frac{h(-1/h)^{p_i}}{p_i!}>0.
\]
Positivity uses even packet counts. Expand the product over
a sublist \(S\), use (3) on each subset and average over \(w\).
If both ranks on all proper subsets are already known, those
terms are computable. The only remaining term is
\[
                 \mathbb E_w\left[
            \left(\prod_{i\in S}L_i(w)\right)
                 2^{-a_w r_0(S)-b_w r_1(S)}
                                \right].                        \tag{4}
\]
This provides a recursion starting with the empty set.

Delete any one coordinate \(i\) from \(S\). The possible
increments of \((r_0,r_1)\) on adding it back are exactly
among \((0,0),(0,1),(1,1)\). An increment for \(J_0\) is
witnessed by an element zero on all previous coordinates and
nonzero at \(i\), hence also works in \(J_1\). The alternatives
are totally ordered coordinatewise. Formula (4) strictly
decreases along this chain if some positive-probability
marking sees each rank. In fact \(w=1\) for \(q\equiv1\bmod4\)
or \(w=-1\) for \(q\equiv3\bmod4\) gives \(T=1\), hence
\((a_w,b_w)=(6,1)\). This proves recovery in both unmarked
problems. It also works on the ordered base in the first
residue class. In the second residue class on that base
\(R=\langle b\rangle\) and \((a_w,b_w)=(6,0)\), giving just
\(r_0\) by the same recursion using only that rank.

Finally the ranks on all subsets of a labeled binary space
determine the space. For a generator matrix they give the
dependent sets of columns, hence the minimal dependent sets.
Over \(\mathbb F_2\) the indicator vectors of these sets span
the relation space by reducing any nonzero relation on a
minimal support inside it. Taking the orthogonal complement
recovers the original code. Thus there is no ambiguity of
coordinate scaling.

## 6. Why higher ordered levels cannot restore the lost bit

Suppose \(q\equiv3\bmod4\). On one arbitrary connected
isogeny over a faithful entry let the translation group be
\(A=Q^\vee/N'\). The possibly noncommuting deck group is
\(A\rtimes\langle j\rangle\). In its abelianization
\((A/2A)\oplus\mathbb F_2 j\), cyclotomic action minus
identity sends \(j\) to the projection of \(b\). This is
because \((q-1)c\equiv b\bmod2Q^\vee\). Changing one packet
origin by \(j\) therefore translates the abelianized total by
that vector. It preserves the cycle data, and bijects the
two sets of allowed shift assignments, since these are full
fibers of the abelianized totals. The same calculation holds
if this projection of \(b\) vanishes.

Choose a common refinement at each weight for any finite list
of further levels. Changing the origin on that refinement
induces compatible changes on every projected layer. Thus at
all these levels the law is insensitive to adding \(b\) in
any individual entry before projection. By §4 of the isogeny
theorem this removes all dependence on \(J_1\) beyond \(J_0\).
There is no such inference from extension-field counts on
*newly sampled* targets, where both the base field and the
Frobenius distribution have changed.

For finite controls see the [count check](tools/check_e7_all_finite.py).
It enumerates small actions, tests the conditional formula and
the recovery argument in a binary model. It does not test
good reduction at any particular prime.
