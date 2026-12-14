# Simultaneous rational inverse statistics for E8 and all power maps

## 1. Questions and answers

Fix distinct nonzero integral dominant weights and reduce
their split E8 trace projections as in
[the reduction theorem](E8_ALL_REDUCTION.md). Sample a
uniform target on the common good open over \(\mathbb F_q\).
Use the ordered Cartan, the common quotient or the Lie
algebra. In the last two cases first condition on the Weyl
type of the regular semisimple target. Choose a representative
\(w\) in the convention that Frobenius on the centralizing
torus becomes \(\phi=w\operatorname{Fr}_q\) in split coordinates.
For ordered targets take \(w=1\). Write
\[
       T_a=\{t\in T(\overline{\mathbb F}_q):\phi^a t=t\},
                  \qquad a\ge1 .
\]
These are finite abelian groups. In lattice coordinates the
map is \(qw\) on prime-to-characteristic torsion. For a map
indexed by \(i\) of degree \(N_i\), observe the array
\[
 C_i(m,b)=\#\{g\ \text{over }\mathbb F_{q^b}:
                           \theta_{\lambda_i}(g^m)=h\},
                              \qquad m,b\ge1 .
\]
On the ordered and quotient bases use the corresponding
torus and torus-quotient maps. The counts agree after a
compatible marking and twist, since any inverse commutes
with its regular semisimple target. On the quotient there
is just one representative for the chosen marking.

**Fixed weights theorem (project deduction).** With no upper
bound on either \(m\) or \(b\), the **whole array jointly**
has total variation distance \(O(q^{-1/2+o(1)})\) from the
following model. The implied constant may depend on the
fixed list. All sufficiently good characteristics in the
reduction theorem are allowed. Repeat independently over
the entries, with the same \(w\).

1. Pick a uniform permutation on \(N_i\) letters.
2. For every cycle \(C\) of length \(a\), take a uniform
   \(t_C\in T_a\), jointly subject to the one constraint
   \[
            \prod_{C}\prod_{j=0}^{|C|-1}\phi^j(t_C)=1.
                                                            \tag{1}
   \]
   This means the uniform measure on this kernel.
3. Put
   \[
     C_i(m,b)=|T_b[m]|
           \sum_{\substack{C\\ |C|\mid b}} |C|\,
                    {\bf1}_{\,t_C\in m T_b}.                   \tag{2}
   \]
   Here \(mT_b\) is the subgroup of \(m\)-th powers.

For an unconditioned quotient or Lie target mix the conditional
laws with the conjugacy class proportions in \(W\), up to
error \(O(q^{-1})\) for a fixed list. Sampling on the whole
target space instead of the good open also changes probabilities
by \(O(q^{-1})\). Exceptional fibers need no estimate on their
number of points for this conclusion.

**Growing weights theorem (project deduction).** Take a fixed
number of distinct entries from the box of label bound \(D\)
of that reduction theorem. Allow them to vary with \(q\),
assuming
\[
     \ell=\operatorname{char}\mathbb F_q\nmid M_D,\qquad
        \log D=o(\log q),\qquad \min_i N_i\longrightarrow\infty .
\]
Fix \(R\ge1\). For every \(i\) and \(1\le a\le R\), replace
the cycles of length \(a\) by an independent Poisson number
of cycles of mean \(1/a\). Give each cycle an independent
uniform mark \(t_C\in T_a\), omitting (1). Then (2) holds
in total variation up to \(o(1)\) simultaneously for **all**
\(m\ge1\) and \(1\le b\le R\). In fact the contributions of
the cycles of lengths at most \(R\) have this approximation
over every extension at once. Longer cycles can of course
also contribute when \(b>R\). The growing-degree hypothesis
holds if each largest label tends to infinity by the
[degree growth theorem](E6_ALL_GROWTH_REVIEW.md).

For instance the original rational counts tend jointly to
independent Poisson variables of mean one. For any single
power \(m=m(q)\), put \(L=|T_1[m]|\). The corresponding
counts given \(w\) are approximated by independent variables
\[
                      L\cdot\operatorname{Poisson}(1/L).
\]
In particular the chance of at least one rational inverse
is \(1-\exp(-1/L)+o(1)\), with absolute error. Different
powers of one entry must use the same marks. The theorem
does not approximate the marks themselves by independent
uniform torus points in total variation. It concerns counts
and the finite divisibility and order information specified
below.

## 2. A finite statistic for infinitely many tests

For a cycle of length \(a\) put \(L=\operatorname{ord}(w^a)\).
Record the order of \(t=t_C\) in \(T_a\). For each prime \(l\mid L\)
and \(0\le s<v_l(L)\), also record the largest
\(0\le j\le v_l(|T_{a l^s}|)\) for which
\(t\in l^j T_{a l^s}\). The cap means that a zero primary
component is recorded as fully divisible. These data are
unchanged by moving the start of the cycle.

**Claim.** They determine \(t\in mT_{ar}\) for every
\(m,r\ge1\). Work one prime power \(l^j\) of \(m\) at a time
by primary decomposition. The characteristic prime is
irrelevant. Put \(s=v_l(r)\). Existence of the root is
unchanged on replacing \(r\) by \(l^s\). Indeed, in additive
notation take the sum of the conjugates of a lift in the
larger group. Multiplication by \(l^j\) sends this sum to
\(u t\), where \(u=r/l^s\). Since \(u\) is prime to \(l\),
a Bézout combination of the sum and \(t\) gives a lift in
the smaller group. The reverse implication is immediate.
This also allows *adjoining* any degree prime to \(l\).

If \(s<v_l(L)\) read the stored depth, including the capped
case by the known order of \(t\). Otherwise adjoin the
prime-to-\(l\) part \(L'\) of \(L\). The resulting group
is the split group
\[
                  (\mathbb F_{q^{a l^s L'}}^\times)^8 .
\]
In a product of cyclic groups of this common size \(Q\),
a point of order \(d\) is an \(l^j\)-multiple exactly when
\[
             v_l(d)\le \max(0,v_l(Q)-j).
\]
This proves the claim, including \(w=1\) and \(l=2\).

For bounded \(a\) there are only \(q^{o(1)}\) possible
records. Indeed \(|T_c|=|\det(q^c w^c-1)|\le(q^c+1)^8\).
The possible orders are divisors of \(|T_a|\), and the
elementary divisor bound gives \(q^{o(1)}\) of them.
For example in the product of local divisor counts bound
each factor \(v+1\) by \(p^{\epsilon v}\) for all sufficiently
large primes and absorb the finitely many others into
\(O_\epsilon(n^\epsilon)\) with a constant. The number of
depth tests is bounded and their ranges are logarithmic.

Specifying a record is a linear combination of
\(q^{o(1)}\) subgroup indicators with coefficients of
absolute value at most one before combining equal terms.
Use Möbius inversion on the order and differences of
nested subgroup tests for the depths. Each subgroup
indicator has character expansion of total absolute
coefficient sum one by averaging over its annihilator.
This remains true for products on a fixed number of cycles
and after restriction to (1) or any subgroup. Thus a
uniform bound for *every* multiplicative character suffices,
even when the powers being tested have no growth bound.

## 3. Twisted tuples and character sums

Fix numbers of distinct labels \(n_i\le N_i\) from each
entry and a permutation of those labels in each entry. Let
\(n=\sum n_i\), held bounded for this estimate. Take the
variety \(X\) of ordered choices of these distinct inverse
points over the common good ordered open. It is smooth of
dimension eight and geometrically connected by the
[joint reduction theorem](E8_ALL_REDUCTION.md). Twist by the
given permutations and by \(w\) on the entire diagram of
torus points and ordered targets. Choose the convention
that for a rational tuple with points \(t_j\), one has
\(\phi t_j=t_{\sigma j}\). The geometric variety is
unchanged. Its rational points mark the required cycles
and choose their starting points.

The tuple defines a morphism to a torus \(P\). Over the
algebraic closure use the product of \(n\) source tori,
imposing product one among the \(N_i\) coordinates whenever
\(n_i=N_i\), by [the total identity](E8_ALL_POWERS.md).
Twist by the same Frobenius action. In particular \(P\)
is connected. Its rational points are exactly one \(T_a\)
per cycle, with (1) imposed on the complete entries.
The uniform measure on this group is the desired mark model.

**Connectedness with arbitrary roots.** Pulling back
multiplication by any \(l\) prime to the characteristic
on \(P\) gives a geometrically connected cover of \(X\).
Indeed over the algebraic closure one is labeling distinct
original points and choosing their \(l\)-th roots. At a
complete entry their product must be one. At a partial
entry any tuple of translations can be balanced using
one unused label. The power theorem after reduction
therefore acts transitively on the whole fiber, including
independently across entries.

**Uniform estimate.** For any complex character \(\chi\)
of \(P(\mathbb F_q)\) the tuple sum satisfies
\[
    \sum_{x\in X(\mathbb F_q)}\chi(t(x))
       ={\bf1}_{\chi=1}\, q^8
                  +O_n(D^{O_n(1)} q^{15/2}).                   \tag{3}
\]
The constant is uniform in the character and its order.
Here is the cohomological justification.

* The [Lang construction](https://javier.fresan.perso.math.cnrs.fr/convolution-equidistribution.pdf#page=30)
  gives a lisse rank-one sheaf with this trace function,
  after choosing an auxiliary prime different from the
  characteristic and a complex realization. The Lang
  isogeny has kernel \(P(\mathbb F_q)\) of order prime to
  the characteristic. Over the algebraic closure it is
  dominated by multiplication by that order, for instance
  by factoring that multiplication through its kernel.
  Its pullback is therefore connected by the preceding
  paragraph. A nontrivial character stays geometrically
  nontrivial on \(X\).
* The sheaf has finite monodromy and weight zero. Apply
  the Grothendieck–Lefschetz trace formula and Deligne's
  [compact-support weight bound, Weil II, 3.3.1 and 3.3.10](https://web.math.princeton.edu/~nmk/RMFEM.pdf#page=279).
  Top compact cohomology in degree 16 contributes exactly
  the indicated main term by duality and geometric
  connectedness. The remaining eigenvalues have absolute
  value at most \(q^{15/2}\).
* To bound the number of eigenvalues, work geometrically.
  Present \(X\) as a closed affine variety with the ordered
  target, each torus letter and its inverse, the prescribed
  gradient equations and one inverse of a product of the
  base exclusions and the differences of adjoint traces
  testing distinctness within entries. The number of
  variables and equations is bounded in terms of \(n\),
  their degrees by \(D^{O_n(1)}\). Twisting does not change
  this geometric presentation. Drop one coordinate torus
  from each complete product to split \(P\) geometrically.
  The geometric character sheaf is an external product
  of Kummer sheaves in these coordinates, because its
  covering is dominated by multiplication. Thus its
  pullback is a tensor product from the individual torus
  letters. The complexity of a Kummer sheaf on the
  multiplicative group with its standard embedding is
  bounded independently of order by
  [Sawin et al., Proposition 7.5](https://arxiv.org/pdf/2101.00635#page=54)
  for a nontrivial character, and directly for the constant
  sheaf. One can extend the finite field to realize any
  required geometric Kummer character. The polynomial
  presentation bound for the coordinate maps in
  [Proposition 6.21](https://arxiv.org/pdf/2101.00635#page=38)
  is polynomial in the degrees for fixed dimensions and
  number of equations. Apply pullback and tensor continuity
  in [Theorem 6.8, (5) and (8)](https://arxiv.org/pdf/2101.00635#page=30).
  The resulting complexity bounds the sum of compact Betti
  numbers by taking the full ambient linear space in its
  definition. The same polynomial bound for the constant
  sheaf also follows from Proposition 6.21 applied to the
  structure map.

This proves (3). For \(n=0\) simply count the good open
in the twisted eight-space, which is a vector space over
\(\mathbb F_q\) by linear descent. It has
\(q^8+O(D^{O(1)}q^7)\) points. Hence for a prescribed
tuple record §2 turns the **average number of marked
tuples per good base point** into its uniform \(P(\mathbb F_q)\)
probability with error \(D^{O_n(1)}q^{-1/2+o(1)}\).
This remains true in summed absolute error over all possible
records, since for fixed \(n\) even their number is
\(q^{o(1)}\). The tuple averages are measures on records,
without conditioning on the existence of a tuple.

## 4. Recovering the joint laws

For fixed weights take every \(n_i=N_i\) and sum over
the specified permutations. Each target has exactly
\(\prod_i N_i!\) full labelings, each associated with
one permutation tuple. Dividing by this constant gives
uniform independent permutations followed by the uniform
marks with constraint (1), up to the indicated total
variation error. Given the records, formula (2) follows
since each of the \(a\) original points gives the same
root test and a nonempty root fiber is a coset of the
kernel. This deterministic passage cannot increase total
variation distance. Thus all powers and all extension
degrees are included at once.

For growing weights prescribe any fixed numbers \(k_{ia}\)
of ordered, distinct, length-\(a\) cycles for \(a\le R\).
Eventually all \(n_i=\sum_a a k_{ia}\) are smaller than
\(N_i\). The marks are now unconstrained. Divide the tuple
average by \(\prod a^{k_{ia}}\) to forget the choices of
starting points. The resulting factorial moment measures
on records differ in summed absolute error by \(o(1)\)
from the corresponding factorial moment measures of the
independently marked Poisson model. This holds for **each
fixed moment order**, with no uniform assertion over all
orders.

Here is why the comparison remains valid for growing
record spaces in total variation. Combine type, length
and record into a single finite mark set and use the
ordered factorial measures \(\alpha_j\) of the random
multiset of cycles of lengths at most \(R\). For each
fixed \(j\) the measures just obtained give
\(\|\alpha_j-\alpha_j^{\rm model}\|_1=o(1)\), by the finitely
many assignments of type and length. Total factorial masses
tend to \(\Lambda^j\) with
\(\Lambda=\sum_i\sum_{a\le R}1/a\). To impose exactly \(j\)
cycles on an ordered choice of \(j\), sum over additional
unused cycles by inclusion–exclusion, forgetting their marks.
Truncation after \(k\) extra cycles uses
\[
                  \sum_{l=0}^k \frac{(-1)^l}{l!}
                                      \operatorname{pr}_*\alpha_{j+l}
\]
and the absolute error has mass at most
\(\|\alpha_{j+k+1}\|_1/(k+1)!\) by the binomial inequalities.
For each fixed \(j\) let \(q\) grow first, then \(k\) grow.
Divide by \(j!\) and forget the ordering. This gives summed
absolute convergence at size \(j\). The tails in \(j\) are
uniformly small by the first moment. This proves the stated
total variation result even though the finite mark set
depends on \(q\).

## 5. Sampling on the other bases

For the quotient every rational point of a given type
has \(|C_W(w)|\) markings with that prescribed return.
Thus sampling the twisted ordered base gives the conditional
law. The number of quotient points of the type on the open
is \((q^8+O(D^{O(1)}q^7))/|C_W(w)|\). On the Lie algebra
each such target class has
\(|G(\mathbb F_q)|/|T_1|\) rational elements. This follows
from Lang's theorem for the connected split group to obtain
a diagonalizer with the prescribed return and for the
connected torus centralizer for rational conjugacy.
The factor is constant for fixed type and
\(|T_1|=q^8(1+O(q^{-1}))\). These counts give the class
proportions in §1. The regular semisimple complement is
contained in a fixed discriminant hypersurface, and the
additional exclusions have proportion \(O(D^{O(1)}/q)\)
by the same twisted counts. This suffices also for
the growing-weight statement.

The proofs concern the split trace maps on actual points.
For growing weights the answer is a law for fixed lengths
of original cycles, without a uniform estimate on all
cycle lengths when the degrees themselves increase. There
is no claim of equidistribution for a given small field
or for individual targets.
