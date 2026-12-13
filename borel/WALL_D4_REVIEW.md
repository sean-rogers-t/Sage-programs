# Independent review of the three-active E theorem

## Conclusion and scope

For E6, E7 and E8 there are three simple-vertex supports of size
three per diagram. In Bourbaki order they are
\(\{2,3,4\},\{2,4,5\},\{3,4,5\}\). All positive labels on each
satisfy the full [individual monodromy rule](WALL_LIFTS.md).
This is a project deduction. The [effective theorem](WALL_EFFECTIVE.md)
supplies the geometric implication and the bounds on edge roots,
using in particular the [fourth-root exclusion](WALL_FOURTH.md).
This review checks the further determinant-face argument and its
finite computation independently. It does not reprove all those
inputs. There is no assertion here that the whole determinant is
irreducible.

I found a consequential coordinate error in the first implementation
of the D4 degree test. The middle label was missing once from each
leaf exponent. The corrected test leaves **14 weights** requiring
larger faces. These are all excluded there. Below is the mathematical
check of the correction and a separate exact implementation.

## 1. What is being excluded?

Use root letters at the simple vertex. An active node with an
inactive attached chain contributes its successive positive paths,
starting there, as letters. Its chain reflections permute those
letters. For the simple-vertex condition the inactive components
must be disjoint chains attached at their ends, at most one at
each active position. Hence the active nodes are connected.
In E the trivalent junction must be active and at least two
neighbors active (an inactive junction could not be interior to
an attached chain at the attachment). This gives exactly the
three choices above. Equivalently check the diagram criterion
of [the simple vertex theorem](WALL_SIMPLE_VERTEX.md).

Write \(A\) for the remaining factor after removing the distinguished
simple vertex component of the log Hessian determinant. Normalize
its top coefficient to one. Its centered orbit hull has nonnegative
labels \(q_i\) supported on the active positions. Use the effective
proof up to its final width test. It gives \(q_i\le m_i\) and
edge polynomials exactly \((1+x_i)^{q_i}\), where \(m_i\) is
the bound (1) there. In particular it supplies this root condition
even when that bound is too large to conclude directly. The graph
and adjunction arguments there need only
\[
    \big(C^{-1}(d-q)\big)_j+\big(C^{-1}(d-q)\big)_{j^*}\ge0
\]
at **one** end, using the actual \(q\). Thus we need exclude only
labels giving three strict reverse inequalities. For each parity
pattern put \(d_i=1+2s_i\) or \(2+2s_i\) on the support. The
\(m_i\) are now constant. The three upper width budgets at \(q=m\)
enumerate a bounded integer set for \(s\), by positivity of the
inverse Cartan entries. This yields 4,307 support and weight cases.

## 2. Why the face factors give necessary conditions

First retain the active A3 and the first inactive neighbor of
its center, a D4. In higher tests we similarly retain D5, D6 or
D7 as specified below. Let \(n\) be this retained rank. The
ordinary simple letters on the retained diagram and the path
letters there differ by a unimodular change. Write \(f\) for the
retained normalized character, \(f_j\) for the first coefficients
of the omitted path letters, and
\[
                  G=f^{n+1}\det D^2\log f
                    =\det
       \begin{pmatrix} f&(Df)^t\\Df&D^2 f\end{pmatrix}.
\]
Here \(D\) denotes independent logarithmic derivatives. We
ignore Laurent monomial units.

For **every** omitted letter \(j_0\) the face \(A_F\) divides
\[
                         G\prod_{j\ne j_0} f_j .                   \tag{1}
\]
Indeed the retained character is the top parabolic face. When
writing the determinant by Cauchy–Binet, at least \(r-n-1\)
omitted letters counted with multiplicity are needed since the
retained weights span dimension \(n+1\). At that order use each
omitted letter once except \(j_0\). Independence forces one
weight for each of these transverse letters and \(n+1\) weights
on the face. The omitted coordinate \(j_0\) of every one of
these weights is a fixed nonzero height. Expanding in the other
omitted coordinates after subtracting one face weight leaves
the bordered determinant and the square of that height. This
proves the indicated coefficient. The common \(A_F\) divides
it because all lower transverse orders in the complementary
factor vanish, by the nonzero constant transverse term of \(A\).
It is enough to use this identity in characteristic zero.

After division by the product of retained path letters \(G\)
has integer coefficients and constant one. In fact each independent
bordered term must use every path letter. To use them all just
once takes the top and the \(n\) first letters, each of multiplicity
one, with squared determinant one. Each \(f_j\) likewise has
constant one. Conversion to simple letters uses only nonnegative
powers. This verifies the integral normalization used below.

The omitted letters continuing a given chain contribute identical
coefficients by permutations fixing the retained letters. For the
first new simple root beyond a chain the attachment \(i\) in
the D4 (or in the larger test here requiring such a layer) is
a minuscule end. In the coefficient of loss one at this new
simple root, the Weyl denominator gives the tensor with the
fundamental module \(V_{\nu_i}\). Its top summand must be
subtracted since the omitted label is zero. Indeed the reflected
shifted numerator has loss one and raises the retained label at
\(i\), with sign minus. No other coset has that same loss and
zero other omitted losses. This follows by lowering the indexing
fundamental weight first at the omitted simple node and then
only at strictly positive additional costs.

For retained highest weight \(\mu\) the resulting polynomial
before monomial normalization is therefore
\[
 \sum_{\substack{\delta\in W_F\nu_i,\ \delta\ne\nu_i\\
                   \mu+\delta\ {\rm dominant}}}
                 x^{\nu_i-\delta} f_{\mu+\delta}(x).
\]
This uses the minuscule tensor rule, and is how the independent
check computes it. Changing the new simple letter into a path
letter divides by the preceding path from the active node to
the attachment. Thus in D4 the divisor is either the active
leaf letter or the product of the center and inactive leaf
simple letters. In the program it suffices to strip monomials
after univariate specialization since their exact powers are
irrelevant there.

## 3. Splitting and testing the divisibility

The centered face of \(A\) is invariant under the retained
Weyl group and has orbit hull with the restricted labels.
Each factor on the right of (1) is also invariant up to Laurent
units. For \(G\) this follows by differentiating the centered
character or changing affine coordinates on the bordered
determinant. For a layer the attachment description gives a
sum of retained characters with a common monomial normalization.

Take gcd successively with the rational factors on the right
of (1), in the rational Laurent ring. This separates \(A_F\)
into divisors of the individual factors, **without** requiring
them pairwise coprime. Each gcd and quotient remains invariant
up to Laurent units. Centering their supports removes the shifts.
The scalar multiplier is one by evaluation at identity. Indeed
the layer values there are positive, and \(G\) is nonzero there
by positive definite covariance. Centering may use the weight
lattice, which is harmless since our normalized polynomials
use differences only.

Here is why the centered labels of these pieces are nonnegative
integers adding to those of \(A_F\). Newton polytopes add.
A linear functional strictly in one chamber exposes a single
vertex of the total orbit hull. Hence it exposes a single
vertex of each summand, constant throughout that chamber by
connectedness. Symmetry after centering now gives each summand
as the orbit hull of its dominant vertex. Across each simple
wall the two vertices differ by an integral multiple of the
simple root since the latter is primitive in the root lattice.
These lengths are the claimed labels. In particular every
inactive label stays zero. The normalized pieces have constant
one and integral coefficients by Gauss's lemma, using the
primitive constant-one right sides. On every active edge they
divide a power of \(1+x_i\), so their own edge polynomials
are the corresponding powers too.

Under \(x_i=c_i t\) over a prime field, \(c_i\ne0\), let \(v\)
be the label vector of a proposed piece and
\[
                    b=C_F^{-1}(v+v^*).
\]
The unique opposite vertex ensures exact degree \(\sum b_i\)
and leading coefficient \(\prod c_i^{b_i}\) even after reduction.
The linear coefficient is \(\sum c_i v_i\). These are necessary
also for the entire \(A_F\), which we use directly at larger
ranks. A constant-one divisor must give a subset of the modular
irreducibles with their multiplicities. Normalize each to
constant one. Degrees add, leading coefficients multiply and
linear coefficients add.

In particular for D4 with the center **second**, active labels
\((i,j,k,0)\), one must use
\[
         2C_{D4}^{-1}
      =\begin{pmatrix}
            2&2&1&1\\2&4&2&2\\1&2&2&1\\1&2&1&2
        \end{pmatrix}.
\]
For \(s=i+j+k\), the opposite vertex therefore uses
\((s+i+j,2s+2j,s+k+j,s+j)\).
This corrects the first version of the main check. In larger
odd D take care to interchange the two spin nodes under opposition.


## 4. Separate replay and its limits

Run from the borel directory with SageMath, using ordinary Python
syntax and assertions enabled.

~~~sh
sage -python -B tools/audit_wall_d4.py
~~~

The [independent checker](tools/audit_wall_d4.py) does not import
the original projection, weight enumeration or determinant code.
It uses orthogonal even signed permutations and the Euclidean
simple roots to build normalized Weyl numerators \(N\) and their
denominator \(D_0\). For a polynomial \(P\) put
\(Q(P)=P D^2P-(DP)(DP)^t\). Instead of quotient-differentiating
to form a bordered matrix, the checker uses the identity
\[
 G=\frac{\det(D_0^2 Q(N)-N^2 Q(D_0))}
              {N^{n-1} D_0^{3n+1}} .
\]
This is immediate from the Hessian of \(\log(N/D_0)\). Independent
log derivatives are taken **before** substituting the common
variable. The layer computations use the positive formula above.
Polynomial division is checked to be exact. Exponents and modular
coefficients fit signed 64-bit integers here. The weighted histogram
adds nonnegative integer residues with total below \(2^{53}\),
so all its binary double additions are exact. Factorization,
division and modular tests themselves are exact finite-field
operations.

For D4 use primes 257, 269, 271 and the lines specified in the
code. For each factor retain only labels compatible with all tests
performed on that factor. Then add possible labels with the
multiplicities of the included layers, intersecting the possibilities
for **all omissions** in (1). The degree truncation at 200 is
checked against the maximal candidate. The two size guards in
the code only *skip* modular obstructions on very large lists,
by returning no restriction. The test makes no converse inference
from a modular factor.

The resulting counts are as follows, including repeated weights
on different supports. Among the 4,307 cases there are 1,109
distinct ordered triples for the D4 calculation.

| type | support | cases before D4 | still possible after D4 |
|---|---|---:|---:|
| E6 | 234 | 202 | 1 |
| E6 | 245 | 202 | 1 |
| E6 | 345 | 183 | 0 |
| E7 | 234 | 472 | 2 |
| E7 | 245 | 425 | 2 |
| E7 | 345 | 380 | 2 |
| E8 | 234 | 938 | 2 |
| E8 | 245 | 813 | 2 |
| E8 | 345 | 692 | 2 |

The surviving E6 weights have all three labels one. For E7
and E8 they have all three labels one, or the highest numbered
active node has label two and the others one.

For these 14 weights we use a second set of lines and primes
281, 331, 367, testing **the whole proposed divisor** against
the specialized products. In E6 and E7 delete node 1, so only
the bordered determinant remains. In E8 first retain nodes
2 through 7. This uses D6 and the layer at either 3 or 7,
testing both products separately since either omitted letter
can be left out. Two E8 possibilities remain at that stage.
Their residual labels in increasing node order are
\((9,9,4)\) on 234 and \((7,8,5)\) on 245, both at the input
with all three labels one. Retaining nodes 2 through 8 instead
gives a D7 bordered determinant and excludes both. Thus every
strict simultaneous width violation is impossible.

This is an internal review. It checks necessary divisibility
and its consequence for the individual group. It gives no
claim of independence of signs across multiple weights.

