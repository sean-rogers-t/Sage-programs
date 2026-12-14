# How low can a pencil on an E8 inverse curve be?

For a nonzero E8 highest weight let \(p=N_\lambda\), and
write \(C_k\) for the smooth projective curve of unordered
\(k\)-subsets of its actual inverses over a general affine
line on the ordered Cartan or on the Lie algebra.
Work over an algebraically closed field of characteristic
zero. Gonality is the least degree of a nonconstant rational
function. Put \(D=\max_i d_i\) for the largest Dynkin label.

**Theorem (project deduction).** For \(1\le k<p\),
\[
 \operatorname{gon}(C_k)\ge7138,\qquad
 \operatorname{gon}(C_k)\gg D^7,\qquad
 \operatorname{gon}(C_1)=\operatorname{gon}(C_{p-1})\asymp D^7.
\]
The implicit constants depend only on E8. For the singleton
there is also the effective lower bound
\(p/(16a_8+14)\) with \(a_8=(\lambda,\omega_8)\).
These statements concern the inverse points without
an extra Weyl marking. The curves are connected by the
[symmetric group](E8_ALL_CLASSIFICATION.md) and general
linear section. The [arithmetic application](E8_ALL_SPECIALIZATION.md)
concerns the Galois group after specializing this line.

## 1. Extension and the singleton

First take ordered lines. On the normalization \(Z\) of
\(\mathbb P^8\) in the subset field and on birational
models let \(H\) designate hyperplane pullback. Write
\(N=\binom pk\). By the [pencil extension lemma](E7_ALL_PENCIL_GROWTH.md),
§1, a pencil of degree \(d<N/16\) on the general line
curve extends to a rational pencil of moving degree
\[
            R=H^7 L\le \frac{d}{1-14d/N}                  \tag{1}
\]
on a smooth model, with \(L\) its class after removing
fixed divisors. The lemma is dimension independent.
Its proof builds a rank-two sheaf in each dimension,
uses the discriminant inequality in
[Langer, Theorem 3.13](https://arxiv.org/pdf/2107.03125#page=8)
for the repeated nef class of positive top self-intersection,
and bounds the moving degree \(x\) of the extension by
\(x<N/2,\ x-x^2/N\le d\) at one step. The reciprocal loss
is at most \(2/N\) for each of seven steps. It also checks
restriction along all cuts and provides a second instability
argument via surfaces.

For one inverse use the torus as birational model. For
any nonconstant rational pencil pick a root cocharacter
along whose general translate the pencil varies. This is
possible since the roots span. On this curve \(H\) has
degree at most \(2a_8\), by the range of character exponents
and transitivity on roots. The degree of \(L\) is at least
one. These statements hold on a common resolution, by
taking the closure of a general translated one-parameter
subgroup and normalizing.

Every rational \(0<t<p/(8R)\) makes a multiple of \(H-tL\)
effective on that resolution. Indeed take a general fiber
\(E\) of the pencil, so \(L|_E\) is trivial. From the section
sequence and the Hilbert polynomial of the pushforward to
projective space,
\[
 h^0(nH-ntL)\ \ge\
        h^0(nH)-nt\,h^0(E,nH|_E)
        = \left(\frac{p}{8!}-\frac{tR}{7!}\right)n^8+O(n^7)
\]
for divisible \(n\). General translates cover the torus,
so intersecting this effective multiple with one such
curve gives \(t\le 2a_8\). Thus \(R\ge p/(16a_8)\).
Formula (1) gives the asserted singleton lower bound
also when \(d\ge p/16\), since \(a_8\ge2\).

**Size of the ratio.** We have
\[
                   p/a_8\ \ge\ 164\,160 .                     \tag{2}
\]
In the [second-degree proof](E8_ALL_SECOND.md) the deletion
2 angular degree is at least seven except perhaps for
the two A7 end fundamentals, the all-one pattern and the
empty support on that chain. This sharper form of the
chain test is checked directly in both orders by the
[numerical verifier](tools/check_e8_all_gonality.py).
A label at least seven on the chain suffices by A1.
Otherwise branch on the digits zero through six, pruning
at angular bound seven. Since \(a_2/a_8\ge3/2\), all
discarded cases give at least \(17280\cdot7\cdot3/2\).
For the all-one pattern use \(a_5\ge a_8\) and deletion 5.

For the remaining patterns put \(l=d_2\). On the pure
2 ray with \(l\ge3\) use deletion 1, giving at least
\(2160\cdot(5/3)\cdot3^6\) after division by \(a_8\).
With node 1 also present and \(l\ge2\) use deletion 3,
giving at least \(69120\cdot 2^6\), since \(a_3\ge a_8\).
With node 8 present and \(l\ge2\) deletion 5 suffices.
All other nonadjoint cases have \(a_8\le8\) and
\(p\ge9\,778\,560\). At the adjoint equality holds
in (2). This proves \(R\ge10\,260\) uniformly, and
\(p/(16a_8+14)\ge328320/46>7137\).

## 2. Subsets of size at least two

Use complements to assume \(2\le k\le p/2\). Suppose
there is an ambient pencil with \(R<10\,260\).
The Weyl action on the subset field transports this pencil.
Any two translates are algebraically dependent. Otherwise
on a resolution of their product the class of a general
fiber has positive integral degree against \(H^6\)
since it meets the quasi-finite locus. Cutting to a surface
and applying Hodge index to the sum of the two nef classes
bounds that number by \(2R^2/N<1\), a contradiction.

Consequently the translates generate the function field of
a smooth projective curve \(B\) with Weyl action. Resolve
the rational map to it and put \(b=H^7 E\) for its general
fiber \(E\). The original pencil has degree \(R/b\) on
\(B\). In particular \(1\le b\le R\).

**A bound on \(b\).** On this model \(K+H\) is effective,
and sections of \(H\) give a birational map onto their
image. Here are the details. At each divisorial place in
a splitting field the differential identity
\[
                      d\chi=(h,d\log t),\qquad h=D\chi(t),
\]
bounds the pole of \(\chi\) by the largest pole of the
target coordinates, by the coefficient of a uniformizer
differential. The sum \(q_I=\sum_{i\in I}\chi(t_i)\)
therefore gives a section of \(H\). The summands are not
all equal. Otherwise \(\chi\) would descend rationally
to the target. The inverse through the identity makes that
function holomorphic near zero. By density, composition
then gives \(\chi\) near every point over zero. But every
torus involution goes to zero, and some involution changes
the value of at least one weight to \(-1\), since weight
differences generate the root lattice. Thus the character
differs there from its dimension. Under \(S_p\) any
difference of distinct subset incidence vectors spans
the standard representation under its translates, by
subtracting transposes. It follows that \(q_I\) separates
the subsets over a general point.

Sum the torus logarithmic volume forms over \(I\) using
one fixed orientation. This descends to a rational top
form in the subset field. It is nonzero since vanishing
of all \(k\)-subset sums would by exchanges force each
nonzero term to vanish. Over a finite target an escaping
torus valuation has positive exposed height. Its seven
angular residue coordinates satisfy a nonzero face
equation by the leading gradient, so a wedge of seven
angular log differentials vanishes on the residue field.
Thus the possible single log pole has zero residue.
Over infinity at most a log pole occurs. These bounds
descend by the top-form rule \(e\,\mathrm{ord}+e-1\)
at ramification index \(e\), proving effectivity of \(K+H\).
All arguments apply on further smooth resolutions.

Take a general component of a smooth general fiber \(E\)
and cut it by six general target hyperplanes. The resulting
curve is smooth irreducible by Bertini, since a general
component meets the quasi-finite open. If its \(H\)-degree
is \(b_0\le b\), adjunction gives \(2g-2\ge5b_0\).
Indeed the normal bundle of the fiber is trivial and the
curve is not in the fixed zeros just used. The sections of
\(H\) give a birational model of degree \(b_0\), so by
plane projection \(2g\le(b_0-1)(b_0-2)\). Hence \(b\ge8\).

**The action on the curve.** The translates on \(B\)
have degree \(l=R/b\) and generate its function field,
so \(g(B)\le(l-1)^2\). Adjoin one function at a time,
using the birational image in the product of the previous
curve and a projective line. If the map to the previous
curve has degree \(a\) and the new function degree \(c\)
on this intermediate curve, its genus is at most
\(a(l'/a-1)^2+(a-1)(c-1)\le(l'-1)^2\), with \(l'\)
the bound at that stage, since \(a,c\le l'\). This is
the product adjunction proof of the Castelnuovo–Severi bound.

For genus at least two,
\(84(g(B)-1)<|W|/2\), so Hurwitz gives a noncentral
kernel element. In genus zero or one the even sign changes
of D7 have elementary abelian rank six. Dividing by at most
the center would leave rank at least five, impossible on
either curve. On the projective line use the centralizer of
an involution, and on an elliptic curve use translations of
order two and the cyclic origin stabilizer.

Thus some root line and its distinct image have reflections
inducing the same action on \(B\). The stabilizing E7
acts transitively on orthogonal root lines and also on
the nonorthogonal lines other than the given one, using
the residual 56. Equality for one pair thus identifies
all reflections in the same pair relation. Both the
diagram and its complement are connected. The action
therefore kills \(W^+\), the even subgroup.

**Places at infinity.** Normalize the graph of the map
to \(B\) over \(Z\). In one \(W^+\)-orbit of primes
over generic infinity the primes either map to the same
point of \(B\), or all dominate \(B\). In the first case
their residue degrees sum to at most \(b\) by intersecting
that fiber with \(H^7\). In the second their multiplicities
sum to at most \(b\), by intersecting the pullback of
infinity with a general fiber and \(H^6\). Each dominating
prime contributes positively on its quasi-finite open.
Thus one orbit larger than \(R\) suffices.

At a prolonged place of generic infinity in the splitting
field write \(h=s^{-e}h_*+\cdots\). Each inverse has a
nonzero order vector \(v_i\) in the torus. Write
\(c_i=-v_i/e\). The differential identity above gives
\(\chi(t_i)=s^{-e}c_i(h_*)+\cdots\). The entire multiset
of the \(c_i\) in a subset is recoverable from its prime,
by taking the residue of the polynomial with roots
\(\chi(t_i)/h_1\), where \(h_1\) is a general target
coordinate. The roots there are the corresponding linear
forms in the general direction divided by \(h_{*,1}\).
Distinct linear forms give distinct residues. The entire
multiset on all \(p\) inverses is Weyl stable, by conjugacy
of prolonged places and equivariance. Every usable facet
supplies the vector \(\omega_j^\vee/a_j\) by the dominant
angular map of the [facet lemma](E6_ALL_MINIMUM.md).
In E8 the vector itself with its sign is recovered.

Unless the only label is at 2, reserve the orbit of
17,280 vectors from deletion 2. The even subgroup is
transitive since a retaining reflection is odd. If each
vector occurs \(M\) times, choose a subset with
\(\min(M,k)\) copies of one of them, at most \(M-1\)
of each other reserved vector, and any outside letters.
This is possible since the total capacity for \(k>M\)
is \(p-17279\). That uniquely most frequent reserved
vector gives the required orbit size.

On the remaining ray reserve the 2160 vectors from
deletion 1. Select a pair of directions proportional
in the standard E8 model to
\(2e_8,\ e_8+e_1+e_2+e_3\). Both are in the norm-four
orbit. For \(k\le2M\) distribute the subset over these
two with both present. Otherwise fill both and allow
at most \(M-1\) of each other reserved vector, with
total capacity \(p-2158\). The pair is recovered from
the multiset. Its unordered orbit has size at least
\(2160\cdot14/2\), since even permutations of the first
seven positions alone move the second vector in 35 ways
fixing the first. Again the even group is transitive
on the first vector. All subsets used occur by symmetric
monodromy. Both contradictions show \(R\ge10\,260\).

Now (1) and \(N\ge328\,320\) prove the claimed bound.
The [checker](tools/check_e8_all_gonality.py) compares
the rational constants and reconstructs both chain tests.

## 3. Growth and Lie lines

For growth apply the [residue field comparison](E7_ALL_PENCIL_GROWTH.md),
§§4–5, in rank eight. Here is the argument and the change
of exponents. Choose a leaf different from a node with
label \(D\), retaining a connected active diagram. The
inverse prime of that facet has order \(h\asymp D\)
over infinity and rational angular residue field of degree
\(f\asymp D^7\) over the direction field. This uses
[the uniform degree estimate](E6_ALL_GROWTH_REVIEW.md)
for angular log gradients in rank seven. The same estimate
on the full torus gives \(p\asymp D^8\).

Choose a subset containing one specified sheet of that
vector and no other of its vector, possible by the
equal multiplicities in a nontrivial orbit and \(k\le p/2\).
In the decomposition group the subset stabilizer now fixes
the selected sheet. Consequently the completed subset field
contains the completed singleton field. Its prime has
ramification at least \(h\) and contains the angular
residue field. A vertical prime for an ambient pencil
forces \(R\ge f\). Otherwise restrict to the prime and
take the norm of a generic constant translate of the
function down to the angular field. This gives a nonconstant
pencil of no larger moving degree, by interpolation of the
norm polynomial and pushforward of pole divisors. The
mixed intersection argument of §1 on the angular rational
torus gives degree \(\gg f/D\), since the angular map
has projective degree \(O(D)\) on a fixed rational chart.
The multiplicity \(h\) in the infinity pullback thus gives
\(R\gg D^7\) also in this case. Equation (1) transfers the
order to the line. For a singleton fixing a torus letter
and seven general target hyperplanes gives an upper bound
\(O(D^7)\) by Bézout. This proves the ordered growth claim.

For the Lie lower bound specialize a general Lie line
to a general Cartan line by a small independent Lie
perturbation. At the Gauss valuation in the line parameter
the unmarked inverse cover is finite étale with residue
the connected ordered subset cover, by regular semisimple
diagonalization. A pencil reduces to one of at most its
degree as in [the valuation proof](E7_ALL_HEIGHT.md), §2.
After a finite complete extension of the constants,
normalize the function by translating and scaling to
obtain nonconstant residue. Infinite cancellation would
make the original function constant by completeness.
The residue degree inequality proves the transfer.
For the singleton upper bound use the adjoint character,
which separates inverse points and has degree \(O(D^7)\)
on the line by the [invariant computation](E8_ALL_SPECIALIZATION.md).

~~~sh
PYTHONPATH=src:tools sage -python tools/check_e8_all_gonality.py
~~~
