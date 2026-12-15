# Independent local permutations force projective dimension

This is a project lemma for turning partial information about
monodromy into an alternating lower bound. The small sets
here may have just two points. In particular the estimate
does not require one permutation to be a transposition on
the whole generic fiber.

## Independent exchanges

Let some subgroup of \(\mathrm{PGL}(V)\) preserve each of
\(m\) disjoint unordered pairs of distinct projective points.
Suppose its permutations on those pairs give all \(2^m\)
choices of exchanges. Then
\[
                              \dim V\ge m .
\]
The field can be arbitrary. For a finite field, a subgroup of
\(\mathrm{P\Gamma L}(V)\) with the same property gives
\(\dim V\ge m-1\).

To prove the linear assertion take the span of the selected
points and decompose the list into connected components of
its vector matroid. Concretely choose a basis from the
points, and join each point to the basis positions with
nonzero coefficient in its expansion. Components span a
direct sum. They are intrinsic since the elementary
dependencies just used are circuits and every circuit lies
in one such summand. A linear transformation fixing every
selected line is scalar on each component by the same
coefficient test.

An exchange sending an endpoint into another component,
fixing all other selected points, can only exchange two
singleton components. All other pairs consequently lie
within components. A component of one or two whole pairs
already has dimension at least the number of pairs.
In a component of \(l\ge3\) pairs restrict one independent
exchange per pair to its span. Their squares and mutual
commutators are scalar there. In fact the lifts commute
because any two share a fixed projective point in a third
pair. Pass to the algebraic closure and normalize their
squares to one.

In odd or zero characteristic they can be diagonalized
simultaneously. Since their projective actions are independent,
the space has dimension at least \(l+1\), by the rank of
the group of signs modulo scalars. In characteristic two each
lift fixes the other endpoints as vectors. Subtract the identity.
The resulting operator kills one chosen vector in each other
pair but moves the chosen vector in its own pair nontrivially.
Thus the \(l\) chosen vectors are independent. This proves the
claim by adding the dimensions. In the semilinear case passing
to the linear projective subgroup loses at most one binary
generator, since the field quotient is cyclic. Project onto
independent remaining coordinates and apply the assertion
to those pairs.

## Independent symmetric sets

Suppose the same arrangement instead induces all of \(S_d^m\)
on \(m\) disjoint \(d\)-sets, \(d\ge3\), with no restrictions
on points outside these sets. Let \(k=\dim V\), the homogeneous
**vector** dimension. Here are sufficient bounds.

| \(d\) | Over \(\mathbb F_2\) | In \(\mathrm{PGL}\) over any other field | In \(\mathrm{P\Gamma L}\) over finite extensions |
| --- | ---: | ---: | ---: |
| 3 | \(2m\) | \(m+1\) | \(m\) |
| 4 | \(3m\) | \(2m\) | \(2(m-1)\) |
| 5 through 7 | \(m(d-3)\) | \(m(d-3)\) | \(m(d-3)\) |
| \(d\ge8\) | \(m(d-1)\) | \(m(d-1)\) | \(m(d-1)\) |

The last row is the existing
[configuration argument](REGULAR_ALTERNATING_THEOREM.md).
For the others take the linear projective subgroup. In its
permutation image the derived subgroup \(A_d^m\) is still
present.
For \(d=3,4\) one can recover full \(S_d\)'s
on at least \(m-1\) sets by discarding at most one.
Indeed modulo \(A_d^m\) the image is cut out by at most
one linear equation in the signs. In the purely linear
case retain all sets.

Add the retained sets successively, using at each step the
subgroup fixing every earlier point and surjecting onto
\(S_d\) on this set, or \(A_d\) when \(d\ge5\). Its linear
lifts are diagonal in a basis of earlier points on their
span. The new points cannot all lie there, since the
displayed group is nonabelian. Hence none do by transitivity.
Project modulo that span. The projected points are distinct
or all equal by double transitivity. If all equal, the
action on the enlarged span is an extension of a diagonal
group by an abelian group of shears, hence metabelian.
This is impossible for \(S_4\) or for \(A_d,\ d\ge5\).
Over the binary field the same action would be abelian,
also excluding \(S_3\). Thus binary triples require
dimension at least two at each step and binary four-sets
require three, since a binary projective line has only
three points. Over other fields the first triple requires
two and subsequent triples contribute at least one. Each
four-set requires at least two new dimensions. Finally
for \(d\ge5\) the projected configurations have dimension
at least \(d-3\) in vector terms. Otherwise any \(k'+1\)
of the points would be a projective frame in their
\(k'\)-dimensional span by transitivity on subsets, leaving
at least three others for a three-cycle fixing a frame.
This is impossible. These arguments prove the table.

## Consequence for doubly transitive groups

Let \(p\) be the full permutation degree. Suppose either
\(d\ge3,\ m\ge8\) or \(d\ge8\) and \(m\ge2\) or
\(d\ge13\). A doubly transitive group with such a
configuration contains \(A_p\) if
\[
                  p<7\cdot2^{T-5},
 \qquad
 T=\begin{cases}m(d-1)&d\ge8,\\
            \lfloor m(d-1)/2\rfloor&3\le d\le7.
    \end{cases}
\]
The following two sufficient cases are also valid.
\[
   (d,m)=(3,8),\quad p\le6144,\qquad
   (d,m)=(4,8),\quad p\le248832.
\]

For the proof use the published finite doubly transitive
classification as in the cited configuration argument, see
[Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
The possible nonalternating types satisfy the following tests.

* An affine action of degree \(l^a\), \(l\) prime, gives a
  linear projective configuration over \(\mathbb F_l\)
  of vector dimension \(a+1\).
* A projective action in dimension \(k\) over \(\mathbb F_u\),
  including semilinear extensions and the dual action, has
  \(p=(u^k-1)/(u-1)\).
* The symplectic actions in dimension \(2e,\ e\ge3\)
  on quadratic forms give a binary affine space of dimension
  \(2e\), with homogeneous dimension \(2e+1\). Their degrees
  are \(2^{e-1}(2^e\pm1)\).

In all three cases the dimension bounds imply
\(p\ge7\cdot2^{T-5}\), using \(1-2^{-e}\ge7/8\).
For eight triples the binary affine degree is at least
\(2^{15}\), the odd affine degree at least \(3^8\),
the projective degree at least \(2^{16}-1\) over the
binary field, \(1+3+\cdots+3^8\) over odd prime fields
and \(1+4+\cdots+4^7\) over proper extensions. The
symplectic degree is at least \(7\cdot2^{16-5}\).
These all exceed 6144. For eight four-sets the respective
dimension bounds are \(24,16,24,16,14,24\), which give
degrees above 248832.

* In the unitary plane, Suzuki and Ree actions, fixing
  two distinct points of one set still allows \(S_d^{m-1}\)
  on the others and \(S_{d-2}\) on the remainder of the
  first set. The two-point stabilizer is cyclic extended
  by field automorphisms, including the diagonal extension
  in the cyclic part for the unitary action. See
  [Algorithmic Recognition of Actions of 2-Homogeneous
  Groups on Pairs](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AB449B64BCA7D8ABD2BF2355920C25B5/S1461157000000164a.pdf/div-class-title-algorithmic-recognition-of-actions-of-2-homogeneous-groups-on-pairs-div.pdf#page=23).
  Thus it is metacyclic, as are all its subgroups and
  quotients. This excludes a nonsolvable group and also
  seven independent \(S_3\)'s by their elementary abelian
  sign quotient. The small degree-28 action, if treated
  separately, is excluded by the same divisibility test
  as the isolated actions below.
* In the isolated actions one needs the full divisor
  \((d!)^m\). The ranges above require respectively
  \(3^8,\ 7^2\) or \(13\). None divides the orders
  even with possible outer extensions. For detail,
  \(\mathrm{PSL}_2(11)\), \(A_7\), the Mathieu groups
  and \(\mathrm{P\Gamma L}_2(8)\) have at most three
  factors of 3, at most one 7 and no 13, including the
  relevant extensions. See the ATLAS entries for
  [Mathieu 24](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M24/),
  [HS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/HS/)
  and [Co3](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Co3/).
  The last two have 3-parts \(3^2,3^7\), respectively,
  7-part seven and no 13. Their outer groups have
  orders two and one.

This proves the tests. If several configurations are known
on the same action, each dimension bound applies separately,
and one may take their maximum. Adding the dimensions of
configurations seen in different degenerations would require
a simultaneous argument.

## Binary sets on longer tails

For \(d=2,\ m\ge11\) the same implication holds with
\(T=m\). Indeed use the independent exchange lemma.
Affine and symplectic actions, and projective actions
over prime fields, still have vector dimension at least
\(m\). Over a proper extension the projective degree
is at least \((4^{m-1}-1)/3\), more than sufficient.
Fixing the first pair pointwise still gives a quotient
of order \(2^{m-1}\) and exponent two, impossible for a
subgroup of a metacyclic two-point stabilizer. In the
isolated actions even the full group orders including
permitted extensions have 2-part at most \(2^{10}\).
For the Mathieu list one can also use the ATLAS orders of
[M11](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M11/),
[M12](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M12/),
[M22](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M22/),
[M23](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M23/)
and [M24](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M24/), whose 2-parts
are \(2^4,2^6,2^7,2^7,2^{10}\) respectively. Here
\(M_{12}\) and \(M_{22}\) allow outer order two.
The small degree-28 Ree action has order \(1512\),
also excluded by the same test. For \(m=11\) one can
sharpen the numerical implication to \(p<496\).
Indeed the binary symplectic case needs \(2e+1\ge11\),
hence \(e\ge5\), giving \(p\ge16(32-1)\). Every
other surviving numerical bound is larger.
