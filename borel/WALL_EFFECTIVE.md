# An effective individual theorem for simple vertices in E

**Subsequent result.** The [face proof](WALL_FACE_SIEVE.md) now
removes all size exceptions in the individual simple-vertex theorem.
The intermediate arguments below retain their original hypotheses.

Let \(G\) be simply connected of type E6, E7 or E8 over \(\mathbb C\).
Write \(r\) for its rank, \(C\) for the Cartan matrix, \(d_i\) for
the ordinary labels of a nonzero dominant weight \(\lambda\) and
\(P_i=d_i+1\). Assume its active nodes with their inactive tails
satisfy the [simple vertex criterion](WALL_SIMPLE_VERTEX.md).
This includes 11, 16, 21 supports respectively on the walls, in
addition to the strict support. Let \(k_i\) be one plus the length
of the inactive tail attached to active \(i\), with \(k_i=1\)
if none, and \(v_i=\sum_{j\sim i,\ d_j>0}k_j\). Put
\[
 m_i=\begin{cases}
 0 &d_i=0,\\
 k_i+v_i-2 &d_i>0\text{ even},\\
 r-k_i+v_i-2 &d_i\text{ odd}.
 \end{cases}                                                     \tag{1}
\]

**Theorem (project deduction).** The full [individual rule](WALL_LIFTS.md)
holds for the original trace-projection map on **actual inverse points**
if for at least one end node \(j\), with opposition denoted by a star,
\[
          (C^{-1}(d-m))_j+(C^{-1}(d-m))_{j^*}\ \ge\ 0.              \tag{2}
\]
Thus there is an explicit finite remainder for each of these supports.
For example it suffices that all positive labels be at least \(2r-2\).
A single sufficiently large label suffices too, with the bound directly
computable from (1)–(2) by replacing each \(m_i\) by \(2r-2\).
Strict weights already have the stronger unconditional and joint
[theorem](STRICT_EXCEPTIONAL_MONODROMY.md). A failed inequality
detects a proof gap, with no implication of smaller monodromy.

Here is a conservative alternative to (1). In both active cases add
\[
       (r-k_i-1)\sum_{h=3,4,5,6\ :\ h\mid P_i}\varphi(h).
                                                                    \tag{3}
\]
This also gives a finite explicit test. It needs only the earlier
large-order exclusion and the curvature calculation below. In particular
the effective passage from a size argument to actual monodromy can
be checked separately from the refinements for the small nonreal orders.

## 1. Which component is needed?

Use the effective torus with lattice \(M=Q+\mathbb Z\lambda\), and
drop the invertible target normalization in the published
[weight formula](https://arxiv.org/abs/1701.01538).
Put \(F=D\chi_\lambda,\ J=\det D^2\chi_\lambda\) using logarithmic
derivatives. Write \(K\) for the simple prime factor carrying the
vertex initial in [the determinant proof](WALL_TERMINAL.md), also
using the [longer tail argument](WALL_SIMPLE_VERTEX.md). It stays
simple irreducible on the effective torus. Up to translation the
Newton body of the remaining product \(A\) is the orbit hull of
the dominant weight with labels given by its edge degrees. We prove
below that those degrees are at most \(m_i\).

Use the **ordered** monodromy on packets. Join two packets if exchanging
just these two preserves *each* orbit on ordered pairs. This relation
is stable under the group. It is also Weyl-stable because Weyl transport
permutes the orbitals and preserves the packet equivalence. We claim
there is such an edge whose two ends actually come together at a
general ordinary fold in \(K\).

Use Sections 1–4 of the [orbital proof](DOUBLE_TRANSITIVITY_THEOREM.md)
with the basis of lowering letters \(\beta_l\) of the simple vertex
in place of its simple roots. Here are all changes needed.

* Write \(\lambda=\sum a_l\beta_l\) with **positive** coefficients.
  Their sum \(H\) is the sum of ordinary simple coefficients at
  active nodes. The normalized character is polynomial in the letters
  and starts with one plus their sum. The numerical estimates below
  give \(H>1\). All proper exposed faces are reduced in the torus
  in the sense needed there (a monomial has empty zero locus).
  Indeed a parabolic face is a product of smaller irreducible
  characters on independent factors, up to a unit. Each character
  is squarefree by its edge strings and Weyl symmetry of its hull,
  as in the [suborbit argument](BLOCK_LOG_TRACE_THEOREM.md).
  For detail a repeated nonunit factor would give length on some
  edge of the whole hull by Minkowski addition. Expose an edge of
  the summand with generic normal in that wall. All incident edges
  of other summands there must be parallel. The full edge polynomial
  would have a repeated nonunit factor, impossible for a geometric
  string even on an isogeny. The same argument applies directly to
  each face. The scalar log-form assertion at degree \(r\), or
  \(r-1\) for faithful E7 with inversion pairing, therefore applies.
  In the latter case the weight configuration is connected, as in
  the [deck proof](UNIVERSAL_TORUS_DECK_THEOREM.md).
* In a competing chamber all letter orders are nonnegative since
  each letter is a positive root. The monomial pole is
  \(\sum a_l w_l\) using those orders. If larger than \(H\), all
  tested residues vanish by the reduced-face argument. At equality,
  any order above one permits deletion of that variable in the
  leading projective equations since the polynomial has no negative
  powers. Section 3 of the orbital proof then applies verbatim,
  including the blowup to control the coefficient-field continuation.
  When every order is one, the competing leading direction must be
  the same or opposite vertex. Different chamber choices at the same
  vertex only permute the letters within each tail.
* Consequently at the scaled target of that proof, varying its
  direction and scale, the residual vertex equation is
  \[
            \prod_l [a_l(z+c b_l)]^{q a_l}=1,\qquad q=[M:Q].
  \]
  The log-form residue difference at a nonzero simple collision
  is supported on its two labels, identifying twisted mates if
  present. The opposite side if present uses right side \((-1)^q\).
  At a collision with general \(b\) there are no other contributing
  residues, exactly as in that proof. The scalar orbital identities
  give the asserted edge. The two-sheet neighborhood lifts to an
  actual fold along the nonconical branch. Its critical point tends
  to the vertex with all lowering letters small. As \(A\) has constant
  term one in the normalized chart, this is on \(K\), and varying
  the parameters sweeps a dense part of its image. No isolation
  from folds elsewhere is required.

Suppose this graph is disconnected. Its components give a Weyl-stable
field strictly above the target inside the effective torus field.
At \(K\) the index **over this field** is two. Indeed choose the
local sheet participating in the edge just found. A generator of
the cyclic inertia sends it to the other end, in the same block.
Thus the intermediate index over the target for that restriction
is one. The effective sheet itself has index two. This argument
does not require inertia to act trivially on other blocks, or every
ramified sheet above this branch to come from \(K\).

By [adjunction](WALL_ADJUNCTION.md), the width of \(K\) is strictly
less in every direction than the width of \((r-1)\operatorname{conv}(W\lambda)\).
At the fundamental coweight of an end, and at its opposite, the
[greedy formula](WALL_DET_NEWTON.md) gives the full height for \(J\),
that of \(r\operatorname{conv}(W\lambda)\). Indeed after deleting
that end there is still an active node in the connected remainder,
so at most one shortest cost is positive. Widths add under products.
The edge bound and positivity of \(C^{-1}\) now contradict (2).
The graph is connected. Since its transpositions generate the
symmetric group and preserve all orbitals, there is only one
off-diagonal orbital. This proves double transitivity.

## 2. From two-transitivity to the actual group

Use the [configuration argument](REGULAR_ALTERNATING_THEOREM.md),
which relies on the published finite doubly transitive classification
cited there. It needs no further determinant assumption once the
vertex equation and double transitivity hold. Explicitly set
\[
 g=\gcd_l(q a_l),\quad d'=qH/g,\quad
 f=\begin{cases}2&\lambda\text{ self-dual},\ q=1,\\1&\text{otherwise},\end{cases}
 \quad T=f(qH-g).
\]
The local action on \(fg\) disjoint subsets of size \(d'\) contains
the product of symmetric actions there. This follows by taking
the primitive power on the left of the vertex equation and lifting
the finite system of loops of the configuration proof. The opposite
chart supplies the extra subsets exactly when \(f=2\).
The primitive weight \(q\lambda/g\) belongs to \(Q\) since the
letters are a basis. Hence each of its active labels is a positive
integer, so \(d'\) has the same lower bound as \(H\).

For reference the minima of \(H\) across simple vertices are
\(88/3,115/2,142\), respectively. They result from taking label
one throughout each support and summing the corresponding entries
of \(C^{-1}\) on active rows and columns. Also the full ordinary
height is at most \(27H/13\). The ratio is maximized on a single
active column within a fixed support, which makes this a finite
diagram check. For the packet degree \(p\) we therefore have
\[
            p\le q\,r!(2\operatorname{ht}(\lambda)/r)^r < 7\cdot2^{T-5}.                    \tag{4}
\]
For the first inequality use the normalized volume bound and the
ordinary simple-coordinate box as in the configuration proof.
For the strict numerical comparison use the height ratio above and \(T\ge H(1-1/H_{\min})\).
For E7 and E8 compare at the minimum with \(q\) replaced in the
upper bound by three, and in E6 compare this way at \(H=60\).
The exponential to polynomial ratio increases thereafter by
log differentiation. In E6 below 60 use the actual \(q,g,f\)
and the actual full ordinary height. See the
[numerical check](tools/check_wall_effective.py) for that finite
comparison.

Now \(d'\ge29\) excludes the small group alternatives, and (4)
excludes the other doubly transitive alternatives by the cited
configuration argument. Hence the action contains the alternating
group. Apply [oddness and lifting](WALL_LIFTS.md). The auxiliary
transpositions used in Section 1 belonged to the group preserving
orbitals. It would be unjustified to count them as actual odd
permutations.


## 3. No curvature zero can occur

Use the [edge notation](WALL_TERMINAL.md), with \(k=k_i\) letters
at the chosen position, each of height \(b\), and \(n=P_i\).
The sum of the heights of the neighboring active letters is
\((k+1)b-n+1>0\), by the Cartan equation and the attached chain.
Write \(x\) for the edge letter, \(S=1+\cdots+x^{n-1}\),
\(\partial=x\,d/dx,\ W=S\partial^2 S-(\partial S)^2\).
At a nonzero curvature zero \(W=0\), put \(v=S/n\). The necessary
vanishing of \(\Delta\) in Section 2 there reads
\[
 0=\frac{nv-1}{v+1}-b+
     ((k+1)b-n+1)\frac{x}{1+x}+(k-1)b(1/(v+1)-1).
\]
Indeed each other letter at this same position contributes the
last type of term. Using \(x=(1-nv)/(v^2-nv)\) and \(|v|\ne1\)
this gives
\[
 0=(kb-n)(v+1/v)+b[n(1-k)+k+1]+n^2+1.                            \tag{5}
\]
For \(kb=n\) the constant is \((n+1)(b+1)>0\). Otherwise \(v+1/v\)
is rational, so \(v\) is real by its modulus. Thus \(x\) is real,
necessarily negative since \(W\) has positive coefficients on
its support. From \(v^2=x^{n-1}\) we get odd \(n\). Under
\(v\mapsto1/v\) the expression for \(x\) inverts. Consequently
\(x+1/x\) is rational. It is integral since \(W/x\) is monic
with constant one (for \(n=2\) there are no roots).
Hence \(x+1/x\le-3\).

Write \(x=-e^{2u}\) up to reciprocal. Then \(u>0\),
\(\cosh u\ge\sqrt5/2\) and \(S^2=n^2 x^{n-1}\) requires
\(\cosh(nu)=n\cosh u\). This fails for all \(n\ge7\). The ratio
\(\cosh(nu)/(n\cosh u)\) already exceeds one at the two lower
bounds by the seventh multiple-angle formula and is increasing
in both variables there and above by log differentiation.
For \(n=3,5\), eliminating \(x\) between \(W/x=0\) and
\(S^2-n z S+n^2=0\) gives, up to constants, respectively
\((z-4)^2\) and \((z-7)^2(z^2-11z+34)^2\).
Substitution of the only real values into (5) gives
\(b=1/(k+2),3/(k+2)\), respectively. Both contradict
\((k+1)b>n-1\).

## 4. Counting the other zeros

The edge gcd from Section 1 of the [terminal proof](WALL_TERMINAL.md)
is obtained by omitting one transverse letter. Besides \(W\) it uses
one factor \(S_{d_i-1}\) for each of the other \(k_i-1\) letters at
\(i\), and \(S_{d_i}\) for each of the \(r-k_i\) outside letters.
The \(v_i\) active neighbor letters each carry an additional \(1+x\).
At minus one omit a neighbor. The orders are consequently at most
\(k_i+v_i-2\) when \(d_i\) is even and \(r-k_i+v_i-2\) when it is
odd. Elsewhere the shorter-string zeros have already been excluded
by the [local test](WALL_SIMPLE_VERTEX.md). At any other possible
root the bound is \(r-k_i-1\). The exclusion of orders greater
than six now gives the conservative version (3).

Here are details sharpening the small nonreal orders. Repeat
Sections 3–8 of the terminal proof with the longer-tail changes,
taking a genuine string zero of order \(3,4,5,6\). The following
are the places where its order matters.

1. The layer \(1+\zeta\) is nonzero. Every blue shifted label
   is at least three. The two-box alternant test when propagating
   into a longer tail is valid already at three. In particular
   the degree \(d+1\) compared in that test is strictly below
   \(n+d\), and the shifted exponents used after removing two
   boxes are positive. The moving extra-layer germ is excluded
   by the same pole. Thus the exact binomial is the only possible
   germ when moving between blue nodes up to the first multiple
   position. Its multiplicity transfers by Weyl action.
2. The path and arrival computations use only that a blue first
   step cannot have label two. Distinct final single leaves could
   cancel only for the immediate blue and nonimmediate red
   configuration of Section 7. The coefficient ratio is positive
   rational, the common shifted label \(t\) is divisible by the
   order and the neighboring multiplier is \(L=1+\zeta\).
   Rationality of \(|L|^t\) excludes order five. In order three
   \((-L)^t=1\) so the two terms have the same sign after removing
   their common factor. For four and six use the next coefficient
   (9)–(10) of the [regular determinant proof](ADE_REGULAR_DETERMINANT.md).
   Explicitly with heights \(a,b\) of the nonimmediate and immediate
   leaves, \(q_0=-a^2 L/b^2\), cancellation would require
   \[
     b q_0(-L+b q_0/a)-
       t\big[b^2 q_0^2+a^2(1+\zeta^2)-(a+b)L q_0\big]=0.
   \]
   This comparison takes degree \(t+1\) in the final letters
   on the denominator line. The two leaves have no further tail.
   Their pure second log coefficients are unchanged, since
   \(t\ge4\). A mixed term on their connecting path includes an
   earlier variable. The previous pivot correction starts in
   final degree at least \(2t\) at that order, exactly as in the
   order check after (6) of the terminal proof. Indeed the
   leading earlier inverse matrices do not involve either leaf,
   and a mixed entry at the last cost uses at least \(t\) final
   powers, including the continued quotient of degree \(t-1\)
   times a diagonal perturbation of degree one. Hence multiple
   earlier letters do not affect the comparison. Divide by
   \(L^2\). The expression is strictly negative, since
   \(q_0/L<0,\ (1+\zeta^2)/L^2\ge0,\ ta>1\).
   The last inequality follows from the positive parent height
   and \(2a>\!t-1\).
3. The only other possible exception is the **one** root at a
   single final pair. Section 8 there already reduces to immediate
   red arrival of odd shifted label \(n\ge3\). Its necessary equation is
   \[
    \frac{\zeta^{n+1}-1}{(\zeta^n-1)(1+\zeta)}
       = \frac{2\cos\phi}{1+\cos\phi}\frac{(n+1)^2-3}{n-1}
          +\frac{2(n+2)}{a},\qquad \phi=2\pi/\operatorname{ord}(\zeta),
   \]
   after taking the indicated conjugate. Here \(a\) is the common
   height in this terminal pair. For orders five and six the right
   side exceeds two already in its first term at \(n=3\) and for
   all larger odd \(n\). The absolute value on the left is at most
   two by the chord bound. In order three the left side is zero
   or one. Now \(n\ge5\) and \(3a>n-1\) by the tail Cartan equation,
   so the right side is negative. In order four the left side is
   zero or one. Only the latter is possible and requires
   \(n\equiv1\bmod4,\ a=2(n+2)\). The [fourth-root argument](WALL_FOURTH.md)
   excludes this last resonance. It uses only the reduction through
   this point in the present note, so the dependence is acyclic.

This proves (1). In particular the finite remainder here concerns
the classification of the individual action. It is separate from
any size cutoff used for a meridian supported on just two packets
or for independence of signs in lists.

## Controls

The [tail check](tools/check_wall_tails.py) checks the
rational simplification of (5), the letter contrast computations,
alternants at the receiving germ, and the relative correction for
a last pair by direct differentiation. The
[effective check](tools/check_wall_effective.py) uses the original
strings for the two resultant exceptions, the diagram test for
the numerical bounds and exact sign comparisons. These are checks
of parts of the proof. In particular they do not compute a generic
Galois group by finite-field sampling.

