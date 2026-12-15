# A simultaneous type A theorem from the parity of the Dynkin labels

## Statement

Take \(G=\mathrm{SL}_n(\mathbb C)\), \(n\ge5\). Use the
[Kostant–Michor trace projection](https://arxiv.org/abs/math/0109066)
with differential the identity at the group identity. In a
common invariant metric its restriction to a maximal torus is
\[
        F_\lambda(t)=c_\lambda^{-1}D\chi_\lambda(t)
            =c_\lambda^{-1}
                  \sum_\nu m_\lambda(\nu)\,t^\nu \nu ,
\]
where \(c_\lambda>0\) is the trace scalar, \(D\) is the
logarithmic gradient, and \(m_\lambda(\nu)\) is weight
multiplicity. This is the character form of
[Rogers, Theorem 1](https://arxiv.org/abs/1701.01538).

**Theorem (project deduction).** Take any finite list of
strictly dominant irreducibles. For each require at least one
of the following conditions on its ordinary labels
\(d_1,\dots,d_{n-1}\), all positive.

* At most three of the labels are odd.
* Every label is odd.

After removing repetitions and identifying duals exactly when
the central order is even, geometric inverse monodromy on the
packets is the **direct product of the full symmetric groups**.
Each packet sign can be made odd separately with zero deck
totals. This holds for the ordered Cartan, the simultaneous
Weyl quotient and the Lie algebra. It includes arbitrarily
large labels, arbitrary locations of the three odd labels,
and lists that mix the two conditions.

Here the central order of \(\lambda\) is
\(q=n/\gcd(n,\sum i d_i)\). The deck group \(D_\lambda\)
consists of translations by the central kernel of order
\(n/q\), with the additional lifted inversion followed by
a central minus in the self-dual case \(q=2\).
Its free orbits on the generic fiber are the packets.
For \(p_\lambda\) packets the group on **actual inverse points**
is the inverse image of the joint group of attainable totals
under
\[
  \prod_\lambda (D_\lambda^{p_\lambda}\rtimes S_{p_\lambda})
              \longrightarrow\prod_\lambda (D_\lambda)_{\rm ab},
\]
where shifts are multiplied in the respective abelianizations.
Use the [one-letter norm](A_STRICT_LIFTS.md) and the
[base-dependent radical test](REGULAR_LIFT_AND_SIGN.md)
to compute that joint subgroup, with no sign coordinates
required. This statement does not assert that the totals
are always independent or always zero. For lower ranks
use the separate exact answers linked in that test.

## The higher-height comparison

Mark any strictly dominant \(\lambda\) and its real vertex
fold as in the [real comparison](A_STRICT_PARITY.md).
Put \(A=\sum a_i\) for \(\lambda=\sum a_i\alpha_i\)
in simple roots. Take a competing strictly dominant \(\mu\)
in the theorem, allowing \(\lambda=\mu\).
Let \(A'\le A\) be its analogous height. At the common
normal the moving target, after scaling by \(\epsilon^A\),
is \(\lambda+\epsilon Y+O(\epsilon^2)\).
The competitor's highest monomial in a sorted frame has pole
order at least \(A\). In fact it cannot have **larger** pole
order in any varying real critical family over the marked chart.

Only the existence of one real moving lift is needed in
these exclusions. If the marked \(A\) is half-integral,
start over \(\epsilon=\tau^2\) with real closed angular
coefficients. The odd-degree field factor and the argument
with inverse letters in the real comparison still apply.
This includes a competing central order that is odd. The
additional claim there about odd ramification relative to
\(\epsilon\) is not used. The order estimates below tolerate
arbitrary Puiseux denominators.

For all odd labels this is the root-product argument in the
[real vertex proof](REGULAR_REAL_ODDNESS.md). It uses the
regularity of the marked weight, the general normal and the
fact that the leading log gradient lies on its line.
The character being factored is the competing character.
Thus the argument does not require the two weights to agree.

For the other condition the following implications use
the actual target and Hessian equations throughout.

1. [The cubic exclusion](A_STRICT_PARITY_CUBIC.md) forces a
   singular zero of multiplicity at least four in the real
   leading face. The [parity-sensitive estimate](A_STRICT_PARITY_MULTIPLICITY.md)
   and the [two-cluster tangent](A_STRICT_PARITY_FOUR.md)
   force exactly four. There is one vanishing block, with
   two opposite-sign clusters. Its top term is given there
   by a complementary Schur sum for a two-by-two rectangle.
   The magnitudes of the two letters need not be assumed equal.
2. The same tangent calculation excludes a nonzero radial
   pairing by the [primary test](A_STRICT_ALTERNATE.md)
   and a positive fastest angular rank by the
   [joint test](A_STRICT_ALTERNATE_RADIAL.md). In both
   the polynomial gradient profile must have degree at least
   three. Its cubic term would have nonconstant Laplacian,
   contrary to the rescaled radial differential equation.
   The purely radial fastest order one is excluded by the
   affine wall argument of §§4–5 of the two-cluster proof.
3. For \(n=5\) one can already finish at step 1 by the
   [four-letter smoothing argument](A_STRICT_END_SMOOTHING.md).
   Otherwise only a radial fastest order greater than one
   remains. [The angular quadric](A_STRICT_ANGULAR_QUADRIC.md)
   forces the leading Hessian to have rank one. The proof
   includes the possibility of a singular quadric level.
4. Let \(p\) be the maximum order of an approaching root
   wall, and \(k\) the pole order of the full third derivative
   tensor of the scaled potential. For \(k\le2p\), use the
   [rank-one affine pin calculation](A_STRICT_ANGULAR_PINS.md).
   For \(k>2p\), use [the angular derivative calculation](A_STRICT_PARITY_ANGULAR.md).
   These two inequalities exhaust the possibilities. The
   latter argument uses the Hessian of the actual character
   before passing to a quadratic gradient on a smaller space.

## From the comparison to simultaneous permutations

At height exactly \(A\), the log critical equations bound
every simple lowering order by one, since the normal paired
with the target has exact pole order \(A-1\). Therefore
\(A\le A'\) and every lowering order is one. Equality of
the vertex lines forces \(\mu=\lambda\) or
\(\mu=\lambda^*\), with scale fixed by the height.
The implicit vertex equations have a unique lowering solution.
For a dual, inversion negates the target and the trace scalars
agree, so an effective central minus must exist for coincidence.
This is exactly \(2\mid q\), including the paired case of a
self-dual. These are the height and lift steps of the
[vertex argument](REGULAR_REAL_ODDNESS.md).

For an individual input in the theorem, if the meridian were
even, the packets other than the real marked fold would supply
an odd count of critical packets on its general branch.
Here one uses the earlier [single nonconical divisor and generic
fold result](ADE_REGULAR_DETERMINANT.md). The
[odd-degree comparison](A_STRICT_PARITY.md) would then supply
another moving real packet, impossible by the preceding proof.
The same mechanism separates branches. If two coincide,
mark at the larger height. The other weight has odd branch
sign by the individual result, so supplies a real packet.
The height comparison forces one of the stated identifications.

The meridians around distinct nonconical branches can be taken
at general points avoiding the conical escape locus and the
finite deck-fixed images. Their totals are zero, as in the
[simultaneous lift theorem](REGULAR_LIFT_AND_SIGN.md).
That theorem supplies the alternating subgroups and full kernel
of the sign-and-total test, so the independent signs give the
stated result. The proof does not count nonreal critical
packets individually.

## Limits and controls

The use of three odd labels enters in the multiplicity
and rectangle argument. For instance four odd labels in
a single five-letter face allow a two-by-three rectangle
at a split \(2+3\) of the letters between \(1,-1\).
This has order six. It is a counterexample to extending
the *multiplicity-four reduction* without further hypotheses.
It is not a counterexample to symmetric packet monodromy.

For independent routes see the [first audit](A_STRICT_CUBIC_REVIEW.md),
the [projection and alternant review](A_STRICT_ALTERNATE_REVIEW.md),
the [independent four-jet audit](A_STRICT_ANGULAR_REVIEW.md),
the [pin and quadric review](A_STRICT_PARITY_ANGULAR_REVIEW.md)
and the checks linked from each proof. At (12) of the
large-cubic calculation one can alternatively apply §5 of
the [convex support proof](A_STRICT_PARITY_CUBIC.md) to
\(\pi Y+P(X)\) directly on \(W\). The projected polynomial
has degree at most two, its actual conormal kills its full
derivative, and the formal family has rank \(\dim W-1\ge1\).
Thus its linear stationary equations would give the forbidden
rational support function. This check does not use the
projective differential degree estimate.

The representation-theoretic inputs are classical. The
monodromy conclusion here combines local research arguments
and the earlier project theorems. No external review or
literature priority is claimed.
