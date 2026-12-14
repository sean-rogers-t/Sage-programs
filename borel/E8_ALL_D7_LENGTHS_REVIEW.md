# Second check of the E8 highest-root degree rule

This note audits [the D7 local lengths and degree calculation](E8_ALL_D7_LENGTHS.md).
The checks below recompute the **set** of profiles through \(m=7\)
by weighted power sums. They also recalculate the boundary
coefficients directly from the E8 root-orbit sum, without the D7
Weyl determinants. The inputs relating local lengths to a global
count are the [polar formula](ISOLATED_FACET_POLAR_FORMULA.md)
and the [polytope calculation](E78_FULL_VOLUME.md).
These remain internal project deductions.

## 1. A different profile test, valid for every \(D_n\)

Put \(N=m+n-1\). Choose \(a,b\) pins of signs plus and minus,
and suppose the \(r\) distinct free trace values have
multiplicities \(\lambda_1,\ldots,\lambda_r\). Require
\(r\le m-1\). Append zeros to the list of multiplicities so its
length is \(m-1\). The system on \(m-1\) variables is
\[
   \sum_{j=1}^{m-1}(1+\lambda_j)y_j^k
       =\begin{cases}N\binom{k}{k/2}&k\text{ even},\\
                      0& k\text{ odd}\end{cases}
                   -a 2^k - b(-2)^k,\qquad 1\le k\le m.       \tag{1}
\]
Require the first \(r\) letters to be pairwise distinct and
different from the pins. No separation requirement applies to
the remaining variables.

Indeed take the multiset with the prescribed pins and with
the \(j\)-th letter repeated \(1+\lambda_j\) times. These are
the roots of \(BQ\) from [the trace lemma](E8_ALL_D7_ZEROS.md)
at a singular point, since \(Q\) vanishes at each free trace.
Conversely its monic degree-\(N\) polynomial agrees with \(T_N\)
in the first \(m\) coefficients precisely under (1), by Newton
identities. The power sums for \(T_N\) follow by lifting to the
\(2N\)-th roots of minus one, pairing inverses and expanding
\((t+t^{-1})^k\) for \(k<2N\). The difference of the two
polynomials now has degree at most \(n-2\). So the quotient
by \(B\) is the degree-\((m-1)\) polynomial of the \(m-1\)
letters and the trace lemma proves singularity. This gives
both directions including repeated extra letters.

The first \(m-1\) equations have no solution at infinity in
characteristic zero or characteristic greater than \(N\).
For a nonzero homogeneous solution, group its distinct
nonzero values. Using the first as-many powers as there are
groups gives an invertible Vandermonde times nonzero weights,
a contradiction. The weights are sums of positive integers
totaling at most \(N\). The test also proves that algebraic
solutions are integral at any place of residue characteristic
greater than \(N\). Otherwise divide the letters by one of
largest absolute value and reduce to just such a nonzero
homogeneous solution.

The [second checker](tools/check_e8_all_d7_lengths_review.py)
works at prime 37441 for \(2\le m\le7\). It proves the
**unrestricted** moment ideal is the unit ideal modulo this
prime outside the seven advertised profiles and two additional
ones. By the preceding paragraph this suffices in characteristic
zero. For the nine possibilities the checker switches to
\(\mathbb Q\). In the two extra cases at label four, the
fourth power of the separation product belongs to the ideal.
The other cases have exactly the required candidates for the
distinct free values. In the corresponding ideals the checker
finds the following polynomials in each of these letters \(y\).

| Type of row | Necessary polynomial in the rational ideal |
|---|---|
| Balanced pins | \(y\) |
| Label four | \((y^2-y-1)^2\) |
| Label six, cubic | \((y^4-4y^2+2)^2\) |
| Constant remainder | \(T_N(y)-2(-1)^m\) in the chosen orientation |

Factoring \(T_N-R\) as in the first proof verifies that all
the resulting tuples with the stated multiplicities work. No
specialization of a separation inequality to the prime field
is used. Such a specialization could otherwise merge distinct
letters. For \(m=1\) criticality forces all pins and seven signs
cannot sum to zero.

## 2. Checking the local rank and radial convention

A useful independent view of the Milnor number is the following.
For a single block with quotient vanishing order \(r\) the
leading gradient on ordinary trace variables has polynomial
degree \(r\). On a pinned block its order is \(2r+1\) in log
increments. The leading terms come from the residue at just
that block. A mixed term in the potential which contributes
to any residue must already use \(r+1\) trace increments
of one block, hence has **strictly higher** weight if any second
block occurs. The resulting nonlinear system splits to lowest
weight. The gradient on each block has no projective solution,
since it is that of a complete symmetric polynomial on ordinary
or squared increments. Bézout on that homogeneous block gives
local lengths \(r^s\) and \((2r+1)^s\) for multiplicity \(s\).
The weighted degeneration is flat by the parameter and
regular-sequence argument of the first proof. This agrees with
the four local ranks \(1,2,3,4\) that actually occur in the
first seven examples. Smooth points on a profile scheme would
not suffice for this conclusion.

There is no radial ramification factor in passing to the larger
lattice \(P(D_7)\oplus\frac12\mathbb Z e_8\). The E8 height
generator \(2e_8\) has value one on a half-root and also on
\(e_8/2\). Its angular kernel in E8 is exactly the even-sum
integer lattice on the first seven coordinates. Thus the
spin cover has angular degree four, and a count on the vector
torus has angular degree two. Equivalently the two compatible
spin lifts of a vector tuple differ by the sign on every
half-root. This just negates the radial parameter. The order
and degree of the leading norm polynomial are unchanged.
Simultaneous negation of all vector letters is a free
involution, even if the traces as a multiset have that
symmetry. Thus no quotient by the Weyl group, or by individual
inversions of the seven vector letters, belongs in the count.

## 3. Root sums without the D7 determinants

For the second calculation differentiate the small radial
expansion only to the required finite order. In the Weyl
orbit sum of the first proof keep the fourteen terms
\(\alpha=e_8\pm e_i\). Each numerator is \(t_i^{\pm m}\)
after the common scaling. Use all the root factors in their
own denominators, including the root \(\alpha\) itself.
The omitted half-root terms start at \(m+7\). For a grade-zero
root the negative-grade roots pairing positively with it include
two negative vector roots and sixteen negative half-roots.
Its first possible order is therefore \(2m+20\). Negative
height roots are higher than the needed orders, namely four
at labels two and six, two at label four, three for the free
cubic and twelve at the torsion checks.

When traces collide, cancellation before specializing is
essential. Each fixed-height orbit sum separately has regular
angular coefficients. Indeed the poles in a radial coefficient
can only be simple along D7 root divisors. There is at most
one denominator for either sign of each root in an individual
summand. The sum is invariant under the corresponding reflection,
whose action fixes that divisor pointwise and reverses the
local normal. Hence a simple pole is impossible. This justifies
discarding higher radial groups even when a chosen angular
arc goes through a collision.

To order \(d\) use a line in log velocities with auxiliary
parameter \(\tau\) and with slope vector \((1,2,\ldots,7)\).
At the specified starting letters take the generic velocity
added to the prescribed motion. The coefficient of each order
up to \(d\) is polynomial of degree at most \(d\) in \(\tau\)
by regularity. On each usable arc expand the fourteen terms
as Laurent series. The checker requires every denominator
valuation to be at most three, verifies cancellation of all
negative coefficients, and interpolates at \(d+1\) distinct
velocities to recover the unperturbed answer. All denominators
and exponential series are used to at least \(d+9\) through
the raw products. For a denominator of order \(r>0\), one
needs its unit part through \(d+r\) to obtain the quotient
through \(d\). Thus
the precision includes the loss of the leading \(r\) powers
as well. These specializations use the prime 37441, containing
the required roots of unity and larger than all factorials'
arguments in the truncated series.

* On the balanced rows put \(t_i=\mathrm i\) on the three
  free positions and take free trace displacement
  \(v s^2+O(s^4)\) in each. The pin and diagonal symmetries
  eliminate the other directions. The order-four coefficients
  at \(v=0,1,2\) match \(6v^2+3v\) and \(36v^2+12v\)
  respectively. Thus the two stationary leading values
  \(-3/8,-1\) agree modulo the audit prime.
* On each golden-ratio profile the trace translation of the
  first proof gives order-two coefficient \(3/2\). The sign
  on the unpinned half-letter product can be changed by a
  letter inversion. With pins of one sign and at least one
  unpinned slot the D7 Weyl group can implement all vector
  orientations, because a parity adjustment can always be
  made at a pin.
* On the free cubic use log velocities giving the translated
  trace slope \(v\) in the null direction. A second-order
  discrepancy between the trace and log paths does not
  influence the cubic, because the angular gradient along
  the translated paths is already of order at least two.
  The sixteen choices of the singleton trace and two signs
  of each half-product all yield a cubic with nonzero
  discriminant. The product signs exhaust the possibilities
  since the local angular variables in the free case are
  traces, and all lifts of the sign products are realized by
  a half-letter sign and a vector inversion. This is a second
  nonvanishing proof, at a different prime and using different
  character equations.
* At each of the two constant profiles the checker solves
  \(W_i^2=1\) successively through order six in the half
  letters. The log derivative with respect to a single
  half-letter at the initial point is \(4N\). Direct
  substitution into the fourteen raw root terms gives
  \(-21s^{12}/512\) through order twelve in the chosen
  positive orientation. The square of the remaining error
  has order at least fourteen in the difference term of the
  paired formula. Thus six lifting steps suffice.

The finite checks of explicit rational coefficients here are
controls on their characteristic-zero derivations. The
nonvanishing of the cubic discriminants is itself certified
by the modular tests. The general polar lengths past the
second coefficient away from the torsion family still use
the local norm rule of the first proof.

~~~sh
sage -python tools/check_e8_all_d7_lengths_review.py
~~~
