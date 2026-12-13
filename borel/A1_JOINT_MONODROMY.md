# The joint group of every finite collection of SL2 irreducibles

Use the common **trace-normalized** Cartan target, with derivative the identity at the group identity. For any finite collection of distinct positive highest weights the simultaneous geometric inverse group on the ordered line is the direct product of the [individual answers](A1_IRREDUCIBLE_MONODROMY.md). On the simultaneous Weyl quotient and Lie algebra the one extra bit is shared by **all even weights** on their simply connected lifts. The totals of their pair flips must agree. There are no other relations. If the effective inverse is used for an even weight, omit that bit in that factor.

This is a deduction for the fixed [Kostant–Michor maps, §6](https://arxiv.org/pdf/math/0109066). We give a way of separating the required meridians even if two polynomials happen to have some common branch values.

## Two small branch amplitudes

For weight \(n\), put \(N=n+1,\ L=n(n+2)\) and \(f(\theta)=\sin(N\theta)/\sin\theta\). On the unit circle the target is \(3f'/(iNL)\). The individual proof shows every finite critical point is on that circle and simple, lying above an extremum of \(f'\). In the upper semicircle put \(u=\sin^2\theta\) at such an extremum. The critical amplitude is
\[
          A_n(u)=3/\sqrt{L^2u-4+4/u},\qquad 2/L<u\le1 .
\]
Indeed substitute \(Lf=-2\cot\theta\, f'\) from the differential equation into \(\sin^2 N\theta+\cos^2 N\theta=1\). The range follows from the sign of \(f'f'''\) at the extremum. Thus every amplitude is at least \(3/L\), decreasing strictly with \(u\). The midpoint occurs exactly for odd \(n\), and gives the single-pair flip of that representation.

For every \(n\ge3\) there is also a **nonmidpoint** extremum with
\[
                      A_n<\frac{3}{n^2-1}.
\]
The right side is a lower bound for *every* branch amplitude from smaller weights. To check existence put \(t=\pi/2-\theta\). Up to a sign and positive factor the equation \(f''=0\) becomes
\[
 \begin{cases}
 (L-2\tan^2 t)\sin Nt-2N\tan t\cos Nt=0 & n\ \text{odd},\\
 -(L-2\tan^2 t)\cos Nt-2N\tan t\sin Nt=0 & n\ \text{even}.
 \end{cases}
\]
At small positive \(t\) the signs are positive and negative respectively. At \(t=\pi/n\) they reverse since \(Nt=\pi+\pi/n\) and \(L-2N>2\tan^2(\pi/n)\) for \(n\ge3\). Take an intermediate zero. For \(n\ge4\),
\[
 \sqrt u>\cos(\pi/n)>1-5/n^2>(n^2-1)/L ,
\]
which gives the claim. For \(n=3\) use \(u=10/36\) directly. For \(n=2\) the two values are \(\pm i/2\), both smaller in modulus than the sole amplitude \(1\) for \(n=1\).

## Isolating the factors

Take the largest selected weight. For even \(n\) the nonmidpoint meridian gives a matching swap, isolated from all lower weights. Its conjugates supply that entire factor for \(n\ge4\). Indeed the ordered group already projects onto the even-flip group there, so we can change either matching by balancing a flip at a spare position. This gives all pure transpositions and all pair differences. For \(n=2\) use both finite meridians, which generate the individual ordered Klein group. For odd \(n\) isolate the midpoint flip too. Its conjugates generate every individual flip, and the nonmidpoint exchanges for \(n\ge3\) then give the symmetric group on the pairs. This includes \(n=1\) with a single flip. Remove the largest factor and induct, since the projection to the remaining joint problem is surjective. Removing extra branch values never spoils surjectivity on loops.

On forgetting the marking every even weight adds its flip total by the **same** nontrivial marking, as seen by inversion of the product of square roots in the individual proof. The odd groups are already full. Geometric integrality of the regular semisimple orbit transfers this simultaneous answer to the Lie algebra.

For completeness the individual invariant partitions on simply connected points for \(n\ge3\) are just singletons, the stated pairs, and the whole set by the [spare-position argument](UNIFORM_MONODROMY_TRANSFER.md). At \(n=2\) ordered regular Klein action admits all three pairings, of which just the central one is invariant under the unmarked signed group. At \(n=1\) there are only two sheets.

An independent exact check using univariate critical polynomials is included with the [low-rank joint checks](tools/audit_low_rank_joint.py). The strict uniform estimate uses the normalization. Arbitrary separate rescalings could create coincidences.
