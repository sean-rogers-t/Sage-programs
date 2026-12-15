# Congruences for escape orders by identifying equal letters

This project deduction extends the [fixed-torus prime reduction](FIXED_EULER_ROTATIONS.md)
of the **oriented** escape integers in the
[boundary Euler theorem](BOUNDARY_EULER_ROTATIONS.md). The new step here
is the simultaneous factorial modulus, retaining prime powers. It applies even
on chamber walls, without assumptions on permutation monodromy. It gives
arithmetic reductions of the ordered translation tests in the
[one-letter theorem](A_STRICT_LIFTS.md). It does not decide the additional
reflection row or prove odd packet signs.

## The permutation reduction

Take a nonconstant \(SL_N\) character of an irreducible representation
on its effective torus \(T\), with central kernel of order \(g\).
Write \(v=(v_1,\ldots,v_N)\) for any nonzero primitive effective
cocharacter. Differences are integral and the sum is zero. Let
\[
 E_T(v)=\sum_{P:\ {\rm ord}_P=\kappa_P v,\ \kappa_P>0}
                         \kappa_P f_P
\]
over divisorial places of the effective inverse at \(v^\perp\),
where \(f_P\) denotes residue degree. Use the logarithmic gradient of
the restricted scalar potential on **each** smaller torus below, with
its own cotangent target. This differs from merely imposing equalities
on a generic inverse over the original target.

Choose a partition of the indices into cells of equal \(v\)-value,
allowing refinement. Require at least one singleton cell. Let \(G\)
be the product of the symmetric groups of the cells. For every partition
\(\pi\) refining the cells let \(T_\pi\) be the effective subtorus
obtained by identifying letters within each part. Equivalently use one
letter \(u_B\) for each part, impose \(\prod u_B^{|B|}=1\), and quotient
by the same \(C\). The singleton ensures connectedness. The order vector
\(v\) belongs to each subtorus and is still primitive there. Write
\(E_\pi(v)\) for the oriented integer on that torus, with the same
definition.

**Factorial congruence.** For any \(G\)-invariant effective monomial
\(t^\gamma\), put \(a=\langle\gamma,v\rangle\). Then
\[
  a\sum_{\pi}\Big(\prod_{B\in\pi}(|B|-1)!\Big) E_\pi(v)
                    \equiv 0\pmod{|G|},\qquad
  |G|=\prod_{\rm cells\ A}|A|!.                                      \tag{1}
\]
The discrete partition contributes \(a E_T(v)\). Grouping equal part
sizes within each cell gives a sum over ordinary integer partitions.
The coefficient for a cell of size \(m\) with \(c_j\) parts of size \(j\)
is \(m!/\prod_j(j^{c_j}c_j!)\). Thus if \(g\mid |G|\) the smaller
restricted gradients suffice to recover this oriented central contribution
modulo \(g\), taking \(t^\gamma=x_i^g\) at a singleton. In general the
same computation works modulo \(\gcd(g,|G|)\). Indeed \(a=g v_i\)
represents the central class of \(v\) in \(\mathbb Z/g\).
Apply (1) also to \(-v\) for the unpaired total. In the paired case
one orientation suffices modulo two.

**Prime reduction (previous project theorem).** Let \(P\le G\) be a \(p\)-group, for any prime \(p\),
and \(\pi_P\) its orbit partition. If \(p\nmid a\) then
\[
                        E_T(v)\equiv E_{\pi_P}(v)\pmod p .            \tag{2}
\]
In particular take \(p\mid g\). If \(p\mid g v_i\) the contribution to
the central row is already zero modulo \(p\). Otherwise pin any one index
\(i\), group the remaining equal values, and break each group of size
\(m=\sum_j m_j p^j\) into \(m_j\) parts of size \(p^j\) for each \(j\).
Use one cycle per part, generating a cyclic \(p\)-group. This reduces
the number of letters to one plus the sum of those base-\(p\) digit sums.
If each level of \(v\) is a single part after this operation, the
contribution is zero modulo \(p\). The extreme face on the restricted
torus then consists of one monomial with nonzero coefficient. Its exponent
pairs nontrivially with \(v\), since the original support has zero in its
interior. Its leading logarithmic gradient cannot cancel. More generally
the same vanishing follows if there is no singular torus zero of the
restricted extreme face.

The reductions can be repeated on the resulting weighted letters, using
cells of equal letter multiplicity and equal order, and retaining one
original singleton. Always use the order vector and lattice on the
actual subtorus. Dropping the central quotient or replacing a high
power by its reduced zero set can change the congruences.

## Geometric proof

Use the [boundary Euler theorem](BOUNDARY_EULER_ROTATIONS.md), an earlier
project argument using localized Chern classes. For \(r=\dim T\), it gives
\[
 E_T(v)=(-1)^{r-1}\sum_{{\rm ord}_{D_i}=\kappa_i v,\ \kappa_i>0}
       \kappa_i\chi_c\big(D_i^\circ\setminus\Phi^{-1}(\{c,\infty\})\big),
                                                                    \tag{3}
\]
where \(\Phi\) is the scalar character, \(c\) general, and \(D_i^\circ\)
the open boundary components of a smooth projective compactification
\(X\) with simple normal crossings boundary. Here \(X\) dominates a complete
toric compactification and \(\Phi:X\to\mathbb P^1\) is regular.
The logarithmic gradient is dominant on every subtorus used here.
At the identity the Hessian restricts to a positive definite form on
real cocharacters since the weights span and their multiplicities are
positive. The same \(c\) can be used for all finitely many restrictions.

Choose \(X\) equivariantly under \(G\), starting with an invariant
projective fan, taking the graph closure of the invariant scalar pencil
and resolving the pair equivariantly in characteristic zero, leaving
the torus intact. Published inputs on functorial resolution and
principalization include [Bierstone–Milman](https://arxiv.org/abs/math/0702375)
and [Bierstone–Milman, Remark 1.6](https://arxiv.org/abs/1107.5595).
Blowing up the boundary strata in order of increasing dimension gives
the barycentric subdivision. Components through a point then correspond
to a chain of strata of distinct dimensions, so its stabilizer preserves
each incident component. These blowups retain (3).

At an open boundary point \(x\) contributing to (3), write \(H=G_x\)
and let \(\delta\) be its action on the normal line of \(D_i\). Set
\(H_0=\ker\delta\). Locally \(t^\gamma\) is a unit times a parameter
to power \(\kappa_i a\), including negative powers if necessary.
Invariance gives
\[
                         |\operatorname{im}\delta|\mid \kappa_i a .
                                                                    \tag{4}
\]
The kernel \(H_0\), rather than the full stabilizer, controls which
smaller tori contribute.

To see this, take any subgroup \(K\le G\). Its fixed locus in \(T\)
is exactly \(T_{\pi_K}\). A possible central multiplier is forced to be
one by the pinned index. The determinant equation with a singleton
gives a connected torus before the finite quotient. In \(X\) the closure
of \(T_{\pi_K}\) is a smooth component of \(X^K\). Indeed near a fixed
point choose local equations for all incident divisors, averaging each
according to its normal character so that the equations are eigenvectors
with independent differentials. Complete them equivariantly to local
coordinates by finite-group averaging. The analytic inverse function
theorem identifies the local fixed locus with a linear subspace. It
reaches \(T\) locally exactly if all the normal characters are trivial
on \(K\). In that case every incident normal coordinate remains an
independent coordinate there. This proves smoothness, normal crossings
on the closure and preservation of the boundary orders by restriction.
The closure dominates a complete toric compactification of \(T_{\pi_K}\)
by mapping to the normalization of its closure on the original toric
model. The latter is toric by the dense subtorus action. The map factors
through the normalization since the source is normal. Thus (3) applies
also to the restriction.

In particular open boundary components in the smaller model come
precisely from open boundary points in the larger model with \(K\le H_0\).
No point with two incident components can become an open boundary point.
Restriction of orders is read by restricting the original characters,
which generate the character lattice of a subtorus. Consequently the
weighted Euler integral in (3) over \(K\le H_0\), omitting its sign,
equals \((-1)^{\dim T_{\pi_K}-1}E_{\pi_K}(v)\).

For (2) integrate modulo \(p\) under the \(p\)-group \(P\). Orbits of
size greater than one contribute zero. At a fixed point either the normal
action is trivial or (4) forces \(p\mid\kappa_i\). Thus precisely the
restriction with \(K=P\) suffices modulo \(p\). The signs agree modulo
\(p\) since \(\dim T-\dim T_{\pi_P}\) is a sum of orbit sizes minus one
per orbit, a multiple of \(p-1\). The orbit integrations used here and
below are valid for \(\chi_c\) by constructible stratification by stabilizer
and finite covering degree over quotient strata.

For (1), \(H_0\) is a Young subgroup for some refinement of the chosen
cells. In fact a general nearby point of the \(H_0\)-fixed locus lies in
the torus and has stabilizer precisely \(H_0\). Elements outside \(H\)
cannot fix points arbitrarily close to \(x\), while elements in \(H\)
outside \(H_0\) act nontrivially on the equivariant normal coordinate.
A torus stabilizer is the product of symmetric groups permuting equal
letters within each cell. For a partition \(\pi\), denote this Young
subgroup by \(K_\pi\). Then
\[
 \sum_{\pi:\ K_\pi\le H_0}
 (-1)^{r-\dim T_\pi}\prod_{B\in\pi}(|B|-1)!
                       ={\bf1}_{H_0=1}.
\]
Indeed this is the sum of permutation signs over \(H_0\), grouped by
cycle partition. Integrate with weight \((-1)^{r-1}\kappa_i a\).
The signs cancel on the restricted terms, yielding the left side of (1).
On the right only orbits with \(H_0=1\) occur. Each has size
\(|G|/|H|\), and (4) gives \(|H|\mid\kappa_i a\). This proves the
congruence. The proof with repeated letters is identical under the
stated equal-multiplicity and singleton conditions.

## Why the normal line matters

Applying fixed-point Euler reduction just to the set \(D_i^\circ\)
would include entire fixed strata trapped in the boundary. The
multiplicity \(\kappa_i\) and the invariant test monomial remove those
terms modulo the required prime. Also the proof needs the full scalar
potential, not a perturbation that separates the repeated letters.
For instance a face with three angular letters can acquire a multiple
zero after two are identified even though the reduced polynomial in
one variable has only simple zeros.

## Independent controls

Run [the exact checker](tools/check_a_strict_lift.py) with Python and SymPy.
It uses two different descriptions of the boundary.

* At the \(SL_4\) end with shifted labels \(A,B,C\), the
  [three-letter polar table](A3_REGULAR_DEGREES.md) gives the unrestricted
  order. Identifying two of the three letters, the leading confluent
  determinant at \(1,x,x\) is, up to an angular unit,
  \((-B+(A+B)x^A-Ax^{A+B})/(1-x)^2\). The repeated zeros are the
  nonidentity common \(A,B\)-th roots, each double, by differentiation.
  The next minor replaces \(B\) by \(B+C\) at radial order \(C\).
  At these roots its numerator is \(A(1-x^C)\). If this vanishes,
  the common ratio has all three powers one, so every minor in the
  expansion has the double zero. Otherwise the critical value has
  order \(C\) by the nondegenerate angular Hessian. Compare to the pole
  height \((A+2B+3C-6)/4\), using the same radial scaling on both sides.
  The final triple identification gives an extreme vertex and order
  zero. This checks (1) for 999 inputs including weights on walls.
* For \(d\rho\) on \(SL_{m+1}\), use the end with a singleton and an
  \(m\)-letter cell. After identification with part sizes \(b_j\) the
  angular torus has coordinates given by ratios among the resulting
  letters, since its kernel is the connected radial torus. The
  [arrangement formula](RHO_ESCAPE_AND_DEGREE.md) gives the oriented
  order as the sum of \(\mu_\eta(b_\eta-1)\) over vertices. This also
  holds in the two-letter angular-ratio case by a single one-variable
  zero of multiplicity \(b_\eta\), with no contribution if simple.
  A vertex is a list of \((d+1)\)-st roots up to common scaling, with
  at least two different entries. The tangent arrangement is graphical,
  with an edge for every pair of different roots. Count that edge with
  multiplicity \(b_i b_j\) in \(b_\eta\) and just once in the graph.
  Inclusion-exclusion over edges gives \(\mu_\eta\) as the absolute
  linear coefficient of the chromatic polynomial. The script computes
  this instead by grouping colors in independent sets. For the singleton
  detector \(a=m\), so (1) predicts divisibility by \((m-1)!\) after
  removing the detector. All \(3\le m\le8,\ 1\le d\le4\) pass, together
  with the digit reductions at the applicable primes up to seven.

These are tests of the reductions. The proof of (1) uses neither the
three-letter table nor an arrangement factorization.
