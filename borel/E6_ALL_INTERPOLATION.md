# A character and a logarithmic form extend arithmetic E6 specialization

## 1. Statement

Use a split simply connected E6 over a number field \(k\) and any
finite list of distinct nonzero dominant weights, giving the
trace-normalized irreducible Springer–Cayley maps. Use the
[actual geometric inverse group](E6_ALL_CLASSIFICATION.md)
\(\Gamma\), with \(G=\Gamma\) in the ordered Cartan and
\(G=\Gamma\times W\) on the Lie algebra if the common Weyl
marking is included. Here the effective torus for \(\lambda\)
has lattice \(Q+\mathbb Z\lambda\) and the actual torus has
weight lattice \(P\). We do not include extra power covers.

Take a smooth projective geometrically integral curve \(Y/k\),
and an effective divisor \(A\) of degree \(m>0\) with
base-point-free complete linear system. Take a general path in
the target, given by a vector of sections of \(\mathcal O_Y(A)\)
viewed as functions with poles bounded by \(A\). On a projective
line this includes general polynomials of degree \(m\) with
a single prescribed pole.

**Theorem (project deduction).** Apart from finitely many closed
points \(s\) of \(Y\) with
\[
                              [k(s):k]<5m ,
\]
the joint group on the inverse points over \(k(s)\) is the full
predicted arithmetic group. More precisely this says there are
only finitely many failures **in that range**. Use \(G\), adjoining
one common inversion of all triples in suitable origins just
when triples occur and \(k(s)\) lacks the cube roots of unity.
For every fixed finite extension \(E/k\) containing the forced
constants the geometric group also occurs over \(E(s)\) up to
finitely many exceptions in the same range. In particular one
gets all but finitely many **quartic** parameters on a general
affine line. The exceptional set is not computed effectively.

The [path proof](E6_ALL_PATH_REVIEW.md) gives the full geometric
group and arithmetic result through \(3m\), including equality
in its ramification bound. Here we keep its generality about
poles and paths. We use that proof's §§1–2 for general position,
including the connectedness of the geometric torsor. We give a
different proof of the arithmetic step that does not require the
list of full-volume weights. Its inputs are the **undifferentiated
character**, the log-volume form, and a bound on the number of
branch values, independent of the permutation index at each.

## 2. A finiteness lemma on two curves

Let \(f:X\to Y\) be a finite cover of smooth projective
geometrically integral curves over a number field. The following
geometric data suffice to give finiteness of points of degree
\(d<5m\) on \(X\) with the **same residue field** as their image.
They can be defined over a fixed extension.

* A nonzero inclusion \(f^*(\omega_Y(6A))\to\omega_X\).
* A rational function \(q\notin\overline k(Y)\) on \(X\)
  with poles bounded by \(f^*A\).

Suppose infinitely many such points exist. As in
[the endpoint lemma](E6_ALL_PATH_REVIEW.md), §7, by Faltings's
Mordell–Lang theorem applied to the image of the degree-\(d\)
symmetric product in \(\operatorname{Pic}^d(X)\), keep infinitely
many prime divisors with classes in a single translate of an
abelian subvariety contained in that image. See also
[Kadets–Vogt, §2](https://arxiv.org/pdf/2208.01067#page=5).
One rational effective class identifies the Picard torsor
with the Jacobian. The images can be assumed pairwise disjoint,
unramified, and away from all exceptional sets. For any two
\(D,E\) retained, \(|D+E|\) moves. Indeed on a positive-dimensional
translate the sum has infinitely many decompositions into two
effective classes, whereas any fixed effective divisor has
only finitely many effective subdivisors. On a point translate
the original two divisors already move.

Put \(S=f_*(D+E)\). It is reduced of degree \(2d\). Riemann–Roch
gives a nonzero dependence on evaluations of the canonical
differentials on \(X\) at the \(2d\) distinct geometric points.
Choose this dependence **over the ground field** by linear
algebra. If the two geometric inputs above require a larger
field, perform this step before scalar extension. After applying
the inclusion the dependence has coefficients \(c_y\) on the
base for \(y\in S\). The coefficients are all nonzero. Indeed
before the inclusion, vanishing at one point would give
vanishing on its entire Galois orbit. But restriction of
\(\omega_Y(6A)\) to the other orbit is onto by duality since
\(d<6m\). The inclusion does not vanish at any selected point.

For \(j=0,1,2\), pull back sections of \(\omega_Y((6-j)A)\)
and multiply by \(q^j\) using the inclusion. The results are
holomorphic on \(X\). At the unique point \(x_y\) of \(D+E\)
over \(y\), the induced coefficients are \(c_y q(x_y)^j\).
By duality, in local parameters at \(S\) they are precisely
the simple pole coefficients of sections
\[
            P_j\in H^0\big(Y,\mathcal O_Y(S-(6-j)A)\big).
\]
Indeed the residue theorem gives containment in the annihilator,
simple pole coefficients determine the function since
\(\deg(-(6-j)A)<0\), and Riemann–Roch gives equality of dimensions.
Use the same parameters at each point for the three assertions.
In particular \(P_0\) has a simple pole at every point of \(S\),
which already requires \(2d\ge6m\).

Now \(P_0P_2-P_1^2\) has vanishing double pole coefficients.
It is a section of \(\mathcal O_Y(S-10A)\), of negative degree.
Thus \(P_2/P_0=(P_1/P_0)^2\). The rational function
\(r=P_1/P_0\) interpolates \(q(x_y)\) at all points of \(S\).
If \(Z\) is the zero divisor of \(P_0\) as a section of
\(\mathcal O_Y(S-6A)\), then \(r^2\) has poles bounded by
\(2A+Z\). Hence the poles of \(r\) are bounded by
\(A+\lfloor Z/2\rfloor\), with the additional divisor of degree
at most \(d-3m\).

Fix \(D\) and vary \(E\). Two interpolants agree on the \(d\)
points of \(f_*D\). Their difference has pole degree at most
\[
                          m+2(d-3m)=2d-5m<d .
\]
They coincide. Hence \(q=f^*r\) at infinitely many points of
\(X\), a contradiction. This proof makes no assertion at
\(d=5m\), where both strict inequalities become equalities.

## 3. Where the two sections come from

For each proper subgroup \(H<G\) consider the connected coset
curve \(X\to Y\) obtained by normalization. Suppose first the
projection of \(H\) to a packet group \(S_p\) is intransitive.
Take a nonempty proper invariant set \(I\) of packets there.
With \(F\) the corresponding gradient on its effective torus,
\(\chi\) the ordinary character and \(J=\det D F\) in log
coordinates, put
\[
                 q=\sum_{i\in I}\chi(t_i),\qquad
                 U=\sum_{i\in I} 1/J(t_i)
\]
on \(X\), evaluating at the indicated effective inverses.
Use a fixed invariant identification for the determinant so
both functions are unchanged by a common Weyl return.
These are rational functions by \(H\)-invariance. We claim
\(q\) and the inclusion \(\beta\mapsto U f^*\beta\) work for §2.

**On the ambient ordered cover.** The values of \(\chi\) have
no poles above finite target divisors and have pole order at most
that of the target above projective infinity. In fact along
a transverse formal parameter the identity
\[
                     d\chi=B_\lambda(F,d\log t)
\]
shows that if the target has pole order at most \(a\ge0\) then
a pole of \(\chi\) has order at most \(a\). This works even if
the inverse leaves the torus. It follows also that the character
is not in the base field. Otherwise on the affine target it is
polynomial and of ordinary degree at most one by these same
orders. Weyl invariance makes such a polynomial constant,
impossible for the given character.

For \(1/J\), let \(e\) be a ramification index in the packet
field above a general affine divisor. One has
\[
         \operatorname{ord}(1/J)\ge -(e-1).
\]
Indeed \(1/J\) is the coefficient of the torus log volume
relative to pulled back affine volume. The former is regular
there by the [log residue argument](E6_ALL_ARITHMETIC.md), §4,
and the latter has order \(e-1\). At a general place above
infinity with pullback multiplicity \(e\) the former has order
at least \(-1\), the latter order \(-7e+e-1\). Thus
\(\operatorname{ord}(1/J)\ge6e\). These computations use the
normalization of the projective target in the packet field,
so include the escaping places.

**On a path.** Generality in §1 ensures transverse intersections
away from poles and general limiting directions at the poles.
At a finite value in the full Galois curve with inertia order
\(l\), the estimate for each \(1/J\) gives order strictly
greater than \(-l\). It is preserved by summing and descending
to the coset field. In that field the order is therefore at
least \(-(e_X-1)\) at a point of ramification index \(e_X\).
At a pole of multiplicity \(a\) use the same estimates after
base change. On the normalized curve \(U\) vanishes to order
at least \(6ae_X\), and \(q\) has pole order at most \(ae_X\).
Locally the extension in a general transverse chart is an
\(e\)-th root of the boundary parameter, so these inequalities
survive arbitrary contact at that pole.

These estimates hold on a general Lie path as well. Away from
the adjoint discriminant one may use an analytic regular Cartan
marking, and near a pole one diagonalizes the rescaled target
at its general regular semisimple limit. At a transverse
intersection with the discriminant, make the local double
cover giving the marking. Its Cartan path is transverse to
the corresponding root wall at a general point, by the local
reflection quotient. Apply the ordered estimates there and
pass to the compositum with the Galois curve. An order strictly
greater than minus the ramification index relative to the
marked parameter is also strictly greater than minus the
index relative to the original parameter. This gives the
claimed bound by descent. The two Lie functions are regular
with respect to the marking choice because \(\chi\) and \(J\)
are Weyl invariant.

**Nonvanishing and nonconstancy.** A general path avoids
being contained in the proper closed locus where all values
of \(\chi\) coincide. This follows from the ambient assertion
and the general value of the path at an ordinary parameter.
The symmetric packet action on the path shows that \(q\)
cannot be a base function. Otherwise every sum of \(|I|\)
character values would agree and hence all the values would
agree by single exchanges. In the same way \(U\) cannot be
zero. That would force all \(1/J(t_i)\) equal and then zero,
which is impossible. These arguments persist over the algebraic
closure. Finally \(U\) cancels at most the allowed finite
differential zeros and has the required zeros at the poles.
This proves the inclusion and the pole bound for \(q\), hence
the asserted finiteness in the intransitive case.

## 4. When all packet projections are transitive

Write \(n=[G:H]\). It is enough in this section to show
\(R_{\rm fin}\ge 16mn\) for the coset ramification away
from poles. For \(d<8m\) this gives finiteness of degree-\(d\)
points with unchanged residue field by
[Song–Tucker, Proposition 2.3, equation (2.3.1)](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6)
and Riemann–Hurwitz. We use the strict inequality, with no
effectivity claim.

Let \(D_j\) be the independently supported alternating group
in packet entry \(j\) together with its sum-zero shifts, if any.
If some \(D_j\not\subseteq H\), every element moving packets
in this entry moves at least a third of the cosets.

* For a transitive imprimitive projection to \(S_p\) use a
  uniform partition into blocks of size \(k\) with \(2\le k\le p/2\).
  Expose the block of a moved letter. It contains its image
  with probability \((k-1)/(p-1)<1/2\). Otherwise invariance
  requires a disjoint specified block, costing at most
  \(1/\binom{p-k-1}{k-1}\) for \(k\le p/3\). For \(k=p/2\)
  the blocks must be exchanged, costing at most
  \(2^{p/2}/\binom p{p/2}\) by alternating the colors on cycles.
  Both errors are below \(1/6\) since \(p\ge162\).
* For a primitive projection missing \(A_p\), use the disjoint
  fixed sets of conjugates from the
  [packet comparison](E6_ALL_ARITHMETIC.md), §3. The fixed fraction
  is at most \(1/(p-2)\).
* For a projection containing \(A_p\), use the
  [linked and shift cases](E6_ALL_COSET_REVIEW.md), §5.
  Their fixed proportions are at most \(1/(p-1)\) and \(1/3\)
  respectively. The other coordinates can include a Weyl marking.

Thus each nontrivial packet value contributes at least \(n/6\).
There are at least \(108m\) by the
[sign orbit theorem](E6_ALL_SIGN_ORBITS.md), applied to one
entry. In the Lie case restrict the coset action to the ordered
subgroup for this count and use the finite index comparison
in [the Lie argument](E6_ALL_ARITHMETIC.md), §5. The finite
sum cannot decrease on passing to a Lie line, and on general
paths these finite sums multiply by \(m\). This gives
\(R_{\rm fin}\ge18mn\).

If all \(D_j\) are contained, the remaining ordered quotient is
abelian, with binary packet signs and ternary totals. When \(H\)
does not contain the ordered group, an ordered character of prime
order kills its intersection there. This intersection is normal
in the full group since it contains the ordered commutator and
the marking is independent. Every point of the coset action thus
has the same ordered stabilizer. For a sign use the 108 bound.
For a total use at least 27 hyperplanes, each with cycles of
length divisible by three. This gives \(R_{\rm fin}\ge18mn\)
also in this case.

Only a nontrivial Weyl coset action can remain. A proper subgroup
of \(W\) contains at most 20 reflections. Indeed its roots of
reflections form a proper simply laced root subsystem. In ranks
at most five the largest is D5 with 40 roots. In rank six the
only simply laced types with more than 40 roots besides E6 are
D6, A6 and D5 plus A1. Their lattice determinants are \(4,7,8\),
none equal to three times a square as required for a full-rank
sublattice. A proper subgroup cannot contain all E6 reflections.
Thus a reflection moves at least \(16/36\) of the letters by
conjugacy. There are \(72m\) simple discriminant intersections,
giving \(R_{\rm fin}\ge16mn\).

Finally apply both cases to the finitely many proper subgroups,
over \(E\) as in §1. A specialization drop gives a point with
the same residue field as the parameter on a proper coset curve.
Its degree over \(E\) is at most the original parameter degree
over \(k\). Discard also the finite set of bad parameters.
The arithmetic upper bound and restoration of the common
inversion over \(k(s)\) are exactly as in
[the constants proof](E6_ALL_ARITHMETIC.md), §§1–2,6.

## 5. Source and scope

The geometric group, log-form arguments and sign bound are
project results. Mordell–Lang and the strict ramification
criterion are published inputs. For context see also
[Kadets–Neftin on Hilbert irreducibility](https://arxiv.org/abs/2606.10584).
The high-degree hypothesis relative to the genus in their
Theorem 1.3 cannot simply be inserted here. Even our natural
packet curves over a general line have \(g>2p+1\).
The geometric interpolation and its use of the character
in §3 are deductions here. No claim of priority is intended.
Neither the auxiliary-torus assertion of the
[power example](E6_ALL_POWER_EXAMPLE.md) nor arbitrary exceptional
paths through zero are included in this strengthening.
