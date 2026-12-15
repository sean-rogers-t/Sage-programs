# One diagonal letter determines all lift relations in strict type A

## Statement and conventions

For the [normalized Springer–Cayley maps](https://arxiv.org/abs/math/0109066)
of \(SL_N(\mathbb C)\), take a finite list of strictly dominant irreducibles,
\(N\ge5\). Use diagonal letters \(x_1\cdots x_N=1\), ordered target
\(\sum h_i=0\), and the actual common trace normalization in
[Rogers, Theorem 1](https://arxiv.org/abs/1701.01538).
Thus the restriction is the logarithmic gradient of the character with
the corresponding scalar and identification of Cartan spaces.

For labels \(d_1,\ldots,d_{N-1}\) put
\[
 z=e^{2\pi i/N},\quad b=\sum i d_i,\quad g=\gcd(N,b),\quad
 C=\langle z^{N/g}\rangle,\quad q=N/g.
\]
The effective torus is the quotient of the simply connected one by \(C\).
Pair exactly when \(d_i=d_{N-i}\) and \(q=2\). Use \(D=C\) in the
unpaired case and \(D=C\rtimes\langle j\rangle\), \(j(t)=z/t\),
in the paired case. Let \(m\) denote the effective inverse degree.
The number of packets (free \(D\)-orbits of actual inverses) is
\(p=m\) or \(m/2\), respectively. Identify repetitions, also identifying
duals for even \(q\) by \(t\mapsto z^{q/2}/t\). Indeed the central
character takes value \(-1\) there, undoing the sign from duality.
Keep distinct odd-order duals separate. For lower central levels project
the simultaneous action.

**One-letter theorem.** For each remaining entry form just the polynomial
\[
 P(Z)=A(h)\prod_{t\in F_{\rm eff}^{-1}(h)} (Z-a(t)),
 \qquad a=x_3^g,\qquad D_0=P(0).
\]
Choose \(A\) so that the coefficients have no common polynomial factor.
The only factors of \(A,D_0\) are homogeneous linear forms. The monomial
\(a\) separates all effective points in the generic inverse. Use the monic
packet polynomial \(Q\) given by
\[
 P(Z)/A=
 \begin{cases}
 Q(Z)&\text{unpaired},\\
 Z^p Q(Z-Z^{-1})&\text{paired}.
 \end{cases}
\]
Take one row per distinct irreducible affine divisor \(L\) on the common
ordered target. Zero rows may be discarded. The following entries in that
row are taken simultaneously over the list.

| coordinate | entry |
| --- | --- |
| Packet sign | \(\operatorname{ord}_L\operatorname{disc} Q\bmod 2\) |
| Unpaired translation | \(\operatorname{ord}_L(D_0/A)\bmod g\) |
| Paired translation when \(2\mid g\) | \(\operatorname{ord}_L A\bmod 2\) |
| Paired inversion | \(0\) |

Use additive coordinates, translation generator \(z^q\), and in paired
type \(j\) of translation bit zero. Omit trivial groups. For the simultaneous
Weyl quotient and for the Lie algebra add **one joint row** at \(H=\{h_1=h_2\}\).

| coordinate | extra entry |
| --- | --- |
| Packet sign | \(\frac12\operatorname{ord}_H\operatorname{disc} Q\bmod 2\) |
| Unpaired translation | \(0\) |
| Paired translation when \(2\mid g\) | \(\frac12\operatorname{ord}_H P(-i)\bmod 2\) |
| Paired inversion | \(0\) |

Divide in the integers before reducing. Coefficients of \(Q\) are rational
functions of \(h\), and valuations allow poles. Index \(3\) was chosen
to stay fixed under \((1\,2)\). A different untouched index works throughout.

In the full product of \(D^p\rtimes S_p\) take the **inverse image of the row
span** under packet sign and total shift in \(D_{\rm ab}\). That is the
exact answer including all possible relations. The cyclic moduli are
those displayed. Equivalently add the diagonal modulus rows and do integer
row reduction. For a paired entry the effective projection keeps the
inversion bits and forgets the translations.

**Shortcut under an interior branch theorem.** If the packet-sign rows
on nonconical divisors span all the signs, use *arbitrary* packet
permutations and delete all sign columns and discriminant tests. Only
the leading and constant coefficients, and \(P(-i)\) for the paired
reflection test, remain. A separately supported odd nonconical meridian
for each entry suffices. Individual surjectivity without a joint argument
would leave possible relations, including relations with translations.
Neither the shortcut nor the general algorithm asserts a universal
vanishing of the last reflection test.

## Proof

The large lower bound is previous project work. The
[regular theorem](REGULAR_LIFT_AND_SIGN.md), using the
[alternating lift](ALTERNATING_DECK_LIFTS.md) and
[joint rigidity](JOINT_MONODROMY_RIGIDITY.md), supplies the full product
of the kernels of sign and total, already on the ordered base. In particular
\(p\ge10\). The [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md)
identifies the ambient product. Thus a computation of the joint abelian
image suffices. These are internal mathematical inputs. What follows is
a reduction to a single ordinary diagonal letter and two evaluations.

**Separation.** A stabilizer of one actual inverse acts transitively on
the sheets outside its packet. Use \(A_{p-1}\) to move the other packet
and a compensating shift in a spare packet to adjust its label. Any
invariant equivalence class meeting a second packet would contain the
entire outside, too large for a proper partition. Generic equality of
values of a rational function defines such a partition. The two values
of \(a\) within a paired effective packet are \(a,-1/a\), generically
distinct by transcendence on the torus. Thus \(a\) already separates
effective points there unless constant on the fiber, which the same
pair excludes. For the paired packet function \(a-1/a\), or \(a\) in
the unpaired case, the only possible failure is constancy on the fiber.
That would put the function in the ordered rational target field.
Permuting indices would put each \(x_i^g\) in an extension by at most a
quadratic per letter, followed by cyclic extractions for the \(x_i\).
The actual generic inverse field would have solvable Galois closure,
contradicting the alternating lower bound. This proves separation and
the asserted packet polynomial identity. In particular the primitive
relation of \(a\) itself is \(P\), up to a constant.

**Ordered divisors.** A square root of the packet discriminant is a
Vandermonde, giving the sign entry. For an unpaired entry the product of
\(x_3\) over one actual representative of each packet has \(g\)-th power
\((-1)^m D_0/A\). Its continuation detects precisely the total. In the
paired case the inversion total vanishes by the
[uniform transfer argument](UNIFORM_MONODROMY_TRANSFER.md). Here and
below this uses the rank restriction, also satisfied at \(N=4\).

For the other paired bit take one orientation of a primitive effective
cocharacter \(v\) normal to \(L\) and let \(E(v)\) count escaping places
with positive order vector \(\kappa v\), weighted by \(\kappa\) and
residue degree. Pairing gives \(E(v)=E(-v)\). The order of \(A\) is
\(E(v)|g v_3|\), by the minimum coefficient valuation of a product
of linear factors. In detail the minimum valuation adds under polynomial
multiplication by reducing primitive factors over the residue field.
Thus the pole order to clear is the sum of negative parts over all
geometric sheets. Each branch's order on the base has ramification
denominator, canceled by the number of sheets in that branch.
The [logarithmic residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
puts every nonzero order vector on a homogeneous hyperplane with that
normal. The same valuation proof for \(a^{-1}\) treats \(D_0\), in both
cases. As all \(v_i-v_j\) are integral, \(g v_3\bmod g\) is the central
class of a loop of cocharacter \(v\). The ordered paired translation is
therefore exactly \(\operatorname{ord}_L A\bmod 2\) by one-orientation
transfer. This also proves the vanishing of every total at nonconical
divisors. The ordered affine meridians generate on abelianization.

**Reflection.** At \(H\) any nonzero order vector is supported on the
first two indices, so \(A,D_0\) are units. Packet functions and \(x_3\)
are fixed by the reflection \(s=(1\,2)\). Their Vandermonde and product
give the stated half-order signs and zero unpaired return, respectively.
For a paired entry with \(2\mid g\), set
\[
 d=x_3^{g/2}+i x_3^{-g/2}.
\]
Translation by \(z^2\) negates \(d\), while \(j\) and \(s\) fix it.
One has \(d^2=a+2i-1/a\) and
\[
             P(-i)/A=i^p\prod_{\rm packets} d^2
\]
by multiplying the paired factors at \(-i\). The product of \(d\) on
chosen representatives consequently detects precisely translation.
The square on the right is invariant under \(s\), which makes its order
even. A half-turn about \(H\) followed by Weyl return acts on its root
by the half-order parity, since the remaining unit is even in the
transverse coordinate and has a local invariant root. This proves the
extra translation entry and gives a second ordered formula
\(\operatorname{ord}_L(P(-i)/A)\bmod 2\). Inversion has zero extra
entry by [uniform transfer](UNIFORM_MONODROMY_TRANSFER.md), including
escaping cycles. Transpositions generate \(S_N\) and are conjugate.
Modulo ordered rows, one reflection row therefore suffices jointly.
The same unmarked result holds over the Lie algebra by regular semisimple
centralization and geometric integrality of the generic conjugacy orbit.

The row span now follows from the lower bound. In particular independent
nonconical signs allow arbitrary sign corrections leaving all totals
unchanged, proving the shortcut.

## Limits and computations

The norm and half-order formulas as abelian tests also work for \(N=4\)
when the indicated deck description applies. The full inverse image
conclusion uses the large lower bound separately. See the
[rank three results](RANK_THREE_JOINT_MONODROMY.md), also the
[rank two](RANK_TWO_JOINT_MONODROMY.md) and
[rank one](A1_JOINT_MONODROMY.md) treatments.
When a lower bound is unavailable the same norm can be used with
multiplicities for translation. A separating function for packet sign
would then require a separate check.

Compute \(P\) by a generic multiplication determinant, or by successive
linear dependence of \(h^I a^j\) pulled back by the weight formula,
in increasing total degree. The first dependence gives the primitive
relation because the graph image has prime ideal of height one.
This uses the actual labels and no branch enumeration. The
[weight moment method](WEIGHT_MOMENT_ROTATIONS.md) gives further ways
to restrict to a line for the leading and constant coefficients.
The [oriented root formula](PAIRED_A_ROOT_RETURN.md) gives an alternative
reflection test retaining angular data. See also
[permutation reduction](A_STRICT_LIFT_REDUCTION.md) for smaller-rank
congruences on the leading and constant coefficients.
The [two-end calculation](A_STRICT_LIFT_ENDS.md) and its
[partition recurrence](A_STRICT_LIFT_POLAR.md) give nonzero central
translations in arbitrary ranks \(N-1\) with \(N\equiv2\bmod4\),
including an infinite full-\(\mu_6\) family.
The [end threshold](A_STRICT_LIFT_THRESHOLD.md) and
[all-label family theorem](A_STRICT_LIFT_FAMILY.md) extend the
two-primary conclusion to every positive even last label of
\((1,\ldots,1,d)\) in those ranks, using different walls.
The final section there proves simultaneous two-primary surjectivity
for labels in one residue class modulo four, with at most one label
at or beyond the threshold.

## Independent small controls

Run [the checker](tools/check_a_strict_lift.py) with Python and SymPy.
For the exterior square of \(SL_4\), put \(r=x_1x_3,t=x_2x_3,y=x_3x_4\).
These are independent effective coordinates. Their product is \(a=x_3^2\)
and the three logarithmic outputs in dual coordinates are
\(u=r-1/r,\ v=t-1/t,\ w=y-1/y\) before the common normalization.
Eliminating these quadratics gives
\[
 P(-i)=(u^2+v^2+w^2+4+iuvw)^2,\qquad
 \operatorname{disc} Q=
 \left(\prod_{c=u,v,w}(c^2+4)
 (u^2-v^2)(u^2-w^2)(v^2-w^2)\right)^2 .
\]
The half-turn at \(u=v\) thus gives packet sign one in additive notation
and translation zero. Independently the three square-root signs modulo
simultaneous flip give four packets. Interchanging the first two signs
exchanges just two packets. At positive real equal parameters, choose
the positive square root of a positive product and the positive imaginary
root of a negative product. The return comparison is either equality
or \(x_3\mapsto i/x_3\), as measured in the checker by their phases.
This controls the abelian formulas on the indicated subgroup. The full
exterior-square deck action is exceptional and the large lower bound
is not being applied here. A separate formal polynomial model exercises
the nonzero half-order case without claiming an actual representation.
