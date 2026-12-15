# Review of the E6 isogeny theorem and its extension to lines

We use the simply connected complex group of type E6, squared root
length two and the Bourbaki edges \(13,34,45,56,24\). Identify roots
with coroots. Keep the trace normalization, a common ordered Cartan
\(V\), and one copy of each distinct nonzero dominant integral
highest weight. Use the [packet theorem](E6_ALL_CLASSIFICATION.md)
and [nonconical sign test](WALL_E6_JOINT.md) as inputs. This note
checks the extra steps in [the isogeny theorem](E6_ALL_ISOGENIES.md),
including even-order covers. It gives an integral proof on the
universal covers and a lattice argument for fixed directions, where
Weyl symmetry of the reduced totals need not be available.

For each entry let \(M=Q+\mathbb Z\lambda\), \(N=M^\vee\), with
\(Q,P\) the root and weight lattices. An effective inverse is a
packet. Its lifts under a connected finite torus isogeny form a
torsor under \(A=N/N'\) for a full rank sublattice \(N'\).
Use the same notation with subscripts for a list. Write
\[
 n_L=(n_{i,L})_i,\qquad
 B_{\mathbb Z}=\sum_L\mathbb Z n_L\subseteq\bigoplus_i N_i
\]
for the integral order columns of the rational products of effective
inverses, as defined in the isogeny theorem. Denote the image in
\(\bigoplus_i A_i\) by \(B\).

## 1. Two checks on individual lifts

**Common shifts.** Let the packet group be \(S_p\), \(p\ge5\).
Suppose that after projection to a prime quotient of \(A\), all
elements fixing all packets have constant shifts. We give a second
proof of the change of origins, following
[the alternating lift argument](ALTERNATING_DECK_LIFTS.md).
Use \(u_i(g)\) for the shift at the starting position \(i\).
On the stabilizer of an ordered pair \((i,j)\) the difference
\(u_j(g)-u_i(g)\) is a homomorphism through \(S_{p-2}\). Its value
on any odd element is independent of the ordered pair by conjugation.
A transposition fixing three positions shows that this value plus
itself equals itself. Hence the difference vanishes on the stabilizer.

Transport a reference ordered pair to \((i,j)\) and call the difference
of the two shifts along this transport \(d_{ij}\). The vanishing just
proved makes it well-defined and gives
\[
 d_{gi,gj}=d_{ij}+u_j(g)-u_i(g).
\]
On distinct triples \(d_{ij}+d_{jk}-d_{ik}\) is constant. Subtracting
that constant from every \(d_{ij}\) leaves the transformation law
unchanged and makes the triangle sum zero. Interchanging \(i,j\)
in this identity gives antisymmetry even in characteristic two.
Consequently the corrected values are differences \(v_j-v_i\).
Changing origins by \(v_i\) makes every shift constant across packets.

Transitivity makes this common shift an onto character. In particular,
the binary graph \(\sigma\mapsto\operatorname{sgn}(\sigma)\) must be
allowed at this step. A packet stabilizer \(S_{p-1}\) in that graph
is transitive on the two lifts of its packet. The cyclic field of
the common shift lies in the field of a single lift in the prime
quotient, since fixing an actual lift kills the character. This
field is absent from the effective single-packet field, because
the conjugates of \(S_{p-1}\) in \(S_p\) generate the whole group.
The two fields therefore generate the degree-\(\ell\) torus
extension over the effective field. Kummer theory gives
\[
           t^m=f(F(t))\,u(t)^\ell,\qquad m\in M\setminus\ell M.
                                                        \tag{1}
\]
Indeed if \(M'\) is the character lattice of the intermediate
prime isogeny, take \(m=\ell m'\) with \(m'\) generating \(M'/M\).
The two Kummer classes over the effective field generate the same
line. One can raise the base representative to a power prime to
\(\ell\) to make the classes agree.

**Facet and elliptic tests.** At a facet with primitive outward
normal \(v\) use the order \(\operatorname{ord}(t^\mu)=-\langle
\mu,v\rangle\). The top face exponents span linearly because its
height is nonzero. The logarithmic derivative of the face gradient
at the identity is the positive second moment up to the fixed
invertible trace identification. Thus the top homogeneous part of
each nonzero polynomial survives substitution of the face gradient.
For \(f=b/c\) the order of \(f(F)\) is
\(-h_v(\deg b-\deg c)\), including when the degrees coincide.

If \(M=Q\) choose an end whose deletion leaves some active node.
If \(M=P\) choose end 2, since weights supported there alone lie
in \(Q\). In both cases the remaining connected rank-five diagram
acts on a nonconstant face. Its affine span has dimension five by
irreducibility of the retained reflection representation. The
fundamental coweight is primitive in \(N\), pairing to one with
the deleted simple root. For end 2 it is the highest root. Thus
differences of normals on this orbit include a simple root and
generate \(Q\). Equation (1) puts \(m\) in \(\ell P\). The only
possible exception is \(M=Q,\ \ell=3\).

There is an efficient general form of the last obstruction.
Suppose an elliptic \(w\) satisfies \(w^{-1}m-m\in\ell M\).
Normalize \(f\) to be a unit at zero. Indeed each affine prime
through zero pulls back with multiplicity one on a component
through the identity by étaleness. Its order in \(f\) is divisible
by \(\ell\) by (1), and the affine coordinate ring is factorial.
Now \(u\) is a unit everywhere over zero by normality. With
\(\delta=(w^{-1}m-m)/\ell\), the function
\[
                 t^\delta u(t)/u(wt)
\]
has \(\ell\)-th power \(f(wF(t))/f(F(t))\). It belongs to the
base because the effective single-packet extension has no nontrivial
cyclic subfield. It is a unit at zero of value one by evaluation
at the identity. All \(w\)-fixed torus points lie over zero.
They are the full character group of \(M/(w^{-1}-1)M\), so
\(\delta\) vanishes in that quotient. Injectivity of \(w^{-1}-1\)
over the rationals gives \(m\in\ell M\). A Coxeter element works
in the exceptional case because \(W\) acts trivially on \(P/Q\).
This check uses the effective torus throughout.

The subgroup generated by coordinate differences in the packet
kernel must now be \(A\), since every proper quotient admits a
prime quotient. Subtracting the conjugate by a lift of a swap
puts such a difference and its negative in just two positions.
This proves the full sum-zero assertion.

## 2. Separating entries, signs and totals

For a simultaneous list there is a small distinction between
lifting an individual shift and obtaining an independently
supported shift. Choose a lift of a pair difference in entry \(i\)
to the joint group. Its permutations in other entries might be
nontrivial. Commute with a lift of a packet swap supported in
entry \(i\) moving exactly one endpoint of the pair there.
The result fixes all packets, gives the requested opposite
translations on a new pair in \(i\), and may still translate
other entries. A second commutator of the same kind removes those
translations, since the outside actions are now all translations.
This yields the product of the sum-zero modules.

In the quotient by these modules the shifts are central totals.
Commutators give every alternating factor independently.
The nonconical sign meridians give independent signs while all
their totals are zero by the [norm formula](GENERAL_ROTATION_FORMULA.md).
This prevents a hidden binary sign relation with the totals.
Multiplying one lift per packet and continuing the product around
affine meridians then gives exactly \(B\), even if the same
hyperplane contributes to many entries.

## 3. Logarithms and returns with a common Weyl marking

Choose an ordinary common open in \(V\) where the effective inverse
maps are finite étale. This same open works at every power level.
The universal cover of a packet torus uses logarithms divided
by \(2\pi i\) and has period lattice \(N_i\). Let
\(D=\bigoplus_i N_i^{p_i}\), where \(p_i\) counts packets, and
\(S=\prod_i S_{p_i}\). Then the topological group on all logarithms
is
\[
        \{(a,\sigma)\in D\rtimes S:
               (\textstyle\sum_j a_{ij})_i\in B_{\mathbb Z}\}.       \tag{2}
\]

Indeed reducing the actual action modulo \(mD\) is precisely
continuation on the common \(m\)-power isogenies. The reduction of
the right side is the finite answer, since one can adjust a lift
of each row by a multiple of \(m\) in one position to realize an
integral column combination. For a fixed permutation the actual
set of shifts is a coset of the translation kernel. Every subgroup
\(L\le D\) satisfies \(\bigcap_m (L+mD)=L\) by the structure
of the finitely generated abelian group \(D/L\). Thus equality of
all these reductions implies actual equality of each coset. This
distinguishes the integral image from its profinite closure.

Forgetting the marking admits a direct logarithmic construction.
For each nonzero column choose the first nonzero \(n_{i,L}\) and
pair it with the target using the common rational root metric.
This gives a rational linear equation \(\ell_L\) with
\(\ell_{wL}(wh)=\ell_L(h)\), since integral columns are equivariant.
The rational products of all effective inverses satisfy
\[
                 (P_i(h))_i=\prod_L n_L(\ell_L(h)).
\]
The ratio is a constant by factoriality, Weyl fixed by the choice
of equations and real by the split character formula. The reflection
differences on both \(M=Q\) and \(M=P\) generate \(Q\), using
a neighboring simple root for each reflection. Thus the possible
constants are trivial or in \(\mu_3\), whose only real point is
one. Moreover \(\sum_L n_L=0\) since the sum is Weyl fixed.

At a basepoint outside those hyperplanes choose logarithms of
the equations and let the sum of the chosen packet logarithms in
each row equal the corresponding coordinate of
\[
                   \frac1{2\pi i}\sum_L n_L\log\ell_L(h).
\]
This is possible by changing a single logarithm per row.
On continuation to \(wh\) and return by \(w^{-1}\), the equations
are permuted and their chosen logarithms can change by integral
periods. Thus the vector of totals changes by an element of
\(B_{\mathbb Z}\). The ordered group (2) removes every permutation
and shift from this action, leaving the common linear part.
All \(w\) occur because the ordered free open is connected.

The same formula descends to every connected analytic cover
specified by subgroups \(N'_i\subseteq N_i\) of arbitrary rank.
Use \(A_i=N_i/N'_i\) and the image of \(B_{\mathbb Z}\). To obtain
any predicted shift, match its totals to an integral combination
by changing one lift per row. For Weyl-stable subgroups retain
only the image of \(W\) on the deck groups. These infinite covers
are assertions about analytic continuation.

## 4. Weyl-stable lattices and cyclotomic scalars

Every nonzero Weyl-stable sublattice \(L\) of \(P\) has the form
\(dQ\) or \(dP\) for \(d>0\). All root pairings with \(L\) have
the same image \(d\mathbb Z\) by conjugacy. Reflection differences
therefore give \(dQ\subseteq L\subseteq dP\), and \([P:Q]=3\).
For an isogeny retain only the choices contained in \(N\).

The action on \(A=N/N'\) is trivial precisely when \(Q\subseteq N'\).
If nontrivial, it is faithful and its intersection with the scalar
units is trivial. To see this, recall that the roots perpendicular
to a root \(\beta\) form an irreducible \(A_5\) and generate the
full lattice \(\beta^\perp\cap Q\). Move \(\beta\) to
\(\omega_2\), where this is the chain deleting 2. For any root
\(\alpha\ne\pm\beta\) there is a root \(\gamma\perp\beta\) pairing
to \(\pm1\) with \(\alpha\). If \(\alpha\perp\beta\), take a
neighbor of \(\alpha\) in that subsystem after a change of simple
system. Otherwise use spanning of \(\beta^\perp\).

Suppose \(w\) acts by a scalar on \(A\). Then \(s_\alpha\) and
\(s_{w\alpha}\) agree there. If \(\beta=w\alpha\ne\pm\alpha\),
applying their difference to the preceding \(\gamma\) puts
\(\alpha\) in \(N'\). This would put every root in \(N'\).
Thus \(w\) preserves every root line. Connectedness of the diagram
forces a common sign, and \(-1\) is excluded by the action on
\(P/Q\). This proves the assertion.

In particular, on split finite covers over a characteristic-zero
field \(k\), let \(e\) be the exponent of \(\bigoplus_i A_i\).
The arithmetic extension of the ordered group is by the common
cyclotomic multipliers from \(\operatorname{Gal}(k(\mu_e)/k)\).
The integral product formula lifts rationally to
\((\prod_i T'_i)/B\) since its cocharacter lattice contains all
\(n_L\). This quotient exists over \(k\) since \(B\) is stable
under scalars. Thus origins matching that lift modulo \(B\) give
no additional affine translation constraints. Every action on
the constants occurs on the ordered base, and its multiplier is
detected by differences of lifts. For Weyl-stable covers the
simultaneous quotient adds the common Weyl image. It commutes
with the scalars and cannot hide any of them by the preceding
argument. Hence the exact constants of the normal closure remain
\(k(\mu_e)\) also on this unmarked base. Including the full
marking instead records the whole \(W\) acting on the deck groups.

## 5. An integral orbit lemma

**Lemma.** For \(v\ne0\) in \(P\), put \(O=Wv\) and
\(L=\mathbb Z O\). For every nonzero complex linear functional
\(b\) on the reflection space,
\[
                \mathbb Z\{x\in O:b(x)\ne0\}=L.                    \tag{3}
\]
In fact over each prime field any two nonzero linear functionals
on \(L/\ell L\) are simultaneously nonzero somewhere on \(O\).

Divide \(L,v\) by the common positive integer \(d\) of §4. Now
\(L=Q\) or \(P\), and the integers \((v,\alpha)\) over roots
have gcd one. Write \(h_\alpha\) for the functional
\((-,\alpha)\) on \(Q\) reduced modulo \(\ell\). The forms
\(h_\alpha,h_\beta\) are linearly independent for nonparallel
roots by the separating root \(\gamma\) of §4. Forms on \(Q\)
vanishing on all roots perpendicular to \(\alpha\) constitute
the line of \(h_\alpha\), by the primitive chain description there.

Any nonzero form \(f\) on \(Q\) is nonzero on some orthogonal pair
of roots. Otherwise choose \(\alpha\) with \(f(\alpha)\ne0\).
The preceding paragraph forces \(f\) proportional to \(h_\alpha\).
Choose \(\beta\) pairing to one with \(\alpha\). Applying the same
reasoning at \(\beta\) contradicts independence. Apply this result
to the nonzero form \((v,-)\bmod\ell\). All ordered orthogonal
root pairs are conjugate, since the perpendicular \(A_5\) acts
transitively on its roots. Thus for any orthogonal pair
\(\alpha,\beta\) there exists \(x\in O\) with both
\((x,\alpha),(x,\beta)\) nonzero modulo \(\ell\).

Suppose \(f,g\) are nonzero on \(L\) modulo \(\ell\) but
\(f(x)g(x)=0\) throughout \(O\). Both restrict nontrivially to
\(Q\). Indeed if one vanishes on \(Q\), it is constant on \(O\)
and this constant is nonzero since \(O\) generates \(L\).
Use \(x\) from the previous paragraph. Taking the mixed finite
difference of \(fg\) at \(x,s_\alpha x,s_\beta x,s_\alpha s_\beta x\)
and cancelling \((x,\alpha)(x,\beta)\) gives
\[
                 f(\alpha)g(\beta)+f(\beta)g(\alpha)=0
                                  \qquad(\alpha\perp\beta).
\]
Choose perpendicular \(\alpha,\beta\) with both \(f\)-values
nonzero. Set \(c=g(\alpha)/f(\alpha)\). On \(Q\) the forms
\(g+c f\) and \(g-c f\) are respectively multiples of
\(h_\alpha,h_\beta\). In characteristic two these two forms
coincide and must be zero. Since \([P:Q]\) is odd this gives
\(g=c f\) on all of \(L\), a contradiction.

In odd characteristic \(c=0\) would make \(g\) vanish on \(Q\).
Otherwise both multiples are nonzero by evaluation at the respective
roots. Choose a neighbor \(\gamma\) of \(\beta\) in the perpendicular
\(A_5\) of \(\alpha\). Subtracting the two displayed multiples
shows \(f(\gamma)\ne0\). The same argument with \(\gamma\)
in place of \(\beta\) makes \(g-c f\) a multiple of \(h_\gamma\)
as well as \(h_\beta\), impossible. This proves the prime-field claim.

Finally choose a primitive integral functional on \(L\) vanishing
on all orbit members killed by \(b\). This is possible since they
span a proper rational subspace. If the left side of (3) were
proper, a nonzero map of the quotient to a prime field would give
a second form with disjoint support, contradicting the claim.

## 6. Consequence for prescribed directions and centers

On every orbit of contributing hyperplanes the integral column
has form \((a_i v)_i\) and its translates, with \(v\) a primitive
normal in \(P\) and \(a_i\in\mathbb Z\). Indeed each \(N_i\)
is contained in \(P\). No stabilizer reverses the normal since
at least one \(a_i\) is nonzero. Thus (3) applies before *any*
cover reduction, including unrelated sublattices in different
entries. In particular for each nonzero \(b\in V\) the columns
with \(b\notin L\) generate \(B_{\mathbb Z}\).

For the finite covers the [line theorem](E6_ALL_RESTRICTIONS.md)
therefore extends as follows. The general translate of a prescribed
nonzero direction and the general line through a prescribed nonzero
center both give the full ordered group. A general line through
zero gives its subgroup of zero totals. Indeed the horizontal
nonconical inertia proof there still gives all packet permutations
and opposite translations. To spell out the latter step, the
normal subgroup generated by these inertia groups has full packet
projection by the independent signs. Commute a lift of a single
swap in it with an ambient opposite translation on a pair meeting
the swap once. This supplies an independently supported opposite
translation in the normal subgroup. All these inertia groups
have zero totals. For either nonzero prescribed datum the horizontal
hyperplanes are exactly those missing that vector, and their
columns generate all totals by (3). Along the radial line each
effective product is constant by \(\sum_L n_L=0\), so all totals
vanish. Generality here means a Zariski open depending on the
finite covers and the prescribed datum.

In fact **one Zariski open works for every connected cover**
for a fixed weight list and prescribed datum. First intersect the
countably many power-level opens to obtain the stated result for
logarithms at very general parameters by §3. Next take a single
principal open in the target on which all effective maps are finite
étale. It suffices at every level since the isogenies are étale.
Passing to this smaller open on a line meeting it preserves
monodromy by surjectivity on fundamental groups. In the family of
lines substitute the line parameter in the equation of the deleted
hypersurface. Take the squarefree part over the parameter function
field, to allow persistent multiple roots at a prescribed center.
On a nonempty Zariski open the distinct punctures then form a
finite étale family of fixed degree, by clearing denominators and
avoiding the leading coefficient and discriminant zeros. Allow
degree zero when there are no punctures.

Along any path in this parameter open the punctured lines are
locally topologically trivial by moving disjoint disks around
the punctures. Inclusions into the common target open vary by
homotopy under these identifications, so the images on fundamental
groups are conjugate after transport of basepoints. This open is
connected and contains a very general choice. The asserted image
on logarithms is therefore attained throughout, including in the
radial case where the zero-total group is normal. Projection gives
the same conclusion on all connected analytic covers. This is a
geometric statement about a fixed list. It does not assert uniform
arithmetic specialization across infinitely many covers.

## 7. Integral totals on homogeneous levels

Take a nonconstant homogeneous polynomial \(f\) on \(V\) whose
irreducible multiplicities have gcd one. Index a free abelian
group \(\mathbb Z^{\mathcal D}\) by all irreducible factors of
\(f\) and all hyperplanes with nonzero integral columns, counting
each divisor once. Use zero for a missing order or column.
On the standard generators define
\[
   e(D)=\operatorname{ord}_D(f),\qquad n(D)=n_D.
\]
On a general nonzero level \(f=c\), the ordered group on
logarithms is (2) with total lattice
\[
                 B_f=n(\ker(e:\mathbb Z^{\mathcal D}\to\mathbb Z)).
                                                                  \tag{4}
\]
Every connected cover gets the corresponding reduction. Thus at
most one cyclic quotient of the total lattice is lost. This
recovers the [cubic test](E6_ALL_RESTRICTIONS.md) for the original
central lifts. If a factor with zero column has multiplicity one,
no totals are lost. In particular a general Killing norm level
retains the full group on all these covers.

First remove just \(\mathcal D\) from \(V\). The map \(f\) on
this complement is a fiber bundle over \(\mathbb C^*\), since
local \((\deg f)\)-th roots act by scalar dilations preserving
all the deleted divisors. Meridians give the map \(e\) to
\(\pi_1(\mathbb C^*)\), hence surject by the gcd hypothesis.
The fibers are connected by the homotopy exact sequence, and
smooth by Euler's identity. The image of their fundamental group
is the kernel of that winding. The product formula of §3 measures
total winding by \(n\). Each vector of \(\mathbb Z^{\mathcal D}\)
is attained as divisor windings by a product of meridians.
This gives exactly (4) for the product winding along a fiber.
Further deleting the bad set of the effective maps does not
decrease this image on any fiber meeting the resulting open,
by moving loops off a proper algebraic subset of a smooth
connected complex variety.

Here are details ensuring that the same levels also give all
permutations and independent opposite shifts, including on
logarithms. Shrink the base of nonzero \(c\)'s to a Zariski
open where the remaining family of target opens is locally
topologically trivial. To see this, compactify the graph of
\(f\) on that open target and take a smooth proper model with
simple normal crossings boundary, preserving the smooth open.
This uses characteristic-zero resolution as in the
[boundary argument](FIXED_EULER_ROTATIONS.md). By generic
smoothness remove finitely many values so the projection is a
submersion on the compactification and on each intersection of
boundary components. Locally the base coordinate then completes
the boundary coordinates to part of a smooth chart. Lift vector
fields on a base disk in these charts tangentially to every
boundary component and patch by a smooth partition of unity.
The resulting flows exist above a smaller disk by properness
and identify the complements of the boundary.

Consequently the image of a fiber group is normal in the full
ordered group. Removing finitely many levels preserves the latter
by the same loop argument. For each nonempty combination of
packet signs, the [sign divisor theorem](E6_ALL_SIGN_DEGREE.md)
gives a nonconical component dominating the \(f\)-line.
A general level meets it transversely at a point off the other
deleted components, so a meridian belongs to the fiber image.
These meridians have zero total winding. Their normal closure
has full packet projection, since the signs span and conjugation
by independent ambient permutations gives each alternating factor
by commutation. Commuting with ambient opposite shifts as in §6
then supplies the entire zero-total subgroup. This proves (4)
on a single open of levels for all connected covers.

If \(f\) is Weyl invariant and the covers are Weyl stable,
the simultaneous quotient adds just the common Weyl linear
action as before. Indeed \(B_{\mathbb Z}/B_f\) is a quotient
of \(\mathbb Z^{\mathcal D}/\ker e\), so has trivial Weyl action.
It is also a quotient of a direct sum of orbit lattices from
§5. Each such lattice, after scaling, is \(Q\) or \(P\), and
its quotient by all reflection differences is trivial or
of order three. Thus \(B_{\mathbb Z}/B_f\) has order dividing
three. With the origins of §3 every Weyl return on the level
has total in \(B_{\mathbb Z}\), and modulo \(B_f\) this defines
a homomorphism from \(W\). The reflection generators force
it to vanish. Here one can remove the reflection hyperplanes
as well to have free marking, since the remaining ordered open
of the level is still connected. This proves the assertion on
logarithms and hence on their indicated quotients.

## Checks

The [exact checks](tools/check_e6_all_isogenies_review.py) use
Python and SymPy. In addition to the root data, they test the
functional-intersection assertion on every spanning orbit modulo
two and three in both \(P\) and \(Q\). The spanning
argument for arbitrary primes is the proof of §5. These results
are internal deductions, with no priority claim.
