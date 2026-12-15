# Audit of the paired spin specializations

I checked the arguments in [quarter turns](SPIN_QUARTER_TURNS.md) and [the odd singleton](SPIN_ODD_SINGLETON.md), including the return to the ordinary fixed-plane comparison in [the previous spin proof](SPIN_PLANE_PARITY.md). I found no remaining gap in these two extensions. Their conclusion is parity on **deck pairs**. This audit supplies no geometric uniqueness result and does not remove an independent alternating-group hypothesis for B.

## Symmetries and specialization

The square-fixed space can be checked without diagonalizing the group. In even B each rotated pair has its own half turn. In even D with at least two rotated pairs, simultaneous quarter turns on any two pairs are allowed. Their square forces both pairs of vector components to vanish in any common sign eigenvector. In particular D6, where the only nonidentity square needed is simultaneous negation of both pairs, has no extra exchange direction. D4 instead uses the triality reduction of the integer-coordinate theorem.

For an explicit lattice check, a signed half pair \((p/2,q/2)\), \(p,q=\pm1\), has quarter-turn difference
\[
                       ((-q-p)/2,(p-q)/2).
\]
These are all signed coordinate units. In D two such choices can be made independently by compensating the half-weight parity in an initial position. This generates all cross-pair signed sums and hence the even-sum tail lattice. The opposite containment follows from the lattice and the even sign changes. This calculation on actual characters is necessary. Just determining the fixed Lie algebra would miss possible torsion points. Swapping paired positions has differences in the same lattice on both integral and spin characters. Thus on the fixed points the semilinear involution is ordinary conjugation, including on the spin lift.

The complete valuation flag uses eigenspaces for the commuting rotations and singleton flip where present. A swap followed by conjugation preserves these spaces, including eigenvalue \(i\), since inversion of the group action cancels conjugation of the eigenvalue. Diagonal coordinates fixed semilinearly are therefore available. Each full-group orbit of field factors has size a power of two. After removing the ordinary selected section, an odd remaining count, with or without ramification weighting, forces an invariant factor of odd degree. Unique extension at consecutive complete Laurent valuations preserves the action, and each residue extension has odd degree. One may see the last assertion by the complete discrete valuation degree formula, with no inseparable or defect term in residue characteristic zero.

In even rank the invariant limit is an unordered pair. At the toric boundary the two opposite cones are distinct. A nontrivial exchange would give a nontrivial sign eigenvector by averaging in one cone with the compensating signs. Without exchange, averaging the actual rational order of an approaching arc gives a nonzero planar order orthogonal to the chosen target. For the orthogonality use the zero residue of the exact log-gradient pairing with the order. Both alternatives are excluded. Interior exchange by a nontrivial sign character of the rotation group can only occur at fixed points of translated torus equations with zero-dimensional solution group. The remaining real structure cannot exchange the pair since a spin value would have modulus squared \(-1\).

In odd B the singleton target coordinate is the **last** residue step. This order is essential. A nonsplit two-point lift has identical orders at conjugates by uniqueness, hence zero orders since deck gives opposite ones. At escape the lifts are consequently already split, and their order vectors span a real sign eigenspace. For the possible planar vector, the perpendicularity to the finite target would survive all subsequent residue maps. For the singleton vector, perpendicularity would kill the still free coordinate. Neither is possible before the final step.

At that step the rotation subgroup acts trivially on the base and hence on its odd-degree residue extension (the order of the finite automorphism image divides the field degree). A nontrivial exchange character on these rotations has zero eigenspace even with the singleton retained, so cannot persist over a free target. The rotated letters are thus exactly one. At an interior final limit, exchange by the singleton flip forces the two planar signs to have product minus one by evaluating a spin weight. Division in the B sine alternant gives the factors \(t_i^{1/2}+t_i^{-1/2}\), so only one initial gradient entry could survive. This leaves precisely the ordinary real interior case.

For both ranks the ordinary comparison requires more than equality of planar targets. The limit is taken in the closure over the selected **ambient** sheet with its conormal. This preserves the tangency identity used for transverse curvature in the earlier proof. Scalarity of the tail Hessian at these ordinary points follows from the full point stabilizer, which includes the tail sign and permutation symmetries there. In B the signed action suffices down to two tail coordinates. In the even D comparison requiring curvature there are at least four. The new specialization subgroup need not itself force scalarity. The selected ordinary fold contributes one by the local critical inverse on this sheet; no second generic factor can specialize to it since the critical restriction there is locally invertible onto the supplied branch germ. This also explains the identical selected contribution for the weight \(e-1\).

## Odd B at the remaining boundary

Choose the lift whose singleton escapes to infinity. The swap-conjugation preserves this orientation, so on the remaining coordinates it induces the real structure without a deck exchange. A semilinearly fixed uniformizer exists by averaging a scalar multiple with nonzero leading average. The three vector letters and the spin lift have real coefficients in it, and their product of vector letters is a square. The singleton sign change with exchange forces the two limiting planar letters to be signs. These facts justify using real leading coefficients in all the following order comparisons.

Here is a second derivation of the confluence. For \(E_i=\lambda_i+n-i+1/2\) divide each integer sine by \(t-t^{-1}\). This gives \(U_{E_i-1}(T/2)\), \(T=t+t^{-1}\), with expansion
\[
             U_{E_i-1}(1+z/2)
                 =\sum_{j\ge0}\binom{E_i+j}{2j+1}z^j.
\]
The identity follows, for example, from the generating function
\(1/((1-s)^2-zs)\) in \(s\). After extracting the cosine half factors, the remaining denominator is a Vandermonde. At \(n-3\) confluent positive pins the rows are the coefficients for \(0\le j<n-3\). They span the same row space as the odd powers of \(E_i\) through degree \(2n-7\). Put
\[
       b_i=\frac1{E_i\prod_{k\ne i}(E_i^2-E_k^2)}.
\]
By interpolation the three vectors with entries \(b_i\), \((E_i^2-E_1^2)b_i\), and \((E_i^2-E_1^2)(E_i^2-E_2^2)b_i\) kill the pinned rows. Their different largest surviving frequencies give independence. The resulting three integer sines are exactly \(f,g,k\) in the proof up to normalization. Restoring the extracted factors gives its three-row formula, including the power \(n-3\) at each free letter. Strict B spin gives \(\lambda_3\ge n-3+1/2>2\) for odd \(n\ge5\), hence \(E_1-E_3=\lambda_1-\lambda_3+2<\lambda_1\). This verifies the strict comparison of radial orders even at the bottom rank.

The [independent script](tools/check_spin_singleton_alternant.py) compares the full confluent Chebyshev determinant with the reduced barycentric alternant, removing the identical square-root factors on both sides. It tests constant ratios at 20 rational triples across five frequency sets in ranks five, seven and nine, and checks the exact positive-pin orders. It also checks the homogeneous minor and strict derivative signs through 78 odd-order pairs. These calculations passed. The interpolation and positivity arguments apply without any rank bound.

## Audit of cancellations

With a single negative pin, the positive evaluations of \(f,g,k\) after their common division have orders \(4,2,0\). Elimination against the radial row therefore gives the coefficient \(v^2\) times a unit multiplying the \(k\) term. If \(g\) has order \(m\ge3\) at the negative pin, then \(k\) has order \(m-2\). For the two leading monomials \(u^m,u^{m-2}v^2\), cancellation in the first angular derivative at comparable size forces comparable displacement orders and hence a surviving second derivative component of that size. If \(f\) has order one, bounded angular outputs additionally need cancellation against the divergent \(r^{\delta-a}\) term. Applying \(D-a\), \(D=-r\partial_r\), to the outputs removes the first common radial power and keeps that divergent term with nonzero coefficient in the first component only. The scalar and its radial derivatives are negligible at that scale. This contradicts the radial conormal equation. When that extra term is absent bounded outputs instead force the radial column to tend to \(a(h_1,h_2,0)\).

For two negative pins, dividing an odd monomial determinant by \(u^2-v^2\) gives up to sign
\[
           (uv)^{2i+1}\sum_{j=0}^d u^{2j}v^{2d-2j}.
\]
All coefficients in the sum and in the two logarithmic derivatives of the whole expression have one strict sign after extracting the common odd power. In particular the dominant-size tests are uniform even when one displacement is much smaller, or the squares coincide exactly. Higher error terms after factoring out the common odd power cost at least two more total degrees and preserve this estimate under the logarithmic derivatives. The strict derivative sign of the sum under \(u\partial_u-v\partial_v\) for unequal squares follows by pairing \(j\) with \(d-j\).

One potentially delicate subcase has \(g\) of order one and \(f=cg+f_0\) with \(f_0\) of order \(j\ge5\). Then \(c\ne0\) and
\[
                 c k=(1+c(E_1^2-E_2^2))g
                             -(\partial_u^2-E_1^2)f_0 .
\]
Removing the linear multiple leaves exact order \(j-2\) in \(k\). At \(j=3\) one must instead use its actual remainder order, as done in the proof. In particular a zero linear coefficient in \(k\) switches the second radial exponent to \(\Delta\); it does not delete that term.

For two competing radial levels, unequal displacement orders point both leading gradients along the axis of the smaller displacement. Either the bounded gradients would miss a target component or the unbounded cancellation is broken by radial differentiation. For comparable orders and divergent leading gradients, cancellation together with the radial column forces both gradients into the kernel of the limiting planar normal. The strict derivative sign excludes this unless both polynomials depend just on the product. In that case the powers are \(L\propto(UV)^3\), \(M\propto UV\). Cancellation gives \(M=-3L\), so the scalar leading coefficient survives. Its boundedness forces \(6p-a\ge0\). Every contribution below the next two angular degrees remains a function of the product, including radial unit corrections. The radial third minor starts at angular degree four and has multiplier of strictly higher order than the second minor. Thus \(u\partial_u-v\partial_v\) applied to the scalar costs at least \(2p\) beyond \(6p-a\), giving \(Uh_1=Vh_2\). This aligns the target with the same normal kernel, excluded by nonzero support.

In the finite leading-gradient balance, the radial equation is essential even when both angular sizes grow along the chosen plane arc. If their ratio degenerates, the ratio of the dominant derivative components is forced away from cancellation by the unequal positive integers \(d-1,e-1\). If they are comparable, the larger polynomial controls the total size. The smaller controls the normal pairing by subtracting the radial equation. Its growth exponent is \((e-1)/(d-1)=1-\sigma/a\), strictly below the required \(1-1/(2a+b)\). These arguments refer first to the Laurent escape parameter at **fixed** planar target, then to the planar target tending out along the vertex arc. Uniform control of whole Puiseux series as the two parameters move together is unnecessary.

I therefore find the final singleton exclusion consistent through the coincident-pin, highly unequal displacement and equal-product cases. The sign conclusion for a meridian uses the generic weights \(e-1\) on divisorial critical inverses. It is separate from any claim of uniqueness of a critical packet.

