# Every irreducible character of \(SL_2\)

Let \(V_n=\operatorname{Sym}^n(\mathbb C^2)\), \(n\ge1\), and write \(z,z^{-1}\) for the diagonal eigenvalues. On the ordered Cartan the Springer–Cayley map is a nonzero scalar times
\[
 F_n(z)=\sum_{j=0}^n (n-2j)z^{n-2j}.
\]
The multiplier for the diagonal coordinate is \(3/[n(n+1)(n+2)]\). This is explicit in [Kostant–Michor, §6.1](https://arxiv.org/pdf/math/0109066), and follows from the [weight formula](https://arxiv.org/abs/1701.01538). We compute geometric generic monodromy over \(\mathbb C\). The result below is a deduction here. Priority is unverified.

## Theorem

Write \(B_n^{\rm perm}=(\mathbb Z/2)^n\rtimes S_n\) for all permutations of \(n\) pairs and all independent flips, and \(D_n^{\rm perm}\) for its even-total-flip subgroup. Use these definitions even in low degree. The full degree is \(2n\).

| Highest weight | Effective ordered group | Full ordered group | Full group on quotient and Lie bases | Pairing of full points |
|---|---|---|---|---|
| \(n\) odd | \(B_n^{\rm perm}\) on \(2n\) points | \(B_n^{\rm perm}\) | \(B_n^{\rm perm}\) | \(z\mapsto-1/z\) |
| \(n\) even | \(S_n\) on \(n\) points | \(D_n^{\rm perm}\) | \(B_n^{\rm perm}\) | \(z\mapsto-z\) |

For even \(n\) the effective quotient and Lie groups are also \(S_n\). Thus both parities have the same full unmarked permutation description. For odd \(n\) the pairs survive passage to the effective torus. For even \(n\) they disappear there.

## All finite critical values

Put \(N=n+1,\ L=N^2-1\), and
\[
 f(\theta)=\frac{\sin N\theta}{\sin\theta},\qquad y=f'.
\]
On the unit circle \(F_n(e^{i\theta})=y/i\). On \((0,\pi)\), \(f\) has \(n\) simple zeros. Its derivative has at least \(n-1\) interior zeros and vanishes at both endpoints by the finite cosine expansion. Thus \(y'\) has at least \(n\) interior zeros. It is a cosine polynomial of exact degree \(n\), hence a degree \(n\) polynomial in \(\cos\theta\). All these zeros are simple and there are no others there. Also \(y\) is \(\sin\theta\) times a degree \(n-1\) polynomial in \(\cos\theta\), so all the interior zeros counted for it are simple. Each critical point is the unique extremum in a lobe of \(y\) and satisfies \(y y''<0\). Reflection around zero gives all \(2n\) critical points of \(F_n\) in \(\mathbb C^\times\), exhausting the degree after clearing its logarithmic derivative. The maps are finite over the affine line since both ends have poles.

We need to rule out accidental coincidences of critical values. Differentiating the elementary identity \(f''+2\cot\theta\,f'+L f=0\) gives
\[
 y''+2\cot\theta\,y'+q y=0,\qquad q=L-2\csc^2\theta .
\]
At each extremum \(q>0\). From the first extremum to \(\pi/2\), \(q\) stays positive. The function \(E=y^2+(y')^2/q\) satisfies
\[
 E'=-\frac{4q\cot\theta+q'}{q^2}(y')^2.
\]
It decreases strictly between any two successive extrema in the left half, including an endpoint at the midpoint. Hence their absolute values strictly decrease. This is the elementary Sonin energy argument, included here in full.

An independent calculation dispenses with integration. At an extremum \(L f=-2\cot\theta\,y\). Substitute this in \(\sin N\theta=f\sin\theta\) and its derivative, square and add. For \(u=\sin^2\theta\) one obtains
\[
 \frac{1}{y^2}=\frac{L^2u-4+4/u}{N^2L^2}.
\]
Since \(q>0\) gives \(u>2/L\), the right side is strictly increasing in \(u\). This checks exactly the separation needed. Finally \(y(\pi-\theta)=(-1)^{n+1}y(\theta)\), and \(y(-\theta)=-y(\theta)\). These symmetries account for all coincidences.

## Even case

Set \(u=z^2\), the effective coordinate. The effective Laurent polynomial has opposite leading and trailing coefficients with exponents \(\pm n/2\). The \(n\) critical points represented by \(0<\theta<\pi\) have distinct critical values. Each finite meridian is a single swap. The source is irreducible and the punctured affine line has these meridians as generators, giving \(S_n\).

The product of all \(u\)-roots is \(-1\) by the two extreme coefficients. Choosing one square root per label gives product \(i\) or \(-i\), constant along marked loops. Thus only even total flips are allowed. The [lifting theorem](POSITIVE_CHARACTER_LIFT_THEOREM.md) gives all such flips because this is a symmetric positive character, with only single ordinary folds and no escape. One can see it directly. The lifted meridians are exchanges with opposite phases supported on their two blocks. Relabel along a spanning tree to obtain plain permutations. Some exchange has nonzero phase since otherwise the full cover would be disconnected. Its product with the plain swap flips both blocks. Conjugates generate all even flips.

The Weyl identification inverts \(z\). Along a path ending at the negative of the starting target the product of chosen lifts stays fixed until Weyl return, when \(i\) and \(-i\) are interchanged. Such paths exist on the connected free marked open. This adds odd flips and respects the pairing. The full quotient group follows.

## Odd case

The effective kernel is trivial. The map is invariant under \(z\mapsto-1/z\), so \(F_n=P_n(w)\) for \(w=z-z^{-1}\) and a polynomial of degree \(n\). Indeed \(z^j-z^{-j}\) for odd \(j\) is an odd polynomial in \(w\) with leading coefficient one, by the two-step recurrence multiplying by \(w^2+2\). The quadratic map to \(w\) has two simple branch points \(z=\pm i\), with \(w=\pm2i\). These are critical points of \(F_n\) by symmetry. Their images are nonzero opposites. Each is distinct from all remaining critical values by the preceding separation. Simplicity of the total derivative zeros implies \(P_n'\) does not vanish at either of these two values of \(w\).

The remaining \(2n-2\) critical points pair under the involution and give \(n-1\) simple critical points of \(P_n\) with distinct values. Therefore the permutation quotient on the \(n\) pairs is \(S_n\), including the trivial case \(n=1\). A meridian at \(P_n(2i)\) flips just one pair. Its conjugates generate every flip. The Weyl involution commutes with the pairing and hence the unmarked group stays the same.

For both parities the full Lie map has the quotient group by the regular semisimple pullback argument in the [adjoint proof map](EXCEPTIONAL_ADJOINT_MONODROMY.md). This argument needs equivariance and a generically étale torus map, both available here. It makes no assertion about special group fibers.

## Finite checks

The [exact discriminant check](tools/check_a1_irreducible_monodromy.py) constructs the character by a tensor recursion and checks the finite critical multiplicities and distinct images by polynomial gcd over the rationals. It tests the proof, which applies to arbitrary \(n\).
