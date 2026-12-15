# A local formula for all odd E6 stretches using nearby Euler numbers

The [one-orbit reduction](STRETCH_UNIFORM_CONGRUENCE.md) and the [fixed torus argument in §1](E6_ODD_STRETCH.md) leave one comparison at a single powered point \(p\). Here we give a further simplification. In particular it lets us stratify **locally** while computing the remaining correction, including for germs which vanish identically along the radial axis. The statement and its uses in this project are deductions. We use standard proper pushforward, nearby cycles and their constructible-function calculus, as in [Maxim–Schürmann, §§3–4](https://people.math.wisc.edu/~lmaxim/handbook.pdf) and [Schürmann, nearby cycles and characteristic classes](https://doi.org/10.4171/118-1/11), in addition to the earlier inputs. We include the local monomial calculation.

## The test

Use the notation of the odd stretch calculation. In particular \(m\) is odd and divisible by three, and the powered parameters near \(p\) are \(T,A,B,C\), with \(T\) radial. The normalized seed residual is \(f\) and the scalar order is given by the product of \(T^{-H}f\) and the relevant angular factors, with \(H>0\) rational. Assume \(f(0,A,B,C)\) is nonzero generically on each of the **three separate angular coordinate axes**. This holds in the applications below. The test is used once for each of the two inputs, the given weight and its dual.

For \(S\subseteq\{A,B,C\}\) set all angular parameters outside \(S\) to zero. Use \(b_i\in\{0,l_i\}\) for \(i\in S\), with \((l_A,l_B,l_C)=(3,1,1)\). Write \(\sigma(b)=(-1)^{\#\{i:b_i>0\}}\). Let \(D\) be a positive integer with \(DH\) integral. On the restricted open
\[
                         V=\{T\ne0,\ A_i\ne0\ (i\in S)\}
\]
take the graph of
\[
                  R=\left(T^{-H}f\prod_{i\in S}A_i^{b_i}\right)^D
\]
and its closure in the local product with the projective line. Set
\[
      N(S,b)=\int_{\text{over }p,\ R\ne\infty}
                       \psi_T(\mathbf1_{\mathrm{graph}|V})\,d\chi_c,
             \qquad
      J(f,H)=\sum_S\sum_b\sigma(b)N(S,b).                       \tag{1}
\]
The indicator is extended by zero to the closed graph. Use unshifted nearby cycles, so a smooth open family through the point has nearby value one. For \(S=\varnothing\) the answer is simply one if the radial order of \(f(T,0,0,0)\) is at least \(H\), including an identically zero restriction, and zero otherwise.

Then
\[
       E_\lambda(-\omega_1)-E_\lambda(+\omega_1)
                   \equiv -J(f,H)+J(f^*,H^*)\pmod3.           \tag{2}
\]
Stars denote the dual calculation. A unit residual gives \(J=0\). One can use arbitrary local stratifications and proper models in computing the \(N\)'s with the usual additivity, **only after** the removal of mixed terms explained below.

## Proof

### A rule for (1)

Take a smooth open piece of the graph with a proper local model, unchanged over that piece, having a simple normal crossings boundary. Assume the scalar extends to the projective line. In (1) integrate the sum for each piece by additivity. For the given piece, each open boundary divisor \(E^\circ\) above \(p\) with
\[
                  v_E=\operatorname{ord}_E T>0,\qquad
                  W_E=D^{-1}\operatorname{ord}_E R\ge0
\]
contributes \(v_E\chi_c(E^\circ)\), restricting to the part over \(p\) as needed. An identically zero scalar always passes the inequality. No other strata contribute.

In fact push forward the indicator of the open piece from the model, commuting proper pushforward with nearby cycles and taking stalk Euler characteristics. On the model write \(T\) near the boundary as a monomial times a unit, with nonnegative orders. Absorb a root of the unit in one coordinate of positive order. At a single boundary divisor the nearby Euler number is its order, by the one-variable power map. At a crossing with two or more positive orders the monomial Milnor fiber has a circle factor up to homotopy and Euler number zero. This follows by separating absolute values, which range in a contractible logarithmic slice in a small polydisc, and the angle equation. If an extra zero-order axis is present, extension by zero on that axis also gives zero, by subtracting its identical nearby Euler contribution. This proves the rule. The scalar cut only selects the open strata with finite value. In particular the rule is unchanged by changing \(D\) or multiplying by units, as also follows directly after common resolution.

One may compute this rule before sign subdivision for the scalar if all the order functions are already monomial times units but their signs can clash at a corner. Indeed sign subdivision and regularization add only open divisors with positive-dimensional torus fibers over the old open strata of depth greater than one, of Euler zero. Old divisors retain their original open parts. This assertion concerns (1), which has **no** generic scalar level removed.

### Why the mixed terms disappear in the comparison

Start with the fixed resolution computation in the odd stretch proof. Its localization at \(p\) uses a model prescribed around the all-tied-equality points. Near \(p\) instead take the ordinary pieces for exact angular equations and split further by the residual zero set. Use resolution preserving the simple normal crossings locus. We can leave the model unchanged generically along each punctured coordinate axis in \(T=0\). Indeed there the residual is a unit and the local boundary is coordinate. These generic points require no modification by the angular arrangement step, either.

At fixed \(S\), if a positive lift bit occurs outside \(S\), the scalar is identically zero. Its total contribution is independent of the residual. By the rule above without a scalar cut it is just the nearby Euler number of the punctured angular product, zero for nonempty \(S\) and one otherwise. This also justifies recombining any residual splits in this case.

For the remaining bits, the angular lift counts modulo three are exactly \(\sigma(b)\). In powered units the open-divisor terms are precisely the ones just computed. This includes pieces with scalar identically zero. As detailed in the odd stretch proof, the radial root choice count has already canceled the radial denominator. No other lift factor is needed.

We must also account for mixed terms in the actual order calculation. On the nonzero piece in the smooth model take the signs \(P_i=\mathbf1_{W_i<0}\) on its boundary divisors. For each unordered open pair above \(p\) the mixed term, before the common outer sign, is
\[
           (P_i-P_j)(W_i v_j-W_j v_i)
                            \chi_c((E_i\cap E_j)^\circ).       \tag{3}
\]
The open strata here lie wholly over \(p\) if they contribute there, since the orders and zero coordinate sets are constant. Indeed locally \(T,A_i\) are boundary monomials times units. Use the [all-level rule](STRETCH_ALL_LEVELS.md), which includes \(W=0\) on the nonpolar side.

For a divisor mapping to \(p\), set its bit to **zero in (3) only**. This preserves the sum by the [log adjunction argument](NEWTON_PIN_FORMULA.md). To recall the proof, for fixed \(i\) the determinant coefficients form a rationally principal divisor near \(E_i\), using powers of \(T,R\), with zero coefficient on \(E_i\). Restrict it to this proper divisor and pair with the dimension-one log tangent Chern class. Log adjunction gives precisely the sum of the determinant coefficients times the open pair Euler numbers, so that sum vanishes. For a point no pair occurs. This step can be taken on a single common log resolution for every bit choice, before scalar sign subdivision.

All other surviving polar bits must have \(v_i>0\). For a divisor whose image has at least two angular parameters generically nonzero, its polar bit is independent of the two corresponding lift bits. The determinant in (3) is affine in the lift bits. Thus terms multiplied by this polar bit sum to zero under the alternating sum in (1). Use the neighborhood of \(p\) to read the generic orders. A divisor with just one angular parameter generically nonzero would have image along a punctured axis. By the unmodified generic model there it can occur only when \(|S|=1\). In that case the only remaining polar bit is the strict radial divisor, of order \(v=1\). Indeed it has scalar order \(-H\) generically. Its entire pair contribution is
\[
                    -\operatorname{ord}_{A_i=0} f(0,A_i)-b_i .
\]
To see this restrict to the strict radial curve. It maps isomorphically to the original curve near the point by properness and smoothness downstairs. The other order in the determinant is the order on this curve of \(T^H R^{1/D}\), interpreted after clearing denominators. The sum over crossings is the order at the point by local monomial coordinates. Its alternating sum is the same for both inputs. With no free variables there is no pair. This proves that (3) makes no difference in (2).

Finally the outer sign is \((-1)^3\) on the rank-four fixed torus. All other contributions have canceled by the global comparison, proving (2). For a unit, the coordinate model in (1) immediately gives zero.

## A relative binomial rule

The following convenient rule applies to a local expression
\[
                          f=F+T^d G,\qquad d>0 .                \tag{4}
\]
The two functions may themselves vary with \(T\). Use this only for \(S\ne\varnothing\). Since the sum over labels is alternating, pieces where \(f=0\) identically give zero together. We can compute using just the open with \(f\ne0\).

Suppose the angular variables have been modified over the radial line, with isomorphism over the punctured angular product near the fiber in question. Work over any specified constructible parts of the preimage of \(p\). Assume the arrangement of the angular axes, \(F\) and \(G\) is **relatively simple normal crossings there**, allowing multiplicities. This means locally we have parameters \(T,z_1,\ldots\) with \(F,G\) and all angular parameters monomials in the \(z\)'s times units. Exclude separate corners if an additional calculation is needed there. Assume also that on pieces with just one of \(F,G\) identically zero in the punctured angular product, the induced boundary at the special fiber has no open radial divisor over \(p\) on the included parts. A sufficient condition in the relative charts is that the closure of each such piece reaches the included points above \(p\) only where an angular boundary parameter vanishes transversely to \(T\). This holds in the applications.

Use the open angular divisors \(D_i^\circ\) of that arrangement **at \(T=0\)** whose angular parameters in \(S\) all vanish there. Restrict to the included parts. Let
\[
       P_i=\operatorname{ord}_{D_i}F,\quad
       Q_i=\operatorname{ord}_{D_i}G,\quad
       a_{ij}=\operatorname{ord}_{D_i}A_j,\quad
       n_i=P_i-Q_i .
\]
Here orders use the relative divisors, with open Euler weights on their \(T=0\) sections. Only \(n_i>0\) matters. Add, before alternating and before the outer sign,
\[
              -n_i\chi_c(D_i^\circ)\,
               \mathbf1_{\,H n_i\le d(P_i+\sum_j b_j a_{ij})}.
                                                               \tag{5}
\]

For the proof use the local additivity just established. Stratify also by \(F,G\). If exactly one vanishes, the other term is monomial. The hypothesis then gives zero. For the complement, subdivide the order cones at the tie of the two monomials. Resolve torically. Over any open stratum where \(T\) and \(j\ge1\) angular boundary coordinates vanish, the open exceptional divisors have torus fibers of dimension \(j\). Off the tie no residual zeros are removed there. At a tie, after extracting the monomial of minimum order, the residual on the fiber vanishes on a single character level. Its character is nontrivial because the difference vector has nonzero \(T\)-entry \(d\) and annihilates the ray. This is smooth transverse to the stratum, so the model has the required crossings near it, also on higher-dimensional cones in the tie locus. All such complements have Euler zero for \(j>1\). For \(j=1\) a tie occurs precisely when \(n_i>0\). Write \(g=\gcd(n_i,d)\). The primitive ray has orders \((n_i,d)/g\) on \(T,z_i\), and the character level removes \(g\) points from the one-torus. Thus the Euler weight times the radial order is \(-n_i\). The actual scalar order there is nonnegative exactly in the indicated range. This proves (5). The same reasoning applies if the functions have local unit gauges, since only the orders and the transverse character levels were used.

For a product already relatively monomial times a unit, every nonempty \(S\) gives zero in the alternating sum if its angular boundaries are relative normal crossings and removing any auxiliary cuts gives the same condition as above. Indeed the radial section over \(p\) is then never open in the boundary. This is useful for comparing a family of angular singularities that persists throughout the radial parameter.
