# Distinct strictly dominant E8 weights have distinct branches

## Theorem

Let \(G\) be simple simply connected of type E8 over \(\mathbb C\). For each irreducible highest weight \(\lambda\) with eight strictly positive Dynkin labels let \(B_\lambda\) be the unique nonconical branch divisor in the Cartan target of its trace-normalized Springer–Cayley map. If
\[
                           B_\mu=c B_\lambda,\qquad c>0 ,
\]
then **\(\mu=\lambda\) and \(c=1\)**.

Consequently for every finite list of distinct such weights the geometric inverse permutation group over the same target is
\[
                             \prod_{\lambda} S_{N_\lambda},
\]
where \(N_\lambda\) is the generic degree of the corresponding map. This holds over the ordered Cartan, its simultaneous Weyl quotient, and the Lie algebra. In particular there is no dominance-order condition on the list.

This is a project deduction and should be read with its dependencies below. In particular the multiscale argument at a possible high-order edge zero is a new step in these notes and merits scrutiny. No priority claim or external verification is intended.

## How the proof fits together

The [trace projection](https://arxiv.org/abs/math/0109066) has the [explicit weight formula](https://arxiv.org/abs/1701.01538). Up to the stated positive scale, the ordered map is the logarithmic gradient of the irreducible torus character. The [simply laced determinant result](ADE_REGULAR_DETERMINANT.md) and a vertex fold give the unique nonconical branch, generically with ordinary folds above it. The [individual E8 argument](E8_REGULAR_SYMMETRIC.md) proves that their number is odd. Escape in the affine target is [conical](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Once the displayed branch distinction is proved, a meridian of each nonconical branch gives its own odd permutation while leaving the other lists unchanged. One may simultaneously avoid every other ramification and escape divisor at its general point. The [joint lower bound](REGULAR_LIFT_AND_SIGN.md) supplies the product of the alternating groups. E8 has no central lifts or paired identifications. This proves the consequence, with transfer to the other bases as in that lower bound.

Here are the geometric argument and a reading order for the detailed lemmas.

### 1. A corner of a fixed plane

Assume branch equality and absorb the scale. Use the plane fixed by even sign changes in D6, as in the [plane proof](E8_D7_EDGE_SESSION.md). The full fixed torus is connected. The projected simple roots at nodes one and eight are \(\beta=(e_8-e_7)/2\) and \(\gamma=e_7\). Each projected highest weight has form \(a\beta+b\gamma\), with integral \(a>b>a/2>0\). Its polygon has the eight signed permutations as vertices. In the comparison take \(\lambda\) with larger or equal \(A=a+b\).

Use its real plane fold approaching that vertex along a parameter \(\epsilon\) as constructed in the plane proof. Its leading target line is the vertex direction, with pole order \(A\), departing projectively to first order. Its normal pairs with the target to pole order \(A-1\). This is an actual eight-dimensional ordinary fold by the transverse D6 covariance and the nonzero third derivative on the plane kernel. Select its smooth local image sheet.

By [odd specialization](E8_HARMONIC_BOUNDARY.md) for the second representation over that sheet there is a real Puiseux competitor in the fixed plane. Use the real ground field for the positive homothety statement. For rational scales there is also an odd-number-field version. The point comes from a generic match on the specified sheet. Thus the sheet equation pulled back by the competing map vanishes with its derivatives along a divisor through that point after étale localization. It has a square factor there. This stronger statement is essential. A match merely of a special target and a kernel direction would be insufficient later.

In a competitor chamber of the projected B2 use the two inverse root letters. By the height argument of the plane proof, their orders paired with the competitor's exponents give at least \(A\). Equality forces both orders one, equal sums, and then equal ordered exponents by direction. A possible opposite vertex has the wrong sign. For strict inequality one must be on an edge, at a singular zero of its leading one-letter coefficient. The limiting angular letter is real negative. Neither component of the leading target vanishes in the orthogonal radial and angular frame.

### 2. The two kinds of edge cannot occur

* At growth on node one the edge Levi is D7. The [plane proof](E8_D7_EDGE_SESSION.md) excludes all its negative angular zeros by divided differences, root signs and transverse curvature. Alternatively the regular-drift argument in the next paragraph works throughout this edge. The only nontrivial angular root exponents in D7 are \(1,-1\). Thus there are no additional vanishing root denominators at a negative letter, and the varying log Weyl denominator is a positive multiple in the logarithm of \(\log\cosh(v/2)\) for angular letter \(-e^v\). Its second derivative never vanishes. The transverse subgroup and branch coefficient in that argument are the same. Either proof suffices.
* At growth on node eight the edge Levi is E7. Its angular cocharacter is the highest root. At angular letter \(-1\) the [parity calculation](E8_E7_PIN.md) gives orders \(0,6,32\) for arbitrary labels. At order 32 the first deformed term of order six matters. Centering at a nearby root of the angular second derivative excludes the required projective variation. At any other negative letter the residual radial differential equation has regular coefficients away from the fixed D6 roots. The only potential zero of the relevant drift derivative satisfies \(y+y^{-1}=-17/8\). The same note rules out even a character zero there by an 11-adic unit calculation. For rational scales odd-degree specialization independently excludes that quadratic residue.

For clarity, here is the extra argument used at the regular E7 edge points. Read [scaling at the competitor](E8_SCALE_SESSION.md) and [the analytic and algebraic lemmas](E8_HARMONIC_BOUNDARY.md) together.

The selected fold image has a first transverse coefficient \(g\) which is a positive power of the [weight-polytope expression](E6_JOINT_BRANCH.md), up to fixed scale and a linear change of argument. It has a unique minimum at zero, a positive Hessian there and divergence on the entire boundary of a bounded polytope. These facts use positive real logarithms for the **retained character**, even though the competing angular letter is negative.

The pulled-back image equation has a nonzero angular quadratic coefficient in normalized variables. This follows by differentiating the radial character equation, using the nonzero drift derivative and the [rank-one curvature identity](E8_D7_EDGE_SESSION.md). No invertibility of the competing transverse Hessian is imposed. At the radius where the normalized competing gradient first varies at order one, and at certain smaller radii, the same radial equation forces harmonic leading polynomials. Here the transverse operator is the compact Lie algebra Laplacian on D6-invariants. A leading nonzero harmonic term cannot contain a square by sphere orthogonality. Thus the leading gradient variation is purely transverse and is the gradient of an invariant harmonic polynomial \(H\).

The remaining comparison would make \(g(\nabla H)\) a polynomial, a critical value of a polynomial in the angular displacement with harmonic leading coefficient, or the difference between a harmonic polynomial and a function with a sign-changing repeated divisor. The first two alternatives contradict boundary divergence and the ball mean inequality. The third requires more care. Follow **one** square divisor through finitely many changes of lowest terms from a smaller radius where the angular quadratic derivative is visible. At an intermediate transition the divisor either divides an angular derivative that is harmonic, or its square divides a harmonic polynomial minus the squared norm of a harmonic gradient, up to scale. In either case its top term changes sign, in the second case using the sign carried by its lowest term and the Hopf boundary lemma. This gives the required sign change at the final radius even if the remaining equation is independent of the angular variable.

The [vertical obstruction](E8_HARMONIC_BOUNDARY.md#the-vertical-obstruction) excludes that last alternative. In brief a sign-changing analytic repeated divisor supplies a separating boundary on which the two functions and their derivatives agree. One of the two open sides has density zero at infinity. Every affine lower support of \(g\) lifts after composition to an affine function of the full harmonic gradient on the compact algebra. The ball mean inequality transports each boundary comparison throughout the thin side. Near zero these supports recover \(g\) itself. The resulting superharmonic comparison contradicts equality of normal derivatives by Hopf. This finishes the edge exclusions. There is no assumption that arbitrary high-order character zeros have been classified.

### 3. Recover all eight labels

Only the matching vertex remains. Its competitor is an ordinary fold by the same strict-dominance calculation. The image germs agree because the comparison was made over that sheet. This holds over the vertex series field, so the corner expansions of the two critical graphs coincide as well. For precision one can parametrize them by the same projective departure \(w\) and transverse ratios \(\xi\) as in the [scaling proof](E8_SCALE_SESSION.md). Their radial output times \(w^A\) extends analytically to \(w=0\). The common center has \(\xi=0\) and \(w(\epsilon)\) of order one. Equality of the germs makes each \(\xi\)-Taylor coefficient of the difference vanish at \(w(\epsilon)\), hence identically as a power series in \(w\).

Apply [transverse reconstruction](E6_JOINT_BRANCH.md). The limit coefficient is a retained D6 character times positive powers of two fixed root orbit sums, evaluated at its own inverse real log gradient, with the known plane exponents and a scale. It diverges on every boundary point of the retained weight polytope. Two equal analytic germs of that form have the same polytope, by continuation on the common convex interior and comparison along rays from zero. The dominant vertex gives the six retained labels. Together with the two plane exponents they recover the full weight. The remaining scale comparison is then immediate.

The distinction of branches and the resulting independence do not assert that a generic branch value has a unique critical inverse. Oddness was used at the beginning. Nothing in this argument counts the remaining, potentially nonfixed, complex critical points.

