# Generic regular fibers for products of \(A_2\) factors in exceptional type

**Theorem.** Let \(G\) be simply connected of type \(E_6,E_7,E_8\). For every proper Levi \(K\) of derived type \(A_2^t,\ t\ge2\), one has \(t=2\). Over a dense open subset of the centralizer-exact central targets, the actual regular-source fiber of the adjoint Springer–Cayley map is nonempty, smooth and pure of dimension twelve. Its excess is zero. In particular there is no family of distinct regular \(K\)-orbits over such a target. A single restricted character and the same two-variable quadratic calculation give all three conclusions. This theorem concerns the project's stratified fiber question for the adjoint map constructed by [Kostant and Michor](https://arxiv.org/abs/math/0109066).

## The root branching common to the three groups

Take the two \(SL_3\) factors on Bourbaki nodes \(13,56\). Write \(x,y\) and \(u,v\) for their defining and dual fundamental characters. On an independent auxiliary \(SL_3\) torus let \(a,b\) be its defining and dual traces. Give \(p,q\) and the extra term \(K_0\) the following meanings:

| Group | \(p,q\) | \(K_0\) | Central rank \(s\) |
|---|---|---|---:|
| \(E_6\) | \(0,0\) | \(0\) | 2 |
| \(E_7\) | \(z,z^{-1}\) on a one-dimensional torus | \(1\) | 3 |
| \(E_8\) | defining and dual traces on a second \(SL_3\) torus | \(pq-1\) | 4 |

On a finite torus isogeny, and up to simultaneous choices of dual conventions, the full adjoint character is
\[
\Phi=xy+uv+ab-3+a x u+b y v+
p(xv+ub+ya)+q(yu+va+xb)+K_0.                              \tag{1}
\]
The first terms are the three adjoints and the two triple tensors in \(E_6\). The next six tensors are supplied by the \(27\) and its dual. The complement adds a central singlet for \(E_7\) or the fourth adjoint for \(E_8\). In particular the \(E_8\) central-only term contributes to the target derivatives even though it does not affect the relative critical equations.

Here are reproducible checks on both the character and the embeddings. In simple-root coordinates take the positive roots orthogonal to nodes \(13,56\). Their positive indecomposable roots give an auxiliary \(A_2\) in all three cases and a second \(A_2\) in \(E_8\). For \(E_7\) the extra charge is the coefficient of the omitted terminal simple root \(\alpha_7\). Pair all roots with the simple coroots of these subsystems, append this charge when needed, and add \(\operatorname{rank}G\) zero weights. The resulting multisets agree exactly with expansion of (1) on the full-rank torus. The pairings provide independent characters over the rationals, so any integral change of lattice here introduces only a finite étale isogeny. The [checker](tools/audit_a2_product_exceptional.py) verifies each individual weight, including multiplicity.

The standard subsets of type \(A_2^t\) are precisely the induced matchings of size \(t\) in the diagrams. The following list exhausts \(t\ge2\). The words are paths of standard parabolic opposition moves starting at \(1356\). A letter \(j\) applies opposition in the subsystem on the *current* nodes together with \(j\). The Weyl element \(w_{I\cup j}w_I\) conjugates the current simple system to the one indicated. This is a Weyl conjugacy of the embedded root data.

| Group | Standard subsets and respective words |
|---|---|
| \(E_6\) | \(1356\) (empty word) |
| \(E_7\) | \(1356\) (empty), \(1367\) (7), \(2467\) (742), \(3467\) (74) |
| \(E_8\) | the preceding four, \(1378\) (78), \(2478\) (7428), \(3478\) (748), \(4578\) (7485) |

The calculation checks every subset and constructs each opposition on simple roots by ordinary reflections. In particular there is no pure \(A_2^3\) *Levi* here. The full-rank \(A_2^3\) subsystem used for (1) plays a different role.

## The quadratic and its rank-drop locus

Differentiating in \(x,y\) eliminates them with a unit coefficient everywhere. The remaining relative potential in \(U=(u,v)^t\) has the exact form
\[
 R=\tfrac12 U^tHU+L^t U+Q,\quad
 H=\begin{pmatrix}-2aq&1-ab-pq\\1-ab-pq&-2pb\end{pmatrix},
\quad L=\binom{(p-q^2)b-pa^2}{(q-p^2)a-qb^2},\quad
 Q=ab(1-pq)-3+K_0.
\]
Its derived equations are \(HU+L=0\), and the central equations are the actual logarithmic torus derivatives of \(R\). The derivatives on an \(SL_3\) torus act on both of its traces. The finite quotient by its Weyl group is allowed for bounding the dimension of a source locus: a prescribed locus in trace space has the same dimension on the finite torus cover. One must still compute target derivatives on the torus itself.

Put \(D=4abpq-(1-ab-pq)^2=\det H\). If \(D\ne0\) there is a unique \(U\), and the target is the logarithmic gradient of \(Q-L^t\operatorname{adj}(H)L/(2D)\). We prove next that every \(D=0\) locus has nondense target image.

* In \(E_6\) the residual is \((1-ab)uv+ab-3\). The whole rank-drop locus has \(ab=1\), with both \(u,v\) arbitrary. If \(t_1t_2t_3=1\) on the auxiliary \(SL_3\) torus,
  \[
  ab-1=(t_1+t_2)(t_1+t_3)(t_2+t_3)/(t_1t_2t_3).
  \]
  Its target gradient there is \((1-uv)D_{\log}(ab)\). On each translated subtorus \(t_i/t_j=-1\) this covector is proportional to \(d\log(t_i/t_j)\); at intersections it vanishes. The image lies in a finite union of lines in a two-dimensional target.
* In \(E_7\), \(D=ab(4-ab)\). Rank-one compatibility \(\operatorname{rank}[H\mid L]=1\) excludes a dense open on each divisor \(a=0,b=0,ab=4\). Respectively \((a,b,p)=(0,1,2),(1,0,2),(1,4,1)\) are incompatible, checked by the augmented minors with \(q=p^{-1}\). Each divisor is irreducible in the affine trace variables and \(p^{\pm1}\). The finite trace map preserves the dimension bound on their consistent subsets. Thus the rank-one source locus has dimension at most \((s-2)+1<s\). At rank zero \(a=b=0\); \(L=0\) and \(R=-2\) for all \(p,u,v\). The \(p\)-target coordinate vanishes identically. This excludes the whole rank-zero source locus even though its dimension is \(s\).
* In \(E_8\), the rank-drop polynomial is irreducible in \(\mathbb C[a,b,p,q]\). As a quadratic in \(ab\), its discriminant is \(16pq\). This is nonsquare in \(\mathbb C(b,p,q)\); the resulting polynomial in \(a\) is primitive over \(\mathbb C[b,p,q]\). At \(a=p=q=1,b=4\) the augmented matrix is inconsistent. Thus, again, the compatible rank-one source has dimension at most \(s-1\) including its free coordinate. Rank zero requires \(aq=pb=0\) and \(ab+pq=1\). This leaves exactly \(a=b=0,\ pq=1\), or \(p=q=0,\ ab=1\). Both have base dimension one. Even both free coordinates together give dimension at most three.

These estimates include every rank intersection and every ramified trace point. Removing the closed target images of the unwanted strata excludes the underlying loci and any scheme structure supported there from the resulting actual fibers.

## Generic occurrence and passage to the group

Use the identity of the central torus as a witness on \(D\ne0\), and let \(\Psi=Q-L^t\operatorname{adj}(H)L/(2D)\). At the identity the first log derivatives of each \(SL_3\) trace vanish. Its Hessian in independent log eigenvalue coordinates is \(J=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\) for both traces. Consequently the corresponding block of the Hessian of \(\Psi\) is \((\Psi_a+\Psi_b)J\). Distinct torus blocks have no mixed derivatives here. Differentiation of the displayed formula gives

| Group | \(D\) | First \(SL_3\) Hessian coefficient | Remaining Hessian |
|---|---:|---:|---|
| \(E_6\) | \(-64\) | \(6\) | — |
| \(E_7\) | \(-45\) | \(108/25\) | \(54/5\) in \(\log z\) |
| \(E_8\) | \(35\) | \(-300/49\) | \((-300/49)J\) |

The nonsingular Hessian proves dominance. The source on this chart is an open subset of a torus of dimension \(s\). It is irreducible and smooth. The closed Hessian-degenerate subset has dimension at most \(s-1\), so its target image is nondense. Removing its image closure as well as the preceding boundary images, and intersecting the dense open contained in the dominant image, gives nonempty smooth zero-dimensional *scheme* fibers in quotient coordinates. This uses the actual Jacobian and the étale locus in characteristic zero. The identity was used only to establish dominance; its own target may have a larger centralizer.

Finally restrict to \(Z_G(h)=K\). Equivariance places the actual group fiber inside \(K\) scheme-theoretically. The regular Levi quotient is smooth and surjective with relative dimension \(\dim K-\operatorname{rank}G=12\), and its fibers are regular conjugacy classes, including those with nonsemisimple representatives. All these lifts of the quotient equations are \(G\)-regular on the centralizer-exact stratum. Finite central étale descent preserves local dimension and smoothness. These project deductions transfer the explicitly determined quotient fibers to the group. [Actual regular quotient presentation](GENERAL_CAYLEY_FIBER_CRITICAL.md)

The [root and quadratic audit](tools/audit_a2_product_exceptional.py) checks the full joint weights, every standard subset, exact Weyl paths, the identities after elimination, failed augmented minors, and the rational Hessian values. Genericity and the scheme and group arguments above are additional proof obligations. These are internal deductions and checks. Literature priority has not been established.
