# Reflection inertia and actual group points over a generic Lie discriminant

Let \(G\) be simple and simply connected over \(\mathbb C\), \(\theta=\theta_{\rm Ad}\), and \(D\) the generic degree on \(G\). Let \(h\) be generic on a single root hyperplane of its Cartan, with vanishing roots \(\pm\alpha\). Write \(e_\alpha\) for a nonzero root vector. The conjugacy class of \(h+e_\alpha\) is the dense regular orbit in this adjoint-quotient fiber.

**Reflection rule.** If the labeled torus cover is finite étale near \(h\), let \(f\) be the number of inverse torus points fixed by \(s_\alpha\). A meridian about the corresponding Weyl discriminant on the **unlabeled** base fixes \(f\) sheets and interchanges the other \(D-f\) in pairs. The actual group fiber over \(h+e_\alpha\) has exactly \(f\) reduced points. The finite normalization over that target has \((D+f)/2\) geometric points. Thus its \((D-f)/2\) ramified points are precisely the branches whose two sheets escape the group. These are generic wall statements over a regular Jordan target.

Indeed the marked base is a double cover locally in the normal direction. Its involution acts on the finite étale torus fiber by \(s_\alpha\). Taking the simultaneous quotient gives one unramified point per fixed sheet and a point of index two per pair. This local calculation also holds for the full Lie normalization above the regular Jordan orbit: the adjoint quotient of the Lie algebra is smooth at a regular element, and on the dense regular semisimple locus its pullback of the simultaneous Weyl quotient is the group cover. Normality is preserved by smooth base change.

The [Jordan-fiber criterion](JORDAN_FIBERS_OVER_ETALE_TORUS_POINTS.md) identifies the actual inverse points with the torus solutions satisfying \(\alpha(t)=1\). Since the simple coroot is primitive in the cocharacter lattice of a simply connected group, this is exactly the condition \(s_\alpha(t)=t\). The solution with semisimple part \(t\) is étale on the full group: the centralizer of \(t\) equals \(Z_G(h)\), and the remaining root directions map with nonzero coefficient by conjugation equivariance. Its unipotent correction preserves invertibility by contraction. Its image in the normalization has the corresponding fixed semisimple torus class. Each ramified point consequently represents escape.

For the classical adjoint maps in rank at least two, the reflection rule applies on **every** generic root wall. The effective affine branch divisor is irreducible and Weyl invariant, while each root hyperplane has more than one Weyl translate. Thus it cannot be a branch component. The additional torus nonproper hyperplanes in type A are nontrivial subset-sum hyperplanes, whose normal has only two coordinate values modulo constants; a root normal has three. The extra hyperplanes in odd type D are coordinate hyperplanes, while its roots have two nonzero coordinates. All other classical adjoint tori are globally finite. Central covering maps of the source are étale on these finite torus neighborhoods. In rank one this same assertion at zero follows directly from \(z\mapsto z^2-z^{-2}\). [Type A branch](SL_ADJOINT_BRANCH_IRREDUCIBILITY.md) · [Symplectic branch](SP_ADJOINT_BRANCH_GEOMETRY.md) · [Orthogonal branch](BD_ADJOINT_BRANCH_IRREDUCIBILITY.md) · [Finite-open table](INVERSE_SPRINGER_CAYLEY_PROGRAM.md)

## The fixed sheets on simply connected groups

Using the defining eigenvalues for each classical group, \(\alpha(h)=0\) may give one repeated nonzero coordinate or one zero coordinate. The table lists \(f\). In type D put \(q_n=2\binom{n-3}{(n-5)/2}\) for odd \(n\ge5\) and \(q_n=0\) for even \(n\). Other wall signs are Weyl conjugate.

| Group | Generic wall | \(f=\#\theta^{-1}(h+e_\alpha)\) |
|---|---|---:|
| \(SL_N,\ N\ge3\) | \(h_i=h_j\) | \(N(2^{N-1}-2)\) |
| \(\operatorname{Spin}_{2n+1},\ n\ge2\) | \(h_i=0\) | \(2[4^{n-1}-(n-1)2^{n-1}]\) |
| \(\operatorname{Spin}_{2n+1},\ n\ge2\) | \(h_i=h_j\) | \(2[4^{n-1}-(n-2)2^{n-1}]\) |
| \(Sp_{2n},\ n\ge2\) | \(h_i=0\) | \(2\cdot4^{n-1}\) |
| \(Sp_{2n},\ n\ge2\) | \(h_i=h_j\) | \(4^{n-1}\) |
| \(\operatorname{Spin}_{2n},\ n\ge4\) | \(h_i=h_j\) | \(2[4^{n-1}-(n-2)2^{n-1}-2(n-2)q_n]\) |
| \(SL_2\) | \(h=0\) | \(2\) |

One way to compute the table is the independent [actual Jordan-matrix count](CLASSICAL_REGULAR_LIE_TARGET_COUNTS.md). For a repeated nonzero eigenvalue pair the positive multiplicities are \(2,1,\ldots,1\), with \(n-2\) singleton blocks. In D the remaining signs after removing a singleton have one weight two and \(n-3\) weights one; precisely \(q_n\) of their weighted sums vanish. For a zero coordinate in B and C the nonzero blocks are all singletons and the residual semisimple rank is one. The type A calculation has \(N-1\) distinct eigenvalues. At rank one the principal nilpotent fiber result is already Kostant–Michor, Corollary 4.7. [Kostant–Michor](https://arxiv.org/pdf/math/0109066)

The distinction between fixing a sheet and obtaining a group point matters on other central forms. For example, on the effective \(SO_{2n+1}\) torus at \(h_i=0\) the sign reflection fixes both \(z_i=1\) and \(z_i=-1\). Its short root has character \(z_i\), so only \(z_i=1\) gives a regular Jordan inverse. Each sign contributes \(4^{n-1}-(n-1)2^{n-1}\) fixed torus points: the remaining coordinates have the type B equations with the constant short-weight coefficient \(3\) or \(-1\) in place of \(1\), both odd, with the same finite degree. Thus even some **unramified** points of the normalization can be absent from the actual group fiber on the adjoint form. This also follows by projecting the simply connected actual fiber through its two-to-one central isogeny. [Type B degree calculation](BC_MIXTURE_DEGREES.md)
