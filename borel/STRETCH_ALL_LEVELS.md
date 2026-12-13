# A formula including every horizontal order-zero divisor

Use the notation and construction of the [fixed resolution stretch theorem](STRETCH_QUASIPOLYNOMIAL.md), in particular its (1)–(7). There is a simplification which removes **all exceptional integers from the recipe**. Signs and coincidences of the resulting rays may still change with \(m\). This is a project deduction. Two internal derivations gave the same correction on the horizontal boundary.

## Rule

Use (4) and (6) unchanged, including at \(k_1=0\). In (7) replace the strict inequality with
\[
                             k_1<0\le k_2 .
\]
As before reorder the two axes if needed. Thus at equality the extra term is
\[
       -D\,\frac{C}{m^2}(-k_1 u_2,0)
\]
on the ray of \(u_2\). Drop zero vectors. There is no other exceptional correction. The same fixed strata, Euler numbers, and finite abelian group counts now give all horizontal and polar vectors at **every** allowed \(m\). In particular one may avoid computing Euler characteristics of moving level sets on potentially complicated covers of boundary strata.

## Why the equality term is necessary

Work after normalization in the power cover, sign subdivision for the scalar \(\Phi\), and smooth subdivision, but before deleting its general level. These are the models for individual smooth pieces used in the fixed resolution proof. Throughout this argument the scalar on the piece is nonzero and nowhere vanishing, extending to the projective line on its smooth compactification. The zero-scalar pieces already have (4). The order on a local toric ray \(e\in\Lambda\) is \(K(e)\). Along a boundary component with nonzero order a general level does not meet its open part.

Let \(E\) instead be **any** horizontal divisor, meaning \(K=0\), and give it the induced simple normal crossings boundary. Write \(E^\circ\) for its open part. A general scalar level \(L\) on \(E\) has
\[
 \chi_c(L\cap E^\circ)=
        \sum_{P:\,K_P<0} (-K_P)\,
                    \chi_c((E\cap P)^\circ),                    \tag{8}
\]
where \(P\) ranges over other boundary components and the open intersection omits all further components. If the scalar is constant on \(E\), it is a nonzero finite constant and both sides are zero. This also handles a point.

For the proof take the top Chern class of the logarithmic tangent bundle on \(L\), for the induced boundary. Its degree is the left side by log Gauss–Bonnet, which also follows by inclusion-exclusion and adjunction. By generic smoothness on every stratum the fiber meets the boundary transversely wherever it meets it. Its normal bundle is trivial, so this degree is obtained by intersecting \(L\) with the dimension-one part of the logarithmic tangent Chern class on \(E\). Replace \(L\) in that intersection by the linearly equivalent pullback of infinity. The latter is \(\sum (-K_P)(E\cap P)\) over poles, since the scalar is locally a monomial times a unit with compatible signs. Log adjunction on \(E\cap P\) leaves the log tangent Chern class there, because the extra log normal line is trivial. This gives (8). Equivalently, nearby the polar fiber the Euler multiplicity along a single open pole is its pole order. Intersections where another boundary coordinate is punctured give zero.

## Reduction to depth two

Compute the horizontal contribution in (1) before deleting the general level, then subtract (8) times the same signed vector for each \(E\). Deleting the level adds a new boundary with zero torus projection, which we ignore. In the first computation only depth one in the original compactification contributes, as in (6). Indeed open divisors above strata of greater depth have positive-dimensional torus fibers. In (8) an open pair over depth \(s\) has torus fiber of dimension \(s-2\). Only depth two contributes. This also treats rays introduced by further smooth subdivisions.

At such a two-dimensional corner the normalized local cone has lattice \(\Lambda\) of index \(d\) in \(\mathbb Z^2\), with \(C/d\) local copies for the chosen label. A horizontal ray touching a polar sector exists exactly in the indicated weak sign case. Let \(e\) generate it primitively in \(\Lambda\), and \(p\) generate its **immediate neighbor on the negative side** in the smooth subdivision. Then
\[
      |\det(e,p)|=d,\qquad
      -K(p)e=(d/m)(k_2,-k_1).
\]
This follows by applying the linear form \((k_1,k_2)/m\) to \(p\), including when the horizontal ray is the second axis. The open pair has one point per local copy above each point of the base stratum. Multiply the last equality by \(C/d\), apply the linear source-order map \(e\mapsto(e_1u_1+e_2u_2)/m\), and insert the Euler factor with a minus sign for the deletion. This is exactly (7). If the horizontal ray was already an axis, its original open Euler term in (6) is retained. This proves the rule.

For a direct control take the scalar \(y\) on the two-torus \((x,y)\) with the product compactification. At \(x=0\) its order is zero and the open divisor has Euler characteristic zero. Removing the level \(y=c\) changes that number to \(-1\), accounted for precisely by the neighboring pole \(y=\infty\). This is a local check of (8) which does not require a dominant gradient. See also the [independent lattice and residue tests](tools/check_stretch_all_levels.py) and [uniform congruence](STRETCH_UNIFORM_CONGRUENCE.md).

