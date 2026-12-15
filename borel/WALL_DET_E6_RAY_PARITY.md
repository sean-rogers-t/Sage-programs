# Oddness for both non-self-dual E6 end rays

**Project theorem.** For every \(d\ge1\), the character of \(d\omega_1\) or \(d\omega_6\) in E6 gives an odd nonconical branch meridian on the effective inverses over the ordered Cartan target. Combined with [all even packet permutations](WALL_DET_END_ALTERNATING.md), this proves the full symmetric action. The lift rule is that of [the end-ray reduction](WALL_DET_END_ALTERNATING.md) and [the torus norm](GENERAL_ROTATION_FORMULA.md). The center contributes possible triples if \(3\mid d\), with rotation sum restricted to the norm subgroup.

The proof adapts the project's [signed plane method](E6_SIGNED_SESSION.md). Here the polygon is a triangle. Its top D4 module is trivial, so transverse nonsingularity needs the **second** layer. Its projected edge polynomials come from harmonic symmetric powers. An explicit real root test for those polynomials rules out the other real fixed directions. As before, an odd count allows additional pairs of critical inverses.

By diagram symmetry take node 1. For \(d=1\) use the project [exceptional minuscule proof](EXCEPTIONAL_MINIMAL_MONODROMY.md), which gives one general fold. We take \(d\ge2\) throughout the local argument. The weight formula of [Rogers](https://arxiv.org/abs/1701.01538) reduces the map to \(F=D\Phi\), \(\Phi=\chi_{d\omega_1}\), up to a constant linear normalization.

## The fixed plane

As in the signed plane proof take the group of even sign changes in the central D4 on nodes \(2,3,4,5\). Its whole fixed torus is connected. Indeed differences of weights under these changes span the D4 root lattice, using the orbit of a projected half-spin weight to realize the D4 roots. The lattice is saturated since its saturation index divides both 4 and 3. Write \(\beta_1,\beta_2\) for the perpendicular projections of the outside simples 1 and 6 to the fixed plane. They are simple roots of a scaled A2, with reflections realized by E6 Weyl elements as in the signed plane proof.

Take three letters
\[
 A=t^{(2\beta_1+\beta_2)/3},\qquad B/A=t^{-\beta_1},\qquad
 C/B=t^{-\beta_2},\qquad ABC=1 .
\]
These coordinates give either the actual fixed torus or its degree-three cover. Every real fixed-torus point has exactly one real lift. The projected top weight gives \(A^{2d}\), and the hull is the triangle on \(A^{2d},B^{2d},C^{2d}\) by the A2 chambers. All monomials can therefore be written with nonnegative integer exponents totaling \(2d\), since deficits project into the A2 root lattice. Each vertex coefficient is one, since the top D4 representation is trivial. The restriction of the ambient gradient is determined by the plane derivatives. In the log Hessian the plane and D4 directions are uncoupled by symmetry, and the D4 block is scalar in invariant orthonormal coordinates.

## A fold with nonsingular transverse block

Take \(A=-s^{-2}, B=-s z, C=s/z\), with \(s>0\) small, and put \(\delta=s^3\). Thus \(B/A=\delta z\), \(C/A=-\delta/z\). To test the transverse derivatives, also allow a variable \(u\) on a D4 torus initially at the identity. Through the required orders the full character is
\[
 \Phi=s^{-4d}\big(1+\delta U+\delta^2 V+O(\delta^3)\big),\qquad
 U=zP_+(u)-z^{-1}P_-(u),\qquad
 V=\tfrac12\big(U^2+z^2P_+(u^2)+z^{-2}P_-(u^2)\big).          \tag{1}
\]
Here \(P_\pm\) are two of the eight-dimensional triality characters. Indeed \(\delta\) counts the deficit at node 1. All positive roots using this node use it once. The first layer consists of eight roots projecting to \(\beta_1\) and eight projecting to \(\beta_1+\beta_2\), with D4 projections the corresponding triality orbits. In the Weyl numerator every term outside the inactive Weyl group has deficit at least \(d+1\) at node 1, by following the first reflection there in a reduced word. Through degree two only the denominator on these sixteen roots remains, proving (1). This reasoning requires \(d\ge2\).

At \(u=1\) consider the two plane log directions \(s,z\). Divide the Hessian by \(s^{-4d}\). The \(s\) pivot tends to \(16d^2\). Its Schur complement divided by \(\delta\) tends to \(8(z-z^{-1})\). By the implicit theorem the complement vanishes at \(z=1+\delta a+O(\delta^2)\), a real analytic root. Put \(c=1-3/(4d)\). Since \(D_z U=16\) and \(D_z^2 V=288\) at \(z=1,u=1\), the mixed-square correction from the pivot gives
\[
                      16a+288-256c^2=0.                        \tag{2}
\]
Each triality character has second derivative 4 along a D4 coroot at the identity. Thus in that direction the normalized Hessian at the moving root starts with
\[
                   \delta^2(8a+16)=128\delta^2(c^2-1)\ne0 .
\]
This supplies the missing transverse test. The normalized kernel tends to the \(z\) direction, and the cubic along it has leading term \(16\delta\) by (1), so this is an ordinary fold in the full torus. At its image the ratio of the \(z\)-component of \(F\) to the \(s\)-component is
\[
                         -4\delta/d+O(\delta^2).                \tag{3}
\]
In particular the image direction varies and can be chosen off every proper rational line. At the fold the branch normal belongs to the fixed plane and tends to the \(z\)-direction. Its pairing with the image is nonzero, since the tangent of the varying plane image is not radial by (3).

## The projected edges have no multiple real torus roots

On the edge joining the first two vertices put \(x=B/A\). After stripping \(A^{2d}\), write its polynomial as \(E_d(x)\). This edge is the restriction to one variable of the D5 Levi character with highest weight \(d\) times its vector weight. Indeed node 6 has deficit zero there, leaving node 1 at the vector end of D5. The vector restricts to the monomials \(1,x,x^2\) of multiplicities \(1,8,1\), after removing its top monomial. The degree-two quadratic trace has monomial \(x^2\). The harmonic symmetric power formula gives
\[
  \sum_{d\ge0} x^{-d}E_d(x)t^d
              =\frac{1+t}{(1-t)^7((1-t)^2+h t)},\qquad h=2-x-x^{-1}.
\]
Everything is positive at \(x>0\). For \(x<0\) we have \(h\ge4\). Write \(n=d+4\), and put
\[
 T(h)=x^n+x^{-n}=\sum_{j=0}^n(-1)^j c_j h^j,\qquad
 c_j=\frac{2}{(2j)!}\prod_{l=0}^{j-1}(n^2-l^2).
\]
This is the Chebyshev expansion, also obtained by the ordinary two-term recursion. Then
\[
 h^4 x^{-d}E_d(x)=T(h)-\sum_{j=0}^3(-1)^jc_j h^j .             \tag{4}
\]
For a direct derivation expand \(1/((1-t)^2+h t)\) about \(h t\) by four steps of geometric division. After multiplication by \(h^4\) the remainder of the generating function is
\((1-t^2)/(t^4((1-t)^2+h t))\), giving \(T\). The rest has degree at most three in \(h\), determined uniquely by order four at zero.

At \(h=4+y\) one has \(T(4+y)=(-1)^n\sum c_j y^j\). For odd \(n\) the first three coefficients of the right side of (4), in increasing powers of \(y\), are
\[
 (n^2-9)(n^2-1)
       \left(\frac{4(2n^2-5)}{45},\,\frac{2n^2}{15},\,\frac{n^2}{30}\right).
\]
The cubic coefficient is zero and every higher coefficient is negative. These identities follow by direct substitution. For even \(n\) each coefficient increases by \(2c_j\) relative to that same formula with negative Chebyshev sign, so all are positive. Since \(n\ge5\), at \(y=0\) there is no zero. On \(y>0\) Descartes' rule permits at most one positive root counting multiplicity in the odd case, and none in the even case. All real torus roots are therefore simple, since \(dh/dx\ne0\) away from \(x=\pm1\) on the real line.

## Exhausting the real fixed competitors

For all sufficiently small positive \(s\) the only real point of the fixed plane over the chosen image whose ambient Hessian kills the chosen normal is the indicated one. Suppose otherwise and take a sequence tending to the limit. By growth of the target the other points leave every compact subset of the real torus. After a subsequence and ordering the absolute values, either one letter dominates both others by unbounded ratios or two are comparable and dominate the third.

In the first case the vertex monomial dominates the gradient, so the limiting direction identifies that vertex as \(A^{2d}\). Write \(x=B/A,\ y=C/A\), both tending to zero, and \(a_0=2d/3\). The normalized character \(f=A^{-2d}\Phi\) starts \(1+8x+8y\). For the specified normal \(v=(v_x,v_y)\) in log coordinates, set
\[
        L=(v_xD_x+v_yD_y)f-a_0(v_x+v_y)f.
\]
The necessary equations are \((D_x-a_0)L=(D_y-a_0)L=0\). At the origin and limiting normal \((1,-1)\) their ordinary linearization is
\((I-a_0\mathbf 1\mathbf 1^t)\operatorname{diag}(8,-8)\), invertible. Thus both small letters are uniquely determined by the normal and the real lift is unique.

In the edge case write the dominant letters as \(u,ux\) with \(x\) tending to a finite nonzero real \(x_0\), and the third as \(u^{-2}/x\). Then
\[
                  \Phi=u^{2d}\big(E_d(x)+O(u^{-3})\big).
\]
The series is regular near \(x_0\) in \(x,u^{-3}\). Its leading gradient is nonzero by the real root test. Hence \(|u|\) is comparable to \(s^{-2}\). Use as output coordinates the same two fixed linear functionals as in (3). Let \(g\) be the second-to-first ratio ordered so that (3) tends to zero. Since the denominator has nonzero leading coefficient there,
\[
            g=g_0(x)+O(u^{-3}),\qquad g_0(x_0)=0.
\]
The function \(g_0\) is nonconstant since the limiting edge slopes vary by positive variance on the positive real string. The plane gradient has singular derivative at the competing points, because the prescribed normal is in that plane and is killed. Compute this derivative using the denominator and \(g\) as outputs. The log \(u\) derivative of the denominator divided by itself tends to \(2d\), its log \(x\) derivative divided by itself stays bounded, and \(D_u g=O(u^{-3})\). Thus \(D_x g_0(x)=O(u^{-3})\). Near a zero at \(x_0\ne0\) one has \(g_0=O(D_xg_0)\) by finite vanishing order. It follows that \(g=O(u^{-3})=O(s^6)\), contradicting (3). This argument allows arbitrary multiplicity of the edge curvature zeros.

## From the fixed plane to the meridian

Use [specialization of the generic critical cycle along a smooth branch germ](E6_SIGNED_SESSION.md), or the valuation proof of [Weyl parity](WEYL_PARITY_THEOREM.md) with the fixed plane replacing its fixed line. We recall the boundary check. Include ordinary conjugation in the finite 2-group, and choose a real fold as above with image off every proper rational line of the fixed plane. The chosen local branch sheet is smooth and stable. Take simultaneous real eigenparameters by projection along the normal. Over the iterated Laurent field in these parameters the algebra counting general critical inverses splits into fields, permuted by the 2-group. Nonfixed orbits contribute even degree. In a fixed factor the first nonzero order vector of torus characters in the successive valuations would be fixed and rational. It would annihilate the limiting image by taking the constant term in \(d\Phi=F\cdot d\log t\) in that parameter, then specializing the others. This contradicts the choice of image.

Thus every fixed contribution limits inside the torus, to a real fixed-plane point killing the chosen normal by tangency and Hessian symmetry. By the preceding argument this must be the chosen fold. Its local inverse on the critical locus supplies exactly one fixed point of degree one. Indeed the transverse target coordinates and the Jacobian have invertible joint derivative there, giving uniqueness up the whole valuation tower. Hence the general count is odd. By [the determinant theorem](WALL_DET_END_RAYS.md) the ramification prime is reduced, so the general critical inverses on this branch are ordinary folds. The branch is nonconical and has no general escape, so its meridian is odd as asserted.


## Independent checks

Run `python -B tools/check_wall_det_e6_ray_parity.py` with SymPy. The checker takes the full E6 weight multisets from Freudenthal recursion through \(d=3\), bypassing the branching computation of (1). The transverse coefficients at the actual moving plane root are \(0,-78,-56\) respectively. In particular the leading transverse test really does fail for the minuscule module. The separate proof for \(d=1\) matters. The checker also derives the coefficients in (4) from the [Chebyshev](https://dlmf.nist.gov/18.5) differential equation, verifies the shifted signs symbolically, and compares against exact real-root counts through \(d=32\). Those finite tests do not replace the sign argument for all \(d\).

