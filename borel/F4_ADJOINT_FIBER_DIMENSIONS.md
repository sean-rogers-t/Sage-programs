# Nonemptiness and excess for all proper \(F_4\) Levis

Let \(G\) be simply connected and complex of type \(F_4\). Use the trace-normalized adjoint Springer–Cayley map and Bourbaki nodes \(1,2\) long and \(3,4\) short. For a proper Levi \(K\), choose \(h\) in a sufficiently general dense open of the center of \(\mathfrak k\), with \(Z_G(h)=K\).

**Theorem.** The regular fiber is empty exactly for the two maximal Levis of type \(B_3\) and \(C_3\). It is nonempty, smooth, and pure of dimension \(\dim K-4\) everywhere else on the indicated generic target opens. Thus no proper \(F_4\) Levi has positive generic excess. The emptiness assertion for the two excluded Levis holds for every centralizer-exact target.

| Retained nodes | Generic regular fiber dimension |
|---|---:|
| none | 0 |
| \(1,2,3,4\) individually | 2 |
| \(13,14,24\) | 4 |
| \(12,34\) | 6 |
| \(23\) | 8 |
| \(124,134\) | 8 |
| \(123,234\) | empty |

The earlier [\(F_4\) scheme proof](F4_ADJOINT_FIBERS.md) gives the complete characters, generic smoothness, dimension bounds for the cubic critical schemes, and the singular-block exclusion for \(134\). The [two \(A_2\) calculations](F4_PURE_A2_EXCESS.md) already prove occupancy with excess zero for \(12,34\). The remaining issue is whether the actual central derivatives reach a generic target. All calculations below use the original torus, including at the ramification of trace coordinates. A smooth point with invertible effective logarithmic Hessian proves dominance by the Jacobian criterion; the target of that witness can be special. Finite central covers permit an invertible linear change of the target coordinates.

## A unit partial and a varying normal line

For \(123\) the \(B_3\) second fundamental character occurs with coefficient \(1\) and no other term involves it. For \(234\) the second fundamental character of \(C_3\) occurs with coefficient \(-1\) and no other term involves it. These are derivatives of the full \(F_4\) character, hence the relative critical scheme is empty in either case. [Full characters and independent root reconstruction](tools/audit_f4_adjoint_fibers.py)

For \(23\), write \(x,y\) for the two derived fundamental characters. The coefficient of \(y^2\) is \(1\); \(x\) occurs linearly and its coefficient is
\[
 P=U+U^{-1}+V+V^{-1}-1,\qquad U=t_0t_1^2,\quad V=t_0
\]
in the original central coordinates \(t_0,t_1\). Passing to \((U,V)\) is a finite torus isogeny. Completing the \(y\) square leaves \(\Psi(U,V)+P x\), with regular Laurent scalar \(\Psi\). The critical incidence is the \(x\)-line over \(P=0\). Downstairs \(P=0\) is smooth, since \(U,U^{-1}\) and \(V,V^{-1}\) cancel in both logarithmic derivatives only for \(U,V\in\{\pm1\}\), none of which solves \(P=0\). It is irreducible: as a quadratic in \(U\) its discriminant is \((V+V^{-1}-3)(V+V^{-1}+1)\), which has simple zeros on \(\mathbb C^*\). The target map along the incidence is \(D\Psi+xDP\). Its normal line varies along the curve. At \(U=1,\ V+V^{-1}=-1\) it has one coordinate direction, and at \(V=1,\ U+U^{-1}=-1\) it has the other. Thus in characteristic zero this projective normal direction has nonzero derivative generically. In a local parameter \(s\) on the curve the target Jacobian has columns \(DP,\ (D\Psi)' +x(DP)'\); its determinant is nonzero generically by its linear coefficient in \(x\). Dominance follows. The entire incidence has dimension two, equal to the target dimension, so every dominant component has zero excess. Each component after any finite isogeny has the same dimension. This case has no solution off the multiplier zero locus.

## One and two isolated nodes

For the torus Levi itself the logarithmic Hessian of the adjoint character at the identity is the sum of the 48 root outer products. The roots span, so the gradient is dominant and generically finite.

For each singleton, write the full character as \(A(z)x^2+L(z)x+Q(z)\). The coefficient \(A\) is not identically zero. Where \(A\ne0\) the incidence is a graph. On \(A=0\) it has solutions only when \(L=0\), in which case one variable is free. The full incidence therefore has dimension at most three, the dimension of the target. In fact for a long singleton \(A=1\); for a short singleton the Laurent polynomials \(A,L\) have no common divisor. The rank-drop set then has central codimension at least two and its line of solutions cannot reach a generic target. The Weyl group exchanges the two simple roots of each length, using the corresponding \(A_2\) subsystem.

For an exact dominance check, evaluate over the central identity \(z=1\) at the stationary point \(x=-L(1)/(2A(1))\). The logarithmic Jacobian on the graph is
\[
 S=D^2\Phi-(D\partial_x\Phi)(D\partial_x\Phi)^t/(2A).
\]
In the original primitive coordinates the exact pairs \((x,\det S)\) are \((-7,-157464)\) for node \(1\), and \((-4/7,78732000/117649)\) for node \(3\). The [checker](tools/check_f4_occupancy.py) computes them from all the root terms; it verifies the coprimality and the nonzero determinant separately for each of the four coordinate systems.

For the orthogonal long/short pairs \(13,14,24\), use the earlier full-character identity with \(A=u+u^{-1}, B=v+v^{-1}\). Completing the long-variable square leaves
\[
 R=-\tfrac14[A y^2+B y+A(B^2-3)]^2+(B^2-1)y^2+AB y + A^2-B^2.
\]
The entire incidence \(R_y=0\) is a reduced hypersurface of pure dimension two by the previous proof. Set \(u=v=1\). At \(A=B=2\), \(R_y=-2(y+1)^2(2y-1)\). At \(y=1/2\) one has \(R_{yy}=-9,\ R_A=45/16,\ R_B=-135/8\). Since \(D A,D B\) vanish at the identity and their individual second logarithmic derivatives there are \(2\), the central logarithmic Jacobian has diagonal entries \(2R_A,2R_B\). Its invertibility proves dominance for all three embeddings. Other components cannot contribute positive excess by the dimension bound.

## The two mixed three-node Levis

For \(124\) the earlier proof eliminates the long \(A_2\) variable pair by a polynomial change. The full incidence then has the single cubic derivative equation \(R_x=0\) in \(x\) and the invertible central variable \(t\), with nonzero constant leading coefficient. For \(134\), eliminate the short \(A_2\) variables on the open where \(D=4x^2+4(t^3+t^{-3})x+3\ne0\); the earlier proof shows that the entire omitted incidence is finite, and the surviving incidence is a reduced curve. Hence both cases have generic excess at most zero whenever they are occupied. [Full residual formulas and the boundary resultant](F4_ADJOINT_FIBERS.md)

In both cases \(D_t R|_{t=1}=0\) identically in \(x\), with \(D_t=t\partial_t\). In the following table \(R_x\) and \(D_t^2R\) are evaluated at \(t=1\).

| Nodes | \(R_x\) | \(D_t^2R\) | Simple stationary point |
|---|---|---|---:|
| \(124\) | \(-2(x+1)^2(2x-1)\) | \(-18(x-1)(x+1)(x+4)\) | \(1/2\) |
| \(134\) | \(2(x+1)^2(4x+7)/(2x+3)^2\) | \(18(x+1)(x+3)(2x-1)(3x+4)/((2x+1)(2x+3)^2)\) | \(-7/4\) |

At each stated point \(R_{xx}\) and \(D_t^2R\) are nonzero and the mixed derivative is zero. For \(134\), \(D=5/4\) there. Thus the actual regular quotient has a branch with central gradient dominant in each case.

Finally the smooth surjective regular adjoint quotient and finite central isogeny take these generic quotient conclusions to the actual regular group fibers, adding the number of roots of the retained subsystem. Regular nonsemisimple group points are included. The previously proved generic smoothness applies on a common dense target open with the dimension and dominance statements. The [occupancy audit](tools/check_f4_occupancy.py) rebuilds all fifteen stored characters from roots, checks the Schur and boundary identities in characteristic zero, and reuses the previously verified cubic incidence bounds. No conclusion about literature priority or all special targets is needed.
