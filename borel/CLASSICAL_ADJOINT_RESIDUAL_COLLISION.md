# Collision of the two residual roots in classical adjoint Cayley fibers

Work over \(\mathbb C\) in the matrix image \(SO_{2n+1},Sp_{2n},SO_{2n}\) of the simply connected group. Fix a proper Levi with nonzero target blocks \(GL_{b_i}\) and a zero-target residual group \(H\). Choose its distinct nonzero target coordinates \(L_i\) generically, with \(L_i\ne\pm L_j\). The general linear partners on negative target spaces are determined by the form. Write \(T=\operatorname{tr}_V g\), and \(\tau=\epsilon T\), where \(\epsilon=1\) in the orthogonal groups and \(-1\) in the symplectic group. In all three families the nonzero and zero target blocks satisfy respectively
\[
 p_{\tau,L_i}(g_i)=g_i^4-\tau g_i^3+L_i g_i^2+\tau g_i-I=0,\qquad
 (g_H^2-I)(g_H^2-\tau g_H+I)=0.
\]
These polynomial equations together with the defining trace relation are the actual matrix fiber equations on the Levi, obtained by multiplying by invertible matrices. Commutation with \(h\) follows scheme-theoretically from the matrix formula, and forces the decomposition into the indicated blocks. A finite étale Spin cover preserves all local assertions. [Matrix identities and normalization](CLASSICAL_ADJOINT_FIBERS.md)

## A nonzero target block cannot have a repeated polynomial root generically

This applies to every solution, including nonregular ones. First consider the four roots for transcendental \(\tau\). The map
\[
 L=(u-u^{-1})(\tau-u-u^{-1})
\]
from the projective \(u\)-line has degree four. Its ordinary branch points satisfy \(2x^2-\tau x-4=0\), \(x=u+u^{-1}\). The two roots \(x\) give four simple finite branch values for generic \(\tau\). For example, as \(\tau\) tends to positive infinity their sizes are asymptotic to \(\tau^2/4\) and \(2\tau\) in opposite pairs; their squares are distinct and nonzero. The finite local monodromies are transpositions and generate the monodromy, since the one at infinity is their inverse product. Transitivity therefore gives \(S_4\). The four values \(u+1/u\) are distinct at a generic nonzero target, since reciprocity reverses \(L\). If a nonnegative integral multiplicity vector has weighted sum of these four values algebraic over the constant field \(\overline{\mathbb C(\tau)}\), applying transpositions shows that all four multiplicities are equal. Equal multiplicity \(k\) contributes \(2k\tau\) to the defining trace.

Suppose block \(i\) has a repeated root along a component dominating the center. Fixed \(\tau\) gives only finitely many possible \(L_i\), so \(\tau\) is transcendental and algebraically dependent with \(L_i\). Each other \(L_j\) varies independently over this field, and its trace contribution must be constant with respect to \(L_j\) by differentiating the trace equation. Thus its multiplicities are all equal. The residual trace is \(a\tau+b\) with \(a\ge0\) an integer and \(b\in\mathbb Z\).

At the double root put \(x=u+u^{-1}\), so \(\tau=2x-4/x\). The four values for the singular block are roots of \((X^2-4)(X-\tau)^2=L_i^2\); factoring out the double root gives
\[
 x,\quad x,\quad \tau-x+\sqrt{2(x^2-2)},\quad
                    \tau-x-\sqrt{2(x^2-2)}.
\]
A weighted sum affine in \(\tau\) has equal multiplicities \(k\) on the last two entries, since \(2(x^2-2)\) is not a square in \(\mathbb C(x)\). The first two entries must have total multiplicity \(2k\), since \(1,\tau,x\) are linearly independent as functions of \(x\). This block is nonempty, so \(k\ge1\). The whole trace then has coefficient at least two on \(\tau\), while \(T=\epsilon\tau\) has coefficient at most one. This contradiction excludes the entire discriminant above a generic target.

For fixed \(\tau=2\eta\), \(\eta=\pm1\), the same equal-multiplicity conclusion holds for each independent nonzero block on a generic such solution. Here the finite branch at \(L=0\) has ramification index three at \(u=\eta\), and there are simple critical points at the two roots with \(u+u^{-1}=-\eta\), with distinct nonzero opposite values. The transitive subgroup of \(S_4\) contains a three-cycle and a transposition, and is \(S_4\). The fixed-\(\tau\) argument does not require all branch points to be simple.

## Exactly when a residual collision reaches a generic target

Away from \(\tau=\pm2\) both displayed matrix polynomials are separable at a generic target by the first assertion. Thus every solution there is semisimple. At \(\tau=2\eta\), all \(b_i\) must be divisible by four and each of the four eigenvalues must occur \(b_i/4\) times. Let \(M=\sum_i b_i/4\ge1\), and let \(p,q\) be the dimensions of the residual \(\eta\)-space and \(-\eta\)-space. The second space is semisimple, and on the first the unipotent Jordan blocks have lengths at most three. The defining trace gives
\[
 q-p=4M-2\epsilon .                                           \tag{1}
\]
Conversely, when the dimensions and form permit (1), choose the indicated multiplicities on the four disjoint roots in every nonzero block, and realize any admissible partition of \(p\) with parts at most three in the form group. The trace has precisely the required value. This constructs all such conjugacy classes, with the usual orientation and Spin identifications. It also constructs a semisimple solution with this value of \(\tau\).

* In odd orthogonal type the residual dimension is odd. Its difference \(q-p\) has odd parity, so (1) cannot hold. Every generic solution is semisimple.
* For \(Sp_{2n}\) with residual \(Sp_{2m}\), \(p=m-2M-1\) and \(q=m+2M+1\) must be even and nonnegative. A collision thus requires \(m\) odd and \(m\ge2M+1\). Nonsemisimple sources occur exactly when \(m\) is odd and \(m\ge2M+3\), with all \(b_i\) divisible by four. The partition \((2,1^{p-2})\) provides a witness.
* In even orthogonal type take residual \(SO_{2m}\), absorbing \(SO_2\) as a singleton. Here \(p=m+1-2M,\ q=m-1+2M\) are even. Thus collisions require \(m\) odd and \(m\ge2M-1\). They yield nonsemisimple sources exactly when \(m\) is odd and \(m\ge2M+3\), with all \(b_i\) divisible by four. The smallest active dimension supporting a nonzero orthogonal nilpotent is four, realized by \((3,1^{p-3})\). For \(p=2\) the only geometric active solution is semisimple.

The inequalities for existence in the last two cases are sufficient with the common divisibility condition. For both signs the eigenspace at \(-\eta\) has positive dimension. These are statements over the generic point of each centralizer stratum, with \(n\) unrestricted in its simple-type range.

## The actual scheme at the residual collision

Fix a generic target and one of the collision points above. The distinct roots on the nonzero blocks split étale locally as functions of \(\tau\). Each balanced block contributes exactly \(2(b_i/4)\tau\) to the trace, as an identity in the local ring. The spectral projectors onto these summands, and the orthogonal or symplectic splitting off the residual \(-\eta\)-space, contribute smooth homogeneous-space directions. Indeed coprime polynomial factors give idempotents over the base ring; their fixed-rank decompositions form orbits of the relevant smooth form groups with smooth stabilizers. Étale locally trivialize the corresponding vector bundles and forms. On the \(-\eta\)-space the residual polynomial has a simple root, forcing \(g=-\eta I\) exactly.

On the active \(p\)-dimensional space take the skew-adjoint Cayley coordinate \(X=(g-\eta I)(g+\eta I)^{-1}\) and set \(z=(\eta\tau-2)/(\eta\tau+2)\). These denominators are units at the chosen point, including when its \(\eta\)-space contains a nontrivial unipotent. The group equation is equivalent there to \(X^3=zX\). The traces of all odd powers of a skew-adjoint endomorphism vanish. Using the group equation and \(g=\eta(I+X)(I-X)^{-1}\) gives
\[
 \operatorname{tr}g=\eta\left(p+\frac{2\operatorname{tr}X^2}{1-z}\right)
\]
on this summand. Inserting (1) in the full trace equation yields the exact transverse scheme
\[
                 X^3=zX,\qquad
                 \operatorname{tr}X^2=\kappa z,\qquad
                 \kappa=2(\epsilon-2M)<0.                       \tag{2}
\]
Both identities and their converses hold over local base algebras; putting \(z=0\) at the outset changes the scheme.

At any geometric point with \(z\ne0\), the first polynomial has distinct roots \(0,\pm\sqrt z\). Hence \(\operatorname{tr}X^2/z\) is a nonnegative integer, incompatible with \(\kappa<0\). The reduced support is exactly the classical nilpotent variety of skew-adjoint \(X\) with \(X^3=0\). At the scalar point \(X=0\), if the active Lie algebra is nonzero, the quadratic \(\operatorname{tr}X^2\) is a nonzero polynomial. After eliminating \(z\), the defining ideal is generated by homogeneous cubics, so this quadratic survives in the local ring. Its image there is nilpotent by the support calculation. Consequently a generic target in the specified stratum really can have a nonreduced full fiber. For \(p=0\) the scalar is fixed with reduced structure, because \(\kappa\ne0\). In \(SO_2\) the active skew Lie algebra is a line and the transverse scheme at zero has length three. The smoothness theorem for the **regular** part of the fiber is compatible with all of these statements. [Regular-fiber theorem](ADJOINT_GENERIC_FIBER_THEOREM.md)

## Exact nilpotency order

At the scalar point write \(p=2k\), \(C=2M-\epsilon>0\), so \(\kappa=-2C\). In both type C and type D the parameter \(z\) in (2) has exact nilpotency index \(k+1\). This includes index one when \(k=0\). Thus even as the target varies generically in its centralizer stratum, the thickening can have arbitrarily large order.

For the upper bound, the odd traces of the skew matrix vanish, its characteristic polynomial is even, and \(\tfrac12\operatorname{tr}X^{2j}=-Cz^j\) for \(j\ge1\). Apply Newton's identities to the monic degree-\(k\) polynomial in the squared spectral variable. The generating series of its elementary coefficients equals \((1+zv)^{-C}\) as a formal power series, whereas its actual coefficient at \(v^{k+1}\) is zero. The binomial coefficient \((-1)^{k+1}\binom{C+k}{k+1}\) is nonzero in characteristic zero. Hence \(z^{k+1}=0\) scheme-theoretically.

For sharpness restrict the transverse equations to a Cartan with diagonal entries \(\pm t_i\), using a split form over \(\mathbb C\). Before imposing the trace, the torus-coordinate algebra is free over \(\mathbb C[z]\) with basis \(\prod t_i^{e_i}\), \(0\le e_i<3\), by \(t_i^3=zt_i\). The sign-invariants have the squarefree basis in \(y_i=t_i^2\) with \(y_i^2=zy_i\). Taking permutation invariants gives one basis vector \(e_j(y)\) in each squarefree degree \(0\le j\le k\). The whole algebra of signed-permutation invariants is generated by \(H=\sum y_i\) over \(\mathbb C[z]\), since \(H e_j=jz e_j+(j+1)e_{j+1}\). Thus it is
\[
 \mathbb C[z,H]\big/\Big(\prod_{j=0}^k(H-jz)\Big).
\]
Taking invariants commutes with imposing the invariant relation \(H=-Cz\), by averaging. The resulting subring of the diagonal test algebra is exactly \(\mathbb C[z]/(z^{k+1})\). Its sole support is the origin, so \(z^k\) survives there in the full group fiber. Signed permutations are used to test the algebra and need not all belong to the connected group in type D.

The criterion also provides families of fixed-target examples. One \(GL_4\) block gives \(M=1\). In \(Sp_{18}\) the residual \(Sp_{10}\) yields \(p=2\), so the first nontrivial collision has a surviving square-zero \(z\) and permits a nontrivial unipotent. In \(\operatorname{Spin}_{14}\) the residual \(SO_6\) gives \(p=2\), so the transverse scheme at the scalar point has length three, though the full generic fiber there has only semisimple elements. Increasing the residual rank through the indicated odd integers increases the nilpotency order.
