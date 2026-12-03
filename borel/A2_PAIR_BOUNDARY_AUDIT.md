# Generic fibers for products of \(A_2\) factors

Let \(G\) be simple, simply connected and complex of simply laced type. Let \(K\) be a proper Levi whose derived root system is \(A_2^t,\ t\ge2\). Use the adjoint generalized Cayley map \(\theta_{\rm Ad}\). Over a dense open of \(\{h\in\mathfrak z(\mathfrak k):Z_G(h)=K\}\), the actual regular group fiber is empty in type \(A\), and nonempty with every component smooth of dimension \(6t\) in types \(D,E\). Thus every occupied component has excess zero. In exceptional type, all generic solutions occur where the derived quadratic block has full rank. The singular blocks illustrate two mechanisms for missing the generic target: incompatible linear terms and central derivatives constrained to proper linear spaces.

The classical assertion uses the earlier all-rank theorem. In type \(A\) every such Levi contains a defining \(GL_3\) block, which violates the bound two. In type \(D\), each \(A_2\) comes from a \(GL_3\) block. The residual \(D_m\) cannot supply only \(A_2\)'s: \(D_2=A_1+A_1,\ D_3=A_3\); \(m\ge4\) also cannot occur. An \(SO_2\) is counted with the singleton blocks. Every defining block has size at most three, so the classical theorem gives nonemptiness and zero excess. The orbit dimension is the number of derived roots \(6t\). [Classical theorem](CLASSICAL_ADJOINT_FIBERS.md)

## A common exceptional character

The standard diagrams have 1, 4, 8 induced pairs of disjoint isolated edges in \(E_6,E_7,E_8\), respectively. None has three. These counts follow by testing subsets of the edges \(13,24,34,45,56,67,78\) up to the ambient rank. Each retained vertex must have degree one in the induced diagram. To see why one pair model suffices in each type, any \(A_2\) subsystem in an irreducible simply laced system is saturated in its real span, since the rank-two root system in that plane is \(A_2\). Taking a generic annihilating functional makes it a Levi subsystem. All standard edges are conjugate by sliding through adjacent \(A_3\) subdiagrams, using their longest elements. The roots perpendicular to a single \(A_2\) form \(A_5\) in \(E_7\) and \(E_6\) in \(E_8\), as follows from the regular products \(A_2+A_5\) and \(A_2+E_6\) and their nontrivial cross constituents. Thus the corresponding perpendicular Weyl group is transitive on the second subsystem. In \(E_6\) there is just one standard pair. [Branching tables, Slansky](https://doi.org/10.1016/0370-1573(81)90092-2) · [Single-factor decompositions](SINGLE_A_LEVI_BRANCHING.md)

Use \(x,\bar x,y,\bar y\) for the defining and dual fundamental characters of the two \(SL_3\)'s. The bars label independent quotient coordinates. Let \(a,b\) be the two traces on the torus of a third \(SL_3\). For eigenvalues \(u,v,w\), with \(uvw=1\), \(a=u+v+w,\ b=u^{-1}+v^{-1}+w^{-1}\). Write \(p=ab\). The \(E_6\) adjoint under \(A_2^3\) consists of its three adjoints and the triple defining module and its dual, after choices of duals. Its character is
\[
\Phi_6=x\bar x+y\bar y+p-3+a x y+b\bar x\bar y.
\]
The minuscule \(27\) has character \(M=x\bar y+\bar x a+y b\) in these conventions. In \(E_7\), branching over \(E_6\) and a central torus gives \(\Phi_7=\Phi_6+1+dM+eM^\vee\), where \(d=z,\ e=z^{-1}\) up to finite central isogeny. In \(E_8\), branching over \(E_6\times SL_3\) gives \(\Phi_8=\Phi_6+de-1+dM+eM^\vee\) with \(d,e\) the fundamental traces of a fourth torus of type \(A_2\). Finite central covers preserve local dimensions and take generic covectors to generic covectors through an invertible linear change. [Slansky, including \(E_8\) Table 60](https://math.soimeme.org/~arunram/Teaching/RepThy2008/slansky.pdf#page=88)

The regular quotient equations are the four derived partials of \(\Phi_i\) and its central logarithmic derivatives \(D\Phi_i=c\), where \(D_j=z_j\partial_{z_j}\), and \(c\) is the Killing form pairing with the target. The equation for \(x\) eliminates \(\bar x\) and vice versa. This uses a polynomial change of coordinates with inverse and no intrinsic denominator. By the chain rule, the new central derivatives agree modulo the eliminated partials.

## The three rank boundaries

**Type \(E_6\).** After elimination the character is \(p-3+(1-p)y\bar y\). At \(p=1\) the central covector is \((1-y\bar y)Dp\). The exact factorization
\[
p-1=(u+v)(v+w)(w+u)
\]
describes three translated codimension-one subtori. On the smooth part of each, the logarithmic differential \(Dp\) lies in the fixed normal line. At intersections it is zero. The boundary maps to three lines in the two-dimensional target. This includes components with both \(y,\bar y\) free before the central equations. On the remaining open \(p\ne1\) these coordinates both vanish and the central equations are \(Dp=c\). At \(u=v=w=1\), the logarithmic Hessian of \(p\) is the sum of the outer products of the six \(A_2\) roots. It is nonsingular, giving dominance.

**Types \(E_7,E_8\).** Set \(q=de\). In the remaining variables \(Y=(y,\bar y)^t\), the derived equations read \(HY+L=0\), with
\[
H=\begin{pmatrix}-2ae&1-p-q\\1-p-q&-2bd\end{pmatrix},
\qquad
L=\begin{pmatrix} b(d-e^2)-da^2\\a(e-d^2)-eb^2\end{pmatrix}.
\]
Here \(\det H=4pq-(1-p-q)^2\). The additive term in the reduced character is \(p+q-pq-4\) for \(E_8\); for \(E_7\) it is constant.

In \(E_7,\ q=1\), hence the determinant is \(p(4-p)\). In trace coordinates the rank-one boundary can lie on three irreducible divisors \(a=0,\ b=0,\ ab=4\). On each there are points where the augmented matrix \([H\mid L]\) has rank two; examples \((a,b,d)\) are \((0,1,2),\ (1,0,2),\ (1,4,1)\), respectively. Thus rank-one compatibility cuts codimension at least two in the three-dimensional central base. The trace map from the torus is finite surjective, since prescribed eigenvalues are the roots of a monic cubic with a nonzero constant term. These dimension bounds therefore hold through every central ramification locus. A compatible rank-one fiber of \(HY+L=0\) is a line. Its union has dimension at most two and has nondense image in the three-dimensional target. At rank zero \(a=b=0\); all \(d\)-derivatives of the reduced character vanish there, for every \(y,\bar y\). This entire remaining locus maps to \(c_d=0\).

In \(E_8\), the determinant divisor is irreducible in four-dimensional trace space. On \(abde\ne0\) it is given by \((1-p-q)^2-4pq=0\) in coordinates \(a,d,p,q\). The polynomial in \(q\) has nonsquare discriminant \(16p\) over \(\mathbb C(p)\). Its closure has no coordinate-hyperplane component, since no coordinate divides the determinant. At \((a,b,d,e)=(1,1,1,4)\) the two ranks are one and two. Rank-one compatibility therefore has central dimension at most two, also on the finite torus cover. Its line of solutions gives source dimension at most three. At rank zero the equations \(ae=bd=0,\ p+q=1\) say either \(a=b=0,\ de=1\), or \(d=e=0,\ ab=1\). Each has dimension one. Adding two free \(Y\) variables gives at most three again. Both bounds are below the target dimension four.

## Dominance, actual fibers and independence

Away from \(\det H=0\) the derived variables are uniquely determined as regular functions on that open torus. The full target equations are the logarithmic gradient of the resulting rational scalar potential. To verify dominance, evaluate at the identity using all four original derived variables \(X=(x,\bar x,y,\bar y)\). If the original derived Hessian is \(J\) and \(C=\partial_X D\Phi\), implicit differentiation gives the central Jacobian
\[
S=D^2\Phi-C^tJ^{-1}C.
\]
The four-variable determinants, in the displayed ordering, are

| Type | \(\det J\) | \(\det S\) |
|---|---:|---:|
| \(E_6\) | \(64\) | \(108\) |
| \(E_7\) | \(45\) | \(1889568/3125\) |
| \(E_8\) | \(-35\) | \(72900000000/5764801\) |

The identity supplies a dominance test even though its resulting central target need not be centralizer-exact. A dominant map between smooth irreducible varieties of the same dimension over \(\mathbb C\) is generically finite and separable. After shrinking the target it is finite étale and surjective on this open branch. Indeed, localization makes its affine coordinate ring finite over the target; generic freeness and removal of the branch image give the étale assertion. All omitted rank boundaries have nondense image by the preceding calculations. Thus the quotient generic fibers are nonempty finite reduced schemes. This proof uses all four fundamental-character coordinates of the regular quotient. The quotient has a regular representative above each point even on reflection walls. Its smooth pullback to the actual regular fiber adds \(\dim K-\operatorname{rk}G=12\) dimensions. The finite central isogeny preserves this property. [Scheme transfer and regular representatives](GENERAL_CAYLEY_FIBER_CRITICAL.md)

The [exact audit](tools/check_two_a2_boundaries.py) differentiates the four-variable full character independently of the two-variable boundary reduction, verifies a second rational dominance witness in each type, and checks all displayed boundary identities and rank incompatibilities. The exceptional branching rules and regular quotient theorem are background inputs. The exclusion of every rank-drop component over a generic target and its fiber consequence follow from the calculations above. No assertion of literature priority is required.
