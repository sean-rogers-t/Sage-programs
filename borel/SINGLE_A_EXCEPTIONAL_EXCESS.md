# Every single type A Levi in \(E_6,E_7,E_8\)

Let \(G\) be simply connected of type \(E_6,E_7,E_8\) and let \(K\) be a proper Levi whose entire derived group has type \(A_j\). For a generic \(h\in\mathfrak z(\mathfrak k)\) with \(Z_G(h)=K\), consider the actual regular-source fiber of the adjoint generalized Cayley map. The table gives its set of excess dimensions after subtracting \(j(j+1)=\dim K-\mathrm{rank}\,G\). The symbol \(\varnothing\) means that the generic regular fiber is empty. A dash denotes a Levi type that does not occur.

| Derived Levi | \(E_6\) | \(E_7\) | \(E_8\) |
|---|---|---|---|
| \(A_1\) | \(\{0\}\) | \(\{0\}\) | \(\{0\}\) |
| \(A_2\) | \(\{0\}\) | \(\{0\}\) | \(\{0\}\) |
| \(A_3\) | \(\varnothing\) | \(\{0\}\) | \(\{0\}\) |
| \(A_4\) | \(\varnothing\) | \(\varnothing\) | \(\{0\}\) |
| \(A_5\) | \(\{2\}\) | \(\{1\}\) for retained \(24567\), otherwise \(\varnothing\) | \(\{0\}\) |
| \(A_6\) | — | \(\varnothing\) | \(\varnothing\) |
| \(A_7\) | — | — | \(\varnothing\) |

The only positive cases in the entire family are the two already known \(A_5\) cases. The \(A_3,A_4\) exclusions arise because one central scaling direction fixes the critical scalar on *every* allowed source point. Nonemptiness starts exactly when this central symmetry disappears. The \(A_6,A_7\) exclusions have a different cause, a unit derivative. This is a classification of all standard embeddings and their conjugates. [Earlier \(A_1\) theorem](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) · [Previous \(A_2,A_5\) classification](SINGLE_A_LEVI_BRANCHING.md)

## The central calculation shared by all ranks

For \(j\ge2\) write \(x_i=\chi_{\wedge^i\mathbb C^{j+1}}\). All exterior constituents are fundamental or trivial, by the root projection norm bound. The internal adjoint equals \(x_1x_j-1\). Completing the endpoint product gives the actual residual equations
\[
P_i(z)=0\quad (2\le i\le j-1),\qquad
c=DQ(z)+\sum_{i=2}^{j-1}x_iDP_i(z),\qquad Q=C-P_1P_j.
\]
Here \(z\) lies on the connected central torus on a finite cover, \(P_i\) is its character on the multiplicity space of \(x_i\), and \(D\) consists of the central logarithmic derivatives. On a generically reduced component \(S\) of the central zero scheme, the dominant-target criterion is that the graph of \(Q|_S\) have finite connected translation stabilizer. Its excess is \(j-2-\operatorname{codim}S\). In the new occupied cases below every central component has the codimension that gives zero excess. Singular intersections, if any, have smaller dimension; multiplying their dimension by adding the \(j-2\) affine coordinates still gives a source subset of dimension below the central target dimension. [Scheme reduction and dominance](SINGLE_A_LEVI_BRANCHING.md)

## One multiplier, the \(A_3\) series

In \(E_6\), use the regular \(SL_6\times SL_2\) decomposition of the adjoint into the two adjoints and \(\wedge^3 6\otimes 2\). Split the defining six-dimensional space as \(z\,4\oplus z^{-2}t\oplus z^{-2}t^{-1}\). Put \(T=t+t^{-1}\), \(W=w+w^{-1}\) for the two \(SL_2\) traces. Multiplying the defining and dual \(SL_6\) traces and expanding \(\wedge^3\) gives
\[
P_2=TW,\qquad Q=-2-(z^6+z^{-6})TW.
\]
Both \(D_zQ=0\) and \(D_zP_2=0\) hold modulo \(P_2\). Consequently every target image lies in \(c_z=0\). This includes the intersections \(T=W=0\) with excess derived tangent directions. [Published \(E_6\) branching input](https://doi.org/10.4213/sm9788e)

In \(E_7\), use \(\mathfrak{sl}_8\oplus\wedge^4 8\), with \(8=z\,4\oplus z^{-1}4'\). Write \(u,v\) for the defining and dual traces of the auxiliary \(SL_4\), and \(B\) for the trace of its \(\wedge^2 4'\). Put \(a=z^2+z^{-2}\). The products give
\[
P_2=B,\qquad Q=(1-a^2)uv+a^2-3.
\]
The six weights of \(B\) are three independent opposite pairs. On their three-dimensional torus the polynomial \(\sum_{i=1}^3(b_i+b_i^{-1})\) defines an irreducible reduced hypersurface with finite translation stabilizer. More generally for \(m\ge3\), multiply this sum by \(b_m\). The resulting quadratic in \(b_m\) has discriminant \((A-2)(A+2)\) for \(A=\sum_{i<m}(b_i+b_i^{-1})\). As a function of \(b_1\) over the field of the other \(b_i\), those factors have disjoint simple zeros over the algebraic closure, since \(m-1\ge2\). Thus their product is not a square. Primitivity and the Laurent polynomial ring give irreducibility. Any connected translation fixing its hypersurface scales the defining irreducible polynomial by a Laurent unit. Its finite support forces that unit to be a constant, and differences of support exponents span the rational character space. The connected stabilizer is therefore trivial. Under a finite isogeny each lifted component maps onto the irreducible hypersurface, so its stabilizer maps into the same finite subgroup; reducedness is preserved by étaleness.

It follows that on the full \(E_7\) central torus the only possible connected stabilizer of a component is the \(z\)-direction. At an auxiliary \(SL_4\) point whose eigenvalues are the four roots of \(X^4+1\), one has \(B=u=v=0\). On the component containing this point the coefficient \(1-uv\) is nonzero generically. Its graph of \(Q\) loses the \(z\)-symmetry, since \(a^2\) is nonconstant. This component dominates. Every hypersurface component has codimension one, so all generic excesses are zero. This proof only needs one occupied component. [Published \(E_7\) exterior-power model](https://link.springer.com/article/10.1007/s13324-022-00677-7)

There is a second direct dominance witness. At that auxiliary four-cycle point take \(z=1\) and the multiplier \(x_2=0\). The coordinates \((u,B,v)\) are étale auxiliary torus parameters. The residual gradient vanishes there. Its Hessian contains a unit pair \(x_2,B\), a pair \(u,v\) of coefficient \(1-a^2=-3\), and the independent logarithmic \(z\)-entry \(D_z^2a^2=32\). Its determinant is \(288\). This proves full target dominance without the stabilizer calculation.

In \(E_8\), for \(D_3\times D_5\subset D_8\subset E_8\), the single \(A_3=D_3\) multiplier \(\wedge^2 4\) is the six-dimensional orthogonal vector character. Its multiplicity-space character is the defining \(D_5\) trace. Equivalently the ten highest-root weights contributing to \(P_2\) are five independent opposite pairs. This time the hypersurface just proved irreducible has finite stabilizer in the **whole** central torus, up to finite isogeny. Thus the scalar graph of each lifted component has finite stabilizer for every \(Q\). A reduced codimension-one component with one multiplier gives excess zero. The half-spin constituents of \(D_8\) affect the two endpoint coefficients and need no assumption about \(Q\) for this argument.

## Two multipliers, the \(A_4\) series

In \(E_6\), write \(6=z\,5\oplus z^{-5}\) in the same \(SL_6\times SL_2\) model. The exterior cube contributes \(W(z^{-3}x_2+z^3x_3)\). The endpoint and central terms then give
\[
P_2=z^{-3}W,\quad P_3=z^3W,\qquad Q=W^2-2.
\]
In \(E_7\), write \(8=z^3\,5\oplus z^{-5}3\). If \(u,v\) are the two fundamental \(SL_3\) traces, the exterior fourth power contributes \(z^{12}x_4+z^4x_3u+z^{-4}x_2v+z^{-12}x_1\). Together with the internal \(\mathfrak{sl}_8\) terms this gives
\[
P_2=z^{-4}v,\quad P_3=z^4u,\qquad Q=-2-z^{20}v-z^{-20}u .
\]
In both groups \(D_zQ,D_zP_2,D_zP_3\) lie in \((P_2,P_3)\). Hence the target's \(z\)-coordinate vanishes on the whole actual relative incidence scheme. In the \(E_6\) case the codimension is one despite two multipliers; the apparent excess cannot occur over a generic target.

In \(E_8\) the complementary regular \(SL_5\) has eigenvalues \(t_1,\ldots,t_5\) of product one. Write \(a,b,c,d\) for their elementary symmetric functions. The two interior multiplicity spaces are its defining and dual modules; the two endpoints are its exterior square and dual. The two internal adjoints give \(ad-2\) besides the eliminated \(x_1x_4\). Therefore, up to duality of labels,
\[
(P_2,P_3)=(a,d),\qquad Q=ad-bc-2 .
\]
The elementary-symmetric map from the determinant-one torus to \(\mathbb A^4\) is finite surjective, since the eigenvalues solve their monic characteristic polynomial. Every component of \(a=d=0\) has dimension at most two by finiteness and at least two by the principal ideal theorem. Every component therefore dominates the \((b,c)\)-plane. Generic distinct eigenvalues give generic reducedness on every component; the collision set lies over a proper subset of the plane. At the ordered fifth roots of unity all four elementary symmetric functions vanish, and they are regular local parameters on the torus by the Vandermonde determinant. Use \(x_2=x_3=0\) at that point. All first derivatives of the residual character vanish. Its full Hessian is nonsingular since \(x_2,x_3\) pair with \(a,d\), and the tangent block on \(b,c\) is the nonsingular Hessian of \(-bc\). This proves dominance at an ordinary source point by étaleness, then one intersects its dense target image with the centralizer-exact open. Every component has excess \(2-2=0\). The possible collision set of central parameters has dimension at most one, yielding source dimension at most three after adjoining both multipliers, strictly less than target dimension four.

## The larger chains and the checks on embeddings

In \(E_7/A_6\), \(E_8/A_6\), and \(E_8/A_7\) the coefficient of \(x_3\) is in each standard embedding a single Laurent monomial with coefficient one. It is an invertible derived partial, so the regular fiber is empty at **all** exact targets. The \(E_7/A_6,E_8/A_7\) maximal cases were already obtained in the [one-dimensional-center theorem](ADJOINT_COEFFICIENT_CONTROLS.md). No \(A_6\) is a proper Levi of \(E_6\), and no \(A_7\) is a proper Levi of \(E_7\).

The [independent root checker](tools/audit_single_a_exceptional_excess.py) takes every \(A_j\) chain of the Bourbaki diagrams for \(j=3,4,6,7\), recovers all exterior highest weights by reflection in the ambient simple roots, and compares the decisive patterns with direct orthogonal projections of the Euclidean \(E_8\) roots. It checks 5, 6, 7 standard \(A_3\) chains and 4, 5, 6 standard \(A_4\) chains respectively, together with the 1, 3, 1 larger chains just described. It additionally constructs conjugacies among all chains for each \(A_3,A_4\) type using longest elements in one-node extensions.

The simple-root computation independently tests the scalar cancellations on *every* smaller \(A_3,A_4\) chain. It finds the central cocharacter perpendicular to the interior weights (\(A_3\)) or their affine differences (\(A_4\)) and differentiates the exact Laurent polynomial \(C-P_1P_j\) obtained from the root packets. Reduction modulo the interior equations in the localized torus ring gives zero in all empty cases and a nonzero remainder for each \(E_7/A_3\) lift. In \(E_8/A_4\) both root models recover five interior weights of rank four and zero sum, the opposite dual packet, every pairwise sum for an endpoint up to dual choice, and every ordered difference for the central root terms. These establish the two independent representations of the same data. Root enumeration alone does not prove dominance or scheme smoothness; the arguments above supply those steps.

Finally the regular Levi quotient is smooth surjective of relative dimension \(j(j+1)\). At exact central targets its regular lifts are regular in \(G\), even if they are nonsemisimple; finite central covers preserve the geometric dimensions. Thus the table concerns the actual group fibers. These statements are project deductions using standard branching and the previous generic-smoothness theorem, without a claim of publication priority. [Transfer to the actual group](GENERAL_CAYLEY_FIBER_CRITICAL.md)
