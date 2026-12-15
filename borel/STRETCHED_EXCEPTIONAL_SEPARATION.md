# Stretched exceptional fundamentals and a character Gram test

## Results

Work over \(\mathbb C\). Start with one fundamental weight \(\nu=\omega_i\). Use the ordinary stretch
\(\lambda=(m-1)\rho+m\nu\), \(m\ge2\).
In \(F_4\) also allow the dual stretch as defined in [the vertex theorem](STRETCHED_VERTEX_SEPARATION.md), with a fundamental input on the dual diagram. Number nodes as in Bourbaki. The cases established here are

* all four nodes of \(F_4\), in both versions,
* all six nodes of \(E_6\),
* all seven nodes of \(E_7\),
* all eight nodes of \(E_8\), including the separate [cubic argument for node seven](STRETCHED_E8_SEVEN.md), [further cubic cases](STRETCHED_E8_CUBICS.md), [two spin boundaries](STRETCHED_E8_SPIN_FACES.md) and [final fifth mark](STRETCHED_E8_FIVE.md).

**Theorem.** For each indicated stretch the vertex branch has just the critical inverses predicted by the center and inversion. In detail use \(D\chi_\lambda\), the log-gradient version of the [Springer–Cayley map](https://arxiv.org/abs/1701.01538) up to trace scalar. Take the effective torus by dividing out the center kernel. Over the general point of its one nonconical branch the entire effective critical fiber consists of one simple fold, with one additional fold in the self-dual even-central-order case. The latter is obtained by inversion followed by the central element acting by minus one.

The effective geometric monodromy on individual inverse points is therefore symmetric, except in the paired case where it consists of arbitrary pair permutations and any even-total flips. Here only \(E_7\) can have that exception. This uses the [simply laced determinant theorem](STRETCHED_ADE_DETERMINANT.md), [two-length determinant argument](STRETCHED_F4_DETERMINANT.md) and [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). The statement gives the group as a function of effective degree, without a new general degree formula.

### Bases and restoration of the center

The effective groups hold on the ordered, unmarked and Lie bases by the [uniform transfer theorem](UNIFORM_MONODROMY_TRANSFER.md). For clarity the same theorem gives these consequences upstairs.

* In \(F_4,E_8\) there is no further kernel.
* In \(E_7\) the stretched central character is nontrivial precisely for even \(m\), or for odd \(m\) and \(i=2,5,7\), by the three nontrivial fundamental central classes. These are the faithful paired cases. Otherwise restore a central order-two kernel. Its shifts have even total by self-duality and all such shifts occur. Thus on the simply connected sheets one gets arbitrary pair permutations with even-total flips throughout, though the source pairing changes.
* In \(E_6\) the Weyl vector is central-trivial. The representation is faithful exactly for \(i=1,3,5,6\) and \(3\nmid m\), giving the same symmetric group upstairs. Otherwise restore central triples. Every triple permutation and every choice of shifts of total zero modulo three occurs. For the self-dual marks 2 and 4 this is exact. For the other four marks with \(3\mid m\), the [ordinary norm test](GENERAL_ROTATION_FORMULA.md) decides if arbitrary total is also allowed. We do not evaluate that test uniformly here.

The compact parity theorems for [regular \(E_7\)](E7_REGULAR_SYMMETRIC.md) and [regular \(E_8\)](E8_REGULAR_SYMMETRIC.md) reach the corresponding groups for **all** regular highest weights in those types. The additional conclusion here on the common domain is that the exact generic fold count modulo deck on the nonconical branch is one.

These are project deductions. The map, Weyl formula, standard highest-weight theory and Weyl quotient are inputs. Below we prove separation using the [Hessian](STRETCHED_HESSIAN_SEPARATION.md) and [cubic](STRETCHED_CUBIC_SEPARATION.md) criteria. All polynomial calculations used as tests or certificates are exact in characteristic zero. No priority assertion is intended.

## Reducing the faces

In each competing chart take the subset of simple roots with finite nonzero root coordinates. The powered input face, after a monomial, is the irreducible Levi character on precisely that subset. Only the connected component containing node \(i\) matters. If it is absent, the input is constant there. Otherwise take the fundamental with the same marked node on that component. Unused coordinates can be dropped in Hessian tests, since the Hessian at a singular zero is just multiplied by a nonzero scalar.

For clarity, the possible proper active diagrams are obtained by taking a proper connected subtree through the marked node. In A they give ordinary elementary symmetric characters. In signed types they give vector exterior columns (primitive in C) or spin and half-spin. The exceptional connected subtrees of the simply laced diagrams here are \(E_6\) obtained on nodes 1 through 6 and \(E_7\) on nodes 1 through 7. The trivalent node with three arms of lengths \(1,1,r-3\) gives \(D_r\), with the two short arms the spin labels when \(r>4\). This leaves the following checks.

### Ordinary and signed columns

In A the elementary polynomial has smooth torus zeros. One proof is to suppose \(e_k\) and all its derivatives vanish. Euler on \(e_k\) and summing derivatives give \(e_{k-1}=0\), and
\(\partial_i e_k=e_{k-1}-x_i\partial_i e_{k-1}\)
then descends the same contradiction to the constant. Passing to the determinant-one torus changes nothing by adjoining a scalar and homogeneity.

For B,C ranks through three and D through seven, the [signed column recursion](SIGNED_COLUMN_RECURSION.md) has a short finite test for a nonordinary singularity. Fix the deficit \(\ell=r-k>0\). A lower rank \(s>\ell\) must have a node of gap at least \(r-s\). At deficit zero the top-column character has no singular zero. For ordinary D fundamental columns use \(k\le r-2\). The exact moment ideals in the checker give no lower-rank exceptions except
\[
                     (D_5,k=3),\qquad(D_7,k=4).
\]
The latter occurs at node 5 of \(E_8\) on deleting 1. See the [fifth-mark proof](STRETCHED_E8_FIVE.md) for its moving Hessian argument. All cases with only ordinary nodes use the finite Hessian test, since isolated algebraic singularities form a finite set.

In the \(D_5\) exception the unique lower core has one pin of each sign and two equal free values with gap one. In trace coordinates \(x_i=t_i+t_i^{-1}\) the free value is zero. Indeed the four-position length-two polynomial has vanishing free derivative only there with these pins. The recursion therefore leaves just the varying family
\((2,-2,0,0,s)\)
up to permutation. The actual five-position character is
\(e_3(x)+4 e_1(x)\).
At these points its two pin trace derivatives are \(4-2s,4+2s\), and the mixed derivative of the two zero traces is \(s\). Thus the log Hessian is nonzero even at \(s=0,\pm2\), which use the finite test. At all other values it is invertible on the first four coordinates. The only possible active vanishing string line is one root joining the two equal free traces, with sign set by the lifts. The Hessian preserves it by reflection. On the three-dimensional orthogonal complement within the first four coordinates the Hessian stays invertible and varies projectively in at most one dimension. The limiting \(\lambda^\perp\) projects onto these three directions because \(\lambda\) is regular on the omitted root. This is the moving complement test at the end of the Hessian proof.

### Spin faces

In B use the product of the plus half-powers. Singular zeros require at least two negative pins. At exactly two, the quadratic part is a nonzero multiple of their product of log displacements, so the projective Hessian is fixed. Three requires the full \(B_3\) face of \(F_4\), or its counterpart on the dual diagram. It has codimension one and radial direction on a root line. In the usual \(F_4\) basis the two terminal fundamental normal directions are parallel to \(e_1\) or to \(e_1+e_2\), so this follows also for the dual choice. The [triple-pin argument](STRETCHED_CUBIC_SEPARATION.md) applies.

For half-spin in D the character is half the sum or difference of the two half-power products. At a point with no pin a cancellation cannot be critical. The log derivatives of the two products divided by their respective values are different in each position by the one-variable formula. With pins, a zero needs pins of both signs. Its differential vanishes exactly when at least two of each occur, since the two products then vanish to those respective orders in disjoint blocks.

If just one block has size two and the other is larger, the projective Hessian is fixed. At two of each, the quadratic term is
\(a z_1 z_2+b z_3 z_4\)
in the four pinned log displacements, with \(ab\ne0\). The four orthogonal eigenlines are the sum and difference root lines in each pair. The only vanishing roots with nonzero Hessian eigenvalue must be on those lines. A root joining opposite pins cannot have powered value one. Hence the four-line test applies, even as \(a/b\) varies.

For \(D_6\) both blocks of size three can first occur in \(E_7\), by removing node 1 and marking 2 or 3. This is a facet with radial direction the highest root \(\omega_1\), which pairs nontrivially with regular \(\lambda\) in any frame. Thus the cubic test applies here too. In \(E_8\) these same two marks require both a \(D_6\) and a \(D_7\) argument. See the [two spin boundaries](STRETCHED_E8_SPIN_FACES.md) for the proof including a possible fourth pin and growth vectors perpendicular to the target.

## A quotient computation for the exceptional face characters

Here we prove a general method for using just the basic irreducible characters to test the projected Hessian ranks. Work on the simply connected torus of an active face group, allowed by the invariant local tests. Write \(X_i=\chi_{\omega_i}\) for its fundamental characters. They give polynomial coordinates on the Weyl quotient, by the orbit-sum basis and triangularity of highest-weight products. Form the polynomial Gram matrix
\[
                        G_{ab}=D X_a\cdot D X_b .
\]
Let \(J_i\) be the ordinary Jacobian, in these quotient coordinates, of column \(G_{*i}\). Use column-vector conventions.

1. The image of the singular zeros of \(X_i\) is **exactly**
   \[
                 V(I_i),\qquad I_i=(X_i,G_{1i},\ldots,G_{ri}).
   \]
   Indeed the gradients span the fixed space of the stabilizer at each point. Any fixed cotangent vector can be prescribed there by an invariant first jet, using interpolation on the finite orbit then averaging. The real reflection metric restricted to the complexified fixed space is nondegenerate. This proves the equality even over complex, noncompact positions. The quotient is finite.
2. At such a zero, with gradient columns \(D_0=(D X_1,\ldots,D X_r)\) and character Hessian \(H\), the chain rule gives
   \[
                 J_i D_0^t=D_0^t H,\qquad
                 J_i G = D_0^t H D_0 .
   \]
   Thus the rank on the right is the rank on the fixed space, which is contained in the orthogonal complement to all powered wall roots required in the [rank test](STRETCHED_HESSIAN_SEPARATION.md). In particular that rank lower-bounds the rank in the test.
3. If \(J_i\) is not nilpotent, then \(H\ne0\), even when all gradients vanish. To see this, the derivation given by the log gradient of \(X_i\) on the torus descends to the vector field \(G_{*i}\). If \(H=0\) it raises vanishing order at every point of this fiber by at least one. The descended derivation is then nilpotent on the first jet space at the quotient point. Indeed for a finite group the local quotient ring embeds in the semilocal finite extension over the orbit, with averaging retraction. The square of the downstairs maximal ideal extends to an ideal containing a sufficiently high power of the ideal of the orbit, by finiteness and equality of radicals. Contract using the retraction. This proves nilpotence also of the linearization.

For reproducibility one computes \(G\) without any polynomial inversion. For each irreducible constituent \(\eta\) of the product \(X_a X_b\), multiply its character, including multiplicity, by
\[
  \frac12(c_\eta-c_{\omega_a}-c_{\omega_b}),\qquad
                    c_\xi=(\xi,\xi+2\rho).
\]
Sum to get \(G_{ab}\). This follows from the radial Laplacian in the Hessian proof by its product rule. The checker builds the fundamental weights with multiplicities via Demazure operators. It computes tensor products by multiplying a shifted Weyl numerator by the other character, folding each term to the dominant chamber with sign and discarding singular terms. Lowering successively from products of fundamental characters expresses each needed irreducible as a polynomial. Strict dominance order decreases in each triangular subtraction.

### The exact tests

Here are the dimension and nonvanishing certificates over \(\mathbb Q\). Dimension \(-1\) means a unit ideal. The ideals cut out the required sets after extension to \(\mathbb C\).

* In \(E_6\) the dimensions of \(V(I_i)\) in node order are \(0,-1,0,2,0,0\). At every dimension-zero entry,
  \[
                I_i+(\operatorname{tr} J_i^a:1\le a\le3)=(1).
  \]
  This supplies finitely many nonzero Hessians, including at all their power lifts up to an irrelevant monomial.
* At node 4 of \(E_6\) write \(A=J_4G\bmod I_4\). Adding its first three diagonal entries to \(I_4\) gives dimension \(-1\). Starting again with \(I_4\), adding the principal minors on \((1,2),(1,3)\) gives dimension zero. Starting with \(I_4\) and adding just the principal minor on \((1,2,3)\) gives dimension one. Thus the fixed-space rank exceeds the dimension of every stratum after partition by rank. In \(E_7\) every actual limiting regular \(\lambda\) under consideration is outside every competing \(E_6\) face span. Indeed enumerate the 56 Weyl images \(w\omega_7\) using simple reflections. For each and every marked \(i\), taking \(h=(\rho,w\omega_7)\) and \(b=(\omega_i,w\omega_7)\), the linear equation \(m(h+b)=h\) has no integer solution \(m\ge2\). The independent rank test therefore applies to the whole singular surface. In \(E_8\) the relevant \(E_6\) is inside the \(E_7\) perpendicular to the root \(\omega_8\), another automatic exclusion.
* In \(E_7\) the dimensions are \(-1,1,-1,1,1,1,1\). Thus marking 1 or 3 gives no new obstruction for \(E_8\). Marking 8 does not activate an \(E_7\) face. Marking 7 requires the [separate singular-curve proof](STRETCHED_E8_SEVEN.md). Marks 2, 4 and 6 are covered by the [further cubic argument](STRETCHED_E8_CUBICS.md).

* Mark 5 needs the [full leading cubic](STRETCHED_E8_FIVE.md), including the inward variable at a point where the first two pure inward coefficients vanish.

These checks exhaust the proper subdiagrams for the stated inputs. Combined with the determinant results they prove the theorem.

## Reproduction and limits

~~~sh
PYTHONPATH=src:tools sage -python tools/check_stretched_exceptional.py --full
sage -python tools/check_stretched_cubic.py
sage -python tools/check_stretched_e8_seven.py
PYTHONPATH=src:tools sage -python tools/check_stretched_e8_cubics.py
sage -python tools/check_stretched_e8_spin.py
PYTHONPATH=src:tools sage -python tools/check_stretched_e8_five.py
sage -python tools/check_stretched_e8_five_alternants.py --full
PYTHONPATH=src:tools sage -python tools/check_stretched_separation_audit.py
~~~

Run here with assertions enabled. These calculations passed. The first script also checks the two-component discriminant identity in the Hessian proof, independently matches the \(E_6\) fundamental weights with Sage's character ring and compares all computed Gram entries with direct log-gradient pairings at two exact rational torus points, including one on root walls. The full option supplies all the reported \(E_7\) dimensions. The smaller run takes just columns 1 and 3 there. The additional node-seven proof gives its own checks.

See the [separation audit](STRETCHED_SEPARATION_AUDIT.md) for the independent checks, including the distinction from compact parity. This settles the indicated single fundamental **inputs**. The resulting highest weights are regular. Even along these rays the argument requires \(m\ge2\), since taking \(m=1\) would change the vertex hypotheses. Multiple marks, arbitrary multiplicities, other regular highest weights and weights on walls require their own arguments for exact fold separation.
