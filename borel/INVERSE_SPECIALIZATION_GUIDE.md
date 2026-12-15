# From a generic inverse to numerical targets

**E6 update, 13 December 2026.** The [new guide](E6_ALL_GUIDE.md)
includes arbitrary nonzero dominant integral weights, the exact
rotation totals and [stronger results on ordinary paths](E6_ALL_SPECIALIZATION.md).
The [Kostant line comparison](E6_ALL_KOSTANT.md) treats the effect
of changing just one invariant. The earlier bounds below retain
their original hypotheses.

The [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) answers a question about functions. Continue all inverse solutions as functions of a moving target, or take the normal closure of the corresponding function field. This note asks when the same group is visible in one parameter and in the solutions of **one numerical equation over a number field**.

Throughout, choose a finite list of distinct strictly dominant weights of one split simply connected E6, E7 or E8. Use the original trace normalization. The project deductions below have internal proofs and checks. The arithmetic finiteness inputs are existing theorems. No explicit height cutoff or publication priority is claimed.

## Which line should one use?

| Target \(y\) | What is held fixed | What survives over a general complex line | Exceptional rational parameters on that one line |
|---|---|---|---|
| [Ordered Cartan](ORDERED_CARTAN_SPECIALIZATION.md) | One fixed torus, \(y=a+sb\) | The full inverse group | Finitely many, even through degrees 3, 3 and 4 |
| [Lie algebra](GENERAL_LIE_LINE_SPECIALIZATION.md) | Two general Lie elements \(A,B\), \(y=A+sB\) | Full inverse group and independent Weyl marking | Finitely many, even with parameter degrees bounded as below |
| General affine line in invariant coordinates | All invariant coordinates are affine in \(s\) | Both groups | Finitely many, by Section 2 below |
| [Highest Kostant line](LOW_GENUS_INVERSE_THEOREM.md) | All lower basic invariants | Both groups | Finitely many apart from a possible explicit E6 family |
| [Cartan line through zero](STRICT_LINE_MONODROMY.md) | Direction only | Exactly the zero-total inverse subgroup | The preceding finiteness results do not concern this family |

Each generality condition is for the chosen list. Over number fields the expected group uses the [arithmetic convention](STRICT_ARITHMETIC_MONODROMY.md). If E6 triples occur and cube roots of unity are missing, include one common reversal. The independent marking means the ways of identifying the varying regular centralizer with the fixed torus up to torus conjugation. Its appearance is a separate Galois problem. No factor is added on the ordered line.

### 1. Two particularly useful consequences

**A numerical test of the original torus equations.** On the ordered line one can write down all equations with exactly the weight coordinates of the known forward formula. Once the line is general over a number field, *every* rational parameter outside a finite set realizes the predicted permutations as a Galois group. One proof compactifies the target to projective space and studies all intermediate covers. A [sharper geometric criterion](ORDERED_SECTIONAL_GENUS.md) bounds their degree by four times the genus plus five when their branch tangent hyperplanes move in at least two dimensions.

The [logarithmic differential proof](ORDERED_LOG_RAMIFICATION.md) strengthens this on an ordered line. A single finite set works for all parameters of degrees at most \(3,3,4\) in E6, E7 and E8. On a general polynomial path of degree \(m\) it gives all parameter degrees through \(\lfloor m\,\operatorname{rank}(G)/2\rfloor\). It uses logarithmic forms on the original torus to force high ramification on every intermediate curve. The surface argument and this argument give independent proofs for rational values.

**A uniform statement as the field varies.** On the ordinary Lie line the finite exceptional set can include **all** exceptional parameters of degrees at most \(6,9,15\), respectively, over the chosen number field. The expected group uses the actual parameter field. Multiplying the degree of a general polynomial path by \(m\) allows the same multiplication of the degree bounds. The [proof](GENERAL_LIE_LINE_SPECIALIZATION.md) compares finite branch counts using the invariant grading and applies [Song and Tucker, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf) to every proper coset field. The [independent argument](GENERAL_LIE_LINE_AUDIT.md) also treats maps from other curves and interpolation at prescribed targets with prescribed derivatives.

For any of the first three rows, the full geometric group survives **every** rational or elliptic change of parameter after choosing the general line. In arithmetic one can also insist that the geometric part of the group remain full after adjoining any one fixed auxiliary number field containing the forced constants. This gives infinitely many specializations with linearly disjoint splitting fields over the forced constants. The finite exceptions can depend on the auxiliary field.

### 2. Why an ordinary line in invariant coordinates has no cubic exception

Choose any homogeneous basic generators. For the arithmetic conclusion use generators, line and section defined over the chosen number field. A general affine line in that coordinate space gives the entire group, since the special highest line does. Use the compact loops and spreading argument of the Lie line proof. In every proper coset action of degree \(n\) its finite ramification is at least that on a general highest line. Indeed each irreducible branch equation has ordinary total degree at least its degree in the highest variable. A general affine line meets it that many times with the same permutation index. This finite contribution alone need not preserve the highest-line genus, since the place at infinity could change.

Here is a genus argument that handles infinity. Smooth projective coset curves on general lines specialize to contain the corresponding highest-line curve up to birational equivalence as a component after semistable reduction. In detail, deform the highest line over \(\mathbb C[[t]]\) by adding \(t\) times general constants and slopes. At the generic point of its special parameter line the global torsor is étale and has connected residue cover with the whole group. The same holds for each associated coset cover with its given degree. The resulting discrete valuation has residue exactly the function field of the highest-line coset curve. This remains true after any finite extension of the constant series field, by the same étale model. Apply the genus comparison by semistable reduction and resolution of the parameter pencil from [Section 2 of the low-genus proof](LOW_GENUS_INVERSE_THEOREM.md). Thus a quotient of genus at least two on the highest line retains genus at least two. This argument applies to general complex lines because genera stabilize on a common nonempty coefficient open by spreading the finitely many smooth projective curves.

There is also a direct topological proof of the comparison. On the special projective line surround all bad values, including infinity, by disjoint small disks with good boundaries. A sufficiently small change to a general line preserves all boundary monodromies up to labeling. The permutation on each boundary is the product of the new local permutations inside, also in each coset action. Its index is the minimal number of transpositions needed, hence subadditive. Summing and using Riemann–Hurwitz proves the required genus inequality including at infinity. The general genera are constant on a common open as above.

The only possible exception is the E6 cubic. In any homogeneous generators the determinant \(\Delta_{27}\) has ordinary degree at least four. In the [adapted generators](E6_DETERMINANT_COORDINATES.md) the coefficient of the highest variable is proportional to \(X_5^3\). The degree-five coordinate can only rescale, and a triangular change rescales the coefficient of the highest variable. Irreducibility then gives at least four distinct simple zeros on a general affine line. The resulting connected cube-root cover has genus at least two. This finishes the third row of the table by Faltings, as in the other proofs. It applies to the corresponding generally **nonlinear** paths obtained by lifting this line through the Kostant section.

### 3. The precise exception on the highest Kostant line

Only one field can cause infinitely many losses. In E6 compute the simultaneous rotation sums. If some linear combination of their Kummer characters isolates the minuscule hyperplane orbit, the splitting field over the forced constants contains
\[
                   \sqrt[3]{\Delta_{27}(y)},\qquad
             \Delta_{27}(y)=\det(d\pi_{\omega_1}(y)).
\]
On the highest line the determinant is affine linear. A rational parameter with nonzero **cube value** loses that one quotient. Outside a finite set this is the sole loss. Retain the actual leading scalar when testing cubes. The corresponding cover is rational on the highest line, whereas on a general Cartan or Lie line it has genus 25. This explains how three different numerical behaviors can coexist with the same generic inverse group.

This is a finite-exception theorem. It cannot certify any particular small rational parameter without further work. The [prescribed cubic construction](PRESCRIBED_CUBIC_SPECIALIZATION.md) and [spectral curve application](HIGHEST_LINE_PULLBACK.md) illustrate uses of the special family. The [first marking genus](WEYL_LINE_GENUS.md) and [second marking genus](WEYL_SECOND_GENUS.md) distinguish losses of Weyl information from losses of inverse permutations.


The [exact calculation](tools/check_exceptional_specialization.py) reconstructs the root and facet counts from the diagrams. It gives rational witnesses for simple zeros of the same cubic radicand, yielding genera \(0,3,25\) on a highest line, an ordinary line in the adapted invariants, and an ordinary Cartan line, respectively. This checks the cubic calculation alone. The witnesses need not satisfy the other generality conditions of the group theorems.


For comparison, on an ordinary **Lie** line including marking, the [exact smallest genus](GENERAL_LIE_LINE_SPECIALIZATION.md) of a nonbase intermediate field is 25 if the E6 cubic occurs. Otherwise it is the Weyl sign genus, respectively 35, 62 or 119. Thus a marking loss can be the first possible geometric change even though all inverse permutations survive it.

### 4. What this means after reduction

The [point-count law](INVERSE_POINT_STATISTICS.md) gives exact limiting probabilities of hitting a target, counts of rational solutions and tests for having just one Frobenius orbit. It uses the same rotations that occur in complex continuation. For triples in E6 the answer also feels whether Frobenius reverses the center. There is a [separate application to all five exceptional adjoint maps](ADJOINT_ORDERED_SPECIALIZATION.md). Those arithmetic ranges use earlier adjoint branch degrees and a distinct transposition argument.

