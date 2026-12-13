# How much can one see on a single line of targets?

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

## The line theorem

Use the original Springer–Cayley maps of any finite list of distinct strictly dominant weights in one of \(E_6,E_7,E_8\). Take the actual inverse points over the complex ordered Cartan \(V\), identifying the invariant trace targets as in the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md). Write \(G_*\) for its simultaneous permutation group. Fix one scalar parameter \(s\). Drop the finitely many bad target values on the chosen line. Then the following assertions concern the monodromy over **just this one parameter**.

1. Prescribe **any nonzero direction** \(b\). On \(y=u+sb\), for general \(u\) the group is exactly \(G_*\). This includes simple coroot directions.
2. Prescribe **any nonzero point** \(u\), possibly on reflecting, escape or branch divisors. On \(y=u+sb\), for general \(b\) the group is exactly \(G_*\).
3. Prescribe **the origin**. On \(y=sb\), for general \(b\) the group is exactly \(G_0\), the subgroup of \(G_*\) with all rotation sums zero. In E7 and E8 this costs nothing. In E6 one loses precisely a factor \(3^{\dim B^{\rm rot}}\) in group order, including all dependence between different representations.

Here and below “general” means off a proper algebraic closed subset for the fixed finite list and auxiliary choices. The claims hold for the pulled-back inverse problem, even if one uses the full group map along these same Lie targets. Concretely one can hold every coefficient but one fixed in the torus formula and still see the whole classification, with suitable general fixed values. In contrast, measuring only along rays from zero systematically misses some information even in a single irreducible representation.

The same proof gives the analogous assertions for general affine subspaces in place of lines, with one qualification. A general plane or larger subspace **through zero** already gives the full group since it contains a general affine line missing zero. One may see this by parametrizing a general pair of independent vectors spanning a plane and then adding extra vectors. A larger restriction contains the action on that line, after avoiding bad values.

## 1. A normal subgroup argument

Consider a rational base projection \(p:V\dashrightarrow S\) with geometrically integral general fiber. Work over smooth opens where all maps needed as covers are finite étale. The geometric group on the geometric generic fiber is normal in \(G_*\). In function fields it is the image of the subgroup fixing the algebraic closure of \(\mathbb C(S)\) in a separable closure of \(\mathbb C(V)\). Every inertia group of a **horizontal** divisor, meaning one that dominates \(S\), belongs to that subgroup in the permutation action. Indeed the corresponding valuation is trivial on the parameter field, hence trivial on its algebraic closure. Inertia fixes its residue embedding and so fixes that algebraic closure. This argument does not require the cover itself to extend étale along the divisor.

One can pass to general complex parameter values. For clarity take the finite étale Galois cover with group \(G_*\) on the good open. After a finite extension of the parameter field all components over the geometric generic parameter are defined and geometrically integral. Spread out over a finite étale cover of a smaller parameter open. After shrinking, these finitely many components give a disjoint decomposition with nonempty geometrically integral fibers, by constructibility of geometric integrality. This can be checked on open models and then on the original finite étale cover by removing exceptional parameter loci. The group permutes the pieces as before. The stabilizer of a piece is the image on that fiber, since the action on a geometric fiber of the Galois cover is regular. Descent to general complex parameter values therefore preserves the subgroup up to relabeling. Normality removes the conjugacy ambiguity.

Here is what horizontality of the **nonconical** branches gives. Each such branch contributes an odd permutation in just its own packet factor, with zero rotation sums, by branch separation and the odd-degree theorem. If all these branches are horizontal, their normal closure contains \(G_0\).

To verify the last assertion, work one entry at a time. Every packet symmetric group has at least five letters by the size bounds used in the strict theorem. The normal closure projects onto this symmetric group since the projection is odd. It is supported in that one factor and has sum zero. If the packets have size \(p=2\) or 3, the ambient group contains every independent vector of sum zero there. Take an element of the normal closure projecting to a specified transposition of packets \(i,j\). Commuting it with the rotation vector \(e_i-e_l\), for \(l\) distinct from both, gives \(e_j-e_i\) up to sign, as the lifts act on rotations by ordinary coordinate permutations. These differences generate the entire sum-zero module, also when \(p\) divides the number of packets. Thus the normal closure contains all of that factor with zero total, including pure permutations. Singleton packets need just the symmetric-group step.

## 2. Why every prescribed direction works

Each distinguished branch \(B\) is Weyl stable, irreducible and nonconical. It is horizontal under projection parallel to **every** nonzero \(b\). Otherwise the closure of its projection would have dimension at most \(\dim V-2\) and \(B\) would be the whole inverse image of that closure. Translation by the line \(\mathbb C b\) would preserve \(B\). Weyl stability and irreducibility of the reflection representation would then give every translation, impossible.

Likewise \(B\) dominates the directions of lines through **any** fixed \(u\). Otherwise it would be a cone with vertex \(u\), by the same dimension argument. The origin is ruled out by nonconicality. A nonzero vertex gives another, distinct Weyl translate as vertex. Composing dilations with reciprocal ratios about the two vertices gives nontrivial translation symmetry, again impossible. Rational projection from \(u\) is defined generically on \(B\).

It follows that in all three line assertions the group contains \(G_0\). For additional rotations the strict theorem uses columns indexed by linear hyperplanes through zero. Each column is constant across its whole Weyl orbit, since Weyl reflections act trivially on the quotient of the coweight by the coroot lattice. In case 1, at least one member of every orbit is transverse to \(b\). In case 2, at least one member misses \(u\). Both follow because the normals span the irreducible reflection representation. Each such member dominates the line parameter space. Its inertia contributes the corresponding column, giving the entire rotation space.

In case 3 the product of the effective inverses in the adjoint torus for each triple entry is constant on every general ray. Its affine divisor orders are supported on linear hyperplanes, so under scalar dilation it is homogeneous with cocharacter the sum of those orders. This sum is Weyl fixed and therefore zero. Its lift has no monodromy along the ray. Since the displacement of that lift measures the rotation sum, the upper bound follows as well. This completes the proof.

A consequence is that the entire quotient \(G_*/G_0\) comes from the **projective direction of the target**. Over the rational function field of these directions there is no further algebraic constant field in the joint splitting field. More precisely the relative algebraic closure of the direction field inside the splitting field is its projective Kummer extension. Its compositum with \(\mathbb C(V)\) is exactly the joint total extension over \(\mathbb C(V)\), by the geometric generic subgroup calculation. One can dehomogenize each degree-zero monomial norm to construct these projective radicals. The maximal subextension constant on general rays therefore has an elementary Kummer description.

## 3. Fixing any one homogeneous measurement

There is a complementary statement. Choose any nonconstant homogeneous polynomial \(f\) on \(V\), primitive in the sense that its irreducible factor multiplicities have gcd one. Restrict to a general level \(f(y)=c\). Compute the space \(\mathcal R\) of simultaneous Kummer classes of the E6 totals in \(\mathbb C(V)^\times/\mathbb C(V)^{\times3}\), by taking the span of the individual products of linear forms from the [norm formula](STRICT_ARITHMETIC_MONODROMY.md). In other types set this space to zero.

**Level theorem.** The group still contains \(G_0\). It is the full group unless \([f]\in\mathcal R\). In that case it loses **exactly one** ternary quotient. Kill the total character corresponding to any expression of \([f]\) as a linear combination of the individual classes. This condition is well defined since the dual of the total image is exactly \(\mathcal R\). Primitivity makes \([f]\ne0\).

For example fixing the quadratic Killing norm to a general value costs nothing, since this irreducible quadric is absent from the linear products. Fixing the determinant of the 27 to a general numerical value kills just the one cubic character when present. All assertions here apply to general levels for a fixed polynomial. A special nonzero value can be exceptional in the spreading argument.

### Every distinguished branch is horizontal

Here is the only additional branch calculation. Let \(\lambda=\sum a_i\alpha_i\) with \(a_i>0\), and \(A=\sum a_i>1\). For strict E types the latter follows already from dominance over \(\rho\). At a vertex use \(x_i=t^{-\alpha_i}\). Up to constant trace scale and the shared monomial \(t^\lambda\), the target in simple-root coordinates has expansion
\[
                 a(1+\textstyle\sum x_i)-x+O(x^2).
\]
Every simple first step occurs once. The distinguished critical factor has vertex initial form
\[
                      \sum_i a_i^2\prod_{j\ne i} x_j
\]
by the [determinant argument](ADE_REGULAR_DETERMINANT.md), or by keeping the rank-one leading Hessian and one term for each first step. Put \(x=\epsilon u+O(\epsilon^2)\) at a general unit solution of \(\sum a_i^2/u_i=0\). Every such leading vector lifts by smoothness, with a finite change of parameter for monomials if necessary. This factor maps to the distinguished branch.

The images of the leading vectors \(u\) modulo \(\mathbb C a\) are dense. In fact projection has full differential at any real solution with all entries nonzero, since the derivative along \(a\) is \(-\sum a_i^3/u_i^2<0\). Such solutions exist by taking all but the last entry positive. Let \(d=\deg f\), and let \(m\le d\) be the multiplicity of \(f\) at \(a\), including zero. Its first nonvanishing Taylor term factors through that quotient by homogeneity. It is nonzero at the general projected leading displacement. Thus on the target arc the order of \(f\) in \(\epsilon\) is
\[
                              -Ad+m<0 .
\]
A constant measurement on the branch is impossible. This shows horizontality without any general-position assumption on the **choice of polynomial**.

### Only the class of the measurement can disappear

Write \(K=\mathbb C(V)\) and \(D=\mathbb C(f)\). The extension \(K/D\) is regular. Indeed the level one is irreducible by the radial description. Choose a general affine chart of projective directions, write \(y=s b\) there and solve \(s^d=1/f(b)\). The right side has no proper prime-power obstruction for a prime dividing \(d\), by the multiplicities at its projective divisors and the presence of all roots of unity. In other words it is not a \(p\)-th power for any prime \(p\mid d\). Kummer theory gives irreducibility. The chart misses no component, since scaling one into such a missing direction divisor would contradict dimension. Equivalently any component projects with finite fibers to projective directions and hence densely. The geometric generic fiber is obtained from level one by scaling.

A nonzero class \(R\in\mathcal R\) becomes trivial over \(K\overline D\) only if its cyclic cubic field is a base change from \(D\). This follows from regularity, which identifies \(\operatorname{Gal}(K\overline D/K)\) with the full absolute group of \(D\). By Kummer theory \(R\) is represented modulo cubes by some rational function of \(f\), taking an appropriate power if necessary. Factor that rational function over \(\mathbb C\). For \(c\ne0\), the divisor \(f-c\) is smooth by Euler's identity, reduced and disjoint as a divisor from all the homogeneous linear factors. Thus the exponent of every \(f-c\) with \(c\ne0\) is divisible by three. Constants are cubes. The only possible surviving class is a power of \(f\), and its cube root certainly becomes available after adjoining \(\overline D\). This proves the loss assertion. Normality and horizontality give the subgroup \(G_0\) as before, and spreading gives the claimed general numerical level.

For a Weyl-invariant measurement one can work on the unmarked and Lie bases as well. The ordered restriction gives the lower bound, by pullback. The upper bound follows on the common good open from the invariant total products and the same Kummer relation. Indeed if two invariant products agree up to a cube in \(K\), a rational cube root of their ratio is invariant because the Weyl group has no nontrivial character of order three. Pull back along the Lie quotient for that base, whose regular semisimple orbits are geometrically integral.

These restrictions are project deductions from the joint theorem, using standard Galois, Kummer and constructibility facts. The [independent review](STRICT_LINE_AUDIT.md) proves a converse construction. Every desired subspace of the total image can be retained, with its full inverse image of permutations, on a suitably chosen irreducible invariant homogeneous hypersurface. It also gives constructions using several nonzero levels. They determine the image of loops, without asserting that the full covering extends over removed values.

