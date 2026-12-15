# An exact highest-weight decision for regular A, D and E

**Later results.** The [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) gives stronger sign theorems. All strictly dominant E6, E7 and E8 entries and arbitrary finite lists are covered by the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md). The determinant hypothesis below has also been proved throughout strict [B and C](BC_SPECIAL_END.md) and [F4](F4_UNRESTRICTED_DETERMINANT.md). For subsequent branch and packet sign proofs see [signed types](SIGNED_JOINT_BRANCH.md) and [F4](F4_JOINT_BRANCH.md). The [strict type A proof](A_STRICT_SECOND_GUIDE.md) now gives all remaining strict packet signs independently. The decision below remains useful on walls after a separate proof of its group hypotheses.

## Result

Use the simply connected group over \(\mathbb C\). Fix the [Kostant–Michor trace normalization](https://arxiv.org/abs/math/0109066), with derivative the identity at the group identity. Take any finite list of strictly dominant integral weights for that group. We address the simultaneous permutations of the generic inverse points, including one weight as a special case. The result is effective in the mathematical sense of a terminating decision. The final determinants may be very large. The issue at this stage was whether a genuine odd permutation on deck orbits can be missing in this range. The later results cited above supply those permutations.

Take rank at least four. The theorem holds for **every such list in simply laced types**. In other types it holds whenever the one-divisor hypothesis of the [double-transitivity theorem](DOUBLE_TRANSITIVITY_THEOREM.md) is proved for each selected representation. For ranks at most three use the stronger direct [rank one](A1_JOINT_MONODROMY.md), [rank two](RANK_TWO_JOINT_MONODROMY.md) and [rank three](RANK_THREE_JOINT_MONODROMY.md) answers instead.

* Identify duplicate weights and dual weights with even central order. This uses actual maps over the same normalized target. If several levels are taken, use the simply connected calculation and project. Under the dual identification, transport labels by inversion and a central minus sign. Distinct duals of odd order remain separate.
* For each remaining weight use the deck group \(D\) and number \(p\) of free orbits from the [general deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md). Concretely compute the simply connected inverse degree \(N\) as the dimension of the generic inverse algebra, or by any applicable degree formula. Put \(p=N/|D|\). The group \(D\) consists of translations by the representation kernel \(C\), together with their compositions with a lifted central inversion when the weight is self-dual of order two modulo roots. The latter extension is generalized dihedral.
* Use the whole product of the wreath groups \(D^p\rtimes S_p\) on these inverse sheets, with shifts commuting with the deck actions. Map it to the finite abelian group
\[
              B=\prod_{\lambda}\big\{\,\{\pm1\}\times D_{\rm ab}\,\big\}
\]
  by the permutation sign **on the orbits** and the total of shifts, taken in the abelianization, for each weight.
* The answer is the **full inverse image** of a subgroup of \(B\). The radical test below computes this subgroup by ordinary multiplication determinants, rational factorization over the algebraic constants and a Weyl test. This determines the exact permutation group on the ordered Cartan, simultaneous quotient and Lie algebra bases.

Thus the only residual work per input is abelian. In the center-free cases for one representation the test is just whether an explicit determinant is a square. For example it decides between \(A_p\) and \(S_p\) for **every regular \(E_8\) highest weight**. It does not assert the answer is always symmetric or isolate every ramification point. The distinction matters for both complexity and geometry.

## Where the large normal subgroup comes from

These are research deductions. The gradient expression is [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538). The individual lower bound combines four logically separate results.

1. For every strictly dominant weight in A, D and E, the [determinant proof](ADE_REGULAR_DETERMINANT.md) leaves one reduced irreducible critical divisor after removing factors contracted into lines. The vertex construction gives a nonconical ordinary fold. This does not count all folds sharing that value.
2. The [log residue argument](DOUBLE_TRANSITIVITY_THEOREM.md) extracts a two-letter difference seen by all orbital matrices, hence double transitivity. In that argument other inverses with simultaneous folds are allowed.
3. The [alternating theorem](REGULAR_ALTERNATING_THEOREM.md) combines the classified list of doubly transitive groups with the independent permutation actions visible on particular subsets at the vertex. The degree bound excludes all alternatives except alternating and symmetric. In particular \(p\ge10\), well past the small-degree group exceptions.
4. The [lift theorem](ALTERNATING_DECK_LIFTS.md) gives **every shift of trivial total** and all even permutations on deck orbits. Its group argument uses transitivity and that generators can be chosen each fixing a sheet. For the nonconical meridian a simple vertex solution persists alongside the selected double root. For conical meridians use the local section at zero and scaling. This establishes the fixed-sheet input without assuming single transpositions.

For several weights the [rational rigidity comparison](JOINT_MONODROMY_RIGIDITY.md) and the simultaneous argument of the lift theorem give the direct product of those lower groups. In particular no further diagonal identifications of the alternating actions are possible. The lifts prove that the kernel of the displayed map to \(B\) is available, even over the ordered base. All deck operations here commute with Weyl transport. Enlarging the base action cannot leave the stated ambient product. This proves the full inverse image assertion once its abelian image is known. It also proves that on individual inverses the only proper invariant partitions are given by deck subgroups, by the spare-position argument in the [uniform transfer note](UNIFORM_MONODROMY_TRANSFER.md).

## The radical test

Use rational functions over the complex numbers, with all data constructible over algebraic numbers. Denote the ordered field by \(K=\mathbb C(\mathfrak t)\). Work on a common free marking and finite étale open. Denote the simply connected generic inverse algebra of one map by \(E/K\). Present it by the Laurent equations \(F(t)=h\), using a weight basis and the trace-normalized gradient. It is finite separable by generic finiteness and characteristic zero. The identity is étale and the torus is irreducible. One can compute a basis and multiplication matrices by elimination, with separate inverse variables enforcing the torus units. Take \(E_0=E^D\) by linear invariants. It has dimension \(p\).

**Permutation sign.** Choose a \(W\)- and \(D\)-invariant Laurent polynomial \(f\) separating the \(p\) orbit labels on the generic inverse. Take the discriminant \(R_{\rm perm}\) of its multiplication polynomial on \(E_0\). A Vandermonde root changes by exactly the sign of the permutation of these labels.

**Total shifts.** For each character \(\chi\) of \(D_{\rm ab}\) needed, of order \(l\), choose a nonzero \(W\)-invariant Laurent eigenfunction \(f_\chi\) with
\[
                  f_\chi(d t)=\chi(d) f_\chi(t).
\]
Take
\[
                R_\chi=\operatorname{Norm}_{E_0/K}(f_\chi^l).
\]
A distinguished \(l\)-th root is the product of \(f_\chi\) on one representative per orbit. It changes by exactly \(\chi\) on the total shift, using right multipliers in left deck coordinates. If using inverted shift labels, invert the character convention consistently. There is no permutation sign for this product.

All these choices exist. The finite commuting groups act on the torus. A general marked inverse has trivial stabilizer under their product, since a fixing Weyl element would fix the general target. Moreover different deck orbits over that same target are not identified by adjoining the Weyl action. Interpolate Laurent functions on the finite sets over a general **complex point** of the target, then average or take the specified character projection. Nonvanishing and separation there imply the corresponding generic conditions. For computation enumerate combinations of orbit sums or projected monomials over algebraic numbers until the invariant discriminant or nonzero eigenfunction test succeeds. The bad conditions are proper polynomial conditions on finitely many coefficients, so such enumeration terminates. Every displayed radicand is in \(K^W\) by construction, on the actual common base.

**Recovering all relations.** For each character of \(B\) write its value as a product of the elementary characters above (one possibly trivial character of the shift group per factor suffices). Let \(l_i\) be their orders, \(R_i\) their radicands including the order-two sign factors, and \(L=\operatorname{lcm}(l_i)\). Omit trivial factors. Form
\[
                         R=\prod_i R_i^{L/l_i}.
\]
The joint character is trivial on continuation precisely when \(R\) is an \(L\)-th power in the base field. Indeed the product of the distinguished roots is an \(L\)-th root with exactly that transformation law. All other roots differ by constants. For powers of elementary characters raise their roots accordingly. For the ordered test factor numerator and denominator in the factorial polynomial ring over algebraically closed constants. All orders must be divisible by \(L\). For the unmarked test, when that holds take a rational \(L\)-th root and check invariance under each simple reflection. Constant choices make no difference. This extra condition is essential. The Lie test equals the unmarked test by geometric integrality of the generic conjugacy orbit, simultaneously for all weights.

Intersect the kernels of the characters found trivial, inside \(B\). Finite abelian duality gives exactly the desired image. This procedure includes possible relations between a sign and a shift. Testing the individual projections alone would not suffice. Different choices of eigenfunctions or primitive polynomials change none of the tests.

## Shortcuts and the open question

The [total rules](UNIFORM_MONODROMY_TRANSFER.md) usually dispose of many of these factors before forming any determinant. For example an unpaired self-dual simply laced input has zero translation total on both bases. The orbit sign still needs a proof or a square test when no isolated transposition is known. If the interior branch has an odd number of matching transpositions on deck orbits, the corresponding meridian gives odd sign with zero total, independently of all other signs whose covers are unbranched there. For one input this immediately decouples that sign from the total. In a paired case the character detecting just the inversion return uses the *internal* pair exchange parity. It is distinct from the permutation sign of the pairs.

The original target was to prove directly that the nonconical meridian is odd on deck orbits for every regular weight, or exhibit an even case and analyze its conical sign. The later strict results give the odd meridians. Oddness alone gives the full single-input symmetric answer with the already determined totals. Proving one matching transposition is stronger and remains geometrically important. Neither is needed for the alternating bound or the terminating classification above. Practical computation of the radical tests in the largest degrees is a separate problem.

## Explicit generators by valuations, including reflection return

Here is a simpler implementation of the radical decision. It also computes the indicated **abelian projection alone** whenever the same commuting deck description holds, even without alternating containment. In the latter situation taking the full inverse image would require a separate lower bound.

**Choice of functions.** For the orbit sign take the actual character \(\Phi\) when unpaired and \(\Phi^2\) when paired. The [primitive element theorem](CHARACTER_PRIMITIVE_ELEMENT.md) proves separation on deck orbits in both cases. In the second case \(j\) negates \(\Phi\), so a repeated square could only come from the same effective pair.

For a shift character use the following orbit sums on the simply connected torus. Every character on a subgroup of the finite center extends to the center (successively take roots of its values), and every central character comes from a weight. Pick such a weight \(\mu\) and write \(A_\mu=\sum_{\nu\in W\mu}t^\nu\).

* When unpaired, extend the desired character of \(C\) arbitrarily and take \(A_\mu\).
* When paired and \(-1\in W\), extend the character of \(C\) prescribing its value also on the chosen \(z\) to be the desired sign of \(j\). This is possible since the center has exponent at most two and \(z\notin C\). Again take \(A_\mu\).
* When paired and \(-1\notin W\), choose the extension of the desired character of \(C/2C\) arbitrarily. Choose \(\mu\) dominant with \(W\mu\ne-W\mu\) in that class. One can add a sufficiently large multiple of a regular root-lattice weight moved by opposition. For the desired sign \(\epsilon\) take \(A_\mu(t)+\epsilon A_\mu(jt)\). The supports are disjoint and the two restrictions to \(C\) agree since they are self-inverse.

Thus none of these choices requires a search over generic separating functions.

**Read the residual group one prime at a time.** Use cyclic character coordinates for the abelian output, including each orbit sign as an order-two coordinate. Let \(l_i\) be their orders and let \(R_i\) be their rational functions from the radical construction. Each \(R_i\) is Weyl invariant. Identify an \(l_i\)-th root of unity with the corresponding residue modulo \(l_i\), using positive complex orientation. Form vectors in \(\prod_i\mathbb Z/l_i\) as follows.

1. For every distinct irreducible affine polynomial divisor \(H\) of a numerator or denominator on the ordered target take
\[
                         v_H=(\operatorname{ord}_H R_i)_i
\]
   in **integers**. The reductions of these vectors generate exactly the ordered abelian image.
2. For the unmarked and Lie answers add \(v_H/2\) for each root reflection hyperplane, using zero for a missing row. Divide before reducing. These are integral because each invariant function is even in a transverse coordinate to that wall. It suffices to take a representative of each length.

Indeed a small meridian multiplies each radical by precisely the indicated root of unity. The complement of finitely many divisors in affine space has fundamental group normally generated by meridians, by filling loops with general transverse disks. All additional removed divisors with zero orders act trivially here. For reflection return choose a half turn in a transverse coordinate. Locally the other factor of \(R_i\) is an even unit with a single-valued local root. Closing by the reflection contributes no further comparison factor, since the chosen functions are Weyl invariant, including the functions whose ordered Vandermonde or product defines the distinguished radical. More explicitly, Weyl transport evaluates them on the transported sheets with the same values. Returning the labels then gives precisely the permutation sign or deck product being measured. Reflections generate the marking quotient. This proves both rules. Equivalently the reflecting parameter downstairs is the square of the transverse coordinate, so the corresponding downstairs orders are half the upstairs ones.

This gives a single integer lattice computation for a whole list. Adjoin the diagonal rows \(l_i e_i\) to the rows above. The index of their row lattice in \(\mathbb Z^s\), for \(s\) cyclic factors, is the index of the abelian image. Use Hermite or Smith reduction for membership or index. In particular forgetting the marking enlarges that image by a factor at most two in simply laced types and at most four otherwise. In the simultaneous alternating range this bounds enlargement of the **whole** group as well. Equality of the bases' answers is exactly membership of the extra rows in the original row lattice.

### Two direct checks on actual maps

These small checks only concern the abelian projection. Suppress the nonzero trace scalar in each separate rank-one calculation. For the fourth symmetric power of \(SL_2\), put \(x=t^2\). The translation sign uses \(t+t^{-1}\). On the effective inverse the equation is
\[
                  4x^4+2x^3-hx^2-2x-4=0 .
\]
The norm of \((x+1)^2/x\) is \(-h^2/16\). Thus the ordered rotation is trivial but the Weyl return at \(h=0\) is nontrivial. Directly the product root is proportional to \(h\), which changes sign under the Weyl reflection.

For the third symmetric power put \(u=t-t^{-1}\). The quotient by \(j:t\mapsto-1/t\) has equation \(3u^3+10u=h\). The norm of \((t+t^{-1})^2=u^2+4\) detects internal flip parity. For the orbit sign use the cubic discriminant, since changing the separating element multiplies a discriminant by a square. Here \(u\) itself changes sign on Weyl return, so for the **unmarked** orbit sign use an invariant separator, for example \(u^2\) (generically distinct since the cubic has no opposite roots at nonzero \(h\)). The two ordered signs have different simple finite divisors, hence are already independent. This illustrates both the need to distinguish the signs and the importance of using invariant functions in the half-order rule.


```python
import sympy as sp
x, u, h = sp.symbols("x u h")
p = x**4 + x**3/2 - h*x**2/4 - x/2 - 1
assert sp.simplify(sp.resultant(p,(x+1)**2,x)/sp.resultant(p,x,x) + h**2/16) == 0
q = u**3 + 10*u/3 - h/3
norm = sp.factor(sp.resultant(q,u**2+4,u))
disc = sp.factor(sp.discriminant(q,u))
assert sp.expand(9*norm-h**2-16) == 0
assert sp.gcd(norm,disc) == 1
assert all(sp.degree(sp.gcd(g,sp.diff(g,h)),h)==0 for g in (norm,disc))
```
