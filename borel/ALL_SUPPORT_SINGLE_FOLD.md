# A single large-weight vertex fold on every E support

**Project theorem.** Fix the simply connected group of type E6, E7 or E8 over the complex numbers. There is a finite set of dominant weights outside which the following holds for every nontrivial irreducible representation. On the effective torus, the logarithmic gradient of its character has a nonconical branch divisor with one general critical inverse modulo deck. It is an ordinary fold. More explicitly there is exactly one effective critical inverse there unless the representation is self-dual of even central order. In that case there are exactly two, exchanged by inversion followed by the effective central element acting by minus one.

The torus Springer–Cayley map differs by the trace normalization and the identification via an invariant form. Thus a general meridian of that divisor gives one transposition on the packets of inverse points, also for the original map. On the simply connected torus restore all central translates over each effective point. The assertion concerns a selected branch, which can depend on the weight. The possible finite exceptional set has not been enumerated and is not known to be nonempty.

## Proof map

In Bourbaki numbering, partition the nonempty supports (nodes with positive Dynkin labels) as follows.

* Three or more nodes are covered by [multi-active rigidity](MULTI_ACTIVE_SINGLE_FOLD.md), in fact for every irreducible crystallographic type. Uniform inactive letters give a reciprocal linear slice of the first critical determinant. A comparison forced to be monomial can be differentiated on that slice and then separated by the independent active masses.
* For two nodes use [an adjacent active edge](ADJACENT_ACTIVE_SINGLE_FOLD.md) if available. Otherwise use [one common-end inactive chain](ONE_CHAIN_SINGLE_FOLD.md) when present. In E types a weight with two positive labels cannot be root-parallel. The remaining pairs are [two leaves](E_TWO_LEAVES_SINGLE_FOLD.md), and in E8 [nodes 5 and 8](E8_LAST_TWO_SINGLE_FOLD.md). Here an explicitly chosen axial quadratic stays nonsplit after power substitutions.
* A single internal active node leaves an eligible common-end chain. For a single leaf use [first-layer transfer](FIRST_LAYER_TRANSFER.md), which imports the particular residual minuscule determinant results listed there. That proof also handles the adjoint rays, on which the leading normal annihilates a root.

This gives all \(63,127,255\) nonempty supports respectively. Each proof permits at most finitely many weight exceptions *within its stated domain*, including sequences where some positive labels stay bounded. The finite union gives the theorem. [An additional comparison](UNRESTRICTED_VERTEX_COMPARISON.md) discusses distinct representations and joint signs.

## Common dependencies and review priorities

The representation inputs are the character formula, the torus description of the map and standard root-system facts. The single-fold statement is our deduction. The diagram checks and symbolic discriminants are reproducible in the linked notes. They do not by themselves certify the asymptotic theorem.

1. The [one-wall](ONE_WALL_SINGLE_FOLD.md) and [adjacent-active](ADJACENT_ACTIVE_SINGLE_FOLD.md) notes classify competing growth orders. To dispose of an exceptional growth vector one needs a genuine loss of dimension on the competing side, or a direct contradiction. Merely tracking one preferred face would be insufficient.
2. The high-degree exclusion after dimension loss uses [bounded curves](SINGLE_FOLD_GENERIC_WEIGHTS.md), [successive approximations](SINGLE_FOLD_SURROGATE.md) and [unit propagation](SINGLE_FOLD_UNIT_PROPAGATION.md) in their wall versions. Uniformity of the graph and discrepancy bounds as the labels vary deserves particular attention. The [earlier independent review](SINGLE_FOLD_INDEPENDENT_REVIEW.md) concerns the strict case.
3. The new proofs of multi-active rigidity and the last pairs use [formal phase transfer](FORMAL_PHASE_TRANSFER.md). Important checks are finite preparation for a possibly multiple competitor, uniform separation of all formal orders, curve valuations and the use of limiting components. The two-leaf note treats resonant limits explicitly. In the multi-active argument one specializes a monomial graph on an étale power cover, without assuming smoothness of the competing support.
4. These are working mathematical proofs subject to review. The existence of this meridian by itself does not give symmetric monodromy. One still needs to show that its conjugates connect the packets or supply a separate large-group argument, and then analyze lift totals. The [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md) is stronger about the permutation groups on its domain and has no weight-size exception there.

## Where a proof should go next

The [primitivity reduction](PRIMITIVITY_SUFFICES_E.md) addresses the lifting question just mentioned. It shows that for a list of sufficiently large E weights, **ordered primitivity on packets in each entry alone** is equivalent to the full joint symmetric answer with the computable total restrictions. Indeed it rules out constant shifts by comparing an extended coloring at the identity and at a special Weyl-related point over zero, then uses independent large signs to recover the joint group. Thus excluding intermediate fields on the packet quotient is the remaining geometric target for that result. This reduction does not eliminate finite exceptional weights in the single-fold theorem.

