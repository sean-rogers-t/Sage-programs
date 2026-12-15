# Exceptional adjoint inverse monodromy

Overnight session launched late on 2 December 2026, Chicago, with a latest stopping time of 11:15 a.m. CST on December 3. The mathematical stopping condition was reached early. All work stayed local. The [program](INVERSE_SPRINGER_CAYLEY_PROGRAM.md) and [ledger](RESEARCH_LEDGER.md) give prior results. The personal research-loop skill guides successive attempts.

## Question

For the logarithmic gradient of the full adjoint character over the complex ordered Cartan, determine the geometric group on the points of the adjoint torus, then on their simply connected lifts. Compare the simultaneous Weyl quotient and the Lie algebra. Write \(m\) for effective degree. Test symmetric monodromy, including the possibility that it fails. Distinguish a fold at one source point from a branch value with a single ramified inverse.

| Type | \(m\) | Center order | Baseline |
|---|---:|---:|---|
| E6 | 918 | 3 | transitive |
| F4 | 384 | 1 | transitive |
| E7 | 16832 | 2 | transitive |
| E8 | 328320 | 1 | transitive |

Transitivity follows from irreducibility. For E6 and E7 the [central calculation](LOW_RANK_CENTRAL_LIFT_AUDIT.md) gives all rotations with sum zero conditional on full effective symmetry. Audit the transfer to other bases separately. These are repository deductions. No priority claim.

## Initial work

* Seek Frobenius permutations in full-degree E6 quotient fibers at ordered targets, with opposite signs at one prime. Verify candidate parameterizations by direct substitution and smoothness.
* Independently pursue degeneration across adjacent facets and a general Jacobian irreducibility argument. Investigate F4 arithmetic in parallel.
* Transfer successful mechanisms to the larger types. Check every upgrade from arithmetic to geometric monodromy and every boundary divisor.

The completion criterion is the audited classification or a timed report of partial results, gaps and reproducible next steps.

## First checkpoint (historical)

* [F4 arithmetic](F4_ARITHMETIC_MONODROMY.md) gives both parities and a 223-cycle. The [geometric proof](EXCEPTIONAL_GAUSS_WORK.md) also treats E8. Independent review is in progress.
* E6 arithmetic succeeds at 32003. Run the [checker](tools/check_e6_inverse_monodromy.py) which now includes the original samples 1 and 3 by default. The two patterns are (402,516) and (14,313,591). The latter isolates a prime cycle and excludes blocks of size or count 459. An independent degeneration proof is being checked. Also test one isolated fold to determine the branch degree.
* For E7, project from one of the 56 height-one facets. A simple fold of the projective E6 minimal moment map at prime 1000003 moves off its opposite under the height-zero adjoint perturbation. The [work in progress](tools/check_e7_facet_monodromy.py) is verifying all remaining sheets. Finish the simplex test, direct replay and audit before claiming the classification.
* The per-case arguments still need consolidation, independence checks, central and base transfer, and indexing. No new claims have been externally reviewed.

## Resolution

The classification and internal checks finished on December 2, before the overnight cutoff. The [combined replay](exceptional-monodromy-verification.json) passed all 14 scripts under SageMath 9.5. The independent root-axis replay and the repository's 0.22 release audit also passed. The documentation check covered 20 notes. This was the mathematical stopping condition. No further run is scheduled.

The [main theorem](EXCEPTIONAL_ADJOINT_MONODROMY.md) resolves the four remaining effective groups. In every row of the table the group is the full symmetric group on the indicated number of effective points. For E6 and E7 the simply connected group permits all central rotations summing to zero and arbitrary permutations of the blocks. The result holds for the marked Cartan, simultaneous quotient and full Lie targets. These conclusions are internally checked research deductions. External review and priority remain open.

### Independent checks and corrections

* [F4 and E8](EXCEPTIONAL_GAUSS_AUDIT.md). A second Euclidean construction reproduces critical irreducibility and the separation of all nonopposite facet normals. Inversion alone leaves the opposite pair tied. The next height layer distinguishes their actual graphs. F4 has an additional arithmetic proof.
* [E6 arithmetic](E6_ARITHMETIC_AUDIT.md). A separate six-equation check reproduces the two Frobenius patterns and isolates the triple of folds. The first parser attempted the wrong order for the parametrization coordinates. Direct substitution caught the error before any permutation was accepted. The final verifier checks parameter recovery and all equations.
* [E6 degeneration](EXCEPTIONAL_DEGENERATION_AUDIT.md). Connectivity of the whole facet graph did not justify connectivity using only 270 cross ridges. Direct enumeration verifies the required subgraph. Independent forward and inverse Jacobian calculations give the same pole orders.
* [E7](E7_FACET_INDEPENDENT_AUDIT.md). The second calculation starts from a different root realization and reconstructs the invariant polynomials. It leaves base points in the equations and counts simple nonzero eigenvalues. All 28 pairs and 576 simplex tests passed. A scaled cubic from the search was corrected to the unscaled residue 525881. Its nonvanishing and the nonzero shift are what matter.
* [Degree bounds](EXCEPTIONAL_LARGE_TARGET_AUDIT.md). Puiseux valuations exclude faster escape without computing the E6 boundary scheme. The direct root check verifies both normal-axis identities and the E7 volume and Morse inputs. This gives a second way to justify counting all sheets.
* [Arbitrary lifts](POSITIVE_CHARACTER_LIFT_THEOREM.md). The positive real inverse gives a pointwise fixed block at each rational escape hyperplane. Two group arguments show why the product bound is sharp under the effective hypotheses. This extends the ordered result to all connected finite torus isogenies and determines the additional action on Weyl-stable covers in rank at least two.

The main note gives replay commands. The calculations support the mathematical arguments and depend on the hypotheses identified there. The earlier classical classification is an input to the all-type synthesis. No new audit of every classical case or complete literature survey was undertaken in this session.

## Next research decision

Change the representation while keeping the inverse problem fixed. For an irreducible self-dual character, seek a condition on its weights deciding whether the effective action preserves a nontrivial partition of inverse points. Begin with the minuscule and quasi-minuscule families. The defining symplectic example already rules out universal symmetry. A useful first theorem would either construct a genuine intermediate cover from the weights or rule one out and then isolate a transposition. The lifting theorem explains why this effective question deserves priority. This is a proposed future objective.
