# Almost every algebraic target of bounded degree on an ordinary Lie algebra line

See the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md) for the distinction between target families. Section 5 of the [audit](GENERAL_LIE_LINE_AUDIT.md) extends the polynomial argument to curves and prescribed jets.

## Statement for the original maps

Take a split simple simply connected group over a number field \(k\), of type E6, E7 or E8. Work with any fixed finite list of distinct strictly dominant irreducible representations. For a general pair \(A,B\) in the Lie algebra, consider
\[
       \theta_\lambda(g)= A+sB
       \quad\text{for every entry }\lambda.
\]
Use actual inverse points. Include the simultaneous Weyl marking of the regular semisimple target, that is, all ways to identify its centralizer with the fixed torus by conjugation. General means a nonempty Zariski open depending on the finite list. Choose \(A,B\) over \(k\) in this open.

**Theorem.** For **all but finitely many** algebraic parameters \(s\) in the following ranges the specialized splitting group over \(k(s)\) is the entire [arithmetic group](STRICT_ARITHMETIC_MONODROMY.md) for that constant field, times the independent Weyl group.

| Type | Highest basic degree \(h\) | Allowed degree \([k(s):k]\) |
|---|---:|---:|
| E6 | 12 | at most 6 |
| E7 | 18 | at most 9 |
| E8 | 30 | at most 15 |

The finite exceptional set is common to all extensions in that range. It includes any excluded bad parameters. We do not know it effectively, and the bounds are sufficient. In particular over the rationals almost every **rational** parameter on one such line works in the literal sense of finitely many exceptions. In E6 with central triples the common reversal is present exactly when the field of definition of the parameter lacks the third roots of unity. There is no infinite cube exception on a general Lie line. The special [highest Kostant line](LOW_GENUS_INVERSE_THEOREM.md) can have one.

**More generally** take a general polynomial path \(A_0+s A_1+\cdots+s^m A_m\) of degree \(m\ge1\). Multiply all three degree bounds by \(m\). Thus for any desired bound there is a single rational family simultaneously controlling every number field of that bounded degree in the sense above.

**Avoidance.** Fix any finite extension \(E/k\) containing the required constants (adjoin \(\mu_3\) if there are triples). For all but finitely many of the same parameters the whole geometric group with independent marking is still realized over \(E(s)\). One may consequently choose infinitely many rational specializations whose combined splitting fields, including the marking, are linearly disjoint over the forced common constant field. Inductively include the previous fields in \(E\). No disjointness claim holds by this proof if the extra extension is chosen freely after seeing the parameter.

The statement is a project deduction using two families of inputs. The project input is the [highest-coordinate theorem](INVARIANT_LINE_MONODROMY.md) and, for the stated range, the classification of genus-zero subfields on that line. The arithmetic input is the **published theorem of Vojta and Song–Tucker** specified in Section 3. The new comparison in the argument is a uniform lower bound on the ramification of every intermediate cover, from the grading on the adjoint quotient. There is a shorter independent route to smaller bounds. We make no novelty claim.

## 1. From one special line to general paths

Work geometrically first. Write \(p_j\) for homogeneous coordinates on the adjoint quotient, subscripted by invariant degree. Let \(\Gamma\) be the simultaneous group on the inverse points and the marking, a direct product by the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) and ordered comparison. On a suitable quotient open this is represented by a connected finite étale torsor. Pulling it to a regular semisimple Lie target gives exactly the action we want. One can diagonalize, transport all solutions and forget the diagonalization, since any two choices differing by the centralizing torus induce the same action on solutions.

A general highest line, fixing the lower \(p_j\) and varying \(p_h\), realizes all of \(\Gamma\). By the Kostant section this happens on a specific kind of affine line in the Lie algebra. It follows also on a general polynomial path of every degree \(m\). Here are details of this implication. In the complex parameter space of coefficients, the special affine line is allowed by taking the higher coefficients zero. Finitely many compact loops in its good open give generators of \(\Gamma\). For nearby coefficients those loops still avoid every excluded locus, and the paths in the torsor give the same generators after a common relabeling. On a dense Zariski open in coefficient space the connectedness of the restricted torsor is constant. For instance, off the discriminants and leading-coefficient zeros for the finite bad set on the parameter line (take its generic **reduced** polynomial), punctures move locally without collision. The fundamental groups identify locally, and so do their images up to conjugation by transport in the torsor. Remove any additional exceptional coefficient loci needed for this description. This open is connected and meets the above Euclidean neighborhood. Thus the group is full generally. This proof does not assume a smooth compactification over the degenerate path.

Fix any proper subgroup \(H<\Gamma\), and let \(n=[\Gamma:H]\). On each path let \(C_H\) denote the smooth projective curve given by the corresponding coset cover. Use the same subgroup in the global torsor, up to conjugation. In particular all these curves are connected on both families under consideration. For a finite affine branch divisor \(D\) in the quotient write \(b_D(p)=0\) for its reduced irreducible equation and \(i_D\) for the permutation index on \(\Gamma/H\) of a local meridian. The index is \(n\) minus the number of cycles, including fixed letters. It can be zero.

On a general highest line the finite ramification degree of the coset cover equals
\[
                 R_{\rm high,fin}=\sum_D i_D\deg_{p_h} b_D.             \tag{1}
\]
Indeed vertical divisors are missed. Every other divisor is met transversely in the indicated number of distinct points, away from all other divisors and all lower-dimensional exceptional sets. This is a characteristic-zero statement. One can enlarge the list of excluded divisors with index zero.

Pull \(b_D\) back to the Lie algebra. It is still irreducible and reduced. Each irreducible factor spans a line fixed by the connected conjugating group, hence is invariant since this semisimple group has no characters. A factorization would therefore contradict irreducibility in the polynomial ring of basic invariants. The pullback dominates \(D\) on its hypersurface by the Kostant section. The quotient is smooth at a general point there, also for the discriminant, because it has that section and the hypersurface is irreducible. Thus the same indices \(i_D\) apply at general transverse intersections. This step would fail on the ordered Cartan at a reflection wall.

The ordinary polynomial degree \(d_D\) on the Lie algebra equals the largest **weighted** degree of a monomial in \(b_D\), with weights \(j\). Indeed its top part cannot cancel by algebraic independence. Consequently
\[
                            d_D\ \ge\ h\deg_{p_h} b_D.                 \tag{2}
\]
A general degree \(m\) polynomial path meets this hypersurface transversely in exactly \(md_D\) finite points. The leading coefficient is nonzero for general \(A_m\). Evaluation and first derivative at a fixed finite parameter are independently unrestricted, so the incidence imposing a bad point of codimension two or tangency has positive codimension even after the parameter varies. This also separates all the intersections. We have proved the comparison
\[
       \boxed{\quad R_{\rm path}\ \ge\ R_{\rm path,fin}
             =m\sum_D i_D d_D \ \ge\ mh R_{\rm high,fin}.\quad}        \tag{3}
\]
Here \(R\) measures total ramification on the smooth projective coset curve. All finite punctures count by inertia, even those due to escape of an inverse. We have allowed arbitrary behavior at infinity.


## 2. Two uniform lower bounds

On the highest line Riemann–Hurwitz gives
\[
             R_{\rm high,fin}\ \ge\ n-1+2g_{\rm high}
\]
because the one place at infinity contributes at most \(n-1\).

* **First bound, independent of degeneration.** Connectedness alone gives
  \(R_{\rm path}\ge mh(n-1)\).
  For \(m=1\) this already implies genus at least \((h/2-1)(n-1)\) in every proper coset cover. Thus general lines have **no** nontrivial intermediate field of genus zero or one. Every nonconstant rational or elliptic substitution preserves the entire joint geometric group including marking, by intersection and Riemann–Hurwitz.
* **Stronger bound.** By the [low-genus proof](LOW_GENUS_INVERSE_THEOREM.md), independently revisited in the [second argument](HIGHEST_LINE_PULLBACK_AUDIT.md), every nontrivial intermediate field on the highest line has genus at least one except for the possible minuscule cubic in E6. Thus (3) gives \(R_{\rm path}\ge mh(n+1)\) outside that exception.

For the exceptional cubic the field on the *whole quotient* is the cube root of \(\Delta_{27}\). This identification follows from the total-character computation and full monodromy on the highest line, so there is no ambiguity about which subgroup is involved. Its polynomial on the Lie algebra is irreducible of degree 27. Indeed the 27 hyperplanes in the Cartan form a single orbit of simple factors, proving irreducibility in the invariant ring, and the argument preceding (2) applies. There are \(27m\) simple finite zeros, each contributing two to the cubic ramification. The pole has order divisible by three. Thus here \(R_{\rm path}=54m>mh n\) as well.

In particular for **every** proper subgroup, even a nonnormal subgroup of very large index,
\[
                             R_{\rm path}>mh n.                        \tag{4}
\]

## 3. Passage to actual fields

Use [Song and Tucker, *Arithmetic discriminants and morphisms of curves*, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf). For a degree \(n\) map of smooth projective geometrically integral curves over a number field, source genus \(g\) and target genus \(g'\), there are only finitely many degree \(\nu\) points on the source with unchanged residue field downstairs provided
\[
                       g-1>(\nu+g'-1)n.
\]
For the projective line target this also follows from Vojta's theorem. By Riemann–Hurwitz the condition is precisely \(R>2\nu n\). This is a strict inequality. See also [Kadets and Neftin, *Hilbert irreducibility for algebraic points*, §4, especially Propositions 4.1 and 4.2](https://arxiv.org/abs/2606.10584), a preprint treating the general specialization problem. We use the original number-field theorem. The covering-specific work here is (3) and (4). Ordinary Hilbert irreducibility alone would not give finiteness of the exceptional parameters.

Fix \(E\) as in the avoidance assertion, possibly just the forced constants \(k'\). Over \(E\) all the restricted splitting covers together give a geometrically connected \(\Gamma\)-torsor on a good open of the parameter line. Indeed geometric monodromy is full there and the global arithmetic group over \(E\) is already bounded by \(\Gamma\). The specialized arithmetic image over \(E(s)\) is a subgroup of \(\Gamma\) up to conjugacy, by the action on this torsor. If proper it fixes a point of at least one proper coset action. This means the coset cover has a point **defined over the very field of the base point**. Its degree over \(E\) equals
\[
                        \nu=[E(s):E]\le [k(s):k].
\]
By (4) and Song–Tucker this happens for only finitely many such points of degrees at most \(mh/2\). There are finitely many relevant subgroups and finitely many possible degrees. This proves the theorem over \(E(s)\). Taking \(E=k'\), the image over \(k(s)\) contains that whole geometric group. The only possible enlargement is now the action on the central orientations of the E6 triples. If \(\mu_3\) is missing and triples occur this action is necessarily nontrivial, by conjugation on their faithful central translations. This proves exactly the advertised group over \(k(s)\), including marking.

For the smaller range \([k(s):k]<mh/4\), even the first bound suffices since \(n\ge2\). For rational parameters the first bound and Faltings's finiteness theorem for curves suffice. The [independent audit](GENERAL_LIE_LINE_AUDIT.md) also gives a second method in the smaller range using linear series. None of these arguments needs the additional estimates for genera above one on the highest line.

## 4. Extensions and limits

**Substituting another curve.** On a good degree \(m\) path choose a finite map \(u:C\to\mathbb P^1\) of degree \(a\) from a smooth projective geometrically integral curve over \(k\), unramified over every **finite** branch value of the combined cover. The composed problem over \(C\) still has the entire geometric group. Indeed any intersection field could ramify only over infinity, impossible for a nontrivial connected geometric cover of the projective line. Each finite contribution to (4) is repeated \(a\) times. Since the strict bound was proved with finite contributions alone, the same proof over \(C\) works through degree \(amh/2\), measuring the degree of the point of \(C\) and working over its residue field. This permits a prescribed source curve whenever such a function has been chosen. There is no claim of infinitely many points of each degree on it.

**Rational substitutions without any branch restriction.** The genus comparison in Section 2 still gives full geometric monodromy for every nonconstant rational substitution. Over a number field we can be more precise about the very same specialization statement. If \(s=R(t)\) is defined over \(k\), then \([k(s):k]\le [k(t):k]\) but enlarging the residue field may shrink the group. Merely knowing a specialization at \(s\) is good is insufficient here. One can instead use the following observation. For any proper coset cover the normalized pullback is connected and maps to the original coset curve with degree \(\deg R\), since the splitting extension is disjoint from the rational base change. By Riemann–Hurwitz its genus minus one is at least \((\deg R)(g-1)\). As the degree over the new line remains \(n\), Song–Tucker still yields finiteness for \([k(t):k]\le mh/2\), and even for
\[
                   [k(t):k]\le 1+(\deg R)(mh/2-1).
\]
This last uniform estimate tolerates arbitrary deliberate branch collisions. The finite exceptional set can depend on the substitution.

**What varies.** The open of coefficients and finite exceptional set depend on the list. The arithmetic theorem fixes the path before varying the parameter, and fixes the extra number field before forming the avoidance exception. It is not a uniform height bound, a statement about every line through a prescribed target or an assertion about a straight line in the marked Cartan. The latter can have very different inertia along reflection walls.


## 5. Exact first loss under geometric changes of parameter

For these general Lie paths the preceding comparison actually determines the **unique** nonbase intermediate field of smallest genus, always including the independent marking in the original splitting field.

* If E6 has the pure minuscule cubic character in the total span, take that cubic. Its genus is \(27m-2\).
* In every other case take the quadratic **Weyl sign** field. Its genus is respectively \(36m-1,\ 63m-1,\ 120m-1\).

Indeed the [highest-line audit](HIGHEST_LINE_PULLBACK_AUDIT.md) classifies through genus \(g_0=2,3,3\), respectively. Only the indicated cubic if present, and Weyl sign, can occur by that genus. These particular subgroups are identified on the global cover. The Weyl discriminant, the product of the squared positive roots up to scalar, defines the sign radical. On the quotient its divisor is simple by generic reflection ramification of order two. It is irreducible there by root transitivity. Its pullback to the Lie algebra is reduced by Section 1 and has degree \(72,126,240\). Thus the general degree-\(m\) path has exactly \(72m,126m,240m\) simple finite branch values for sign, with none at infinity. This gives the listed genera. The cubic calculation was in Section 2.

Every other proper coset field has highest-line genus at least \(g_0+1\). Its path genus therefore satisfies
\[
                2g-2\ \ge\ mh(n+2g_0+1)-2n
                       \ \ge\ mh(2g_0+3)-4
\]
by (3) and \(n\ge2\). Even the last bound exceeds twice the sign genus minus two, in all three types. As a check, the lower bounds for \(g\) are \(42m-1,\ 81m-1,\ 135m-1\). This proves uniqueness and the minimum. Consequently every substitution from a curve below the minimum retains the full combined group. At equality the only possible loss is by taking that very intermediate cover, by Riemann–Hurwitz applied to the intersection. Losing just Weyl sign leaves the full inverse permutations intact.

