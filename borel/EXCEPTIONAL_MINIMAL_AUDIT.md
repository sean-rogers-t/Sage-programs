# Audit of the exceptional minuscule inverse covers

This is a second internal check of the [minimal-character argument](EXCEPTIONAL_MINIMAL_MONODROMY.md). It found no outstanding logical gap in the angular separation, transfer to the affine target, or Weyl return for connected torus isogenies. The claims concern geometric generic monodromy. Special fibers, arithmetic groups and literature priority require separate arguments.

## Independent calculations

Run from this directory with assertions enabled.

~~~sh
sage -python tools/check_exceptional_minimal_monodromy.py
sage -python tools/audit_exceptional_minimal_monodromy.py
sage -python tools/audit_exceptional_minimal_return.py
~~~

All three passed. The first two implementations agree on full sectional widths, irreducible reductions, transverse kernel cubics \(741,666\) modulo 1009, and the admissible angular normals (one facet in \(E_6\), two opposite facets in \(E_7\)). The new [return audit](tools/audit_exceptional_minimal_return.py) checks different parts. It constructs the full weight orbit and computes jets in number fields, then checks the phases in the lifted \(E_7\) return. It uses no recorded Hessians or sign lists.

## Why a single limit suffices in E6, and four limits give degree two in E7

On a cross facet let \(d\) be the rank minus one. In the frame of paired axes and midpoint use \(u=t^k\), with \(t\) the transverse parameter and \(k=3,1\) respectively. Write \(P_0+uP_1+\cdots\) for the homogenized output vector and \(H_0+uH_1+\cdots\) for its log Hessian, formed by adding weight columns and outer products times monomials. Test at \(s_j=1\) except \(s_d=R^2\), where \(R^4+2R^2/(d-1)+1=0\). Take the conormal \(b\) in the kernel of \(H_0\), normalized by last coordinate one.

The test moves along the **actual determinant zero**, keeping the first \(d-1\) tangential units fixed. Its required last log velocity is
\[
 v=-\frac{\operatorname{tr}(\operatorname{adj}(H_0)H_1)}
          {\operatorname{tr}(\operatorname{adj}(H_0)\partial_{\log s_d} H_0)}.
\]
The denominator is nonzero, the matrix has corank one, and the angular kernel has nonzero last tangential component with all preceding components zero. Thus this point tests a simple critical section with full rank on its critical hypersurface. Pairing the output derivative \(P_1+v H_0 e_d\) against \(b\) gives the following exact values.

| Type | Pairing |
|---|---|
| \(E_6\) | \(24R^3-12R\) |
| \(E_7\) | \(\pm(48R^3-144R/5)\) on the two lifts |

These values depend on frame choices. Nonvanishing and opposition are the invariants. For \(E_7\) fix the same leading units on both sheets. One height-one vertex fixes the common radial convention. All middle weights change sign on the second sheet since they are in the nontrivial tangential coset. Equivalently the central sign acts projectively by negating only the radial output. No unaccounted sign can make the two slopes equal.

The angular test occurs at a convenient point where recovering other inverse points by their generic signs need not work. Its purpose is to establish an open nonvanishing condition. The angular zero set in the \(s\)-coordinates is irreducible on the nonzero-coordinate open by the nonsquare discriminant in the main note. Thus one can impose simultaneously the generic sign uniqueness, the separation from other facet images and this jet condition. The two-sheet nonvanishing argument covers both lifts regardless of connectivity. Lower faces and exceptional divisors at infinity land in proper linear spaces, so they cannot dominate that nonlinear angular image.

Choose a local reduced angular equation \(\delta\) and a radial projective coordinate \(\tau\). A conormal pairing kills every contribution from changes of the tangent units. The nonzero values above therefore give order \(k\) for \(\delta\) on the critical closure. More explicitly, with the other angular outputs fixed, the implicit equations involve only \(u\), so they introduce no lower-order terms. The radial coordinate has order \(h=2,1\). In \(E_6\), \(\delta/\tau\) extends on this chart and has nonzero transverse derivative. Together with the free angular coordinates it gives a local inverse on the punctured germ. The cusp orders \(3,2\) do not hide a residual degree. In \(E_7\), \(\tau\) itself is a transverse parameter and the two slopes differ, giving disjoint graphs off infinity after shrinking. The deck involution identifies each with precisely one opposite graph.

Properness of the resolved critical closure makes this local argument exhaustive. Given neighborhoods of every preimage of the general chosen limiting point, the image of their closed complement is closed and misses that point. Thus the indicated degree holds on a nonempty analytic open in the branch, meeting its Zariski open of constant generic degree. This proves degrees one and two respectively over the reduced branch. At a blown-up \(E_7\) base point, the invertible tangential block and Schur complement give order exactly two in the critical determinant, while the affine normal derivative on a general exceptional direction is nonzero. The resulting corrections are \(2520\) for the degree of the map and \(2\cdot2520\) for the critical pushforward. Dividing the latter pushforward by two gives \(31752\). The unramified exceptional places still matter for arbitrary lifts.

## Independent audit of the E7 Weyl phases

Use the first simple coroot \(r\), simple root \(\alpha\), and \(D=2\omega_7^\vee\) in simple-coroot coordinates. Here \(z=\exp(\pi iD)\). The positive face consists of twelve weights with first Dynkin label one. On its tangent lattice the test enumerates all fourth-root points \(p\) squaring to \(z\), and keeps those where both the face polynomial and its log gradient vanish. This gives exactly 20, each with invertible Hessian. The direct signed-axis count in the main proof gives 20 in total, so the imposed square condition loses none. Inversion freely pairs the 20. Weyl transport handles all roots, with any change of central lift absorbed in the label convention.

Here is why these finite tests address arbitrary isogenies. Let \(C\) be the isogeny kernel and \(j\) the lifted twisted inversion using \(z'=\exp(\pi iD)\) upstairs. In \(\Gamma_{\rm ab}=C/2C\oplus\mathbb F_2\), the total of a half-loop returning by a simple reflection has zero final coordinate. Indeed on effective labels there are 20 escaping exchanges. Exchanged interior blocks contribute evenly, and a fixed interior block cannot switch sides at a general wall value, by the one-dimensional bound for \(s x=z/x\). The remaining target is to show that the total lies in the span of the class of \(r\). Test every sign on \(C\) trivial on \(r\), extended trivially on \(j\). This sign is reflection invariant. On exchanged interior blocks the two contributions cancel since squaring traverses an unramified full loop there. A fixed interior point has \(x^\alpha=1\) by primitivity, making its lifted sign one as well.

Represent the sign by a character \(\nu\) upstairs, \(u=2\nu\) integral in the original weight lattice. Then \(k=u_1/2\) is integral since the sign kills \(r\). At an escaping place, the reflection preserves the tangential point. The twisted inverse gives the same opposite place because \(p^2=z\) there. Thus the block is fixed with its sides switched. The two local effective sections must agree after the indicated reflection and twisted inversion, by unramifiedness and equality at the limit. Under a half-turn of the transverse disk, the continued \(\nu\)-value acquires the limiting factor \((-1)^k\) because its square has order \(\pm 2k\). The reflection multiplies by the \(-k\alpha\)-character, of even order. Evaluating the ratio to the twisted inverse leaves the limiting sign
\[
 (-1)^k p(u-k\alpha)/(z')^\nu .
\]
This ratio is locally constant, since it compares lifts of the same point. If \(p\) is written as powers \(m\) of \(i\) on the last six fundamental weights, its phase exponent modulo four is
\[
 2k + m\cdot(u-k\alpha)_{\mathrm{tail}}-u\cdot D.
\]
The new script checks all \(4^7=16384\) choices of \(k\) and the six tail entries modulo four, which determine this expression. Every exponent is even and every sum over the 20 places is zero modulo four. This agrees with the structural inversion-pair cancellation, including the denominator of order dividing four. Every actual sign occurs among these tests, since any character of a finite isogeny kernel is the restriction of a torus character.

Thus the remaining obstruction is always a multiple of \(r\) modulo two. To kill all seven simultaneously by one choice of origins, the map from simple coroot coefficients and a possible side switch to the simple-root pairings has matrix \((\mathrm{Cartan}\mid e_7)\) modulo two. Its rank is seven, checked directly. Passing to a smaller isogeny kernel cannot obstruct a correction chosen in that lattice, since each reflection formula descends. Once the totals vanish for generators they vanish identically by the cocycle law.

The ordered lower bound also survives nonabelian shifts. A tree of swaps makes all pure permutations available. Every generator after removing its permutation has an identity coordinate, including escape since only 20 blocks are affected. Comparing with a conjugate by a transposition isolates any nonidentity entry and its inverse at two positions. The entries must generate the whole deck group by transitivity on individual points. Overlapping supports give all normally generated commutators independently, leaving exactly the sum condition in the abelianization. The common linear action of a Weyl return is detected by conjugating the free deck action, so surjectivity onto that action and the ordered kernel calculation give the claimed quotient group.

The finite exceptional rows have trivial effective product of inverses by the center and reality checks in the main note. Their lift argument needs no escape phases. The regular semisimple transfer uses the geometrically integral orbit over the generic adjoint quotient, so adjoining a general Lie target cannot split a finite separable field factor further. These deductions assume the classification inputs and the earlier degree results cited in the main note.
