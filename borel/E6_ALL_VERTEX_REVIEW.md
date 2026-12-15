# Second reconstruction of the E6 first determinant

The [main proof](E6_ALL_VERTEX.md) uses exterior powers, polytope
edges, a rational linear system and multivariate factorization.
Here is an independent computational route to its §1, including
the five sets of remaining candidates. The mathematical input
held fixed is the Newton lemma and its application to constancy
of the hull for arbitrary positive labels.

## Determinant construction and division

Use the Sage E6 root system and list the positive roots of active
grade one. In root lowering letters let
\[
             H=\sum_\gamma (C\gamma)(C\gamma)^t x^\gamma
\]
with \(C\) the symmetric Cartan matrix. Then
\(d^t\operatorname{adj}(H)d\) is the desired quadratic, up
to a common scalar. Indeed \(\lambda=C^{-1}d\), and
\(\det C=3\). Take each possibly nonzero cofactor separately
by deleting rows and columns. Their polynomial gcd, up to a
monomial, is exactly the product listed in the vertex proof.
This tests every label simultaneously, including off-diagonal
coefficients. After division use \(d_i=1\) on the support
to find the residual hull. By the support-function proof in
the main note this is sufficient for every choice of labels.

## Reconstructing summands directly

Use rational double description (cdd) to find the vertices
and incident facets. Two vertices are neighbors precisely
when they are the entire vertex set on their common facets.
Choose an edge primitive in the weight lattice. For any
Minkowski summand complementary to the unique prime carrying
this edge, place both endpoint images at the origin. If the
summand vertex at \(v\) is known, its possible neighbor at
\(w\) is obtained by adding an integral step along \([v,w]\),
including zero and the full step. Enumerate these possibilities
from the shortest available edge at the next vertex and
intersect with the tests from **all** already assigned
neighbors. No dimension count or rigidity test is needed.
The graph is connected and this exhausts all possibilities.
When several ambient vertices coincide in the summand the
construction allows this.

All nonconstant candidates occur in the following table.
The height on the full residual hull is the one maximized
in the first proof. For each surviving placement take the
images of the vertices of that face. Measure their width
in the single simple coordinate in the third column.

| Support | Maximized height | Coordinate | Required width | Prime | Available factor degrees |
|---|---|---|---|---|---|
| 12 | \(z_2\) | 3 | 1 or 2 | 523 | 0,3 |
| 13 | \(z_3\) | 2 | 1 | 523 | 0,3 |
| 15 | \(z_5\) | 4 | 1 | 503 | 0,2,4 |
| 16 | \(z_1\) | 2 | 1 | 521 | 0,3 |
| 136 | \(2z_3+z_1\) | 2 | 1 | 503 | 0,2 |

On each of these supports the common cofactor content is
monomial. Restrict the quadratic to its top face and verify
that its nonzero coefficient rows are proportional. Use any
one of these rows. Multiply the selected variable by a new
indeterminate \(t\) and set the six variables to
\(2,5,7,13,17,23\), respectively, keeping this \(t\).
Reduce modulo the displayed prime. The check verifies **both**
extremal coefficients survive in the row. Its Laurent
factorization over \(\mathbb Q\) can be made primitive integral
before substitution. By Gauss's lemma every rational factor
must preserve both extrema as well, since degrees and lowest
orders add. The possible degrees after removal of Laurent
units are therefore just the subset sums of the modular
factor degrees, counted with multiplicity. The distinguished
edge makes the complementary product rational up to units
even if the proposed original factorization was geometric.
As the table excludes every surviving placement, the residual
polynomial is geometrically irreducible in the root lattice.

The weight-lattice test on the selected edge gives the lift
to the weight torus, since nontrivial splitting would make
the edge a sum of identical integral steps by translation
of the isogeny kernel. This second implementation therefore
checks the finite inputs of the distinguished-prime argument
over both lattices. The further deformation of the shared
sums and the movement between Weyl chambers are separate
parts of the main proof.

~~~sh
sage -python tools/check_e6_all_vertex_review.py
~~~
