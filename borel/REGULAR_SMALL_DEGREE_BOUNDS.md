# Small regular type A bounds for the alternating-group argument

This supplements the [double-transitivity result](DOUBLE_TRANSITIVITY_THEOREM.md). We isolate the arithmetic comparison so the finite group hypotheses are explicit. Take one of the following highest weights or its dual. Let \(n\) be the number of letters in type \(A_{n-1}\), and \(x\) its sum-zero vector, whose consecutive differences are the Dynkin labels. Write \(H\) for the sum of its simple root coefficients. Write \(m\) for the effective inverse degree. In every row the central character is trivial and there is no inversion pairing. The effective character lattice is exactly the root lattice, since all simple roots occur as differences of weights.

| labels | \(x\) | \(H\) | upper bound on \(m\) | required lower bound in any of the three candidate actions |
|---|---|---:|---:|---:|
| \(2,3,1,1\) | \(4,2,-1,-2,-3\) | 18 | 26,845 | 32,640 |
| \(3,1,2,1\) | \(4,1,0,-2,-3\) | 17 | 23,975 | 32,640 |
| \(4,2,1,1\) | \(5,1,-1,-2,-3\) | 19 | 32,380 | 130,816 |
| \(2,2,1,1,1\) | \(4,2,0,-1,-2,-3\) | 24 | 706,932 | 2,096,128 |

The group inputs for the last column are these dimension constraints. An affine action of dimension at least \(H-2\) requires at least \(2^{H-2}\) points. A projective point action on a vector space of dimension at least \(H-1\) requires at least \(2^{H-1}-1\) points. A symplectic action of \(\mathrm{Sp}(2d,2)\) on one type of quadratic forms with \(2d\ge H-2\) requires at least \(2^{e-1}(2^e-1)\) points with \(e=\lceil(H-2)/2\rceil\). We take the least of these three bounds. Thus all three actions with the stated dimension constraints are excluded. No sharpened dimension estimate in odd height, divisibility of the inverse degree or exact determination of that degree is required.

To prove the upper bounds use the classical Bernstein bound on isolated solutions. Every equation on a general inverse fiber has support inside the weight permutohedron, including its constant coefficient. The origin is interior. Thus \(m\) is at most the volume \(V(x)\) of this polytope normalized by the root lattice and multiplied by \((n-1)!\). This holds in the presence of boundary base points. Passing to the dual reflects the polytope and leaves the same bounds.

Here is a direct recursion, allowing noncentered strictly decreasing rows for the smaller volumes. Take \(V((u))=1\). For \(n>1\) put \(\bar x=\sum_i x_i/n\). Then
\[
 V(x)=\sum_{k=1}^{n-1}\binom nk
      \left(\sum_{i=1}^k x_i-k\bar x\right)\binom{n-2}{k-1}
      V(x_1,\ldots,x_k)V(x_{k+1},\ldots,x_n).
\]
Indeed each choice of \(k\) positions receiving the largest \(k\) entries gives a facet. These exhaust the facets by maximizing a linear form with tied coefficient blocks. A facet has exactly two such blocks, since the dimension lost inside the sum hyperplane is the number of blocks minus one. Its tangent lattice is the product of the two root lattices. The facet is the product of the corresponding permutohedra, with binomial factor from factorial normalization. Cone from the barycenter. The facet normal given by summing the chosen positions is primitive on the root lattice, by a root crossing the blocks. Thus the parenthesis is precisely the height multiplying normalized base volume.

As an independent check the [exact script](tools/check_regular_small_degree_bounds.py) also evaluates the divided symmetrization in [Postnikov, *Permutohedra, associahedra, and beyond*, Theorem 3.1](https://arxiv.org/pdf/math/0507163#page=6). After factorial normalization its formula here is
\[
 \sum_{w\in S_n}
       \frac{(\sum_i x_i\, w(i))^{n-1}}
            {\prod_{i<n}(w(i)-w(i+1))}.
\]
Both exact evaluations agreed in all four cases. Run the script with Python 3.8 or later. The volume identity is published. Its use to close these four degree comparisons is the deduction here.
