# Newton support of the critical determinant at arbitrary dominant weights

**Project deduction.** Work over the complex numbers with any irreducible reduced crystallographic root system. Take a nonzero dominant integral highest weight \(\lambda\) in rank \(r\). Write \(\Phi=\chi_\lambda\) and \(J=\det D^2\Phi\), using logarithmic differentiation. By the [weight formula](https://arxiv.org/abs/1701.01538) this is, up to a nonzero constant, the torus Jacobian of the generalized [Springer–Cayley map](https://arxiv.org/abs/math/0109066). The following argument uses ordinary highest weight theory and Cauchy–Binet.

## Exact support function

Give the simple roots nonnegative costs \(c_i\), so \(c\) is dominant on the weight lattice. Call a node active if its Dynkin label is positive. Let \(d_j\) be the minimum, over all active \(i\), of the sum of costs on the **inclusive** diagram path from \(i\) to \(j\). Then
\[
 \max_{\nu\in\operatorname{supp}J}\langle\nu,c\rangle
 =r\langle\lambda,c\rangle-\sum_j d_j+\max_j d_j.
 \tag{1}
\]
Use Weyl invariance elsewhere. Relative root lengths require no changes to the path costs.

First take all costs positive. Choose shortest paths coherently by breaking ties according to a fixed order on their active starting points. Every prefix is again the selected shortest path to its endpoint. Indeed a better prefix could be concatenated to give a better walk, and any retraced portion only wastes positive cost. These paths are a rooted forest on the full diagram. For each endpoint \(j\) let \(\beta_j\) be the sum of the simple roots on its path. If \(p\) is the parent, \(\beta_j=\alpha_j+\beta_p\). At an active node \(\beta_j=\alpha_j\). These are therefore a unimodular basis of the root lattice.

Each \(\lambda-\beta_j\) is a weight of multiplicity one. Lower along the path from its active node using the simple lowering operators. At every step the previous weight has strictly positive pairing with the next simple coroot, so the lowering is nonzero. For uniqueness, any word producing that deficit must use precisely those lowering operators once each. A new position other than the active one commutes through all preceding operators until it kills the highest weight vector unless one neighbor is already present. This forces the path order. The proof also works over a multiple bond.

Every connected component of the support of a weight deficit \(\delta=\lambda-\mu\) meets an active node, by the same lowering argument. Its coordinates in the \(\beta\) basis are
\[
  [\beta_j]\delta=\delta_j-\sum_{k\ \mathrm{child\ of}\ j}\delta_k
\]
in terms of ordinary simple coefficients. If this coordinate is nonzero, \(\delta\) contains \(j\) or one of its children. Hence \(c(\delta)\ge d_j\), since the support contains a path from some active node. Equality requires precisely a shortest path ending at \(j\), with all coefficients one.

By Cauchy–Binet the exponents of \(J\) are exactly sums of \(r\) independent weights. Every summand coefficient is a positive multiplicity product times a squared determinant in real coordinates. For any such independent tuple expand its determinant using \(\mu=\lambda-\delta\), further expanding the deficits in the \(\beta\) basis. Any nonzero term uses \(r\) distinct deficit positions or \(\lambda\) and \(r-1\) distinct positions. Total cost of the deficits is at least \(\sum d_j-\max d_j\). For equality omit any farthest position \(\ell\) and take \(\lambda\) and \(\lambda-\beta_j\) for the remaining \(j\). Since \(\ell\) cannot have children, its \(\beta\) coordinate in \(\lambda\) is its simple coefficient \(a_\ell>0\), by strict positivity of inverse Cartan. Thus these weights are independent. This proves (1), extending to zero costs by continuity.

## Consequences for factor arguments

If shortest paths are unique and all costs positive, let \(M=\{j:d_j=\max d\}\). In lowering variables \(x_i=t^{-\alpha_i}\), the initial polynomial of \(t^{-r\lambda}J\) is, up to a common nonzero scalar,
\[
  \sum_{\ell\in M}a_\ell^2\prod_{j\ne\ell} x^{\beta_j}.
  \tag{2}
\]
Indeed equality in the determinant expansion forces precisely these tuples. Whenever \(|M|\ge2\), this gives a reduced irreducible Laurent initial on the root torus, by linearity in the independent variables \(x^{-\beta_j}\).

More generally let \(\Gamma\) consist of all deficits having total active coefficient one. Write \(U=\sum_{\gamma\in\Gamma}m_{\lambda-\gamma}x^\gamma\). The initial polynomial at costs one on active nodes and zero elsewhere is proportional to
\[
    \lambda^t\operatorname{adj}(D^2 U)\lambda .
    \tag{3}
\]
Indeed (1) requires total active coefficient \(r-1\). Every nonzero deficit costs at least one. Independence forces the presence of \(\lambda\), leaving \(r-1\) first layer terms whose coefficients are exactly the bordered Cauchy–Binet expansion. Every exposed polynomial in the **open** dominant chamber is a further initial of (3). This follows from the equality proof above, even with ties, since every shortest path contains just one active position.

Consequently if (3) is reduced irreducible in the Laurent ring up to monomials, a single simple factor receives its full Newton face. Every other factor has a vertex maximizing throughout the open dominant chamber. This last claim uses Minkowski addition of faces, since the corresponding face of every other factor at the first-layer valuation is a point. After removing its initial monomial each such factor is a polynomial with constant term one in the simple lowering variables. A proof of irreducibility for the full determinant still needs propagation between Weyl chambers and exclusion of factors meeting their walls. Formula (1) alone cannot supply either.

