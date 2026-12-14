# Exceptional corners in the E8 fixed-plane comparison

Consider the D6 plane and the character expansion in
[the wall sign test](WALL_E8_JOINT.md), §1. Write \(d_i\) for
the nonnegative Dynkin labels of a nonzero dominant integral
weight of simply connected complex E8, \(L_i=[\alpha_i]\lambda\),
\(a=L_1,\ b=L_8,\ A=a+b\). Retain D6 on \(J=\{2,\ldots,7\}\)
and assume \(\mu=\sum_{i\in J}d_i\omega_i^{D6}\ne0\).
For the irreducible character use
\[
       \Phi=x^{-a}y^{-b}H_0(Z)
          (1+xU_1(Z)+yU_8(Z)+O((x,y)^2)).
\]
Here \(H_0=\chi_\mu\) on real D6 log coordinates. In the
interior \(K\) of its weight polytope use
\(\xi=\nabla\log H_0(Z)\) and the positive determination
\[
       g(\xi)=\big(H_0(Z)\,U_1(Z)^a U_8(Z)^b\big)^{1/A}.
\]
A common nonzero real multiplier and nonzero scalar change
of argument are harmless below. The inverse \(Z(\xi)\) is
real analytic by positive covariance and coercive minimization.
We use the [Springer–Cayley formula](https://arxiv.org/abs/1701.01538)
over characteristic zero. The following are project deductions
about an obstruction to coincidence of branch germs.

## 1. All possible failure of divergence lies at vertices

**Claim.** For every such weight, \(g\) tends to \(+\infty\)
on approach to the boundary except possibly at finitely many
vertices. In fact the only possible exceptions occur for
\(d\omega_2\) and \(d\omega_7\), \(d>0\).

Take \(Z\) in a fixed closed dominant chamber by Weyl symmetry
and put \(t_j=\alpha_j(Z)\ge0\). Since \(H_0\) is a positive
character sum, its logarithm differs from the highest pairing
by a bounded amount. For each \(i=1,8\), choose no retained
path if \(d_i>0\). Otherwise choose the simple path \(P_i\)
from a retained active node to the attachment of \(i\),
including both endpoints. The term obtained by lowering once
at each node of that path in order and then at \(i\) occurs.
Indeed the initial pairing is positive and each subsequent
pairing has increased by one along the path, so the root
string permits the next lowering. With no path use just
the simple lowering at \(i\). The angular exponent in the
corresponding first layer is
\(\mu-\operatorname{proj}_J(\alpha_i)-\sum_{j\in P_i}\alpha_j\),
where the projection is orthogonal onto the retained span.
Using this term in \(H_0U_i\), and the highest pairing
bound on \(H_0\), gives
\[
       A\log g(\xi)\ \ge\
          \sum_{j\in J}\big(L_j-a\,1_{j\in P_1}
                                  -b\,1_{j\in P_8}\big)t_j-O(1).
                                                               \tag{1}
\]
Indeed \(\mu=\operatorname{proj}_J(\lambda)\), so removing
the two projected omitted simples with multiplicities \(a,b\)
leaves precisely \(\sum_{j\in J}L_j\alpha_j\).

Every \(L_j\) on \(J\) exceeds \(a,b\), and every one for
\(3\le j\le6\) exceeds \(A\), by the inverse Cartan matrix
and \(\mu\ne0\). If the retained active set has at least two
nodes, give the chain \(3,4,5,6,7\) its indicated order,
placing 2 at the same position as 4. Start the paths at
leftmost and rightmost active nodes respectively. Their only
possible overlap is 4, including the tie of nodes 2 and 4.
Thus (1) gives divergence. With either end active we never
need both paths, so the same conclusion holds. With a single
retained active node and no active ends, the only possible
overlaps outside \(3,\ldots,6\) occur for \(d\omega_2\)
and \(d\omega_7\). At that one node \(j\) the coefficients
are respectively \(0,-d\).

Consequently any sequence going to the boundary with bounded
\(g\) has, after passing to a subsequence and fixing the
chamber, \(t_j\to+\infty\) at just such an exceptional node
(possibly with other coordinates escaping too). Every retained
weight different from \(\mu\) spends at least one lowering
at \(j\) since the first step must occur there. The mean
\(\xi\) therefore tends to the vertex \(\mu\). This proves
the claim including its assertion for arbitrary approaches
to a nonexceptional boundary point. It makes no assertion
about the minimum of \(g\) or the sign of its Hessian.

## 2. A polynomial gradient cannot contract a hypersurface to a vertex

Let \(H\) be a real polynomial invariant under D6, harmonic for
\(\mathcal D=\Delta+2\sum_{\alpha>0}\partial_\alpha/\alpha(Z)\).
Suppose \(B=\nabla H\) is nonconstant and \(B(0)=0\), as at
the principal scale of [the scaling argument](E8_SCALE_SESSION.md).
Then \(B^{-1}(v)\) has complex codimension at least two for
**every** \(v\). Otherwise on an irreducible hypersurface of
that fiber the polynomial \(H-v\cdot Z\) has zero differential
and hence some constant value \(c\) by separability. Its
difference from \(c\) has that prime as a square factor,
since all derivatives vanish there. But its highest homogeneous
part is the highest homogeneous part \(H_m\) of \(H\), of
degree \(m\ge2\). This is squarefree.

For a direct check write \(\pi=\prod_{\alpha>0}\alpha(Z)\).
The alternant \(\pi\) is harmonic by degree and alternation,
so \(\pi H_m\) is ordinary harmonic by the product rule. A
nonconstant complex square factor yields a real square factor
by conjugation. Orthogonality on the sphere to the quotient
by this square contradicts positivity of the integral of
the product with that quotient. This proves squarefreeness.
The real preimage of any finite set of vertices thus has
dimension at most four in the six-dimensional Cartan.

## 3. Critical values of nonvertical polynomials

Let \(D\) be the component of \(B^{-1}(K)\) containing zero.
Write \(E\) for the preimage of the finite exceptional vertex
set. Then the ordinary polynomial and critical-value exclusions
of [the harmonic boundary proof](E8_HARMONIC_BOUNDARY.md)
apply to this \(g\), with no assumption at those vertices.

Indeed the boundary of \(D\) maps to \(\partial K\) by
continuity and local connectedness of the open preimage.
A boundary portion could be thin, so we use the following
argument to treat even that possibility.

Remove \(E\), a closed real algebraic set of codimension at
least two. For any ball centered on \(\partial D\) with
all of its boundary-locus points in \(E\), the complement
of \(E\) in that ball is connected and entirely inside \(D\).
Fill such holes by replacing \(D\) with
\(D'=\operatorname{int}(\overline D)\). This is a nonempty
Weyl-invariant open set where the nonconstant polynomial
\(\|B\|^2\) is bounded by \(\max_{\xi\in\overline K}\|\xi\|^2\).
The set itself need not be bounded. Every point of
\(\partial D'\) is approached both by points of \(D\) and
points of the open exterior of \(\overline D\). Join them
in an arbitrarily small ball avoiding \(E\), using for example
two generic straight segments. The path must meet
\(\partial D\setminus E\). Thus
\[
                \partial D'\subset
                  \overline{\partial D\setminus E}.
\]
Since \(B\) is a nonconstant polynomial, \(\partial D'\)
is nonempty. It follows already that \(g(B)\) is not polynomial
on any neighborhood of zero, by analytic continuation and
divergence on \(\partial D\setminus E\).

If \(Q(U,Z)\) is a polynomial of positive degree in \(U\)
with nonzero harmonic leading coefficient \(Q_*(Z)\) of
the invariant radial kind above, a critical-value identity
would make the resultant of \(Q-g(B)\) and \(Q_U\) vanish
throughout \(D\). At any point of \(\partial D\setminus E\)
with \(Q_*\ne0\) the derivative roots and hence the
critical values stay bounded, impossible by divergence.
Thus \(Q_*\) vanishes on all of \(\partial D'\), contrary
to the harmonic boundary lemma applied to \(D'\). That
lemma needs only Weyl stability and boundedness of a nonconstant
invariant polynomial on the domain. This proves
the claimed exclusions, including when only a formal
critical-value identity was given, since the resultant is
analytic at the origin.

This settles the nonpolynomiality and nonvertical
critical-value steps. It does not on its own exclude a
repeated factor of \(Q(Z)-g(B(Z))\) independent of \(U\).
