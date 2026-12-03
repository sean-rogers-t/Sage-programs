# The nonproper-value hyperplanes of the type A adjoint torus map

Let \(z_1,\ldots,z_N\) be the coordinates of the determinant-one torus of \(SL_N\). Scale the target of the adjoint Springer–Cayley map by \(2N\), and put
\[
 A=\sum_i z_i,\qquad B=\sum_i z_i^{-1},\qquad c_i=Bz_i-A/z_i,\qquad\sum_i c_i=0 .
\]
A nonproper value is an affine target that is a limit of images of source points escaping all compact subsets. Equivalently it lies under the boundary of the graph in a proper compactification of the source. The complement is the largest open over which the torus map is finite, since the morphism is affine.

**Theorem.** Its nonproper values are exactly the union of the subset-sum hyperplanes
\[
 \sum_{i\in S}c_i=0,\qquad 2\le |S|\le N-2,
\]
where complementary subsets give the same hyperplane. In particular the torus map is finite flat for \(N=2,3\). For \(N\ge4\) a generic point on a single such hyperplane is regular semisimple with **\(N(2^N-4)\)** distinct preimages. Its centralizer is the same as at a generic target in the whole Lie algebra, where the number is \(N(2^N-2)\). Exactly \(2N\) sheets escape. Both statements descend to the finite Weyl quotient and give the same description for the group map over its regular-semisimple target locus. Over other targets the full group fiber may also contain nonsemisimple elements. [Generic degree and determinant lifts](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## Necessity

Consider an escaping sequence along which the \(c_i\) converge. Write \(M=\max_i|z_i|\), \(m=\min_i|z_i|\); the determinant condition gives \(M/m\to\infty\) after passing to a subsequence. At a largest entry \(|A/z_i|\le N\), and at a smallest \(|Bz_i|\le N\). Boundedness of the target gives \(|BM|=O(1)\), \(|A/m|=O(1)\). Pass to convergent subsequences for the bounded sequences \(z_i/M\) and \(m/z_i\). Let \(U,V\) consist of the indices with nonzero respective limits. Both sets are nonempty and they are disjoint. Since \(\sum z_i/M=A/M\to0\), the largest terms cancel and \(|U|\ge2\). Similarly \(\sum m/z_i=mB\to0\) gives \(|V|\ge2\). Then
\[
 \sum_{i\in U} c_i
 = (BM)\sum_{i\in U}z_i/M-(A/m)\sum_{i\in U}m/z_i\longrightarrow 0 .
\]
Thus the limiting target lies on an indicated hyperplane. This argument also covers sequences with a vanishing defining trace or inverse trace.

## Sufficiency and ramification at infinity

Fix \(U\) with \(2\le|U|\le N-2\), put \(V=U^c\), and take \(c\) generically on \(\sum_U c_i=0\). All coordinates are nonzero and each of the two partial sums vanishes. Let \(P\) tend to zero. Choose \(x_i\) near \(c_i\) on \(U\), \(v_i\) near \(-c_i\) on \(V\), filling complementary variables by \(x_iv_i=P\). Solve
\[
 \sum_i x_i=P,\qquad \sum_i v_i=P .
\]
One \(x_i\) on \(U\) and one \(v_j\) on \(V\) suffice: their Jacobian for the two equations at \(P=0\) is the identity. All other chosen coordinates may be held fixed. Put \(B^N=\prod x_i,\ z_i=x_i/B\). Then \(\sum z_i=P/B,\ \sum z_i^{-1}=B\) and the actual targets \(x_i-v_i\) tend to \(c_i\). The \(U\)-coordinates diverge and the \(V\)-coordinates tend to zero, since \(B^N\) vanishes to order \(|V|\) in \(P\). Properness of the compactified graph makes its boundary image closed. The whole hyperplane consists of nonproper values.

To count the actual sheets at a generic point of this hyperplane, use the original equations \(y_i^2=c_i^2+4P,\ \sum y_i=2P\). Their total length is \(2^N\). The solutions at \(P=0\) correspond to choices of signs with vanishing signed sum. On a generic single hyperplane there are four: both uniform choices and the two opposite sign allocations along \(U,V\). Each has length one since \(2-2\sum_i1/y_i\ne0\) after generic scaling. The rescaling argument in the type A matrix proof applies to this target subspace even when two radicands coincide. It gives simple solutions away from \(P=0\), and excludes the two loci \(\sum 1/c_i=\pm1\) where a vanishing original trace could give a genuine solution. This proves the actual count \(N(2^N-4)\).

At a generic transverse approach the two mixed sign sections have \(P\) of order one: the signed sum varies in the normal direction and its \(P\)-derivative is a unit. If \(k=|U|\), the two determinant equations give cyclic inertia of order \(N/\gcd(N,k)\) at infinity, each with \(\gcd(N,k)\) branches. The uniform sign sections at \(P=0\) are present for every nearby target, so they contribute no lost sheets. This distinguishes loss to infinity from ramification at a finite group element.

## Simultaneous subset-sum relations

A useful form valid beyond a single hyperplane fixes any nonzero target direction \(a=(a_1,\ldots,a_N)\) with every \(a_i\ne0\) and \(\sum a_i=0\). Put \(q(a)=\#\{S\subseteq\{1,\ldots,N\}:\sum_{i\in S}a_i=0\}\), including the empty and full subsets. At a generic scaling \(c=t a\) the labeled determinant-one torus has exactly \(N(2^N-q(a))\) points. The full affine length is still \(2^N\), precisely \(q(a)\) length-one zero points are removed, and the same smooth-curve argument separates the others. When the \(a_i\) are distinct this counts the actual group fiber. For repeated coordinates the target centralizer also permutes equal eigenvalue slots; the [block specialization theorem](SL_ADJOINT_COLLISION.md) explains that distinction. The formula does not substitute \(a_i=0\) into a reciprocal derivative.
