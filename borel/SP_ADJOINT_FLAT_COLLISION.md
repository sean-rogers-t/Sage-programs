# A finite flat count across symplectic target collisions

Let \(G=Sp_{2n}(\mathbb C)\) with its adjoint generalized Cayley map. Fix an ordered semisimple target space with a residual zero block of dimension \(2m\) and pairs of nonzero target blocks of dimensions \(m_i,m_i\), where \(n=m+\sum m_i\). Write \(Z\) for this entire linear subspace, allowing the nonzero targets to coalesce or vanish. Its pointwise Weyl stabilizer on the torus coordinates is \(W_f=(\prod_i S_{m_i})\times W(C_m)\). Set
\[
 \mathcal Q_f=(T\times_{\mathfrak t} Z)/W_f.
\]
The torus map is the actual adjoint generalized Cayley map, with a fixed invertible linear normalization of the target. On the centralizer-exact open the geometric points of \(\mathcal Q_f\) correspond to the semisimple \(K\)-conjugacy classes over the given target. This is a statement about semisimple source spectra. The matrix fiber can have additional nonsemisimple conjugacy classes, and the finite scheme can have multiplicities.

**Theorem.** Over every point of \(Z\), the finite scheme \(\mathcal Q_f\) is flat of rank
\[
 \binom{m+2}{2}\prod_i\binom{m_i+3}{3}.
\]
When more target eigenvalues come together, every fine semisimple class specializes after finite extension and every coarse semisimple class admits a fine generization. No fine semisimple class escapes to infinity. The rank counts with scheme multiplicity; even a generic point of a proper centralizer stratum can have a strict deficit in the number of distinct classes.

## Deform all block traces simultaneously

Write \(x_i=z_i+z_i^{-1}\), \(y_i=z_i-z_i^{-1}\), so \(y_i^2=x_i^2-4\). The adjoint trace on the torus is \(\sum_i x_i^2+\sum_{i<j}x_ix_j-n\). Deform its cross coefficient to \(t\). The logarithmic derivative gives the system
\[
 y_i(M_t x)_i=h_i,\quad y_i^2=x_i^2-4,\qquad
 (M_t)_{ii}=2,\quad(M_t)_{ij}=t\ \ (i\ne j).
\]
At \(t=1\) a scalar target rescaling recovers the normalized map. Work on the connected algebraic parameter open where all principal minors of \(M_t\) are nonzero. It contains \(0\) and \(1\), since all eigenvalues of each corresponding principal matrix are positive at these parameters.

Homogenize all equations in \(\mathbb P^{2n}\). At infinity \(y_i^2=x_i^2\). On the support \(I=\{i:x_i\ne0\}\) one has \(y_i\ne0\), so \((M_t)_{I,I}x_I=0\). This forces \(I\) empty, impossible in projective space. Thus the projectivized incidence is entirely affine and proper, hence finite. Its fibers are complete intersections of \(2n\) quadrics in \(2n\) affine coordinates and have length \(4^n\); alternatively use the degree of the regular homogeneous sequence. The total space over unrestricted \(h\) is the graph of a morphism on the smooth torus and parameter open. It is Cohen–Macaulay and finite over the smooth base of equal dimension, hence flat. The restriction to \(Z\) is finite locally free by base change. For the constant group \(W_f\) the Reynolds idempotent projects this finite locally free algebra onto its invariant direct summand. This is a locally free algebra of constant rank on the connected base. Its formation commutes with specialization, since the idempotent is defined before base change.

At \(t=0\) the coordinates decouple. A nonzero generic \(h_i\) has four distinct solutions of \(2y_ix_i=h_i\) in one torus coordinate. A block of size \(m_i\) thus has \(\binom{m_i+3}{3}\) multisets of solutions. A zero coordinate has \(z_i\in\{1,-1,\mathrm i,-\mathrm i\}\), each simple. Inversion singles out \(1,-1\) and combines \(\mathrm i,-\mathrm i\), leaving three categories for the signed permutation group. A residual block of rank \(m\) contributes \(\binom{m+2}{2}\). Multiplying proves the rank at every parameter and target.

For a coarse target use its larger Weyl stabilizer \(W_c\supset W_f\), with conjugation by a fixed Weyl element if the choice of positives changes. Every point of the finer quotient over that target maps to the class of its torus point modulo \(W_c\), and all coarse points occur. Along any ordered specialization arc, properness gives extension of every generic spectrum after a finite base extension. Conversely finite flatness gives a generization of every special point after such an extension (equivalently use going-down after passing to the local DVR). This applies to spectra at Weyl walls as well. The length of the fine quotient need not equal the length of the **coarse** quotient: a larger permutation group identifies allocations in the coarse limit.

## Strictness at a generic target of \(Sp_{18}\)

Take \(K=GL_4\times Sp_{10}\), and let the target be a generic scalar on the \(GL_4\) block. Using all four roots of the quartic in that block contributes \(-2T\) to the defining trace \(T\). Select \(+1\) in four residual torus coordinates and \(-1\) in the fifth. The trace is \(T=2\); all four quartic roots are simple for generic nonzero target. Locally they are étale functions of \(T\). The four positive residual coordinates have \(x_i+T=4\), so their equations force \(y_i=0\), hence \(z_i=1\), scheme-theoretically. Let \(z\) denote the fifth residual coordinate. Its trace \(x=z+z^{-1}\) satisfies \(3T=8+x\). Its equation reduces exactly to
\[
 (z-z^{-1})(T+x)=\tfrac43(z-z^{-1})(x+2)=0 .
\]
Writing \(z=-\exp w\) gives the torus local algebra \(\mathbb C[[w]]/(w^3)\). The Weyl stabilizer acts on this local algebra by the involution \(w\mapsto-w\) and trivial actions, since the four nonzero-block eigenvalues are distinct. The resulting invariant local algebra has basis \(1,w^2\) and length two at a single geometric point. This is a strict generic deficit on an actual centralizer stratum. It explains why a flat rank alone does not give every geometric orbit count. [Arbitrary-rank spectral equations](CLASSICAL_ADJOINT_FIBERS.md) · [Torus trace and degree](BC_MIXTURE_DEGREES.md)

The construction of the map is published; the equivariant flat deformation, the weighted Levi formula, and this local computation are deductions here. [Kostant–Michor](https://arxiv.org/abs/math/0109066)
