# Generic regular adjoint fibers from branching coefficients

The later [closed all-type classification](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) evaluates generic emptiness and excess for every proper Levi without constructing the large matrices in this earlier finite rule.

## The answer and its scope

Let \(G\) be a simple simply connected complex algebraic group, \(K\) a proper Levi, \(r=\operatorname{rank}G\), and \(\theta=\theta_{\rm Ad}\) the trace projection with the Killing form. Write
\[
 Z_K^\circ=\{h\in\mathfrak z(\mathfrak k): Z_G(h)=K\},
 \qquad F_h=\theta^{-1}(h)\cap G_{\rm reg}.
\]
On a dense open of \(Z_K^\circ\), output the set of the dimensions of the irreducible components of \(F_h\) minus \(\dim K-r\). The empty set signifies an empty regular fiber. We give a finite rule using only rational coefficient matrices constructed from the root datum and Levi subset. It requires neither a critical component nor a point on a generic target fiber as input. It accounts for components of different dimensions. It does not count components of any specified dimension.

The structural consequence that distinguishes the two phenomena is particularly simple for \([K,K]\) of type \(A_5\). In the classical groups the regular fiber for a single such factor is empty. In \(E_6\) the generic excess is two. In \(E_7\) one embedding has excess one and the others give empty fibers. In \(E_8\) every such embedding has excess zero. In this exceptional family these answers hold for **every** centralizer-exact target, and they follow by counting independent central coefficient equations. The general matrix sizes below can be extremely large. The family proof uses the branching polynomials directly. [Single-\(A\) theorem and explicit exceptional embeddings](SINGLE_A_LEVI_BRANCHING.md)

## 1. From roots to a finite list of coefficient arrays

Put \(S=[K,K]\), \(\ell=\operatorname{rk}S\), \(Z=Z(K)^\circ\), and \(s=\dim Z=r-\ell>0\). Work on the finite central isogeny \(S\times Z\to K\). Use fundamental characters \(x_1,\ldots,x_\ell\) on \(S//S=\mathbb A^\ell\) and integral character coordinates \(z_1,\ldots,z_s\) on \(Z\). Form
\[
 \Phi(x,z)=\sum_{u} z^u P_u(x).
\]
For the coefficient \(P_u\), collect the \(S\)-weights of every ambient root of central weight \(u\); include the \(r\) Cartan zero weights in \(P_0\). Express the resulting character in the fundamental-character polynomial basis. One explicit procedure subtracts products of fundamental characters in descending dominant-weight order. The unique top weight of the product at each step has multiplicity one. The weights below a given dominant weight form a finite set in the dominant cone, so this converts the full character by finite arithmetic. Integral bases for the central lattice can be found by integer linear algebra in the given root datum. A different finite torus cover makes an invertible linear change on the central tangent space.

Let \(\nabla=(\partial_{x_1},\ldots,\partial_{x_\ell},D_1,\ldots,D_s)\) with \(D_j=z_j\partial_{z_j}\). Form the derived gradients, central moments and symmetric full Hessian
\[
 b_i=\partial_{x_i}\Phi,\qquad m_j=D_j\Phi,\qquad
 H_{ab}=\nabla_a\nabla_b\Phi.
\]
These are coefficient operations. For example the coefficient at \(z^u\) of \(D_jD_k\Phi\) is \(u_j u_k P_u\). Individual \(P_u\) are retained even when different \(S\)-modules have the same dimension.

For each \(0\le q\le r\) and each \(q\)-rowed minor \(\delta\) of \(H\), make a list of polynomials \(f\) as follows. Use the empty minor \(1\) for \(q=0\). Include every \(b_i\), every \((q+1)\)-rowed minor of \(H\) (none for \(q=r\)), and the polynomial \(v\delta-1\). Replace each \(z_j^{-1}\) by \(w_j\), with \(z_jw_j-1\) in the list. **Differentiate before** replacing Laurent monomials by polynomials. Denote all the resulting ordinary affine variables by \(y\), their number by \(N=\ell+2s+1\), and discard identically zero entries of \(f\). The \(m_j\) are now ordinary polynomials in \(y\) as well. The equations \(f=0\) describe one chart of the points with all \(b_i=0\) and rank of \(H\) exactly \(q\). A point with this rank belongs to at least one chart, including when central coefficients vanish. The auxiliary equations impose only the indicated units.

## 2. The rank rule with no target parameters

For each chart take \(d\) to be the maximum of \(3\) and the total degrees of all \(f_i,m_j\). Define
\[
 B=d^N,\qquad h_0=\binom{N+B}{N},\qquad L=B+d h_0 .
\]
In the monomial basis of \(\mathbb Q[y]_{\le L}\), form the columns
\[
 \mathcal A=\{\,y^\beta f_i:\ |\beta|+\deg f_i\le L\,\},\qquad
 \mathcal U=\{\,m_1^{\nu_1}\cdots m_s^{\nu_s}:|\nu|\le h_0\,\}.
\]
All entries are rational numbers formed from the branching coefficients. In particular \(\mathcal U\) includes the constant word \(1\).

**Theorem.** Include \(r-q\) in the answer exactly when at least one chart of rank \(q\) satisfies
\[
       \operatorname{rk}[\mathcal A\mid\mathcal U]
        -\operatorname{rk}\mathcal A=\binom{s+h_0}{s}.                 \tag{1}
\]
The result is the required set on one dense open of \(Z_K^\circ\). Equation (1) gives an exact test even when the relative incidence ideal has nilpotents or embedded components. The theorem uses the previously proved generic smoothness of the actual adjoint fibers. It gives a component-existence and dimension rule, not a new proof of that smoothness theorem. The bound is for termination. A structural factorization or an exact smaller certificate is usually preferable to building the dense matrices.

**Why a finite set of central words detects dominance.** Consider the scheme \(X_f=\operatorname{Spec}\mathbb Q[y]/(f)\) and \(m:X_f\to\mathbb A^s\). If its geometric image is dense, no nonzero polynomial in the central coordinate functions vanishes on it. A dependence of the added columns modulo \(\mathcal A\) would give such a polynomial. Thus the rank gain is maximal.

Conversely, suppose the geometric image is not dense. Work for the proof over \(k=\mathbb Q(c_1,\ldots,c_s)\), with the \(c_j\) indeterminate. The system
\[
                       f=0,\qquad m_j-c_j=0
\]
has no geometric point over \(k\). This equivalence follows by localizing at the nonzero elements of \(\mathbb Q[c]\), or by constructibility of the image. It is unchanged by extension of the constant field to \(\mathbb C\). The affine effective Nullstellensatz gives a unit-ideal identity all of whose products have \(y\)-degree at most \(B\), since \(N\ge2\) and the degree bound is at least three. This use of the effective Nullstellensatz and its conversion to solving a linear system are published tools. [Kollár, *Sharp effective Nullstellensatz*](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf) · [Sombra, *A Sparse Effective Nullstellensatz*, introductory bound and linear system](https://www.maia.ub.edu/~sombra/publications/sparse-nss/sparse4.pdf#page=1)

In the degree-\(B\) monomial space this identity expresses the constant column as a combination of monomial shifts of \(f_i\) and \(m_j-c_j\). Its matrix has \(h_0\) rows and its entries are affine-linear in \(c\). Choose a basis of its column space and a nonzero row minor \(\Delta(c)\) on those columns. By Cramer's rule \(\Delta\ne0,\ \deg_c\Delta\le h_0\), and clearing this one minor expresses \(\Delta(c)\) as a combination whose multiplier coefficients are polynomials of \(c\)-degree at most \(h_0\). All the original \(y\)-shifts still have product degree at most \(B\). Substitute \(c_j=m_j(y)\). The terms with \(m_j-c_j\) disappear. Each surviving multiple of \(f_i\) now has degree at most \(B+d h_0\) and expands into columns of \(\mathcal A\). Thus \(\Delta(m)\) lies in their span. The nonzero polynomial \(\Delta(c)\) supplies a nontrivial dependence among the added columns, even when \(\Delta(m)\) is the zero polynomial before reduction. This proves (1) detects precisely dense image. The argument never assumes \((f)\) is radical. For example a power of a central word may vanish in the quotient when the word itself does not. Testing only linear words on the full incidence scheme would miss this case.

## 3. Why this computes dimensions of the actual group fibers

For \(h\) centralizer-exact, let \(c_j=B(h,H_j)\) in the chosen central cocharacters, an invertible linear identification. Equivariance gives \((\operatorname{Ad}(g)-1)\theta(g)=0\) identically. Therefore the stabilizer equations for \(h\) are in the ideal of the actual fiber. On \(K\), the Maurer–Cartan frame identifies the fiber equations with the coefficients of \(d\chi_{\rm Ad}-\sum c_j\,d\log z_j\) on the central cover. The regular adjoint quotient is smooth and surjective onto its quotient coordinates. Each quotient point has a regular representative in \(K\), including on reflection walls. At a fiber point \(Z_G(g)\subseteq Z_G(h)=K\), so \(K\)-regular and \(G\)-regular agree there. The completed local ring of the actual regular group fiber is a formal power-series extension of relative dimension \(\dim K-r\) of that of
\[
                    b_i=0,\qquad m_j=c_j .
\]
The finite central cover is étale and its quotient-coordinate action is free in the central factor. It preserves local dimensions. These statements give both implications between quotient and actual regular fibers. [Critical presentation and Steinberg regular representatives](GENERAL_CAYLEY_FIBER_CRITICAL.md) · [Consolidated proof and audit](ADJOINT_GENERIC_FIBER_THEOREM.md)

Choose the dense open from the adjoint generic-smoothness theorem. Smooth surjective group pullback and finite étale descent give smooth quotient fibers there. The Jacobian of the displayed equations in the commuting frame \(\nabla\) is the full \(H\). At any such point its corank is the actual local dimension, hence the dimension of the unique irreducible component through the point. The formal group directions add exactly the orbit dimension. Counting distinct dimensions requires no assumption that a finite cover preserves the number of components.

Finally a chart with dense image contains a nonempty open in its image by constructibility. A nondense chart is removed by deleting the closure of its image. There are only finitely many charts. Intersect their opens, the smooth open and \(Z_K^\circ\). On the resulting single dense open each rank admitted by (1) occurs at every target, and each excluded rank is absent. This proves both realization and exhaustion, without restricting to regular semisimple source points.

The older stabilizer theorem identifies the image of a generically smooth *known* relative component by a torus symmetry of its critical values. If such a component dominates, some chart in (1) detects its generic rank. Conversely (1) can operate on a whole chart without extracting its prime components or the varieties of critical values. It tests **relations among products** of the central moments over the original chart. For a second construction purely on torus orbits, the reflection-stratum rule recovers the missing normal derivatives from Weyl-invariant root moments. [Critical-value stabilizers](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) · [Independent reflection-wall argument](ADJOINT_ROOT_MOMENT_JETS.md)

## 4. What the rule explains on actual root systems

**Classical groups.** In type \(A\) the full branching polynomial is the product of the defining trace and its dual minus one. The fundamental-coordinate equations force every general nonzero block to have size at most two. With only two-blocks the central differential cannot dominate. A singleton permits dominance when all block sizes are at most two. In \(B,C,D\) the defining exterior or symmetric square expresses the fiber through one scalar trace and a block quartic. A regular nonzero block must have size at most four. The residual rank bound is respectively \(2,1,3\) (with \(SO_2\) absorbed into a \(GL_1\) block). The constraints are sufficient. Over the independent generic central targets the only remaining scalar that could vary continuously is the defining trace. The spectral trace identity forces it to be algebraic. Thus the only occupied rank in each nonempty case is \(r\), and all excesses are zero. These all-rank evaluations reuse the previous classical spectral and existence lemmas. [Detailed specialization and exceptional patterns](ADJOINT_COEFFICIENT_CONTROLS.md) · [Classical nonemptiness proof](CLASSICAL_ADJOINT_FIBERS.md)

There is a small direct check of why products of central moments occur. In \(SL_4\) with two blocks of size two, write \(a=z^2+z^{-2}\), \(b=2(z^2-z^{-2})\). The character and central moment are \(x^2+y^2+axy-1\) and \(m=bxy\). For its two derived gradients \(g_x,g_y\) one has \(2g_x-a g_y=(4-a^2)x\), so
\[
                        m^2=-4xy^2(2g_x-a g_y).
\]
This dependence proves that no rank chart dominates. Simply inverting the derived Hessian would discard the locus \(a^2=4\) without proving its image is small.

**The exceptional \(A_5\) series.** For a single \(SL_6\) derived factor in a simply laced group, every nontrivial external constituent is fundamental: projection of an external root has squared norm less than two, while a sum of two fundamental dominant weights has squared norm at least two. The internal adjoint contributes \(x_1x_5-1\). A unit change of quotient coordinates removes the linear terms in \(x_1,x_5\), and their two derived equations eliminate this paired block. The remaining polynomial has the form
\[
                 Q(z)+x_2P_2(z)+x_3P_3(z)+x_4P_4(z).
\]
The \(P_i\) are characters of the central multiplicity spaces. In the nonempty cases their nonzero entries, up to choice of central isogeny and order, are the complete sets of nontrivial elementary symmetric characters of the indicated auxiliary special linear tori:

| Ambient group and \(A_5\) Levi | Coefficient equations on the center | Excess | Regular group dimension |
|---|---|---:|---:|
| \(E_6\) | \(SL_2\) trace | 2 | 32 |
| \(E_7\), retained nodes \(2,4,5,6,7\) in Bourbaki numbering | \(SL_3\) trace and dual trace | 1 | 31 |
| \(E_7\), other two standard embeddings | An interior coefficient is a Laurent unit | empty | — |
| \(E_8\), every standard embedding | \(SL_3\) trace and dual trace, and an independent \(SL_2\) trace | 0 | 30 |

For a central \(SL_j\) torus, vanishing of all these elementary characters means that the eigenvalues are the distinct roots of \(t^j+(-1)^j\). The zero scheme is nonempty, finite and étale. Its logarithmic Jacobian has rank \(j-1\). At such a central point the remaining equations are \(DQ+\sum x_iDP_i=c\), so they determine exactly \(s\) independent combinations of the three variables. Conversely the three equations \(P_i=0\) are forced by the original ideal. A Laurent unit prevents them from having any solution. This proves the complete table, on every exact target, with a common mechanism: each independent central condition uses up one of the three potential excess directions. The finite central source locus supporting these fibers lies in the zero set of the branching coefficients. The proof retains it throughout. [All embeddings and independent root verification](SINGLE_A_LEVI_BRANCHING.md) · [Earlier \(E_6\) contact control](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md)

**Two further tests.** For every single \(A_2\) derived Levi in \(E_6,E_7,E_8\), the paired coordinates eliminate globally, leaving a Laurent polynomial on the central torus. The nonconstant exponents span the central space, and their coefficients are negative. At the identity the logarithmic Hessian is therefore negative definite. This proves that the logarithmic gradient dominates with generically finite fibers. This gives excess zero and pure group dimension six. In a different comparison, the *entire* restricted central character \(19+12(z+z^{-1})+6(z^2+z^{-2})\) is identical for a \(B_5\) Levi and a \(C_5\) Levi. In \(B_5\) the generic regular fiber has dimension 14. In \(C_5\) a derived fundamental coordinate has unit derivative and the fiber is empty. Thus even keeping the central multiplicities and the zero piece's dimension does not replace the full derived-module coefficients. [Proofs and the distinguishing terms](SINGLE_A_LEVI_BRANCHING.md) The two single-factor embeddings of type \(A_2\) in \(F_4\) also have generic excess zero. In the short-root calculation, compatibility on the singular quadratic block forces its image to lie over a proper target subset. [Full \(F_4\) boundary check](F4_PURE_A2_EXCESS.md)

## 5. Independence, attribution and remaining directions

The two exceptional \(A_5\) outcomes in \(E_7\), the pure \(E_8\) outcome, and the single-\(A_2\) nonemptiness calculation are consequences beyond the prior smooth-or-empty theorem. The new \(E_7\) positive excess also shows that the previously known \(E_6\) example is part of a rank-dependent family. The root-packet calculations were checked both by simple reflections in Cartan coordinates and by filtering the Euclidean \(E_8\) root model and projecting weights. The latter test constructs its own simple system and enumerates every standard chain; it does not load the other checker’s polynomials. [Euclidean checker](tools/check_euclidean_fiber_packets.py) · [Cartan checker](tools/audit_single_a_branching.py) · [Classical and rank-one controls](tools/check_adjoint_coefficient_controls.py)

Kostant–Michor supply the trace map, torus restriction and centralizer properties. Steinberg's regular quotient and the effective Nullstellensatz are classical inputs. The previous adjoint scheme reduction, generic smoothness by cases, and classical classification are project inputs. The coefficient rule, its target-free finite bound, the reflection-wall formulation and the stated branching consequences are deductions in this work, internally audited. The coefficient rule is an algorithmic classification. Finding a small diagram formula outside the structural families, computing the number of orbits, treating every special target, and replacing the existing generic-smoothness proof by a uniform proof are separate research problems. [Kostant–Michor](https://arxiv.org/abs/math/0109066) · [Scheme proof and audit dependencies](review/adjoint-generic-fibers/README.md) [Next structural goal and resolution criteria](ADJOINT_EXCESS_RESEARCH_GOAL.md)
