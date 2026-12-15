# Exterior singletons for the nonzero pin quadratic

Use [the velocity moments](A_STRICT_CHANGE_MEANS.md) with
\(k\ne0\), \(0< D_*=p-1\), \(\gamma=1\).
This project deduction gives an independent proof for
a remaining case of the [centered transfer](A_STRICT_CHANGE_CENTERED.md).
Suppose every nonsingleton maximal pin cluster has zero
coefficient sum, and some active singleton exists.
A **group** means a class of equal limiting active
residues after common rescaling. There are at least
two groups by noncancellation of the exposed character
terms when all active ratios reduce to one.
A **clique** is a class given by \(2d_{ij}<D_*\),
where \(d_{ij}\) is the reference edge order.
A **cluster** is a maximal pin cluster.
Clusters refine cliques, which refine groups.

**Claim.** Every valuation-preserving derivation as in
the velocity moments fixing the isolated-to-active ratio
has active velocity difference order at least \(p\).

Assume otherwise. Write \(S=\lambda^t\lambda\),
\(E=-\lambda^tD\lambda>0\), with \(D\) the negative
pin Laplacian. The [pin jet](A_STRICT_SECOND_LARGE.md)
and (3)–(4) of the velocity moments give
\[
 3a=k^2-4E/S^2,\qquad k S=-2\sum_i d_i^0\lambda_i,\qquad
 m_i=m_C=a+2\kappa_C/S\quad(i\in C).
\]
Here \(D\lambda=-\kappa_C\lambda\) on each cluster,
\(\kappa_C>0\) on nonsingletons and zero on singletons.
The weighted errors in the moment proof are needed only
for this eigenvalue assertion and the zero sum
\(\sum_{i\in I}\lambda_i=0\) on each clique \(I\).

## 1. Transferring with a scalar correction

Take clusters \(C,J_0\) in distinct groups, with \(C\)
nonsingleton and \(J_0\) allowed to be a singleton.
Put
\[
  \tau_{C,J_0}=(2m_C+m_{J_0})/k,\qquad
  \tau_{J_0,C}=(2m_{J_0}+m_C)/k.
\]
The first number is nonzero. Indeed use two opposite
coefficient signs on \(C\) and one slot on \(J_0\).
The triangle product with its reverse has order \(2D_*\)
and positive leading coefficient, by the internal pair
residue \(-D_{il}\) and crossing pairs
\(P_{ij}/u\to-k\lambda_i\lambda_j\).
By reality the sum has order \(D_*\).
The second parameter is likewise nonzero if \(J_0\)
is nonsingleton.

Use the transposed interpolation matrices \(A_C,A_{J_0}\)
of [the pin transfer](A_STRICT_SECOND_FINAL_PIN.md).
The matrix for a singleton is zero. Its argument fixing
internal signs carries over unchanged, since every external
triangle through an internal pair has positive order and
the mixed derivative agrees in residue with the reference.
In this gauge the entries \(B_{ij}\), \(i\in C,\ j\in J_0\),
have a common order by the triangle product and sum with
a second slot of either cluster. Write \(X\) for their
leading coefficient matrix. Every entry is nonzero.
For an active \(l\) outside the two clusters, put
\[
        c_l=\operatorname{res}(B_{il}B_{lj}/B_{ij})
            =\operatorname{res}(V_{ilj}/P_{ij}).
\]
These are defined and independent of \(i,j\).
Indeed on such a triple the two orientations together
cost strictly more than \(2D_*\) by the product of
the three pairs, two across groups and a third of
positive cost. The sum has order at least \(D_*\).
Therefore \(c_l\) is either zero or
\(-(m_C+m_{J_0}+m_l)\lambda_l/k\).
The choice is uniform on all three clusters.

For this uniformity, if three groups occur, all edge
orders are constant in each of the six directions
between clusters after interpolation gauges. If two
clusters share a group, gauge instead to make all
entries from a fixed slot of the other group to this
group equal to one. Every entry within that group
becomes integral by the two crossing pairs and the
triangle estimate, and all off-diagonal entries in
one cluster are units. The choice of a surviving
orientation through the fixed slot is equivalent to
a unit in the corresponding direction between the
two clusters. Opposite choices on varying a slot within
one cluster would give a directed triangle of units
whose reverse has positive order, contrary to the
triangle sum bound. To vary the slot in the other
group return to the interpolation gauges and use
the constancy of the orders across groups.

Thus the sum \(\sigma_{C,J_0}=\sum_l c_l\) receives
contributions only from singletons, since every third
nonsingleton has zero coefficient sum. The isolated
term vanishes by (4) of the pin jet calculation.

The \(j\)-derivative of \(P_{ij}\) in the pin variables
gives \((B^2)_{ij}/B_{ij}-2B_{jj}\to\tau_{J_0,C}\lambda_j\).
Keeping the contributions of the two chosen clusters as
matrix products now gives
\[
   A_C X=X\left(
       \operatorname{diag}_{j\in J_0}(2d_j^0+\tau_{J_0,C}\lambda_j)
                  - A_{J_0}-\sigma_{C,J_0}\operatorname{Id}\right).
                                                               \tag{1}
\]
In particular the column space remains invariant under
\(A_C\).

The same skew factor calculation as in the pin transfer
on \(C\) uses \(\tau_{C,J_0}\ne0\). The factors are the
affine functions of the pin offsets \(y_i\) taking values
\(r_i=1/(R_iX_{ij})\) and \(1/(\lambda_i r_i)\), where
\(R_i=\prod_{l\ne i\ {\rm in}\ C}(y_i-y_l)\).
For size at least three their product and skew determinant
force all columns proportional. As \(A_C\) is nilpotent
and (1) holds, these columns lie in its kernel, spanned
by \((1/R_i)_i\). Thus \(1/\lambda_i\) is affine in
\(y_i\), impossible by the
[reciprocal Laplacian sum](A_STRICT_ROUTE_PIN_REVIEW.md).
This proves \(|C|=2\), and by reversal also \(|J_0|=2\)
when it is nonsingleton.

If \(X\) has rank one the kernel conclusion still holds
and the skew identity on \(C\) gives
\[
               \tau_{C,J_0}\lambda_i=-2d_i^0\quad(i\in C).
                                                               \tag{2}
\]
If \(X\) has rank two, the reverse matrix has rank two
by the scaled entrywise reciprocal formula in size two.
Apply (1) in reverse. The matrix on the right must be
nilpotent, with trace \(-2\sigma_{J_0,C}\), since
\(\sum_{i\in C}\lambda_i=\sum_{i\in C}d_i^0=0\).
Hence its scalar correction vanishes. Its zero determinant
then gives (2) as in the pin transfer.

For fixed \(C\), (2) forces every external cluster
to have the same \(m\). There exists a nonsingleton
with an external singleton. Otherwise all nonsingletons
and all singletons would lie in the same group. Since
\(m_C>a\) on every nonsingleton, all nonsingletons must
therefore lie in one group, and each has an external
singleton.

## 2. The pure singleton clique

Let \(S_C=\sum_{i\in C}\lambda_i^2\) and \(S_0>0\)
be the sum of these masses over all singleton clusters.
Multiply (2) by \(k\lambda_i\) with an external singleton
as \(J_0\), and sum over the nonsingletons. By the pin
trace and \(E=\sum_C\kappa_C S_C\) this gives
\[
     k^2 S=\sum_{C\ {\rm nonsingleton}}(2m_C+a)S_C
           =3a(S-S_0)+4E/S .
\]
The first pin equation now yields \(a=0\), so every
\(m_C\) on a nonsingleton is positive.

No singleton belongs to a clique containing a nonsingleton
\(C\). Otherwise the clique sum and centeredness would
require at least two singletons in that clique.
But (5) of the velocity moments then gives \(m_C+2a=0\)
by varying the slot on \(C\), impossible.

Fix \(h\in C\) and choose an exterior clique \(J\).
It consists of singletons and has at least two slots
by its zero coefficient sum. Write
\(W_{hlx}=\operatorname{res}(V_{hlx}/u)\) when
\(x\in J\) and \(l\ne x\) is any active singleton.
These are defined and at most one orientation survives.
In fact \(h,x,l\) are in three distinct clusters,
and the sum of orientations divided by \(u\) reduces to
\(m_C\lambda_h\lambda_x\lambda_l\ne0\).
Equation (1) with \(J_0=\{x\}\) has a scalar on its
right, necessarily zero by nilpotence. Thus
\[
       \sum_{l\ {\rm singleton}:\ W_{hlx}\ne0}
                           \lambda_l=-\lambda_x .             \tag{3}
\]
Indeed \(\tau_{J_0,C}=m_C/k\), and the surviving
contributions to \(\sigma_{C,J_0}\) are
\(-m_C\lambda_l/k\) by §1.

For \(x,y\) distinct in \(J\) there is no path
\(y\to l\to x\) through any other singleton, with
arrows meaning \(W_{hyl},W_{hlx}\ne0\).
Indeed
\[
        V_{hyl}V_{hlx} P_{yx}=P_{hl}V_{hyx}V_{ylx}.
\]
The left side for such a path costs \(2D_*+2d_{yx}\).
The right side costs more. We have
\(\nu P_{hl}\ge D_*\) by separation of the cliques
and \(\nu V_{hyx}\ge D_*\). Also
\(\nu V_{ylx}>2d_{yx}\). For \(l\) outside \(J\)
the triangle costs at least \(D_*>2d_{yx}\)
by its sum and the two crossing pairs.
For \(l\in J\) it costs at least
\(\min(D_*,d_{yl}+d_{lx}+d_{xy})>2d_{yx}\)
since the largest distance is repeated and all
three are positive.

The complete orientation on \(J\) thus has at most
two vertices, hence exactly two, say \(x\to y\).
Every singleton outside \(J\) contributes to (3)
on both or on neither of these vertices by the same
path test. The sum in (3) at \(y\) is therefore
\(-\lambda_x+\lambda_x=0\), impossible since
\(\lambda_y\ne0\). This proves the claim.

As an independent last check, the two slots in \(J\)
have the same velocity by the clique moments. The
skew error entry on their pair vanishes by expanding
the commutator. Loop terms agree past order \(D_*\)
since both diagonal residues and the pair residue vanish.
Another singleton gives two triangles of order
strictly above \(D_*\) by their product and \(a=0\).
Every nonsingleton cluster contributes zero by uniform
orientation, common velocity and zero coefficient sum.
Hence both weighted errors vanish on this clique,
forcing \(\xi=\eta=0\) in (1) of the velocity moments,
also impossible by its (3).
