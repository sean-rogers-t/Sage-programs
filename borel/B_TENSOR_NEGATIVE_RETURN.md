# Negative Weyl return occurs for irreducible tensor representations of Spin

## The result

For \(\operatorname{Spin}_{2n+1}\), \(n\ge2\), and a nontrivial tensor highest weight (integral vector coordinates), label the two Spin lifts of every vector inverse of the Springer–Cayley map. Simultaneous continuation over the **ordered** Cartan always has positive total sign on the lifts. A Weyl return need not. This refers to the product of the internal exchanges over all pairs, without assuming a full symmetric group on the pairs.

**Theorem.** A negative total occurs for an irreducible representation already at \(n=16\), the least possible rank. One such dominant highest weight, in vector coordinates, is
\[
 (25,25,24,24,20,20,19,19,6,6,5,5,1,1,0,0).
\]
Its ordinary Dynkin labels are one at nodes \(2,6,10,14\), four at nodes \(4,12\), thirteen at node \(8\), and zero elsewhere. The short reflection has negative total. Every long reflection has positive total. Thus on unmarked and Lie bases the extra sign is exactly the parity of coordinate inversions.

There are infinitely many such irreducibles in **each** of the following ranks:
\[
      n=2^e,\ e\ge4,\qquad
      n=2^e-2,\ e\ge8 .
\]
In these same ranks there are infinitely many irreducibles with positive total as well. We give a construction and proof below. The existence result concerns the sign. It does not determine the whole monodromy of these high-rank examples.

These are project deductions. We use the [binary sign theorem](B_TENSOR_BINARY_RETURN.md), including its all-weight lower-rank exclusion. Our ingredients for the negative direction are finite differences, the standard alternant and Jacobi–Trudi formulas for Schur polynomials, and the small exact rank certificates given below. No literature priority is claimed.

## The sign test in staircase form

Set \(m=n-1\). Let \(X\) consist of \(n\) distinct odd integers, all congruent to one modulo four. Their absolute values are distinct. Sort the absolute values in decreasing order \(b_i\) and put
\[
                      \lambda_i=(b_i-2n+2i-1)/2 .
\]
This is an integral dominant weight because successive absolute values differ by at least two. Exclude the trivial weight. The signed shifted entries in the binary theorem are exactly \(X\), up to permutation.

For \(r+s=m\) form the \(n\)-by-\(m\) evaluation matrix at \(X\) of exponents
\[
           0,2,\ldots,2r-2,\qquad 1,3,\ldots,2s-1 .
\]
The short-return sign is minus one to the number of rank drops with \(\binom mr\) odd. The latter condition means the binary expansions of \(r,s\) are disjoint. For this criterion it is essential to test **all** maximal minors in proving a drop. One nonzero minor suffices to exclude a drop.

Put \(\delta_j=(j,j-1,\ldots,1)\), including the empty partition. Sorting the columns, the maximal minor after deleting \(x\in X\) is a Vandermonde times the staircase Schur function
\[
 s_{\delta_j}(X\setminus x),\qquad
          j=\begin{cases}
             r-s-1&r>s,\\
             s-r&r\le s .
          \end{cases}
\]
This follows by subtracting the consecutive staircase exponents from the increasing exponent list and reversing. As \(r\) runs from zero to \(m\), \(j\) runs bijectively over \(0,\ldots,m\).

This description already supplies infinitely many positive examples in every rank. Take distinct **positive** \(x_i=1\bmod4\) giving a nontrivial weight. All the tested Schur functions are positive by the tableau formula.

Two standard staircase properties are particularly useful here. We give the short proofs to specify their scope.

1. \(s_{\delta_j}\) depends only on the **odd** power sums through \(2j-1\), with rational coefficients. Indeed the largest complete-symmetric index in its Jacobi–Trudi matrix is \(2j-1\). Multiplying the generating series of the complete functions by an even series of constant term one leaves the determinant unchanged. Each row receives only lower rows, since their starting indices fall by two and rows below the bottom would be zero. Use the exponential power-sum formula to remove all even terms in the logarithm of the generating series. In particular a pair of **opposite letters** may be removed exactly from any staircase evaluation.
2. Scale a subalphabet \(A\) of \(d\) letters by \(t\to\infty\), leaving \(B\) fixed. For \(j\ge d\) the highest possible power of \(t\) has coefficient
\[
       s_{(j,j-1,\ldots,j-d+1)}(A)\ s_{\delta_{j-d}}(B).
\]
Indeed the largest diagram on the first \(d\) letters in a semistandard tableau consists of all the first \(d\) rows. The first factor equals
\(\prod_{x\in A} x^{j-d+1}\prod_{x<y,\ x,y\in A}(x+y)\)
with any fixed indexing order, by the difference of squares in the alternant. For \(j<d\) the top coefficient is simply \(s_{\delta_j}(A)\).

## One block and the least rank

For a positive integer \(u\), put \(h=2u+2\) and \(M=2^h\). Use a block of \(M\) letters
\[
       x_S=(-1)^{|S|}\left(a+\sum_{i\in S} d_i\right),
       \qquad S\subseteq\{1,\ldots,h\}.
\]
Take \(a=1\bmod4\), \(d_i=2\bmod4\), so every letter has the desired residue. We will use generic choices, avoiding coincidences, zeros and opposite pairs. Every odd power sum through \(2u+1\) vanishes on a full block. It is an alternating finite difference of a polynomial of degree below \(h\).

Take \(u=1,\ a=1,\ d=(2,6,18,54)\). Then in binary subset order
\[
 X=(1,-3,-7,9,-19,21,25,-27,-55,57,61,-63,73,-75,-79,81).
\]
Deleting **any** letter \(x\) gives first and third power sums \(-x,-x^3\). Hence \(s_{(2,1)}=(p_1^3-p_3)/3\) vanishes on every such deletion. Equivalently the polynomial with the 16 letters as roots lacks powers 15 and 13. It gives a relation among the matrix columns for \(r=9,s=6\).

For every other \(r\), the minor formed by the **first fifteen rows** is nonzero modulo 10007. The [reproducible script](tools/audit_b_tensor_negative.py) checks each determinant and independently computes every rational rank in this example. Only \((9,6)\) drops, to rank 14. As \(\binom{15}{9}\) is odd, the sign is negative. Sorting absolute values recovers the displayed highest weight. The necessary congruences in the [rank bound](B_TENSOR_BINARY_RETURN.md) exclude all \(2\le n<16\), since their first progression starts at \(m=15\) and every later one starts higher. Rank one is deliberately outside this statement. There the univariate gradient has opposite outer coefficients, so its vector inverse product is minus one.

## The block construction

Use \(u=1\) or \(3\). Take \(b\ge1\) full blocks with independent parameters and erase the last \(u-1\) letters of the **first** block in binary subset order. Then
\[
                 n=bM-u+1,\quad m=bM-u .
\]
For a generic choice we claim that **exactly** \(j=u+1\) gives a rank drop among all \(m+1\) tests, before imposing the binary parity condition.

First delete any one more letter to form a maximal minor. The low odd power sums are exactly those of the \(u\) negated missing letters. By property 1 we can use just those letters in \(s_{\delta_{u+1}}\). The result is zero, since the partition has length \(u+1\). This proves the required drop in every block count.

For the other directions it suffices for each \(j\) to produce one deletion giving a nonzero Schur polynomial in the parameters. Their simultaneous nonvanishing then holds on a dense open. The coefficient tests for \(b=1\) are as follows. Use \(a=1,\ d_i=2\cdot3^{i-1}\), and evaluate over \(\mathbb F_{10007}\). In both sizes the full block is distinct modulo that prime. Take the first \(M-u\) rows of each alternant. Direct modular determinant evaluation leaves just the following zero.

| \(u\) | \(M\) | \(n\) | \(r\) | \(s\) | \(j\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 16 | 16 | 9 | 6 | 2 |
| 3 | 256 | 254 | 129 | 124 | 4 |

We also need \(s_{\delta_j}\) on a **full** block for \(M-u+1\le j<M\). Only \(u=3,\ j=254,255\) occur. The full ascending alternant determinants modulo the same prime are respectively 3833 and 2715. All these checks are in the script. They certify nonvanishing over characteristic zero.

Now append a full new block to an old valid family of size \(n_0\).

* For \(j<n_0\), \(j\ne u+1\), delete the old witness letter. Specializing the new block to zero preserves that nonvanishing. Here and below the specializations test polynomial identities only, so the testing parameters need not satisfy the final integer congruences.
* If \(n_0\le j<M\), delete an arbitrary old letter. Scale the new block to infinity. The full-block checks give nonzero top coefficient by property 2.
* If \(M\le j<n_0+M\) and \(j-M\ne u+1\), delete the old witness for \(j-M\). Scaling the new block to infinity gives a nonzero coefficient by the second property, since a general new block has distinct nonzero absolute values.
* The only potential obstruction is \(j=M+u+1\). A naive scale argument now gives the very zero we forced in the old family. Instead choose **in the test specialization** \(d_3=d_1+d_2\) in the new block. For each choice of the remaining shifts, selecting the third alone or the first two alone gives an opposite pair. Remove these pairs by property 1. Exactly \(3M/4\) letters remain, generically nonzero with distinct absolute values. Indeed these were the only equal subset sums for otherwise independent shifts. Now use the old witness for \(j-3M/4=M/4+u+1<n_0\), and scale the shortened new block. Property 2 supplies a nonzero coefficient.

This induction proves the claim for all \(b\).

## Applying the parity condition and realizing integer weights

The exceptional index \(j=u+1\) corresponds to
\[
             r=bM/2+1,\qquad s=bM/2-u-1 .
\]
The low digits do not overlap since \(u=1,3\) are odd and small. Above the low \(\log_2(M/2)\) places the two integers read \(b,b-1\), respectively. Thus the rank drop has odd multiplicity **exactly when \(b\) is a power of two**. This explains both infinite series in the theorem. In particular this construction does **not** give all multiples of 16. For instance the single drop for three generic size-16 blocks has even multiplicity. One cannot infer positive density of negative ranks from the block argument.

The admissible integer congruences are Zariski dense, being independent arithmetic progressions in each parameter. Hence generic nonvanishing admits integral examples. Common positive scaling by \(1\bmod4\) preserves the tested ranks by column scaling and gives infinitely many distinct nontrivial weights in each stated rank.

There is also a deterministic, though very large, choice requiring no search. Substitute \(a=1+4Y\) and every \(d_i=2+4Y'\), with separate variables in every block. Let \(D=2m^2+3\). Every tested square determinant becomes an integer polynomial of total degree below \(D\) and sum of absolute coefficients at most \(m!\,53^D\). Indeed each letter has coefficient sum at most \(5+8\cdot6\), and the determinant expansion has at most \(m!\) terms. Pairwise sum and difference tests on letters obey the same bound. Choose an integer \(B>1+m!\,53^D\). Substitute the successive variables, indexed from zero, by \(B^{(D+1)^i}\). Distinct monomials then have distinct exponents of \(B\), and the leading surviving term dominates. Thus every nonzero test polynomial remains nonzero, giving explicit valid weights.

The argument does not decide which other ranks admit a negative total. In particular the sufficient families here and the necessary binary congruences leave a gap. What is settled is the existence, the least rank in the binary theorem, and two infinite series for genuine irreducibles.
