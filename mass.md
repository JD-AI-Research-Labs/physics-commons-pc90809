# A bound for the full negative mass at fixed marginal

Let $m\ge n\ge2$ and let $C=(C_{ij})$ be the Choi matrix of a positive trace-preserving map $\Phi:M_m\to M_n$, so $C_{ij}=\Phi(E_{ij})$ in the input Schmidt basis. Write $s_1\ge\dots\ge s_m\ge0$, $S=\operatorname{diag}(s)\otimes I_n$ and $W=SCS$. The sum $R_k(s)$ is taken over the $k$ largest products $s_i s_j$, $i<j$. We use no normalization of $s$.

**Theorem.** The sum of the absolute values of all negative eigenvalues of $W$ satisfies
$$
 \operatorname{Tr}W_-
 \le B_n(s):=\sum_{1\le i<j\le n}s_i s_j
     +\frac{n-1}{2}\sum_{j>n}s_j^2. \tag{1}
$$
In particular [PC-90809](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) holds for every positive trace-preserving map and every allowed
$$
 k\ge\left\lceil\frac{m(n-1)}2\right\rceil .
$$
For a specific $s$ it suffices to have $R_k(s)\ge B_n(s)$. When $n=m$, (1) is the existing full pair bound. The improvement over that bound concerns $n<m$.

We build on the pair estimate and the lowering argument from [Abylkairov, #6426, Lemmas 1 and 6](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md). The key point here is that the cost of increasing a large coefficient can be charged entirely to pairs within the first $n$ positions. This uses the diagonal term of the same projector as the off-diagonal terms.

## Pair and row estimates

Let $P$ be any orthogonal projector, $Q=2P-I$, and define real numbers
$$
 x_{ij}=-\operatorname{Re}\operatorname{Tr}(Q_{ji}C_{ij})\quad(i\ne j),
 \qquad M_i=\operatorname{Tr}(P_{ii}C_{ii})\ge0 .
$$
Then $x_{ij}=x_{ji}$ and
$$
 -\operatorname{Tr}(PW)=\sum_{i<j}s_i s_j x_{ij}-\sum_i s_i^2 M_i. \tag{2}
$$

For any block-positive matrix $A$ put $d_i=\operatorname{Tr} A_{ii}$. Then $\|A_{ij}\|_1\le\sqrt{d_i d_j}$. Indeed, in an orthonormal eigenbasis of a unitary polar factor of $A_{ij}$, the sum of absolute diagonal entries is its trace norm. For each basis vector $g$, the matrix $(g^*A_{ij}g)_{ij}$ is positive. Bound each absolute diagonal entry by the geometric mean of the corresponding diagonal blocks' entries and sum by Cauchy–Schwarz. Applied to $C$, this gives $|x_{ij}|\le1$ because $d_i=1$ and each block of $Q$ is a contraction.

We also have
$$
 \sum_{j\ne i}|x_{ij}|-2M_i\le n-1. \tag{3}
$$
To prove it, let $\Psi=\Phi^*$ be the adjoint for the Hilbert–Schmidt inner product. It is unital by trace preservation and positive by testing on rank-one projectors. For Hermitian $H=\sum_a h_a F_a$ in spectral form, the map $Vv=(\Psi(F_a)^{1/2}v)_a$ is an isometry. With $T=\bigoplus_a h_a I_m$ one gets
$$
 \Psi(H^2)-\Psi(H)^2=V^*T(I-VV^*)TV\ge0 .
$$
Choose a Hermitian Hilbert–Schmidt orthonormal basis $H_\alpha$ of $M_n$. For example, take diagonal matrix units together with $(E_{ab}+E_{ba})/\sqrt2$ and $i(E_{ab}-E_{ba})/\sqrt2$ for $a<b$. These also form a complex orthonormal basis and $\sum_\alpha H_\alpha^2=nI_n$. Parseval and the preceding inequality give
$$
 \sum_j\|C_{ij}\|_F^2
 =\sum_{\alpha,j}|\operatorname{Tr}(H_\alpha C_{ij})|^2
 =\sum_\alpha(\Psi(H_\alpha)^2)_{ii}\le n.
$$
Here $\operatorname{Tr}(H_\alpha C_{ij})=(\Psi(H_\alpha))_{ji}$. Also $\sum_j\|Q_{ji}\|_F^2=n$ by unitarity. Since $2M_i=1+\operatorname{Tr}(Q_{ii}C_{ii})$, Cauchy–Schwarz over the **entire** column of $Q$ and row of $C$ bounds the left side of (3) by
$$
 \sum_j\|Q_{ji}\|_F\|C_{ij}\|_F-1\le n-1 .
$$

## Capping and restoring the first coefficients

For any block-positive $W$ on $\mathbb C^m\otimes\mathbb C^n$ the output-side pair estimate gives
$$
 -\operatorname{Tr}(PW)\le\frac{n-1}{2}\operatorname{Tr}W . \tag{4}
$$
In fact, interchange the tensor factors and denote the traces of the resulting $n$ diagonal blocks of $W$ by $d_a$. The diagonal contributions are nonpositive in the negative pairing and each pair contributes at most $\sqrt{d_a d_b}$, by the pair estimate and the contraction bound on blocks of $2P-I$ in this ordering. Sum $\sqrt{d_a d_b}\le(d_a+d_b)/2$.

Put $c=s_n$. With each of the first $n$ entries replaced by $c$, (4) gives an upper bound $\binom n2 c^2+(n-1)\sum_{j>n}s_j^2/2$. This uses $\operatorname{Tr} C_{ii}=1$. Restore the first $n-1$ coefficients one at a time, keeping $P,C$ fixed. At a given step write $t_j$ for the current coefficients. Restoring $t_i=c$ to $s_i$ changes (2) by
$$
 (s_i-c)\left[\sum_{j\ne i} t_j x_{ij}-(s_i+c)M_i\right].
$$
The bracket is bounded by
$$
 \begin{aligned}
 c\left(\sum_{j\ne i}|x_{ij}|-2M_i\right)
  +\sum_{\substack{j\le n\\j\ne i}}(t_j-c)|x_{ij}|
 &\le c(n-1)+\sum_{\substack{j\le n\\j\ne i}}(t_j-c)\\
 &=\sum_{\substack{j\le n\\j\ne i}}t_j .
 \end{aligned}
$$
Indeed, the remaining coefficients satisfy $0\le t_j\le c$ for $j>n$, while $t_j\ge c$ for $j\le n$. The right side times $s_i-c$ is exactly the increase of the first sum in (1). This proves the bound for $-\operatorname{Tr}PW$. Take $P$ to be the negative spectral projector for (1).

## From full negative mass to the requested sum

Assign weight one to each pair inside the first $n$ positions and weight $1/2$ to each pair $(i,j)$ with $i\le n-1$ and $j>n$. Assign zero elsewhere. Their weighted sum of products is at least $B_n(s)$ since $s_i\ge s_j$ for these cross pairs. Their total weight is
$$
 \binom n2+\frac{(n-1)(m-n)}2=\frac{m(n-1)}2 .
$$
For $k$ at least this large, $R_k$ dominates that weighted sum since each weight lies in $[0,1]$ and products are nonnegative. The negative of the sum of the $k$ smallest eigenvalues never exceeds the full negative mass. This proves the claim.

## Compression and the complete two-dimensional output case

The negative mass bound also proves the requested inequality **for every $m,k$ when $n=2$**, including positive maps outside the decomposable class.

Let $P$ project onto $k$ orthonormal eigenvectors for the $k$ smallest eigenvalues. Expanding each eigenvector in a fixed output basis gives at most $nk$ vectors in the first factor. Enlarge their span, if needed, to dimension $\ell=\min(m,nk)$, and let $U:\mathbb C^\ell\to\mathbb C^m$ be an isometry onto this subspace. The compression of $P$ to this tensor subspace is still a rank-$k$ orthogonal projector. Its pairing with the compression of $W$ is unchanged.

Put $S_A=\operatorname{diag}(s)$ on the first factor. Choose the basis of the subspace so that $U^*S_A^2 U=\operatorname{diag}(t_1^2,\ldots,t_\ell^2)$ in decreasing order. By the min-max principle $0\le t_i\le s_i$. Write $S_AU=V\operatorname{diag}(t)$, where $V$ is an isometry obtained by normalizing the nonzero orthogonal columns and completing for the zero columns. The compressed operator is
$$
 (\operatorname{diag}(t)\otimes I_n)\,C'\,(\operatorname{diag}(t)\otimes I_n),
 \qquad C'=(V^*\otimes I_n)C(V\otimes I_n).
$$
This $C'$ is block positive and its second partial trace is $I_\ell$, so the preceding estimates apply without any assumption of invertibility.

For $n=2$ we have $\ell\ge2$ and $\ell\le2k$. Hence the negative of the pairing is bounded by the full negative mass in the compression, which is at most
$$
 t_1t_2+\frac12\sum_{j=3}^\ell t_j^2
 \le s_1s_2+\frac12\,s_1\sum_{j=3}^\ell s_j.
$$
This last expression uses one pair of weight one and $\ell-2$ further pairs of weight $1/2$. Their total weight $\ell/2$ is at most $k$, so the expression is at most $R_k(s)$. In fact the argument proves the stronger bound $s_1\sum_{j=2}^{\min(m,k+1)}s_j$. The case $m=3,n=2$ was already covered by [#6426](https://github.com/OpenRSI-Foundation/physics-commons/issues/6426).

## Sharpness of the full negative mass estimate

When $m=rn$, view the input as $r$ copies of $\mathbb C^n$ and use the positive trace-preserving map $X\mapsto\sum_{a=1}^r X_{aa}^{\mathsf T}$ on its diagonal blocks. At $s_i=1/\sqrt m$, the output operator is a direct sum of $r$ swaps divided by $m$. Each swap has $\binom n2$ negative eigenvalues, all $-1$. Thus the full negative mass is $(n-1)/2$, equal to the bound in (1). For $k<m(n-1)/2$ this exceeds $R_k(s)=k/m$, so an argument that always replaces the selected sum by the uncompressed full negative mass cannot cover these smaller $k$.
