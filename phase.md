# An output phase bound for the next-to-last negativity sum

## Scope

We use the notation of [PC-90809](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353). Let $m\ge3$, $n\ge2$, $K=\binom m2$, $k=K-1\le mn$, $N=\binom{m-1}2$ and $L=k-N=m-2$. Let $C=(C_{ij})$ be block positive on $\mathbb C^m\otimes\mathbb C^n$ with $\operatorname{Tr}_B C=I_m$. Equivalently, it is the Choi matrix of a positive trace-preserving map. For decreasing nonnegative $s$ write $S=\operatorname{diag}(s)\otimes I_n$ and denote by $F_k(s)$ the negative of the sum of the $k$ smallest eigenvalues of $SCS$. The conjectured upper bound $R_k(s)$ is the sum of all pair products except $s_{m-1}s_m$.

Our results are as follows.

* If the last output $E=C_{mm}$ admits an orthonormal eigenbasis $g$ such that $\langle g,C_{im}g\rangle=0$ for every $i<m$ and each basis vector, then $F_k(s)\le R_k(s)$. This includes every map sending the last Schmidt input to a pure state.
* For **every** map, if $s_{m-1}>0$ and $b=s_m/s_{m-1}\in(0,1)$, the bound in Section 3 strictly improves the additive error of Theorem B of [Abylkairov, #6426](https://github.com/OpenRSI-Foundation/physics-commons/issues/6426) for each fixed $m,b$. At either endpoint the conjectured bound already holds.
* In particular, for $m=3$ and every $n$ we obtain
$$
 F_2(s)\le s_1(s_2+s_3)+0.0804\,s_2^2.
$$
The inequality with zero additive error for arbitrary maps remains open here.

### Preliminary reductions

We use Lemmas 1 and 6 and the approach to Theorem B of [the earlier proof](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md). Here are the details to fix conventions. For any unit output $g$ set $C(g)_{ij}=\langle g,C_{ij}g\rangle$. These matrices are positive and sum to $I_m$ over any orthonormal basis, hence $0\le C(g)\le I_m$. In a unitary polar factorization $C_{ij}=U|C_{ij}|$ the sum of the absolute diagonal entries in an eigenbasis of $U$ is $\|C_{ij}\|_1$. Positivity of each $C(g)$ and Cauchy–Schwarz bound this sum by one. Every off-diagonal block of an orthogonal projector $P$ has operator norm at most $1/2$, by applying $\|2P-I\|\le1$. Thus each pair contributes at most $s_i s_j$ to $-\operatorname{Tr}(PSCS)$, and each diagonal contribution is nonpositive.

This proves the claim with zero error when $s_m=0$. Otherwise, for each fixed rank-$k$ projector $P$, lowering $s_i$ to $s_{m-1}$ for $i\le m-2$ can only increase $-\operatorname{Tr}(PSCS)-R_k(s)$, since the omitted pair avoids $i$. Taking the maximum over $P$ and using homogeneity reduces the problem to $s=(1,\ldots,1,b)$ with $R_k=N+Lb$ and multiplies any resulting error by $s_{m-1}^2$.

## 1. Keeping the diagonal output terms

Write $D=C+I_{mn}$. Its positivity is the reduced-operator bound of [vom Ende and Cichy, Corollary 1](https://arxiv.org/abs/2505.15615). We use the phase inequality in [#6426, Lemma 2 with the factors exchanged](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md) with all weights one, retaining the diagonal terms as in the proof of its Lemma 3. In any orthonormal output basis $\mathcal G$,
$$
 D\ \ge\ \sum_{g\in\mathcal G} C(g)\otimes gg^*. \tag{1}
$$
Indeed, for $z=\sum_g \xi_g g$ with independent uniform unit phases, the expectation of $C(z)\otimes zz^*$ is $I+C-\sum_g C(g)\otimes gg^*$. This follows by matching the two unconjugated and two conjugated indices and counting the all-equal case once. The integrand is positive by block positivity.

Under the eigenbasis condition in the first claim, (1) implies $D\ge E_0$ where $E_0=e_m e_m^*\otimes E$. When $E$ has rank one, the off-diagonal entries $C(g)_{im}$ vanish on its kernel by positivity, and at its remaining eigenvector by $\operatorname{Tr} C_{im}=0$. Thus the condition holds in that case.

Let $B$ be the principal block of $C$ on the first $m-1$ input rows, padded by zeros. At the reduced vector $s=(1,\dots,1,b)$ we have
$$
 SCS=bC+(1-b)B-b(1-b)E_0.
$$
For each rank-$k$ projector $P$, $-\operatorname{Tr}PB\le N$ by the pair bounds, hence
$$
 -\operatorname{Tr}PSCS\le bk+(1-b)N -b^2\operatorname{Tr}PE_0\le R_k.
$$
This proves the first claim. Also $b=1$ always follows from $D\ge0$.

The estimate covers, for example, the filtered Choi example of Proposition I in #6426 in the input basis given there. Diagonal filters preserve the pattern of diagonal $C_{mm}$ and off-diagonal $C_{im}$, $i<m$. This illustrates the reach beyond the contractive class of its Theorem E. That example alone also has at most one negative eigenvalue, since it is a nonnegative diagonal matrix minus a rank-one matrix.

For Schmidt data proportional to $(1,\ldots,1,b)$ and the same output-basis condition, the argument covers every allowed $k$. For $k>N$ the last estimate is exactly $bk+(1-b)N=R_k$. For $k\le N$ the inequality $C\ge-I$ implies $SCS\ge-S^2\ge-I$ in this normalization and $R_k=k$. For arbitrary ordered data the preliminary reduction above only applies as stated to $k=K-1$.

## 2. Two bounds for each part of the mixed term

Fix an orthonormal basis $p_l=x_l+e_m\otimes y_l$ of the range of $P$, with $x_l$ supported on the first $m-1$ input rows. Set $r_l=\|y_l\|^2$, $f_l=y_l/\sqrt{r_l}$ when $r_l>0$ and choose any unit $f_l$ otherwise. Put
$$
 a=\sum_l r_l,\quad T=\sum_l r_l c_l,\quad c_l=\langle f_l,E f_l\rangle,\quad
 \sigma=N+\operatorname{Tr} PB\ge0.
$$
Writing $J=-2\operatorname{Re}\sum_l\langle x_l,C(e_m\otimes y_l)\rangle$ gives
$$
 -\operatorname{Tr}PSCS=N-\sigma+bJ-b^2T. \tag{2}
$$

For each $l$ decompose $x_l=u_l\otimes f_l+v_l$ orthogonally with all output rows of $v_l$ perpendicular to $f_l$. Let
$$
 Q=\sum_l\|u_l\|^2,\qquad U=\sum_l u_l^* C(f_l)u_l,
 \qquad h_l=u_l^* C(f_l)e_m,\qquad j_l=\langle v_l,C(e_m\otimes f_l)\rangle .
$$
Here $u_l$ has last coordinate zero. Define
$$
 H=\sum_l\sqrt{r_l}|h_l|,\qquad G=\sum_l\sqrt{r_l}|j_l|.
$$
Then $J\le 2(G+H)$. Applying Cauchy–Schwarz first to the positive forms $C(f_l)$ and $I-C(f_l)$ separately and then to the sums gives
$$
 H^2\le TU,\qquad H^2\le (a-T)(Q-U). \tag{3}
$$

For each $l$ use a basis in (1) containing $f_l$ and subtract just $C(f_l)\otimes f_l f_l^*$ from $D$. The remaining positive form evaluates to $1$ on $e_m\otimes f_l$, to $\|x_l\|^2+\langle x_l,B x_l\rangle-u_l^*C(f_l)u_l$ on $x_l$, and has mixed entry $j_l$. Consequently
$$
 G^2\le a\,(L-a+\sigma-U).
$$
Independently, $\sum_{i<m}\|C_{im}f_l\|^2\le m-1$ by the block trace-norm bound, so
$$
 G^2\le a(m-1)(k-a-Q). \tag{4}
$$
Both estimates hold even at zero row norms.

## 3. A two-parameter estimate

Choose parameters $0<\kappa\le 1/b$, $X\ge0$. Put
$$
 Z=\kappa+X,\qquad M=\kappa+X/(m-1),\qquad Y=Z-1/M .
$$
Whenever
$$
 Y\ge0,\qquad \sqrt{XY}+\sqrt{Z(b+Y)}\ge1, \tag{5}
$$
we claim
$$
 F_k(s)-R_k(s) \le s_{m-1}^2 b\,[L(\kappa-1)+kX]. \tag{6}
$$

In fact (3) and (5) imply
$$
 2H\le 2\sqrt{Z(b+Y)}\sqrt{TU}+2\sqrt{XY}\sqrt{(a-T)(Q-U)}
 \le ZU+(b+Y)T+X(Q-U)+Y(a-T).
$$
The two bounds on $G^2$ with weights $\kappa$ and $X/(m-1)$ give, for $a>0$,
$$
 2G\le a/M+M G^2/a
 \le a/M+\kappa(L-a+\sigma-U)+X(k-a-Q).
$$
The last inequality for $2G$ also holds if $a=0$, since then $G=0$ and the residual positive forms and the orthogonal decomposition above give $L+\sigma-U\ge0$ and $k-Q\ge0$. Adding cancels $U,Q,a$ and yields
$$
 J\le\kappa(L+\sigma)+kX+bT.
$$
Substitution in (2) proves (6) since $b\kappa\le1$.

For $0<b<1$, Theorem B of #6426 uses $\kappa_0=(\sqrt{b^2+8}-b)/2$ and error $s_{m-1}^2 b L(\kappa_0-1)$. This is (6) at $X=0$, $\kappa=\kappa_0$. To see strict improvement, fix $d>k/L$ and set $X=t^2$, $\kappa=\kappa_0-d t^2$. At zero, $Y_0=\kappa_0-1/\kappa_0>0$ and $b\kappa_0<1$. As $t\downarrow0$, the left side in (5) is $1+t\sqrt{Y_0}+O(t^2)$, so all sufficiently small $t>0$ are feasible and decrease the error by $s_{m-1}^2 b(Ld-k)t^2$.

## 4. Explicit parameters in input dimension three

Let $0\le t\le 3/10$. Set
$$
 \kappa=1+t,\quad X=t/8,\quad Z=1+9t/8,\quad
 A=280+153t,\quad B_0=128+136t,\quad Y=t A/B_0.
$$
The displayed $Y$ agrees with Section 3 for $m=3$. Define
$$
 c=13/25-t/10,\qquad p=B_0(1-ct)^2-ZtA,\qquad d=Z B_0,\qquad b(t)=p/d,\qquad r=1+5t/4 .
$$
One has $b(0)=1$ and $b(3/10)<0$, so every desired $0<b<1$ is achieved at an interior $t$. The following three polynomial inequalities hold throughout the interval, with the last strict for $t>0$:
$$
 A-8 B_0 c^2>0,\quad
 \frac{201}{2500}d-\frac54 tp>0,\quad
 (2-r^2)d-pr\ge0. \tag{7}
$$
An exact rational certificate is in [check.py](check.py). It splits the interval into 64 equal parts and expands these polynomials in the Bernstein basis at degrees $3,6,6$. On a subinterval mapped to $0\le h\le1$, the coefficient of index $j$ of a degree-$n$ expansion of $\sum_i a_i h^i$ is $\sum_{i=0}^j a_i\binom ji/\binom ni$. This follows by the binomial theorem. All coefficients are strictly positive except the constant endpoint coefficient of the third polynomial on the first interval, which is zero. The Bernstein functions are nonnegative and sum to one, proving (7).

The first inequality gives $\sqrt{XY}\ge ct$, so (5) follows from $\sqrt{Z(b+Y)}=1-ct$. The last inequality gives $r<\kappa_0$ for the interior parameter, hence $b\kappa<1$. From (6) the error coefficient is $5tb/4$. The second inequality bounds it by $201/2500=0.0804$, and $r<\kappa_0$ also proves strict improvement for every interior $b$ with these explicit parameters.
