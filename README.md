# PC-90809 · Negative eigenvalue sums at fixed Schmidt coefficients

**Proposed partial solution.** The inequality in [Physics Commons PC-90809](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90809) holds for **every positive trace-preserving map with two-dimensional output**, for every input dimension and every allowed number of eigenvalues. We also obtain a dimension-dependent range for larger outputs, and improve the additive error for the next-to-last sum.

Use [the proposal's notation](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353). The input dimension is $m$, the output dimension is $n$, $K=\binom m2$, $s_1\ge\cdots\ge s_m\ge0$ are the Schmidt coefficients of the pure state, and $W$ is the result of applying the map to its second subsystem. Write $F_k$ for minus the sum of the $k$ smallest eigenvalues of $W$, and $R_k$ for the sum of the $k$ largest products $s_i s_j$, $i<j$. We always require $1\le k\le\min(K,mn)$. No complete positivity or decomposability assumption is needed.

## Results

* **Qubit output.** For $n=2$,
$$
 F_k\le s_1\sum_{j=2}^{\min(m,k+1)}s_j\le R_k .
$$
* **Higher output dimension.** For $m\ge n$ we prove
$$
 F_k\le\operatorname{Tr}W_-
 \le B_n(s)=\sum_{i<j\le n}s_i s_j+\frac{n-1}{2}\sum_{j>n}s_j^2 .
$$
Thus $F_k\le R_k$ whenever $R_k\ge B_n(s)$, in particular whenever $k\ge\lceil m(n-1)/2\rceil$. Direct sums of swaps attain the full negative mass bound for equal coefficients when $n$ divides $m$.
* **Next-to-last sum.** For $m\ge3$ and $k=K-1$ we prove the conjecture under an output eigenbasis condition. In particular it holds if the last Schmidt input maps to a pure state. For arbitrary maps the two-parameter estimate in [Section 3](phase.md#3-a-two-parameter-estimate) strictly improves the earlier additive error for every $0<s_m<s_{m-1}$. In input dimension three this gives
$$
 F_2\le s_1(s_2+s_3)+0.0804\,s_2^2
$$
for every $n$.

[The dimension proof](mass.md) controls a whole row of the Choi matrix using the unital dual map and the diagonal contribution of the spectral projector. Compression to the input support of the selected eigenvectors then gives the qubit result. [The phase proof](phase.md) retains a diagonal term in a phase average separately for each projected vector.

The general conjecture remains open here, including both target cases in the proposal in their full scope. In particular we have no zero-error proof for arbitrary maps when $m=3,k=2,n\ge3$, or for all decomposable maps when $m=4,k=3$.

## Earlier results

[Y. Sultan Abylkairov, #6426](https://github.com/OpenRSI-Foundation/physics-commons/issues/6426) gives the pair estimate, coefficient reduction and the phase inequality used here. See [the pinned proof](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md), in particular Lemmas 1, 2 and 6 and Theorems B and E. That work already covers $m=3,n=2$ and gives an error at most $0.0934\,s_2^2$ for the general $m=3,k=2$ case. Our comparison with its Theorem B is pointwise in the ratio of the two smallest Schmidt coefficients. The new conclusions concern a full output dimension, the sharper marginal bound when $n<m$, and a smaller error even without a map-class assumption.

Related background includes the reduced-operator inequality of [vom Ende and Cichy](https://arxiv.org/abs/2505.15615), the spectral bounds of [Song and Chen](https://arxiv.org/abs/2508.11308) and the Ky Fan negativity problem of [Jiang, Qiu and Yu](https://arxiv.org/abs/2609.06617). Here the marginal spectrum is fixed throughout.

## Reproduction

The catalogue specifies expert review. There is no official proof checker. The only finite certificate required by the proofs concerns the explicit constant in input dimension three. Run from the repository root with Python 3.9 or later.

~~~sh
python3 -I -B check.py | diff -u output.txt -
~~~

The [certificate](check.py) uses standard-library rational arithmetic. A successful comparison with [the saved coefficients](output.txt) prints nothing. The dimension theorem and the strict improvement in arbitrary dimension use only the analytic arguments.

For an optional test with NumPy and assertions enabled, run

~~~sh
python3 -I -B examples.py
~~~

The [examples](examples.py) check 1,200 mixtures of completely positive and completely copositive maps, plus nine direct sums of swaps. These tests are illustrative. The proofs apply to arbitrary positive trace-preserving maps.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the mathematical analysis, implementation and internal reviews. See the [work log](log.md) and [license](LICENSE.md).
