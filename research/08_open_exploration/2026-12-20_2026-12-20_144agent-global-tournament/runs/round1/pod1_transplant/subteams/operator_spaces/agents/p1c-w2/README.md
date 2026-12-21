# p1c-w2 — Operator spaces / noncommutative Lp on C5, C7, Cbar7

**Agent:** p1c-w2 (Pod 1c / operator spaces, noncommutative Lp)
**Date:** 2026-12-20
**Honest status:** all candidates killed; **no surviving genuine spectral point and no new Θ(C7) bound**. A normalized Schatten-ratio family passed the original 9-key Species-2 gate and is retained as a *gate-loophole kill*; the hardened shared gate v5 (`GATE_VERSION 2026-12-20-v5`) rejects it on P3, C4, P6.

## Files and how to run

- `script.py` — full runnable test + kill ledger (numpy/scipy only, ~2.5 s).
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json`
- `output.json` — exact captured output of `script.py` (38 KB JSON; all values and checks below).
- `candidates/schatten_ratio_loophole/manifest.json` — candidate manifest (Species 2, gate-loophole kill).
- `candidates/schatten_ratio_loophole/evaluate.py` — 60-second evaluator; emits all 14 v5 keys.
- `candidates/schatten_ratio_loophole/output.json` — captured evaluator output.
- `candidates/schatten_ratio_loophole/gate_result.json` — shared verifier result, v5, `passed: false`.
- `submission.json` — machine-readable submission.

Shared verifier command (run from campaign root):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w2/candidates/schatten_ratio_loophole/manifest.json \
  --json-out runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w2/candidates/schatten_ratio_loophole/gate_result.json
```

## 1. Main new object: normalized Schatten p/q ratio family

For a simple graph G with adjacency matrix A_G and N = |V(G)|, let M_G := I_N + A_G (the 0/1 closed-neighborhood matrix, diagonal 1). For 0 < p < q <= infinity define

$$\Psi_{p,q}(G) := \left(\frac{\|M_G\|_{S_p}}{\|M_G\|_{S_q}}\right)^{\frac{pq}{q-p}},
\qquad \|X\|_{S_r}=\Big(\sum_i \sigma_i(X)^r\Big)^{1/r}, \quad \|X\|_{S_\infty}=\sigma_{\max}(X).$$

### Proved (exact algebra)

1. **Exact strong-product multiplicativity.** Since `I + A_{G boxtimes H} = (I + A_G) kron (I + A_H)`, and Schatten norms are multiplicative under Kronecker products, `Psi_{p,q}(G boxtimes H) = Psi_{p,q}(G) Psi_{p,q}(H)` exactly (not only <=). Submultiplicativity and all product gates follow with equality.
2. **Normalization on edgeless graphs.** M_{Kbar_m}=I_m has all singular values 1, so `Psi_{p,q}(Kbar_m) = (m^{1/p}/m^{1/q})^{pq/(q-p)} = m`. Hence `Psi(Kbar_m) >= m`.
3. **Route to the numeric window.** At `(p,q)=(1.0708,200)` the literal values are:
   - C5 = 2.412321125057404, C7 = 3.303974737710, Cbar7 = 2.282676302697,
   - C5_sq = 5.819293210398 = C5^2, C7_sq = 10.916249067425 = C7^2, C7_x_Cbar7 = 7.541904838481 = C7*Cbar7,
   - C7*Cbar7 = 7.541905 >= 7, Kbar_2/3/4 = 2/3/4, C9 = 4.084753960 >= 4, Pet = 4.320506427 >= 4.
   It therefore passed **all nine literal checks of the original v1 Species-2 gate** (the v1 gate did not test P3, C4, P6, C9, Pet).
4. **Exact unsoundness.** Psi is neither co-homomorphism monotone nor an upper bound on alpha. On `K_2 disjoint union K_1` (3 vertices, one edge), `M = J_2 (+) [1]` has singular values (2,1), so for general p,q,
   `Psi_{p,q} = ((2^p+1)/(2^q+1))^{pq/(q-p)}`, and as q -> infinity `Psi_{p,infinity}=1+2^{-p}`.
   At `(1.0708,200)`: `Psi = 1.479151888763 < 2 = alpha(K_2 disjoint union K_1)`.
   Other exact falsifiers at the same parameters: `P3`: 1.544186560 < 2; `C4`: 1.931966080 < 2; `P6`: 2.809890523 < 3; `K3 disjoint union K1`: 1.310283229 < 3; `K_{3,3}`: 2.393728583 < 3.
5. **Why a ratio of Schatten norms can be multiplicative but fall below alpha.** The spectrum of M_{G boxtimes H} is the pairwise product multiset `{sigma_i(M_G) sigma_j(M_H)}`; power means `A=sum sigma^p` and `B=sum sigma^q` multiply, so their log-ratio `(q log A - p log B)/(q-p)` is additive under tensor product. But alpha is additive under disjoint union, while this ratio is a power-mean ratio that on a direct sum of clique blocks stays of order `max` (each complete block contributes `Psi(K_m)=1`; a `K_2` block plus an isolated vertex gives only `1+2^{-p}` instead of 2). The functional rewards spreading singular values across many tensor factors but does not detect the additive independent-set content of direct sums. This is exactly the compression/monotonicity axiom missing from the gate.

### Gate verdicts for the candidate

- **v1 (initial 9-key gate):** all checks passed — this was a genuine gate loophole.
- **v4 (added P3,C4,P6 lower bounds):** rejected on `gate0.known_lower_bound.P3`, `.C4`, `.P6`.
- **v5 (current; also requires C9,Pet):** shared verifier `GATE_VERSION 2026-12-20-v5` reports `passed: false`, `failed_checks = ['gate0.known_lower_bound.P3','gate0.known_lower_bound.C4','gate0.known_lower_bound.P6']`, with all other 32 checks passing. Captured in `candidates/schatten_ratio_loophole/gate_result.json`.

**Classification:** gate-loophole kill, not a survivor. No gate-passing candidate remains.

## 2. Repair attempt: induced-subgraph envelope is killed too

`Psi*(G) := max_{nonempty S subset V(G)} Psi_{p,q}(G[S])` (p=1.0708,q=200) satisfies `Psi* >= alpha` because an independent set of size alpha induces an edgeless graph and `Psi(Kbar_alpha)=alpha`. On the small gate graphs the maximum is attained on the full graph: C5 2.412321, C7 3.303975, Cbar7 2.282676, Kbar_m = m (all other induced subsets are smaller). Co-homomorphism monotonicity was numerically audited with zero violations on the 64 labelled 4-vertex graphs (a finite audit, not a proof).

**Kill:** strong-product submultiplicativity fails. For `P_4` (4-vertex path), `Psi*(P_4)=2.0` (attained on an independent pair), `Psi*(K_2)=1.0`, but `Psi*(P_4 boxtimes K_2)=2.140079067907 > 2.0 = 2.0*1.0` (ratio 1.0700395). Hence the envelope is not a Species-2 multiplicative functional.

## 3. Kill ledger (exact values at the nine core gate graphs)

| Candidate | Definition | C5 | C7 | Cbar7 | Reason killed |
|---|---|---:|---:|---:|---|
| `Psi_{1.0708,200}` ratio | `(||I+A||_{S_p}/||I+A||_{S_q})^{pq/(q-p)}` | 2.412321 | 3.303975 | 2.282676 | valid gate pass v1 only; unsound: alpha(K2⊔K1)=2 > 1.479152; v5 rejects on P3/C4/P6 |
| induced envelope `Psi*` | max over induced subgraphs | 2.412321 | 3.303975 | 2.282676 | fails submultiplicativity: `Psi*(P4⊠K2)=2.140079 > 2` |
| `N * gamma_2(I+A_G)` | Schur-multiplier / factorization norm | 7.472136 | 10.207751 | 11.987918 | equals nuclear norm on abelian Cayley graphs, >= N; Gate3.C7 fail |
| Haemers fitting Schatten p>=1 | `inf_{A fitting} ||A||_{S_p}^p` | 5 | 7 | 7 | exactly N for every graph (A=I attains; Jensen + trace); Gate3.C7 fail |
| mixed entrywise `||I+A||_{p,q}^p` | row-column mixed Lp norm, (p,q) in {(1,1),(1,2),(2,1),(2,2),(0.5,2)} | 15, 8.660, 45, 15, 6.580 | 21, 12.124, 63, 21, 9.213 | always >= N (diag 1 forces every row l_q >=1); Gate3.C7 fail |
| `N*rank(I+A)/||I+A||_*` | rank/nuclear ratio | 3.345764 | 4.800274 | 4.087449 | exactly multiplicative, Gate3.C7 fail |
| `N*|det(I+A)|^{1/N}` | log-det geometric mean | 6.228655 | 8.189516 | 8.809493 | exactly multiplicative, Gate3.C7 fail (also 0 on K_N) |
| chiral triangular `||I+U_G||_{S_p}^p` | strict upper-triangular adjacency, p=0.5,1,2 | 5.306, 6.198, 10 | 7.461, 8.748, 14 | 7.583, 9.519, 21 | non-transpose-symmetric datum; Gate3.C7 fail and submultiplicativity fail (p=1: C5_sq=42.27969 > C5^2=38.42094) |

### Exact analytic kills stated as small theorems

1. **Factorization norm (`gamma_2`) collapse on circulants.** For symmetric circulant M of size N, `gamma_2(M)=min{max_i G_ii : G >= +M, G >= -M}` (the Schur-multiplier/factorization norm). In the Fourier basis `G` can be chosen circulant with eigenvalues `|lambda_k(M)|`, so `gamma_2(M) = (1/N) sum_k |lambda_k(M)| = ||M||_*/N`. Hence `Phi_gamma(G)=N*gamma_2(I+A_G)=||I+A_G||_* >= |Tr(I+A_G)| = N`. On the gate graphs `Phi_gamma(C5)=7.472136`, `C7=10.207751`, `Cbar7=11.987918` (products: 55.832816, 104.198179, 122.369686). Killed by Gate3.C7.
2. **Haemers fitting Schatten p>=1 is trivial.** For any A with A_ii=1, A_ij=0 on non-edges (and any p>=1): `||A||_{S_1} >= |Tr A| = N`; by Jensen `(1/N) sum sigma_i^p >= ((1/N) sum sigma_i)^p >= 1`, so `sum sigma_i^p >= N`. A=I_N is always fitting and attains N. Thus `inf_A ||A||_{S_p}^p = N` exactly for every graph. Values on C5,C7,Cbar7 are 5,7,7; killed by Gate3.C7. (p in (0,1) is already closed as Bucket 23: C5=3.348, C7=5.166 >= 3.5.)
3. **Mixed entrywise Lp,q norms are >= N.** `||X kron Y||_{p,q}=||X||_{p,q}||Y||_{p,q}` and `phi(G)=||I+A_G||_{p,q}^p` equals m on Kbar_m. But diagonal entries 1 make every row l_q norm >=1, so `phi(G)>=N` for all p,q>0; killed by Gate3.C7.
4. **Rank/nuclear and log-det functionals.** `N rank(I+A)/||I+A||_*` and `N |det(I+A)|^{1/N}` are exactly multiplicative (`rank`, nuclear norm, determinant and N all multiplicative) and normalized (=N on Kbar_m) but give C7 = 4.800274 and 8.189516 > vartheta(C7). The second is also unsound on complete graphs (`det J_N=0`).

### Non-multiplicative / prior-art families named (not re-run)

- **Bucket 3** (Hilbert/PSD/orthogonal representations -> vartheta; numerical radius symmetrizes via `(M+M^*)/2`).
- **Bucket 4** (Banach contractive l_p p!=2 projections -> disjoint blocks; asymmetric `||A||_{p->q}`, p>q, breaks multiplicativity on Hadamard).
- **Bucket 13** (Schatten-p pinching p>=1 -> operator Jensen; l_p-Bessel p<2 fails gates).
- **Bucket 15** (asymmetric l_p->l_q p>q trivializes at I_n; biorthogonal Lovasz locked to vartheta).
- **Bucket 23** (nonconvex Schatten quasi-norm 0<p<1 fitting matrices: C5=3.348, C7=5.166, locked >=3.5).
- **Bucket 24** (non-self-dual cone-Bessel and scalar 3-tensor functors: split faces -> fractional clique cover; symmetric self-dual cones -> vartheta).
- **Yinan Li O_p** indefinite-Hermitian S-orthogonal Schatten-p spectrum: prior Stage 37 locks on C5,C7,Cbar7 at 2.5, 3.5, 2.3333 (Conj 37-C1). Not re-run.
- **Tracial bilinear Schatten-L^p(tau)** (Stage 29 Thm S29-A2.1): collapses to `|V|/vartheta(Gbar)=vartheta(G)`. Not re-run.
- **Operator-space cb/Haagerup/min/max norms** (Cycles 29-30): M_N nuclearity gives min=max=operator norm; non-Hermitian cb/Haagerup collapse to vartheta. Not re-run.
- **Voiculescu free cumulants**: numerical check in `script.py` shows `kappa_2(C5⊠C5)=8.0` vs `kappa_2(C5)^2=4.0`, and `kappa_4(C5⊠C5)=88.0` vs `(-2)^2=4.0`; free cumulants of A_G do not tensor-multiply under strong product (consistent with Stage 29 Thm S29-A2.2).

## 4. What is proved vs only numerical

**Proved (elementary exact algebra / linear algebra, written in this report and encoded in script):**
- Exact strong-product multiplicativity and edgeless normalization of `Psi_{p,q}`; exact direct-sum falsifier formula.
- Failure of `Psi*` submultiplicativity on `P4 ⊠ K2` (finite exact SVD arithmetic; values are algebraic numbers checked numerically to 1e-12).
- Circulant `gamma_2` = nuclear norm / N collapse; Haemers fitting Schatten p>=1 = N; mixed entrywise norms >= N; multiplicativity of rank/nuclear and log-det functionals.

**Numerical only:**
- All floating-point SVD values and parameter-scan entries.
- The co-homomorphism monotonicity audit of `Psi*` on <= 4-vertex graphs (64 graphs).
- Free-cumulant comparison.
- No proof is claimed that any of these values are optimal beyond the exact arguments above. No statement about Theta(C7) is improved or certified.

**Killed:** 8 candidate families listed in the table; the only literal gate-passer was `Psi_{1.0708,200}` and it is unsound (and rejected by v5). No candidate survives.
