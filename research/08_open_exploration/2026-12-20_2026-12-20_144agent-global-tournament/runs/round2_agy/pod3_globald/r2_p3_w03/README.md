# `r2_p3_w03` — Exact $d=4$ $H_0$-Reduced Schur–Weyl Block Decomposition (Part 2) & $C_5^4$ Calibration

**Pod:** `pod3_globald`  
**Role:** Cross-check and verify the exact block dimensions, multiplicities, and sum-of-squares/dimension completeness ($\sum d_i^2 = \#\text{pair-orbits}$) of the $d=4$ $H_0$-reduced Terwilliger algebra, plus build the exact $C_5^4$ (625 vertices) calibration decomposition.  
**Files:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w03/script.py), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w03/output.json), [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w03/submission.json).  
**Convention (matching assignment):** For each irrep $V_i = V_{(\lambda,\mu)}$ of $H_0 = B_d = \mathbb{Z}_2^d \rtimes S_d$, **$d_i$** is the block size (multiplicity of $V_i$ in the module, i.e., SDP matrix block dimension) and **$m_i = \dim V_i = \binom{d}{|\lambda|} f^\lambda f^\mu$** is the multiplicity of that $d_i \times d_i$ block inside the full matrix algebra. Thus $\sum_i d_i m_i = \dim(\text{module})$ and $\sum_i d_i^2 = \#\text{ordered pair orbits}$.

---

## 1. Epistemic Classification

| Claim | Status | Method / Verification |
|---|---|---|
| Exact block dimensions $d_i$, multiplicities $m_i$, and completeness identities for $C_7^d, C_5^d$ ($d=1..4$) on $V$, $N[0]$, $\overline{N}(0)$, $\{0\}\cup\overline{N}(0)$ | **computer-assisted (exact arithmetic)** | Two independent derivations: (1) hyperoctahedral Schur–Weyl hook-content formulas; (2) exact integer $B_4$ character table (20 classes, 20 irreps, order 384) via Murnaghan–Nakayama + Frobenius induction + exact Burnside orbit sums. |
| All 20 irreps of $B_4$ are real (type $\mathbb{R}$, Frobenius–Schur indicator $+1$), so $\operatorname{End}_{H_0}(\mathbb{C}[S]) \cong \bigoplus_i M_{d_i}(\mathbb{R})$ with no complex/quaternionic blocks | **computer-assisted (exact arithmetic)** | Exact integer evaluation of $\frac{1}{|B_4|}\sum_{g\in B_4}\chi_i(g^2) = +1$ for all 20 irreps; row & column orthogonality of the $20\times 20$ character table verified exactly. |
| Cauchy completeness identity $\sum_i d_i^2 = \binom{(n^2+1)/2 + d - 1}{d}$ on $V = \mathbb{Z}_n^d$ (`20475` for $C_7^4$, `1820` for $C_5^4$) | **proved (written proof)** + verified | $p = (n+1)/2, q = (n-1)/2 \implies p^2 + q^2 = (n^2+1)/2$; apply Cauchy's identity to $\sum_{a+b=d}(\sum_{\lambda\vdash a}\dim\mathbb{S}_\lambda(\mathbb{C}^p)^2)(\sum_{\mu\vdash b}\dim\mathbb{S}_\mu(\mathbb{C}^q)^2)$. |
| Exact $\vartheta_3$ independent-triple orbit counts (reproducing Bucket 27's `423` for $C_7^3$, computing `3161` for $C_7^4$ and `214` for $C_5^4$) | **computer-assisted (exact arithmetic)** | Exact integer Burnside counts over $B_d \times S_3$ with exact divisibility assertions. |
| $\mathcal{T}_0(\mathcal{B}_d) = \langle A_{\mathcal{O}}, E_{\mathcal{O}}^* \rangle = \operatorname{End}_{H_0}(\mathbb{C}[V])$ for $(n,d) \in \{(5,1),(7,1),(5,2),(7,2)\}$ | **numerical** (exact float span check) | Incremental orthonormalization of generated matrix algebra matches exact $\dim \operatorname{End}_{H_0}$ (`13, 25, 91, 325`). |
| Explicit full orthogonal Schur–Weyl basis $Q \in O(|V|)$ for $C_7^4$ (`2401`) and $C_5^4$ (`625`) yielding literal entrywise $Q^T M Q = \bigoplus_i (I_{m_i} \otimes B_i)$ and clean $N[0]/\overline{N}(0)$ splitting | **numerical** (precision $\le 3.7\times 10^{-14}$) | Jucys–Murphy joint eigenspaces + Young's orthogonal form; full `2401×2401` and `625×625` eigendecomposition checks. |
| $C_5^4$ optimal code $I_{25}$ calibration decomposition ($M^{(0)}$ collapses to 4 rank-1 blocks, total rank `11/545`) and CLARABEL SDPs $\vartheta_3(C_5^4) = \vartheta(C_5^4) = 25.0$ | **numerical** (CLARABEL `optimal`) | Explicit zero-conflict code $I_{25}$; full `CLARABEL` receipts with duality gaps `2.58e-10` and `5.84e-10`. |
| Any upper bound on $\Theta(C_7)$ or $d=4$ $C_7^4$ SDP value | **not claimed** | This task builds and verifies the algebra/basis decomposition only (`is_candidate: false`). Note Bucket 27's asymptotic kill of any fixed level $k$. |

---

## 2. Exact Completeness Summary ($d=1..4$)

| Graph | Space $S$ | $|S|$ | #Blocks | Max $d_i$ | $\sum d_i m_i$ | $\sum d_i^2 = \#\text{pair}$ | $\sum \binom{d_i+1}{2} = \#\text{sym}$ | Vert. orbits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_7^4$ | $V$ | `2401` | `19` | `60` | `2401` | `20475` | `10491` | `35` |
| $C_7^4$ | $N[0]$ | `81` | `9` | `5` | `81` | `70` | `46` | `5` |
| $C_7^4$ | $\overline{N}(0)$ | `2320` | `19` | `58` | `2320` | `18543` | `9514` | `30` |
| $C_7^4$ | $\{0\}\cup\overline{N}(0)$ | `2321` | `19` | `58` | `2321` | `18604` | `9545` | `31` |
| $C_5^4$ | $V$ | `625` | `16` | `20` | `625` | `1820` | `980` | `15` |
| $C_5^4$ | $N[0]$ | `81` | `9` | `5` | `81` | `70` | `46` | `5` |
| $C_5^4$ | $\overline{N}(0)$ | `544` | `16` | `16` | `544` | `1230` | `674` | `10` |
| $C_5^4$ | $\{0\}\cup\overline{N}(0)$ | `545` | `16` | `16` | `545` | `1251` | `685` | `11` |

*(Vanishing bipartitions of $4$: for $C_7^4$ ($p=4,q=3$), only `[]|[1,1,1,1]` vanishes; for $C_5^4$ ($p=3,q=2$), `[1,1,1,1]|[]`, `[1]|[1,1,1]`, `[]|[2,1,1]`, and `[]|[1,1,1,1]` vanish.)*

### Exact Independent-Triple Counts ($\vartheta_3$ Variable Counts)

| Graph | Vert. orbits in $\overline{N}(0)$ | $H_0$-ord. indep. pairs | $H_0$-unord. indep. pairs | $S_3$ indep. triples | Total $\vartheta_3$ vars (`1+v+t`) |
|---|---:|---:|---:|---:|---:|
| $C_7^1$ | `2` | `3` | `2` | `1` | `4` |
| $C_7^2$ | `7` | `162` | `89` | `35` | `43` |
| $C_7^3$ | `16` | `2152` | `1121` | `406` | **`423`** *(exact match to Bucket 27)* |
| $C_7^4$ | `30` | `17647` | `9010` | `3130` | **`3161`** |
| $C_5^1$ | `1` | `0` | `0` | `0` | `2` |
| $C_5^2$ | `3` | `18` | `11` | `5` | `9` |
| $C_5^3$ | `6` | `180` | `100` | `41` | `48` |
| $C_5^4$ | `10` | `1005` | `537` | `203` | **`214`** |

---

## 3. Exact $d=4$ Block Tables

### $C_7^4$ — All 19 Nonzero Blocks ($|V|=2401$, $|\overline{N}(0)|=2320$, $|\{0\}\cup\overline{N}(0)|=2321$)

| $(\lambda \mid \mu)$ | $d_V$ | $d_{N[0]}$ | $d_{\overline{N}(0)}$ | $d_{\{0\}\cup\overline{N}(0)}$ | $m_i$ | $d_V m_i$ | $d_V^2$ | $d_0^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `[]\|[4]` | 15 | 1 | 14 | 14 | 1 | 15 | 225 | 196 |
| `[]\|[3,1]` | 15 | 0 | 15 | 15 | 3 | 45 | 225 | 225 |
| `[]\|[2,2]` | 6 | 0 | 6 | 6 | 2 | 12 | 36 | 36 |
| `[]\|[2,1,1]` | 3 | 0 | 3 | 3 | 3 | 9 | 9 | 9 |
| `[1]\|[3]` | 40 | 2 | 38 | 38 | 4 | 160 | 1600 | 1444 |
| `[1]\|[2,1]` | 32 | 0 | 32 | 32 | 8 | 256 | 1024 | 1024 |
| `[1]\|[1,1,1]` | 4 | 0 | 4 | 4 | 4 | 16 | 16 | 16 |
| `[2]\|[2]` | 60 | 3 | 57 | 57 | 6 | 360 | 3600 | 3249 |
| `[2]\|[1,1]` | 30 | 0 | 30 | 30 | 6 | 180 | 900 | 900 |
| `[1,1]\|[2]` | 36 | 1 | 35 | 35 | 6 | 216 | 1296 | 1225 |
| `[1,1]\|[1,1]` | 18 | 0 | 18 | 18 | 6 | 108 | 324 | 324 |
| `[3]\|[1]` | 60 | 4 | 56 | 56 | 4 | 240 | 3600 | 3136 |
| `[2,1]\|[1]` | 60 | 2 | 58 | 58 | 8 | 480 | 3600 | 3364 |
| `[1,1,1]\|[1]` | 12 | 0 | 12 | 12 | 4 | 48 | 144 | 144 |
| `[4]\|[]` | 35 | 5 | 30 | 31 | 1 | 35 | 1225 | 961 |
| `[3,1]\|[]` | 45 | 3 | 42 | 42 | 3 | 135 | 2025 | 1764 |
| `[2,2]\|[]` | 20 | 1 | 19 | 19 | 2 | 40 | 400 | 361 |
| `[2,1,1]\|[]` | 15 | 0 | 15 | 15 | 3 | 45 | 225 | 225 |
| `[1,1,1,1]\|[]` | 1 | 0 | 1 | 1 | 1 | 1 | 1 | 1 |
| **Total** | — | — | — | — | — | **2401** | **20475** | **18604** |

### $C_5^4$ — All 16 Nonzero Blocks ($|V|=625$, $|\overline{N}(0)|=544$, $|\{0\}\cup\overline{N}(0)|=545$)

| $(\lambda \mid \mu)$ | $d_V$ | $d_{N[0]}$ | $d_{\overline{N}(0)}$ | $d_{\{0\}\cup\overline{N}(0)}$ | $m_i$ | $d_V m_i$ | $d_V^2$ | $d_0^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `[]\|[4]` | 5 | 1 | 4 | 4 | 1 | 5 | 25 | 16 |
| `[]\|[3,1]` | 3 | 0 | 3 | 3 | 3 | 9 | 9 | 9 |
| `[]\|[2,2]` | 1 | 0 | 1 | 1 | 2 | 2 | 1 | 1 |
| `[1]\|[3]` | 12 | 2 | 10 | 10 | 4 | 48 | 144 | 100 |
| `[1]\|[2,1]` | 6 | 0 | 6 | 6 | 8 | 48 | 36 | 36 |
| `[2]\|[2]` | 18 | 3 | 15 | 15 | 6 | 108 | 324 | 225 |
| `[2]\|[1,1]` | 6 | 0 | 6 | 6 | 6 | 36 | 36 | 36 |
| `[1,1]\|[2]` | 9 | 1 | 8 | 8 | 6 | 54 | 81 | 64 |
| `[1,1]\|[1,1]` | 3 | 0 | 3 | 3 | 6 | 18 | 9 | 9 |
| `[3]\|[1]` | 20 | 4 | 16 | 16 | 4 | 80 | 400 | 256 |
| `[2,1]\|[1]` | 16 | 2 | 14 | 14 | 8 | 128 | 256 | 196 |
| `[1,1,1]\|[1]` | 2 | 0 | 2 | 2 | 4 | 8 | 4 | 4 |
| `[4]\|[]` | 15 | 5 | 10 | 11 | 1 | 15 | 225 | 121 |
| `[3,1]\|[]` | 15 | 3 | 12 | 12 | 3 | 45 | 225 | 144 |
| `[2,2]\|[]` | 6 | 1 | 5 | 5 | 2 | 12 | 36 | 25 |
| `[2,1,1]\|[]` | 3 | 0 | 3 | 3 | 3 | 9 | 9 | 9 |
| **Total** | — | — | — | — | — | **625** | **1820** | **1251** |

---

## 4. Explicit Orthogonal Basis & Calibration Results

| Check | $C_7^4$ (`2401×2401`, 19 blocks) | $C_5^4$ (`625×625`, 16 blocks) |
|---|---:|---:|
| $\|Q^T Q - I\|_{\max}$ | `8.55e-15` | `7.29e-15` |
| $N[0]$-column leakage into $\overline{N}(0)$ | `0.0` | `0.0` |
| $\overline{N}(0)$-column leakage into $N[0]$ | `7.67e-16` | `6.31e-15` |
| Off-block residual $\|Q^T M Q - \text{diag}\|_{\max}$ | `9.65e-15` | `1.11e-14` |
| Copy identity $\|B_i^{(r)} - B_i^{(0)}\|_{\max}$ | `9.33e-15` | `9.21e-15` |
| Relative Frobenius/Plancherel error | `1.03e-15` | `1.03e-15` |
| Full-matrix vs. block eigenvalue max diff | `3.64e-14` | `2.40e-14` |

### $C_5^4$ Calibration: Optimal $I_{25}$ & CLARABEL SDPs
- Explicit product code $I_{25} = \{(a, 2a, b, 2b) \bmod 5\}$: `0` conflicts, `M0[0,0] = 0.04 = 25/625`, `row0_sum = 1.0`, `M0_N_open_max_abs = 0.0`, `M0_min_eig = -3.86e-16`, `M1_min_eig = -1.03e-15`.
- **Rank-11 collapse of $M^{(0)}(I_{25})$:** only 4 of the 16 blocks are nonzero, each rank 1: `[4]|[]` (`λ = 0.20`, `m=1`), `[2,2]|[]` (`λ = 0.08`, `m=2`), `[]|[2,2]` (`λ = 0.08`, `m=2`), `[2]|[1,1]` (`λ = 0.08`, `m=6`); trace $= 0.20 + 10\cdot 0.08 = 1.00$. By contrast, $M^{(0)}$ of the staged $C_7^4$ record code ($M=108$) has rank `2312/2321` (`M1`: `2400/2401`), `M0_min_eig = -6.24e-17`, `M1_min_eig = +1.90e-16`, adjacent off-block residuals `5.19e-17` / `5.24e-16`.
- **`CLARABEL` $\vartheta_3(C_5^4)$ (`M0 >> 0`, 214 vars, 16 active blocks max `16×16`):** `status='optimal'`, `primal = 25.00000009471579`, `dual = 25.00000009445791`, `duality_gap = 2.58e-10`, `min_dual_eig = +1.82e-10`, `min_primal_eig = -4.36e-10`, `max_eq_residual = 3.42e-8` (abs; `1.37e-9` rel to obj `25`), `solve_time = 2.17s`.
- **`CLARABEL` $\vartheta(C_5^4)$ (`M_all >> 0`, 11 vars, 16 blocks max `20×20`):** `status='optimal'`, `primal = 24.999999996796106`, `dual = 24.999999996211848`, `duality_gap = 5.84e-10`, `min_dual_eig = +7.69e-11`, `min_primal_eig = -2.97e-11`, `max_eq_residual = 3.71e-8` (abs; `1.49e-9` rel), `solve_time = 0.07s`.
- **Diagnostic note:** Imposing both $M^{(0)} \succeq 0$ and $M^{(1-x_0)} = M_{\text{all}} - M^{(0)} \succeq 0$ simultaneously on tight $C_5^4$ caused `CLARABEL` to return `optimal_inaccurate` (`24.9999978` / `25.0000001`) because the two PSD cones share a zero-eigenvector boundary face at $\vartheta(C_5^4) = 25$.

## 5. Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w03/script.py
```
Runtime: `97.4s` on CPU with Python 3.15.
