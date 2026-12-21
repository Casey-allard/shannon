# `p2_w06` — Tree-Tensor-Network Dual Corner with Signed Weights

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false` — passes Gates 1, 2, `Cbar7`, and complement duality; fails `gate3.C7_below_vartheta` at `4.0 >= 3.3176672073940954`).  
**Closest Closed Buckets:** `2`, `6`, `14`, `16`, `24` (plus `3` for complex Hermitian PSD).

---

## 1. What Was Proved (Written Proofs + Exact Verification)

1. **Non-scalar bond-dimension `r >= 2` exact TTN functors collapse to Bucket 24 (`proved (written proof)` + numerical check in `script.py`):**
   - The strong-product relation monoid $\mathcal{M}^k = \{=, \sim, /\}^k$ is **commutative** and every element is **idempotent** ($r^2 = r$).
   - Any finite-dimensional complex matrix representation $\rho: \mathcal{M}^k \to \mathrm{End}(\mathbb{C}^r)$ consists of commuting idempotent matrices, hence is simultaneously diagonalizable with eigenvalues in $\{0, 1\}$.
   - Thus every exact fixed-bond-dimension trace/path TTN functor collapses to a linear combination / direct sum of scalar $\{0, 1\}$ functors — signed cancellation cannot occur inside an exact relation-monoid functor.
   - Numerically verified in `output.json` (`exp1_bond_dim_functors_bucket24`): oblique idempotent `[[1, 2.5], [0, 0]]`, Pauli `X/Y/Z`, rotation `R(0.7)`, Jordan block, and `Z_3` phase all fail exact scalar-multiplicative Kronecker closure (`kron_error` in `[0.25, 4.0]`; minimum closure error across 200 random `3x3` complex non-idempotent matrices: `0.8424`).

2. **Closed-form 18/49-Fourier-zero, rank-`(6,6,6)` complex chiral `Clique3(C_7)` family (`proved (written proof)` + verified to `1e-15` in `deep_check.py`):**
   - For any $\mathbb{Z}_7$-circulant clique-supported 3-tensor on $C_7$ with $T_{iii}=1$ and chiral edge weights $(a_r, b_r)$ on mode $r$, its $\mathbb{Z}_7^3$ DFT is strictly tight (supported on $k_1+k_2+k_3 \equiv 0 \pmod 7$):
     $$\widehat{T}_{k_1,k_2,k_3} = \frac{1}{\sqrt{7}} \left(1 + \sum_{r=1}^3 (a_r \omega^{k_r} + b_r \omega^{-k_r})\right) \quad (\omega = e^{-2\pi i/7}).$$
     Formula cross-checked against full DFT to `4.46e-15`.
   - For any $(u, v, w_0) \in \mathbb{Z}_7^3$ with $u + v + w_0 \not\equiv 0 \pmod 7$, setting
     $$a_3 = -\frac{1}{\omega^{w_0}-\omega^{-u-v}}, \quad b_3 = -a_3 \omega^{w_0-u-v}, \quad a_1 = -b_3 \omega^v, \quad b_1 = -a_3 \omega^{-v}, \quad a_2 = -b_3 \omega^u, \quad b_2 = -a_3 \omega^{-u}$$
     annihilates three full rows ($k_1=u, k_2=v, k_3=w_0$), yielding **18/49 exact zeros** (`F_supp = 6.0 < 7.0`) and exact flattening ranks `[6, 6, 6]`. This breaks Bucket 14's symmetric-real `rank = 7` floor.

3. **Diagonal-slice Haemers floor for ALL signed clique-supported / `P_3`-supported `k`-tensors (`proved (written proof)` + verified in `script.py` / `rank4_clique3_check.py`):**
   - For any $T \in \mathcal{T}_k(G)$ ($T_{i,\dots,i}=1$, zero on non-cliques), the $(1)|(2,\dots,k)$ flattening restricted to diagonal columns $(j,\dots,j)$ is a Haemers fitting matrix $M_{ij} = T_{i,j,\dots,j}$ ($M_{ii}=1$, $M_{ij}=0$ on non-edges).
   - Therefore $\operatorname{rk}(T_{(1)}) \ge \operatorname{minrk}_{\mathbb{F}}(G)$ (forcing `>= 4` on $C_7$, and fractionally `>= H_f^F(C_7) = 3.5 > vartheta(C_7) = 3.317667` by Bucket 16).
   - Same argument holds for the balanced `(1,2)|(3,4)` bipartition of any signed clique-supported 4-tensor binary-tree TTN (`exp5_signed_4tensor_ttn_bipartition_floor`: verified `rk(M_12_34) >= rk(M_diag)` on `C5, C7, Cbar7`).

4. **Complex Hermitian clique-supported `V^2 x V^2` PSD dual corner collapses to `TH(Gbar)` (`proved (written proof)` + CLARABEL SDP in `script.py`):**
   - Any Hermitian PSD $M \succeq u_b u_b^\dagger$ on $V^2 \times V^2$ with clique support and $M((i,i),(i,i))=1$ restricts on diagonal indices $\{(i,i)\}$ to a Hermitian fitting matrix $B \succeq \sqrt{b}\sqrt{b}^\dagger$, whose real part $\operatorname{Re}(B)$ lies in $\operatorname{TH}(\overline{G})$.
   - CLARABEL confirms exact equality (`max |J| = 0.0`): `C5 = 2.23606798`, `C7 = 3.31766722`, `Cbar7 = 2.10991627`.

---

## 2. Key Numerical Results (`numerical` — exact precision stated)

### A. Breaking Bucket 14's `rank = 7` Barrier via Non-Circulant Signed `Clique3(G)` (`rank4_clique3_output.json`)
| Graph | Field | Exact Ranks | `rel_proj_error` | Tail `sv` | Diag-slice Haemers `rk` | Quotient `F_(1/3,1/3,1/3)` | `gap` |
|---|---|---|---|---|---|---|---|
| `C5` | `R` | `(3, 3, 3)` | `8.00e-13` | `1.36e-12` | `3` | `3.000000000000000` | `4.44e-16` |
| `C7` | `R` | `(4, 4, 4)` | `9.25e-13` | `4.12e-12` | `4` | `3.999999999999999` | `0.0` |
| `C7` | `C` | `(4, 4, 4)` | `7.69e-13` | `3.96e-12` | `4` | `3.999999999999999` | `0.0` |
| `Cbar7` | `R` | `(3, 3, 3)` | `8.63e-13` | `4.55e-12` | `3` | `2.999999999999999` | `8.88e-16` |
| `Cbar7` | `C` | `(3, 3, 3)` | `8.98e-13` | `4.07e-12` | `3` | `3.000000000000000` | `4.44e-16` |

- Asymmetric `theta = (0.5, 0.25, 0.25)` likewise saturates identically to `3.0` (`C5`, `Cbar7`) and `4.0` (`C7`) with `gap <= 2.66e-15`.
- **Signed `P_3` product tensors** `T_{ijk} = M_{ij} M_{jk}` (`deep_check_output.json`):
  - Circulant `rank (5, 7, 5)` on `C7`: `F_(1/3,1/3,1/3) = 5.59344471040697` (exact match to $5^{2/3}7^{1/3}$, `gap = 1.33e-14`), `F_(0.5,0,0.5) = 5.000000`.
  - Non-circulant `rank (4, 7, 4)` on `C7` (`fit_residual = 5.91e-9`): `F_(1/3,1/3,1/3) = 4.82027137` (matches $4^{2/3}7^{1/3} = 4.82028453$).
- **Bug caught & fixed between `script.py` and `deep_check.py`:** In the initial `script.py`, `quantum_functional_ascent` operated in the full $\mathbb{C}^7 \otimes \mathbb{C}^7 \otimes \mathbb{C}^7$ space, allowing `exp(-eta*(n*ev-1))` to amplify `~1e-16` zero singular values back to `1/7` on rank-deficient tensors (falsely reporting `F_lower = 7.0` for rank-6 `Clique3` and rank-4 `P_3`). `deep_check.py` and `rank4_clique3_check.py` fix this strictly via HOSVD projection onto the exact numerical quotient support $\mathbb{C}^{r_1} \otimes \mathbb{C}^{r_2} \otimes \mathbb{C}^{r_3}$.

### B. Signed `Sym^2` Degree-4 `K_{4,SOS}` Kronecker Closure (`deep_check_output.json`)
Min-trace CLARABEL solutions on `C5`:
- At `c = 0.1249` (near $\alpha(C_5)=2$): `M5[(0,0),(2,2)] = -0.49969`, `M5[(0,2),(0,2)] = +0.49969`; on `C5^2`, `val_on_opt_indep_5set = -4.75001`, `opt_min_Z_nonneg = -0.18835`, `opt_min_Z_real = -8014.56` (`kronecker_closed = false`).
- Even at the calibrated $\sqrt{5}$ threshold `c = 1/(5*sqrt(5)) = 0.089443`: `M5[(0,0),(2,2)] = -0.35256`, `opt_min_Z_nonneg = +1.25e-8`, **but `opt_min_Z_real = -0.057985 < 0`** (`kronecker_closed = false`).

### C. Gate Verification (`gate_result.json`, `runtime = 1.284s`)
Running `checks/verify_candidate.py` on the valid, submultiplicative signed `Clique3` min-flattening-rank functional `phi(G) = min_{T in T_3(G)} max_m rk(T_(m))`:
- `Kbar_2 = 2, Kbar_3 = 3, Kbar_4 = 4` — **PASS**
- `C5_sq = 9 <= 3*3`, `C7_sq = 16 <= 4*4`, `C7_x_Cbar7 = 12 <= 4*3` — **PASS** (with `C5_sq = 9` also verified directly on the `25 x 625` Kronecker flattening matrix)
- `C5 = 3.0 >= sqrt(5) = 2.236068` — **PASS**
- `Cbar7 = 3.0 > vartheta(Cbar7) = 2.109916` — **PASS**
- `C7 * Cbar7 = 12.0 >= 7` — **PASS**
- `C7 = 4.0 < vartheta(C7) = 3.317667` — **FAIL** (margin `-0.682333`)

---

## 3. What Was Killed & Why
- **Signed non-scalar bond-dim TTN functors on `{=, ~, /}^k`** — killed by commuting-idempotent simultaneous diagonalization (collapses to Bucket 24 `{0, 1}` scalar functors).
- **Signed real/complex `Clique3(G)` and `P_3(G)` 3-tensors** — successfully broke Bucket 14's symmetric-circulant `rank = 7` ceiling (down to exact `(4, 4, 4)` on `C7` and `(3, 3, 3)` on `C5, Cbar7`), **but killed as a `Theta(C_7)` candidate** because the diagonal slice locks flattening rank and quantum functional to the closed Bucket 2/16 Haemers / fractional-Haemers floor (`>= 3.5 > vartheta(C_7)`), reproducing only Haemers `E`-vs-`Ebar` asymmetry (`4` vs `3`, fractionally `3.5` vs `7/3`).
- **Complex Hermitian `V^2 x V^2` PSD dual corner** — killed as identical to `TH(Gbar)` (Bucket 3).
- **Signed chiral phase `H_G = R_G + i J_G` Hermitian theta** — killed (`max|J| = 0.0`, `best_b = 0.0` on `C5, C7`).
- **Min-trace `Sym^2` degree-4 `K_{4,SOS}` on `C5 x C5`** — killed by Kronecker-closure failure even at `c = 1/(5*sqrt(5))` (Bucket 6).
- **Signed factor-graph partition function `Z_G(b; w)`** — non-multiplicative under strong product; `min|root|` values recorded in `output.json` (`exp4d`).

---

## 4. Files
- `script.py` / `output.json` — Main 5-experiment suite (Exp 1–5; note the unprojected Kempf–Ness bug documented above, superseded by `deep_check.py`).
- `deep_check.py` / `deep_check_output.json` — HOSVD quotient-space Kempf–Ness fix, closed-form 18-zero rank-`(6,6,6)` family, non-circulant low-rank search, and min-trace `K_{4,SOS}` Kronecker closure test.
- `rank4_clique3_check.py` / `rank4_clique3_output.json` — Machine-precision (`<1e-12`) verification of exact rank `(3,3,3)` (`C5`, `Cbar7`) and `(4,4,4)` (`C7`) signed `Clique3` tensors + exact quotient `F^theta`.
- `manifest.json`, `evaluate.py`, `gate_result.json` — Executable 60s Species-2 gate verification (`exit 2`, exact Gate 3 failure recorded).
- `submission.json` — Structured tournament submission record.
