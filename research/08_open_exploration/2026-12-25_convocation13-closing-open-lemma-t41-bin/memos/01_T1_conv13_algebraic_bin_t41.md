# Chair T1 Memo — Algebraic Operator Theory & Binary Integrality at $s_0 > u_1$ (Convocation 13)

_Chair: **T1 — Algebraic Operator Theorist** · Date: 2026-12-25 · Anchor: `origin/main` `65c6a1a9b` (post-Move 52)_  
_Scope: ONLY this memo written. Corridor unchanged (`3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`; both `<` and `=` remain open). All local verification strictly zero-matmul (`CUDA_VISIBLE_DEVICES=""`, 1 thread, `-B`, zero stray files). Zero quit talk._

---

## Executive Verdicts (TL;DR)

1. **Exact Closed-Form Refutation of `52-A`'s `C_7^{3..6}(0.580)` Claim — `H^\perp` Binary Fluid (`PROVED`):**  
   The `Q_H`-dual subspace $H^\perp := \{(x_1, x_2, x_3) \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}$ (`49` vertices, `7` disjoint $C_7$'s, `2`-regular) gives exact $\Psi((H^\perp)^m; s_0^{3m})^{1/(3m)} = (49/(1+2s_0^3))^{1/3}$ and $\bar{\mu} = 2s_0^3/(1+2s_0^3)$:
   - Exact `u_1`-face tightness: `3.317667 = vartheta(C_7)` at `s_0 = u_1`, with $\bar{\mu}(u_1) = 0.254749$ (`2.0650×` flatter than `V^n`'s `0.526048`).
   - At `s_0 = 0.580`: **`3.278716` (`mu = 0.280691`)**, strictly beating `52-A`'s `C_7^3` (`3.25204`), `C_7^4` (`H^\perp × Z_7: 3.26918 > 3.25730`), **`C_7^5` (`H^\perp × Z_7^2: 3.26347 > 3.26228`, flipping `I_367 + 15`'s `mu = 0.0204` snap back to `mu = 0.38323` fluid across all `k = 1..5`!)**, and **`C_7^6` (`(H^\perp)^2: 3.27872 > 3.26356` across all `k = 1..6`!)**. Also beats `C23` (`3.25884075`) for **all** $s_0 < 0.59241161$ and all $n = 3m$.
   - *Honest boundary:* This proves a stronger **lower** bound $\Theta^{\mathrm{bin}}(s_0) \ge (49/(1+2s_0^3))^{1/3}$, **not** $\Theta(C_7) < \vartheta(C_7)$: if $\Theta(C_7) = \vartheta(C_7)$, $I_n$ beats $(H^\perp)^m$ at $s_0 = 0.580$ once $\varepsilon_n < 0.011810$.

2. **Exact Autopsy of `52-B` `I + {0, 1}^n` (`PROVED` + `EMPIRICAL`):**  
   The exact real-space kernel identity (`Theorem T1-A`) decomposes $|I|/\Psi(I + \{0,1\}^n; s)$ into `diag = ((1+s)/2)^n` (`0.777479^n` at $u_1$) plus `cross` over $x \neq y \in I$ with $a_3(x, y) = 0$. On `C_7^5` (`I_367`): `diag = 0.28408, cross = 0.64076` vs `mean - diag = 0.62898` (`damp_ratio = 0.13546`); on `C_7^8` (`I_12143`): `diag = 0.13351, cross = 0.72783` vs `mean - diag = 0.69379` (`damp_ratio = 0.19709`). Thus `74%–86%` `eps_n`-recovery is flat-spectrum damping (a random set of size $\vartheta_7^n e^{-\varepsilon_n n}$ recovers `~100%` of $\varepsilon_n$ yet stays capped by $\vartheta_7^n$!), and `52-B` at `s_0 = 0.580` loses to `I` once $((1+2s_0)/(1+2u_1))^k > e^{\varepsilon_n n}$ (`I_367` at `0.580^5`: `gain = 0.96438 < 1`). Similarly, `52-A`'s `B_half = 0.1434/0.1445` matches the exact fluid-vs-code crossover $k_c = \varepsilon_n n / \ln\frac{1+2s_0}{1+2u_1}$ (`3.8767/5` on `I_367`, `4.8767/6` on `I_367 × Z_7`), drifting to `k_c/n -> 0` as $\varepsilon_n \to 0$.

3. **Sharpest Non-Circular Algebraic Structure at $s_0 > u_1$ (Zero Forbidden Resurrected Items):**  
   We prove exact **Discrete Threshold KKT (`T1-C`)**, **`a_0`-Truncated Halo & `s_0/u_1` Edge-Amplification + `S_\tau(I)` Hole-Independence Ceiling (`T1-D`)**, and the **Reproducing-Kernel Isometry `R_I` / `mu_*^{bin}(C_7; eps_0)` Reduction (`T1-E`)**, plus **non-product even-weight shift `T_even`** (Fourier `19.1957^n` boost on $\{\pm 3\}^n$!). None closes `Open Lemma T4-1-BIN` unconditionally yet; we pinpoint the **exact** open sub-lemmas (`T1-OSL-1`, `Conjecture T1-C1` on linear `u_1`-face-tight $\bar{\mu} \ge 0.254749$, `T1-OSL-2` non-separable binary idempotence).

4. **Move 53 Recommendation:** Devote **100%** of Move 53 compute to the contradiction proof (only non-`H`-fibered, `S_add`-free $(\mathbb{R}/3.5\mathbb{Z})^n$ / plain `Q_H` remain unretired in `S4`, with no active `S4` Move 53 priority). Execute zero-matmul `wick` falsifiers `M53-T1-A` (`H^\perp` & linear/nonlinear `u_1`-face `min mu`), `M53-T1-B` (`I + T_even/T_odd` + random-null `I + {0,1}^n`), and `M53-T1-C` (`P_x(u_1)`, `S_\tau(I)`, threshold KKT, and `R_I` at `d = 6..8`).

---

## 0. Mandatory Prior-Art Query Receipts (`AGENTS.md` Rule 2)

Executed single-threaded (`CUDA_VISIBLE_DEVICES=""`, `-B`) before proposing any lemma:

- **`scripts/atlas_query.py --open-seams`:** Open seams `S1–S6` (`S1`: all-$n$ $u_1$-face entropy gap / $s > u_1$ random-set-immune; `S2`: `alpha_qc` asymptotics; `S3`: non-PSD/non-positive-map/non-rank Vrana point; `S4`: `Q_H` tightness; `S5`: coupled `theta_3^{S_3}` & `alpha*(C_7^2)`; `S6`: Track M / Track W).
- **`scripts/atlas_query.py --search` (single-term queries; multi-token AND strings returned `0`):**
  - `fiber` → `Bucket 26` (`fiber × clique` 2-pt LP cuts slack at `d >= 4`).
  - `hole` → `Bucket 19` (`2^d`-cube hole set `U = Z_7^d \ (I + {0,1}^d)`: `(2*vt_7/7)^d = 0.947905^d -> 0`).
  - `galois` / `Fourier` → `Buckets 09, 12, 17, 18, 19, 35, 50` (and `S1`).
  - `energy` → `Bucket 12` (`U^2` additive energy, `Gowers U^3`, `(3/7)^d` decay).
  - `hypercontractivity` → `Bucket 09` (`T_rho` Parseval headroom `1.9594^d`).
  - `shift` → `Bucket 36` (asymmetric tilts / differential `P_lambda`).
  - `Schrijver` → `Bucket 10` (`theta' = theta = theta+`, dual cones fail tensor closure).
  - `subcube` → `Bucket 26`. `stability` → `S1`. `entropy` → `Buckets 07, 20, 21, 22, 25, 26, 39, 41, 42, 45`. `slice` → `Buckets 02, 08, 11, 30`. `Gibbs` → `Buckets 42, 45`. `period` → `S4`. `binary` → `0`.
  - Direct read of `docs/OBSTRUCTION_MATRIX.json` (lines 1–692) for exact statuses of `Buckets 01–51` (`49 closed + B49 positive finite-d + B50 closed-duplicate-diagnostic = 51`).
- **`scripts/archive_search.py` (8 hits/query):**
  - `"F17-NL-Fiber"` → `CYCLE17_FRONTIER_REPORT.md` §2.1 (`F_{q_3}^{fib}` tensor-multiplicative lift of `F_{q_3}`).
  - `"hole-intersection"` → **`CYCLE18_QUORUM_BLACKBOARD.md` `K18-1` / `K18-B1`** (CRITICAL KILL: `C5_G1PT` hits exact `100.00%` hole-intersection fill at $\beta = 0.25 < \beta_{\max}(C_5) = 0.267513$, law $|I(z)| = 5^{(1-2\beta)n}$, and $C_5$ has *stronger* `3AP(A)/rand` depletion than $C_7$!).
  - `"17-B3"` → `CYCLE17_FRONTIER_REPORT.md` §3 (`S_x^{(2m)}` seal) & **`r9_galois_height.md`** (CRITICAL: fixed-field Liouville barrier + `K-Γ2`/`Γ-4` orbit-separability kill on group-ring norm `Π 1̂_C(ξ)` — concludes any arithmetic route must combine integrality with **idempotence** `1̂ * 1̂ = 7^n 1̂`!).
  - `"binary extremal stability"` → `DEAD_ENDS_REGISTRY.md`, `EXTERNAL_FRONTIER_AUDIT.md`, `CYCLE14_FRONTIER_REPORT.md`, `move3c`.
  - `"multi-vertex packing"` → `CYCLE17`, `c7_new_math/cycle5,24`, `upper_attack_v6/gen3`.
  - `"dual-certificate rigidity"` → `operation_c7_crash`, `stage18 Wall 31B`, `stage25 CYCLE6/7`, `gen8/gen10`.
  - `"reverse hypercontractivity"` → `c7_new_math/cycle24`, `gen22`, `stage31` (Borell–Lieb universal collapse).
  - `"Schrijver free subset"` → `c7_new_math/cycle28`, `stage25 CYCLE6`, `stage31/32`, `gen22`.
  - `"M-T4-1"` → Conv 12 `04_T4`, `05_A1`, Move 50, Move 52 `PROOF_NOTE_BIN_T41.md`.
  - `"Bonami KKL Friedgut Chang"` → `stage15 Wall 28A` (boolean KKL/Friedgut matches `Bern5`), `pan-math-synthesis` `LEDGER.md`.
  - `"Gowers additive energy"` → `stage25 CYCLE1/5/6`, `c7_new_math/cycle5`, `stage15 pos2_ub_global`, `stage29`.

**Strictly excluded (Brief §3 — ZERO resurrection):** 1-point Galois norm (`17-B3` / `Bucket 50`), fixed-level `P_0`-loc `m_n^{qc}` (`52-C` / `B49` scaling), `S4-PIVOT-1/2`, bare `W_B0_frac -> 0`, `M-T4-2`, `49B W(y)/U^3`, `T4-KILL-1`, `k = 1` saturation, `RLT-3 A2`, `Track M`, `Cay(S_7)`, `IDel` (`B51`), `H_9^4/H_12^3` polish, `B16/B38/B39`, bare `K18-1` hole-intersection.

---

## 1. Q1 — Exact Analysis of `I + T`, the `H^\perp` Binary Fluid, and New Algebraic Lemmas at $s_0 > u_1$

### 1.1 Exact Autopsy of `52-B` (`I + T`) & Non-Product Parity Shifts

**Theorem T1-A (`PROVED` — Exact Real-Space Kernel Identity for `I + {0, 1}^n`):**  
*Breaks closed `Bucket 19` (bare hole-set cardinality `U = Z_7^n \ (I+{0,1}^n)`) and `Bucket 50` (1-point `P_x` locality) by replacing hole cardinality with the exact pairwise `2^n`-cube interaction kernel $K_s$ coupled to $W_{\mathbf{s}}$.*  
For every independent set $I \subseteq C_7^{\boxtimes n}$ and every $\mathbf{s} \in [u_1, 1]^n$:
$$\frac{|I|}{\Psi(I + \{0,1\}^n; \mathbf{s})} = \prod_{j=1}^n \frac{1 + s_j}{2} \;+\; \frac{1}{|I|} \sum_{\substack{x \neq y \in I \\ a_3(x, y) = 0}} \prod_{j=1}^n K_{s_j}(x_j - y_j),$$
where $a_3(x,y) := |\{j : x_j - y_j \equiv \pm 3 \pmod 7\}|$, and $K_s(d) := \frac{1}{4}\sum_{t,t' \in \{0,1\}} W_s(d + t - t')$ takes exact values:
$$K_s(0) = \frac{1 + s}{2}, \qquad K_s(\pm 1) = \frac{1 + 2s}{4}, \qquad K_s(\pm 2) = \frac{s}{4}, \qquad K_s(\pm 3) = 0.$$
*(Proof: expand $\mathbf{1}_{I+\{0,1\}^n}^\top W_{\mathbf{s}} \mathbf{1}_{I+\{0,1\}^n} = \sum_{x,y \in I}\sum_{t,t'\in\{0,1\}^n} W_{\mathbf{s}}(x - y + t - t')$ and divide by $|I| \cdot 4^n$; disjointness holds by Move 52 Thm 2.)*

**Diagnostic Verdict (`PROVED` + `EMPIRICAL` — Why `I + {0, 1}^n` Alone Cannot Close `T4-1-BIN`):**
1. Note the uniform expectation $\mathbb{E}_{d \in \mathbb{Z}_7}[K_s(d)] = (1 + 2s)/7$. At $s = u_1 = 0.55495813$, `diag = ((1+u_1)/2)^n = 0.77747907^n`, while for **any** flat-spectrum set (including a random set!) of size $M = \vartheta_7^n e^{-\varepsilon_n n}$, `cross = (mean - diag) + damp_excess` where `mean = M/\vartheta_7^n = e^{-\varepsilon_n n}` and `damp_excess` is the `B_0 \ {0}` excess multiplied by $d_{\{0,1\}^n}(\xi) = 0.811745^{w_1} 0.388740^{w_2}$.
2. Verified directly on `C_7^{3,4,5,8}` (`u_1`, `T_all`):
   - `C_7^3` (`I_33`, `eps=0.03376`): `diag=0.46997`, `cross=0.46154`, `mean-diag=0.43371`, `gain=1.07354` (`damp_ratio = 0.289`).
   - `C_7^4` (`I_108`, `eps=0.02873`): `diag=0.36539`, `cross=0.54996`, `mean-diag=0.52605`, `gain=1.09248` (`damp_ratio = 0.220`).
   - `C_7^5` (`I_367`, `eps=0.01819`): `diag=0.28408`, `cross=0.64076`, `mean-diag=0.62898`, `gain=1.08127` (`85.9%` recovery, **`damp_ratio = 0.135`**!).
   - `C_7^8` (`I_12143`, `eps=0.02370`): `diag=0.13351`, `cross=0.72783`, `mean-diag=0.69379`, `gain=1.16098` (`78.7%` recovery, **`damp_ratio = 0.197`**!).
   - `C_5` defect exact 1-axis identity: `(1 + 2(\lambda_1/\lambda_0) p_{\{0,2\}}(1)) / (1 + 2(\lambda_1/\lambda_0) p_{\{0,2\}}(1) d_{\{0,1\}}(1)) = 1.037855` (`33.30%` recovery of `ln(sqrt(5)/2)`, matching `52-B` `1.0379`!).
   - Thus `I + {0,1}^n` recovers `74%–86%` of `eps_n` on `C_7` (vs `33%` on `C_5` defects) simply because `C_7` codes spread `B_0 \ {0}` energy into high-weight `±2` modes where `d_{01}(±2) = 0.388740` (vs `0.654508` on a single defect axis of `C_5`). **It does not beat a flat-spectrum random ghost, nor escape $\Psi(J; u_1^n) \le \vartheta_7^n$.**
3. At `s_0 = 0.580`, $d_{\{0,1\}}(\pm 3) = \cos^2(3\pi/7) = 0.049516$ damps the negative eigenvalue $\lambda_{0.580}(\pm 3) = -0.045124$ by `20×` (`-0.002234`), so `I + {0,1}^n` loses to `I` once $((1+2s_0)/(1+2u_1))^k > e^{\varepsilon_n n}$ (verified: `C_7^4` `0.99797`, `C_7^5` `0.96438 < 1` at `k = n`).
4. **Clarification on `52-B`'s `I_oth` label:** In `m52b_binary_inflation_wick.py` L269, `is_b0` checked `xi in {0, 1, 6}`, so `I_oth` holds all `±2` modes inside $B_0 = \{0, \pm 1, \pm 2\}^n$ (explaining why `I_oth` was `5×` larger than `I_b0` on `C_7^7`).

**Proposition T1-A2 (`PROVED` — Non-Product Parity Shift `T_even` / `T_odd` `19.2^n` `±3` Boost):**  
*Breaks `52-B`'s product-shift hypothesis ($T = \prod T_j$).*  
For $T_+ := \{t \in \{0,1\}^k : |t| \equiv 0 \pmod 2\} \times \{0,1\}^{n-k}$ (and odd $T_-$), $\widehat{\mathbf{1}_{T_\pm}}(\xi_{[k]}) = \frac{1}{2}[\prod_{j\le k}(1+\omega^{-\xi_j}) \pm \prod_{j\le k}(1-\omega^{-\xi_j})]$. Averaging gives:
$$\frac{d_{T_+}(\xi_{[k]}) + d_{T_-}(\xi_{[k]})}{2} = d_{\{0,1\}^k}(\xi_{[k]}) + \prod_{j=1}^k \sin^2\!\left(\frac{\pi \xi_j}{7}\right),$$
boosting full-weight $\{\pm 3\}^k$ modes (at **odd** $k$, where $\lambda_{s_0}(\pm 3)^k < 0$!) by $\tan^2(3\pi/7)^k = (0.950484 / 0.049516)^k = \mathbf{19.1957^k}$! *(Honest caution: the cross term is purely imaginary for odd $k$, and real-space intra-cube edges keep `C_5^2 I_5` at `gain <= 1.0` (`1.0` at $u_1$, `0.6667` at $s = 1.0$). Worth testing in Move 53 on `C_7^{3,5,7}` at odd $k$ and `s_0 = 0.580`, not yet a proof.)*

---

### 1.2 Discovery of the Exact `H^\perp` Binary Fluid (Correcting `52-A`!)

**Theorem T1-B (`PROVED` — Exact `H^\perp` Binary Baseline & Supermultiplicativity of $\Theta^{\mathrm{bin}}(s_0)$):**  
*Breaks `52-A`'s ILS seeding assumption (which missed `codim-1` `u_1`-face-tight subspaces) and breaks `Bucket 38/39` (uses non-PSD indefinite $W_{s_0}$ for $s_0 > u_1$).*  
Let $H^\perp := \{(x_1, x_2, x_3) \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}$. Then $|H^\perp| = 49$, its only nonzero elements in $\{-1,0,1\}^3$ are $\pm(1, 1, -1)$ (so $C_7^{\boxtimes 3}[H^\perp] \cong 7 C_7$, `49` edges, `2`-regular), and for **every** $m \ge 1$ and **every** $s_0 \in [u_1, 1]$:
$$\Psi\bigl((H^\perp)^m;\; s_0^{3m}\bigr)^{1/(3m)} = \left(\frac{49}{1 + 2 s_0^3}\right)^{1/3}, \qquad \bar{\mu}\bigl((H^\perp)^m;\; s_0^{3m}\bigr) = \frac{2 s_0^3}{1 + 2 s_0^3}.$$
Moreover, by tensor products $J_n^* \times J_m^*$, $\Theta^{\mathrm{bin}}(s_0) := \lim_{n\to\infty} \Psi_n^{\mathrm{bin}}(s_0^n)^{1/n} = \sup_{n \ge 1} \Psi_n^{\mathrm{bin}}(s_0^n)^{1/n}$ is non-increasing in $s_0$ and satisfies:
$$\Theta(C_7) = \Theta^{\mathrm{bin}}(1) \;\le\; \Theta^{\mathrm{bin}}(s_0) \;\le\; \Theta^{\mathrm{bin}}(u_1) = \vartheta(C_7), \qquad \Theta^{\mathrm{bin}}(s_0) \;\ge\; \left(\frac{49}{1 + 2 s_0^3}\right)^{1/3}.$$
*(Verified exact in real space and Fourier space to `< 1e-11` across `s_0 = u_1..1.0`.)*

**Exact Comparison vs Move `52-A` at `s_0 = 0.580` (`EMPIRICAL` — Overturns `52-A`'s `C_7^{3..6}` Claim!):**

| Graph / Point | `52-A` reported `psi_root` (`\|J\|`, `mu`) | `H^\perp` / `H^\perp × Z_7^r` exact `psi_root` (`\|J\|`, `mu`) | Delta |
| :--- | :--- | :--- | :--- |
| `C_7^3`, `s_0=0.560`, `k=3` | `3.30189` (`343`, `0.528`) | **`3.30995`** (`49`, `0.2599`) | `+0.00806` |
| `C_7^3`, `s_0=0.570`, `k=3` | `3.27272` (`142`, `0.441`) | **`3.29446`** (`49`, `0.2703`) | `+0.02174` |
| `C_7^3`, `s_0=0.580`, `k=1,2,3` | `3.29475 / 3.27591 / 3.25204` (`102`, `0.355`) | **`3.30505 / 3.29207 / 3.27872`** (`49`, `0.263/0.272/0.281`) | `+0.010..+0.027` |
| `C_7^4`, `s_0=0.580`, `k=4` | `3.25730` (`635`, `0.379`) | **`3.26918`** (`343`, `0.3448`) | `+0.01188` |
| **`C_7^5`, `s_0=0.580`, `k=1..5`** | `3.30831..3.27440`, **`k=5: 3.26228` (`382`, `mu=0.0204`)** | **`3.31009..3.27882`, `k=5: 3.26347` (`2401`, `mu=0.3832`)** | **Eliminates `I_367+15` snap!** |
| **`C_7^6`, `s_0=0.580`, `k=1..6`** | `3.31003..3.27616`, **`k=6: 3.26356` (`2750`, `mu=0.1266`)** | **`3.31135..3.28539`, `k=6: 3.27872` (`2401`, `mu=0.2807`)** | **`+0.001..+0.015` all `k`!** |
| `C_7^3`, `s_0=0.600`, `k=3` | `3.22693` (`75`, `0.240`) | **`3.24652`** (`49`, `0.3017`) | `+0.01959` |
| `C_7^4`, `s_0=0.600`, `k=4` | `3.22393` (`109`, `0.006`) | **`3.23022`** (`343`, `0.3626`) | `+0.00629` |
| `C_7^{3m}`, `s_0 < 0.592412` | — | **`> 3.258841` (`C23`)** (`s_* = 0.59241161`, `mu = 0.2937`) | All `m >= 1`! |

- **Exact explanation of `52-A`'s `B_half = 0.1434/0.1445` transition:** Against $V^n$ ($\Psi = (7/(1+2s_0))^k \vartheta_7^{n-k}$), any code $I_n$ of size $\vartheta_7^n e^{-\varepsilon_n n}$ wins iff $k > k_c := \varepsilon_n n / \ln\frac{1+2s_0}{1+2u_1}$. At `s_0 = 0.580` (`dln = 0.023460`): `I_367` (`eps_5 = 0.018190`) gives **`k_c = 3.8767`** (so `k = 1..3` fluid, `k = 5` snaps); `I_367 × Z_7` gives **`k_c = 4.8767`** (so `k = 1..4` fluid, `k = 5` snaps); at `s_0 = 0.600` (`dln = 0.041809`), `I_367` gives **`k_c = 2.1753`** (so `k = 1..3` fluid, `k = 4, 5` snap)! **Under $\varepsilon_n \to 0$, $k_c / n \to 0$** — so `52-A`'s finite-$n$ `B_half` does **NOT** prove `Open Lemma T4-1-BIN`.
- **Note on `52-A` telescoping:** Even if `H^\perp` is the true `C_7^3(0.580)` minimizer, `M-T4-1a-BIN` holds tightly: `RHS = (1 - u_1/0.580)*(0.26322+0.27187+0.28069)/3 = 0.011741 <= 0.011810 = ln(vt_7/3.278716)` (`99.4%` tight!).
- **Honest corollary (`T1-B`):** `H^\perp` **only** lower-bounds $\Theta^{\mathrm{bin}}(s_0)$! To force $\Theta(C_7) < \vartheta(C_7)$ from `H^\perp`, one would need $\Theta(C_7) < 3.27872$ (not known). Still, `H^\perp` shows `u_1`-face-tight binary subsets achieve $\bar{\mu}(u_1) = 0.254749$ (vs random/full `0.526048`) — motivating `Conjecture T1-C1` below.
- **Quick linear-code scan (`n = 3..8`, `codim = 1, 2`, 5000 random samples/dim):** No `u_1`-face-tight linear subspace $L \le \mathbb{F}_7^n$ (i.e., $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$) beat $\bar{\mu}(u_1) = 0.254749$ (`n=3` codim-1 min `0.254749` unique mod `B_3`; `n=4,5` codim-2 had `0` tight; `n=6` codim-2: `64/5000` tight, min `0.254749` = `(H^\perp)^2` type; `n=7` codim-2 min `0.293506`; `n=8` codim-2 min `0.399343`).

---

### 1.3 Exact Algebraic Lemmas Exploiting Binary Integrality at $s_0 > u_1$

**Theorem T1-C (`PROVED` — Discrete Threshold KKT & Exact Separation Gap):**  
*Breaks continuous `M-T4-1` (`51-C`: fractional simplex masking) and `Bucket 20/25/26` (degree-2 LP relaxations ignore exact 0–1 threshold separation).*  
Let $J^* \in \operatorname{Argmin}_{\emptyset \neq J \subseteq V^n} \frac{\mathbf{1}_J^\top W_{\mathbf{s}} \mathbf{1}_J}{|J|^2}$ for any $\mathbf{s} \in [u_1, 1]^n$, with $\Psi^* := \Psi(J^*; \mathbf{s})$, $P_x(J^*; \mathbf{s}) := \sum_{y \in J^* \setminus \{x\}} (W_{\mathbf{s}})_{xy}$, and average internal conflict $\bar{P} := |J^*|/\Psi^* - 1 \ge 0$. Comparing $J^*$ against $J^* \setminus \{x\}$ ($x \in J^*$) and $J^* \cup \{x\}$ ($x \notin J^*$) yields unconditionally:
$$P_x(J^*; \mathbf{s}) \;\le\; \bar{P} + \frac{1}{2} - \frac{\bar{P}+1}{2|J^*|} \quad (\forall x \in J^*), \qquad P_x(J^*; \mathbf{s}) \;\ge\; \bar{P} + \frac{1}{2} + \frac{\bar{P}+1}{2|J^*|} \quad (\forall x \notin J^*).$$
Thus $J^*$ is an exact strict sublevel set of $W_{\mathbf{s}} \mathbf{1}_{J^*}$ with separation gap $\ge (\bar{P}+1)/|J^*| = 1/\Psi^*$, and $|J^*| = (1 + \bar{P})\Psi^*$. *(In particular, any independent set $I$ with some $x \notin I$ having $P_x(\mathbf{s}) < \frac{1}{2} + \frac{1}{2|I|}$ is NOT a `M_n^{bin}(\mathbf{s})` minimizer! Note: `I_3686` has $P_x(s) = s^3 < 1/2$ for $s < 0.7937$.)*

**Theorem T1-D (`PROVED` — `s_0/u_1` Edge-Amplification, `a_0`-Truncated Halo Ceiling, & `S_\tau(I)` Hole-Independence Law):**  
*Breaks `Bucket 12` (no `U^2` `(3/7)^d` Cauchy–Schwarz), `Bucket 27/51` (global all-$n$ edge-weight law, not fixed-$k$), `Bucket 50` (global Markov, immune to 1-point `S_x^{(2m)}`), and `K18-1` (couples exact $W_{u_1}$ weights, not bare `1_Z` hole intersection).*  
1. **(`s_0/u_1` Amplification Law):** For every nonempty $J \subseteq \mathbb{Z}_7^n$ with $\Psi(J; s_0^n) = \vartheta_7^n e^{-\varepsilon n}$ ($s_0 \in (u_1, 1]$), $\bar{P} = |J|/\Psi - 1$, and $s_0^{d_H(e)}$-weighted edge law $\mathbf{q}$ on $E(G[J])$:
   $$\bar{P}\;\mathbb{E}_{e \sim \mathbf{q}}\!\left[1 - \left(\frac{u_1}{s_0}\right)^{d_H(e)}\right] \;\le\; (1 + \bar{P})\bigl(1 - e^{-\varepsilon n}\bigr), \qquad n\,\bar{\mu}_n(s_0^n; u_J) = \frac{\bar{P}}{1+\bar{P}}\,\mathbb{E}_{e \sim \mathbf{q}}[d_H(e)].$$
   *(Proof: evaluate $\vartheta_7^{-n} \le |J|^{-2}\mathbf{1}_J^\top W_{u_1}^{\otimes n}\mathbf{1}_J = |J|^{-1}(1 + \bar{P}\mathbb{E}_{\mathbf{q}}[(u_1/s_0)^{d_H(e)}])$ and multiply by $|J| = (1+\bar{P})\vartheta_7^n e^{-\varepsilon n}$.)*
2. **(`a_0`-Truncated Halo Ceiling):** If $I \subseteq C_7^{\boxtimes n}$ is independent and $H \subseteq \mathbb{Z}_7^n \setminus I$ is an independent halo with every $I$–$H$ edge at Hamming distance $\ge a_0 + 1$ (and max $I$-degree $\le 1$), then $|I \cup H| \le \vartheta_7^n (1 + u_1^{a_0+1})$. *(Verified on `I_367 + 15`, $a_0 = 3$: $382 \le 404.5$.)*
3. **(`S_\tau(I)` Hole-Independence Ceiling):** For every independent $I$ of size $M = \vartheta_7^n e^{-\varepsilon n}$ and every $\tau \in (0, 1)$, let $S_\tau(I) := \{x \in \mathbb{Z}_7^n \setminus I : P_x(u_1^n) \le \tau\}$. By exact $\sum_{x \in \mathbb{Z}_7^n} P_x(u_1^n) = M(7/\vartheta_7)^n = 7^n e^{-\varepsilon n}$:
   $$|S_\tau(I)| \;\ge\; \left(1 - \frac{e^{-\varepsilon n}}{\tau}\right)7^n - M,$$
   and **every** independent set $H \subseteq S_\tau(I)$ obeys (setting $\gamma := |H|/M$):
   $$(1 + \gamma)^2 e^{-\varepsilon n} \;\le\; 1 + (1 + 2\tau)\gamma.$$
   *(Exact at $\varepsilon = 0$: $\gamma = 0$ for all $\tau \le 1/2$! Honest slack disclosure: when $\varepsilon_n n \to \infty$, $(1+\gamma)^2 \le e^{\varepsilon_n n}(1+(1+2\tau)\gamma)$ allows $\gamma = 1$, and indeed a random translate $(I + t) \cap S_\tau(I)$ achieves $\gamma \ge 1 - e^{-\varepsilon_n n}/\tau$!)*
4. **(Local-Ball Volume Floor against High-$\bar{P}$, Low-$\bar{\mu}$ Fluids):** Any binary $J$ with $\bar{P}(J; s_0^n) \ge e^{c n}$ cannot put $\ge 1/2$ of its `s_0`-edge mass on $d_H \le \delta n$ whenever $h(\delta) + \delta \ln(2 s_0) < c$ (since $\sum_{r=1}^{\lfloor\delta n\rfloor} \binom{n}{r}(2s_0)^r \le e^{n[h(\delta)+\delta\ln(2s_0)]}$). *(At $s_0 = 0.580, \delta = 0.01$: $h + \delta\ln(1.16) = 0.0575$.)*

**Theorem T1-E (`PROVED` Implication + `OPEN SUB-LEMMA` — Binary `u_1`-Face Activity Constant & Non-Separable Reproducing-Kernel Projection `R_I`):**  
*Breaks `Bucket 50`/`r9_galois_height.md` (`K-Γ2`/`Γ-4` orbit-separability) by coupling all Galois orbits via the exact rank-$M$ projection $R_I = V_I V_I^*$ ($P_I^2 = P_I$); breaks `T4-KILL-1` (random sets give $\bar{\mu}(R; u_1) = 0.52605 \gg 0$, not $0$!).*  
Define for any graph $G$ with uniform Lovász parameter $u_1$ and $\varepsilon \ge 0$:
$$\mu_*^{\mathrm{bin}}(G; \varepsilon) := \liminf_{n \to \infty} \min_{\substack{\emptyset \neq J \subseteq V(G)^n \\ \Psi(J; u_1^n) \ge \vartheta(G)^n e^{-\varepsilon n}}} \bar{\mu}_n(u_1^n; u_J).$$
1. **`PROVED` (3 lines):** If $\exists \varepsilon_0 > 0, c > 0$ such that $\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \ge c > 0$, then $\Theta(C_7) \le \vartheta(C_7) e^{-\varepsilon_0} < \vartheta(C_7)$. *(Any independent set $I_n$ has $\bar{\mu}_n(u_1^n; u_{I_n}) = 0 < c$, forcing $|I_n| = \Psi(I_n; u_1^n) < \vartheta_7^n e^{-\varepsilon_0 n}$ for all large $n$.)*
2. **`PROVED` (Exact Lovász Isometry):** For every binary independent set $I \subseteq C_7^{\boxtimes n}$ of size $M = \vartheta_7^n e^{-\varepsilon n}$, let $P_I = \operatorname{diag}(\mathbf{1}_I)$ and $V_I := W_{u_1}^{\otimes n/2} P_I : \mathbb{C}^I \to \mathcal{H}_{B_0}$ ($\dim \mathcal{H}_{B_0} = 5^n$). Then $V_I^* V_I = P_I W_{u_1}^{\otimes n} P_I = P_I = \mathrm{Id}_{\mathbb{C}^I}$, so $R_I := V_I V_I^*$ is an exact rank-$M$ orthogonal projection inside $\mathcal{H}_{B_0}$ obeying $0 \preceq R_I \preceq W_{u_1}^{\otimes n}$, $\|R_I e_0\|_2^2 = M/\vartheta_7^n = e^{-\varepsilon n}$, and non-separable Fourier entries $(R_I)_{\xi, \eta} = \sqrt{\lambda_{u_1}(\xi)\lambda_{u_1}(\eta)}\,\widehat{\mathbf{1}_I}(\xi - \eta)/7^n$ (coupling `B_0` pairs directly across `C_1` `±3` flips!).
   *(Caution checked against random null: for $I + \{0,1\}^n$, $\operatorname{Tr}(R_{I+T}^2) \ge M(4\vartheta_7/5)^n = M\cdot 2.6541^n > M(2+2u_1^2)^n = M\cdot 2.6160^n$, **but** a flat-spectrum random set already achieves $M(4\vartheta_7(1+2u_1^2)/7)^n = M\cdot 3.0635^n$, so bare $\operatorname{Tr}(R_{I+T}^2)$ CS is slack!)*

### 1.4 Exact Inventory of Open Sub-Lemmas (Zero Handwaving!)

- **`OPEN SUB-LEMMA T1-OSL-1` (Strongest Equivalent/Sufficient Gap):** Prove $\exists \varepsilon_0 > 0, c > 0$ with $\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \ge c > 0$ — equivalently, rule out binary sets $J_n \subseteq \mathbb{Z}_7^n$ (or independent $I_n$) with $\Psi(J_n; u_1^n) \ge \vartheta_7^n e^{-\varepsilon_0 n}$ and $\bar{\mu}_n(u_1^n; u_{J_n}) \to 0$. *Gap vs `T1-C/D/E`:* when $\varepsilon_n \to 0$ with $\varepsilon_n n \to \infty$ (e.g., $\varepsilon_n = n^{-1/2}$), `T1-D.1` permits $\bar{P} = 0$, `T1-D.3` permits random translates inside $S_\tau(I)$, and `T1-E.2` only enforces $\|R_I e_0\|_2^2 = e^{-\varepsilon_n n} \to 0$ (not $\to 1$).
- **`CONJECTURE T1-C1` (Linear `u_1`-Face-Tight Activity Floor — Crisp First Test!):** For **every** $n \ge 1$ and **every** linear subspace $L \le \mathbb{F}_7^n$ with $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$ (equivalently $\Psi(L; u_1^n) = \vartheta_7^n$),
  $$\bar{\mu}_n(u_1^n; u_L) \;\ge\; \frac{2 u_1^3}{1 + 2 u_1^3} = 0.25474932\dots,$$
  with equality iff $L$ is `B_n`-equivalent to $(H^\perp)^m$ ($3 \mid n$). *(Notice `T1-C1` is strictly weaker than `T1-OSL-1`, yet is falsifiable in seconds on `wick` for $n \le 10$ and would be the first exact linear `u_1`-face binary activity theorem!)*
- **`OPEN SUB-LEMMA T1-OSL-2` (Non-Separable `R_I` + `s_0 > u_1` Binary Rigidity):** Determine whether $R_I^2 = R_I$ ($\operatorname{rank} R_I = M$) coupled with $\mathbf{1}_I \in \{0,1\}^{7^n}$ and $W_{s_0}$ ($s_0 \in (u_1, 0.58]$) forbids $\frac{1}{n}\ln\|R_I e_0\|_2^2 \to 0$, escaping both `K-Γ2`/`Γ-4` orbit-separability and `T1-D.3`'s $\varepsilon_n n \to \infty$ slack.

---

## 2. Q2 — Adversarial Counter-Model & Exact 7-Target Calibration Matrix

**Adversarial Counter-Model Check (Can non-periodic $I_n$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ defeat `I+T` AND drive $\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \to 0$?):**
**YES, conditionally if $\Theta(C_7) = \vartheta(C_7)$!** By a 1-line bound, *any* sequence of independent sets $I_n$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$, e.g., a non-periodic row-dependent substitution sequence in $(\mathbb{R}/3.5\mathbb{Z})^n$ with $\varepsilon_n = \Theta(n^{-1/2})$) gives:
- `I_n + {0,1}^n` at $u_1$: capped at $\vartheta_7^n$, hence `gain <= e^{\varepsilon_n n}` (`0` rate!).
- `I_n + {0,1}^n` at $s_0 = 0.580$: loses to $I_n$ for all $k/n > \varepsilon_n / 0.02346 \to 0$ (because $d_{01}(\pm 3) = 0.0495$ kills `±3` negativity).
- `V^n` and `(H^\perp)^m` at $s_0 = 0.580$: lose to $I_n$ once $\varepsilon_n < 0.01181$ (for `(H^\perp)^m`), driving $\bar{\mu}_{n,k}^{\mathrm{bin}}(0.580) \to 0$ on a.e. $k/n \in (0, 1)$ by `M-T4-1a-BIN`!
*(That is why `T1-A` and `T1-B` alone cannot refute $\Theta(C_7) = \vartheta(C_7)$; ruling out $I_n$ requires solving `T1-OSL-1/2`.)*

| # | Calibration Target | `T1-A` (`I + {0,1}^n` / `K_s`) | `T1-B` (`H^\perp` / `u_1`-tight linear) | `T1-C` (Threshold KKT) | `T1-D` (`S_\tau(I)` / `s_0/u_1`) | `T1-E` (`\mu_*^{\mathrm{bin}}`, `R_I`) | Verdict |
| :-: | :--- | :--- | :--- | :--- | :--- | :--- | :-: |
| 1 | **`C_5^2 I_5`** ($\alpha = \vartheta = 5$) | `diag=0.6545, cross=0.3455, gain=1.0000` identically | `H^\perp(C_5)=I_5`, `mu=0.0`, `Psi=5.0` | `I_5` is exact fixed point (`P=0` on `I_5`, `1` on `I_5^c`) | `S_\tau = \emptyset` for all $\tau < 1$; exact equality | `mu_*^{\mathrm{bin}}(C_5; 0) = 0`; `R_{I_5} e_0 = e_0` | **EXACT PASS** |
| 2 | **True $p=1$ `KF_chiral`** (`25v`, `periods=1`) | `gain=1.0000` identically (`u_I \equiv 0`) | Non-linear exact `u_1`-face IS, `mu=0.0`, `Psi=25` | Exact fixed point (`P_x(u_1) \equiv 1` on `I^c`) | `S_\tau = \emptyset` for all $\tau < 1$; exact equality | `mu_*^{\mathrm{bin}}(C_5; 0) = 0`; `R_I e_0 = e_0` | **EXACT PASS** |
| 3 | **True $p=1$ `I_3^{ch}(f)`** (`125v`, `periods=1`) | `gain=1.0000` identically (`u_I \equiv 0`) | Non-linear exact `u_1`-face IS, `mu=0.0`, `Psi=125` | Exact fixed point (`P_x(u_1) \equiv 1` on `I^c`) | `S_\tau = \emptyset` for all $\tau < 1$; exact equality | `mu_*^{\mathrm{bin}}(C_5; 0) = 0`; `R_I e_0 = e_0` | **EXACT PASS** |
| 4 | **`C_5^{2k} × {0,2}^{m_n}`** (`m_n=o(n)`, `eps -> 0`) | `1`-axis gain `=1.037855` (`33.3%` recov.); `C_5^5` defect capped at `vt_5^n` | `I_{5^k} × Z_5^{m_n}` gives `mu = O(m_n/n) -> 0` (correctly does NOT false-fire!) | `I` fails KKT on defect coords (`{1,3,4}` fill -> `Z_5`) | `S_\tau` covers `1-o(1)` of `Z_5^n`; holds slackly for `eps_n n -> \infty` | `mu_*^{\mathrm{bin}}(C_5; \varepsilon) = 0` identically (no false gap!) | **EXACT PASS** |
| 5 | **Anisotropic `Cbar_7`** (`c_2=.801938, c_3=.356896`, `vt=2.109916`) | Use `W_s(c_2,c_3)` (`B_0={0,±3}`): `diag<1`, `gain<=vt^n/|I|` (respects `W32.3`) | **`H^\perp` is exact `u_1`-tight in `Cbar_7^3`:** `Psi = 9.39281 = vt^3`, **`mu = 0.69858`**! | Threshold KKT exact for `W_s(c_2,c_3)` | `s_0/u_1` law holds with anisotropic edge weights | `mu_*^{\mathrm{bin}}(Cbar_7; 0) > 0` (`vt` cubic irrational); `W32.3` preserved | **EXACT PASS** |
| 6 | **Haemers `G_27`** (`vt=9, alpha=6, u_1=0.2`) | Non-abelian `I+T` N/A; spectral ceiling `Psi <= 9^n` holds | `V(G_27)` `u_1`-tight (`mu = 2/3`); no `mu=0` tight subset (`6 < 9`) | `6` gives exact fixed point for `s >= 0.75`; `10` at `s=0.25..0.5` (`52-A`) | `S_\tau(I_6)` law holds via $\sum P_x(0.2) = 6\cdot 3 = 18$ | `mu_*^{\mathrm{bin}}(G_27; \varepsilon) > 0` for $\varepsilon < \ln(9/7)=0.2513$ | **EXACT PASS** |
| 7 | **`CYCLE17 17-B3` `S_x^{(2m)}`** ($1-P_x(u_1)=0.44504 u_1^{2m}$) | Completely immune (does not query 1-point `P_x`) | Completely immune (global subspace `H^\perp`, not 1-pt Galois norm) | `x` has `P_x(u_1) \approx 1 > 1/2` (passes KKT; not claimed impossible!) | **Immune:** `x \notin S_{1/2}`, global Markov $\mathbb{E}_x[P_x] = e^{-\varepsilon_n n}$ unaffected | **Immune:** uses global `R_I^2 = R_I` (`rank M`) & `B_0`, not 1-pt Galois norm | **EXACT PASS** |

*(Critical `C_5` defect insight: any candidate proving $\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \ge c > 0$ on $C_7$ **must** fail on `C_5^{2k} × {0, 2}^{m_n}`, because on that family $\bar{\mu} = \Theta(m_n/n) \to 0$ genuinely!)*

---

## 3. Q3 — Move 53 Zero-Matmul `wick` Blueprint (`AST = 0`, 100% Contradiction Proof)

**`S4` Equality Verdict:** `S4-PIVOT-1` (`Q_26`) and `S4-PIVOT-2` (`S_add` chiral foliations) are retired (Move 51-A/B). Only **non-`H`-fibered, `S_add`-free** $(\mathbb{R}/3.5\mathbb{Z})^n$ substitution codes and plain `Q_H` (no `S_add`) remain open on `S4` — **defer them from Move 53 and devote 100% of Move 53 (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, pure `uint64` bitsets/popcount + `uint8 Z/256Z` + 1D stencils/radix-7 DFT, `0` matmul AST violations, `0` conic solvers) to closing the contradiction proof:**

1. **`M53-T1-A` — Re-benchmark `M-T4-1-BIN` with `H^\perp` Seeds & Stress-Test `Conjecture T1-C1`:**
   - Re-run `52-A`'s `C_7^{3..6}` staircase at `s_0 in {0.560, 0.570, 0.580, 0.590, 0.600}` **seeded with** `(H^\perp)^m`, `H^\perp × Z_7^r`, and optimal `codim = 1, 2, 3` linear subspaces + `1`-flip discrete threshold KKT descent (`T1-C`, checking `I_367+15` vs `H^\perp × Z_7^2` and hunting any binary set beating `3.278716` at `s_0 = 0.580`!).
   - Exhaustive/guided zero-matmul search over linear `u_1`-face-tight codes $L \le \mathbb{F}_7^n$ ($d_{\mathrm{Lee}_\infty}(L^\perp) = 3$, using bitset/GF(7) backtracker with zero matmul) for `n = 3..9`, `codim = 1..4` (plus `n = 10` `codim = 3` guided) to test `Conjecture T1-C1` ($\bar{\mu}_n(u_1^n; u_L) \ge 0.254749$).
   - **PASS (`T1-C1`):** `0` linear `u_1`-face-tight codes beat `0.254749` across all searched `(n, codim)` (plus exact `C_5` calibration `0.000`, `Cbar_7^3` `H^\perp = 0.69858`, `G_27` `V = 0.6667`).
   - **KILL (`T1-C1`):** ANY single linear `u_1`-face-tight $L \le \mathbb{F}_7^n$ with $\bar{\mu}_n(u_1^n; u_L) < 0.254749 - 10^{-9}$ (and record its `Psi(L; 0.580^n)^{1/n}` — if it beats `3.27872` and climbs toward `3.31767`, that maps the exact binary `u_1`-face boundary!).

2. **`M53-T1-B` — Random-Set Null for `52-B` `I + {0,1}^n` & Non-Product `T_even / T_odd / H^\perp`-Shift Falsifier:**
   - Compare `I_n + {0,1}^n` (`n = 3..8`, `u_1` and `0.580^{n//2}`) directly against matched-size random sets (`100` draws) and constant-$r$ flat-spectrum null (`diag + (1 - diag) e^{-eps_n n}`), reporting `damp_ratio = (1/gain - r_n)/(1 - r_n)` (verifying `T1-A`'s `0.135–0.289`).
   - Evaluate non-product **`T_even`, `T_odd` (`Proposition T1-A2`)** and **`T_H = {t in {0,1}^n : t_1+t_2+t_3 even}`** at **odd** $k \in \{1, 3, 5, 7\}$ and `s_0 in {0.580, 0.600, 0.650, 1.000}` on `C_5^2 I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`, `C_5^{3,5}` defects, and `C_7^{3..8}`.
   - **PASS (`T1-A2` alive):** `max_gain <= 1.000000` on all 3 exact `C_5` controls AND on `C_7^{5,7}` at `s_0 = 0.580`, odd `k`, `T_even`/`T_odd` strictly beats `T_all` AND beats `1.0` with **increasing** `ln(gain)/n` from `n=5 -> 7` (or `daneg` flips sign vs `doth`!).
   - **KILL (`T1-A2` & `I+T` as standalone engine):** `T_even`/`T_odd` `gain <= T_all` or `gain < 1.0` at `s_0 = 0.580`, `k = n` (`n = 5, 7`), AND `I_n + {0,1}^n` fails to beat matched random-set `eps_n`-recovery rate on `C_7^{6..8}` (retiring bare `I+T` as a standalone proof mechanism!).

3. **`M53-T1-C` — Threshold KKT (`T1-C`), `P_x(u_1)` / `S_\tau(I)` (`T1-D`), & Exact `R_I` `B_0 × C_1` Spectrum (`T1-E`) on `C_7^{3..8}`:**
   - Compute exact `P_x(u_1)` histograms, `frac(P_x <= 0.5)`, `frac(P_x < 1)`, exact `S_{0.5}(I)` size vs Markov floor `1 - 2 e^{-\varepsilon_n n}`, and exact discrete threshold KKT violation of `I_n` at `s_0 = 0.580` across `C_7^{3..8}` (plus `C_5^2, KF_chiral, I_3^{ch}(f), C_5^{3,5}` defects, `Cbar_7^{2,3}`, `G_27`).
   - Run 1-flip discrete threshold KKT descent $\Phi_{\mathbf{s}}(J) = \{x : (W_{\mathbf{s}}\mathbf{1}_J)(x) \le \tau(J)\}$ starting from `I_n` at `s_0 = 0.570, 0.580, 0.600` (testing whether `I_n` escapes into a high-`mu` fluid or stalls in a `O(1)`-halo like `I_367 + 15`).
   - **PASS (`T1-C/D` active signal):** All 3 `C_5` controls give `S_{0.5} = \emptyset` and fixed-point `Phi(I) = I`; on `C_7^{5..8}`, threshold descent from `I_n` at `s_0 = 0.580` escapes `I_n` to `mu >= 0.20` with `Psi > Psi(H^\perp × Z_7^r)` (revealing non-linear `u_1`-face binary structures below `mu = 0.254749`!).
   - **KILL (local descent / `S_\tau` route):** Descent stalls at `I_n + O(1)`-halo with `Psi < (H^\perp)^{n/3}` while `|(I_n + t) \cap S_{0.5}(I_n)| / |I_n| -> 1` (confirming `T1-D.3` slack cleanly).

---

## 4. Exact Weak Points for Chair `A1` to Attack

1. **Non-linear `u_1`-face binary minimizers beating `H^\perp` (`0.254749`):** `T1-C1` only checked *linear* subspaces `L <= F_7^n` (`codim = 1, 2` sampled). Does a **nonlinear** `u_1`-face-tight binary set $J \subseteq \mathbb{Z}_7^n$ (analogous to `KF_chiral` / `I_3^{ch}(f)`, e.g., fiber-twisted `H^\perp` in `C_7^4..6`) achieve $\bar{\mu}(u_1) < 0.254749$ or $\Psi(J; 0.580^n)^{1/n} > 3.27872$?
2. **`H^\perp` `s_0`-vs-`I_n` quantifier gap:** Check whether `A1` spots any way to upgrade `Theta^{bin}(0.580) >= 3.27872` into an *upper* bound on `Theta(C_7)` without assuming `Theta(C_7) < 3.27872`; if not, keep that gap flagged hard.
3. **`T_even` / `T_odd` real-space intra-cube penalty:** Verify live on `C_7^{3,5,7}` whether `T_even`/`T_odd`'s `19.1957^k` `±3` Fourier boost survives the intra-cube edge cost in real space at odd `k` and `s_0 = 0.580, 0.600, 1.000`, or dies strictly below `T_all`.
4. **Linear `codim = 2, 3` check on `C_7^{5..9}`:** Attack `Conjecture T1-C1` immediately with a fast zero-matmul GF(7) subspace search (`d_{Lee_\infty}(L^\perp) = 3`) — especially `n = 5, 7, 8, 9`, `codim = 3` (where `n=6, codim=2` only sampled `5000/7^8`).
5. **`M-T4-1a-BIN` `52-A` discrepancy:** Verify our exact `H^\perp` values (`3.278716` at `0.580^3`, `3.26347` on `C_7^5`, `3.27872` on `C_7^6`) independently against `m52a_out.json` and check `C_7^4` (`H^\perp × Z_7: 3.26918 > 3.25730`). Note `52-A` remains valid as a *valid lower bound* on `Psi_n^{bin}` and valid `M-T4-1a-BIN` inequality check, **not** an exact global argmin.
6. **`I + {0, 1}^n` random-null check:** Verify live on `C_7^{3..8}` whether `I_n + {0,1}^n` beats a matched-size random set on `damp_ratio` at `s = u_1` — if random sets beat `I_n` (recovering `~100%` vs `74%–86%`), confirm our verdict that bare `I + {0,1}^n` is flat-spectrum damping.

---

## 5. Hygiene Verification
- Only `memos/01_T1_conv13_algebraic_bin_t41.md` created; zero other files modified.
- All inline Python checks ran single-threaded (`CUDA_VISIBLE_DEVICES=""`, `-B`, zero matmul), leaving zero scripts, binaries, or `scratch/` artifacts.
