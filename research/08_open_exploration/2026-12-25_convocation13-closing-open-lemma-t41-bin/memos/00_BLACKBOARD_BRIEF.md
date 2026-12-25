# Convocation 13 — Shared Blackboard Brief: Closing `Open Lemma T4-1-BIN`

_Campaign:_ `research/08_open_exploration/2026-12-25_convocation13-closing-open-lemma-t41-bin/`  
_Date:_ 2026-12-25 · _Anchor:_ `origin/main` `65c6a1a9b` (post-Move 52) · _Protocol:_ 3-round, 6-chair adversarial board (`T1, T2, T3, T4` -> `A1` with live zero-matmul probes -> `A2` reconciled blueprint)

---

## 1. Verified Post-Move-52 Ground-Truth Corridor (Unchanged — Both `<` and `=` Remain Open)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`)
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited)
- **Lovász theta upper bound:** `3.3176672073940954` (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `c_2 = 0.8019377358048383`, `c_3 = 0.35689586789220956`, `u_1 = 0.554958132`, log-gap `0.0178903522`)
- **Exact obstruction matrix count:** `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51` (`docs/OBSTRUCTION_MATRIX.json`) — **never cite "51 closed"**.
- **Verified classical `alpha(C_7^d)`:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753`
- **Verified quotients:** `Q_H` (`49v`, `vt = 5.216755`, `alpha(Q_H^2) = 21`, **one-way**: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); `Q_H^+` (`32`-reg, `alpha = 4, vt = vt' = 5.216755`, `(Q_H^+)^2 in [17, 20]`, `Q_H^+ × C_7^2 = 43`, `Q_H^3 >= 84`); `H_8 <= H_9 <= H_12b <= H_12 <= C_7` (`3.301694, 3.313539, 3.314723`).

---

## 2. Verified Post-Move-52 Backbone & Exact Mathematical Bottleneck

Primary reference: [`PROOF_NOTE_BIN_T41.md`](../../2026-12-25_move52-binary-staircase-inflation-and-c7cube-p0loc/PROOF_NOTE_BIN_T41.md) (Move 52, `65c6a1a9b`, `22/22 PASS`, `AST=0`, `WICK_CLEAN`).

### 2.1 **PROVED** — `M-T4-1a-BIN` Binary-Subset Multi-Affine Staircase (Move 52, Thm 1)
Restricting the 4-line kink-safe `M-T4-1a` staircase from the continuous simplex $\Delta(V^n)$ to nonempty **binary subsets** $\mathcal{U}(V^n) := \{u_J : \emptyset \neq J \subseteq V^n\}$:
$$M_n^{\mathrm{bin}}(\mathbf{s}) := \min_{\emptyset \neq J \subseteq V^n} \frac{\mathbf{1}_J^\top \bigotimes_{i=1}^n W_{s_i}\,\mathbf{1}_J}{|J|^2}, \qquad \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) := \sup_{J^* \in \operatorname{Argmin} M_n^{\mathrm{bin}}(\gamma_k(s_0))} \frac{1}{k}\sum_{j=1}^k \mu_j(\gamma_k(s_0); u_{J^*}).$$
Here $\gamma_k(s_0) := (s_0^k, u_1^{n-k})$ for $k = 1, \dots, n$. Because $f_k(t) = \min_{J\neq\emptyset}(A_J + B_J t)$ is concave and strictly positive, the 4-line telescoping proof yields unconditionally:
$$\ln \vartheta(C_7) - \frac{1}{n}\ln \alpha(C_7^{\boxtimes n}) \;\ge\; \frac{1}{n}\sum_{k=1}^n \Bigl[-\ln\!\bigl(1 - (1 - u_1/s_0)\,\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0)\bigr)\Bigr] \;\ge\; \left(1 - \frac{u_1}{s_0}\right)\frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0).$$
- Verified `35/35 ineq_ok`, `0` monotonicity violations, `16/16` independent `J*` witness checks, `5/5` calibrations exact (`Psi == vt_5^n`, `bar_mu == 0` on `C_5^2`, `p = 1 KF_chiral`, `p = 1 I_3^{ch}(f)`).
- **Breaks Move 51-C's `p_2^*` continuous fluid mask:** `C_7^2(0.580)` drops from continuous `3.29216 >> C23` to binary **`3.24702 < C23`** (`|J*| = 26, mu = 0.3864`).
- **Observed boundary transition at `s_0 = 0.580`:** For `C_7^5` (`I_367`), `s = 0.575` sits in the expanded binary fluid (`|J| = 777, mu = 0.2126`), `s = 0.580` jumps to `I_367 + 15` (`|J| = 382, mu = 0.0204`) at `k = 5`, **yet** attaching just two `$u_1$`-coordinates (`k = 3, n - k = 2` on `C_7^5`; `k = 4, n - k = 2` on `C_7^6`) pulls `J*` back into the high-activity binary fluid (`mu = 0.3418–0.3530`, **`B_half = 0.1434 / 0.1445`**).
- **`kappa_bin`:** `C_7^{2..6}` give `[1.981, 1.927, 1.568, 5.225, 3.268]` vs `C_5^{3,5}` defects `[3.548, 3.673]`.

### 2.2 **PROVED** — `I + T` Multi-Shift Binary Inflation (Move 52, Thm 2)
For **every** independent set $I \subseteq C_q^{\boxtimes n}$ and **every** nonempty $T \subseteq \{0, 1\}^n$:
1. `{I + t : t in T}` are pairwise disjoint, so **`|I + T| = |I| · |T|`**.
2. For product $T = \prod_{j=1}^n T_j$ ($T_j \in \{\{0\}, \{0, 1\}\}$):
   $$\frac{(\mathbf{1}_{I+T})^\top W_{\mathbf{s}} \mathbf{1}_{I+T}}{|I + T|^2} = \frac{1}{N |I|^2} \sum_{\xi \in \mathbb{Z}_q^n} \left(\prod_{j=1}^n \lambda_{s_j}(\xi_j)\, d_{T_j}(\xi_j)\right) |\widehat{\mathbf{1}_I}(\xi)|^2,$$
   where $d_{\{0\}}(\xi) = 1$ and $d_{\{0,1\}}(\xi) = \frac{1 + \cos(2\pi \xi / q)}{2}$.
- Exact `C_5` controls (`I_5`, true `p = 1 KF_chiral`, true `p = 1 I_3^{ch}(f)`): **`max_gain = 1.000000`** identically across all `(s_0, k, T)`.
- On `C_7^{1..8}` at `s = u_1` with `T_all = {0, 1}^n`: `gain = 1.0390 -> 1.0565 -> 1.0735 -> 1.0925 -> 1.0813 -> 1.1567 -> 1.1443 -> 1.1610`, recovering **`74%–86%` of `eps_n`** across `C_7^{3..8}` (vs `33%` on `C_5^5` defects).
- Exact radix-7 DFT split at `s_0 = 0.580^{n//2}` (`T_right`): negative-sign mixed modes (`doth`) dominate active negative modes (`daneg`) by **`3×–5×`** (`C_7^7: dB0 = -2.30e-6, daneg = +8.85e-6, doth = -2.69e-5`).

### 2.3 **THE EXACT MATHEMATICAL BOTTLENECK TO CLOSE**
At $s = u_1$, the Lovász spectral ceiling $\Psi(J; u_1) \le \vartheta_7^n$ holds for **every** $J \subseteq V^n$ (because $W_{u_1} \succeq \vartheta_7^{-1} \mathbf{1}\mathbf{1}^\top$!). Therefore, `I + T` evaluated at $s = u_1$ can beat $|I_n|$ by **at most** $\vartheta_7^n / |I_n| = e^{\varepsilon_n n}$, which vanishes in exponential rate under the contradiction hypothesis $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$, $\varepsilon_n \to 0$!

**Consequence:** `I + T` at $s = u_1$ alone **cannot** close `Open Lemma T4-1-BIN`. To prove **`Open Lemma T4-1-BIN`**:
$$\liminf_{n \to \infty} \frac{1}{n}\sum_{k=\lceil \theta_0 n\rceil}^{n} \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \ge c > 0 \quad (\text{some fixed } s_0 \in (u_1, 0.58],\; \theta_0 \in (0, 1)),$$
a proof **MUST** exploit **binary integrality $J \in \{0, 1\}^{7^n}$ at strictly $s_0 > u_1$** (e.g., showing that any near-$\vartheta$ binary subset $J_n$ with $\bar{\mu}^{\mathrm{bin}}(J_n; \gamma_k(s_0)) \to 0$ hits an impossible multi-vertex packing / hole-intersection / Fourier-support / non-product shift inflation contradiction), **OR** replace `Open Lemma T4-1-BIN` with a strictly stronger all-$n$ mechanism.

*(Note: Move 51-C also proved exact KKT for `W6_B3 S87`: `S87 ⊗ S87 = 0.0008087193`, `C_1 = +0.395918, C_1^{opt} = +0.462439, Phi_3 = +2.033425`, fluid-to-code crossover at `s_0 ~ 0.620`, `k = 1` `(s_0, u_1^{n-1})` saturation at `O(1)`, and outside-invasion separation `C_5/KF_ch/I_3^ch = 0.0000` vs `C_7^{1..8} = 0.633–0.746`.)*

---

## 3. Explicitly Sealed / Retired List (**FORBIDDEN TO RESURRECT**)

1. **1-point Galois norm (`T1-C3-U` / `Bucket 50` / `CYCLE17 17-B3`):** **KILLED** by explicit closed-form period-2 $P_3^{\boxtimes 2m}$ subcube packing $S_x^{(2m)}$ giving $1 - P_x(u_1) = 0.44504 \cdot 0.55496^{2m}$ and $P_x(A_2)^{1/(2m)} \to 2.2470 < \mu_3 = 2.6039$. (Move 51-C's Galois impossibility $\sum c_a u_1^a \neq 1$ since $\sigma_2(u_1) = 2.246980 > 1$ is only exact 1-point equality, NOT an all-$n$ lower bound!)
2. **Fixed-level `P_0`-loc binary `m_n^{qc}(s)` / `B49` / `S29-A1.5` `d -> d+1` scaling:** **KILLED** in Move 52-C (`B_3` `C_7^3 hz = 35.126 < core 35.550`, **still dilutes `d = 2 -> 3`**: `r_{2->3} = 0.8861@0.56, 0.6501@0.58, 0.5995@0.60, 0.5602@1.0 < 1.0`). Do **NOT** pitch `m_4^{qc}`!
3. **`S4-PIVOT-1` (`Q_26` rotating lines) & `S4-PIVOT-2` (`p = 1` nonlinear chiral `S_add` foliations):** **KILLED** in Move 51-A/B (`rot` 28-IS `JSR = 0.0`; `Q_F` `|E| 637 -> 490`, `sadd 147 -> 0`, **but** `alpha 4 -> 3`, `Q_F^2 21 -> 10`, `Q_F × C_7^2 48 -> 33`; `S_add`-penalized ILS `105/325/959` vs `105/326/953`).
4. **Also sealed:** Naive `W_B0_frac -> 0` (Conv 12), `M-T4-2 >= 80% w_2/n` (Conv 12), `49B W(y)/U^3`, `T4-KILL-1` (`Phi_Sh`/`psi_n`/`T2-1`/`M-T3-1`), `k = 1` `O(1)` saturation (`51-C`), `RLT-3 A2` (`41B`), `Track M` (`42B`), `Cay(S_7)` shift universality (`41C`), `IDel` (`Bucket 51`, `M14/M19/M21/M23/M24`), `H_9^4/H_12^3` polish (Conv 11), `B16/B38/B39` PSD/positive-map/submodular-rank cones.

---

## 4. Three Mandatory Council Questions

- **Q1 (Closing `Open Lemma T4-1-BIN`):** Given `M-T4-1a-BIN`, Theorem 2 (`I + T`), and the $s = u_1$ ceiling $\Psi(J; u_1) \le \vartheta_7^n$, what **exact, non-circular** mathematical lemma proves $\liminf_n \frac{1}{n}\sum_{k=\lceil \theta_0 n\rceil}^n \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \ge c > 0$ (or directly contradicts $|I_n| = \vartheta_7^n e^{-o(n)}$) for **all** $n$, without resurrecting 1-point Galois norm (`17-B3`) or any item in §3?
- **Q2 (Adversarial Counter-Model & 7-Target Calibration):** Can a non-periodic binary family $I_n$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) simultaneously defeat `I + T` and drive $\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \to 0$ on a.e. $k/n \in (0, 1)$? Every candidate lemma **MUST** state its exact behavior on ALL 6 calibration targets **PLUS** `CYCLE17 17-B3`'s subcube packing:
  1. `C_5^2 I_5`
  2. true `p = 1` `KF_chiral` (`assert len(periods) == 1`)
  3. true `p = 1` `I_3^{ch}(f)` (`assert len(periods) == 1`)
  4. `C_5^{2k} × {0, 2}^{m_n}` defect family
  5. anisotropic `Cbar_7` (`c_2 = 0.801938, c_3 = 0.356896`)
  6. Haemers `G_27` (`vt = 9.0, alpha = 6`)
  7. `CYCLE17 17-B3` period-2 $P_3^{\boxtimes 2m}$ subcube packing $S_x^{(2m)}$
- **Q3 (Executable Zero-Matmul Move 53–54 Blueprint):** Design the sharpest, strictly zero-matmul (`AST = 0`, `wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `uint64` bitsets/popcount + `uint8 Z/256Z` + 1D stencils/radix-7 DFT) Move 53 falsifier / proof-verifier with crisp binary `PASS` / `KILL` criteria. Explicitly state whether ANY genuinely non-retired `S4` equality direction remains after Move 51-A/B; otherwise devote 100% of Move 53 to closing the contradiction proof.

---

## 5. Mandatory Discipline Rules for Every Chair

1. **Prior-art check FIRST:** Every Round-1 chair (`T1`–`T4`) MUST run **both** `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py` and `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py` using both candidate phrasings AND underlying mathematical primitives before pitching any idea. State explicitly in one sentence *which closed bucket and hidden assumption* each proposal breaks.
2. **Scope isolation:** Edit **ONLY** your assigned file in `$C13/memos/` (and `A1` also writes `$C13/checks/a1_conv13_probes.py` + `.json`). Do **NOT** touch `ShannonC7/`, `papers/`, `RESULTS.md`, `memory/`, `PLAN.md`, `research/campaigns.json`, or any other campaign folder.
3. **Zero-matmul AST law (`0` violations):** No `@`/`MatMult`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig*`, `dgemm`/`sgemm`/`cblas_`/`lapack`/`blas` in any Python code or embedded C99 string.
4. **Honesty & zero quit talk:** Label proved theorems vs conjectures vs open sub-lemmas explicitly. Never suggest stopping, pausing, or giving up on $\Theta(C_7)$.
