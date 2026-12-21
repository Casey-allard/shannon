# `r2_p3_w07` — Exact $H_0$-Reduced 3-Point Terwilliger SDP on $P_4(\vartheta)$ ($C_7^{\boxtimes 4}$)

**Verdict (finite-$d$, $d=4$ only — NOT an all-$d$ $\Theta(C_7)$ bound):** **YES — $\Phi_4(\vartheta)$ drops strictly below `1.000000`**, breaking Bucket 25/26's degree-2 LP wall (`1.000000` at $d=4$):

- **`M0 + M1` (no clique localizer):** certified $\Phi_4(\vartheta) \le \mathbf{0.99028562 < 1}$ (margin `0.009714`, `38.6×` residual penalty `2.517e-4`).
- **`M0 + M1 + MQ` (with $B_4$-invariant clique localizer $M^{(Q)}$):** certified $\Phi_4(\vartheta) \le \mathbf{0.94324009 < 1}$ (margin `0.056760`, `368×` residual penalty `1.544e-4`) and certified $\min E_{\text{edge}} \ge \mathbf{0.04162185 > 0}$ (`72×` residual penalty `5.796e-4`).
- **Tight $C_5$ controls (`CLARABEL`):** $\Phi_2(\sqrt{5}) = \mathbf{1.00000000}$ (`Solved`, `gap=5.74e-10`) and $\Phi_4(\sqrt{5}) = \mathbf{1.00000000}$ (`AlmostSolved`, `gap=1.56e-9`, `min_dual_eig=+1.77e-11`, `eq=3.40e-12`).

---

## 1. Exact Symmetry Reduction (`Aut(C_7^d) × S_3` on $Z = \{0\} \cup (\mathbb{Z}_7^d \setminus B_0)$)

Because every $x \in P_d(\rho)$ has $\hat{x}(\chi) = 0$ for all $\chi \in B_0 \setminus \{0\}$ ($B_0 = \{0,\pm 1,\pm 2\}^d$), the 3-point Fourier tensor $T_{\text{hat}}(\chi_1,\chi_2,\chi_3) = \frac{1}{n^2}\mathbb{E}[\hat{x}(\chi_1)\hat{x}(\chi_2)\hat{x}(\chi_3)]$ ($\chi_1+\chi_2+\chi_3=0$) vanishes whenever any $\chi_j \in B_0 \setminus \{0\}$, is $S_3$- and $B_d$-invariant (hence strictly real), and satisfies:
- $(F M^{(0)} F^\dagger)_{\chi,\chi'} = T_{\text{hat}}(\chi - \chi', -\chi, \chi') \succeq 0$, with DC/diagonal entries fixed to $c\lambda_\chi$ ($c = (\rho/7)^d$, $\lambda_0 = 7^d c^2$).
- $M^{(1)} = X - M^{(0)} \succeq 0$, where $X$ is diagonal in the Fourier basis with entries $\lambda_\chi$.
- Shifted $2^d$-clique localizer $\tilde{M}^{(Q)} = D F M^{(Q)} F^\dagger D^\dagger$ ($D_{\chi,\chi} = e^{+i\pi\bar{\chi}\cdot\mathbf{1}/7}$, $\bar{\chi}_j \in \{-3,\dots,3\}$):
  $$\big(\tilde{M}^{(Q)}\big)_{\chi,\chi'} = \delta_{\chi,\chi'}\lambda_\chi - \Big(\prod_{j=1}^d 2\cos\tfrac{\pi(\bar{\chi}_j-\bar{\chi}'_j)}{7}\Big) T_{\text{hat}}(\chi-\chi', -\chi, \chi') \succeq 0,$$
  which is **100% real and $B_d$-invariant**, sharing the exact same Schur–Weyl blocks.

For **$C_7^{\boxtimes 4}$ ($7^4 = 2401$, $|B_4| = 384$, $|Z| = 1777$):**
- Variables: `35` $a$-orbits + `20` nonzero $\lambda_z$-orbits + `1,295` non-DC $S_3 \times B_4$ zero-sum triple orbits = **`1,350` total scalar variables**.
- Blocks: **`19` Schur–Weyl blocks**, max size **`44 × 44`** (down from `60` raw), sum of sizes **`368`** (down from `507`), `svec_nnz = 80,199` per matrix copy (`36` PSD cones for `M0+M1`; `54` PSD cones for `M0+M1+MQ`).

---

## 2. Verification & Exact Results

### A. Proved / Exact Brute-Force Identity Check (`clarabel_controls.json`)
Verified block eigenvalues of $M^{(0)}, M^{(1)}, \tilde{M}^{(Q)}$ identically against brute-force $q^d \times q^d$ matrices on random feasible $x \in P_d(\rho)$:
- `C_5^1`: max diff `(1.11e-16, 7.37e-17, 2.78e-17)`
- `C_7^1`: max diff `(2.22e-16, 1.11e-16, 2.78e-17)`
- `C_5^2`: max diff `(2.78e-17, 2.22e-16, 5.55e-17)`
- `C_7^2`: max diff `(1.05e-17, 8.91e-17, 5.55e-17)`

### B. Direct `CLARABEL` (`PSDTriangleConeT`, `faer`) — Controls & `C_7` Progression (`d=1..3`)

| Case | `M0+M1` ($\max\Phi_d$) | `M0+M1+MQ` ($\max\Phi_d$) | `M0+M1+MQ` ($\min E_{\text{edge}}$) | Status / `duality_gap` / `min_dual_eig` / `eq` |
|---|---:|---:|---:|---|
| $C_5^2$ ($\sqrt{5}^2=5$) | `1.00000000` | `1.00000000` | `0.000000` | `Solved` / `5.74e-10` / `+3.44e-11` / `1.82e-10` |
| $C_5^3$ ($\sqrt{5}^3\notin\mathbb{Z}$) | `0.98466537` | `0.96165262` | `0.023088` | `Solved` / `6.04e-11` / `+4.65e-12` / `2.22e-16` |
| $C_5^4$ ($\sqrt{5}^4=25$) | `1.00000003` | `1.00000000` | `0.000000` | `AlmostSolved` / `1.56e-09` / `+1.77e-11` / `3.40e-12` |
| $C_7^1$ | `0.50604079` | `0.50286305` | `0.44790492` | `Solved` / `9.88e-11` / `+5.93e-12` / `2.22e-16` |
| $C_7^2$ | `0.66277439` | `0.59505480` | `0.33625211` | `Solved` / `4.91e-10` / `+8.58e-12` / `4.44e-16` |
| $C_7^3$ | `0.92997123` | `0.79483228` | `0.15918950` | `Solved` / `4.57e-11` / `+2.10e-13` / `2.74e-16` |
| $C_7^3$ (+76 RLT-3 cuts) | — | **`0.71004361`** | **`0.22622174`** | `Solved` / `1.13e-10` / `+5.72e-13` / `4.44e-16` |

### C. Full 19-Block $C_7^{\boxtimes 4}$ on $P_4(\vartheta)$ — Solver Disclosure & Projected Weak-Duality Bounds (`certified_dual_d4.json`)

**Solver disclosure (why `SCS` + projected weak duality was used at `d=4`):**
Direct `CLARABEL` (`PSDTriangleConeT`, `faer`) scales as $O(r^6)$ in the dense Nesterov–Todd scaling blocks (`max r = 44`, `sdim = 990`, `36–54` dense PSD cones, `nnz = 162k–242k`). On this shared-CPU host (~17–20% core share), `CLARABEL` exceeded `140s` on `iter 0` for full 19-block `M0+M1` (and measured `113.8 s/it` even for `max_blk <= 30`, vs `3.70 s/it` for 2 blocks `[21, 40]` and `4.30 s/it` for `max_blk <= 21`). We do **not** trust raw `SCS` status; instead, `certify_d4_dual.py` takes the `SCS` dual vector, **explicitly projects** every multiplier into $K^*$ ($\lambda \ge 0$, symmetric eigendecomposition `eigh` clipping $\lambda_{\min}(Y_k) \ge 0$), computes the exact stationarity residual $r = A^T z_{\text{proj}} + q$, and adds the exact elementary box penalty valid for **every** $x \in P_d(\rho)$ ($a_o \in [0, c]$, $\lambda_z \in [0, \lambda_0]$, $T_{\text{hat}} \in [-c\lambda_0, +c\lambda_0]$ since $|\hat{x}(\chi)| \le \sum x = \rho^d$).

Self-check on `C_7^3` (vs exact `CLARABEL`):
- `Phi_3`: certified `<= 0.79483237` (vs `CLARABEL` `0.79483228`, penalty `9.33e-8`).
- `min E_edge`: certified `>= 0.15918949` (vs `CLARABEL` `0.15918950`, penalty `6.08e-9`).

Full 19-block **`C_7^4` ($P_4(\vartheta)$, `c=0.0504590559`, `lam0=6.1132252888`, `c*lam0=0.3084675766`)**:

| Relaxation | Objective | Unpen. Primal | Unpen. Dual | Residual Penalty | **Certified Bound** | `raw_deig` / `proj_deig` |
|---|---|---:|---:|---:|---:|---|
| `M0 + M1` (36 cones) | `max Phi_4` | `0.99005076` | `0.99003390` | `2.517e-4` | **`<= 0.99028562`** | `-1.44e-14` / `-9.63e-15` |
| `M0 + M1 + MQ` (54 cones) | `max Phi_4` | `0.94310157` | `0.94308571` | `1.544e-4` | **`<= 0.94324009`** | `-8.13e-15` / `-3.93e-15` |
| `M0 + M1 + MQ` (54 cones) | `min E_edge` | `0.04200967` | `0.04220142` | `5.796e-4` | **`>= 0.04162185`** | `-7.50e-15` / `-5.01e-15` |

Adding `+1e-13 * I` to every projected dual PSD block removes the float roundoff (`proj_deig ~ -1e-14`) at a cost `< 1e-10`, negligible compared to `margin = 0.056760` (`M0+M1+MQ`) and `0.009714` (`M0+M1`).

### D. Numerical Block Ablations (`SCS`, `eps=1e-5`, non-certified diagnostic)
- `max_blk <= 21` (10 blocks): `1.000000`
- `max_blk <= 30` (16 blocks): `0.999974` (`~1.000`)
- Even parity only (`k in {0,2,4}`, 12 blocks, max `42`): `1.000000`
- `drop 44` / `drop 42` / `drop 40`: `0.972259` / `0.974375` / `0.979181`
- `top5` (`k0_(4), k0_(3,1), k1_(1)(3), k2_(2)(2), k1_(1)(2,1)`): `0.973099` (`M1` dual weight is `0` in top-8; `M0` + `MQ` dominate).
- Note on RLT-3 cuts on $C_7^4$: Round 0 found `67` violated RLT-3 constraints (`min_t = -3.09e-4`, `max_clq_minus_a = +5.90e-4`, ~1.2% of `c`), so adding RLT-3 cuts will push $\Phi_4(\vartheta)$ even further below `0.943240`.

---

## 3. Honest Classification & Caveats
- **Status:** `numerical` (floating-point `CLARABEL` for `d=1..3` / `C_5^2..4`, and floating-point projected weak duality over `SCS` duals for full 19-block `C_7^4`; **not** exact rational `Fraction` arithmetic or Lean 4).
- **Not a candidate (`is_candidate: false`, `gate_passed: false`):** Finite-$d$ ($d=4$) only. Consistent with Bucket 27, fixed-level $k=3$ Terwilliger bounds shrink rapidly toward `1` with $d$: `1 - Phi_d (M0+M1+MQ)` drops `0.4971 → 0.4049 → 0.2052 → 0.0568` across `d = 1, 2, 3, 4`.
- **No protected paths touched;** temporary `_cache_c7_d4.pkl` and `__pycache__` deleted.

## 4. Files
- `script.py` — direct `CLARABEL` (`PSDTriangleConeT`) $H_0$-reduced 3-point Terwilliger SDP solver + RLT-3 cutting-plane generator.
- `proto_terwilliger.py` — `cvxpy` prototype with brute-force $q^d \times q^d$ matrix verifier.
- `clarabel_controls_and_verify.py` / `clarabel_controls.json` — brute-force checks + exact `CLARABEL` receipts for `C_5^2..4` and `C_7^1..3`.
- `scs_preview_d4.py` — full 19-block `SCS` (`svec_lower` permuted) preview and block-ablation helper.
- `certify_d4_dual.py` / `certified_dual_d4.json` — solver-independent projected weak-duality certifier and output for `C_7^3` self-check + full 19-block `C_7^4`.
- `output.json` — combined summary JSON.
- `submission.json` — Round-2 submission record.
