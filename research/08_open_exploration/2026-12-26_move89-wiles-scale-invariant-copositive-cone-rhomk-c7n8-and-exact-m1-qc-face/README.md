# Move 89 — Wiles Contradiction Track M: Exact $\mathbb{Q}(c)$ Exceptional Copositive Face of $M_1(2+2u_1)$ & Scale-Invariant Cone Norm $\rho_{m,k}(C_7)^{1/k}$ Through $C_7^8$ (`5.76M`)

- **Date:** 2026-12-26
- **Status:** `CLOSED — OVERALL: PASS 5/5` (`AST: 3 files, 17,253 nodes, 0 violations`, `wick` 32c CPU, `WICK_CLEAN`)
- **Proof Note:** [`PROOF_NOTE_M89.md`](PROOF_NOTE_M89.md)
- **Broken Assumption (vs. `Bucket 10` Schrijver, `Bucket 38` self-power dichotomy, & Move 88):**
  - Move 88's $L_k(d)$ penalized non-uniform marginals ($S_{\mathrm{marg}} \ge 0$). Move 89 switches to the scale-invariant copositive threshold $\rho_{m,k}(C_7) := \max_{P \ge 0} \frac{\langle J_{7^k}, P^\top K(u_1)^{\otimes m} P \rangle}{\langle K(1)^{\otimes k}, P^\top K(u_1)^{\otimes m} P \rangle}$, which is monotone in $m$, Fekete-supermultiplicative on $(m, m)$ giving $\Theta(C_7) \le \sqrt{\vartheta_7 \cdot \rho_{\mathrm{half}}(C_7)}$, and strictly escapes $\mathrm{PSD} + \mathrm{NN}$ (`Bucket 10`).

## Key Results

1. **`Thm 89-1a` (exact zero-float $\mathbb{Q}(c)$ / $\mathbb{Q}(\sqrt{5})$):**
   - For $\lambda^* = 2 + 2u_1 = 1 + 7/\vartheta_7 = 3.1099162642$, `wave13` satisfies exact KKT (`13/13 == 0`, `2/2` off-support zero sites `(1,3),(2,4) == 0`, `34/34 > 0`).
   - Exact pivoted $\mathbb{Q}(c)$ `LDL^T`: $M_1(\lambda^*)|_{S_{13}}$ has **`11` pos + `2` exact zero pivots**; $M_1(\lambda^*)|_{S_{15}}$ has **`11` pos + `4` exact zero pivots** (`0` neg, `0` residual) $\implies$ PSD flat face!
   - Exact separation from $\mathrm{PSD}_{49} + \mathrm{NN}_{49}$: $\langle M_1(\lambda^*), H_\vartheta \otimes H_\vartheta \rangle = -0.006069 < 0$ (certified `hi < 0`).
   - `C_5` contrast in $\mathbb{Q}(\sqrt{5})$: $2 + 2u_1(C_5) > \sqrt{5}$, yet $\rho_{1,1}(C_5) = \sqrt{5}$ identically via $I_5$.
2. **`Thm 89-1b` (`d = 2` adversarial audit):** **`0/200` breaches** above $2 + 2u_1 + 10^{-10}$ (`max_rho = 3.109916264175`).
3. **`Thm 89-2a/2b` (`wick` 32c CPU, `107.727s`, `WICK_CLEAN`, `max_gram_id_err = 6.79e-14`):**
   - **`k = 1` (`m = 0..7`):** `3.000000 → 3.109916 → 3.157345 → 3.191201 → 3.191561 → 3.191881 → 3.191928 → 3.191938` (`u7_lift`, `L_edge = 0.005467`, `frob = 0.005154`, `S_marg = +0.043585`, gap to $\vartheta_7$ = `0.125729`).
   - **`k = 2` (`m = 0..6`):** `3.162278 → 3.165293 → 3.193704 → 3.200628 → 3.200633 → 3.200633 → 3.200633` (gap to $\vartheta_7$ = `0.117034`).
   - **Proportional $\theta = 1/2$ (`(1,1)..(4,4)`, `5.76M`):** `rho^{1/m} = [3.109916, 3.193704, 3.222612, 3.244786]` (`I_{12143}` hits `rho_{4,4} = 110.8522`, **`+10.6%`** over $I_{12143}/\vartheta_7^4$), implied bound $\sqrt{\vartheta_7 \rho_{m,m}^{1/m}} = [3.2121, 3.2551, 3.2698, 3.2810]$ (`gap to vt_7 = 0.072881` on $\rho^{1/4}$).

## Files & Verification

- [`m89a_exact_qc_m1_exceptional_copositive_face_and_d1_4_rho.py`](m89a_exact_qc_m1_exceptional_copositive_face_and_d1_4_rho.py) → [`m89a_out.json`](m89a_out.json)
- [`m89b_rhomk_c7n8_k1_k2_and_theta_half.py`](m89b_rhomk_c7n8_k1_k2_and_theta_half.py) → [`m89b_out.json`](m89b_out.json)
- [`checks/verify_move89.py`](checks/verify_move89.py): **`OVERALL: PASS 5/5`** (`strict = 4.26e-14`, `noncvx_root = 1.30e-02`, `m1 = -9.8e-6`, `m2 = -3.6e-9`, `s2 = -6.0e-2`, `sh = -5.3e-1`, `gerr = 6.8e-14`, `tpl_err = 6.6e-15`).
