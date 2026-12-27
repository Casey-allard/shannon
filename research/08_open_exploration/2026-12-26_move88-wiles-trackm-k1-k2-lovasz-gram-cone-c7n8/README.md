# Move 88 — Wiles Contradiction Track M: Exact `CP_7` Obstruction, `K(u_1)`-Gram Cone Hierarchy, and Fixed `k = 1, 2` Scaling Through $C_7^8$ (`5.76M`)

- **Date:** 2026-12-26
- **Status:** `CLOSED — OVERALL: PASS 5/5` (`AST: 3 files, 18,285 nodes, 0 violations`, `wick` 32c CPU, `WICK_CLEAN`)
- **Proof Note:** [`PROOF_NOTE_M88.md`](PROOF_NOTE_M88.md)
- **Broken Assumption (diagnostic vs. `Bucket 10` Schrijver & Move 87):**
  - `Bucket 10` (`Schrijver`): $\vartheta'(C_7^{\boxtimes k}) = \vartheta_7^k$ identically because $H_\vartheta(C_7) \in \mathrm{DNN}_7$ (`PSD + NN`). Hence pure `DNN` Gram relaxation of $G_{y,y'} = p_y^\top K(u_1)^{\otimes(d-k)} p_{y'}$ is vacuous.
  - Move 88 isolates the strictly nested $K(u_1)$-factorizable cone $\mathrm{CP}_7 = \mathcal{K}_0 \subsetneq \mathcal{K}_1 \subseteq \mathcal{K}_2 \subseteq \cdots \subseteq \mathrm{DNN}_7$, proves $H_\vartheta(C_7) \notin \mathrm{CP}_7$ and $K(u_1) \notin \mathrm{CP}_7$ in exact zero-float $\mathbb{Q}(c)$ (while $H_\vartheta(C_5) \in \mathcal{K}_1(C_5)$ exactly at $d = 2$), extracts the exact $\mathbb{Q}(c)$ Gram matrix $H_2$ of Move 87's 13-point sheared wave (`S_marg == 0` exact!), and sweeps fixed `k = 1, 2` through $C_7^8$ (`5.76M` states).

## Key Results

1. **`Thm 88-1a` (exact zero-float $\mathbb{Q}(c)$ / $\mathbb{Q}(\sqrt{5})$):**
   - $H_\vartheta(C_7)$ satisfies $(A(C_7) + cI) H_\vartheta = \frac{2+c}{49} J$ identically; `35/35` $3\times 3$ minors of columns $\{0,1,2\}$ nonsingular ($\min|\det|_{\mathrm{lo}} = 1.017 \times 10^{-5}$) $\implies 5 \le |\mathrm{supp}(b)| \le 3 \implies H_\vartheta(C_7) \notin \mathrm{CP}_7$.
   - AM-GM on triangle-free $C_7$ with $2 u_1 - 1 > 0$ $\implies K(u_1) \notin \mathrm{CP}_7$.
   - $C_5$: $H_\vartheta(C_5) \notin \mathrm{CP}_5$ (`10/10` minors), $K(u_1(C_5)) \notin \mathrm{CP}_5$, yet $\frac{\sqrt{5}}{25} P^\top K(u_1(C_5)) P = H_\vartheta(C_5)$ identically at $d = 2$ (`y -> 2y mod 5`).
2. **`Thm 88-1b` (exact $\mathbb{Q}(c)$ $H_2$ of Move 87's `wave13`):**
   - $\Psi_{2,1} = 7 + \vartheta_7$, $L_1(2) = 1 + \vartheta(\overline{C}_7) = 3.1099162642$, **`S_marg = 0` exact**, `tr = 0.31241417`, `L_edge = 0.00913790`, `frob = 0.00698532`.
3. **`Thm 88-2a/2b` (`wick` 32c CPU, `330.991s`, `WICK_CLEAN`, `max_gram_id_err = 1.39e-17`):**
   - **`k = 1` (`d = 1..8`):** `L_1 = [3.000000, 3.109916, 3.135079, 3.175743, 3.175744, 3.175744, 3.175744, 3.175744]` (`I108_ax3` basin hard-plateaus across `d = 4..8`: `tr = 0.306321`, `L_edge = 0.008566`, `S_marg = 0.001690`, `frob = 0.005120`, `d3/d0 = 0.35688` vs `0.35690`; gap to $\vartheta_7$ = `0.141923`).
   - **`k = 1, s = 1/phi` (`d = 1..6`):** `L_1 = [3.236068, 3.264293, 3.264293, 3.273533, 3.274177, 3.274546]`.
   - **`k = 2` (`d = 2..8`):** `L_2 = [3.162278, 3.162278, 3.183340, 3.195771, 3.195771, 3.195771, 3.195771]` (`I367_p0_4` basin hard-plateaus across `d = 5..8`, beating `L_1(8)` by `+0.020027`, gap to $\vartheta_7$ = `0.121897`).

## Files & Verification

- [`m88a_exact_qc_cp7_obstruction_and_k1_gram_anatomy.py`](m88a_exact_qc_cp7_obstruction_and_k1_gram_anatomy.py) → [`m88a_out.json`](m88a_out.json)
- [`m88b_trackm_k1_k2_c7n8_and_gram_convergence.py`](m88b_trackm_k1_k2_c7n8_and_gram_convergence.py) → [`m88b_out.json`](m88b_out.json)
- [`checks/verify_move88.py`](checks/verify_move88.py): **`OVERALL: PASS 5/5`** (`strict_k1 = 9.79e-7`, `noncvx_d3 = 9.96e-3`, `k2 = 1.29e-6`, `mono1 = -7.7e-10`, `mono2 = 0.0`, `sup = -1.0`, `gerr = 1.4e-17`, `tpl_err = 5.1e-15`).
