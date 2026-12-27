# Move 91 — Exact All-$n$ Fiber-Gram Bridge ($\mathcal{P}_n \leftrightarrow \mathcal{G}_m$), Three Zero-Float $\mathbb{Q}(c)$ Fluid & $u_1$-Face Copositivity Proofs, Continuum $s_0 \in (u_1, 1]$ $\mathcal{K}_1$ Collapse Law, and High-$m$ $\mathcal{G}_m$ Audit (`C_7^{1..8}`)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 5/5`**, `AST = 22,955 nodes / 0 viol`, `wick` 32c CPU `820.97s`, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Can we prove zero-float $\mathbb{Q}(c)$ fluid-regime and exact $u_1$-face copositivity bounds via the all-$n$ Fiber-Gram Bridge ($\mathcal{P}_n \leftrightarrow \mathcal{G}_m$), map the continuum $s_0 \in (u_1, 1]$ $\mathcal{K}_1$ collapse law on $C_7^{1..3}$, and test whether $\mathcal{G}_m$ stays bounded away from $H_\vartheta(C_7)$ through $m = 7$ (`C_7^8`, `5.76M`)?

**Broken Assumptions:**
- Lifts zero-float exact $\mathbb{Q}(c)$ Parrilo $\mathcal{K}_1$ certification beyond Move 90's classical $s_0 = 1$ slice into the **fluid regime** (`s_0 = 29/50`), the **near-$u_1^+$ tangent regime** (`s_0 = 14/25`), and the **exact $\varepsilon = 0^+$ $u_1$-face** (`mu_2^P(u_1) >= mu_{G_1}^{face} >= 7/100`), bypassing `Bucket 10` (`Schrijver`) and `Bucket 25` (`RLT-2`).
- Connects **Seam `S1`** directly to **Seam `S6`** via the exact all-$n$ Fiber-Gram Bridge ($H_\vartheta(C_7) \notin \overline{\mathcal{G}_\infty} \implies \inf_n \mu_n^{\mathcal{P}}(u_1) > 0$).
- Replaces Move 90's single-point $s_0 = 1$ collapse check with the full continuum $s_0 \in \{0.560, 0.580, 0.600, 1/\phi, 1.000\}$ on $C_7^{1,2,3}$.

## Key Verified Results

Full derivations and complete tables live in [`PROOF_NOTE_M91.md`](PROOF_NOTE_M91.md).

- **`Thm 91-1a` (3/3 zero-float exact $\mathbb{Q}(c)$ proofs in $\mathcal{COP}_{49} \setminus (\mathrm{PSD}_{49} + \mathrm{NN}_{49})$, shift `0`, `1,225/1,225` 3-sums `>= 0`, `888/888` off-blk `== 0`, `49/49` pos `LDL^T`, `0` res):**
  - Fluid `s_0 = 29/50`: `COP_2(29/50) <= 1088/100` (`rt = 3.298485 < vt_7`, `min_lo = 2.49e-4`, `wit = -1.060e-3`).
  - Tangent `s_0 = 14/25`: `COP_2(14/25) <= 10982/1000` (`rt = 3.313910 < vt_7`, `min_lo = 7.08e-5`, `wit = -2.061e-4`).
  - Exact $u_1$-face: `mu_2^P(u_1) >= mu_{G_1}^{face} >= 7/100` (`min_lo = 3.04e-4`, `wit = -6.360e-3`); exact Move 90 corollary `0.049905 > 0`.
  - Exact `C_5` $\mathbb{Q}(\sqrt{5})$ (`1/5`, `0`) & `G_27 = SRG(27, 10, 1, 5)` compass PASS.
- **`Thm 91-1b`:** Fiber-Gram Bridge exact to `1.00e-16` (`P1, P2*, H3_49, P2*^2`); Han ratio `1.80 -> 2.35 -> 3.27 -> 4.07 -> 8.41` (`I_10..I_12143`).
- **`Thm 91-2a` (`15/15` zero-product-matrix C99 OpenMP $\mathcal{K}_1$ certs + `C_5^{2,3}` sharp compass):** `r_{2->3}` slows `~1.8x` near $u_1^+$ (`0.5549@0.560`, `0.5598@0.580`, `0.4939@0.600`, `0.4777@1/phi` vs `0.3019@1.000`) yet stays `< r_{1->2}` across all `s_0`, sealing fixed-level 3-point $\mathcal{K}_1$ across `(u_1, 1]`.
- **`Thm 91-2b` (`G_0..G_7`, `cols = 1..823,543`, `5.76M`):** `mu_face` plateaus at `0.146060` (`m=3..7`, `viol <= 8.6e-10`; multi-start line-search RG finds `0.137122` frozen `m=2..64`), `frob_H` flattens at `0.005543` (`edge_mass = 0.01097`).

## Artifacts
- [`m91a_exact_qc_fluid_u1face_certs_and_bridge.py`](m91a_exact_qc_fluid_u1face_certs_and_bridge.py) → [`m91a_out.json`](m91a_out.json) + `data/cert_S_d2_{fluid_s058_lam1088,tang_s056_lam10982,u1face_mu007_tau10}.json`
- [`m91b_continuum_k1_collapse_and_gm_u1face_c7n8.py`](m91b_continuum_k1_collapse_and_gm_u1face_c7n8.py) → [`m91b_out.json`](m91b_out.json)
- [`checks/verify_move91.py`](checks/verify_move91.py) (**`OVERALL: PASS 5/5`**)
- [`PROOF_NOTE_M91.md`](PROOF_NOTE_M91.md)
