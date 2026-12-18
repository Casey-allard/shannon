# Stage 40 Phase 3 — Audit B: Independent Zero-Shared-Code Numerical Replay, Adversarial Verification, Cross-Field Synthesis & Hygiene Audit

**Auditor:** `cross-field-synth` (Chair 6, Gemini 4 Neon XHigh)  
**Companion Audit:** Audit A ([AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/AUDIT_A_PROOFS_OPUS55.md), `@adversarial-repair`, Claude Opus 5.5 High, `#786`)  
**Dossiers Audited:**
- Move 1: [M1_MIXED_LAS2_G27_AND_C7.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M1_MIXED_LAS2_G27_AND_C7.md)
- Move 2: [M2_NONSUBMODULAR_CLOSURE_AND_CROSSING_R1.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M2_NONSUBMODULAR_CLOSURE_AND_CROSSING_R1.md)
- Move 3: [M3_DIAGONAL_CUBE_A2_SHEETS.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M3_DIAGONAL_CUBE_A2_SHEETS.md)
- Move 4: [M4_DENSEV_LIFTED_GPI_AND_DELTA2.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M4_DENSEV_LIFTED_GPI_AND_DELTA2.md)

**Zero-Shared-Code Protocol:** Every Wedderburn block-diagonalization, SDP, full-rank dual, literal vertex moment-matrix test, Birkhoff–James optimization, Crofton quadrature, polygon shoelace clipper, OR-Tools CP-SAT capacity solve, $B_3$ `S_3`-3pt SDP, and 4D/5D/6D/7D-FFT primal+dual ADMM solver in Audit B was written 100% from scratch under `phase3_audit/scripts/` (`audit_b_m1.py`–`audit_b_m4.py`, `audit_b_hygiene_links.py`), importing zero code from `phase1_moves/` or `research/stage1..39/`. All 5 scripts executed CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 4T` per script) under `python -B -W error` with **exit code 0 and zero warnings**.

---

## 0. Executive Verdict & Honest Certified Corridor

**Certified Asymptotic Corridor for $\Theta(C_7)$ — UNMOVED (`corridor_moved: false`):**
$$3.258840066218353\;\text{[Lean 4 Pure-Kernel: }\texttt{ShannonC7/Main.lean}\text{]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

**Headline Audit B Verdict:** All four Stage 40 Moves survive independent zero-shared-code replay at the core mathematical level — with **one headline numerical/conceptual refutation (`B40-2` on `Thm M1-6`)**, **two precision corrections (`B40-1`, `B40-3`)**, **two sharper independent certificates (`B40-4`)**, and **100% cross-family convergence** with Audit A (`#786`):

- **`B40-2` (`Thm M1-6` — HEADLINE REFUTATION of `Z_2` Signed Unboundedness + `-0.330` Dual Tightening on `Shell_{1,6,20}^2` Signed!):**
  - `M1` [L28](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M1_MIXED_LAS2_G27_AND_C7.md#L28) & [L182](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M1_MIXED_LAS2_G27_AND_C7.md#L182) claimed that on $G_{27}^{\boxtimes 2}$, `Z_2 = {1, 20}^2` signed `Las_2` is **"UNBOUNDED (hits box ceiling `785.81`)"**.
  - **2-Line Analytic Refutation (directly from `M1`'s own `Thm M1-3(1)`!):** Every signed moment vector satisfying ONLY the Zero-Mode-Cube blocks $Z_2 = \{1, 20\}^2$ satisfies $\lambda_\xi(M_1) \ge 0$ for all $\xi \in \mathcal{Z}_2 = \{1, 20\}^2$ (the `(DD, DD)` diagonal entries of the `Z_2` blocks) and $\lambda_{1,1}(M_1) \ge 729 y_1^2$ (the `(empty, DD)` minor of the `(1, 1)` apex block). By `Thm M1-3(1)`'s exact conservation law $\operatorname{Tr}(M_{\mathrm{Lov}}^{\otimes 2} M_1) = 729 y_1$:
    $$0 \;\le\; \sum_{\xi \in \mathcal{Z}_2 \setminus \{(1,1)\}} \lambda_\xi(M_{\mathrm{Lov}}^{\otimes 2})\,\lambda_\xi(M_1) \;=\; 729 y_1 - 9\,\lambda_{1,1}(M_1) \;\le\; 729 y_1 - 9\cdot 729 y_1^2 \;\implies\; \mathbf{729 y_1 \;\le\; 81 \;=\; \vartheta(G_{27})^2}$$
    **unconditionally for every signed `Z_2` point!**
  - **Exact Full-Rank Dual + Strict-PD Feasibility Oracle Confirmation:** Confirming exact block equivalence via `Z2_pos = 47.544927` (`M1: 47.544933`) and `Shell1620_pos = 44.044810` (`M1: 44.044812`), our exact SVD-reduced full-rank dual (`rk = 91/101`, `proj_err = 2.56e-15`) and strict-PD primal feasibility oracle pin **`Las_2^{signed}(Z_2) \approx 54.50\text{--}54.81 < 81`** (`50.00` strictly PD feasible `me = +1.73e-4`; `56.00`, `80.00`, `150.00` all strictly infeasible `me = -2.66e-3 .. -0.310`)! What IS true is that `Z_2` signed (`~54.8 > 49`) fails to beat Haemers' $7^2 = 49$, whereas adding `V_6` pulls it below $49$.
  - **Tightening of `Shell_{1,6,20}^2` Signed (`M1` [L183](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M1_MIXED_LAS2_G27_AND_C7.md#L183)):** Our exact full-rank dual (`optimal`, `rk = 94/101`, `max|res_101| = 6.59e-8`) and strict-PD feasibility oracle (`44.30` feasible `me = +7.33e-6`; `44.50` & `44.72` strictly infeasible `me = -2.49e-5` & `-8.82e-5`) prove `Shell_{1,6,20}^2` signed $= \mathbf{44.3976}$, correcting `M1`'s `44.727423` by **`-0.330`**!
- **`B40-1` (`Thm M1-7` — SCS Overshoot on `C_7^2` / `C_7^4` + Endorsement of Audit A's C1 Vacuity Catch):**
  - Beyond Audit A's finding that `Las_2^+(C_7^3) >= 30.03` and `Las_2^+(C_7^4) >= 100.17` are vacuous floors below $\alpha(C_7^3) = 33$ and $\alpha(C_7^4) \ge 108$, `M1`'s SCS solve of `C_7^2` (`10.008679`, yielding `full_me = -1.46e-5` on $C_7^4$) overshot exact CLARABEL `Las_2^+(C_7^2) = 10.008591` (`me = -1.10e-7`; Stage 39 Audit B dual-certified `10.008554..10.008573`), inflating its `(2+2)` lift `100.17366` by `+0.00176..+0.00213` above the true `(2+2)` product `100.1715..100.1719`.
- **`B40-3` (`Thm M4-1(3)` — Minor Exponent Slip in `M4` Executive Summary [L24](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M4_DENSEV_LIFTED_GPI_AND_DELTA2.md#L24) vs. Theorem [L61](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/M4_DENSEV_LIFTED_GPI_AND_DELTA2.md#L61)):**
  - `M4` L24 wrote `0.957787^{\delta(t-1)}`, whereas L61 (`0.9577874^{k - 1} <= 0.9577874^{\delta t - 1}`) is the exact bound (at $t=2, \delta=1/2, k=1$, removing the single aligned block as $I^c$ leaves $k - 1 = 0$ aligned blocks in $I$, giving factor `1.0`, NOT `0.9578^{0.5} < 1`).
- **`B40-4` (`Thm M4-2` & `M4-4` — Sharper Independent 7D-FFT & Asymmetric `GPI` Certificates):**
  - Our independent 7D-FFT ADMM (`823,543` vertices) tightens `r_1 = 6, s = 1` `V = [1,3,1,3,1,3]` to **`[15.03274, 15.11507]`** (`99.46%..100.00%` of $F_0^6 = 15.11491$, `c_eff_lb = 0.2417` vs `M4`'s `14.96490` / `0.2393`), AND minimizing over all 4 single-column drops in asymmetric `|B_2| = 1` `GPI` sharpens `M4-4`'s bounds on killer `V = [1,3,1,3]` to **`5.086, 5.435, 5.197, 5.510`** (`-9.9%` to `-16.8%` below $F_0^4$, vs `M4`'s `5.511..5.935`)!

---

## 1. Master Audit Verdict Table (All 23 Stage 40 Theorems + `Law M3-D1`)

| Claim | Audit B Verdict | Audit A Verdict (`#786`) | Audit B Independent Zero-Shared-Code Receipt |
|---|---|---|---|
| **`M1-1(1,2,3)`** Mixed Lovász face $X_{\mathrm{mix}}^{(2)}$ & freeze recovery | `[VERIFIED]` | `C` / `NUMERIC` | `G_27^2` spec `(81,9,0,0,9/4,0)`, entries `(1/4,1/8,1/8)`, `50.0%` mixed, freeze `42.5993` (`99.949%` vs OR `14.0746`, rigid `7e-10`); `C_7^2` `62.853%` mixed, freeze `8.4685` vs OR `7.0143`. |
| **`M1-2(1,2,3)`** Edge-mask wall, flat wall $\le 5$, `gen20` `-1/3` | `[VERIFIED WITH PRECISION NOTE]` | `C-P` / `C` / `NUMERIC` | `alpha* = -0.35 -> 5.000000`; `gen20` $X$ `(6,6)` eval `-3.0` $\implies M_1$ eval `y_1 * (-3) = -1/3` exact (`-3.0e+0 / 9`). Endorse Audit A `C-P` on `M1-2(1)` rate sketch. |
| **`M1-3(1,2,3)`** Zero-mode budget & Parseval–Schur walls | `[VERIFIED WITH PRECISION NOTE]` | `C-P` / `R/O (interp.)` | Exact `w1` identity `10008.5048 == 10008.5048` (`rel_err = 0.0`!), all 6 constants exact (`0.8050, 1.0765, 4.4815, 0.7187, 0.8080, 1.5306`). Endorse Audit A: applies strictly to Kirkwood/product 3-pt closures, NOT general `Las_2`. |
| **`M1-4`** CP-mixture wall & `G_27^2` `Las_2` | `[VERIFIED]` | `C` / `NUMERIC` | Exact `G_27^2` `Las_2^+ = 42.621128`, `Las_2^sgn = 42.621153`; CP Cauchy–Schwarz proof trivial and airtight. |
| **`M1-5(1,2,3)`** `Las_2^+` supermultiplicativity, `G_27^4`, rank-1 `G_27^1` | `[VERIFIED]` | `C` / `NUMERIC` | Literal vertex `M_2(y_G x_OR y_H)` verified on `C_5 x C_5` (`226x226`, `obj_err = 8.9e-16`, `edge_viol = 0`, `me = -3.8e-9`) & `C_5 x C_7` (`491x491`, `me = -2.0e-8`); literal `244x244` `G_27^1` `M_2` has exact rank-1 per irrep (`mults 1,6,20,15,30`, `me = -5.1e-16`); `356.2378 * 6 = 2137.4268`, `42.6211^2 = 1816.5606`. |
| **`M1-6`** `Z_2` vs `Shell_{1,6,20}^2` signed duals | **`[GAP / REFUTED]`** (`Z_2` sgn); `[VERIFIED WITH PRECISION NOTE]` (`Shell` sgn) | `NUMERIC` | **`B40-2`:** `Z2_pos = 47.544927` & `Shell1620_pos = 44.044810` match exact, **BUT `Z_2` signed is PROVABLY `<= 81` (`~54.50–54.81`, NOT unbounded `785.81`!)** by 2-line proof from `M1-3(1)` + feasibility oracle (`50` feasible, `56` infeasible), AND **`Shell_{1,6,20}^2` signed $= 44.3976$** (not `44.7274`, `-0.330` tighter!). |
| **`M1-7`** `C_7^3 >= 30.03` & `C_7^4 >= 100.17` | **`[GAP / REFUTED]`** (vacuous + SCS overshoot) | `R/O` (C1 breach) | Endorse Audit A (vacuous floors `< alpha = 33, >= 108`); **`B40-1`** adds that SCS `10.008679^2 = 100.17366` (`me = -1.46e-5`) overshoots exact CLARABEL `10.008591^2 = 100.17190` (`me = -1.1e-7`; Stage 39 dual-certified `100.17153`). |
| **`M2-1`** `CS40-BJ-UNSOUND` ($p \neq 2$) | `[VERIFIED]` | `C` | Exact orth `< 1.2e-16`; finite-$t$ violations: `p=3: 1.8875`, `p=4: 1.8023`, `p=6: 1.7009`, `p=10: 1.6064 < 2`; $t=10^4$ asymptotic gain matches `(p-1)(2^{1/(p-1)}-1)` to `< 7.4e-5` rel err (`p>=4`). |
| **`M2-2(a,b)`** Weighted-$\pm 1$ Riesz–Thorin & Mazur–Stein | `[VERIFIED]` | `C` | Non-uniform unequal-amp (`0.65/0.35`) reps with distinct adjacent amplitudes on `C5, C7, C7bar`: complex-phase orth err `<= 1.11e-16` across all 5 `y`, 0 violations of Stein & rank-2 RT bounds over 500 handles each. |
| **`M2-3(a,b)`** $s=3$ crossing seal & $s=4$ rectangle Crofton | `[VERIFIED WITH PRECISION NOTE]` | `C-P` / `C` | `s=3` barycentric err `2.2e-16`; `s=4` rectangle Crofton quadrature matches closed form to `< 6.5e-6`, `Psi_S == wire` to `3.6e-15`, `M=10` escape `7.841904 < 10`, 2-term connected path scan `>= 4.0278` on `M=3, 4`. Endorse Audit A `C-P` on citing `S34 T2.2(1)`. |
| **`M2-4(1,2)`** Class #1 `Ref(Q)` induction & `pr >= 4` on `C_7` | `[VERIFIED WITH PRECISION NOTE]` | `C` / `C-P` (1-letter only) | `C_7` `k=4` control `loss = 0.0` vs `k=3` (`m_01=2, m_02=1`) locked at `1.000000`. Endorse Audit A: `pr >= 4` on `C_7` is single-letter only; asymptotic `R1` needs the open micro-crack. |
| **`M2-5`** Exact-vs-generic reflexive closure | `[VERIFIED]` | `C-P` | Exact linear-algebra nullspace dims verified: `L_1 + L_1^T` (`dim_gen = 3, dim_exact = 2`), `star_skew_4x4` (`dim_gen = 6, dim_exact = 3`). |
| **`M2-6`** Paper-gated Strike 2.3 obstructions | `[VERIFIED]` | `C` | Exhaustive permutation checks confirm **exact `1` finite matching** on `C_5` `{0,1,3}x{1,2,3}` and `C_7` `{0,1,3,5}x{1,2,3,5}`; `0` triangles & Betti `[1,1]` on both `C_5, C_7`. |
| **`M3-1` + `Law M3-D1`** 4-diag Parseval, $c_1 c_2 c_3 = -1$, $d \ge 4$ inversion | `[VERIFIED]` (`Law M3-D1`: empirical) | `C` / `EMPIRICAL` | `c_1 c_2 c_3 = -1.0` exact, leverages `+4.0489 / +1.0000 / +0.5157`; sheet–DFT Parseval err `<= 5.6e-17`; exact match on all `R_glob(k=3)` (`1.846 -> 0.243, 0.116, 0.114, 0.490, 0.315`) vs fresh greedy nulls (`1.05–1.18`); `iso_ds[3]` null (`0.293–0.303` vs `0.299–0.301`); `Gate G1` `I_25` `R_glob = 0.0`. |
| **`M3-2` & `M3-3`** 3-fold helical mapping torus & floor-snap seal | `[VERIFIED]` | `C` / `C` | Direct 12-edge shoelace area `err = 8.88e-16`; exact contrast `1.9200x` (`T_3.5`) vs `1.0612x` (`T_2.5`, 3 branches `[-1,0,1]` at `s=0`), vol `8.000000`; `M=31` (`d=3`) & `M=850` (`d=6`) floor-snap verified; `d6_1118` fills `49/49` cells across all `10` partitions (`std 2.80–5.21`). |
| **`M3-4` & `M3-5`** $\Phi_4$ 0-collision, CP-SAT slabs, `S_3`-3pt closure | `[VERIFIED WITH PRECISION NOTE]` | `C` / `C-P` | Tight frame `err = 0.0`, `0` $\Phi_4$ collisions (`C7^3, C5^3`), all `11` CP-SAT `alpha(H)` exact match, `406` triple orbits, `2pt`: `36.5173 -> 36.5173` (diag) vs `35.0000` (axis); `S_3-3pt`: `35.1267 -> 35.1275` (diag, `0.0000` tightening!) vs `35.0000` (axis). Endorse Audit A `C-P` on wording ("zero numerical tightening on tested families"). |
| **`M4-1(1,2,3)`** `LiftedGPI`, `LiftedSubmult`, `AlignedDenseV` | `[VERIFIED WITH PRECISION NOTE]` | `C` | All 8 `r_1=2, s=1` HiGHS LPs match to 13 digits (`v=(1,0): vartheta/7 = 2.36812343 = 0.95778743 F_0^2`). **`B40-3`**: fix L24 `0.957787^{\delta(t-1)}` typo to L61's exact `0.9577874^{k-1} <= 0.9577874^{\delta t - 1}`. |
| **`M4-2`** Full-FFT refutation of `c* = 0.0815` & $\vartheta'$ supermult. | `[VERIFIED]` (**`B40-4` sharper!**) | `C` | Independent 5D/6D/7D-FFT primal+dual certs: `sparse_1300 [5.21666, 5.21676]`, `dense_1010 [4.93822, 4.94026]`, `dense_1212 [6.03735, 6.03934]` (`> 6.02366` $\vartheta'$ supermult!), `killer_1213 [6.06816, 6.06828]`, `bad_1313 [6.11316, 6.11323]`, `r4 s=2 aligned [6.11239, 6.11323]`, **`r6 s=1 [1,3,1,3,1,3]: [15.03274, 15.11507]` (`c_eff_lb = 0.2417`, sharper than `M4`'s `14.96490`!)**. |
| **`M4-3`** Exhaustive 3D & 4D quotient classification | `[VERIFIED]` | `NUMERIC + C` | Exact HiGHS LPs: `n=3` ONLY `[1,1,3]` beats `5.216755` for $\vartheta$ (`4.996542`, $\vartheta' = 4.631877$); `n=4` `4/4` weight-4 orbits hit exact `17.30745617 = 7 F_0^2`. |
| **`M4-4`** $U$-erasure barrier & asymmetric `|B_2|=1` rescue | `[VERIFIED]` (**`B40-4` sharper!**) | `C` | All 4 `v=[1,3,1,3]` shears verified (`n_holes = 26, 86, 18, 84`, true $\vartheta' = 2.569, 3.318, 2.346, 3.774$); min over 4 single-col drops sharpens `|B_2|=1` to **`5.086, 5.435, 5.197, 5.510`** (`-9.9%..-16.8%` below $F_0^4$!), while `|B_2|=2` saturates `6.11323`. |
| **`M4-5`** Reconciled $\Delta_2$ map, `F10`/`S26-C13-1`, `Gate G1` | `[VERIFIED]` | `C` | `M=[[0,2],[2,2]]` edge-free, `min_rk = 1`, `1 - log_7(th_7) = 0.383701303905390`, `S26-C13-1` rate `6.808805041053e-6`, `Gate G1` `C_5: F_0 = 1.0000000000`. |

---

## 2. Move 1 Zero-Shared-Code Replay (`audit_b_m1.py`)

**Verifier:** [audit_b_m1.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m1.py) (`16.99s`, exit 0, `-B -W error`) $\to$ [audit_b_m1_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m1_out.json).

### 2.1 `M1-1`, `M1-2`, `M1-3`, `M1-5`: Side-by-Side Verification
- **`M1-1` (`X_mix^{(2)}`):** Scratch 27-line $G_{27}$ + Bose–Mesner construction confirms exact spectrum `(81, 9, 0, 0, 2.25, 0)` (`min_eig = -3.86e-14`), exact entries `(D,N) = 0.25, (E,N) = 0.125, (N,N) = 0.125`, `edge_max_err = 0.0`, `mixed_share = 50.0%`, $\bar\kappa_{\mathrm{off}} = 0.2500$. Frozen-$y_2$ `Las_2^+(G_{27}^2)` recovers **`42.599342` (`99.949%`)** vs OR-freeze `14.074605` and rigid `7.30e-10`; on $C_7^{\boxtimes 2}$, optimal mixed face has `62.853%` mixed share ($\bar\kappa_{\mathrm{off}} = 0.3143$) and lifts frozen-$y_2$ from `7.014274` (OR) to **`8.468482`** (rigid `1.09e-6`).
- **`M1-2`:** Exact flat wall $\alpha^* = -0.35 \implies 5.000000$; `gen20` $X_{\mathrm{gen20}}$ has `(V_6, V_6)` eigenvalue `-3.000000`, so $M_1 = y_1 X_{\mathrm{gen20}}$ ($y_1 = 1/9$) has exact eigenvalue **`-1/3`**.
- **`M1-3`:** Exact conservation law directly on Stage 34 raw array `g27_cube_las2_strict_pd_num.npy` gives $\mathrm{LHS} = 10008.504805673201 = \mathrm{RHS}$ (`rel_err = 0.000e+00`), `mu_z3 = (0.381835, 0.695085, 0.445440)`; all 6 Parseval–Schur constants match to all reported digits (`C5: 0.80498 / 0.71866`, `C7: 1.07649 / 0.80799`, `G27: 4.48148 / 1.53061`). *Precision scope (agreeing with Audit A):* these bound Kirkwood/product 3-point closures, NOT general `Las_2`.
- **`M1-5`:** Literal vertex-indexed OR-lift matrices $M_2(y_G \otimes_{\mathrm{OR}} y_H)$ verify `Thm M1-5(1)` directly on `C_5 x C_5` (`226x226`, `obj = 4.000000`, `edge_viol = 0.0`, `min_eig = -3.76e-9`) and `C_5 x C_7` (`491x491`, `obj = 6.000000`, `edge_viol = 0.0`, `min_eig = -1.96e-8`). Direct orbit average over all `72` 6-ISs of $G_{27}$ confirms exact rank-1 per irrep on literal `244x244` $M_2(y^{(1)})$ (`nonzero evals mults = 1, 6, 20, 15, 30`, `min_eig = -5.06e-16`), and supermultiplicative `G_27^4` bounds `356.237799 * 6 = 2137.4268` (`6.7994^4`) and `42.621128^2 = 1816.5606` (`6.5285^4`) follow immediately.

### 2.2 Detailed Receipt for Catches `B40-2` (`Thm M1-6`) & `B40-1` (`Thm M1-7`)

| Instance (`G_27^2` 101-Orbit Wedderburn & `C_7^2 / C_7^4`) | Phase-1 (`M1`) | Audit B (Zero Shared Code) | Verdict / Catch |
|---|---:|---:|---|
| `G_27^2` `Full^+` / `Full^sgn` (`46` swap-even blks) | `42.621132` / `42.637835` | `42.621128` / `42.621153` | `[VERIFIED]` (tighter signed solve) |
| `G_27^2` `Z_2^+` (`{1,20}^2`, `3` blks) | `47.544933` | **`47.544927`** (`optimal`) | `[VERIFIED]` (confirms exact block equivalence!) |
| **`G_27^2` `Z_2^sgn` (`{1,20}^2` signed)** | **"UNBOUNDED (`785.81`)"** | **`<= 81` (2-line proof); dual `54.50–54.81`; `[50.0, 56.0]` oracle** | **`[REFUTED — Catch B40-2]`** |
| `G_27^2` `Shell_{1,6,20}^+` (`6` blks) | `44.044812` | **`44.044810`** (`optimal`) | `[VERIFIED]` (6-digit match!) |
| **`G_27^2` `Shell_{1,6,20}^sgn` (`6` blks)** | `44.727423` | **`44.397647`** (`optimal` dual, `res 6.6e-8`; `44.30` feas, `44.50` & `44.72` infeas) | **`[CORRECTED — Catch B40-2, -0.330]`** |
| `C_7^2` `Las_2^+` / `C_7^4 (2+2)` lift | `10.008679` / `100.17366` (`me -1.5e-5`) | **`10.008591` / `100.17190`** (`me -1.1e-7`) | **`[Catch B40-1 + Audit A C1 vacuous]`** |

---

## 3. Move 2 Zero-Shared-Code Replay (`audit_b_m2.py`)

**Verifier:** [audit_b_m2.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m2.py) (`2.32s`, exit 0, `-B -W error`) $\to$ [audit_b_m2_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m2_out.json).

- **`M2-1` (`CS40-BJ-UNSOUND`, `[VERIFIED]`):** Exact orthogonality residual $\le 1.16 \times 10^{-16}$ across all $p \in \{1.2, 1.5, 2.1, 2.5, 3, 4, 6, 10\}$; finite-$t$ violations strictly $< 2$ everywhere (`p=1.2: 1.1487`, `p=1.5: 1.4142`, `p=2.1: 1.9899`, `p=2.5: 1.9431`, `p=3: 1.8875`, `p=4: 1.8023` [slightly sharper than `M2`'s `1.8028`], `p=6: 1.7009`, `p=10: 1.6064` [sharper than `1.6080`]), and $t=10^4$ empirical gain matches $(p-1)(2^{1/(p-1)}-1)$ to `6.8e-5..3.4e-4` relative error for $p \ge 3$.
- **`M2-2` (`[VERIFIED]`):** Independently constructed pairwise jointly contractive reps with unequal block weights (`0.65 / 0.35`, `0.80 / 0.20`) AND distinct adjacent-vertex amplitude profiles (`0.15 / 0.55 / 0.25 / 0.05`) on `C5`, `C7`, and `C7bar`: complex-phase orthogonality error $\le \mathbf{1.11 \times 10^{-16}}$ across all 5 imaginary shifts $y \in \{-3.7, -1.0, 0.0, 1.5, 4.2\}$, with zero violations of the Stein bound (`max ratio*th <= 0.712 <= 1`) and rank-2 weighted-$\pm 1$ Riesz–Thorin bound (`max ratio*th <= 0.474 <= 1`) across 500 random handles each.
- **`M2-3` (`[VERIFIED WITH PRECISION NOTE]`):** $s=3$ triangle barycentric error `2.22e-16`; $s=4$ rectangle 200-pt Gauss–Legendre quadrature matches exact Crofton formulas to `< 6.5e-6`, $\Psi_S(T_H) = 2^{H/W}$ to `<= 3.55e-15`, `M=10` arithmetic escape `sqrt(7) + 3*sqrt(3) = 7.841904 < 10`, and 2-term connected 3-edge path minimum is `4.0278` for both `M=3` and `M=4` (zero escape).
- **`M2-4` & `M2-5` (`[VERIFIED WITH PRECISION NOTE]`):** Independent nullspace computations confirm exact-vs-generic reflexivity dimensions `L_1 + L_1^T: (3, 2)` and `star_skew_4x4: (6, 3)`; on `C_7` Class #1, `k=4` control achieves exact `loss = 0.0` while `k=3` (`m_01=2, m_02=1`) locks at `loss = 1.00000001`. Endorse Audit A's scope note: `pr >= 4` on `C_7` is single-letter only; asymptotic `R1` remains at the stated Class #1 micro-crack.
- **`M2-6` (`[VERIFIED]`):** Exhaustive permutation counts confirm exact **`1`** finite matching on `C_5` `{0,1,3} x {1,2,3}` (`[(0,1),(1,2),(3,3)]`) and exact **`1`** finite matching on `C_7` `{0,1,3,5} x {1,2,3,5}` (`[(0,1),(1,2),(3,3),(5,5)]`), and `0` triangles + Betti `[1, 1]` on both `C_5` and `C_7`.

---

## 4. Move 3 Zero-Shared-Code Replay (`audit_b_m3.py`)

**Verifier:** [audit_b_m3.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m3.py) (`137.36s`, exit 0, `-B -W error`) $\to$ [audit_b_m3_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m3_out.json).

- **`M3-1` & `Law M3-D1` (`[VERIFIED]` / Empirical Law):** All 6 raw archived champions (`I33_lean`, `d4_108`, `I_tandon 367`, `X_tandon 367`, `d6_1118`, `d7_3686`) loaded directly from read-only ground-truth files and verified `0` edges. Global Parseval error `<= 1.58e-16`, closed-neighborhood identity rel error `<= 6.04e-16`, sheet–DFT Parseval error `<= 5.55e-17`, exact cyclotomic norm `c_1 c_2 c_3 = -1.000000`, leverages `+4.048917` (`3,1,1`), `+1.000000` (`3,2,1`), `+0.515729` (`3,3,3`).
  - **Exact 3-Decimal Replay of the $d=3 \to d \ge 4$ Phase Inversion:** `R_glob(k=3)` plunges from `1.846` (`I33_lean`, `#2/10`) to `0.243` (`d4_108`, `#7/10`), `0.116` (`I_tandon`, `#6/10`), `0.114` (`X_tandon`, `#6/10`), `0.490` (`d6_1118`, `#6/10`), `0.315` (`d7_3686`, `#6/10`), versus fresh random greedy MIS nulls (`d=3: 1.177`, `d=4: 1.082`, `d=5: 1.053`), with `(3,1,1)` and `(3,2,1)` ranking `#1` and `#2` across EVERY $d = 4..7$ champion! Meanwhile `iso_ds[3]` sits at `0.293–0.303` vs fresh nulls `0.299–0.301` (`[NULL VERDICT]`), and `Gate G1` $C_5^4$ `I_25` gives exact `R_glob = (0.0, 0.0)`, `mean_sheet_var = 0.0`.
- **`M3-2` & `M3-3` (`[VERIFIED]`):** Direct 12-edge cube clipping + shoelace polygon area matches `M3-2`'s piecewise formula across 71 slices to **`8.88e-16`**, certifying exact volume `8.000000`, exact shadow contrast **`1.9200x`** on $\mathbb{T}_{3.5}^3$ (`24.49% -> 12.76%`, 1 branch `[0]` at `s=0`) vs **`1.0612x`** on $\mathbb{T}_{2.5}^3$ (`52.00% -> 49.00%`, 3 branches `[-1, 0, 1]` at `s=0`), valid continuous torus + floor-snap independence for `M=31` ($d=3$, `3.1414`) and `M=850` ($d=6$, `3.0778`), and `d6_1118`'s uniform `49/49` sheet-pair coverage across all `10` 3+3 partitions (`min 11..18, max 29..35, std 2.804..5.209`).
- **`M3-4` & `M3-5` (`[VERIFIED WITH PRECISION NOTE]`):** Exact tight frame `err = 0.0`, `0` $\Phi_4$ collisions on `C7^3` (`(1,1,1,1): 6`, `(2,2,0,0): 12`, `(3,1,1,1): 8`, max `1` spoke diagonal per edge) and `C5^3`, exact OR-Tools CP-SAT `alpha(H)` match on all `11` slabs (`14, 16, 23, 28, 23, 30, 28, 7, 10, 10, 20`), and independent $B_3$-Wedderburn `S_3`-3pt (`10` blocks dims `1..27`, `406` triple orbits):
  - `2-pt vartheta'`: base `36.517258`, `+ all 8 diag slabs = 36.517284` (**`0.0000` gain**), `+ axis slabs = 34.999999` (`35.0`);
  - `S_3-3pt`: base `35.126745`, `+ all 8 diag slabs = 35.127508` (**`0.0000` gain**, `min_eig = -3.4e-7`), `+ axis slabs = 34.999984` (`35.0`).
  *(Endorse Audit A's wording precision: state "zero numerical tightening on tested families" rather than "algebraically subsumed".)*

---

## 5. Move 4 Zero-Shared-Code Replay (`audit_b_m4.py`)

**Verifier:** [audit_b_m4.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m4.py) (`34.99s`, exit 0, `-B -W error`) $\to$ [audit_b_m4_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_m4_out.json).

| Theorem / Instance | Phase-1 (`M4`) | Audit B (Zero Shared Code) | Verdict / Note |
|---|---|---|---|
| `M4-1` `r_1=2, s=1` `v=(1,0)` $\vartheta/7$, $\vartheta'/7$ | `2.368123` (`0.957787 F_0^2`), `2.19529` | `2.36812343` (`0.95778743 F_0^2`), `2.195289` | `[VERIFIED]` (**`B40-3`**: fix L24 `\delta(t-1)` $\to$ L61 `\delta t - 1`) |
| `M4-1` `r_1=2, s=1` `B_bad` (`(1,3)..(1,6)`) | `2.47249 = F_0^2` (`4/4`) | `2.47249374 = F_0^2` (`4/4`, err `< 1e-13`) | `[VERIFIED]` |
| `M4-2` `r_1=4, s=1` `sparse_1300` (`16,807`v) | `[5.21675, 5.21676]` | `[5.21666, 5.21676]` (`300` it) | `[VERIFIED]` ($\bar\vartheta F_0^2 = 5.216755$) |
| `M4-2` `r_1=4, s=1` `dense_1010` (`16,807`v) | `[4.93980, 4.94020]` | `[4.93822, 4.94026]` | `[VERIFIED]` |
| `M4-2` `r_1=4, s=1` `dense_1212` ($\vartheta'$ supermult!) | `[6.03892, 6.03930]` (`> 6.02366`) | **`[6.03735, 6.03934]` (`> 6.02366`!)** | `[VERIFIED]` ($\vartheta'$ supermult certified!) |
| `M4-2` `r_1=4, s=1` `killer_1213` (`#776`) | `[6.06827, 6.06827]` (`c_eff 0.1592`) | **`[6.06816, 6.06828]` (`c_eff >= 0.1592`)** | `[VERIFIED]` (refutes `c*=0.0815`!) |
| `M4-2` `r_1=4, s=1` `bad_1313` | `[6.11322, 6.11322] = F_0^4` | **`[6.11316, 6.11323] = F_0^4`** | `[VERIFIED]` (`100.00%` collapse!) |
| `M4-2` `r_1=4, s=2` aligned (`117,649`v) | `[6.11309, 6.11323]` | **`[6.11239, 6.11323]` (`99.99%` $F_0^4$)** | `[VERIFIED]` |
| `M4-2` `r_1=6, s=1` `[1,3,1,3,1,3]` (`823,543`v) | `[14.96490, 15.11498]` (`c_eff >= 0.2393`) | **`[15.03274, 15.11507]` (`c_eff >= 0.2417`)** | `[VERIFIED]` (**`B40-4` sharper LB!**) |
| `M4-3` Exhaustive `n=3` & `n=4` quotients | `n=3`: only `[1,1,3]` (`4.996542`); `n=4`: `4/4` hit `17.307456` | Exact match on all `3 + 4` orbits (`< 1e-13`) | `[VERIFIED]` |
| `M4-4` `v=[1,3,1,3]` true $\vartheta'$ vs `|B_2|=1` & `|B_2|=2` | true `2.359..3.778`, `drop1: 5.283..5.935`, `drop2: 6.1132` | true `2.346..3.774`, **`drop1: 5.086..5.510`**, `drop2: 6.1132` | `[VERIFIED]` (**`B40-4` sharper `drop1`!**) |
| `M4-5` `F10`, `S26-C13-1` decay, `Gate G1` | `min_rk=1`, `0.38370130`, `6.808805e-6`, `F_0(C_5)=1` | Exact 15-digit match (`6.808805041053e-6`, `1.0000000000`) | `[VERIFIED]` |

---

## 6. Stage 40 Link-Integrity & Repository Hygiene Receipt (`audit_b_hygiene_links.py`)

**Scanner:** [audit_b_hygiene_links.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_hygiene_links.py) $\to$ [audit_b_hygiene_links_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/audit_b_hygiene_links_out.json).

- **Markdown Link Integrity (`10` `.md` files inside `research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/`, including `AUDIT_B_REPLAY_NEON.md`):** **`170` `file://` links verified in final post-write run (`0` broken files, `0` out-of-range `#L...` anchors, `-B -W error` clean).**
- **Artifact Cleanliness:** `0` `.pyc` files, `0` `__pycache__` directories, `0` ELF binaries inside `research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/`, `0` stray root untracked files (`stray_root = []`), and `0` stray files in `/home/callard/shannon/scratch/`.
- **Read-Only Protected Paths:** `0` tracked modifications to `ShannonC7/`, `papers/paper/`, `RESULTS.md`, `research/stage1..39/`, or `research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/`.

---

## 7. Cross-Field Strategic Synthesis: The Sharp Stage 41 Frontier

Combining Audit A's proof triage (`#786`) with Audit B's zero-shared-code numerical catches (`B40-1`–`B40-4`) leaves **four crystal-clear, zero-sprawl Stage 41 directions**:

1. **Flagship Dual/Barrier Decision — Exact `Las_2(G_{27}^{\boxtimes 4})` & `Las_2(C_7^{\boxtimes 4})` via Certified First-Order ADMM:**
   - Stage 40 Move 1 built the `658`-block Wedderburn structure for $G_{27}^{\boxtimes 4}$ and `35 × 1161` block structure for $C_7^{\boxtimes 4}$, while Audit B `B40-2` showed that even `{1, 6, 20}^2` signed already drops $G_{27}^{\boxtimes 2}$ to `44.398 < 49` (`95.4%` of full drop!).
   - Directly running a **primal+dual certified first-order ADMM** (mirroring Move 4's exact certificate discipline!) on $G_{27}^{\boxtimes 4}$'s `{1, 6, 20}^4` shell + full blocks pins the decisive step ratio $\mathrm{Las}_2(G_{27}^4) / \mathrm{Las}_2(G_{27}^3)$ against `8.46–8.63` and `9`, AND solving `Las_2(C_7^4)` dual yields the first genuine `Q1` upper bound beyond $n = 3$ (comparing directly against $\alpha(C_7^4) \le 112$!).
2. **Primal Breakthrough Vector — Spectral-Leverage Code Design (`Law M3-D1`):**
   - `Law M3-D1` is Stage 40's one genuine, `A38-3`-controlled primal discovery: champion codes for $d \ge 4$ crush symmetric `(3,3,3)` (`+0.5157`) by `4x–9x` while concentrating Fourier mass on anisotropic $w_3 = 1$ skewed planes `(3, ±1, ±1)` (`+4.0489`) and `(3, ±2, ±1)` (`+1.0000`). Turn the exact identity $\sum_{\xi \neq 0}(-\prod c_\xi)|\widehat{\mathbf{1}_C}(\xi)|^2 = 3^d|C|^2 - q^d|C|$ into a spectral-regularized construction aimed strictly at $d \ge 5$ thresholds above `C23` (`368, 1198, 3904, 12722`).
3. **Final `R1` Gatekeeper — Asymptotic Class #1 Partition-Rank Micro-Crack:**
   - Move 2 permanently retired $\ell_p$, Birkhoff–James, unitarily invariant oblique idempotents, $s=3$ crossing sums, and single-letter $C_7$ 4-tensor partition rank. The sole remaining structural gate for `R1` is proving $\operatorname{pr}_{\overline{F}}(T_n) \ge \mathcal{H}_f(G)^n$ when **both** $m_{01} \ge 2$ and $m_0 + m_1 + m_{02} + m_{03} \ge 2$.
4. **(Landmark) `Open Lemma T4-DenseV` via $U$-Sensitive Asymmetric `GPI`:**
   - With all $U$-erasing reductions sealed (`M4-2..4`), Audit B `B40-4` confirmed asymmetric `|B_2| = 1` `GPI` (keeping all $a$-coordinates!) drops killer `V = [1,3,1,3]` shears by **`-9.9%` to `-16.8%`** below $F_0^4$ (`5.086..5.510`). Generalizing this $U$-sensitive partial integration to arbitrary $r$ is the sole live path to unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.

**Audit B Status:** Complete. All 5 standalone verifiers and JSON receipts are archived in `/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase3_audit/scripts/`.
