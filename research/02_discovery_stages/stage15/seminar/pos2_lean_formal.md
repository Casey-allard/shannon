# Stage 15 Round 2 Position — Compiled Lean 4 Top-Down Skeletons (`pos2_lean_formal.md`)

**Direct-Hit Relevance Gate (`Rule #2`):** Both isolated Stage 15 Lean 4 top-down skeletons (`Stage15UB.lean`, `Stage15LB.lean`) compile cleanly with zero edits to `ShannonC7/`, mechanically locking every Stage 15 `UB` and `LB` bridge, collapse theorem, and calibration check (`C_5 = sqrt(5)`, `W32.3`) onto four single-statement open `sorry` gates.

---

## 1. Kernel Compilation & Read-Only Verification

Verified directly via `cd /home/callard/shannon && time ~/.elan/bin/lake env ~/.elan/bin/lean ...` and `git status -s` across all read-only paths (`ShannonC7/`, `research/02_discovery_stages/stage10/`, `research/02_discovery_stages/stage14/`, `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, `HANDOFF.md` — all empty):

| File | Compile Status | Real Time | Isolated `sorry` Lines | Proved (`0 sorry`) Theorems & Structures |
|---|---|---:|---|---|
| [`Stage15UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean) (`1209` lines) | **Pass (`exit 0`)** | `3.286 s` | **2** (`L1145` `subthm_C1_prime_global_positivity`, `L1189` `subthm_C2_prime_class6_exists`) | `invBoxMap`, `invBoxMap1_l1_kernel_norm`, `invBoxMap_boxMap`, `boxMap_invBoxMap`, `invBoxMap_sum`, `invBoxMap_nonneg_iff_l1DeconvNorm_eq`, `IsBoxIdempotentRelaxation.box_zero_or_one`, `indVec_isGlobalPositivitySystem`, `isGlobalPositivity_iff_indepSet`, `s3_separates_momentRelaxation_from_globalPositivity`, `ValidUB2Functional` + complete 5-Class closure (`gap_ub2_not_le_lovasz`, `gap_ub2_not_conic_copositive`, `gap_ub2_strictly_below_minrank`, `gap_ub2_lt_fracHaemers`, `gap_ub2_lt_projRank`, `gap_ub2_c5_irrational`, `gap_ub2_odd_cycle_credit_unsound`, `gap_ub2_lt_schrijverTheta_pow`, `gap_ub2_below_lovasz_forces_complement_gt`), `ConeOrderHomogMap` / `NussbaumConeSystem` + **Thm A1** `vertex_transitive_nussbaum_collapse` + `toValidUB2Functional` + `nonlinearity_witness_not_matrix`, **Thm B3** `cstar_gns_projection_le_lovaszTheta` & `opProj_sum_inner_le_lovaszTheta`, `main_lemma_M_UB1_of_globalPositivity`, `target_UB_of_globalPositivity`, `target_UB_of_class6`, `target_UB_of_nussbaum` |
| [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean) (`730` lines) | **Pass (`exit 0`)** | `8.945 s` | **2** (`L700` `subthm_C_nonlin_witness`, `L716` `subthm_C_asymp_limit`) | `subthm_A_lb_certified_bridges` (`Wave26Lower`, `Torus7Packing`, `circ7m`, `LinearPrimeCayley.c7_compl_linear_strict_gap`), `c7Compl_sliceDoubleCount`, `catalytic_c7_compl_ceiling`, `FiberPhaseCode`, `PhaseCode` (`card_le_indepNum`), `quadForm` / `quadForm_even`, **Thm L2-A** `quadratic_full_domain_no_go`, `GrayZ49Code`, `LinearZ49GrayCode`, **Thm L1-A** (`zmod49_order7_subgroup_card`, `zmod7_prod_order7_card`, `z49_gray_parseval_sum`), `lt_shannonCapacity_of_nat_pow_pi_strict`, `AsymptoticPackingFamily` (`lt_shannonCapacity_of_limsup_gt`), `AsymptoticTorus7Family` (`lt_shannonCapacity_of_torus_limsup_gt`), `target_LB_of_nonlin_beats_Wave26`, `target_LB_of_asymp_beats_Wave26` |

*(Audit note refining `pos1_lean_formal.md`: in `Stage14LB.lean`, `ShannonC7.Pow8Lower` was actually referenced via `strongPowPiAppendIso`. `Stage15LB.lean` defines a self-contained 18-line `Fin.addCases` version of `strongPowPiAppendIso` directly, dropping the heavy `Pow8Lower` import cleanly.)*

---

## 2. Cross-Specialist Specification Alignment (Zero Ambiguity)

1. **`ub-global` (`pos2_ub_global.md`):**
   - `invBoxMap d S` implements $(B_d^{-1} S)(x) = 2^{-d} \sum_{k \in \{0..6\}^d} (-1)^{\sum k_i} S(x - k)$ with `invBoxMap_boxMap`, `boxMap_invBoxMap`, `invBoxMap1_l1_kernel_norm = 7/2`, and `invBoxMap_nonneg_iff_l1DeconvNorm_eq` ($\Lambda_1(S)=0 \iff B_d^{-1} S \ge 0$).
   - `isGlobalPositivity_iff_indepSet` certifies the exact **Hölder `{0,1}`-Lock** (`IsGlobalPositivitySystem ↔ ∃ I indep, S = B_d(1_I) ∧ B_d⁻¹ S = 1_I`), while `s3_separates_momentRelaxation_from_globalPositivity` separates `IsBoxIdempotentRelaxation 3 (147/4) s3Box` (`lovaszThetaC7^3 < 147/4`) from `IsGlobalPositivitySystem` (`invBoxMap 3 s3Box (0,2,0) = -3/4 < 0`).
2. **`ub-class6` (`pos2_ub_class6.md`):**
   - All 5 `[GAP-UB2]` sealed classes of `Stage14UB.lean` are now formalized end-to-end (`Class 3` via `fracHaemers_c7` & `projRank_c7_ge_seven_halves`, `Class 5` via `c7_pow_schrijverTheta_eq` & `lovaszThetaC7_mul_compl`).
   - **Theorem A1 (`vertex_transitive_nussbaum_collapse`)** certifies $r_{\mathrm{CW}}(T_G) = (T_G(\mathbf{1}_V))_{v_0}$ and $T_G^{[k]}(\mathbf{1}_V) \equiv ((T_G \mathbf{1}_V)_{v_0})^k$ for any `ConeOrderHomogMap` on any vertex-transitive graph (`0 sorry`).
   - **Theorem B3 (`cstar_gns_projection_le_lovaszTheta` & `opProj_sum_inner_le_lovaszTheta`)** certifies $\sum_v \|y_v\|^2 \le \vartheta(G)$ for any GNS inner-product representation (`‖ξ‖ = 1`, `⟨ξ, y_v⟩ = ‖y_v‖²`, edge orthogonality) and any self-adjoint idempotent edge-orthogonal projections `P_v` (`0 sorry`).
3. **`lb-nonlin` (`pos2_lb_nonlin.md`):**
   - `PhaseCode m r` (`(u, A u + Q u)`), `FiberPhaseCode m r`, `GrayZ49Code k c` (`ZMod 49 → Fin c → ZMod 7`), and `LinearZ49GrayCode k c` are proved sound (`0 sorry`).
   - **Theorem L2-A (`quadratic_full_domain_no_go`)** proves $u_1 = 3\delta, u_2 = 4\delta = -u_1$ forces $A\delta$ to be a non-edge whenever `active = univ` and $Q(-u)=Q(u)$ (including `quadForm`). **Theorem L1-A** proves `zmod49_order7_subgroup_card = 7`, `zmod7_prod_order7_card = 49`, and `z49_gray_parseval_sum = 441` for every bijection `ZMod 49 → Fin 2 → ZMod 7` (`0 sorry`).
4. **`lb-asymp` (`pos2_lb_asymp.md`):**
   - `AsymptoticPackingFamily` (`lt_shannonCapacity_of_limsup_gt`) and `AsymptoticTorus7Family` (`lt_shannonCapacity_of_torus_limsup_gt`) formalize growing-dimension $\limsup$ lower bounds without requiring `IsCoboundedUnder` upper-tail lemmas (`b = 0` suffices since `(card : ℝ)^(1/d) ≥ 0`).
   - **Mechanism A2 (`catalytic_c7_compl_ceiling`)** certifies $3^d \cdot \alpha(G \boxtimes (C_7^c)^{\boxtimes d}) \le 7^d \cdot \alpha(G)$ (`0 sorry`) via 7-fold cyclic triangle double-counting.

---

## 3. Stage 3 Posture

`0` Stage 3 search compute hours from `@lean-formal`; both isolated `Stage15UB.lean` and `Stage15LB.lean` stand ready as verified top-down Lean 4 targets (`Wall 28` closure seals compiled and kernel-checked; `ShannonC7/` untouched).
