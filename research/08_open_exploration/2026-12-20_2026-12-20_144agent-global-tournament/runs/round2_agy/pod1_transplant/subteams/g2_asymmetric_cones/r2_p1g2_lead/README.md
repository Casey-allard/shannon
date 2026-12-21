# `r2_p1g2_lead` — Synthesis of Pod 1 / `g2_asymmetric_cones` (`r2_p1g2_w1..w5`)

**Pod:** `pod1_transplant` | **Subteam:** `g2_asymmetric_cones`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false` — **0 viable Species 2 candidates**, **0 proof-verified survivors**)  
**Environment:** Python 3.15 (`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`), `CUDA_VISIBLE_DEVICES=""`  
**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

---

## 1. Worker Audit & Exclusion Compliance (`r2_p1g2_w1..w5`)

All 5 worker directories pass schema, file-existence, valid-status, and `closest_buckets ⊆ {1..37}` checks (`output.json: worker_audit`). No worker re-proposed a closed Bucket 29–37 family, `p2_w11`, `T4-SHEARER-TC-1118`, or single-vertex `P_3^d` Lovász-field `Φ_I(x)` as a candidate; `w2` uses Bucket 27 `θ_3` strictly as a non-candidate diagnostic, and `w4` tests Bucket 29 `B_5^*`-unpinning strictly as refutations.

| Worker | Focus | Status | `is_candidate` / `gate_passed` | `closest_buckets` | Gate v8 Result |
|---|---|---|---:|---|---|
| `r2_p1g2_w1` | Fractional Hadamard-power cone `K_1.40(n) = conv({X ∈ S_+^n ∩ R_+^{n×n} : X^{∘1.40} ⪰ 0})` | `refuted` | `false / false` | `[3, 10, 15, 24]` | **50/56 pass, 6 fail** (re-run verified identically) |
| `r2_p1g2_w2` | Non-polar-paired corners breaking Bucket 36 polar-reciprocal law + `K_2 ⊠ C_7` / `Cbar_7 ⊔ K_1` / `Paley(17)` checks | `killed` | `false / false` | `[1, 3, 10, 27, 36, 37]` | `0/24` (`F1`); `F2`, `F3` decoys expose Gate v8 loophole (`41/41` numeric) |
| `r2_p1g2_w3` | Non-self-dual minor / copositive / `S_+`-incomparable cones (`S_{+,k}`, `+J`, `∩ N_n ∩ M_7(3)`, `SPN_3`, `Parrilo K_n^{(1)}`, `sector-CP_α^{RLT}`, `K_{Had,1/2}`) | `refuted` | `false / false` | `[10, 24, 31]` | No manifest; all families fail Gate v8 |
| `r2_p1g2_w4` | 7 tensor-product-invariant gauges unpinning `B_5^*` (Bucket 29) + non-sym dual `ρ` / oriented nuclear / Hadamard dual op-norm | `killed` | `false / false` | `[3, 13, 15, 23, 29]` | No manifest; all 7 families killed |
| `r2_p1g2_w5` | Minimal `Cbar_7 ⊔ K_1` & `Paley(17)` dual-corner constraints (stress-test / refutation of `POD1C`) | `refuted` | `false / false` | `[1, 3, 37]` | No manifest; `12/12` `CLARABEL` receipts |

**Gate v8 on viable Species 2 candidates:** **0 viable Species 2 candidates** exist in `g2_asymmetric_cones`. We independently re-ran Gate v8 (`2026-12-20-v8`) on `r2_p1g2_w1/manifest.json` → [w1_gate_recheck.json](w1_gate_recheck.json): exact match (`exit_code: 2`, `50/56` pass, `6` failed: `gate1.submultiplicative.C7_sq` `11.006916 > 10.898331`, `gate1.submultiplicative.C9_sq` `19.010381 > 18.835342`, `gate1.submultiplicative.C7_x_Cbar7` `7.0 > 6.965386`, `gate3.Cbar7_above_vartheta` `2.109916`, `complement_duality.C7_Cbar7` `6.965386 < 7`, `complement_duality.C9_Cbar9` `8.958470 < 9`; `CLARABEL` receipt clean: `19` problems, `min_dual_eig = -5.299e-10`, `max_eq_residual = 4.110e-9`, `duality_gap = 8.088e-9`).

---

## 2. Unified Classification: Proved / Exact / Numerical / Killed

### Proved (Written Proofs — Synthesized Structural Barriers)
1. **Sub-PSD / Super-PSD Sandwich Kill (`w1`, `w3`):** In the Lovász primal `max{⟨J,X⟩ : Tr(X)=1, X_E=0, X ∈ K_n}` with `CP_n ⊆ K_n`:
   - If `K_n ⊆ S_+^n` (dual `K_n^* ⊇ S_+^n`), then `φ_K(G) ≤ ϑ(G)` for all `G`, so `φ_K(C_7) < ϑ(C_7)` forces `φ_K(C_7)φ_K(Cbar_7) < ϑ(C_7)ϑ(Cbar_7) = 7` (killing ComplementDuality on `Δ ⊂ C_7 ⊠ Cbar_7`).
   - If `K_n ⊇ S_+^n` (dual `K_n^* ⊆ S_+^n`), then `φ_K(C_7) ≥ ϑ(C_7)` (killing Gate 3).
   - **Consequence:** Any viable matrix-cone functional beating `ϑ(C_7)` **must be incomparable with `S_+^n`** (neither `K_n ⊆ S_+^n` nor `S_+^n ⊆ K_n`).
2. **Exact convex-hull face reduction for `K_α` (`w1`, lead-checked):** Because `X ∈ S_α(n)` is entrywise `≥ 0`, `X_E = 0` is a face of `conv(S_α(n))`, so `φ_{K_α}(G) = φ_{S_α}(G)` identically.
3. **Odd-polygon non-self-dual split-face theorem (`w1`):** For `P_m ⊂ R^3` (`m ≥ 4`), `u ∈ P_m, v ∈ P_m^*, ⟨u,v⟩=1, I - uv^T ∈ Pos(P_m)` forces `v = 0`.
4. **Generalized Bucket 36 polar-paired reciprocal law (`w2`, repaired):** `E(C_7^2) = 196`, `E(Cbar_7^2) = 588`, `Mixed = 392` (`sum = 1176`), so `Cbar_7^2 ⊂ comp(C_7^2)` (identity gives co-homomorphism `comp(C_7^2) ≤ Cbar_7^2`, hence `f(comp(C_7^2)) ≤ f(Cbar_7^2)`). Any polar-paired (`C(Gbar) = C(G)^∘`), valid, monotone, Kronecker-closed corner obeys `R(C_7) := (f(C_7^2)/f(C_7)^2)(f(Cbar_7^2)/f(Cbar_7)^2) ≥ 1`, hence `R(C_7) = 1`. Dropping polarity to `f(C_7)f(Cbar_7) = 7(1+δ)` yields the slack floor `R(C_7) ≥ (1+δ)^{-2}`.
5. **Primal-Multiplicative Supermultiplicativity Dichotomy (`w4`):** Any `⊗`-multiplicative gauge `γ(B_1 ⊗ B_2) = γ(B_1)γ(B_2)` with `γ(B_I) = 1` on rank-1 independent-set matrices makes `Ψ(G) = max_{B ∈ P(G)} Tr(JB)γ(B)` valid (`≥ α(G)`) **and supermultiplicative** (`Ψ(G ⊠ H) ≥ Ψ(G)Ψ(H)`). Also proved: `PF` dual collapses to `n - δ(G)`; oriented/skew nuclear-norm relaxations collapse to `ϑ(G)` via symmetric `B_G^*` / transposition average; any bijection `h: R → R` with `h(1)=1` maps `S_G^0` onto itself so `min_{X∈S_G^0} ‖h(J+X)‖_op = ϑ(G)`.
6. **Exact `POD1C` exclusion & minimal facets (`w5`, independently re-verified):**
   - For `H_8 = Cbar_7 ⊔ K_1`, all 7 off-diagonal `D_7` Pareto-maximal orbits (`sum_Cbar7 = 6, m_7 = 3`) decompose into 3 edges of `C_7` (verified `7/7`), reducing all of `C_7 ⊠ H_8` on `STAB(H_8)^∘` to the single facet `∑_{i=0}^6 b_i + 3b_7 ≤ 1/c`. Default-`TH(C_7 ∨ K_1)` gives `c·ϑ(C_7) = 1.0180261826 > 1` at `c = 0.30685` (`1.0180515582` at `1/Θ_{LB,Lean} = 1/3.258840066218353`; `1.0180513431` at `1/Θ_{LB,d700} = 1/3.2588407547461085`), and co-hom sum-cut violation `ϑ(C_7) - 1/c = 0.0587459103` (`0.0588271412` / `0.0588264526`). Repaired `TH`-slice cap: `λ_max = 0.8150709013` (`0.8148151908` / `0.8148173583`).
   - `Paley(17)` (`SRG(17,8,3,4)`, self-complementary via `x ↦ 3x mod 17`) embeds `H_6 = comp(C_5 + pendant)` (`[0,3,9,4,7,5]`, matching `Petbar` `[4,2,6,7,3,9]`). Closed-form `R^3` Lovász umbrella (`max_norm_err = 2.22e-16`, `max_edge_orth_err = 1.67e-16`, `b6_err = 0.0`, `gram_min_eig = -7.06e-17`) and dual matrix `Y` (`dual_Y_err = 4.44e-16`) prove `1 + √5 = 3.2360679775`, inducing `(1/√5)∑b_u + (1 - 2/√5)max b_u ≤ 1` on `C(C_7)` (beats uniform `Cbar_7` diagonal facet when `max b_u / ∑ b_u > 0.2532741428`).

### Exact / Computer-Assisted (Independently Verified in `script.py` → `output.json`)
- **Horn `H_5 ⊗ H_5` non-`⊗`-closure of `COP` (`w1`):** exact `Fraction` `-3/5` on `[2,9,11,18,20]`.
- **`B_5^*` uniqueness over `C^{5×5}` (`w4`):** `rank(K_sym_edges) = 5/6`, `rank(K_sym_edges+trace) = 6/6`, `rank(K_skew) = 3/3`.
- **Zero-conflict witnesses (`w4`, `w5`):** `I5 ⊂ C_5^2`, `I10 ⊂ C_7^2`, `I18 ⊂ C_9^2`, `Id7 ⊂ C_7 ⊠ Cbar_7`, `I_diag_7, I_diag_10 ⊂ C_7 ⊠ H_8`, `I7 ⊂ C_7 ⊠ Paley(17)` all verified `0` conflicts.
- **`K_49` partition & co-homomorphisms (`w2`, `w5`):** `196 + 588 + 392 = 1176`, `Cbar_7^2 ⊂ comp(C_7^2)`, `comp(C_7^2) ≤ Cbar_7^2`, `K_2 ⊠ C_7 ⇔ C_7`, `H_8 ≤ C_9, Pet, Paley(17)`, `Cbar_7, Petbar ≤ Paley(17)` all verified `true`.
- **Exact `S_{+,3}+J` and `S_{+,4}` closed forms (`w3`):** `S_{+,3}+J(C_n) = 5-n+√(2n^2-14n+25)` verified for `C_5, C_7, C_9, C_11, C_13` (`min_3x3_eig ≥ -9.87e-16`, `row_sum = 0`); `S_{+,4}(C_7) = 1+√5` at `b=2` (`min_4x4_eig = -7.70e-16`, `full_7x7_min_eig = -0.367807`); `S_{+,4}+J(C_9) = 9/√5` (`min_4x4_eig = -7.09e-16`, `full_9x9_min_eig = -0.650121`).
- **Lead `CLARABEL` receipts (`3/3` clean):** `theta_C7 = 3.3176672074` (`gap = 3.54e-11`, `min_dual_eig = -4.50e-11`, `eq_res = 2.89e-15`), `theta_Cbar7 = 2.1099162642` (`gap = 7.23e-12`, `min_dual_eig = -4.87e-12`, `eq_res = 1.11e-15`), `theta_C7vK1 = 3.3176672074` (`gap = 4.37e-11`, `min_dual_eig = -4.85e-11`, `eq_res = 2.11e-15`).
- **Conjecture bracketed numerically (`w1`, lead-checked):** `a_crit(B_{2k+1}^*) = k - 1` shows exact sign change across `(k-1) ± 1e-4` for `C_7 (2)`, `C_9 (3)`, `C_11 (4)`, `C_13 (5)` (`λ_min` at `1.40`: `C_5: +0.175093`, `C_7: -0.028204`, `C_9: -0.044606`, `C_11: -0.053007`, `C_13: -0.060407`).

### Numerical / Audit Notes (Transparent Caveats)
- **`w3` `S_{+,3}` failure count:** `w3` reports `22` failures; separating floating-point ties (`1e-10` level) leaves `14` substantive mathematical failures (plus `Cbar_7 ⊔ K_1`).
- **`w3` `S_{+,4}+J` solver statuses:** `C_7 = 3.236068` is `optimal`; `C_5, Cbar_7, P_6` returned `optimal_inaccurate` (exact `4×4` minor checks in `lead/script.py` certify `C_7` and `C_9`).
- **`w3` primal incomparable `S_{+,3} ∩ N_n ∩ M_7(3)`:** breaks the sub-PSD barrier (`C_7 = 3.0`, `Cbar_7 = 2.25 > ϑ(Cbar_7)`), but fails `C_5 = 2.111111 (19/9) < √5`, `P_6 = 3.427002 > 3`, and `C_7·Cbar_7 = 6.75 < 7`.
- **`w5` receipts:** on `lambda_max_slice_pod1c` and `System_A..C`, `min_dual_eig` records the PSD Gram variable's minimum eigenvalue (dual bound is analytic).

### Actionable Gate v8 Loophole Identified (`w2`, independently confirmed)
Clamped `alpha/omega`-branching decoys `F2` (`kp=0.02, km=0.02`) and `F3` (`gap_cbf_th_asym`, `2` configs) pass **`41/41`** Species 2 numeric checks in Gate v8 (`verify_candidate._checks_species2`, `failed_checks: []`) while violating `K_2 ⊠ C_7 = C_7` (`+0.045939` for `F2`) and `Cbar_7 ⊔ K_1 = Cbar_7 + 1` (`-0.017180` for `F2`). Recommend adding to Gate v9: (1) `f(K_2 ⊠ C_7) == f(C_7)`, (2) `f(Cbar_7 ⊔ K_1) == f(Cbar_7) + 1`, (3) `Cbar_7^2 ≥ 4` and `f(Cbar_7^2) ≤ f(Cbar_7)^2`.

### Killed
All matrix-cone, non-polar corner, minor/copositive/`S_+`-incomparable, and `B_5^*`-unpinning gauge families tested by `r2_p1g2_w1..w5` are **killed/refuted**. **Open target remaining for future asymmetric cones:** any Kronecker-closed cone **incomparable with `S_+^n`** (neither `⊆ S_+^n` nor `⊇ S_+^n`) containing `CP_n` that passes `C_5 ≥ √5`, `P_6 = 3`, `K_2 ⊠ C_7 = C_7`, `Cbar_7 ⊔ K_1 = Cbar_7 + 1`, `C_7·Cbar_7 ≥ 7`, and `Paley(17)`.

---

## 3. Files Written (`r2_p1g2_lead/`)
- `script.py` — Independent synthesis verification (worker audit, `w1..w5` proofs/witnesses/closed forms, Gate v8 loophole check, 3 `CLARABEL` receipts).
- `output.json` — Verified JSON output from `script.py`.
- `w1_gate_recheck.json` — Independent Gate v8 re-execution of `r2_p1g2_w1/manifest.json` (`50/56` pass, `6` fail).
- `submission.json` — Subteam lead submission record.
- `README.md` — This synthesis.
