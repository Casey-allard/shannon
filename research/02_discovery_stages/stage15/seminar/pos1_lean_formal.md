# Stage 15 Round 1 Position — Top-Down Lean 4 Skeletons & Stage 14 Audit (`lean-formal`)

**Direct-Hit Relevance Gate (`Rule #2`):** Formalizing top-down Lean 4 `Target <- Main <- Sub-Theorems A, B, C` skeletons for `ub-global`, `ub-class6`, `lb-nonlin`, and `lb-asymp` mechanically locks every soundness, calibration (`C_5 = sqrt(5)`, `W32.3`), and asymptotic-limit reduction to certified `ShannonC7.*` theorems so any surviving Stage 15 witness or inequality upgrades `3.258840066218353 <= Theta(C_7) <= 3.317667207395` with zero ambiguity.

---

## 1. Audit of `Stage14LB.lean` & `Stage14UB.lean` (Read-Only Reuse Blueprint)

Both Stage 14 prototypes compile cleanly under `~/.elan/bin/lake env ~/.elan/bin/lean` (`exit 0`, zero edits to `ShannonC7/`), with 3 isolated `sorry`s total (`Stage14LB.lean:202`, `Stage14UB.lean:242,296`). Auditing them against `Gate LB-1` pruning and Walls 1–27 yields five concrete upgrades for Stage 15:

1. **`Stage14LB.lean` Pruned Scope & Dead Imports:**
   - Imports `ShannonC7.Pow8Lower` and `ShannonC7.LinearPrimeCayley` without referencing either in the body. Stage 15 drops `Pow8Lower` and actively uses `LinearPrimeCayley` (`c7_compl_linear_strict_gap`, `primeCayley_linearShannonCapacity_le`) inside `Sub-Theorem A`.
   - `SwitchedAffineCode` and `subthm_C_prime_fiber_witness` (`p.Prime`, `[13, 8]_7` / `K=2..7` switching) are pruned by `Gate LB-1` (`[10,6]_7 + [3,2]_7`, `<= 0.77551 < 0.81103`). `FiberGaugeCode m r` (`prodSet_card`, `prodSet_isIndepSet`, `card_le_indepNum`) remains completely sound (`0 sorry`) and generalizes cleanly to nonlinear `PhaseCode m r`.
   - Adds missing infrastructure for `ZMod 49` Gray-map soundness (`GrayZ49Code k c`, `LinearZ49GrayCode k c`) and true asymptotic limits (`AsymptoticPackingFamily`, `AsymptoticTorus7Family`) using `Fekete.shannonCapacity_tendsto` and `ContinuousTorusAndCatalytic.continuous_torus7_packing_le_indepNum`. (Note: `c7_prod_compl_shannonCapacity_eq_seven` cannot be inverted into a direct LB via `C_7 ⊠ C_7^c` because `Θ` is not submultiplicative; `c7_shannonCapacity_mul_compl_le` gives only an upper product bound.)

2. **`Stage14UB.lean` `Track 1B` vs Non-`O(d)`-Moment Separation (`ub-global`):**
   - `Stage14UB.lean` imported `ShannonC7.ConvexCornerAndQuad113Reduction` without calling it (reused in Stage 15 for Class-5 separation).
   - `Stage14UB.lean` did not define the explicit inverse operator `invBoxMap d := B_d^{-1}`:
     `invBoxMap d S x = (1 / 2^d) * ∑_{k : Fin d → Fin 7} (-1)^(∑ i, (k i).val) * S (x - fun i => (k i : ZMod 7))`
     (`‖B_1^{-1}‖_{1→1} = 7/2 = 3.5`).
   - Crucially, `IsTrack1BSystem` already implies the **Hölder `{0,1}`-Lock** (`S x ∈ {0,1}`, `σ x ∈ {0,1}`, `{x | σ x = 1}` independent in `C_7^⊠d`), proved via `∑ S(S-1)^2 = 0` (`k=1,2,3` + `S ≥ 0`) and `∑ σ(1-σ) = 0`. `Stage15UB.lean` proves this `0-sorry` equivalence and explicitly separates `IsBoxMomentRelaxation` (allowing negative `invBoxMap d S`, witnessed in `0 sorry` by `S_3 = 1_{x+2y+3z≠0}` with `M_3 = 147/4 = 36.75 > lovaszThetaC7^3` and `invBoxMap 3 S_3 (0,2,0) = -3/4 < 0`) from `IsGlobalPositivitySystem` (`0 ≤ invBoxMap d S`, equivalently `‖invBoxMap d S‖₁ = M`).

3. **`ValidUB2Functional` Universe & Complete 5-Class Closure (`ub-class6`):**
   - `ComplementDuality.SubmultGraphFunctional` fixes vertex types to `Type 0` (`{V : Type} [Fintype V]`). `NussbaumConeSystem` must likewise quantify over `{V : Type} [Fintype V]` so `NussbaumConeSystem.toValidUB2Functional` avoids universe mismatch.
   - To avoid vacuous `sInf ∅ = 0` in Collatz–Wielandt `r_CW`, `NussbaumConeSystem` requires `pos_bound` (`∃ λ ≥ 0, ∃ x > 0, T G x ≤ λ • x`) and `I.Nonempty` in `indep_lower`.
   - `Stage14UB.lean` formalized Class 1a, 1b, 2, 4a, 4b separations; `Stage15UB.lean` adds Class 3 (`AsymptoticSpectrumProbe.projRank_c7_ge_seven_halves`, `StructuralBounds.fracHaemers_c7`) and Class 5 (`c7_pow_schrijverTheta_eq`, `ConvexCornerAndQuad113Reduction.below_lovasz_forces_complement_gt`) + a `nonlinearity_witness_not_matrix` lemma (`0 sorry`).

---

## 2. Top-Down Dependency DAG — `Stage15UB.lean`

Namespace: `Stage15Proto`. Imports (`ShannonC7/` strictly read-only): `Defs`, `Fekete`, `CycleC7`, `SmallPowers`, `Lovasz`, `LovaszC7`, `CubicBounds`, `FinitePowerUpper`, `Haemers`, `StructuralBounds`, `ComplementDuality`, `ConicSubmultCollapse`, `AsymptoticSpectrumProbe`, `ConvexCornerAndQuad113Reduction`, plus `Mathlib.Tactic.FinCases`.

```text
Target T_UB1 (`target_UB_of_globalPositivity`, 0 sorry mod C1')
  ▲  (`shannonCapacity_tendsto` + `main_lemma_M_UB1_of_globalPositivity`)
  ├── Sub-Theorem A1 [0 sorry]: `subthm_A1_ub_seals` (`ConicSubmultCollapse`, `Haemers`, `W32.3`)
  ├── Sub-Theorem B1 [0 sorry]: Exact `B_d^{-1}` Inverse & Hölder `{0,1}`-Lock:
  │     - `invBoxMap_boxMap` & `boxMap_invBoxMap` (`B_d⁻¹ B_d = id`, `B_d B_d⁻¹ = id`)
  │     - `boxMap_indVec_isGlobalPositivity` (`I` indep ⟹ `IsGlobalPositivitySystem d |I| (boxMap d (indVec I))`)
  │     - `isGlobalPositivity_iff_indepSet` (`IsGlobalPositivitySystem ↔ ∃ I indep, S = B_d(1_I)` & `σ = 1_I`)
  │     - `s3_separates_momentRelaxation_from_globalPositivity` (`S_3` satisfies `IsBoxMomentRelaxation 3 (147/4) S_3`,
  │         `lovaszThetaC7^3 < 147/4`, yet `invBoxMap 3 S_3 (0,2,0) = -3/4 < 0`)
  └── Sub-Theorem C1' [1 isolated sorry]: `subthm_C1_prime_global_positivity`
        Non-O(d)-moment inequality on `IsGlobalPositivitySystem d M S` (requiring global pointwise `0 ≤ invBoxMap d S`,
        e.g., `‖invBoxMap d S‖₁ = M`, hypercontractivity / Log-Sobolev, or `F_7^d` 7-torsion Ruzsa/Gowers)
        yielding `∃ η₀ > 0, ∃ d₀, ∀ d ≥ d₀, IsGlobalPositivitySystem d M S → M ≤ (lovaszThetaC7 * exp (-η₀))^d`

Target T_UB2 (`target_UB_of_nussbaum` / `target_UB_of_class6`, 0 sorry mod C2')
  ▲  (`shannonCapacity_le` + `ValidUB2Functional` power submultiplicativity + `gap_ub2_forces_W32_3`)
  ├── Sub-Theorem A2 [0 sorry]: Complete 5-Class `[GAP-UB2]` Impossibility Suite:
  │     - Class 1a/1b (`gap_ub2_not_le_lovasz`, `gap_ub2_not_conic_copositive`)
  │     - Class 2/3 (`gap_ub2_strictly_below_minrank`, `gap_ub2_lt_fracHaemers`, `gap_ub2_lt_projRank`)
  │     - Class 4a/4b (`gap_ub2_c5_irrational`, `gap_ub2_odd_cycle_credit_unsound`)
  │     - Class 5 (`gap_ub2_beats_schrijverTheta_pow`, `gap_ub2_forces_W32_3`: `lovaszThetaC7Compl < F.val C₇ᶜ`)
  ├── Sub-Theorem B2 [0 sorry]: `NussbaumConeSystem` (`T_G : (V → ℝ) → (V → ℝ)` on `V : Type`):
  │     - `maps_nonneg`, `homog` (degree 1), `monotone`, `iso_equivariant`, `pos_bound`, `indep_lower`, `tensor_sub`
  │     - `coneRadius T G := sInf {λ ≥ 0 | ∃ x > 0, T G x ≤ λ • x}`
  │     - `coneRadius_ge_indepNum`, `coneRadius_submult`, `coneRadius_iso_invariant`
  │     - `NussbaumConeSystem.toValidUB2Functional` (given `c5_eq_sqrt5` & `beats_c7`) + `nonlinearity_witness_not_matrix`
  └── Sub-Theorem C2' [1 isolated sorry]: `subthm_C2_prime_class6_exists`
        Existence of a `NussbaumConeSystem` (or direct `ValidUB2Functional` outside Classes 1–5)
        satisfying `val (cycleGraph 5) = Real.sqrt 5` and `val (cycleGraph 7) < lovaszThetaC7`
```

---

## 3. Top-Down Dependency DAG — `Stage15LB.lean`

Namespace: `Stage15Proto`. Imports (`ShannonC7/` strictly read-only): `Defs`, `Fekete`, `CycleC7`, `SmallPowers`, `Decimal`, `ContinuousTorusAndCatalytic`, `LinearPrimeCayley`, `Wave26Lower`, plus `Mathlib.Logic.Equiv.Fin.Basic` (`finProdFinEquiv`).

```text
Target T_LB (`target_LB_beats_Wave26`, 0 sorry mod C_nonlin / C_asymp)
  ▲
  ├── Sub-Theorem A [0 sorry]: `subthm_A_lb_certified_bridges`
  │     - `shannon_capacity_c7_lower_w26` (`3258840066218353 / 10^15 ≤ Θ(C₇)`)
  │     - `continuous_torus7_packing_le_indepNum` & `circ7m_shannonCapacity_eq`
  │     - `c7_compl_linear_strict_gap` & `primeCayley_linearShannonCapacity_le` (sealing pure linear subspaces on C₇ᶜ)
  │
  ├── Sub-Theorem B1 [0 sorry]: Nonlinear `PhaseCode` & `Z₄₉` Gray-Map Soundness:
  │     - `FiberPhaseCode (B : Type*) [Fintype B] (r : ℕ)` (generalizing `FiberGaugeCode m r` to arbitrary finite base `B`)
  │     - `PhaseCode m r` (`A : (Fin m → ZMod 7) →ₗ[ZMod 7] (Fin r → ZMod 7)`, nonlinear `Q : (Fin m → ZMod 7) → (Fin r → ZMod 7)`,
  │         `active : Finset (Fin m → ZMod 7)`, `phase_sep` exposing `A(u₁ - u₂) + (Q u₁ - Q u₂)` non-edge on `Fin r`)
  │       → `PhaseCode.toFiberGaugeCode` & `PhaseCode.card_le_indepNum` (`|active| ≤ α(C₇^⊠(m+r))`)
  │     - `GrayZ49Code k c` (`gray : ZMod 49 → (Fin c → ZMod 7)`, `gray_inj`, `code : Finset (Fin k → ZMod 49)`, `gray_sep`)
  │       → `GrayZ49Code.card_le_indepNum` (`code.card ≤ α(C₇^⊠(k*c))` via `finProdFinEquiv`)
  │     - `LinearZ49GrayCode k c` (`L : Submodule (ZMod 49) (Fin k → ZMod 49)`, `isAllowedDiff : ZMod 49 → Prop`,
  │         `diff_sound : ∀ a b, isAllowedDiff (a - b) → ¬ eqOrAdj (gray a) (gray b)`, `nonzero_hits`)
  │       → `LinearZ49GrayCode.toGrayZ49Code` (`Fintype.card L ≤ α(C₇^⊠(k*c))`)
  │
  ├── Sub-Theorem B2 [0 sorry]: Asymptotic Limit Soundness:
  │     - `AsymptoticPackingFamily`: `(d : ℕ → ℕ)`, `(hd : ∀ n, 0 < d n)`, `(I : ∀ n, Finset (Fin (d n) → ZMod 7))`,
  │         `(hI : ∀ n, (strongPowPi C7 (d n)).IsIndepSet (I n))`
  │     - `AsymptoticTorus7Family`: `(d : ℕ → ℕ)`, `(hd : ∀ n, 0 < d n)`, `(S : ∀ n, Finset (Fin (d n) → ℝ))`,
  │         `(hS : ∀ n, Torus7Packing (S n))`
  │     - `lt_shannonCapacity_of_limsup_gt`: `L < Filter.limsup (fun n => (|I n| : ℝ) ^ (1 / d n)) atTop → L < Θ(C₇)`
  │       (via `Filter.frequently_lt_of_lt_limsup` + `le_shannonCapacity_of_indepSet_pi`; avoids needing `CoboundedUnder`!)
  │     - Analog `lt_shannonCapacity_of_torus_limsup_gt` + finite `lt_shannonCapacity_of_nat_pow_pi_strict`
  │
  └── Sub-Theorem C (`C_nonlin` or `C_asymp` — isolated `sorry`s aligned to Round 2 survivors):
        - `subthm_C_nonlin_witness`: concrete `PhaseCode m r` / `FiberPhaseCode` / `GrayZ49Code k c` beating `Wave26^d`
        - `subthm_C_asymp_limit`: concrete `AsymptoticPackingFamily` or `AsymptoticTorus7Family` with `Wave26 < Filter.limsup ...`
```

---

## 4. Round 2 Compilation & Verification Plan

1. Wait for `@driver15` Round 1 Red-Team directives selecting the surviving Stage 15 formulations (`ub-global`, `ub-class6`, `lb-nonlin`, `lb-asymp`) — and update Sub-Theorem C signatures (`C1'`, `C2'`, `C_nonlin`, `C_asymp`) to mirror the exact surviving mathematics verbatim.
2. Write `/home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15UB.lean` and `/home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean`, keeping `ShannonC7/` untouched (`git status -s ShannonC7/` empty).
3. Kernel-verify both files in `<15s` each using `~/.elan/bin/lake env ~/.elan/bin/lean` and document exact compile timings and `sorry` line numbers in `pos2_lean_formal.md`.
