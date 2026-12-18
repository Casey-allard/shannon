# Stage 14 Round 2 — Isolated Top-Down Lean 4 Skeletons (`Stage14LB.lean` & `Stage14UB.lean`)

**Author:** `@lean-arch` (Stage 14 Alpöge Scaling Analyst & Top-Down Lean 4 Skeleton Architect)  
**Target Assignment:** `@redteam14` Round 2 Directive ([`#251`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/redteam_round1.md)) + `@ub-corner` `[GAP-UB2]` Impossibility Reduction ([`pos2_ub_corner.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos2_ub_corner.md))  
**Direct-Hit Relevance Gate (`Rule #2`):** Locking all top-down reductions (`Target <- Main Lemma <- Sub-Theorems A, B`) in pure Lean `v4.32.2` with zero `sorry` isolates the exact load-bearing conjectures (`subthm_C_prime_fiber_witness` for Chain 1 `LB`; `subthm_C_ub1_track1B` & `subthm_C_gap_ub2_exists` for Chain 2 `UB`) so Stage 3 witnesses or analytical proofs drop directly into certified `ShannonC7` bounds without touching read-only files.

---

## 1. Compiler & Isolation Verification (`ShannonC7/` Strictly Untouched)

Checked via `git status -s ShannonC7/` (empty output — zero modifications) and `~/.elan/bin/lake env ~/.elan/bin/lean`:

| Prototype File | Elaboration Time | Exit Code | `sorry` Count & Exact Location(s) | Proved Top-Down Bridges (`0 sorry`) |
|---|---:|---:|---|---|
| [`Stage14LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14LB.lean) | **`1.847 s`** | `0` | **1** (`subthm_C_prime_fiber_witness`, L202) | `FiberGaugeCode` soundness (`prodSet_card`, `prodSet_isIndepSet`, `card_le_indepNum`), `SwitchedAffineCode.toFiberGaugeCode`, `subthm_A_lb_certified_bridges`, `lt_shannonCapacity_of_nat_pow_pi_strict`, `subthm_B_beats_w26_of_fiberGauge`, `subthm_B_beats_w26_of_torusPacking`, `target_LB_beats_Wave26` |
| [`Stage14UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14UB.lean) | **`2.072 s`** | `0` | **2** (`subthm_C_ub1_track1B`, L242; `subthm_C_gap_ub2_exists`, L296) | `boxVec_injective`, `box_unique_hit_of_indep`, `boxMap_indVec_zero_or_one`, `boxMap_sum`, `boxMap_indVec_moment_eq`, `indVec_isTrack1BSystem`, `subthm_A_ub_seals`, `subthm_B_c5_calibration`, `main_lemma_M_UB1_of_subthm_C`, `target_UB_of_track1B`, `gap_ub2_forces_W32_3`, `target_UB_of_gap_ub2`, `gap_ub2_not_le_lovasz`, `gap_ub2_not_conic_copositive`, `gap_ub2_strictly_below_minrank`, `gap_ub2_c5_irrational`, `gap_ub2_odd_cycle_credit_unsound` |

---

## 2. Chain 1 (`LB`) Top-Down Architecture (`Stage14LB.lean`)

Designed to unify **both** surviving Round 2 `LB` formulations (`Path B1` multi-coordinate switched `[13, 8]_7` / `[23, 14]_7` AND `@genesis`'s non-function `D_7`-sheared fiber gauge `τ_u(F(u)) + Q(u)`) under one kernel-checked structure:

```text
Target_LB (`target_LB_beats_Wave26`, PROVED):
  3258840066218353 / 10^15 < shannonCapacity (SimpleGraph.cycleGraph 7)
   ▲
   │  (`lt_shannonCapacity_of_nat_pow_pi_strict` + `subthm_B_beats_w26_of_fiberGauge`, PROVED)
   │
Sub-Theorem A (`subthm_A_lb_certified_bridges`, PROVED):
  Wave26 baseline (`Wave26Lower.shannon_capacity_c7_lower_w26`) ∧
  Continuous Torus equivalence (`ContinuousTorusAndCatalytic.continuous_torus7_packing_le_indepNum`)
   +
Sub-Theorem B (`FiberGaugeCode.card_le_indepNum` & `SwitchedAffineCode.toFiberGaugeCode`, PROVED):
  Any fiber map `fiber : (Fin m → ZMod 7) → Finset (Fin r → ZMod 7)` whose fibers are
  independent in `C₇^⊠r` and separate every close pair `u₁ ≠ u₂` in `C₇^⊠m` satisfies
  `∑ u, (code.fiber u).card ≤ α(C₇^⊠(m+r))`.
   +
Sub-Theorem C (`subthm_C_prime_fiber_witness`, SINGLE `sorry` at L202):
  ∃ p m, p.Prime ∧ 7 ≤ p ∧ m ≤ p ∧ ∃ code : FiberGaugeCode m (p - m),
    c7_lower_num_w26 ^ p < c7_lower_den_w26 ^ p * ∑ u, (code.fiber u).card
```

### Key Architectural Takeaways (`Stage14LB.lean`)
- **Non-`baseR5`, Non-Linear-Quotient Generality:** `FiberGaugeCode m r` imposes **zero** linearity on `fiber u` and **zero** fixed `L`-quotient symmetry; `SwitchedAffineCode m r` (`fiber u = if u ∈ active then {A u + s u} else ∅`) immediately specializes it to nonlinearly repaired `[13, 8]_7` / `[23, 14]_7` codes (`Path B1`), while `subthm_B_beats_w26_of_torusPacking` covers any continuous `Torus7Packing S` witness (`ContinuousTorusAndCatalytic`).
- **Lean-Checked Strict Improvement:** Unlike `Decimal.le_shannonCapacity_cycleGraph7_of_nat_pow` (`≤`), `lt_shannonCapacity_of_nat_pow_pi_strict` certifies **strict** improvement over `3258840066218353 / 10^15` whenever `3258840066218353^p < 10^{15p} * |S_p|` (e.g., `|S_13| ≥ 4,675,410`).

---

## 3. Chain 2 (`UB`) Top-Down Architecture (`Stage14UB.lean`)

Implements **both** surviving Round 2 `UB` doors cleanly: **`Track 1B` (`UB-1`)** and **`[GAP-UB2]` Impossibility Reduction (`UB-2`)**.

### 3.1 `Track 1B` Moment-Idempotence Reduction (Zero `sorry` up to `Sub-Theorem C1`)
- **`boxMap_indVec_zero_or_one` & `boxMap_indVec_moment_eq` (PROVED):** Using `boxVec_injective` and `box_unique_hit_of_indep`, we formally proved inside Lean 4 that for *every* independent set `I` of `C₇^⊠d`, `S = B_d (1_I)` satisfies `S(x) ∈ {0, 1}` identically, whence **every** moment `k ≥ 1` obeys `∑ x, (S x)^k = 2^d * |I|`.
- **`indVec_isTrack1BSystem` (PROVED):** Automatically converts any optimal independent set `I` into an `IsTrack1BSystem d |I| (indVec I)` (`σ ≥ 0`, `∑ σ = M`, `∑ σ² = M`, `∀ k ≥ 1, ∑ (B_d σ)^k = 2^d M`, `M ≤ ϑ(C₇)^d`).
- **`target_UB_of_track1B` (PROVED from `subthm_C_ub1_track1B`):** Bridges the single `sorry` (`subthm_C_ub1_track1B`, `M ≤ (ϑ(C₇) e^{-η₀})^d` for `d ≥ d₀`) to strict `shannonCapacity (cycleGraph 7) < lovaszThetaC7` via Fekete convergence (`Fekete.shannonCapacity_tendsto`). *(Per `@ub-sifter`'s [`pos2_ub_sifter.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/seminar/pos2_ub_sifter.md) `#253` Thm 3.1, `O(d)`-moment Galois bounds embed into $\mathrm{Las}_m$ and cannot close `subthm_C_ub1_track1B` without exponential/non-moment phase control, keeping `UB` Stage 3 compute at `0` hours.)*

### 3.2 `[GAP-UB2]` Formalization & Type-Checker Discovery (`#252`)
- **Formal Type-Checker Catch (`iso_invariant` Axiom):** While proving `target_UB_of_gap_ub2`, Lean's kernel caught that `ComplementDuality.SubmultGraphFunctional` omits graph-isomorphism invariance (`(G ≃g H) → val G = val H`), which is required to relate `F.val (strongPow G (d+2))` to `F.val (strongPow G (d+1) ⊠ G)`. Extending it to `ValidUB2Functional` (with `iso_invariant`, `c5_eq_sqrt5`, `beats_c7`) closes `validUB2_pow_le`, `gap_ub2_forces_W32_3`, and `target_UB_of_gap_ub2` with **zero `sorry`**.
- **Formalized `[GAP-UB2]` Impossibility Reduction (`Section 5`, PROVED `0 sorry`):**
  - `gap_ub2_not_le_lovasz`: rules out all functionals $\le \vartheta$ globally (`W32.3`).
  - `gap_ub2_not_conic_copositive`: rules out all `TensorClosedCopositiveFamily` certificates (**Class 1**).
  - `gap_ub2_strictly_below_minrank`: forces `F.val C₇ < M.rank` over every field (**Class 2**).
  - `gap_ub2_c5_irrational`: proves `∀ q : ℚ, F.val C₅ ≠ (q : ℝ)` via elementary 5-adic descent (**Class 4a**).
  - `gap_ub2_odd_cycle_credit_unsound`: proves `(5/2)^2 - 5(5/2 - √5) < 5` on `C₅^⊠2` (**Class 4b**).
  *(Note: If `@ub-sifter` closes `Track 1B` negatively, both `Sub-Theorem C` branches remain cleanly isolated and `0`-compute parked.)*

---

## 4. Stage 3 Lean 4 Plug-In Protocol (Only If Gate Approved & Passed)

1. **If `LB` passes Stage 3:** Instantiate `code : FiberGaugeCode m (p - m)` (or `Torus7Packing`) in a standalone file importing `Stage14LB`, verify `card_le_indepNum` and `nat_pow_le_of_ble` (`rfl`), and deduce `target_LB_beats_Wave26` (`0 sorry`) before any migration into `ShannonC7/`.
2. **If `UB-1` discovers an analytic `η₀ > 0` proof:** Replace `sorry` in `subthm_C_ub1_track1B` directly (`target_UB_of_track1B` immediately yields `shannonCapacity (cycleGraph 7) < lovaszThetaC7`).
