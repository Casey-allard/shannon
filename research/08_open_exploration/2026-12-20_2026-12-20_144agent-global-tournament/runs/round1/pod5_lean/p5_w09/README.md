# p5_w09 — Standalone Lean 4.32.2 Formalization of `Ψ_d = Φ_d + E_edge`

**Status:** `proved (Lean)` (foundation module; **not** an all-`d` `Θ(C₇)` or `Φ_d` upper-bound candidate).  
**Canonical staging module:** `runs/round1/pod5_lean/staging/OptimalFacePsi.lean` (SHA-256 `529ed971f1f20f5d0af7e06985bf4dbb7966d2a991c0236601a68a578d046f30`, identical copy in this directory).

## What Is Proved (Pure Lean 4.32.2, `Init` Only)

Verified by `/opt/homebrew/bin/lean OptimalFacePsi.lean` with exit code `0`, zero warnings, zero errors, zero external imports, zero `sorry`, zero `admit`, zero `native_decide`, and standard axioms only (`[propext, Classical.choice, Quot.sound]`; `rawEdgeEnergy_nonneg` uses only `[propext, Quot.sound]`):

1. **Exact clique-overlap kernel (`overlapCount_eq`, all `d : Nat`):**
   For `a, b ∈ ℤ₇ᵈ`, `|{v ∈ ℤ₇ᵈ : v - a ∈ {0,1}ᵈ ∧ v - b ∈ {0,1}ᵈ}|` equals `2ᵈ` if `a = b`, `2^{d - hamDist(a,b)}` if `a ~ b` in `C₇^⊠ᵈ`, and `0` otherwise.
2. **Exact integer / scaled-vector decomposition (`sum_sq_cliqueSum_eq`, all `d : Nat`):**
   For `y_v := (1_{0,1}^d * x)_v = ∑_{k ∈ {0,1}ᵈ} x_{v - k}`,
   `∑_v y_v² = 2ᵈ ∑_a x_a² + rawEdgeEnergy d x`, where
   `rawEdgeEnergy d x = ∑_{a ~ b in C₇^⊠ᵈ} 2^{d - hamDist(a,b)} x_a x_b`.
3. **Nonnegativity & independent-set equivalence (`rawEdgeEnergy_nonneg`, `rawEdgeEnergy_eq_zero_iff_indep`):**
   For `x ≥ 0`, `rawEdgeEnergy d x ≥ 0`, and `rawEdgeEnergy d x = 0 ↔ IsIndepSetC7Pow d (fun v => x v ≠ 0)` (equivalently `0 < x v`).
4. **Explicit `d = 1` specialization (`sum_sq_cliqueSum_d1`):**
   `∑ y_v² = 2 ∑ x_v² + 2 ∑_{i ∈ ℤ₇} x_i x_{i+1}`.
5. **Finite-support sparse interface (`FinSuppInt.finSupp_decomp`, `FinSuppInt.finSupp_edgeEnergy_eq_zero_iff_indep`):**
   Exact equivalence between `Nodup`-keyed sparse support sums and full `ℤ₇ᵈ` sums for all `d : Nat`.
6. **Self-contained exact rationals `RatQ` and `P_d(ρ)` theorems (all `d : Nat`, all `ρ > 0`):**
   - `psiD_eq_phiD_add_edgeD`: `Ψ_d(x) = Φ_d(x) + E_edge(x)` where `Ψ_d = (∑ y_v²)/(2ρ)ᵈ`, `Φ_d = (∑ x_a²)/ρᵈ`, `E_edge = rawEdgeEnergy/(2ρ)ᵈ`.
   - `edgeD_nonneg` & `edgeD_eq_zero_iff_indep`: for `x ≥ 0`, `E_edge(x) ≥ 0` and `E_edge(x) = 0 ↔ supp(x)` is an independent set of `C₇^⊠ᵈ`.
   - `x_le_one_of_Pd`: `x ≥ 0` and `y ≤ 1` imply `x ≤ 1`.
   - `psiD_le_one_of_Pd` & `psiD_eq_one_iff_boolean_y`: on `P_d(ρ)` (`x ≥ 0`, `y ≤ 1`, `∑ x = ρᵈ`), `Ψ_d(x) ≤ 1` with equality iff every `y_v ∈ {0, 1}`.
7. **Kernel-checked finite witnesses (`d = 1, 2`):**
   - `C₇¹`: `indep3_d1` (`{0,2,4}`: `∑ x²=3, E_raw=0, ∑ y²=6`), `adjPair_d1` (`{0,1}`: `2, 2, 6`), `uniform3_d1` (`x≡3`: `63, 126, 252`).
   - `C₇²`: `indep10_d2` (10-set: `10, 0, 40`, with `indep10_d2_is_indep`), `axisPair_d2` (`hamDist=1`: `2, 4, 12`), `diagPair_d2` (`hamDist=2`: `2, 2, 10`).

## What Is Only Numerical

- `script.py` also cross-checks the `d = 1` `P_1(ϑ)` point in float64 (`max Φ₁ ≈ 0.491760`, `Ψ₁ ≈ 0.949668`, `E_edge ≈ 0.457908`, matching `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5). All witness and random `d = 1, 2, 3` checks in `output.json` use exact `fractions.Fraction` arithmetic.

## What Was Not Claimed / Closest Closed Buckets

- **Not a candidate (`is_candidate: false`, `gate_passed: false`):** does not certify `Φ_d < 1` for all `d` and does not improve `Θ(C₇) ≤ 3.3176672073940954`.
- **Closest buckets:** Bucket 20 (`l_∞` & degree-2/Shor Optimal-Face Booleanity), Bucket 21 (pure `g`-Parseval water-filling), Bucket 25 (RLT-2+Shor+edge-zero). None of those relaxations are used here; this module strictly formalizes the exact underlying algebraic identity on physical-space nonnegative vectors `x ≥ 0`.
