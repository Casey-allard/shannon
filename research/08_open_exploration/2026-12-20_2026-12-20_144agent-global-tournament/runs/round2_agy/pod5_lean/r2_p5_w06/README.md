# `r2_p5_w06` — Exact `C_7 ⊠ Petbar` Pinch `1 + √5` Lean 4.32.2 Certificate

**Pod:** `pod5_lean`  
**Status:** `proved (Lean)` (`is_candidate: false`, `gate_passed: false`)  
**Lean module:** [PetbarPinch.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/PetbarPinch.lean)  
**Verifier:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w06/script.py) → [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w06/output.json), [compile.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w06/compile.log), [axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w06/axioms.log)

## Summary

Standalone pure Lean 4.32.2 (`Init`-only, zero imports, zero `sorry`/`admit`/`native_decide`/custom axioms) formalization (`1,542` lines, `154/154` theorems verified, **only** `{Quot.sound, propext}` — not even `Classical.choice`!) proving the exact closed-form dual matrix and orbit certificate for the `C_7 ⊠ Petbar` runner-up cross-graph pinch against Target (b)'s pyramid cap `K(r_0)` (Bucket 37 / `p2_w18`):

$$\vartheta(\mathrm{Pet}, w) = 1 + \sqrt{5} = 2\varphi \in (3.2360679774,\; 3.2360679775) < 3.258840 < \vartheta(C_7).$$

### Verification Result (`output.json`)
- **Compiler:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`
- **Compile:** exit code `0` in `21.116 s`, empty `stdout`, empty `stderr` (zero errors, zero warnings)
- **Axiom audit:** exit code `0` in `19.6884 s`, `154/154` theorems parsed, `used_axioms = ["Quot.sound", "propext"]`, `disallowed_axioms = {}`
- **Forbidden token hits:** `0` across all of `{import, sorry, admit, native_decide, axiom, unsafe, implemented_by, extern}`

## What Is Proved vs. Exact vs. Numerical vs. Killed

### Proved (Lean 4.32.2, pure kernel)
1. **Exact Golden Ring `Z[φ]` and Quadratic Field `Q(√5)`:**
   - Full commutative ring axioms for `Zphi` (`a + b·φ`, `φ² = φ + 1`, `√5 = 2·φ - 1`).
   - Irrationality of `√5` (`int_sq_ne_five_sq : a² ≠ 5·b²` for `(a, b) ≠ (0, 0)`) proved by mod-5 descent.
   - `Q5` (`(a + b·√5)/d`, `0 < d`) with GCD reduction, cross-multiplication equivalence `≈`, exact multiplicative inverse `inv` (`mul_inv_equiv`), ring embedding `Zphi.toQ5` (`toQ5_add`, `toQ5_mul`), and exact decidable sign predicates `Q5.isPos` / `Q5.isNonneg`.
2. **Exact Graphs & Induced Subgraph Embedding:**
   - `C_7` (`Fin 7`), `Pet = K(5,2)` (`Fin 10`, symmetric, irreflexive, 3-regular, 15 edges), `Petbar`, strong product `C_7 ⊠ Petbar`, and `Sub6 = C_5 + pendant` (`Fin 6`).
   - `embed = [4, 2, 6, 7, 3, 9]` is an injective induced-subgraph isomorphism `Sub6 ↪ Pet`; `sub6Swap` (`1 ↔ 4, 2 ↔ 3`) is an involution automorphism of `Sub6`.
3. **Exact `C_7 ⊠ Petbar` Orbit / Independent Set Witness:**
   - `witnessIS = [(0,4), (1,2), (2,6), (3,7), (4,3), (5,4), (6,9)]`: length `7`, `Nodup`, conflict-free in `C_7 ⊠ Petbar`.
   - `petWalk = [4, 2, 6, 7, 3, 4, 9]` is a graph homomorphism `C_7 → Pet`.
   - Fiber weights `petWeight = [0,0,1,1,2,0,1,1,0,1]` sum to `7`, restrict on `embed` to `w6 = [2,1,1,1,1,1]`, and vanish on `{0,1,5,8}`.
4. **Closed-Form Dual Matrix `Z` & Pure 3-Square SOS Certificate (eliminating `√2`):**
   - `dualZ6 = D_w^{-1/2} Y D_w^{-1/2} ∈ Q(√5)^{6×6}` (`Z_{0,5} = (1-√5)/2`, squared congruence matching `p2_w18`'s `Y_{0,5} = -(√5-1)/√2`), symmetric, `sub6Swap`-invariant, `Z_{ii} = 1`, `Z_{ij} = 1` on all non-edges.
   - Slack matrix `M = (1 + √5) W⁻¹ - Z` (cleared `2·M ∈ Z[φ]^{6×6}`) admits the exact rank-3 SOS factorization over both `Z[φ]` and `Q(√5)`:
     $$\varphi \cdot M = L_1 L_1^\top + L_2 L_2^\top + L_3 L_3^\top,$$
     with `L₁ = (1, 0, -φ, -φ, 0, 1)`, `L₂ = (0, 1, 0, 0, 1, -φ)`, `L₃ = (0, φ, 1, -1, -φ, 0)`.
   - Exact `4×4` symmetric + `2×2` antisymmetric block-diagonalization identity (`block_diag_sos_Zphi`).
5. **First-Principles Weak Duality (`ϑ(Pet, petWeight) ≤ 1 + √5`):**
   - `petbar_pinch_orthonormal_bound`: proved from scratch (no unproved SDP duality or spectral theorem) over any `OrderedCommRingPhi R` (including `ℝ`): for every dimension `d`, unit handle `c : Fin d → R`, and orthonormal representation `u : Fin 10 → (Fin d → R)` of `Petbar`,
     $$\sum_{v \in V(\mathrm{Pet})} w_v \langle c, u_v \rangle^2 \le 2\varphi = 1 + \sqrt{5}.$$
6. **Exact Primal Tightness Certificate `H = D_w^{1/2} X D_w^{1/2}` & Strong Complementary Slackness:**
   - `primalH20 = 20·H ∈ Z[φ]^{6×6}`: symmetric, `sub6Swap`-invariant, zero on all 6 edges, exact rank-3 positive-weighted Gram factorization `c₁ vₐvₐᵀ + c₂ v_bv_bᵀ + c₃ u₃u₃ᵀ` (`c₁ = 2√5/φ`, `c₂ = √5`, `c₃ = √5/φ³`, all `Q5.isPos = true`), `trace(W⁻¹ H) = 1`, `1ᵀ H 1 = 1 + √5`, kernel membership `L_k · v = 0`, exact strong complementary slackness `(2·M)·(20·H) = 0`, and exact match to `p2_w18`'s diagonal formulas for `X`.
7. **Complete Exact 6-Eigenpair Spectrum of `W·Z` (Similar to `Y`) in `Q(√5)`:**
   - All 6 eigenpairs verified exactly: `{1+√5 (×3), 3-√5, 1-√5, -√5}`, pairwise `W⁻¹`-orthogonal across distinct eigenvalues with strictly positive `W⁻¹`-norms, `λ_k ≤ 1 + √5` for all `k`, `tr(W·Z) = 7`, `tr((W·Z)²) = 43 - 2√5`.
8. **Exact Integer-Cleared Bracket & Corridor Margin:**
   - `22360679774² < 5·10²⁰ < 22360679775²`, giving `3.2360679774 < 1 + √5 < 3.2360679775`.
   - `3.196558 < 1 + √5 < 3.258840 < 3.258840066218353 < 3.3176672073940954` (gap `> 0.022772`).
   - Reciprocal `1/(1+√5) = (√5-1)/4 ∈ (0.309016, 0.309017)` strictly above `1/3.258840 < 0.306858`; `ϑ(Pet)·ϑ(Petbar) = 4·(5/2) = 10` and `14/5 = 2.8 < 1 + √5`.

### Exact / Numerical / Killed Scope
- **Not claimed:** This module formalizes an **exact runner-up cross-graph pinch (`1 + √5`)** under Bucket 37. It does **not** prove a new upper bound on `Θ(C_7)` below `ϑ(C_7) = 3.3176672073940954` and is not a candidate upper-bound functional (`is_candidate: false`).

## Reproducibility

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w06/script.py
```

## Closest Obstruction Buckets
- **Bucket 3** (Hilbert-Space / PSD / Orthogonal Rep): `ϑ` / orthonormal-rep weak duality on `Petbar`.
- **Bucket 37** (Cross-Graph Pinch Ceiling `Petbar`): exact formalization of `p2_w18`'s `1 + √5` runner-up pinch certificate.
