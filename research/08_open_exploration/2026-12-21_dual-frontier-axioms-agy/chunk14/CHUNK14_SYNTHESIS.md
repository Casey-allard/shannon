# Chunk 14 Synthesis — Dual-Frontier First-Principles $\Theta(C_7)$ Program

- **Date:** 2026-12-23
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/`
- **Independent Audit:** **`OVERALL: PASS`** ([`gamma_chunk14_report.json`](gamma_verifier/gamma_chunk14_report.json), `0` failures, `103.36 s`, zero shared code, `14/14` `py_compile`, `71/71` strict RFC 8259 JSON, all 4 `--verify-only` runs left `results.json` SHA-256 byte-identical, `0` hygiene/isolation violations)
- **Certified Ground-Truth Corridor (unchanged):** `3.258840066218353 ≤ Theta(C_7) ≤ 3.3176672073940954` (`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`, `1/r_0 = 3.2588407547...`, `r_0 = 0.3068575818...`)

---

## 1. Executive Summary

| Team | Frontier | Verdict | Headline Result |
|---|---|---|---|
| `Beta-F1c-C73xH1-Killshot` | Program Beta (Species 2) | **`PROVED` simplex + `0` kills** | Exact **`4 Q^{-1} = circulant([1,-3,-3,1,1,1,1,1,1])`** simplex theorem on `C_7^3 ⊠ H_1`: **`N = 71`** (`[18,18,5,5,5,5,5,5,5]`, `r_0^3 h = 1.003399 > 1`) is the exact minimum killing `|I|` (zero cut possible at `|I| ≤ 70`). Constructive hunt: `0` hits `≥ 68`; new `|I| = 67` record **`h_{TH(C_9)} = 33.229795`** (`0.960148 < 1`). Proved `Z_7` ceilings (`≤ 63`, `≤ 280`), 8 exact `HiGHS` quotients, `C_7^3 ⊠ C_9` `133`-IS, `C_7^3 ⊠ K_1` best `297` (threshold `312`). |
| `Alpha-D6-Anew-Reaudit-E201-And-K15` | Program Alpha (Species 1) | **`OPEN` (`18/35`) + `E2_01_sym` CLEAN** | **Mandatory `E2_01_sym` re-audit passed:** `max err = 2.50e-16` vs `1.46e-02` orig; **`0` previously `PROVED` `k = 31` profiles reverted** (Chunk 8's `59/232` used exact C++ B&B; all `8/8` `k = 31` SDP blocks reconciled with 10 finite residuals). Closed **`+608`** more `k = 15` profiles: **`2,941 / 3,276` (`89.77%`) `PROVED < τ`**, `335` `OPEN`. |
| `Alpha-Schrijver-Global-K-Scaling` | Program Alpha (Species 1) | **`27` cases + `C_5^4` negative control** | `C_7^5` `k = 49` linear code hit `sch_gap ∈ [+2.699, +4.638]` (`0.67%–1.15%` of `ϑ(C_7)^5`); `{0,3}^d` (`k = 2^d`, `d = 2..5`) has `sch_gap = 0` and `(k + ϑ')/ϑ^d → 1`. **Decisive `C_5^4` control `c5_d4_k5_2w1` ALSO hits `sch_gap = +0.23245` (`0.93%` of `ϑ(C_5)^4`)** (vs extendable `c5_d4_k5_1212`: `0` gap) — proving single-subgroup multi-anchor Schrijver cannot separate `C_7` from `C_5` alone. |
| `Beta-Asym-Spectrum-New-Axiom` | Program Beta (Species 2) | **`SURVIVES_EVERYWHERE` + 2 Refutations** | `F1c` survives forced **`H_8` co-contraction** everywhere: exact **`α(H_8^3) = 33`**, **`α(H_8 ⊠ C_7^2) = 33`**, **`α(H_8^2 ⊠ C_7) = 33`**, **`α(H_8^2 ⊠ C_5) = 23`**, **`α(H_8 ⊠ K_1) = 27`**, max `r_0^2 h_{TH(H̄_8)} = 0.976061 < 1`; both kill candidates `Infeasible`. Refuted CLP `deg-d` polynomial-method slice rank & all non-Hermitian bi-orthogonal norms (`ρ(B) = 1.0 < 2`). |

---

## 2. Detailed Verified Highlights

### 2.1 `beta_f1c_c73xk1/` — `C_7^3 ⊠ H_1` Exact Simplex & `C_7^3 ⊠ K_1`
- **`Q^{-1}` Simplex Theorem:** `H_1 = C̄_9` `K_4` incidence matrix `Q` has `det(Q) = 4` and exact integer `4 Q^{-1} = circulant([1,-3,-3,1,1,1,1,1,1])`. For `66 ≤ N ≤ 77`, `conv(P_H(N))` is a 9-vertex simplex with vertices `shift_q(33-3t, 33-3t, t^7)` (`t = N - 66`). Exact `CLARABEL`: `N = 70` max `h = 34.376806` (`r_0^3 h = 0.993290 < 1`); **`N = 71` max `h = 34.726667` (`1.003399 > 1`)**.
- **Hunt (`0` kills):** `880M` k-SA steps + `52,360` exact MCS BnB-LNS subproblems + adaptive k-BLS (`best_E(t) = t` for `t = 1..5`) found `0` ISs with `|I| ≥ 68`. Best `|I| = 67`: `ys_skew70` (`h = 33.229795`, `99.66%` of `N=67` ceiling, `r_0^3 h = 0.960148 < 1`).
- **Quotient theorems:** `Z_7` invariant ISs `≤ 63` on `C_7^3 ⊠ H_1` and `≤ 280` on `C_7^3 ⊠ K_1`; `8` exact `HiGHS` quotient optima; verified `C_7^3 ⊠ C_9` **`133`-IS** (`r_0^3 h = 0.895720`) and `C_7^3 ⊠ K_1` `297`-ISs (`z3_k1_d1/d2`, `product_297`, threshold `312`).

### 2.2 `alpha_d6_anew_k15_reaudit/` — Clean `E2_01_sym` Closure & `k = 15` (`89.77%`)
- **`E2_01_sym` reconciliation (closing Chunk 13's bug report):** `max err = 2.50e-16` vs `1.46e-02` orig across 7 real witnesses. **Zero** `PROVED` `k = 31` profiles reverted (`59/59` Chunk 8 closures used exact C++ B&B, `0/232` LP-pruned under `orig` or `sym`). All `8/8` `k = 31` SDP blocks pass all 10 required residual fields (`minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0`; e.g., `witness_k31: +2.627927`, `open_rank1: +2.200030`, `open_rank2: +2.168034`).
- **`k = 15` exact accounting:** `2,333` (C13) + `555` (`tier1_t3`) + `17` (`tier2_t4`) + `36` (`tier3_1p4`) = **`2,941 / 3,276` (`89.77%`) `PROVED < τ`**, `335` `OPEN` (`205` 6-layer + `130` 7-layer, `max_s ≤ 6`).

### 2.3 `alpha_schrijver_globalk/` — Multi-Anchor Subgroup Schrijver (`27` Cases)
- `C_7^5` `k = 49` linear 2D code (`|V| = 5,880`): `ϑ' ∈ [286.899, 287.745]`, `total_drop ≈ -65.2`, **`sch_gap ∈ [+2.699, +4.638]` (`0.67%–1.15%` of `ϑ^5`)**.
- Disjoint `{0,3}^d` (`k = 2^d`, `d = 2..5`): `sch_gap = 0`, `(k + ϑ')/ϑ^d = 0.875 → 0.878 → 0.894 → 0.913 → 1`.
- **Negative control `c5_d4_k5_2w1`:** `ϑ ∈ [18.86236, 18.86241]`, `ϑ' = 18.62993`, **`sch_gap = +0.23245` (`0.93%` of `ϑ(C_5)^4`)** (Gamma unreduced `SCS` confirmed `[+0.23089, +0.23263]`). Extendable `c5_d4_k5_1212`: `ϑ' = 20.0`, `total_drop = 0`, `sch_gap = 0`. **Takeaway:** Non-optimal subgroup Schrijver gaps are NOT unique to `C_7` — a true asymptotic obstruction must average/cover over ALL `k`-subsets of a near-optimal code (or operate directly on the optimal face).

### 2.4 `beta_asym_new_axiom/` — `H_8` Co-Contraction & 2 Non-PSD Refutations
- **Pullback vs pushforward:** `f = [0,4,6,3,1,5,5,2]` (`H̄_8 → C̄_7`) preserves `m_G(I)` so `r_0 1_8 ⊗ D_dyn(G) ⊆ STAB°(H_8 ⊠ G)` is implied by `C_7 ⊠ G`; pushforward fails (`f_*(y_1)_5 = 2.0 > 1.0`).
- **Exact `H_8` products (`0` kills):** `α(H_8^3) = 33`, `α(H_8 ⊠ C_7^2) = 33`, `α(H_8^2 ⊠ C_7) = 33`, `α(H_8^2 ⊠ C_5) = 23`, `α(H_8 ⊠ K_1) = 27`; max `r_0^2 h_{TH(H̄_8)} = 0.976061 < 1`; both `H_8 ⊠ C_7^2` kill candidates (`1.008301`, `1.001953`) `Infeasible` via exact `HiGHS` MILP (Gamma re-confirmed `m=[0,3,0,7,7,3,4,3]` Infeasible in `10.055 s`).
- **Refutations:** (a) CLP `deg-d` polynomial-method slice rank (`rank_{F_p}(P(x-y)) = deg(P) + 1 ≥ minrk_{F_p}(G)`, `C_7/F_7: 5 > 4`); (b) non-Hermitian bi-orthogonal norms (`||B||_*`, `γ_2^*`, `γ_2`, `||B||_{1→∞}`, `ϑ_nuc = σ_∞`, and `ρ(B) = 1.0 < 2 = α(K_2 ⊔ K_1)` via `(B-I)^3 = 0`).

---

## 3. User-Approved Strategic Pivot for Chunk 15+ (100% Asymptotic Focus)

After 14 rigorously audited chunks:
- **Retire `a_new` ($d=6$ finite-size grinding)** now that `E2_01_sym` reconciliation is cleanly closed (`0` reverted `k=31` closures; `k=15` at `2,941 / 3,276 = 89.77%`). Finite-$d=6$ closure cannot move $\Theta(C_7)$.
- **Shift `F1c` from finite-product stress tests to constructive proof theory:** `F1c` survived $k=3, 4, 5$, `H_8` co-contraction, dynamic `K_1` at $k=1,2$, and `C_7^3 ⊠ H_1`. Finite checks can never prove `d → ∞`. Chunk 15+ attacks the constructive question directly: *can an explicit inductive/closed-form rule generate `D(G)` satisfying `D(G) ⊗ D(H) ⊆ STAB°(G ⊠ H)` for all graphs — or is there a general structural impossibility theorem against dynamic shrinking / non-Lovász corners?*
- **Focus Alpha 100% on genuinely $d \to \infty$ non-decaying obstructions** that separate `C_7^d` from `C_5^d` (and nonlinear keyed-flat `C_5^4`) without shrinking as `d` grows — building directly on Chunk 14's exact `C_5^4` Schrijver lesson.

### Proposed Chunk 15 Wave (All-Asymptotic)
1. **`Beta-F1c-Constructive-Generator`**: Derive an explicit inductive/algebraic candidate generator for `D(G)` matching `F1c`'s exact survival geometry on `P_min ∪ {H_1, H̄_1, H_8, K_1}` — testing closure under **all** Vrana axioms (anti-blocking, `⊔`-additivity, `⊠`-multiplicativity, monotonicity) at once, and proving either a sound family or a universal no-go theorem for non-Lovász shrunk `TH(Ḡ)` corners.
2. **`Beta-Asym-Spectrum-New-Paradigm`**: First-principles search for asymptotic-spectrum functionals outside ALL closed matrix/norm/entropy/polynomial families (e.g., **asymptotic quantum/combinatorial subrank of 2-graph pairs**, **Vrana's exact quantum-functional / relative-entropy optimization on `C_7 ⊠ C̄_7`**, or **direct dual-witness synthesis from the Nov 2026 flat-vs-contracting dichotomy**).
3. **`Alpha-Global-Face-Entropy-And-Fourier`**: Truly global-in-$d$ obstruction on $P_d(\vartheta - \varepsilon)$ using **simultaneous all-$d$-coordinate constraints** (entropy/Shearer-on-quotients, reverse hypercontractivity, Bohr-set / additive-energy vs clique-coupling) calibrated explicitly against $C_5^d$ and nonlinear keyed-flat $C_5^4$ across $d = 2..8$.
4. **`Alpha-Covering-Averaged-Schrijver`**: Fix Chunk 14's `c5_d4_k5_2w1` lesson by replacing single-subgroup `U_k` with **averaging over all `k`-subsets of a hypothetical `α`-optimal code `I ⊂ C_7^d`** (exact `C_5^d` null test: optimal `I` has `drop = 0`, `sch_gap = 0` on EVERY extendable subset!), testing whether the expected `C_7^d` drop grows proportionally with `d` (giving $\Phi_d(\vartheta - \varepsilon) < 1$ as $d \to \infty$!).
