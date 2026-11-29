# Milestone M6.3 Technical Report: Strassen Asymptotic Spectrum & Non-Rank Spectral Probes (`Phase 1`)

**Status:** Phase 1 Complete (0 breakthroughs `< ϑ(C₇) = 3.317667207394096`; 5 analytic barriers characterized; 4 barrier families formalized in pure-kernel Lean 4 draft).
**Artifacts:**
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/harness.py`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/probe1_quantum_4mode_and_b1.py` → `probe1_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/probe2_k3_haemers_and_sac.py` → `probe2_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/probe3_vrana_and_frac_haemers.py` → `probe3_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/probe4_cq_renyi_and_wang_duan.py` → `probe4_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/probe5_multi_proj_and_blowup.py` → `probe5_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/upper_theory/m6_3_consolidated_results.json`
- `/mnt/nvme2tb/shannon_m6_scratch/lean_draft/AsymptoticSpectrumProbe.lean`
- `/mnt/nvme2tb/shannon_m6_scratch/lean_draft/AsymptoticSpectrumProbeTests.lean`

---

## 1. Executive Summary & Isolation Compliance

All 5 computational probes ran strictly within Phase 1 isolation and resource caps (`<= 1` thread via `OMP/OPENBLAS/MKL/NUMEXPR/VECLIB/RAYON=1`, `num_search_workers=1`, `max_threads=1`, `PYTHONDONTWRITEBYTECODE=1`, peak `VmHWM = 376.78 MiB <= 512 MiB`, zero writes to `/home/callard/shannon` or `/tmp/shannon_lake.lock`, zero `lake` calls). Closed dead ends (`k=1,2` universal Haemers, `k=3` `F_2` Haemers, `k=5` 244-set flips, single-letter `H_f`/`ξ_f`, and the 23 prior `u3_asymptotic_probe.py` functionals) were not re-tested.

Across **9 candidate evaluations** tested with `8/8` benchmark coverage in `search/upper/obstruction_testbed.py` (`K2, C5, Gilbert32, Haemers27, Schlafli27, C7, C7_compl, C7_sq`) under both canonical `BPZ_C7_LB` (`3.258828`) and tightened M6/M3 bounds (`3.2588380602` / `2.03658187`):
- **7 `FULL_PASS`** (all with `f(C₇) ≥ 3.3176672077 ≥ ϑ(C₇)`),
- **2 `FAIL`** (`probe5_schrijver_dual_B_ge_1` fails G1 on `Gilbert32 = 4.000000 < √20`; `probe5_signed_spectral_norm_dual` fails G2 on `C7_sq = 19.647475 > 3.317667²`),
- **0 breakthroughs** (`f(C₇) < ϑ(C₇) - 10⁻⁶`).

---

## 2. Gate G1–G4 Summary Across Probes 1–5 (8/8 Coverage)

| Probe | Candidate | Coverage | G1 | G2 | G3 | G4 | Verdict (Canon / M6) | `f(C₇)` |
|---|---|---|---|---|---|---|---|---|
| P1 | `probe1_quantum_4mode_Tcl4` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `7.000000` |
| P1 | `probe1_quantum_4mode_Tcc4` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `4.000000` |
| P2 | `probe2_minrk_R_k3_ub` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `3.825862` (`56^{1/3}`) |
| P3 | `probe3_frac_haemers_R` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `3.500000` |
| P3 | `probe3_vrana_TH_t05_unif` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `3.407614` |
| P4 | `probe4_wang_duan_classical_Upsilon` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `3.500000` |
| P5 | `probe5_schrijver_dual_B_ge_1` | 8/8 | **FAIL** (`Gil32=4.0`) | PASS | PASS | PASS | `FAIL` / `FAIL` | `3.3176672079` |
| P5 | `probe5_szegedy_theta_plus_dual` | 8/8 | PASS | PASS | PASS | PASS | `FULL_PASS` / `FULL_PASS` | `3.3176672077` |
| P5 | `probe5_signed_spectral_norm_dual` | 8/8 | PASS | **FAIL** (`C7_sq=19.65`) | PASS | PASS | `FAIL` / `FAIL` | `3.3176672075` |

**Resource Telemetry (`<= 1` thread, `<= 0.5 GiB` RAM):**
- `probe1`: `23.34s`, `threads=1`, `VmHWM=359.98 MiB`
- `probe2`: `41.27s`, `threads=1`, `VmHWM=375.09 MiB`
- `probe3`: `0.87s`, `threads=1`, `VmHWM=201.02 MiB`
- `probe4`: `42.50s`, `threads=1`, `VmHWM=210.29 MiB` *(re-run after fixing pre-termination `part1_cq_renyi` seed evaluation and switching `dim > 30` Choi SDP to 1st-order `SCS` to bring VmHWM down from `716.90 MiB`)*
- `probe5`: `2.60s`, `threads=1`, `VmHWM=376.78 MiB`

---

## 3. Detailed Probe Findings

### Probe 1: Rank-Constrained (`r = 4, 5`) 3-Tensors, 4-Mode Quantum Sinkhorn `F_θ`, & Barrier B1
- **Factored rank-4/5 3-tensors (`W_core`, `W_star`, `MM_221`, `CW_grading`, free core):** Every non-diagonal low-`F_θ` core failed to fit `C₇` (`best_fitting_max_err ≥ 0.00145`, well outside `10⁻⁶`). Only diagonal cores (`diag_I4`, `diag_I5`) fit exactly, giving `F_sym = 4.0`.
- **4-mode Quantum Sinkhorn `F_{(1/4,1/4,1/4,1/4)}`:** On `T_cl^(4)`, `C₇` yields `7.0` and `C₇^⊠2` yields `49.0` (Kronecker error `1.56e-11`); on `T_cc^(4)`, `C₇` yields `4.0` (clique cover number).
- **Barrier B1 (`ℤ_7`-circulant 3-tensor DFT sweep):** Confirmed across all adversarial 2-row-kill samples and 40 random complex circulants: `min rank(M_{(1)}(T̂)) = 5`, `min F_{(1/3,1/3,1/3)} = 6.257325 = 245^{1/3}` (and `7.0` generically).

### Probe 2: Three-Letter Haemers Minrank (`r = 35, 36`) & Bukh–Cox Subspace LPs
- **Universal `I_33`-SAC (`r = 35, 36`) across 5 orbits (`#467, #206, #542, #577, #781`):** `0` shaves (`620` / `930` unknown extra `U` entries remain unforced) — universal SAC cannot decide `r = 35` or `36` without splitting on extra columns.
- **`F_3` SAT (`r = 36`, orbits `#467` & `#206`):** `333k` vars, `2.05M` clauses; both reached bounded conflict budgets (`60k` / `50k` conflicts in ~6s) without refutation (`BUDGET_REACHED`).
- **Real factored rank-`r` fitting (`r = 35, 36`) on `C₇^⊠3`:** Stalled at `best_max_err = 1.0` (`exact_fit_achieved = false`); best real upper bound remains `56 = 14 · 4` (`56^{1/3} = 3.825862`), passing G1–G4 as `FULL_PASS`.
- **Bukh–Cox Subspace LPs:** `C₇^⊠2` 1-swap LP gave `10.75`, strengthened 2-swap LP reached **`11.0`**; `C₇^⊠3` 1-swap scan (`371` 33-sets) gave `33.5`. (By full Bukh–Cox multiplicativity, `H_f^F(C₇^⊠k)^{1/k} = 7/2`.)

### Probe 3: Vrana Probabilistic Refinement (Barrier B2) & `H_f^ℝ`
- **Barrier B2 (`C₇` simplex sweep):** Confirmed `max_P exp(E_TH)`, `max_P exp(E_QSTAB)`, and `max_P exp(E_{TH_0.5})` all attain their global maximum at `P_unif = 1/7` (`3.317667`, `3.500000`, `3.407614`).
- **Non-VT Separation:** On `Haemers27 ⊔ C₇`, `min(TH, H_f^ℝ) = 10.5` (`vrana_max_P_min = 10.499737` at grid step, no strict separation because `H27` has `H_f = 7 < 9 = TH` and `C₇` has `TH < H_f = 3.5`, giving opposite-ordered summands), whereas on `2·H27 ⊔ 3·S27`, `TH = 27.0 ≤ H_f ≤ 27.5` and `vrana_max_P_min_TH_Hf = 26.842031 < 27.0` (`strict_separation_below_min_sum: true` in `probe3_results.json`).
- **8-Graph `H_f^ℝ` & `exp(E_{TH_0.5})`:** Both `FULL_PASS` with `f(C₇) = 3.5` and `3.407614`.

### Probe 4: Unconstrained CQ Rényi (`α = 1/2`) & Wang–Duan `Υ(G)`
- **Unconstrained CQ Rényi (`r = 2..5` on `C5, C7, C7_compl`):**
  - `C5` (`ϑ = 2.236068`): `r = 2` infeasible (`best_orth = 9.55e-2`); `r = 3, 4, 5` feasible (`orth ≤ 8.67e-17`) with `sandwiched_05 = 2.236068` and `petz_05 = 2.834576 ≥ ϑ`.
  - `C7` (`ϑ = 3.317667`): `r = 2, 3` infeasible; `r = 4` feasible (`orth = 5.36e-12`) with `sandwiched_05 = 3.999990`, `petz_05 = 4.000000`; `r = 5` feasible (`orth = 1.40e-16`) with `sandwiched_05 = 3.317668 ≈ ϑ(C₇)`, `petz_05 = 4.331798 ≥ ϑ(C₇)`.
  - `C7_compl` (`ϑ = 2.109916`): `r = 2` infeasible; `r = 3, 4, 5` feasible (`orth ≤ 6.07e-17`) with `sandwiched_05 = 2.109916`, `petz_05 = 2.754867 ≥ ϑ`.
  - Confirms Barrier B4 (`Petz ≥ ϑ`) and empirically shows Sandwiched Rényi at `α = 1/2` never beats `ϑ` on any feasible rank `r ≤ 5`.
- **Wang–Duan `Υ(G)`:** Full bipartite Choi SDP on `K2, C5, C7, C7_compl` matches diagonal-twirled `χ̄_f` (`diff ≤ 4.37e-10`). On classical channels, `Υ(G) = χ̄_f(G)`, giving `FULL_PASS` with `Υ(C₇) = 3.5`.

### Probe 5: Multi-Letter `ξ_NPA^{(1+E)}`, Blowup `ϑ` (Barrier B3), & Matrix Duals
- **Multi-letter `ξ_NPA^{(1+E)}`:** `ξ_NPA(C₇ᶜ) = 3.500000`, `ξ_NPA((C₇^⊠2)ᶜ)^{1/2} = 3.500000` (`matches_3_5 = true`).
- **Blowup `ϑ(C₇[K̄_s]) / s` (`s = 1..4`):** Constant `3.317667207` (`diff ≤ 3.66e-11`), and `ϑ'(C₇[K̄_s]) / s = 3.317667208`, confirming Barrier B3.
- **Matrix duals (`8/8`):** `schrijver_dual` equals `ϑ'` (`FAIL` on `Gilbert32 = 4.0 < √20`), `szegedy_theta_plus` equals `ϑ^+` (`FULL_PASS`, `C₇ = 3.317667`), `nonpsd_signed_spectral_norm` fails G2 (`C7_sq = 19.647 > ϑ(C₇)²`).

---

## 4. Pure-Kernel Lean 4 Formalization (`Phase 1` Draft)

In `/mnt/nvme2tb/shannon_m6_scratch/lean_draft/`:
- `AsymptoticSpectrumProbe.lean` (no `AlphaC7Quad.lean` dependency; imports only `Defs`, `Lovasz`, `LovaszC7`, `Haemers`, `StructuralBounds`) formalizes:
  1. **Barrier B3**: `LovaszCert.lexIndepBlowup` & `lovaszTheta_lexIndepBlowup` (`lovaszTheta (lexIndepBlowup G s) = s * lovaszTheta G` for `s > 0`).
  2. **Projective-Rank Bessel & Haemers Obstruction**: `ProjRep`, `projRank_ge_fracHaemers`, `projRank_c7_ge_seven_halves` (`7/2 ≤ d/r` on `C₇`), and `projRank_ge_lovaszTheta` (`lovaszTheta G ≤ d/r` for every `G`).
  3. **Barrier B5**: `pow_schrijverTheta_eq_of_nonneg_primal` and `c7_pow_schrijverTheta_eq` (`schrijverTheta (strongPow (cycleGraph 7) d) = lovaszThetaC7 ^ d` via `c7NonnegPrimal`).
  4. **Barrier B2**: `vrana_vt_simplex_collapse` (any `Aut(G)`-invariant Jensen-concave functional on `Δ(V)` of a vertex-transitive graph `G` is maximized at `1 / |V|`).
- `AsymptoticSpectrumProbeTests.lean` provides full contract checks, concrete behavioral checks, and `#print axioms` checks for every public symbol.
- **Static audit fixes applied during recovery:** `pow_succ'` in `kroneckerPowReal_sum`, `rw [mul_comm] at hnat` before `linarith` in `vrana_vt_simplex_collapse`, and `Real.cos_le_cos_of_nonneg_of_le_pi` in `c7NonnegPrimal_nonneg` (avoiding `Real.cos_sub_cos`). Zero `sorry`, `native_decide`, or `partial`. Note: `lake build` and `./scripts/verify_axioms.sh` were NOT run in Phase 1 per isolation rules and remain a Phase 2 build gate.

---

## 5. Open / Unchallenged Areas

1. **`minrk_F(C₇^⊠3)` at `r ∈ {35, 36}` over `ℝ, ℂ, 𝔽_3, 𝔽_5, 𝔽_7`:** Not refuted (`F_3` SAT hit 50k/60k conflict budget; universal `I_33`-SAC gave 0 shaves; real factored GD stalled at `max_err=1.0`). Over `F_3`, `r = 36` (`36^{1/3} = 3.3019 < ϑ(C₇)`) remains an open finite-power SAT target if given an unconstrained conflict budget and symmetry breaking.
2. **Non-circulant / non-product rank-`r` 3-tensor and 4-tensor cores at `k ≥ 2`:** Barrier B1 only closes `ℤ_7`-circulant 3-tensors on `C₇`.
3. **CQ Sandwiched Rényi `α = 1/2` on `k ≥ 2` powers (`C₇^⊠2`):** Barrier B4 proves `Θ_α^{Petz}(G) ≥ ϑ(G)` for all `α ≥ 1/2`, whereas Sandwiched Rényi satisfies `Θ̃_α ≤ Θ_α^{Petz}` in general; empirically `Θ̃_{1/2}(G) ≥ ϑ(G)` held on all feasible `r ≤ 5` instances for `C5, C7, C7_compl`, leaving `k ≥ 2` unproved analytically.
