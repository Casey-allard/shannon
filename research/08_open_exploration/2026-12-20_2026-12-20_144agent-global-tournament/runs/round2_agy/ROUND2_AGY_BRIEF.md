# Round-2 AGY Brief — 144-Agent Reallocated $\Theta(C_7)$ Tournament (`runs/round2_agy/`)

**Isolation rule:** All Round-2 AGY work lives strictly inside `runs/round2_agy/`. **Never** read or modify `runs/round2/`, `SYNC_01.*`, `SYNC_02.*`, `SYNC_02_ADDENDUM.md`, `MASTER_OBSTRUCTION_MAP_APPEND_01.md`, `MASTER_OBSTRUCTION_MAP_APPEND_02.md`, `ROUND2_BRIEF.md`, or protected repo paths (`ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`).

Round-2 sync outputs will be written strictly to:
- `SYNC_02_AGY.md`
- `SYNC_02_AGY.json`
- `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`

---

## 1. Mandatory Exclusion List (Buckets 1–37 + 3 New Exclusions)

Read `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (§2 Buckets 1–28, §8 Buckets 29–37). Every Round-2 agent must also treat these **3 newly verified exclusions** as auto-rejected:

1. **`POD1C-FINITE-POSET-ANSATZ` global extension is refuted at 8 vertices:** `Cbar_7 ⊔ K_1` gives `c * vartheta(C_7) = 1.0180 > 1`, and `Paley(17)` hits `1 + sqrt(5) = 3.236068`.
2. **Finite-order $k$-body Shearer on cube-injection $U = X - V \pmod 7$ (`T4-SHEARER-TC-1118`) is blind for all $k < d$:** implied ceilings stay $\ge 3.419$ across `d=4..7` records.
3. **Single-vertex $P_3^{\boxtimes d}$ local Lovász-field $\Phi_I(x)$ has no variance floor:** $\min|\Phi - 1| \le 3.24\times 10^{-7}$ by $d=10$.

Additionally, **all `p2_w11` (`T_7(1.75)`) bifurcation seats are retired** (killed under Gate v7/v8 via `P_6 = 3.266140 > 3`, `Cbar_7 > C_5`, `Cbar_9 > Cbar_7`, and graph-level `C_7^2` excess).

---

## 2. Gate v8 & Python 3.15 Contract

Execute **all** Python commands with:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`

Gate command (`GATE_VERSION = "2026-12-20-v8"`, pinned to Python 3.15):
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B checks/verify_candidate.py --manifest <dir>/manifest.json --json-out <dir>/gate_result.json`

New Gate v8 requirements:
- **Buckets 1–37 attestation** in `manifest.json` `novelty.closest_buckets`.
- **AST anti-hardcoding screen (`code_audit.not_hardcoded_table`):** literal constant lookup tables and zero-compute evaluators fail automatically.
- **Species 2 (19 required keys):** adds `K_2 >= 1`, `Cbar9 >= 2`, `C9 >= sqrt(18)`, `C9_sq >= 18`, `C13 >= sqrt(39)`, `Petbar >= 2`, monotonicities `K_2 <= Cbar9 <= Cbar7`, `C7 <= C9`, `C7 <= Pet`, `C9_sq <= C9^2`, and complement dualities `C9 * Cbar9 >= 9`, `Pet * Petbar >= 10`.
- **Species 1:** requires `c5_control` (`d4..d7` all `<= 1e-9` on tight `C_5 @ sqrt(5)`), `is_certified_all_coords: true`, and `assumes_irrational_integer_size: false`.
- **Mandatory `CLARABEL` dual-eig/residual receipt (`solver.clarabel_certified_receipt`):** required whenever `cvxpy` is imported or `uses_sdp: true`; must have `solver: "CLARABEL"`, `status: "optimal"`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`.

---

## 3. Reallocated 144-Seat Roster (`24 + 16 + 28 + 28 + 24 + 24 = 144`)

- **Pod 1 (`pod1_transplant`, 24):** 4 fresh transplant subteams × 6 (`g1_global_positivity`, `g2_asymmetric_cones`, `g3_growing_level_algebra`, `g4_hyperbolic_and_torus`).
- **Pod 2 (`pod2_vrana`, 16):** 15 workers + 1 lead (8 dead `p2_w11` seats moved: +4 to Pod 3, +4 to Pod 4). Minimal frustum / diagonal-pinch dual-corner design on `C_7 x Cbar_7`, `C_7 x Petbar`, `C_5^2` (`B_5^*`), `Cbar_7 ⊔ K_1`, and `Paley(17)`.
- **Pod 3 (`pod3_globald`, 28):** 20 seats on symmetry-reduced `d=4` 3-point Terwilliger/Lasserre-2 SDP on `P_4(vartheta)` and `P_4(3.30)` (CLARABEL + exact dual-eig receipt); 8 seats on integer-$M$ 3-point/$S_3$-coupled Gibbs & optimal-face duals with `C_5 @ sqrt(5)` null-separation.
- **Pod 4 (`pod4_witness`, 28):** 16 seats pushing `d=7 M > 3,686`, `d=8 M > 12,143`, and `d=6 M >= 1,118` / `d=7 M >= 3,686` flatness; 12 seats building the Gate v8 counterexample library (`C_9^2 M=18`, `C_11^2`, `C_13^2 M=39`, `P_6`, `Cbar_9`, `K_2`, `Petbar`, `Cbar_7 ⊔ K_1`, `Paley(17)`, `G_27`) + auditing/persisting or killing `p4_w09`'s `d=7 M=3,674` and `p4_w11`'s `d=7 M=3,565`.
- **Pod 5 (`pod5_lean`, 24):** Pure standalone Lean 4.32.2 (`Init`-only) under `runs/round2_agy/pod5_lean/staging/` formalizing `P_6 ⇔ Kbar_3`, `alpha(C_9^2)>=18`, `alpha(C_13^2)>=39`, degree-3 irrationality of `vartheta(C_7)^d` in `Z[rho]`, `Petbar` pinch `1+sqrt(5)`, 10-row `H_f^F(Cbar_7)=7/3` certificate, `Cbar_7 ⊔ K_1` refutation of `POD1C`, Bucket 29–36 lemmas, and Gate v8 rational certificate verifiers.
- **Pod 6 (`pod6_redteam`, 24):** 23 prep workers (Gate v8 stress tests, Bucket 29–37 + 3-new-exclusions detectors, `CLARABEL` dual-eig auditor for `d=4` Lasserre-2/Terwilliger SDP, Gate v8 graph harness, `runs/round2_agy/` aggregator) + `p6_r2_lead` writing `SYNC_02_AGY.{md,json}` and `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`.
