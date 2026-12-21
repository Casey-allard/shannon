# c7-t-w3 — Phase 4 (task-69): certified real certificates / Krawczyk for hard P3/77 and F567 O34

**Agent:** `c7-t-w3` · **Pod:** `pod_t_tensor` · **Phase:** 4 · **Date:** 2026-12-21
Pinned Python 3.15, `-B -W error`, no installs/git/network/pycache/binaries. Exact ranks/rational certificates use `Fraction`; Krawczyk interval arithmetic uses IEEE binary64 with outward rounding (`math.nextafter`). **No finite-level-only Θ claim.**

## 0. Bottom line

- **Persisted maps for Phase-2 "exact per log" certificates:** `P3rec2`, `P3rec3` (rank `(7,7,7)`) and `P3rec4` (rank `(7,6,7)`) block-ansatz `A=B` rational maps are now explicitly stored (verified over Q) in `outputs/p4_screen_all.json` under `maps_rational`. Total **9 exact rational D4 certificates** among the 34 screened candidates: `P3rec0,1,2,3,4,5,7,12,14` (coordinate or block ansatz).
- **New full-rank (64×64) generic Krawczyk certificates — 4 hard 77-support candidates reach maps-only Jacobian rank 64 and pass Krawczyk64:**
  - `E77_9_rank(7,7,7)_sz33` — **ACCEPTED by w1 exact-rational Fraction audit** (lead message) ⇒ `Q(T) ≥ 4` computer-assisted exact.
  - `E77_8_rank(7,7,6)_sz34`, `E77_20_rank(7,7,6)_sz34`, `E77_30_rank(7,7,6)_sz34` — outward-rounded float interval Krawczyk64 PASS (margins `9.877e-11`, `8.956e-11`, `9.954e-11`; radius `1e-10`), **independent exact-rational audit pending** (Pod V/w1). If audited valid, `Q(T) ≥ 4` over R/C for each.
  - Complete certificates (xstar 84 floats, free/fixed variable indices, radius, margin, status) are in `outputs/p4_krawczyk64_certificates.json`.
- **O34_allones:** F357/F367 accepted Phase-2 `Q≥4` via Pod V-audited repaired 40×40 Krawczyk (cited). **F567 remains numeric-only/undecided**: symmetric ansatz max rank 39; general non-symmetric maps max maps-only rank 58 (multiple seeds + 24 nullspace-perturbation restarts); no rank64 point found, so no full-rank Krawczyk64.
- **Rank search (all 23 remaining numeric-only candidates, modest multi-seed budget):** only `E77_8`, `E77_20`, `E77_30` reached rank 64. The four rank-`(7,7,5)` candidates (`E77_6/13/16/28`) reached ranks 58/59/58/56 only; `P3rec6/8/9/10/11/13/15` reached 51–59. **No rank64 for any hard P3 candidate; no rectangular rank-r<64 interval-Newton certificate produced.** After the 9 exact rational + 4 Krawczyk64 (+ O34 357/367 from phase2) the remaining undecided under our phase-4 screen are **19 candidates**: O34_allones_567 (1), hard P3 P3rec6/8/9/10/11/13/15 (7), hard 77 E77_0/2/6/7/10/11/13/16/17/24/28 (11).
- All screened candidates have certified `F_theta` upper endpoints `≥4` (no spectral value in the window); numeric D4 residuals for the 19 remaining undecided are `~1e-16..1e-15` (diagnostic only). No `Q(T)=3` witness, no `Q~(T)<θ`, no new `H<θ`.

## 1. Exact cancellation/new results

### 1.1 Exact rational D4 certificates (Q-verified, maps persisted)
From `scripts/p4_screen_all.py` / `outputs/p4_screen_all.json` (all entries exact integer/Fraction, `(A⊗B⊗C)T=D4` verified entrywise over Q):
- Coordinate projection onto `W` with `T|_{W^3}` diagonal:
  - `P3rec0` rank `(7,7,7)`: `W=(1,3,4,6)`;
  - `P3rec1` rank `(7,7,7)`: `W=(1,3,5,6)`;
  - `P3rec5` rank `(7,6,7)`: `W=(1,3,4,6)`;
  - `P3rec7` rank `(7,7,6)`: `W=(0,2,4,6)`;
  - `P3rec12` rank `(7,7,6)`, `P3rec14` rank `(7,6,7)`: stored in JSON.
- Block ansatz `A=B` (0/1 partition indicator, C solved over Q): `P3rec2`, `P3rec3` (rank `(7,7,7)`), `P3rec4` (rank `(7,6,7)`).
- Rational maps `A,B,C∈Q^{4×7}` are stored under `candidates[name].maps_rational` in `outputs/p4_screen_all.json`.

### 1.2 Full-rank generic Krawczyk64 (float outward-rounded intervals, audit status noted)
`scripts/p4_krawczyk_general.py`: at a numeric D4 solution, compute the full maps-only Jacobian (64×84); if rank 64, choose 64 independent columns by complete pivoting, fix the remaining 20 variables at the numeric float values, and verify the Krawczyk operator `K(X) = m - B F(m) + (I - B J(X))(X-m)` on an interval box `X=m±r` for **all 64 equations** (no omitted rows) with outward-rounded intervals (`iv_add/iv_sub/iv_mul` using `math.nextafter`; arbitrary fixed binary64 `B`). `K(X) ⊂ int X` checked strictly.

| candidate | ranks | max rank | residual | Krawczyk64 | margin | audit |
|---|---|---:|---|---|---:|---|
| `E77_9_rank(7,7,7)_sz33` | `[7,7,7]` | 64 | `7.688e-15` | PASS | `9.547e-11` | **ACCEPTED w1 exact-rational audit** |
| `E77_8_rank(7,7,6)_sz34` | `[7,7,6]` | 64 | `2.972e-16` | PASS | `9.877e-11` | pending |
| `E77_20_rank(7,7,6)_sz34` | `[7,7,6]` | 64 | `2.669e-16` | PASS | `8.956e-11` | pending (PodV/w1 auditing) |
| `E77_30_rank(7,7,6)_sz34` | `[7,7,6]` | 64 | `3.917e-16` | PASS | `9.954e-11` | pending |

If valid, each certificate proves existence of a real solution `(A,B,C)∈R^{4×7×3}` of all 64 equations `(A⊗B⊗C)T=D4`, hence `Q(T) ≥ 4` over R and C. Caveat: our new passes use outward-rounded **binary64 interval arithmetic**, not exact-rational intervals; w1's exact-rational Fraction audit accepted `E77_9`; independent exact-rational audits for the other three are pending. `outputs/p4_krawczyk64_certificates.json` contains full `xstar_maps_flat_float_84`, free/fixed indices, radii, margins.

### 1.3 F567 O34 attempts (all failed to reach rank 64)
- Phase-2 repaired 40-row symmetric ansatz: no rank-40 symmetric point (best 39); original 36-row Krawczyk withdrawn.
- Phase-4 general non-symmetric maps (84 vars): multiple seed batches × restarts; max maps-only Jacobian rank **58** at residual `1.75e-16`.
- Phase-4 nullspace perturbation: 24 restarts `x + ε v` (v in 26-dim approximate kernel of J at numeric solution, ε∈{1e-2,3e-2,1e-1,3e-1}) + least-squares refinement; max rank **58**, best residual `6.53e-17`. No rank64 point found. F567 remains numeric-only.

### 1.4 Rank search over all remaining candidates (`outputs/p4_rank_search_all.json`)
23 remaining numeric-only candidates searched (5 seeds × 2 restarts). Rank64 reached only by `E77_8`, `E77_20`, `E77_30` (all certified above) plus `E77_9` already certified. Highest ranks of others: `O34_567` 58; hard P3 `P3rec6` 56, `P3rec8` 55, `P3rec9` 56, `P3rec10` 56, `P3rec11` 57, `P3rec13` 51, `P3rec15` 59; hard 77 `E77_0` 56, `E77_2` 60, `E77_6` 58, `E77_7` 60, `E77_10` 56, `E77_11` 60, `E77_13` 59, `E77_16` 58, `E77_17` 61, `E77_24` 56, `E77_28` 56. No rectangular rank-r<64 interval-Newton certificate was produced; remaining rows were not certified.

## 2. Certified spectral-point bounds / audits
- `p4_screen_all.json` records exact Q-ranks and certified uniform-theta intervals `F_theta ∈ [max(3.5, exact identity-purity lower), exact flattening-rank upper]` for all 34 candidates. Every upper endpoint is `≥4` (no interval intersection with `(3.25884,3.31767)`).
- All-`H` seal: any admissible `H` (M1 monotone, M2 submultiplicative, M3 `H(⟨m⟩)≥m`) satisfies `H(T)≥Q~(T)≥Q(T)`. Hence exact/rational or audited `Q(T)≥4` certificates seal the corresponding tensor at `≥4>θ` for every admissible `H` (additive or not). `Q(T)≥4` is a lower bound on the upper-bound functional `Q~`; it does not improve `Θ(C7)` and no finite-only Θ claim is made.
- No `Q(T)=3` sound tensor found; no `Q~(T)<θ`; no new `H<θ`. **Missing lemma unchanged:** sound C7-fitting `T` with `Q(T)=3` and certified `Q~(T)<θ` (weaker `<3.5`), equivalently explicit spectral point/`H` with `H(T)<θ`; or prove `Q(T)≥4` for all sound C7-fitting tensors.

## 3. Files
- `scripts/w3p4_lib.py` — exact rank/log/purity/F bounds, D4 numeric/exact tools, masks.
- `scripts/p1_block_ansatz.py`, `scripts/p1_candidates.py`, `scripts/p2_o34_probe.py`, `scripts/p2_krawczyk.py` — copied/adapted phase-2 helpers.
- `scripts/p4_screen_all.py` → `outputs/p4_screen_all.json/.log` — 34-candidate screen: ranks, F intervals, coordinate cert, float-filtered block-ansatz exact cert (maps persisted), numeric residual, maps-only Jacobian rank.
- `scripts/p4_krawczyk_general.py` → `outputs/p4_krawczyk_general.json/.log`, merged `outputs/p4_krawczyk64_certificates.json` — generic full-rank-64 Krawczyk64 and stored `xstar`; 4 PASS records (`E77_9`, `E77_8`, `E77_20`, `E77_30`; first audited/accepted).
- `scripts/p4_rank_search_all.py` → `outputs/p4_rank_search_all.json/.log` — broader rank search (23 candidates) + F567 perturbation; E77_8/E77_30 Krawczyk64 records.
- `outputs/p4_rank_search.json` — earlier F567/rank5 rank diagnostics.
- `outputs/p4_summary.json` — consolidated status, counts (9 exact rational, 4 Krawczyk64, 19 undecided + O34 357/367 phase-2 accepted), limitations.

## 4. Honest limitations
- Our Krawczyk64 checks use outward-rounded IEEE binary64 interval arithmetic; only `E77_9` has so far been accepted by w1's exact-rational Fraction audit. `E77_8/E77_20/E77_30` are claimed passes pending independent exact-rational audit. Do not cite them as established until audited.
- Only full-rank-64 square systems are certified; no rectangular rank-r<64 interval Newton was implemented. 19 candidates remain numeric-only; their D4 residuals `~1e-16` are diagnostic, not proofs.
- F567 O34: max rank 58 (general) / 39 (symmetric); no rank64 found, so no real-existence certificate from this route.
- No Q=3 candidate or H<theta; no finite-only Θ claim. Calibrations inherited from prior phases (C5 √5, G27 7<9, K2/edgeless, C7 corridor); no new calibration run.
