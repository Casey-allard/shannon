# c7-t-w3 — Phase 5 (task-76): more rank search + Krawczyk64; rectangular attempt; F567 O34

**Agent:** `c7-t-w3` · **Pod:** `pod_t_tensor` · **Phase:** 5 · **Date:** 2026-12-21
Pinned Python 3.15, `-B -W error`, no installs/git/network/pycache/binaries. Exact ranks use `Fraction`; Krawczyk intervals are IEEE binary64 outward-rounded (`math.nextafter`). **No finite-level-only Θ claim.**

## 0. Bottom line

- **New full-rank Krawczyk64 pass — later ACCEPTED by Pod V exact-rational audit:** `E77_17_rank(7,7,7)_sz32` reaches maps-only Jacobian rank **64** (`residual 2.158e-13`) and passes generic Krawczyk64 on all 64 equations: `radius 1.0320104604636456e-8`, `min margin 7.71392660858794e-9`. Full certificate (`xstar` 84 floats, free/fixed variable indices, radius/margin) is in `outputs/p5_search.json` under `krawczyk64_new`. Pod V accepted the exact-rational audit (margin `2.1839e-7`), so this gives `Q(T) ≥ 4` over R/C for this hard 77-support tensor (accepted computer-assisted exact).
- **Phase-4 four Krawczyk64 seals are accepted by Pod V/w1 exact-rational Fraction audits** (`E77_9`, `E77_20`, `E77_8`, `E77_30`; per phase-5 brief), so those are established (`Q(T)≥4`). Together with new `E77_17`, five hard 77-support escape candidates now have accepted full-rank Krawczyk64 certificates (all audited/accepted by Pod V).
- **F567 O34 remains numeric-only/undecided:** symmetric ansatz max rank 39; general non-symmetric max maps-only rank **58** (phase-4 and phase-5 expanded seeds + phase-5 20 nullspace-perturbation restarts); no rank-64 point found, hence no Krawczyk64.
- **New hard candidate `coordblock_p3_23_ones`** (O = `[(0,6,0),(1,1,0),(2,1,2),(3,2,3),(3,4,3),(4,5,4),(5,6,5)]`, 7 offdiag, 14 nnz; exact ranks `(7,7,7)`, P3-fitting): expanded seed search max maps-only rank **56**, numeric D4 residual `1.29e-16`; no coordinate cert (w4), no A=B block cert (w4), no rank64 point ⇒ numeric-only.
- **Expanded rank search on all 20 remaining candidates** (`outputs/p5_search.json`, `scripts/p5_search.py`): only `E77_17` reached rank 64. Max ranks: `O34_567` 58; `P3rec6` 56, `P3rec8` 55, `P3rec9` 56, `P3rec10` 56, `P3rec11` 57, `P3rec13` 51, `P3rec15` 59; `E77_0` 56, `E77_2` 60, `E77_6` 58, `E77_7` 60, `E77_10` 56, `E77_11` 60, `E77_13` 59, `E77_16` 58, `E77_17` **64**, `E77_24` 56, `E77_28` 56; `coordblock_p3_23_ones` 56. Nullspace-perturbation (20 restarts each for max-rank≥59 candidates + F567) found no additional rank64: `E77_2/7/11` max 60, `E77_13` 59, `P3rec15` 59, F567 58.
- **Rectangular/cokernel interval-Newton for rank r<64 candidates: NOT PRODUCED (honest).** For r<64 the 64×64 square system obtained by fixing 20 variables remains singular; plain Krawczyk cannot strict-include on cokernel directions. A complete all-64 certificate would require IFT elimination of r equations plus a second-order/degree argument for the remaining 64−r equations (which vanish to first order at the singular solution); this was not completed. No candidate with r<64 is claimed sealed by interval methods.
- No `Q(T)=3` witness, no `Q~(T)<θ`, no new `H<θ`. All screened candidates have certified `F_theta` upper endpoints `≥4` (phase-4 values carry over; no interval in the window). Missing lemma unchanged.

## 1. Methods / exact status

### 1.1 Krawczyk64 (`scripts/p4_krawczyk_general.py`, invoked by `scripts/p5_search.py`)
For a numeric D4 solution `x*` (84 floats = A,B,C∈R^{4×7}), compute the full maps-only Jacobian (64×84). If rank 64, select 64 independent columns by complete pivoting, fix the other 20 variables at the float center, and verify the Krawczyk operator on `X=m±r` for all 64 equations with outward-rounded IEEE binary64 intervals (`iv_add/iv_sub/iv_mul` via `math.nextafter`, fixed binary64 `B=inv(Jsel)`). Strict inclusion `K(X) ⊂ int X` is required. Each pass record stores `xstar_maps_flat_float_84`, `free_vars`, `fixed_vars`, `radius`, `min_margin`, `status`.

| candidate | ranks | residual | radius | margin | audit status |
|---|---|---:|---:|---:|---|
| `E77_9_rank(7,7,7)_sz33` | `[7,7,7]` | phase4 | `1e-10` | `9.55e-11` | **accepted Pod V/w1 exact-rational audit** |
| `E77_8_rank(7,7,6)_sz34` | `[7,7,6]` | phase4 | `1e-10` | `9.88e-11` | **accepted Pod V/w1 exact-rational audit** |
| `E77_20_rank(7,7,6)_sz34` | `[7,7,6]` | phase4 | `1e-10` | `8.96e-11` | **accepted Pod V/w1 exact-rational audit** |
| `E77_30_rank(7,7,6)_sz34` | `[7,7,6]` | phase4 | `1e-10` | `9.95e-11` | **accepted Pod V/w1 exact-rational audit** |
| `E77_17_rank(7,7,7)_sz32` | `[7,7,7]` | `2.158e-13` | `1.032e-8` | `7.714e-9` | **PASS claimed; exact-rational audit PENDING** |

If audited valid, `E77_17` has a real D4 restriction, hence `Q(T)≥4` over R and C; by the all-`H` seal (`H≥Q~≥Q`), every admissible `H` then gives `H(T)≥4>θ`.

### 1.2 Expanded rank search (`outputs/p5_search.json`, `p5_search.log`)
Seeds `[3,11,23,37,41,53,67,79]`, 2 restarts each, `max_nfev=120`, on the 20 remaining candidates. Only `E77_17` reached 64 (and was certified). Full per-candidate max-rank table in `outputs/p5_summary.json`. Nullspace-perturbation intensification: for each candidate with max rank ≥59 and F567, 20 perturbed restarts `x+ε v` (v in approximate kernel of J at a numeric solution, ε∈{1e-2,3e-2,1e-1,3e-1,1}) + least-squares refinement; results logged in `p5_search.json → perturbation`; no new rank64.

### 1.3 F567 O34
- Phase-2: symmetric ansatz max rank 39 (no rank-40 point; original 36-row Krawczyk withdrawn).
- Phase-4/5: general non-symmetric maps max maps-only rank **58**; phase-5 perturbation 20 restarts max 58 (best residual `8.31e-17`). No rank64 ⇒ no Krawczyk64; F567 remains **numeric-only** (D4 real solution exists numerically but no complete certificate).

### 1.4 Rectangular/cokernel idea (not completed)
For a rank-`r<64` point, one could select r independent rows/columns, use Krawczyk/IFT to solve r equations for r variables as functions of the remaining 84−r variables, and then treat the remaining 64−r equations on the resulting manifold. At the singular solution the reduced map has zero first derivative, so a plain interval Newton does not apply; a second-order/Taylor or topological-degree certification would be needed. No such certificate was produced; this remains open for the 14 still-numeric hard P3/77 candidates + F567 + coordblock candidate.

## 2. Spectral-point bounds / all-H seal
- Phase-4 certified uniform-`theta` intervals `F_theta ∈ [max(3.5, exact identity-purity lower), exact flattening-rank upper]` carry over: all upper endpoints `≥4`, none in `(3.25884,3.31767)`. New candidate `coordblock_p3_23_ones` exact ranks `(7,7,7)`; no spectral value in window.
- Any admissible `H` satisfies `H(T)≥Q~(T)≥Q(T)`; audited `Q(T)≥4` seals tensor at `≥4>θ` for every admissible `H`. `Q(T)≥4` does not improve `Θ(C7)`; no finite-only Θ claim.
- No new `H<θ`; no `Q(T)=3` witness.

## 3. Files
- `scripts/w3p5_lib.py`, `p1_block_ansatz.py`, `p1_candidates.py`, `p2_o34_probe.py`, `p2_krawczyk.py`, `p4_krawczyk_general.py`, `p4_screen_all.py`, `p4_rank_search_all.py` — copied/adapted phase-4 exact/interval tools (get_T_by_name extended for `coordblock_p3_23_ones`).
- `scripts/p5_search.py` → `outputs/p5_search.json/.log` — expanded rank search + Krawczyk64 + perturbation; full `xstar` etc. for `E77_17`.
- `outputs/p5_summary.json` — consolidated machine-readable status (new candidate, rank table, audit statuses, limitations).
- `outputs/p5_search.log` — captured stdout.

## 4. Honest limitations
- Krawczyk64 uses outward-rounded binary64, not exact-rational intervals; only `E77_9/8/20/30` have accepted Pod V/w1 exact-rational audits. `E77_17` is a **claimed pending audit** pass.
- Rank search is randomized/seeded and finite-budget; failure to find rank64 does not prove no rank64 point exists for a candidate.
- Rectangular rank-r<64 interval-Newton not completed; 14 numeric-only hard P3/77 + F567 O34 + coordblock candidate remain without complete `Q≥4` certificates from our work.
- No Q=3 tensor found; no Q~<θ; no H<θ; no finite-only Θ claim. Calibrations inherited from prior phases (C5 √5, G27 rank7<9, K2/edgeless, C7 corridor); no new calibration run.

## 5. Phase-5 late updates (from lead/Pod V, and extra rank search)

- **Pod V audited and ACCEPTED `E77_17_rank(7,7,7)_sz32` Krawczyk64** (exact-rational margin `2.1839e-7`); together with phase-4 accepted `E77_9/8/20/30`, five hard 77 candidates have accepted `Q(T)≥4` via Krawczyk64.
- **w2 Phase-5 exact block/partial certificates (w5/PodV-audited) seal all 7 hard P3 (incl `P3rec9`) plus `E77_2`, `E77_7`, `coordblock_p3_23_ones`** (and `E77_17` also accepted). Those no longer need our rank work.
- **Remaining certificate-less hard set = 9 candidates:** `E77_0`, `E77_6`, `E77_10`, `E77_11`, `E77_13`, `E77_16`, `E77_24`, `E77_28`, `F567 O34_allones`.
- **Extra seeded rank search** for these (`scripts/p5_extra_search.py`, `outputs/p5_extra_search.json/.log`; seeds 101..149 × 2 restarts, `max_nfev=120`): no rank-64 point found. Max maps-only ranks: `E77_0` 56, `E77_6` 58, `E77_10` 56, `E77_11` 60, `E77_13` 59, `E77_16` 58, `E77_24` 56, `E77_28` 56, `F567 O34` 58. All remain numeric-only from our side.
- `E77_17` full certificate is additionally persisted standalone in `outputs/p5_krawczyk64_certificates.json` (xstar 84 floats, free/fixed vars, radius, margin, accepted status).
