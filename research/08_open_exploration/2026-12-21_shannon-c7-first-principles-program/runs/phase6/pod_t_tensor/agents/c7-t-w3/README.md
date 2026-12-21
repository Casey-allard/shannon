# c7-t-w3 — Phase 6 (task-82): symmetric 40×40 Krawczyk for the 9 remaining hard candidates

**Agent:** `c7-t-w3` · **Pod:** `pod_t_tensor` · **Phase:** 6 · **Date:** 2026-12-21
Pinned Python 3.15, `-B -W error`, no installs/git/network/pycache/binaries. Interval arithmetic: outward-rounded IEEE binary64 (`math.nextafter`). **No finite-level-only Θ claim.**

## 0. Bottom line

Exploiting the lead's mode-swap symmetry discovery, we implemented the **symmetric 40×40 Krawczyk** for all 9 remaining candidates (`scripts/p6_krawczyk40_all.py`, `scripts/p6_fast_rem.py`, `scripts/p6_refine_rank40.py`): for swap pair `(a,b)` the two swapped-mode maps are equal (`M,M`), remaining map `C` free (56 variables); the 64 target equations collapse to **40 distinct equations** (24 rows are exact duplicates because `T` and the ansatz are swap-invariant, `Φ[swap(o)]=Φ[o]`). If a numeric symmetric solution has rank 40 of the 40×56 distinct-row Jacobian, we select 40 independent columns by complete pivoting, fix 16 variables at float centers, and verify Krawczyk inclusion on **all 40 distinct equations** (covering all 64 target entries) with outward-rounded intervals.

**4 passes found and accepted/audited:**
| candidate | swap | radius | our margin | status |
|---|---|---:|---:|---|
| `E77_0` | (0,1) | `1e-10` | `9.993839e-11` | **ACCEPTED PodV + w1 exact-rational audit** (lead) |
| `E77_10` | (0,1) | `1e-10` | `9.888617e-11` | **ACCEPTED PodV + w1 exact-rational audit** (lead) |
| `E77_11` | (0,1) | `1e-10` | `9.995604e-11` | **ACCEPTED PodV + w1 exact-rational audit** (lead) |
| `E77_24` | (0,1) | `1e-10` | `9.975826e-11` | **ACCEPTED by w1 exact-rational audit** (margin `9.9998e-11`; lead), PodV auditing |

Each pass (if audit valid) proves existence of a real `(A⊗B⊗C)T=D4` ⇒ `Q(T) ≥ 4` over R/C, hence `H(T) ≥ 4 > θ` for every admissible `H`. Full records — `xstar_maps_flat_float_56` (`[M.ravel()(28), C.ravel()(28)]`), `free_vars`, `fixed_vars`, `selected_rows`, `radius`, `min_margin`, `numeric_residual`, `status` — are in `outputs/p6_krawczyk40_all.json`.

**5 remaining candidates — NO Krawczyk40 pass (honest):**
- `E77_6`: symmetric rank 40 LS points found (5 hits) but best residual only `8.83e-6` after refinement with analytic-Jacobian least squares; not a solution ⇒ no Krawczyk40.
- `E77_13`: rank 40 hit 8 times, best refined residual `8.38e-7`; not a solution ⇒ no Krawczyk40.
- `E77_16`: rank 40 only at high residual `1.03e-5`.
- `E77_28`: rank 40 only at high residual `2.09e-5`.
- `F567_O34`: rank 40 only at high residual `2.09e-5` (symmetric max rank 39 in Phase-2 search; no pass).
These high-residual rank-40 points are local least-squares near-solutions, **not** exact D4 restrictions; we do not claim `Q≥4` for these five. Rank-40 local points for `E77_6/13/16/28/F567` are recorded with their residuals in `outputs/p6_krawczyk40_all.json` (status `NO_REFINED_RANK40_PASS` / `RANK40_FOUND_HIGH_RESIDUAL_NO_PASS`).

## 1. Implementation details
- `scripts/w3p6_lib.py`, `p1_block_ansatz.py`, `p1_candidates.py`, `p2_o34_probe.py`, `p2_krawczyk.py`, `p2_krawczyk40.py` — copied/adapted phase-2 helpers (exact ranks, symmetric numeric solver `find_sym_numeric`, interval helpers).
- `scripts/p6_krawczyk40_all.py` — builds the 8 E77 supports from phase-2 w4 `escape77_milp.json` and F567 O34 from phase-1 w2 `phase1_invariants.json`; symmetric 40-row Krawczyk with interval `Φ(m)`, interval derivative templates, `B=inv(Jsel)` float, strict inclusion `K(X)⊂int X`. Ran seeds 1..24 with `find_sym_numeric` (numeric-Jacobian least squares); passed E77_0 (seed 1), E77_10 (seed 4), E77_11 (seed 1); E77_24 was then found by the analytic-Jacobian fast search.
- `scripts/p6_fast_rem.py` — analytic-Jacobian `least_squares` (56 vars, 64 residuals) with 30 random starts each for E77_6,13,16,24,28,F567; found `E77_24` exact rank-40 solution (`residual 3.78e-16`) and certified `KRAWCZYK40_PASS`; other candidates only high-residual rank40 local points (e.g. 7.46e-6..2.09e-5).
- `scripts/p6_refine_rank40.py` — attempted to refine rank40 local points with `max_nfev=3000` analytic-Jacobian least squares (40 starts each); E77_6 best refined residual `8.83e-6`, E77_13 `8.38e-7`; others no pass. (Stopped at lead final call.)
- `outputs/p6_krawczyk40_all.json` — all 9 records; `outputs/p6_summary.json` — consolidated status; logs `p6_krawczyk40_all.log`, `p6_fast_rem.log`, `p6_refine_rank40.log`.

## 2. Relation to previous results / calibration
- Phase-4/5 accepted: E77_9, E77_8, E77_20, E77_30, E77_17 Krawczyk64 (Pod V/w1 exact-rational audits); E77_2, E77_7, E77_17 also w2 exact block/partial certs; all 7 hard P3 and `coordblock_p3_23_ones` sealed by w2 Phase-5 exact certs (Pod V/w5 audited). `O34_allones` F357/F367 accepted via repaired 40×40 Krawczyk (Phase 2); F567 remains no-pass here.
- All-`H` seal: any admissible `H` (M1 monotone, M2 submultiplicative, M3 `H(⟨m⟩)≥m`) satisfies `H(T)≥Q~(T)≥Q(T)`. Audited `Q(T)≥4` seals at `≥4>θ` for every admissible `H`. No `Q(T)=3` witness, no `Q~(T)<θ`, no new `H<θ`; no finite-only Θ claim.
- Missing lemma unchanged: exhibit a sound C7-fitting `T` with `Q(T)=3` and certified `Q~(T)<θ=3.3176672073940954` (weaker `<3.5`), equivalently an explicit spectral point/H with `H(T)<θ`; or prove `Q(T)≥4` for all sound C7-fitting tensors.

## 3. Honest limitations
- Krawczyk40 intervals are outward-rounded binary64, not exact-rational; E77_0/10/11 accepted PodV+w1 exact-rational audit, E77_24 accepted by w1 exact-rational audit (PodV auditing), per lead. Our raw margins are ~9.89e-11..9.99e-11 (radius 1e-10).
- Five candidates (E77_6,13,16,28,F567_O34) have no pass; rank40 local LS points with residual ~1e-5 are NOT exact solutions and must not be cited as Q≥4 certificates. Rectangular/cokernel interval methods for rank<40 not produced.
- `p6_refine_rank40.py` was stopped at lead final call; refinement not exhaustive (40 starts each).
- No new calibration run (inherited C5=√5, G27 7<9, K2/edgeless, C7 corridor).
