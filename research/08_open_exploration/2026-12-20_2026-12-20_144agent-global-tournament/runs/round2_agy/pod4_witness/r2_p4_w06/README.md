# `r2_p4_w06` — `d=8` `P_4`-Tail `I'` Lift Optimization (`C_7^{⊠8}`)

## Overview
Systematic optimization of the `P_4`-tail `I'` lift on `C_7^{⊠3} ⊠ G_8` across coordinate-pair quotients, shift tables, `I_33` isomorphism classes, `C_5 ⊠ C_7^{⊠3}` catalysts, and direct 5D `C_7^{⊠5}` layer optimization targeting `M >= 12,144` in `C_7^{⊠8}`.

- **Finite lower-bound witness work only** (`is_candidate: false`, `gate_passed: false`; does not touch the certified corridor `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` or any closed Bucket 1–37 / Round-2 exclusion).
- **Headline result:** Improved the `P_4`-tail `I'` lift strictly past Round-1 `p4_w15` (`M=12,127`) to:
  - **`M = 12,143` (`+16` over `p4_w15`, tying the `d=8` world record)** in [`witness_d8_g8_p4tail_12143.txt`](witness_d8_g8_p4tail_12143.txt) — maximal, zero-conflict, **distinct** from staged `d8_stage21_12143.txt` (`∩ = 11,722`, `421` vertices different).
  - **`M = 12,135` (`+8` over `p4_w15`, built completely from scratch without `d8_stage21_12143`)** in [`witness_d8_g8_altopt_12135.txt`](witness_d8_g8_altopt_12135.txt) — maximal, zero-conflict.
  - **`M = 12,127`** (distinct unit-shift `d=(-1,0,0), |S0|=8, |free|=29, |I'|=10`) in [`witness_d8_g8_shift_12127.txt`](witness_d8_g8_shift_12127.txt) — maximal, zero-conflict.
  - **`M >= 12,144` was NOT achieved** in any tested search family.

---

## 1. Proved (Written Proof)
- **Exact `P_4`-Tail `I'` Reduction Theorem on `C_7^{⊠3} ⊠ G_8`:**  
  For `G_8` extracted from staged `d=7 (3,686)` (`tail=(5,6)`, weights `[327, 315, 32, 20, 5, 5, 3, 3]`, `710` vertices in `Z_7^5`, `alpha=367`, `alpha_f=371.0`), `P_2(32)` is isolated (optimal contribution `32 · 33 = 1,056`), and the tail `{P_4(5), P_5(5), P_6(3), P_7(3)}` has `P_4 - P_5 - P_7 - P_6` induced path. Since `S_4 ∪ S_5` and `S_6 ∪ S_7` must each be independent sets of `C_7^{⊠3}` contained in `Z_7^3 \ (N[S_1] ∩ N[S_2])`, the exact maximum weight of `(S_4, S_5, S_6, S_7)` for **any** valid `(S_0, S_1, S_2)` (`S_0 ⊥ S_1, S_0 ⊥ S_2`) is
  $$8\,\alpha\!\bigl(C_7^{\boxtimes 3} \setminus (N[S_1] \cap N[S_2])\bigr),$$
  achieved **with equality** by the `P_4`-tail `I'` lift (`P_4 ← I' \ N[S_2]`, `P_5 ← I' ∩ (N[S_2] \ N[S_1])`, `P_6 ← I' \ N[S_1]`, `P_7 ← I' ∩ (N[S_1] \ N[S_2])`).
- **Equivalence to `C_5 ⊠ C_7^{⊠3}`:** When `I_A = S_0 ∪ S_1` and `I_B = S_0 ∪ S_2` are both size-`33` independent sets and `K = |S_0| + |S_1| + |S_2| + |I'|`,
  $$M = 12,111 + 8\bigl(|I'| - |S_0|\bigr) = 12,111 + 8(K - 66).$$
  Thus beating `12,143` in this family requires `diff = |I'| - |S_0| >= 5` (`K >= 71`, `M >= 12,151`).

## 2. Computer-Assisted (Exact Arithmetic)
- **Coordinate-pair quotient census (`d7_3686`, `d7_3670`):** Across all `C(7,2)=21` coordinate pairs of `d7_3686`, `tail=(5,6)` (`k=8, tot=710, alpha=367, alpha_f=371.0`) is the **unique** small-`k` 5D quotient (second best `k=83`). On `d7_3670`, `tail=(4,5)` has `k=3, tot=367, alpha=alpha_f=367.0` (`gap=0`, second best `k=37`). Single-coordinate 6D quotients of `d7_3686` include `tail=(5,)` (`k=7, alpha=1109, alpha_f=1288.5`) and `tail=(6,)` (`k=10, alpha=1109, alpha_f=1228.67`).
- **`G_8` (`d7_3686`) vs `G_6` (`d8_stage21_12143`):** Extracting the unique 6-piece 5D quotient `G_6` of staged `d8_stage21_12143` (`tail=(0,1,2)`, weights `[327, 309, 32, 26, 8, 8]`, isomorphic to `C_5 ⊔ K_1`) shows `709/710` shared 5D vertices with `G_8`: `Q_0 == P_0 (327)`, `Q_2 == P_2 (32)`, `Q_4 == P_4 ∪ P_7 (8)`, `Q_5 == P_5 ∪ P_6 (8)`, `Q_3 (26) ⊂ P_1 (315)`, differing in **1 vertex of `P_3`**. Its 3D catalyst is a `K=70` independent set in `C_5 ⊠ C_7^{⊠3}` (`S_0=28, S_1=S_2=5, R=22, B=10, |I'|=32, |free|=263`, `diff=+4`), explaining why Round-1 `p4_w15` (which capped `|S_0| <= 12` and used unit shifts `S_2 = S_1 + d`) stopped at `12,127`.
- **Dual exact verification of all 3 materialized `d=8` witnesses** (Auditor A: `2^8`-clique multiplicity tensor + closed-neighborhood dilation over all `5,764,801` vertices; Auditor B: zero-shared-code blocked pairwise Lee-distance check over all `M(M-1)/2` pairs):

| File | `M` (`M^{1/8}`) | `S0, S1, S2, I'` (`diff`) | Layer counts `P0..P7` | Aud A / B | Free in `Z_7^8` | `∩ d8_12143` | `∩ p4w15_12127` |
|---|---:|---|---|---|---:|---:|---:|
| [`witness_d8_g8_p4tail_12143.txt`](witness_d8_g8_p4tail_12143.txt) | **12,143** (`3.239968213`) | `28, 5, 5, 32` (`+4`) | `[28, 5, 33, 5, 26, 6, 25, 7]` | PASS / PASS (`73,720,153` pairs) | **0** | `11,722` (`421` diff) | `64` |
| [`witness_d8_g8_altopt_12135.txt`](witness_d8_g8_altopt_12135.txt) | **12,135** (`3.239701318`) | `28, 5, 5, 31` (`+3`) | `[28, 5, 33, 5, 24, 7, 26, 5]` | PASS / PASS (`73,623,045` pairs) | **0** | `394` | `350` |
| [`witness_d8_g8_shift_12127.txt`](witness_d8_g8_shift_12127.txt) | **12,127** (`3.239434269`) | `8, 25, 25, 10` (`+2`) | `[8, 25, 33, 25, 6, 4, 5, 5]` | PASS / PASS (`73,526,001` pairs) | **0** | `1,097` | `1,061` |

- **`C_5 ⊠ C_7^{⊠3}` catalyst file:** [`best_c5_c73.txt`](best_c5_c73.txt) verified exact `K = 72` (`sizes_C5 = [17, 14, 14, 13, 14]`, `0` conflicts). *(Note: `K = 73` was reached in-solver during `c5_c73_opt` / `c5_c73_opt2` stdout runs at `sz=(15,15,14,15,14)` and `(13,16,14,14,16)` with `verify_all()==73`, not persisted separately because the writer tracked max `M`.)*

## 3. Numerical / Heuristic Search Summary (None Surpassed `12,143`)
- `p4tail_opt.c`: 15 `I_33` isomorphism classes × all 342 nonzero shifts (reachable `|S_0| <= 18`): best `M = 12,127` (`d=(-1,0,0), |S_0|=8, |free|=29, |I'|=10`).
- `p4tail_killer.c`: 25 diverse `I_33` seeds × localized balls/slabs `k ∈ {4..14}`: best scratch `M = 12,135` (`diff=+3`, attained across `k=4,5,6,7,9`); single-vertex `S_2`-drop on `d8_12143` all `<= 12,123`.
- `p4tail_altopt.c`: 3,000 3-way alternating trials on 40 `I_33` seeds: `426` hits of `12,127`, `17` hits of `12,135`, `0` hits `>= 12,143` from scratch.
- `c5_p4tail_opt.c`: 300 weighted SA restarts (`[327,315,20,8,8]+1056`): best `M = 12,127` (`layers=(31,2,2,19,14)`).
- `catalyst_deep_opt.c`: All 28 `S_0[i] → S_1` (`3` hits of `12,143` at `k=6, I'=31`), all 28 `S_0[i] → S_2`, all 378 pairs `S_0[i,j] → S_1` (`5` hits of `12,143` at `k=7, I'=30`), exhaustive 528 pairs of all 33 size-5 completions of `S_0=28` (`1` hit of `12,143`): **`0` hits `>= 12,144`**.
- `p4tail_12151_hunt.c`: All 28 `S_0[i]` removed (`k=6` completion pair sweep): `116` hits of `12,143`, **`0` hits `>= 12,144`**.
- `g5d_opt.c` (`G_6`, 6 layers `[28,5,5,22,10,33]`): `free=0`, `best_1d=0`, `30×80,000 = 2.4M` SA steps → **`best_M = 12,143`**.
- `g8_5d_opt.c` (`G_8`, 8 layers `[28,5,33,5,26,6,25,7]`): `free=0`, `best_1d=0` (`292` zero-cost plateau swaps), `40×80,000 = 3.2M` SA steps → **`best_M = 12,143`**.

## 4. Killed / Obstruction Notes
- Reaching `M >= 12,144` via `C_5 ⊠ C_7^{⊠3}` with `|S_0|+|S_1|=|S_0|+|S_2|=33` requires `K >= 71` simultaneously with two adjacent pairs tight at `33`; unweighted `alpha(C_5 ⊠ C_7^{⊠3}) >= 72` (verified on disk) / `73` (in-solver) distributes mass evenly (`~14–16` per layer) rather than concentrating `33` on two adjacent pairs.
- Single-vertex `S_2`-drop on `d8_12143` cannot offset `-20` (all 5 drops kept `alpha(free)=32`, `M=12,123`).
- Both `G_6` and `G_8` 5D embeddings of `M=12,143` are 1-insertion rigid (`free=0, best_1d=0` across all `16,807×6` and `16,807×8` pairs).

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w06/script.py
```
Runtime: `10.879s`. Zero compiled binaries remain in this directory.
