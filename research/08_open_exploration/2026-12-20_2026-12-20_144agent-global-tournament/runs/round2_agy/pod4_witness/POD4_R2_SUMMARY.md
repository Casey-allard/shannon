# Pod 4 Round-2 Synthesis (`pod4_witness` — `r2_p4_lead`)

**Date:** 2026-12-20  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (Python `3.15.0`)  
**Verifier:** [`r2_p4_lead/script.py`](r2_p4_lead/script.py) → [`r2_p4_lead/output.json`](r2_p4_lead/output.json) & [`witness_catalog_r2.json`](witness_catalog_r2.json)  
**Scope:** Independent dual-method verification of all Pod 4 Round-2 workers (`r2_p4_w01..w27`), staged record baselines, Gate v8 counterexample library, Round-2 Exclusions 1–3, and the `p4_w09`/`p4_w11` witness audits. **Lower-bound witnesses & counterexample verification only — no asymptotic `Theta(C_7)` upper bound is claimed (`is_candidate: false`, `gate_passed: false`).**

---

## 1. Executive Headline Verdict

| Target | Status | Exact Verified Result |
|---|---|---|
| **`d=6` record (`M > 1,118`)** | **BROKEN — NEW RECORD** | **`M = 1,119`** (`rate = 1119^(1/6) = 3.222095050286`, `+1` over `stage25` `1,118`, `+10` over `stage22` `1,109`). Independently discovered by both `r2_p4_w09` (`6` distinct files) and `r2_p4_w10` (`4` distinct files): **`10/10` pairwise distinct, `0`-conflict, maximal (`uncovered = 0`) independent sets** in `C_7^6`. |
| **`d=7` record (`M > 3,686`)** | **NOT BROKEN** | Best verified remains **`M = 3,686`** (`rate = 3.232272032089`). `25` `M=3,686` files = **`23` unique canonical maximal sets** (new `k9/k10_S2star`, 43-fiber dispersed, flattened frontier). |
| **`d=8` record (`M > 12,143`)** | **NOT BROKEN** | Best verified remains **`M = 12,143`** (`rate = 3.239968212767`). `4` unique canonical maximal `M=12,143` sets (`staged`, `r2_p4_w06` `P_4`-tail lift `∩=11,722`, `r2_p4_w13` `minmax` `∩=11,118`, `minmax_deep` `∩=10,636`). |
| **`p4_w09` (`d=7 M=3,674`)** | **CONFIRMED & PERSISTED** | `r2_p4_w23`: reproduced, triple-verified, maximal (`uncovered = 0`), `canon_sha256: 17a68d12ebb5...`, `coords` TXT identically matches decoded big-endian base-7 `ids` TXT. |
| **`p4_w11` (`d=7 M=3,565`)** | **CONFIRMED & PERSISTED** | `r2_p4_w24`: reproduced, persisted (`witness_d7_3565.json`), dual-verified, maximal (`uncovered = 0`), `canon_sha256: adc50a9db680...` (`-105` vs `3,670`, `-121` vs `3,686`). |
| **Gate v8 CE library** | **PASS (`22/26` w27; `26/26` w/ lead supplements)** | `r2_p4_w27`: `64/64` entries PASS (`36/36` co-homs, `0` disagreements) covering `22/26` expected graphs; 4 graphs absent as standalone `w17..w26` witness entries (`C_11`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`) verified directly by `r2_p4_lead` (`M=5, 5, 10, 7`). |
| **Exclusions 1–3** | **ALL 3 CONFIRMED** *(1 precision note)* | **Excl 1 (`POD1C`):** exact `Q(rho)` `6137/20000 * vartheta(C_7) = 1.0180261825888781 > 1`. **Excl 2 (`Shearer`):** strictly `> vartheta(C_7)` for all tested `k < d` (min `3.33817453` at `d7_3670 k=6`), **flagging literal `>= 3.419` fails** at `d6_1109 k=5`, `d7_3670 k=5,6`, `d7_3686 k=6`, `d8_12143 k=6,7`. **Excl 3 (`P_3^d`):** exact `Fraction` `d=10` `|Phi-1| = 8.010355185383964e-08 <= 3.24e-7` (width `1.17e-42`), `S` (`260`) & `I_ext` (`882`) dual-PASS. |

---

## 2. Independent Dual-Method Verification Totals (`r2_p4_lead/script.py`)

Every explicit witness across `staged_baseline` (7 codes) and all `23` witness-bearing Round-2 workers (`r2_p4_w01..w15, w17..w24`) was independently verified by **both**:
1. **Method A:** Exact Python arbitrary-precision integer bitmasks (`B[j][c]` coordinate bitmasks on `Z_q^d` / adjacency bitmasks on general graphs / color+coord bitmasks on `H ⊠ Z_7^d`).
2. **Method B:** Exact vectorized NumPy chunked all-pairs cyclic Lee distance (`min(|u_j-v_j|, q-|u_j-v_j|) <= 1`, strict upper triangle) / exact symmetric loopless adjacency submatrix check.

- **Adversarial self-tests:** **`10/10` PASS** (positive + conflict, duplicate, out-of-range, wrap-around Lee, invalid co-homomorphism, `C_5 ⊠ C_7^3` mutations).
- **Verified entries:** **`389/389` PASS**, **`0` failed**, **`0` method disagreements**.
- **Unique canonical SHA-256 witnesses:** **`305`**.
- **Co-homomorphisms verified:** **`36/36` PASS** (`w19`: `21`, `w20`: `3`, `w21`: `12`; matches `r2_p4_w27`).
- **`G_27` exact checks:** `SRG(27, 10, 1, 5)`, exact `Q`-rank of `I_27 - A_{G_27}` = **`7`**, **`72/72`** size-6 independent sets dual-PASS, `G_27 ⊠ Schlafli` diagonal `M = 27` dual-PASS.
- **Workers accounted for:** **`27/27`** (`23` with explicit disk witnesses verified in `389/389` + `4` census/exclusion/index workers `w16, w25, w26, w27` audited/spot-checked).
- **Runtime:** `36.635 s`. Skipped metadata file: `r2_p4_w04/modes_3686_top48.txt`.
- **Hygiene:** `0` stray `__pycache__`, `.pyc`, `.o`, `.out`, `.so`, `.dylib`, or non-script executables anywhere under `pod4_witness/`.

---

## 3. Epistemic Separation: Computer-Assisted Exact vs. Numerical vs. Proved vs. Killed

### A. Computer-Assisted (Exact Arithmetic) — Max Verified `C_7^d` Sizes
- `C_7^3`: `M = 33` (`rate = 3.207534329996`, `r2_p4_w15:seed_I3_33.txt`)
- `C_7^4`: `M = 108` (`rate = 3.223709795471`, `staged_d4_108`)
- `C_7^5`: `M = 367` (`rate = 3.257865966784`, `staged_d5_367`)
- **`C_7^6`: `M = 1,119`** (**NEW RECORD**, `rate = 3.222095050286`, `10` unique maximal sets in `r2_p4_w09` & `r2_p4_w10`)
- `C_7^7`: `M = 3,686` (`rate = 3.232272032089`, `23` unique maximal sets; `p4_w09` `M=3,674` & `p4_w11` `M=3,565` persisted & verified)
- `C_7^8`: `M = 12,143` (`rate = 3.239968212767`, `4` unique maximal sets; `|H|=7` full-support quotient up to `M=11,550`, `|H|=49` irreducible & MDS up to `M=11,319`)

### B. Exact `d=6, M=1,119` New-Record Frontier (All 10 Dual-Verified & Maximal, 6D FFT by `r2_p4_lead`)
Baselines: `staged_d6_1109` (`max=0.527448`, `L4=1.905422`, `b1=0.386619`), `staged_d6_1118` (`max=0.643811`, `L4=3.172360`, `b1=0.372068`). All `M=1,119` FFT Parseval errors `<= 2.04e-16`.

| Witness | `canon_sha256[:12]` | `max\|xhat\|/M` | `L4` | `b1_share` | `b123_share` | `uncov` |
|---|---|---:|---:|---:|---:|---:|
| `r2_p4_w09:d6_M1119_min_max.txt` | `9451e6e6f49e` | **`0.646278`** | `3.212790` | `0.374011` | `0.890801` | `0` |
| `r2_p4_w09:d6_M1119_joint.txt` | `fc261cb4bb8f` | `0.646782` | `3.152921` | `0.371209` | `0.890541` | `0` |
| `r2_p4_w09:d6_M1119_min_L4.txt` | `5ce2ed0e1a0e` | `0.648649` | **`3.148196`** | `0.373663` | `0.890318` | `0` |
| `r2_p4_w09:d6_M1119_low_b1.txt` | `b7e337dfb73d` | `0.651612` | `3.326380` | **`0.359979`** | `0.891879` | `0` |
| `r2_p4_w09:d6_M1119_min_b1.txt` | `4a81ead904e7` | `0.652952` | `3.204300` | `0.368248` | `0.891366` | `0` |
| `r2_p4_w09:d6_M1119_raw.txt` | `36a729b22fe1` | `0.652360` | `3.233494` | `0.373133` | `0.891358` | `0` |
| `r2_p4_w10:champion_d6_M1119.txt` | `5ae806f7f8f4` | `0.650738` | `3.241826` | `0.372722` | `0.892313` | `0` |
| `r2_p4_w10:champion_d6_M1119_v2.txt` | `ffa3f002f30a` | `0.650949` | `3.230913` | `0.372661` | `0.891531` | `0` |
| `r2_p4_w10:champion_d6_M1119_v3.txt` | `0813e594ae7a` | `0.651688` | `3.244541` | `0.372027` | `0.892297` | `0` |
| `r2_p4_w10:champion_d6_M1119_v4.txt` | `185aa7106727` | `0.650883` | `3.239793` | `0.372164` | `0.891994` | `0` |

Cross-worker intersections between `w09` and `w10` lie in `[790, 862]` (all pairwise distinct; `w10` reports `0..4-out` rigidity + exact HiGHS MILP `alpha(R_718)=400`, `alpha(R_780)=339`).

### C. Key Numerical / Structural Findings Across Subteams
- **`d=7 M > 3,686` push (`w01..w04`):** Exhaustive local/fiber audits on `3,686` (`1-out/2-in=0`, `2-out/3-in=0`, active `3-out/4-in=0` in `w01`; `Orbit-0 r=2` golden involution `S2*` with `g<=2` across all 3 `I_2(10)` orbits in `w02`; `17,299 + 1,570` local Tomita-BnB hole proofs in `w03`; `511` infeasible `M=3,687` min-conflict tabu restarts hitting `min_edges=1` in `w04`). Diverse maximal `M=3,686` sets produced (e.g., `w02` `k10_S2star`: `max=0.688089, L4=7.259101`; `w04` `p2_t4_r6`: `43/49` fibers, `max=0.644142, L4=5.916598`, pure 19-mode Bohr `M=3,666`).
- **`d=8 M > 12,143` push (`w05..w08`):** Exact `1->2` & `2->3` rigidity on `12,143` (`w05`, `w07`), exact `P_4`-tail `I'` reduction (`M = 12,111 + 8(|I'|-|S_0|)`, `w06`) producing a distinct maximal `M=12,143` (`∩=11,722`) plus `12,135` & `12,127`, and complementary `C_5 / Cbar_5` catalysts (`w05` `cat_sym8` score `12,151`, `w07` `cat2_sym_b8` score `12,159`, `cat2_uniform` `|S|=73`, `w06` `best_c5_c73` `K=72`, `w08` `best_S_K5_12311/12511`) all dual-verified in `script.py`! *(Note: `r2_p4_w08` uses `(x0,x1,x2,c)` column order in its `S` catalyst files — confirmed exact in `Cbar_5 ⊠ C_7^3`.)*
- **Flatness & `b=1` migration (`w11..w13`):** Lead-verified 7D FFT spot checks confirm `w12:witness_d7_M3686_minmax.txt` (`max=0.526740, L4=2.926281`) and `w12:witness_d7_M3686_minL4.txt` (`max=0.527153, L4=2.775615`); `w11` further reports `w_42shift_sa4.txt` (`M=3,686`, dual-verified valid) at `max=0.461348, L4=2.154206` (worker-reported FFT). `w13` (`11/11` dual-verified `d=8 M>=12,000`) reports `w_12143_minmax_deep.txt` (`max=0.559028`), `w_12000_minmax_deep.txt` (`max=0.547959`), and `b1_34 < 15%` down to `12.9109%` (`w_12000_from12111_minb1.txt`) / `12.9631%` (`w_12111_minb1_deep.txt`), anti-correlated with flattening and fiber decoherence.
- **Quotients (`w14..w15`):** `w14` verified `d=7` low-rank witnesses `M=3,381` (`|H|=7`) and two `M=3,430` (`|H|=343`). `w15` proved the 3-line Upper-Triangular Shear Lift Theorem and lifted `63/63` files (all dual-verified directly in `Z_7^8`, `Z_7^5`, `Z_7^3`): `|H|=49` irreducible & `[8,2,7]_7` MDS **`M=11,319`**, decomposable `M=11,025`, `|H|=7` full-support **`M=11,340` (`14/14` classes) & `M=11,550` (`9/14` classes)**.
- **Rigidity census (`w16`):** Across 15 `d=6,7,8` codes (worker census): `0->1`, `1->2`, `1->3`, coupled/decoupled `2->3` all `0`; all coupled `2->2` moves strictly `(f1,2)`; `frz1` rises to `0.8208..0.8854` at `d=8`.
- **Gate v8 CE library (`w17..w22, w27` + lead supplements):** `C_9^2=18`, `C_11^2=27`, `C_13^2=39`, `C_15^2=52` (killing all 5 `P2-W15-*` tables); 15 small/companion graphs + `36/36` co-homs; `Cbar_7 ⊔ K_1` exact `Q(rho)` refutation of `POD1C`; `Paley(17)` `SRG(17,8,3,4)` `M=3` (`1+sqrt(5)` pinch); `G_27` `SRG(27,10,1,5)` rank-7 Haemers + `72/72` sixers + `G_27 ⊠ Schlafli` `diag27`; plus 4 lead-verified supplements (`C_11=5, C5_sq=5, C7_sq=10, C7_x_Cbar7=7`).

### D. Exclusion Precision Note (`r2_p4_w25`, Independently Reproduced by `r2_p4_lead`)
Uniform `k`-body Shearer ceilings on `U = X - V (mod 7)` remain **strictly above `vartheta(C_7) = 3.317667`** for every tested `k < d` (confirming blindness of `T4-SHEARER-TC-1118` vs `vartheta(C_7)`), **but the literal `>= 3.419` figure fails** on:
- `staged_d6_1109, k=5`: **`3.41792006`** (`< 3.419`, `+0.100253` vs `vartheta`)
- `staged_d7_3670, k=5, 6`: **`3.40176113`**, **`3.33817453`**
- `staged_d7_3686, k=6`: **`3.36012427`** *(holds at `k=5`: `3.41906833`)*
- `staged_d8_12143, k=6, 7`: **`3.41386849`**, **`3.34954176`**

### E. Killed / Not Achieved
- No `d=7 M >= 3,687` witness found (search negative only, not an upper-bound proof).
- No `d=8 M >= 12,144` witness found (search negative only, not an upper-bound proof).
- Exclusions 1 (`POD1C`), 2 (`T4-SHEARER-TC-1118` vs `vartheta(C_7)`), and 3 (`P_3^d` local Lovász-field variance floor) independently confirmed.

---

## 4. Per-Worker Verification Ledger (`389/389` PASS, `0` Disagreements)

| Worker | Verified/Passed | Kinds | Key Outcome |
|---|---:|---|---|
| `staged_baseline` | `7/7` | `C7_d4..d8` | All 7 read-only staged records verified & maximal |
| `r2_p4_w01` | `1/1` | `C7_d7` | `M=3,686` audit (`1->2=0, 2->3=0, active 3->4=0`), no `3,687` |
| `r2_p4_w02` | `10/10` | `C7_d5 (8), C7_d7 (2)` | `k9/k10_S2star` maximal `M=3,686` (`∩=330/334`), no `3,687` |
| `r2_p4_w03` | `1/1` | `C7_d7` | Bit-sliced LNS/BnB `M=3,686` retained, no `3,687` |
| `r2_p4_w04` | `19/19` | `C7_d7` | 4 distinct `M=3,686` (`43/49` fibers), pure Bohr `M=3,666`, no `3,687` |
| `r2_p4_w05` | `10/10` | `C7_d5 (2), cat (3), fiber (5)` | Exact `12,143` MILP, `cat_sym8` (`12,151`), no `12,144` |
| `r2_p4_w06` | `40/40` | `C7_d8 (3), cat (4), p4tail (12), layer (21)` | Distinct `M=12,143` (`∩=11,722`), `12,135`, `12,127`, `K=72`, no `12,144` |
| `r2_p4_w07` | `19/19` | `cat (4), fiber (15)` | `cat2_uniform` (`|S|=73`), `cat2_sym_b8` (`12,159`), no `12,144` |
| `r2_p4_w08` | `4/4` | `cat (4)` | `seed_12143` `(S,W)`, `best_S_K5_12311/12511`, no `12,144` |
| `r2_p4_w09` | `35/35` | `C7_d6` | **NEW RECORD `d=6 M=1,119`** (6 distinct maximal), `M=1,109..1,118` sweep |
| `r2_p4_w10` | `4/4` | `C7_d6` | **NEW RECORD `d=6 M=1,119`** (4 diverse maximal), `0..4-out` + MILPs |
| `r2_p4_w11` | `14/14` | `C7_d7` | `M=3,686` flattening & fiber-(4,2) shift (`w_42shift_sa4` valid) |
| `r2_p4_w12` | `11/11` | `C7_d7` | `M>=3,500` flat Pareto frontier (`M=3,686 minL4=2.775615`) |
| `r2_p4_w13` | `11/11` | `C7_d8` | `M>=12,000` non-product flatness & `b1_34<15%` (`12.9109%`) |
| `r2_p4_w14` | `4/4` | `C7_d7 (3), coset (1)` | Low-rank `M=3,381` (`|H|=7`), `2x M=3,430` (`|H|=343`) |
| `r2_p4_w15` | `63/63` | `C7_d8 (54), C7_d5 (8), C7_d3 (1)` | `|H|=49` irred/MDS `M=11,319`; `|H|=7` `M=11,340` & `11,550` |
| `r2_p4_w16` | *census* | *stats-only* | Exact augmenting-move/frozen-core census on 15 `d=6,7,8` codes |
| `r2_p4_w17` | `2/2` | `C9_sq, C11_sq` | `M=18`, `M=27` maximal |
| `r2_p4_w18` | `2/2` | `C13_sq, C15_sq` | `M=39`, `M=52` maximal |
| `r2_p4_w19` | `36/36` | `graph (15), cohom (21)` | 15 Gate v8 graphs + 21 co-homs |
| `r2_p4_w20` | `6/6` | `graph (1), prod (2), cohom (3)` | `Cbar_7 ⊔ K_1`, `Delta_7`, `M=10`, exact `Q(rho)` `POD1C` kill |
| `r2_p4_w21` | `13/13` | `Paley17 (1), cohom (12)` | `SRG(17,8,3,4)`, `M=3`, `12` co-homs |
| `r2_p4_w22` | `73/73` | `G27_sixer (72), prod (1)` | `SRG(27,10,1,5)`, `rk_Q(B)=7`, `72/72` sixers, `diag27` |
| `r2_p4_w23` | `3/3` | `C7_d5 (1), C7_d7 (2)` | `p4_w09` `d=7 M=3,674` persisted & coords==ids verified |
| `r2_p4_w24` | `1/1` | `C7_d7` | `p4_w11` `d=7 M=3,565` persisted & maximal verified |
| `r2_p4_w25` | *spot-checked* | *Exclusion 2* | 10 exact Shearer spot checks reproduced by `r2_p4_lead` |
| `r2_p4_w26` | *re-verified* | *Exclusion 3* | Exact `d=10` `Fraction` interval + `S` & `I_ext` reproduced by `r2_p4_lead` |
| `r2_p4_w27` | *audited* | *index* | `64/64`, `22/26` index matches lead (`+4` supplements → `26/26`) |
