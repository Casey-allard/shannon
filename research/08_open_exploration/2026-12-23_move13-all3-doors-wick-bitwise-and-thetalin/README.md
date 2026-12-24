# Move 13 — All-3-Doors Assault (`wick` 32-Core AVX-512 Bitwise + Chair T1/A1 $\Theta_{\mathrm{lin}}$ Proof Audit)

| Field | Value |
| :--- | :--- |
| Status | **closed — all 3 doors independently verified (`verify_door1: 8/8 PASS`, `verify_door2: 5/5 PASS`, `verify_door3: 7/7 PASS`); `corridor_moved: false`** |
| Date | 2026-12-23 |
| Compute | Remote **`wick` 32-core CPU** (AMD Ryzen 9 9950X, AVX-512 `VPOPCNTDQ`/`BITALG`, `CUDA_VISIBLE_DEVICES=""`, zero GPU, zero dense float matmuls — fixed-point `int64_t` / packed `uint64_t` bitmasks / `uint8_t` `Z/256Z`) + local single-threaded verification (`-B -W error`) |
| Corridor Status | **Unchanged:** `3.258840066218353` (`proved (Lean)`) `<= 3.2588407547461085` (`C23 d=700`; ext. `3.258840854198368`) `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` |

---

## 1. Door 1 — Integral Autocorrelation `IDel` (`door1_idel/`, `verify_door1.py`: `8/8 PASS`)

**Broken assumption:** Continuous Delsarte/Lasserre relaxations ignore integrality $N_t = |C \cap (C+t)| \in \mathbb{Z}_{\ge 0}$ (which already closes `D_int(7,2) = 10 < 11.0069 = vartheta^2`, re-verified here for both `=` and `>=`).

- **`idel_search.cpp` (32c AVX-512 fixed-point `int64_t`, `SCALE=1e9`, `~300M` moves/s, `30+ billion` total moves):**

| Graph (`nv`) | `C` | Mode | Best `viol` | `min_hat` | Moves | Time | Status |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: | :--- |
| **`C_5^3`** (`49`, G1) | `10` | `=` | **`0.000000`** | **`-0.000000`** | `921,865` | `0.01 s` | **FOUND** (60-digit `Decimal` exact) |
| **`C_5^3`** (`49`, G1) | `11` | `=` / `>=` | **`0.721360`** / `1.082039` | **`-0.180340`** | `4.13B` / `3.98B` | `8.0 s` | Exact **`4*(5*sqrt(5)-11)`** floor! |
| **`C_7^3`** (`158`) | `33` | `=` | **`0.000000`** | **`+0.025228`** | `1.35B` | `4.69 s` | **FOUND** (positive control) |
| **`C_7^3`** (`158`) | `34` | `=` / `>=` | **`3.830144`** / `3.859879` | `-1.038` / `-0.915` | `4.31B` / `4.42B` | `15.0 s` | Down from Step 23's `5.45` (no sol) |
| **`C_7^3`** (`158`) | `35` | `=` / `>=` | `16.887` / `13.232` | `-1.646` / `-3.839` | `3.45B` / `3.54B` | `12.0 s` | No sol |
| **`C_7^3`** (`158`) | `36` | `=` / `>=` | `42.602` / `45.198` | `-4.712` / `-5.935` | `2.87B` / `2.95B` | `10.0 s` | No sol |
| **`C_7^4`** (`1160`) | `116..121` | `>=` | `1623 -> 1865 -> 2122 -> 2456` | `-307..-436` | `341M` each | `10.0 s` | Super-linear violation climb |

- **`idel_exact_wick.py` (32c `HiGHS` + 32w `CP-SAT`, WLOG $S_0 \ge S_1 \ge S_2$):** All 8 targets (`C_5^3 C=11`, `C_7^3 C=36, 35, 34`, both `=` and `>=`) hit `kTimeLimit` / `UNKNOWN` (`30–60 s` each). **Dense cosine inequalities defeat vanilla B&B even at `nv = 49` (`C_5^3 C=11`)** — closing `D_int(7,3)` rigorously requires cutting planes / lattice-basis (LLL/HNF) or Fourier-congruence constraints, not more raw B&B time.
- **Sharp insight:** The `C_5^3 C=11` violation hit **`0.721360 = 4 * (5*sqrt(5) - 11)`** exactly to 6 digits — strongly indicating `D_int(5,3) = 10` (`< 11 = floor(5^{3/2})`) via a 4-mode algebraic obstruction worth proving analytically!

---

## 2. Door 2 — AVX-512 Bit-Sliced `U_lowe_K6..K8` & `Z/256Z` Full `C_7^5` (`door2_lower_bitwise/`, `verify_door2.py`: `5/5 PASS`)

- **`bitsliced_mis.cpp` (packed `uint64_t` bitmasks, pure `& | ^ ~ __builtin_popcountll`, `(1,2)` + `(2,3)` swaps + `V_k` multi-injection kicks `r=2..6`, 32 threads):**
  - `U_lowe_K6` (`1,946`v, `31×u64`, `|V_6|=304`): **`23,640,768` kicks**, `823` `(2,3)`-swap hits, best = **`367`** (`bad=0`, `30.0 s`).
  - `U_lowe_K7` (`2,266`v, `36×u64`, `|V_7|=320`): **`20,562,912` kicks**, `19,865` `(2,3)`-swap hits, best = **`367`** (`bad=0`, `30.0 s`).
  - `U_lowe_K8` (`2,583`v, `41×u64`, `|V_8|=317`): **`18,385,056` kicks**, `11,088` `(2,3)`-swap hits, best = **`367`** (`bad=0`, `30.0 s`).
- **`cpsat_k6_32w.py` (`OR-Tools CP-SAT`, 32 workers, `12,144` unit-cube cliques, prefix cuts `U_2..U_5 <= 367`):** `status = UNKNOWN` (`366` conflicts, `180.26 s`).
- **`z256_c7d5_scout.cpp` (full `C_7^5`, `16,807`v, `uint8_t` `Z/256Z` coordinates, non-`baseR5` `witness_k5_367.json` + random restarts, cavity ejection `k=3..10`):** **`7,867,968` kicks**, best = **`367`** (`bad=0`, `30.0 s`).
- **Bug caught & fixed by zero-shared-code verifier:** First `z256_c7d5_scout` run returned a bogus `370` (`bad=4` in `verify_door2.py`) because `(d0|...|d4) <= 2` misclassified `(0, +1)` pairs (`1 | 2 = 3 > 2`). Fixed to `((d0 > 2) | ... | (d4 > 2)) == 0`, re-ran, and verified `367` (`bad=0`).

---

## 3. Door 3 — $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ All-$r$ Proof Attempt & Red-Team Audit (`door3_thetalin_proof/`, `verify_door3.py`: `7/7 PASS`)

- **Chair T1** ([`01_T1_thetalin_proof_attempt.md`](door3_thetalin_proof/01_T1_thetalin_proof_attempt.md)): Proved `Lemmas A1, A2, B1, B2`, exposed `Obstruction A3` (core contamination on `H_5`), isolated **`OPEN LEMMA A-stab`** (`Phi_2(U,j) <= beta_0 - c_2`) and **`OPEN LEMMA B-antiflat`** (`E_p[|Y_mu - alpha|]/alpha >= 1 - gamma^r`).
- **Chair A1** ([`02_A1_thetalin_redteam.md`](door3_thetalin_proof/02_A1_thetalin_redteam.md), [`a1_door3_probe.py`](door3_thetalin_proof/a1_door3_probe.py), `17.57 s`):
  - **`VERIFIED`:** `Gate G1` (`C_5`), `Lemma A1`, `Lemma A2 (1)–(2)`, `Obstruction A3`, `Lemma B2`.
  - **`REFUTED`:** **`Lemma A2 (3)`** (`max_w <= u_1 u_2`) — refuted by edge-free `H = [[3, 1]]` (`max_w = 0.801938 = W_1 > 0.286208`) and `M_H5` (`0.51573`).
  - **`GAP FOUND`:** **`OPEN LEMMA A-stab`** (unrefuted below `0.554958`, but duplicated-column `H_5` raises `Phi_2` to **`0.539283`**, halving T1's margin to `0.015675`); **`Lemma B1`** (needs `mu(-z)=mu(z)` symmetry + RHS `1+(F_0^r-1)g^r`); **`OPEN LEMMA B-antiflat`** (`K=2` does **not** collapse to `Thm 13.1` for `r >= 4`: `alpha*/Y_max` drops `1.00 -> 0.40`; `F_0^r/|Z|` collapses to `0.00539`).

---

## 4. Files & Independent Verification
- Door 1: [`idel_search.cpp`](door1_idel/idel_search.cpp) · [`idel_exact_wick.py`](door1_idel/idel_exact_wick.py) · [`door1_results.json`](door1_idel/door1_results.json) · [`verify_door1.py`](checks/verify_door1.py) (`8/8 PASS`)
- Door 2: [`bitsliced_mis.cpp`](door2_lower_bitwise/bitsliced_mis.cpp) · [`cpsat_k6_32w.py`](door2_lower_bitwise/cpsat_k6_32w.py) · [`z256_c7d5_scout.cpp`](door2_lower_bitwise/z256_c7d5_scout.cpp) · [`door2_results.json`](door2_lower_bitwise/door2_results.json) · [`verify_door2.py`](checks/verify_door2.py) (`5/5 PASS`)
- Door 3: [`01_T1_thetalin_proof_attempt.md`](door3_thetalin_proof/01_T1_thetalin_proof_attempt.md) · [`02_A1_thetalin_redteam.md`](door3_thetalin_proof/02_A1_thetalin_redteam.md) · [`a1_door3_probe.py`](door3_thetalin_proof/a1_door3_probe.py) · [`verify_door3.py`](checks/verify_door3.py) (`7/7 PASS`)
- Remote `wick`: `/home/callard/shannon/scratch/move13_work/` removed cleanly; `wick` git tree untouched.
