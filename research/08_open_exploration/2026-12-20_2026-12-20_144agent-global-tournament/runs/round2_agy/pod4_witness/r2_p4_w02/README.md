# `r2_p4_w02` — `d=7` Record Push (`M >= 3,687`) from `M=3,670` + Twisted-Fiber Lifts

**Status:** `numerical` (finite lower-bound witness search & exact structural audit; **not** an upper-bound candidate: `is_candidate: false`, `gate_passed: false`).  
**Target achieved?** **No** (`best_verified_M = 3,686`, `target_M_ge_3687_achieved = false`).  
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` (writes `output.json`).

---

## 1. Exact Structural Results (`computer-assisted (exact arithmetic)`)

### 1.1 Exact Decomposition of `staged d7_3670_func` and `staged d7_3686`
- `witness_wa_c2_d7_func_from3670.txt` (`M = 3,670`, `func_coords = [6]`): exact product `W3670 (367) × I_2(10)` in `(x4, x5)` with 2 single-vertex shifts (`(0,0) -> (6,0)` and `(1,4) -> (1,5)`). `W3670` has `k = 4` 1-for-1 swappable vertices.
- `witness_wa_c2_d7_from3686.txt` (`M = 3,686`, `func_coords = []`): exact **21-fiber** Orbit-0 `r = 2` twisted-fiber lift of two 367-sets `W = B2` (`(4,2)`) and `Wp = B1 ∪ s3` (`(4,0)+(3,0)` and `(6,1)+(6,2)`):
  - `T_0` (`8` cells): `B0 = W \ s1` (`|B0| = 359`, `|s1| = 8` = **all 8** 1-for-1 swappable vertices of `B2`).
  - `T_1` (`2` cells): `B1 = Wp \ N[s0]` (`347`), `T_s3` (`2` cells): `s3 = Wp ∩ N[s0]` (`20`), with **`N[s0] ∩ N[s2] ∩ Wp = ∅`** (`b = 0`).
  - `T_s` (`10` cells, a second `I_2(10)` intersecting `T_0` at `(4,2)`): `s0` (`2` cells), `s1` (`5` cells, 1 inside `B2`), `s2` (`3` cells), giving:
    $$M = 3670 + 2(k - b) = 3670 + 2(8 - 0) = 3{,}686.$$

### 1.2 Exact `C_7^2` Twisted-Fiber Multiplier Audit
Over all `980` `I_2(10)` sets in `C_7^2` (`3` orbits under `D_{14}^2 ⋊ S_2`) and `r ∈ {2, 3, 4, 5}` (requiring `s0 ∩ s2 = ∅`, `s3 ⊆ Z_7^2 \ (T_big ∪ N[T_0])`):
- **For `|T_s| = 10` (exact, no cap):** `r = 2` has exactly `3` configs in Orbit 0, `0` in Orbit 1, `3` in Orbit 2; **`r ∈ {3, 4, 5}` have `0` configs** in all 3 orbits.
- **Max gain multiplier `g = |T_s| + r - 10` (`s3` cap 100):** `g <= 2` in every orbit and every `r ∈ {2..5}` (`Orbit 0: 2,2,2,2`; `Orbit 1: 1,2,2,1`; `Orbit 2: 2,2,2,1`). Since deleting 1 `Wp`-hit costs `-r`, `r = 2` (`3670 + 2(k - b)`) is strictly optimal in this template class.

### 1.3 Golden Involution `S2*` & Two New Distinct Maximal `M = 3,686` Witnesses
`b2_from_3686`, `wp_from_3686`, `d8_12143_w1`, `d8_12143_w2`, and `w_k10_from_wp` all lie in the same `W_5(367)` basin (`max|wp ∩ sym(·)| ∈ [364, 366]/367`), distinct from `W3670` (`260/367`) and `d8_12111_factorA_k14` (`264/367`). Under the golden `D_{14}^5 × S_5 × Z_7^5` symmetry `S2* = (perm=[1,3,0,2,4], sgn=9, shift=[2,0,0,2,0])`, `|W ∩ S2*(W)| = 32/367` and `b(k) = |S2*(W) ∩ (N[s0]∩N[s2])| = k - 8` locks `k - b = 8` (`M = 3,686`).

All four `d=7` witnesses passed **both** independent exact checks (Method A: Python big-int coordinate bitmasks; Method B: chunked NumPy Lee distance, `0` ordered conflicts) and exact `Z_7^7` coverage (`0` uncovered vertices out of `823,543`):

| Witness | `M` | `rate` | `max\|x̂\|/M` | `L4` | `raw b=1` | `slice [min,max]` | `1↔1` | `1↔2` | `∩ 3670` | `∩ 3686` | `k, b` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `staged d7_3670_func` | 3670 | 3.230264 | 0.711264 | 12.687088 | 0.001102 | `[367, 734]` | 1491 | 0 | 3670 | 10 | func `[6]` |
| `staged d7_3686` | 3686 | 3.232272 | 0.692482 | 7.349088 | 0.000965 | `[375, 734]` | 1257 | 0 | 10 | 3686 | `8, 0` |
| **`witness_d7_3686_k9_S2star.txt`** | **3686** | 3.232272 | **0.690315** | **7.303695** | 0.000943 | `[376, 733]` | 1223 | 0 | 15 | **330** | `9, 1` |
| **`witness_d7_3686_k10_S2star.txt`** | **3686** | 3.232272 | **0.688089** | **7.259101** | 0.000924 | `[377, 732]` | 1192 | 0 | 15 | **334** | `10, 2` |

`∩(k9_S2star, k10_S2star) = 3,559`. As `k` increases `8 -> 9 -> 10` at `M = 3,686`, `max|x̂|/M` and `L4` decrease monotonically (`0.692482 -> 0.690315 -> 0.688089`, `L4: 7.349088 -> 7.303695 -> 7.259101`). *(Note: `raw_coord_b1_share` is measured in the unrotated witness basis, not the canonical optimal basis.)*

### 1.4 Exhaustive Local Rigidity Checks
- Full `Z_7^7` `0`-drop (`free0 = 0`) and `1`-for-`2` (`0` moves) across all 4 witnesses (`max_freed_by_1_drop = 4` on `3670`, `3` on all three `3686` codes).
- Exhaustive `0`-drop, `1`-drop (`B0`, `B1`, `s3`), and close `2`-drop (`L_inf == 2`: `11,983 / 11,919 / 11,855` pairs in `B0`) on `staged_3686`, `k9_S2star`, and `k10_S2star`: **max gain `<= 0`**.
- `k9_S2star` has 1 `Wp` hole `(4,4,6,5,0)`; `k10_S2star` has 2 `Wp` holes `(5,3,4,2,4), (6,4,0,5,0)`. Dropping any blocking `s0`/`s2` vertex frees at most 1 vertex in `B1`/`s3` (neutral or negative).

---

## 2. Negative Numerical Search Summary (`numerical`)

- **9.55B batched `scipy.fft.rfftn` placements (`D_{14}^5 × S_5 × Z_7^5` × all valid splits):**
  - `_wp (k=9)` × `_wp` / `_d8_w2` (`1,032,622,080` each): `best_b = 1 → M = 3,686` (`S2*` / `S*`).
  - `_w_k10 (k=10)` × `_d8_w2` (`1,032,622,080`): `best_b = 2 → M = 3,686` (`S*`); × `_wp`: `best_b = 3 → 3,684`; × `_b2`: `best_b = 4 → 3,682`.
  - `_w3670 (k=4)` × `_w3670` (`258,155,520`): `best_b = 2 → M = 3,674` (explains the `3,674` ceiling on `W3670` directly).
  - `_k14_sp` (`k = 14`, bipartite `k_eff = 10` from `d8_WIT_STRIKE3_12111` factor A) × `{_k14, _wp, _w3670, _w55555}` (`2,065,244,160`): `best_b = 8 → M = 3,674`.
- **`golden_push.cpp` (240k steps across `_wp, _w_k10, _d8_w2, _b2`):** all 4 seeds stayed locked at `k - b = 8` (`M = 3,686`, oscillating between `(9,1)` and `(10,2)`).
- **`minconf_avoid.cpp` (1M steps each, low-T SA + tabu in `Z_7^5 \ both`):** `wp_k9` target `367` → `best_e = 1`; `k10/wp` & `k10/b2` target `366` → `best_e = 1`; `k10/wp` target `367` → `best_e = 2`.
- **`mis_avoid.cpp` / `mis_avoid_v2.cpp` (ARW ILS in `Z_7^5 \ both`):** stayed at `|I| = 365` (`M = 3,686`) on `k = 10`, `|I| = 364` on `k = 9`.
- **Full-`Z_7^7` 80k-step `1`-for-`1` plateau walks:** `staged_3670` (`29,229` swaps), `staged_3686` (`16,857` swaps), `k10_S2star` (`15,074` swaps) — all `0` `1`-for-`2` hits and `end_free0 = 0`.
- **Open route to `M >= 3,688`:** find a `W_5(367)` pair `(W, W')` with a `k`-swap `(s0, s1, s2)` satisfying `|W' ∩ (N[s0] ∩ N[s2])| <= k - 9`, or break out of the `r = 2` `I_2(10)` fiber-template family entirely.

---

## 3. Files in Directory
- `script.py`, `output.json`, `submission.json`, `README.md`
- `witness_d7_3686_k9_S2star.txt`, `witness_d7_3686_k10_S2star.txt` (dual-verified maximal `M = 3,686` witnesses)
- `verify_d7.py`, `fft_billion_sweep.py`
- C++ sources (no binaries kept): `golden_push.cpp`, `minconf_avoid.cpp`, `mis_avoid.cpp`, `mis_avoid_v2.cpp`, `solver_decoupled.cpp`, `solver_repair.cpp`, `solver_twist.cpp`
- Extracted `367 × 5` seed files used by `script.py`: `_b2.txt`, `_wp.txt`, `_w_k10.txt`, `_w3670.txt`, `_w55555.txt`, `_d8_w1.txt`, `_d8_w2.txt`, `_k14_sp.txt`
