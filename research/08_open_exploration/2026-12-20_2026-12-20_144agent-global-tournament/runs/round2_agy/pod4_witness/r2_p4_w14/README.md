# `r2_p4_w14` — `d=7` `|H|=7` / Multi-Coset Twisted Lift Probe (`Z_7^7`)

**Target:** Explore non-standard `|H|=7` quotient twists, subgroup quotients (`|H|=49, 343`), and dual-coset unions on `Z_7^7` targeting `M >= 3,687` or low-rank high-`M` counterexamples.
**Status:** `numerical` (new `d=7` record **not** found; three double-verified maximal low-rank high-`M` `d=7` witnesses produced, beating `R1`'s `d=7 M=2,401` by up to `+1,029` vertices with exact `|H|=343` / `|H|=7` stabilizers and near-zero `b=1` Fourier mass). `is_candidate: false`, `gate_passed: false`.

---

## 1. Exact / Proved Classifications (`script.py` + `output.json`)

1. **All 34 independent `|H|=7` quotient classes in `Z_7^7`:**
   Classified by sorted cyclic multiplier triple `(w1, w2, w3)` (`|h_j| in {1,2,3}` with at least two nonzero). Exact `scipy.optimize.linprog` (`highs`) LP on `w=2..5` shows:
   - `(0,1,1)` (`w=2`, `nb_w=7`): collapses to `theta(Q_Hw) = 1.0` (`ratio = 0.635964`).
   - `(0,1,2)` (`w=3`, `nb_w=25`): loses 4.22% (`theta(Q_Hw) = 4.996542`, `ratio = 0.957787`).
   - **All other classes with `w >= 3`** (`(0,2,1)`, `(1,1,1)`, and all `w=4,5`) preserve **exact `7 * theta(Q_Hw) = theta(C_7)^w` (`ratio = 1.000000`)**.
   - `(0,3,1)` (`w=4`, `h ~ (1,1,1,2)`) achieves the smallest neighborhood overlap (`nb_w = 73/81 = 0.9012`, `deg(Q_H) = 1970`) among all full-`theta` classes of weight `<= 4`.
2. **Exact `|H|=49` (`Z_7^4`) & `|H|=343` (`Z_7^5`) subspace census:**
   - Pivot `[0,1]` in `Z_7^4`: `1,000` independent `H_49` subspaces, `|S_H u {0}|` histogram `{41: 96, 43: 64, 45: 96, 47: 192, 49: 552}`. The staged `d=8 M=10,633` stabilizer `H_49` (`(4,6,2,6)`) hits the minimum **`41/49`**.
   - Pivot `[0,1,2]` in `Z_7^5`: `960` unordered column pairs yielding independent `H_343` subspaces, **all** with quotient `|S_H u {0}| = 49/49`.
3. **Exact 6D FFT shift-twist scan on `d=6` records (`117,649` shifts each):**
   - `d6_stage25_1118.txt`: minimum `t=+-1` conflict count is **`2,717`** (vs median `7,781`, random expectation `7,745.0`) at `v=(0,1,0,1,0,2)`, `h=(0,1,0,1,0,2,1)` — **class `(0,3,1)`**. Top 8/8 shifts are all class `(0,3,1)`.
   - `d6_stage25_1118_cycle2.txt`: minimum **`2,716`** at `v=(0,0,2,6,0,6)`, `h=(0,0,2,6,0,6,1)` — **class `(0,3,1)`**.
   - `witness_wa_d6_func_1109.txt`: minimum **`3,548`** (vs median `7,616`) at `v=(0,1,3,6,0,6)`, `h=(0,1,3,6,0,6,1)` — **class `(0,1,4)`**.
4. **Exact 2-layer decomposition of staged `d=7 M=3,686`:**
   `710` unique 5D prefixes across `8` fiber patterns: `|S_8| = 359` (`A_8` size 8), `|S_2| = 347` (`A_2` size 2), `|S_8 cap S_2| = 32`, with `36` defect prefixes contributing `120` points.

---

## 2. Double-Verified `d=7` Low-Rank High-`M` Witnesses

Every witness below passed **both** 7D cube dilation (checking conflicts and exact maximality across all `823,543` vertices) **and** independent direct pairwise Lee-distance verification (`0` conflicts, `0` uncovered):

| Witness file | `M` | Rate | `M/3686` | `|stab|` (dim) | `aff_rk` | `f_rk` | `max|xhat|/M` | `heavy>0.5M` | `b=1` Parseval share | `delta` vs `R1` `2,401` |
|---|---|---|---|---|---|---|---|---|---|---|
| `witness_d7_h7_031_M3381.txt` | **3,381** | `3.192635` | `91.73%` | `7` (`1`) | `7/7` | `6/7` | `0.507665` | `2` | `0.000435` | **+980** (`+40.8%`) |
| `witness_d7_h343_w7_M3430.txt` | **3,430** | `3.199205` | `93.05%` | `343` (`3`) | `5/7` | `4/7` | `1.000000` | `244` | `1.05e-34` | **+1,029** (`+42.9%`) |
| `witness_d7_h343_z5_M3430.txt` | **3,430** | `3.199205` | `93.05%` | `343` (`3`) | `5/7` | `4/7` | `1.000000` | `244` | `0.001004` | **+1,029** (`+42.9%`) |

- `witness_d7_h7_031_M3381.txt` (`K=483`, `h=(0,1,0,1,0,2,1)`, class `(0,3,1)`) was warm-started from `d6_1118a` (`K=440`) and pushed via `cayley_mis_v2` (`440 -> 471 -> 481 -> 482 -> 483`). Note its extreme `b=1` suppression (`0.0435%` vs `24.19%` on `d7_3686`) and near-flat spectrum (`max|xhat|/M = 0.507665`, only `2` modes `> 0.5M`).
- `witness_d7_h343_w7_M3430.txt` has full 7-coordinate support (`H_343 = <[I_3 | B]>`, `B=[[0,4,3,2],[5,5,2,0],[3,0,5,6]]`) and `deg(Q_H) = 1,768/2,400`, yet its induced 5D ambient span `V_5` (`16,807` vertices) has `deg = 8` — structurally isomorphic to `C_7^2 box Kbar_343` (`10 * 343 = 3,430`). Its `b=1` Parseval mass is identically `0` (`1.05e-34`).

---

## 3. Numerical Search Results (Did Not Beat `M=3,686`)

Using `cayley_mis_v2.cpp` (compiled with `clang++ -O3 -march=native`, binary removed after runs):
- **Unseeded `d=7` `|H|=7` pure quotients (`17` classes, `q=6`, `N=117,649`):** best `(0,3,1)` at `K=414` (`M=2,898`), `w=3..7` all `2,667..2,898` (well below warm-started `3,381`, showing glassy random-SA trapping).
- **Warm-started `d=7` `|H|=7` from `d=6` records:** `1118a` `(0,3,1)` reached `K=483` (`M=3,381`, saved); `1118b` `(0,3,1)` reached `K=468` (`M=3,276`); `1109` `(0,1,4)` reached `K=460` (`M=3,220`).
- **Unseeded `d=7` `|H|=49` (`18` subspaces, `q=5`, `N=16,807`):** best `w5_twist_1` at `K=66` (`M=3,234`).
- **Sweep of `139` independent `|H|=343` subspaces (`q=4`, `N=2,401`):** `K` histogram `{4:1, 6:1, 7:5, 8:30, 9:60, 10:42}`, **`0` hits at `K >= 11` (`M >= 3,773`)**.
- **Direct `q=7` (`N=823,543`) relaxation from `d=7 M=3,686`:** `SA+LNS` and `softSA` both stayed at `3,686` (`+0`). Relaxing `M=3,381` from `H_7 -> {0}` stayed at `3,381` (`+0`).

## 4. Killed / Negative Routes

- **Subgroup relaxation ladder from `H_343` (`M=3,430`):** All `10` `H_49` (`K=70`) and `8` `H_7` (`K=490`) relaxations on `z5_base` and `rand_57` stayed locked at `M=3,430` (`+0`); even in `d=5`, all `13` `|H|=7` classes inside `H_343` stayed locked at `K=49` (`M=343`).
- **Restricted 7-layer cyclic-shift twist inside `I_1118` / `I_1109`:** All `7` runs collapsed to `3` disjoint layers (`3,354` on `1118a/b`, `3,327` on `1109`).
- **Alternating greedy dual-coset union (`H_1 = <(0,1,0,1,0,2,1)>`, `H_2 = <(0,0,2,6,0,6,1)>`):** Best of 5 trials reached only `M=1,400` (`174` `H_1`-cosets + `26` `H_2`-cosets), less than half of single-subgroup `H_1` (`M=3,381`), due to neighborhood misalignment between distinct `|H|=7` coset shapes.

## 5. Reproduction & Files

- Re-run verification: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`
- Files: `script.py`, `cayley_mis_v2.cpp`, `output.json`, `submission.json`, `README.md`, `witness_d7_h7_031_M3381.txt`, `witness_d7_h343_w7_M3430.txt`, `witness_d7_h343_z5_M3430.txt`, `best_h7_1118a_final.txt` (6D coset reps for `M=3,381`).
