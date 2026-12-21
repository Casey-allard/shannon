# r2_p4_w10 — `C_7^6` Lower-Bound Push (`M = 1119`) & Exact Basin Rigidity

**Result:** New triple-verified maximal zero-conflict independent set of size **`M = 1119`** in $C_7^{\boxtimes 6}$ (`rate = 1119^(1/6) = 3.2220950502855770`, `+1` over staged `1118` at `3.2216149645731527`, `+10` over staged `1109`), discovered via CPU-only ARW/PLS plateau + `(1,2)`/`(2,3)` + kick-LNS (`s25_1118:bls_t4` in `search_lns.cpp`).

- Primary witness: [`champion_d6_M1119.txt`](champion_d6_M1119.txt) (`M = 1119`, `0` conflicts, `F0 = 0`, `asym_coord = 0`, `hist = [209, 141, 192, 161, 114, 224, 78]`)
- Saved diverse plateau variants: [`champion_d6_M1119_v2.txt`](champion_d6_M1119_v2.txt), [`champion_d6_M1119_v3.txt`](champion_d6_M1119_v3.txt), [`champion_d6_M1119_v4.txt`](champion_d6_M1119_v4.txt) (each `M = 1119`, `0` conflicts, `|∩ v1| = 1099`; `32` total diverse `M = 1119` codes collected in the pooled push)
- Note: `is_candidate = false` (lower-bound witness & basin-rigidity pod, not an upper-bound spectral candidate).

## Computer-Assisted (Exact Arithmetic)

1. **Independent verification (`script.py`):** `champion_d6_M1119.txt` has `1119` unique vertices in $\{0,\dots,6\}^6$, **`0` conflicts** across three independent verifiers (all-pairs pure Python, `2^6`-cube collision hash, vectorized numpy cyclic $L_\infty$), and **`F0 = 0`**. All three diverse variants (`v2..v4`) also verify `M = 1119, conflicts = 0, F0 = 0`.
2. **Exact `0/1/2/3/4-out` basin rigidity** (`audit_basins.cpp`, `crossover_and_4out.cpp` — exhaustive connected-component hypergraph theorem, `hit_limit = false` on all 5 codes):

| Code | `M` | `F0` | `F1` (`max`) | `F2` (pairs) | `F3` (triples) | `F4` | `imp(1,2)` | `imp(2,3)` | `imp(3,4)` (checked) | `imp(4,5)` (enum / checked / `max_c4`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `stage22_1109` | 1109 | 0 | 388 (2) | 1105 (968) | 4894 (4340) | 11161 | 0 | 0 | 0 (1355) | 0 (2,109,527 / 86,478 / 13) |
| `r1_seed_1109` | 1109 | 0 | 620 (2) | 1299 (1021) | 6427 (4561) | 14014 | 0 | 0 | 0 (2916) | 0 (2,211,908 / 248,710 / 16) |
| `s25_1118` | 1118 | 0 | 219 (2) | 1524 (1371) | 4713 (4205) | 9873 | 0 | 0 | 0 (1289) | 0 (2,135,707 / 51,020 / 14) |
| `s25_1118_c2` | 1118 | 0 | 203 (2) | 1458 (1336) | 4613 (4195) | 9985 | 0 | 0 | 0 (972) | 0 (2,195,283 / 34,238 / 13) |
| **`champion_M1119`** | **1119** | **0** | **250 (3)** | **1429 (1318)** | **4632 (4193)** | **10210** | **0** | **0** | **0 (1099)** | **0 (2,176,861 / 49,434 / 14)** |

   `s25_1118` and `s25_sprint25_1118` are identical (`1118/1118`). `M = 1119` shares `780` vertices with `s25_1118` and `697` with `s25_1118_c2`, and sits on a looser plateau (`F1 = 250`, `F1_max = 3`) than both `1118` codes.
3. **Bipartite backbone `s25_1118 △ s25_1118_c2`:** `|A ∩ B| = 718`, `|A \ B| = |B \ A| = 400`, decomposing into **`55` balanced bipartite components** (`1×(254,254), 1×(17,17), 1×(16,16), 1×(13,13), 1×(9,9), 1×(6,6), 2×(5,5), 2×(4,4), 6×(3,3), 10×(2,2), 29×(1,1)` — yielding $2^{55}$ distinct `M = 1118` codes). Its residual graph `R_718` has `2139` vertices (`1339` outside $A \cup B$), with **`0` direct single-vertex crossover wins**.
4. **8 exact HiGHS MILP optimality proofs** (`milp_slice_rc.py`, all `status = 0`, `2^6`-cube clique cuts):
   - `r1_seed_1109 c5 [0,1]`: `n = 87, clq = 123, opt = 59 = old` (`0.031s`)
   - `stage22_1109 c4 [0,1]`: `n = 791, clq = 3385, opt = 210 = old` (`1.864s`)
   - `stage22_1109 c4 [2,3]`: `n = 1601, clq = 6287, opt = 291 = old` (`6.789s`)
   - `s25_1118_c2 c0 [3,4]`: `n = 1811, clq = 10465, opt = 265 = old` (`7.819s`)
   - `s25_1118 c0 [3,4]`: `n = 2233, clq = 12062, opt = 275 = old` (`16.902s`)
   - `champion_M1119 c0 [3,4]`: `n = 1952, clq = 10877, opt = 275 = old` (`11.145s`)
   - **`R_718` (`s25_1118 ∩ s25_1118_c2`)**: `n = 2139, clq = 11486, opt = 400` (`43.317s`) — **proves no `M >= 1119` contains that 718-vertex backbone.**
   - **`R_780` (`champion_M1119 ∩ s25_1118`)**: `n = 1426, clq = 6605, opt = 339` (`2.540s`) — **proves no `M >= 1120` contains that 780-vertex backbone.**

## Numerical / Heuristic

- `search_lns.cpp`: `2,417,408` BLS steps (`24,582` `(1,2)` and `107` `(2,3)` moves) → found `M = 1119` from `s25_1118:bls_t4`; `266` multi-slice-release LNS subproblems (`0` wins, `max_delta = 0`); `72,359,936` soft-conflict SA iterations targeting `M = 1119` (`0` zero-conflict hits). (Note: `sa_min_conflicts_at_1119` stayed at its sentinel `999999` because the atomic minimum was only updated on strict decreases below the initial conflict count; the SA loop itself ran normally.)
- `push_from_1119.cpp`: `3,666,944` pooled 8-core BLS/LNS steps (`35,101` `(1,2)` and `252` `(2,3)` moves) from `M = 1119`, collecting `32` diverse `M = 1119` codes (`symdiff >= 20`), no `M >= 1120` found.
- `crossover_and_4out.cpp`: `200` random `2^55` crossover `M = 1118` codes screened (`0` breaks at `0..3-out`, `F1 ∈ [201, 235]`, mean `218.63`); `10,103,808` heuristic steps on `R_718` (`best_sub = 400`).

## Killed / Not Found

- No `M >= 1120` found in the allotted search budget; neither staged `M = 1109` basin escaped past `1109` (both proved `0..4-out` rigid and locally optimal on tested small 2-slice MILPs).
