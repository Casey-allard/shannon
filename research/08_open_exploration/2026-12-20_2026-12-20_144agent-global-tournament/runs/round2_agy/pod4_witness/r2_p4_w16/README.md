# `r2_p4_w16` — `d=6, 7, 8` Exact Augmenting-Move, Frozen-Core & Slice-Balance Census

**Status:** `computer-assisted (exact arithmetic)`  
**Is Candidate:** `false` (diagnostic rigidity census on lower-bound witnesses; not an upper-bound $\Theta(C_7)$ candidate)  
**Gate Passed:** `false` (N/A, not a candidate)

---

## Method (100% Exact, Zero Sampling)

Implemented in [script.py](script.py) (Python `3.15.0`, NumPy `2.5.4`, runtime `64.36s` total):

For each independent set $I \subset \mathbb{Z}_7^d$ ($d \in \{6, 7, 8\}$), we compute exact full-torus maps on $(7,)^d$ using 1D-separable circular width-3 operators over $\{-1,0,1\}^d$:
- `Deg[v]` $= |N[v] \cap I|$ (addition),
- `Bmin[v]` $= \min\{\mathrm{id}(u) : u \in N[v] \cap I\}$ (`min`),
- `Bmax[v]` $= \max\{\mathrm{id}(u) : u \in N[v] \cap I\}$ (`max`).

Independence holds iff `Deg[u] == 1` for all $u \in I$. Every extracted vertex in:
- $F_0 = \{v \notin I : \mathrm{Deg}[v] = 0\}$ (0-out/1-in free vertices),
- $F_1(u) = \{v \notin I : \mathrm{Deg}[v] = 1,\; \mathrm{Bmin}[v] = \mathrm{Bmax}[v] = u\}$ (private 1-blocker set),
- $F_2(u_1, u_2) = \{v \notin I : \mathrm{Deg}[v] = 2,\; \mathrm{Bmin}[v] = u_1 < u_2 = \mathrm{Bmax}[v]\}$ (exact 2-blocker set)

is directly cross-verified against coordinate distances mod 7. All non-adjacent pairs (1-out/2-in, coupled 2-out/2-in) and independent triples (1-out/3-in, coupled irreducible/reducible 2-out/3-in, decoupled 2-out/3-in) are enumerated exactly.

---

## Built-In Positive Controls (All 4 Passed)

| Control | Check | Exact Result |
|---|---|---|
| A | $C_7^{\boxtimes 2}$ perturbed `M=9` 1-out/2-in trap | `moves_1out_2in = 3`, explicit sample verified `M+1=10`, 0 conflicts |
| B | $C_7^{\boxtimes 2}$ perturbed `M=9` coupled 2-out/3-in trap vs. full brute force | `1->2 = 0`, `2->3_cpl = 2`, `2->3_irred = 2`, `2->3_dec = 0`, exact match, sample verified `M+1=10`, 0 conflicts |
| C | `d8_12143_stage21` 200 random vertices brute-force `Deg/Bmin/Bmax` | `200/200` exact match |
| D | `d8_10633_quotient` stabilizer-order `49` orbit divisibility | `M=10633`, `deg1=1421`, `deg2=29008`, `deg3=104762`, `2->2=245`, `froz1=9212`, `froz2=2499`, `slice_min=1225`, `slice_max=1813` — all `0 mod 49` |

---

## Exact Census Summary (15 Distinct Witnesses: 4 at `d=6`, 4 at `d=7`, 7 at `d=8`)

Every witness has `conflicts = 0`, `is_maximal = true` (`deg0 = 0`), `deg_min_all = 1`, `deg_min_outside_I = 1`, and **zero** augmenting moves across all tested orders:
- `0-out/1-in = 0`
- `1-out/2-in = 0`
- `1-out/3-in = 0`
- `coupled 2-out/3-in (irreducible & reducible) = 0`
- `decoupled 2-out/3-in = 0`

| Witness | $d$ | $M$ | $\mathrm{deg}_1$ | $\mathrm{deg}_2$ | $\mathrm{deg}_3$ | $F_2$ pairs | `2→2` (cpl) | `frz1` | `frz2` | `frz22` | Slice `[min,max]` | `max/min` | CV | Max 3-coset slab |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `d6_1118_stage25` | 6 | 1118 | 219 | 1524 | 4713 | 1371 | 181 | 0.8086 | 0.0411 | 0.7227 | `[95, 202]` | 2.126x | 0.0993 | 0.4911 |
| `d6_1118_cycle2` | 6 | 1118 | 203 | 1458 | 4613 | 1336 | 183 | 0.8193 | 0.0367 | 0.7129 | `[82, 212]` | 2.585x | 0.1185 | 0.5000 |
| `d6_1109_func` | 6 | 1109 | 388 | 1105 | 4894 | 968 | 267 | 0.6510 | 0.1253 | 0.5645 | `[21, 320]` | 15.238x | 0.2688 | 0.5482 |
| `d6_1109_seed` | 6 | 1109 | 620 | 1299 | 6427 | 1021 | 322 | 0.4427 | 0.0000 | 0.4500 | `[8, 359]` | 44.875x | 0.4179 | 0.6447 |
| `d7_3686_record` | 7 | 3686 | 1261 | 10278 | 19721 | 6529 | 422 | 0.6590 | 0.0000 | 0.8058 | `[375, 734]` | 1.957x | 0.1751 | 0.4978 |
| `d7_3686_flat` | 7 | 3686 | 778 | 9144 | 11669 | 6283 | 686 | 0.7990 | 0.0429 | 0.7292 | `[395, 708]` | 1.792x | 0.0968 | 0.4821 |
| `d7_3670_func` | 7 | 3670 | 1525 | 14422 | 22700 | 8896 | 1984 | 0.5937 | 0.0000 | 0.3943 | `[367, 734]` | 2.000x | 0.1876 | 0.5000 |
| `d7_3670_strike3` | 7 | 3670 | 1678 | 14270 | 23600 | 8806 | 2616 | 0.5771 | 0.0000 | 0.3880 | `[367, 734]` | 2.000x | 0.1882 | 0.5000 |
| `d8_12143_stage21` | 8 | 12143 | 2194 | 41279 | 87152 | 32793 | 2260 | 0.8463 | 0.0000 | 0.7478 | `[1468, 2184]` | 1.488x | 0.1020 | 0.4816 |
| `d8_12127_p4w12` | 8 | 12127 | 2868 | 32019 | 87506 | 27787 | 1416 | 0.8854 | 0.0017 | 0.8263 | `[1480, 2174]` | 1.469x | 0.1089 | 0.4819 |
| `d8_12127_p4w15` | 8 | 12127 | 2213 | 44534 | 94805 | 33507 | 1171 | 0.8208 | 0.0107 | 0.8168 | `[1468, 2202]` | 1.500x | 0.0922 | 0.4819 |
| `d8_12119_venn` | 8 | 12119 | 1979 | 44891 | 100075 | 34595 | 799 | 0.8684 | 0.0000 | 0.8776 | `[1105, 2202]` | 1.993x | 0.1164 | 0.4844 |
| `d8_12112_p4w11` | 8 | 12112 | 1769 | 41235 | 97382 | 34414 | 3700 | 0.8544 | 0.0000 | 0.6165 | `[1265, 2199]` | 1.738x | 0.0932 | 0.4843 |
| `d8_12111_strike3` | 8 | 12111 | 2023 | 55804 | 106356 | 39556 | 1926 | 0.8453 | 0.0000 | 0.7349 | `[1468, 2202]` | 1.500x | 0.0875 | 0.4848 |
| `d8_10633_quotient` | 8 | 10633 | 1421 | 29008 | 104762 | 21658 | 245 | 0.8664 | 0.2350 | 0.9585 | `[1225, 1813]` | 1.480x | 0.0622 | 0.4516 |

Column definitions:
- `frz1`: fraction of $u \in I$ with $|F_1(u)| = 0$ (no private `deg=1` neighbor; cannot participate in any 1-out/1-in or 1-out/2-in move).
- `frz2`: fraction of $u \in I$ with $|F_1(u)| = 0$ AND $|F_2(u)| = 0$ (cannot participate in any 1-out or 2-out move).
- `frz22`: fraction of $u \in I$ participating in zero coupled 2-out/2-in plateau moves.
- Full per-coordinate 7-slice histograms, `f1`/`f2` degree histograms, and pairwise overlaps are stored in [output.json](output.json).

---

## Key Empirical Findings (Separated by Evidence Class)

- **Exact (`computer-assisted (exact arithmetic)`):**
  1. All 15 distinct witnesses are maximal and completely locked against **0-out/1-in, 1-out/2-in, 1-out/3-in, and all coupled/decoupled 2-out/3-in** augmenting moves (`0` across all 15).
  2. Every coupled 2-out/2-in plateau move across all 15 witnesses has type **`(f1, 2)`** — **`(2, 2)` = 0 universally** (never two `deg=2` vertices replaced together into a non-adjacent pair).
  3. 1-swap rigidity (`frz1`) rises steeply from loose `d=6 M=1109` (`0.4427–0.6510`) and `d=7 M=3670` (`0.5771–0.5937`) to champions `d=6 M=1118` (`0.8086–0.8193`), `d=7 M=3686_flat` (`0.7990`), and all `d=8` codes (`0.8208–0.8854`), while `frz2` is `0.0000` on 8 of the 15 codes (including `d8_12143_stage21` and `d7_3686_record`) versus `0.2350` on the stabilizer-49 quotient `d8_10633_quotient`.
  4. Slice balance tightens sharply at higher sizes within `d=6` (`44.875x` and `15.238x` at `M=1109` vs `2.126x–2.585x` at `M=1118`), stays at `1.792x–2.000x` on `d=7`, and tightens further to `1.469x–1.993x` (max 3-coset slab `0.4816–0.4848`) across top `d=8` witnesses.
- **Not proved / not claimed:**
  - These finite-witness rigidity measurements make **no** claim on $\Theta(C_7)$, optimality of `1118/3686/12143`, or `>= 3-out/4-in` / multi-step plateau connectivity.
- **Killed:** None (diagnostic census only; no closed bucket re-proposed).

---

## Reproducibility

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w16/script.py
```
