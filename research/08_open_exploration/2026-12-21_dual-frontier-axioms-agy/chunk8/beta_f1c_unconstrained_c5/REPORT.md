# Team `Beta-F1c-Unconstrained-And-C5` — Chunk 8 Report

**Program:** Beta (Unconstrained Non-`Z_2` `C_7^3 ⊠ Cbar_7` Kill Hunt + Remaining `Z_2`/`Z_7` Quotients + `c5 (1,1,1) sw=1` Exact `split01` Closure)  
**Deliverables:** [script.py](script.py) (`42.10 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json) · [unconstrained_cb7_sa.cpp](unconstrained_cb7_sa.cpp) · [unconstrained_cb7_v2.cpp](unconstrained_cb7_v2.cpp) · [solve_c5_111_sw1.py](solve_c5_111_sw1.py) · `receipts_c5_111_sw1/` (`26` saved JSON receipt files) · zero compiled binaries, zero `__pycache__`  
**Shrunk-Polar `F1c` Definition (`H_8 <= C_7 => r_0' = r_0`):**
- $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^T y \le 1/r_0\}$ at $r_0 = 1/\Theta_{\mathrm{LB}}(C_7) = 0.3068575838$
- $D(C_5) = \operatorname{TH}(\overline{C_5})$

---

## Executive Verdict

**Zero `F1c` violations found anywhere.** Three headline advances:

1. **Unconditional Non-`Z_2` Theorem on `C_7^3 ⊠ Cbar_7` (`PROVED`):**  
   Every independent set $I$ on the **full `2,401`-vertex `C_7^3 ⊠ Cbar_7`** (ZERO `Z_2` assumption!) satisfies $|I| \le 77$ and, if $|I| \le 72$, then **$r_0^3 h_{D(\overline{C_7})}(m(I)) \le 0.998382 < 1.0$** (attained at `[6,6,6,6,6,21,21]`). Hence **any `F1c` violator on `C_7^3 ⊠ Cbar_7` — symmetric or asymmetric — must have $|I| \ge 73$.**
2. **Unconstrained `C_7^3 ⊠ Cbar_7` + Remaining 4 `Z_2` Quotients + `Z_7` Shifts (`EXACT_NUMERICAL` / `PROVED`):**  
   - **`5.92B` C++ SA/ILS/warm-start iterations** across `full_cb7` (`2,401` verts) and all `4` remaining `LP = 77` `cb7` `Z_2` quotients produced **`361`** saved witnesses (**100% `0`-edge verified** in Python on `C_7^3 ⊠ Cbar_7`, top witnesses `CLARABEL`-certified in $D(\overline{C_7})$). **ZERO `|I| >= 72` found; ZERO `F1c` violators.**
   - **New best `|I|` on `cb7 (1,1,-1) sw=1` (`n = 1,050`):** **`|I| = 69`** (`m = [10,10,9,10,10,10,10]`, `h_D = 32.315551`, `lhs = 0.933732`, `max_r0 = 0.317005`, beating Chunk 6's `68`).
   - All `4` Chunk 6 `cb7` witnesses (`71, 71, 70, 68`) are **proved exact `(1,2)`- and `(2,3)`-locally optimal** in the **full `2,401`-vertex** graph (`0` upgrades).
   - `4` cyclic `Z_7` shift quotients (`n = 343`) are **proved `max |I| = 70`** (`HiGHS` `status = 0`, `max_k = 10`).
3. **`c5 (1,1,1) sw=1` (`n = 686`, `m = [9,9,24,9,24]`) — Partial Exact Closure (`PARTIAL_OPEN`):**  
   Using the exact `33`-IS bounds $t(i), u(i) \in [3, 7]$, the `36` stabilizer `I_{10}` orbits reduce to **`154` `(oi, wmask)` cases**. **`26 / 154` cases** are saved on disk (`13` fully closed with `0` timeouts, including `oi=00` **`16/16`** masks done!), yielding **`7,608` exact `status = 2` receipts (`6,220` LP + `1,388` MILP), `0` feasible solutions, and `222` timeouts** at `tl = 8.0 s`. `solve_c5_111_sw1.py` is 100% resumable for the remaining `128 / 154` cases.

---

## 1. Goal A — Unconditional `P_S` Triangle-Polytope Theorem (`PROVED`, ZERO `Z_2` Assumption)

For any independent set $I \subset C_7^3 \boxtimes \overline{C_7}$, each triangle $\{w, w+2, w+4\}$ in $\overline{C_7}$ gives $m_w + m_{w+2} + m_{w+4} \le \alpha(C_7^3) = 33$. Define:
$$P_S = \{m \in \mathbb{R}_{\ge 0}^7 : m_w + m_{w+2} + m_{w+4} \le 33\ \forall w \in \mathbb{Z}_7,\ \mathbf{1}_7^T m \le S\}.$$
Summing the 7 triangle inequalities gives $3|I| \le 7 \cdot 33 = 231 \implies |I| \le 77$, so $m(I) \in P_{77}$ unconditionally.

Exact vertex enumeration over all $\binom{15}{7} = 6{,}435$ basis subsets (verified in [script.py](script.py); cross-checked against 500 random LPs to max gap `1.42e-14`) proves that for every $S \in \{72, \dots, 77\}$, $P_S$ has **exactly `4` `D_7`-orbits of vertices**: `0`, `[33,0,0,0,0,0,0]`, `[33,33,0,0,0,0,0]`, and the **unique** sum-$S$ orbit `[a,a,a,a,a,33-2a,33-2a]` with $a = S - 66$:

| Polytope | `D_7` Vertex Orbits | Unique Sum-`S` Vertex | `h_D` (`CLARABEL`) | `lhs(0.306858)` | `th_gauge` | Verdict |
|---|---:|---|---:|---:|---:|:---:|
| **`P_72`** | `4` (`22` total) | `[6,6,6,6,6,21,21]` | `34.553045` | **`0.998382`** | `1.000000004` | **`< 1` (ALL `\|I\| <= 72` CLOSED!)** |
| `P_73` | `4` | `[7,7,7,7,7,19,19]` | `34.811885` | `1.005861` | — | `\|I\| >= 73` required |
| `P_74` | `4` | `[8,8,8,8,8,17,17]` | `35.070726` | `1.013340` | — | |
| `P_75` | `4` | `[9,9,9,9,9,15,15]` | `35.329567` | `1.020819` | — | |
| `P_76` | `4` | `[10,10,10,10,10,13,13]` | `35.588408` | `1.028298` | — | |
| `P_77` | `4` | `[11,11,11,11,11,11,11]` | — | `1.035777` | — | `m` uniquely forced |

*(Also checked `P_72`'s other 3 vertex orbits: `0` -> `lhs = 0.0`, `[33,0,0,0,0,0,0]` -> `0.953508`, `[33,33,0,0,0,0,0]` -> `0.953508`.)*  
**Proof note:** Writing $d_w = 33 - (m_w + m_{w+2} + m_{w+4}) \ge 0$, $\sum_w d_w = 3(77 - S)$. Any positive vertex of $P_S$ with $\sum m = S$ makes at least 6 of the 7 $d_w$ vanish, leaving a single nonzero $d_6 = 3(77-S)$, whose unique inverse under the invertible 3-regular circulant $A_{\mathrm{tri}}$ is $[a,a,a,a,a,33-2a,33-2a]$.

---

## 2. Goal A — Unconstrained `C_7^3 ⊠ Cbar_7` & Remaining 4 `Z_2` Quotients (`EXACT_NUMERICAL`)

Multithreaded C++20 solvers ([unconstrained_cb7_sa.cpp](unconstrained_cb7_sa.cpp) & [unconstrained_cb7_v2.cpp](unconstrained_cb7_v2.cpp)) ran **`5,915,608,000` total iterations**:
- `full_cb7` (`2,401` verts): `v1` Phase 1 weighted ILS/SA (`1,204` restarts, `105.95M` iters), `v1` Phase 2 target-$L_1$ SA (`7,028` restarts, `1.757B` iters), `v2` warm-start ruin-and-recreate from all 5 best `Z_2` witnesses + `2M`/`3M`-step from-scratch SA (`2,174` restarts, `1.955B` iters).
- `4` remaining `LP = 77` `cb7` `Z_2` quotients: `v1` weighted ILS/SA (`2,944` restarts, `259.26M` iters) + `v2` `1.5M`/`3M`-step SA + target-$L_1$ (`1,217` restarts, `1.838B` iters).

### Best Certified `0`-Edge Witnesses (`361 / 361` verified `0`-edge on `2,401`-vertex `C_7^3 ⊠ Cbar_7`)

| Graph | `n` | Best `\|I\|` | Fiber Vector `m` | `h_D` | `lhs(0.306858)` | Exact `max_r0` | `th_gauge` |
|---|---:|---:|---|---:|---:|---:|---:|
| **`cb7 (1,1,-1) sw=1`** | 1,050 | **`69`** *(new best!)* | `[10,10,9,10,10,10,10]` | `32.315551` | `0.933732` | `0.317005` | `1.000000009` |
| `cb7 (-1,-1,-1) sw=0` | 1,134 | `67` | `[10,10,9,10,10,9,9]` | `31.328146` | `0.905202` | `0.322011` | `1.000000002` |
| `cb7 (-1,-1,-1) sw=0` *(best `lhs`)* | 1,134 | `64` | `[11,12,2,12,11,8,8]` | `32.000001` | `0.924614` | `0.314980` | `1.000000017` |
| `cb7 (1,-1,-1) sw=0` | 1,050 | `67` | `[7,9,11,9,7,12,12]` | `31.757124` | `0.917597` | `0.318378` | `1.000000002` |
| `cb7 (1,1,1) sw=1` | 882 | `64` | `[4,0,0,0,4,28,28]` | `32.000000` | `0.924614` | `0.314980` | `0.999999999` |
| `full_cb7` *(from-scratch + warm-start)* | 2,401 | `66` | `[3,0,2,2,3,28,28]` | `33.000000` | `0.953508` | `0.311766` | `0.999999997` |

*(For reference, Chunk 6's `Z_2`-symmetric `[9,8,9,8,9,14,14]` remains the best known overall witness at `|I| = 71`, `lhs = 0.971635`, `max_r0 = 0.310429`.)*

### Best `full_cb7` (`2,401`-vert) `L_1` Repair Distances
- `[7,7,7,7,7,19,19]`: `L_1 = 8` (`[6,6,6,7,7,17,16]`, `|I| = 65`)
- `[8,8,8,8,8,17,17]`: `L_1 = 9` (`[7,7,5,6,6,17,17]`, `|I| = 65`)
- `[9,9,9,9,9,15,15]`: `L_1 = 11` (`[8,8,8,9,9,11,11]`, `|I| = 64`)
- `[6,6,6,6,6,21,21]`: `L_1 = 12` · `[6,6,6,6,6,20,22]`: `L_1 = 12` · `[7,7,7,7,7,18,20]`: `L_1 = 13` · `[8,8,7,8,8,17,17]`: `L_1 = 13` · `[6,6,6,6,6,22,22]`: `L_1 = 14` · `[10,10,10,10,10,13,13]`: `L_1 = 16`

### Exact Full-Graph `(1,2)` / `(2,3)` Local Optimality (`PROVED`)
On the **full `2,401`-vertex `C_7^3 ⊠ Cbar_7`** (no `Z_2` restriction), all `4` Chunk 6 seeds (`[9,8,9,8,9,14,14]`, `[9,9,9,9,9,13,13]`, `[7,7,6,7,7,18,18]`, `[3,2,2,2,3,28,28]`) have `free = 0`, **`0` `(1,2)` upgrades**, and **`0` `(2,3)` upgrades**.

### Exact Cyclic `Z_7` Shift Quotients (`n = 343`, `PROVED` for 4 shifts)
Out of `17` conflict-free cyclic `Z_7` subgroups, `4` were proved optimal at `max_k = 10` (`max |I| = 70`, `HiGHS` `status = 0`, re-verified in [script.py](script.py)): `(0,0,1,1)`, `(0,1,1,1)`, `(0,1,2,2)`, `(1,2,3,1)`.

---

## 3. Goal B — `c5 (1,1,1) sw=1` (`n = 686`, `m = [9,9,24,9,24]`) (`PARTIAL_OPEN`)

### Exact Structural Reduction (`PROVED`)
Under $\sigma(a,b,c,w) = (b,a,c,(1-w)\bmod 5)$:
1. $S_{2,3} = S_2 \cup S_3$ and $S_{1,2} = S_1 \cup S_2$ are both **`33`-IS of $C_7^3$** (`24 + 9 = 33 = alpha(C_7^3)`).
2. For all three axes, $t(i), u(i) \in [3, 7]$ (`33 - 3*10 = 3`, `10 - 3 = 7`), and $\sum_c (10 - t(c) - t(c+1)) = 4 \implies$ **at least `3` cyclic `c`-pairs** satisfy $t(c) + t(c+1) = 10$.
3. By $c$-translation symmetry, WLOG $S_{2,3}(c \in \{0,1\}) \in I_{10}(C_7^2)$, yielding **`36` stabilizer orbits** under $\langle (a,b)\mapsto(a+d,b+d),\ (-a,-b),\ (b,a)\rangle$.
4. Self-conflict (`(a,b,c,3)` forbidden when $a - b \in \{1, 6\}\bmod 7$) and mirror closure (`(b,a) \notin I_{10}` forces $w=2$) reduce all `36` orbits to **`154` exact `(oi, wmask)` cases** (`|w3|` distribution: `{0:36, 1:51, 2:34, 3:21, 4:8, 5:3, 6:1}`).
5. Column-reduced `split01` (`c ∈ {0, 1}` modulo `Stab_G(w2, w3)` and `τ: c=0 <-> c=1`, so `t(0) ∈ {5,6,7}`) saves every single `HiGHS` receipt to `receipts_c5_111_sw1/*.json`.

### Saved Receipt Progress (Directly Aggregated from Disk in [script.py](script.py))
- **Cases completed:** **`26 / 154`** (**`13`** fully closed with `0` timeouts: `oi00_wm07`, `oi00_wm08`, `oi00_wm09`, `oi00_wm11`, `oi00_wm13`, `oi00_wm14`, `oi00_wm15`, `oi01_wm01`, `oi01_wm05`, `oi01_wm07`, `oi02_wm01`, `oi03_wm01`, `oi14_wm01`)
- **Total `status = 2` receipts saved on disk:** **`7,608`** (`LP = 6,220`, `MILP = 1,388`)
- **Feasible solutions (`status = 0`):** **`0`**
- **Timeouts (`tl = 8.0 s`):** **`222`** (concentrated in off-diagonal mirror-pair `w3 = 2` cases like `oi00_wm02` [`55` TO] and `oi00_wm04` [`58` TO]; diagonal `w3 = 2` cases like `oi00_wm09` close `454/456` at the LP root with `0` TO!)
- **Remaining:** `128 / 154` cases + `222` TO masks (`solve_c5_111_sw1.py pass1 8.0 7` resumes cleanly from disk; `retry` mode retries all saved `to_masks` at higher `tl`).

---

## 4. What Remains `OPEN`

1. **`C_7^3 ⊠ Cbar_7` (`|I| >= 73` unconstrained / non-primary `Z_2`):** `P_72` closes all `|I| <= 72` unconditionally; only `73 <= |I| <= 77` remains open (no witness `>= 72` found in `5.92B` SA/ILS iterations).
2. **`C_7^3 ⊠ C_5` `m = [9,9,24,9,24]`:**
   - `c5 (1,1,1) sw=1` (`n = 686`): `26/154` cases (`7,608` `status=2` receipts, `0` FEAS, `222` TO) complete; `128/154` cases remain `OPEN`.
   - `c5 (1,-1,-1)` (`n = 770`), `c5 (1,1,-1) sw=1` (`n = 770`), `c5 (-1,-1,-1)` (`n = 818`): remain `OPEN`.
