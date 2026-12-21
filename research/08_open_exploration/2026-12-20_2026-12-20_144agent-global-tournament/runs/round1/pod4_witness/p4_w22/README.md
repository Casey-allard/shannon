# `p4_w22` — Local Rigidity & Plateau Diagnostics on Staged $C_7^{\boxtimes d}$ Codes ($d=4\dots 7$)

**Pod:** `pod4_witness` · **Status:** `computer-assisted (exact arithmetic)` (diagnostic only, `is_candidate: false`, `gate_passed: false`)  
**Script:** [script.py](script.py) · **Raw Output:** [output.json](output.json) · **Manifest:** [submission.json](submission.json)

## 1. Summary Table (Exact Integer Combinatorics on $\mathbb{Z}_7^d$)

All five staged witnesses are verified distinct, 0-conflict, inclusion-maximal independent sets in $C_7^{\boxtimes d}$. (Per `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E3, the true `d=6` record is `M=1118`; the staged file assigned here is `M=1109`.)

| Witness | $d$ | $M$ | $M^{1/d}$ | Gap vs $\vartheta$ | `deg==1` | Strictly Frozen (`\|F\|=0`) | 1-out/1-in | 1-out/$\ge 2$-in | 2-out/$\ge 3$-in | `F2`-only 2-out/2-in | $H_2$ Edges | $H_2$ MVC (`M2`) | Forced Offsets (`M3`) | Greedy Offset Cover (`M3`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 4 | 108 | 3.223710 | 0.093957 | 4 | **104/108 (96.30%)** | 4 | 0 | 0 | 0 | 234 | **59** (exact) | 4/80 (5.00%) | 36/80 (45.00%) |
| `d5_367` | 5 | 367 | 3.257866 | 0.059801 | 1 | **366/367 (99.73%)** | 1 | 0 | 0 | 0 | 234 | **93** (exact) | 1/242 (0.41%) | 104/242 (42.98%) |
| `d6_1109` | 6 | 1109 | 3.217278 | 0.100389 | 388 | **722/1109 (65.10%)** | 388 | 0 | 0 | 0 | 968 | **433** (exact) | 11/728 (1.51%) | 327/728 (44.92%) |
| `d7_3670` | 7 | 3670 | 3.230264 | 0.087403 | 1525 | **2179/3670 (59.37%)** | 1525 | 0 | 0 | 0 | 8896 | `[1846, 1884]` | 25/2186 (1.14%) | 814/2186 (37.24%) |
| `d7_3686` | 7 | 3686 | 3.232272 | 0.085395 | 1261 | **2429/3686 (65.90%)** | 1261 | 0 | 0 | 0 | 6529 | `[1554, 1643]` | 18/2186 (0.82%) | 843/2186 (38.56%) |

## 2. Dynamic 1-Swap Plateau Mobility (BFS + Deterministic Walk)

| Witness | BFS Cap | Visited | Closed? | Dynamic Core (`∩` visited) | Walk Accepted | Slots Moved | Walk Hamming Dist Checkpoints | Found Improving Move? |
|---|---:|---:|:---:|---:|---:|---:|---|:---:|
| `d4_108` | 200 | 200 | No | 74/108 (68.52%) | 857 | 24/108 (22.22%) | `100: 6`, `500: 16` | No |
| `d5_367` | 200 | **7** | **Yes** | **361/367 (98.37%)** | 1000 | 1/367 (0.27%) | `100: 0`, `500: 0`, `1000: 0` | No |
| `d6_1109` | 200 | 200 | No | 911/1109 (82.15%) | 992 | 466/1109 (42.02%) | `100: 74`, `500: 227`, `1000: 282` | No |
| `d7_3670` | 50 | 50 | No | 3627/3670 (98.83%) | 984 | 736/3670 (20.05%) | `100: 97`, `500: 360`, `1000: 585` | No |
| `d7_3686` | 50 | 50 | No | 3637/3686 (98.67%) | 956 | 537/3686 (14.57%) | `100: 89`, `1000: 327` | No |

*(Note: `d4_108` walk had 857 accepted steps so no step-1000 checkpoint; `d7_3686` rejected/reverted step 500 so no step-500 checkpoint. The BFS core on `d=7` is only over 50 states and therefore much higher than the 1,000-step walk drift.)*

## 3. Minimal Blocking Covers (`M1`, `M2`, `M3`) & Distance-2 Touching Graph (`T2`)

- **`M1` (Codeword dominating cover of $V \setminus I$):**
  - `d4_108`: **exact 65/108 (60.19%)** (`4` forced + `61` residual, HiGHS exact MILP).
  - `d5_367`: `[154, 224]` (`1` forced + `[153, 223]` residual; greedy UB `61.04%`, time-limited HiGHS dual LB).
  - `d6_1109`: `[669, 752]` (`387` forced + `[282, 365]` residual; greedy UB `67.81%`, time-limited HiGHS dual LB).
  - `d7_3670`: greedy UB `2902/3670 (79.07%)` (`1491` forced + `1411` greedy residual; MILP skipped for `R=281,789`).
  - `d7_3686`: greedy UB `2768/3686 (75.09%)` (`1257` forced + `1511` greedy residual; MILP skipped for `R=274,032`).
- **`M2` (Min vertex cover of 2-blocking graph $H_2 = (I, E_2)$):** Exact by HiGHS for `d=4,5,6` (`59`, `93`, `433`); time-limited exact brackets for `d7_3670` (`[1846, 1884]`) and `d7_3686` (`[1554, 1643]`).
- **`M3` (Offset-direction cover $\Delta \subseteq \{-1,0,1\}^d \setminus \{0\}$):** Only `0.41%–5.00%` of nonzero offsets are forced by `deg==1` vertices, and lazy-greedy complete covers use only `37.24%–45.00%` of all $3^d - 1$ directions. Nearly all `deg==1` moves are **Hamming-weight-1 coordinate shifts**: `4/4` (`d4_108`), `1/1` (`d5_367`), `379/388` (`d6_1109`), `1488/1525` (`d7_3670`), `1214/1261` (`d7_3686`).
- **`T2` (Distance-2 touching graph, $\max_j d_{C_7}(u_j, v_j) = 2$):** Connected (`1` component, `0` isolated) on **all five** codes, with avg degrees `28.00, 68.40, 152.95, 373.57, 371.48`. By contrast, $H_2$ is disconnected on all five (`4, 170, 339, 171, 481` components), though `d7_3670` has `0` isolated $H_2$ vertices.

## 4. Key Findings

### What is exact / proved (for these five finite staged sets)
1. **Zero local augmenting moves up to 2-out/3-in:** All 5 codes have `0` `0-out/1-in`, `0` `1-out/k-in` ($k \ge 2$), and `0` `2-out/k-in` ($k \ge 3$) moves. Exhaustiveness of `2-out/3-in` follows because $\max_{v \in I} \alpha(G[F(v)]) \le 1$, so any pair $\{u,v\}$ with $F_2(u,v)=\emptyset$ satisfies $\alpha(F(u)\cup F(v)) \le \alpha(F(u))+\alpha(F(v)) \le 2$; thus checking all $H_2$ edges (`16,861` edges total) is exhaustive.
2. **Zero `F2`-only `2-out/2-in` moves:** Across all `16,861` $H_2$-edges (including `8,813` edges between strictly frozen codewords), `max alpha(G[F_2(u,v)]) == 1`. Every `2-out/2-in` move in `S_uv = F(u) ∪ F(v) ∪ F_2(u,v)` relies on single-vertex private sets `F(u)` or `F(v)`.
3. **Sharp rigidity contrast — isolated `d=5` vs. wide `d=4,6,7` plateaus:**
   - **`d5_367`** (highest rate `3.257866`, gap `0.059801` below $\vartheta$) is **near-isolated**: `366/367 (99.73%)` strictly frozen, and its entire 1-out/1-in connected plateau is a **closed 7-state tree** (`6` undirected reversible moves, `12` directed edges), leaving **361/367 (`98.37%`)** vertices permanently fixed. (The `1` initial move `[1,5,1,2,0] ↔ [1,5,1,3,0]` unlocks 5 more moves and dead-ends.)
   - **`d4_108`** is 96.30% statically frozen (`4` loose weight-1 switches), yet those 4 switches trigger a cascade leaving `≤ 74/108 (68.52%)` core across just 200 BFS states.
   - **`d6_1109`**, **`d7_3670`**, and **`d7_3686`** lie on **wide neutral plateaus** (`59.37%–65.90%` strictly frozen, `1000`-step walks drifting to Hamming distances `282`, `585`, and `327` respectively).
4. **Tighter packing correlates with higher rigidity at fixed $d=7$:** Moving from `d7_3670` to `d7_3686` (+16 codewords) increases frozen core `59.37% → 65.90%`, cuts neutral moves `1525 → 1261` (`-17.3%`), cuts `deg==2` non-codewords `14,422 → 10,278` (`-28.7%`), cuts $H_2$ edges `8896 → 6529` (`-26.6%`), and cuts 1000-step walk drift `585 → 327` (`-44.1%`).
5. **Strong even/odd degree parity in `d7_3670` (and weaker in `d7_3686`):** `d7_3670`'s non-codeword degree histogram exhibits stark parity zeros (`deg=22,25,29,33,34,37,38` are all `0`, while `deg=10,12,14` are `110,903`, `131,793`, `82,435` vs. `deg=11,13` at `452`, `381`), reflecting its paired functional/fiber structure.

### What is only numerical / bounded
- `M1` residual covers for `d=5,6,7` (only `d4_108` is exact via HiGHS), `M2` MVC for `d=7` (bracketed, not proved optimal), and `M3` greedy offset covers (valid upper bounds, not proved minimum).
- BFS plateau explorations for `d=4,6,7` (capped at `200`/`50` states) and 1,000-step random walks.
- No claim is made about the true global optimum `d=6` (`M=1118`) or about asymptotic $\Theta(C_7)$.

### What was killed / ruled out
- The hypothesis that *all* high-$d$ staged record codes are locally isolated (`99%+` frozen like `d5_367`) is **refuted** by `d6_1109` (`65.10%` frozen, walk drift `282`), `d7_3670` (`59.37%` frozen, walk drift `585`), and `d7_3686` (`65.90%` frozen, walk drift `327`).
- Both `1-out/2-in` and `2-out/3-in` local augmentation (as well as `F2`-only `2-out/2-in` unlocking of frozen pairs) are **exhaustively ruled out** on all five staged witnesses.

## 5. Closed-Bucket Check

- Closest buckets in `MASTER_OBSTRUCTION_MAP_2026-12-20.md`: **18, 19, 25, 26**.
- This run is strictly a finite combinatorial rigidity diagnostic — it does **not** propose an upper-bound functional, does **not** touch any of the five auto-rejected families, and makes **no** universal claim refuted by R1–R3.
