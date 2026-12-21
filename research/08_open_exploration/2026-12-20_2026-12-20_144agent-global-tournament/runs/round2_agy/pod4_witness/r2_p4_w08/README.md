# `r2_p4_w08` — `d=8` Record Push (`M ≥ 12,144`) via Heterogeneous `2+6`, `3+5`, `4+4` Catalyst/Twisted Lifts

**Agent:** `r2_p4_w08` (`pod4_witness`)  
**Target:** Independent set in $C_7^{\boxtimes 8}$ with $M \ge 12{,}144$ (rate $> 3.2399682127669966$)  
**Best verified size:** **`M = 12,143`** (matches staged record; **no $M \ge 12{,}144$ witness found**; `is_candidate: false`).

---

## 1. Exact Structural Findings (`computer-assisted (exact arithmetic)`)

Verified by running `script.py` under Python 3.15 (`-B -W error`) directly on the read-only staged witnesses:

### A. Exact Complementary Catalyst Decomposition (`H_S ∪ H_W = K_K`)
For any $a + b = 8$ and $K$-color complementary pair $(H_S, H_W)$ with $H_S \cup H_W = K_K$, any pair of independent sets $S \subseteq C_7^{\boxtimes a} \boxtimes H_S$ and $W \subseteq H_W \boxtimes C_7^{\boxtimes b}$ lifts with zero conflicts to $I(S,W) \subseteq C_7^{\boxtimes 8}$ of size $\sum_{c=0}^{K-1} |S_c|\,|W_c|$ (when $H_S \cap H_W = \emptyset$).

- **`d8_stage21_12143` (`3+5`, $H = C_5$):** Decomposes **exactly** into:
  - $S \subseteq C_7^{\boxtimes 3} \boxtimes \overline{C_5}$: `|S| = 70` (67 unique triples, 3 doubled `{(1,2,3),(2,3,5),(3,2,3)}`), color sizes **`[5, 5, 22, 28, 10]`**
  - $W \subseteq C_5 \boxtimes C_7^{\boxtimes 5}$: `|W| = 742` (`|W_1 ∩ W_3| = 32`), color sizes **`[26, 341, 8, 359, 8]`**
  - Cross-color conflicts: **`0`** (`H_S = Cbar_5`, `H_W = C_5`, exact disjoint partition of $K_5$).
  - Full $\mathbb{Z}_7^8$ maximality: **`0`** free vertices in $\mathbb{Z}_7^8$.
  - Bridge identity: whenever $s_0 + s_3 = s_1 + s_3 = 33$ and $W = [a, 367-a, k, 367-k, k]$,
    $$s \cdot W = 33 \cdot 367 + k \cdot \Delta(S) = 12{,}111 + k \cdot (s_2 + s_4 - s_3).$$
    `12,143` realizes $k = 8$, $\Delta(S) = +4$ ($12{,}111 + 32 = 12{,}143$).
- **`free(W[3])` and `free(W[1])` structure in `C_7^5`:**
  - `|free(W[3])| = 16`, decomposing into **5 forest components** `[4, 4, 4, 2, 2]` ($3 P_4 + 2 P_2$, `12` cross-edges between `W[2]` and `W[4]`, yielding `108` distinct 8-sets).
  - `|free(W[1])| = 54` (1 connected component: `26` in `W[0]`, `8` in `W[2]`, `20` other). Exact HiGHS MILP finds max independent set `26` (`341+26=367`), max disjoint pair `(18, 18)` (balanced, sum `36`) and `(26, 10)` (lex).
  - `W` 1-out swap spectrum: **0 improving single-vertex deletions** across all 5 colors (`W[3]` has `259` 1-for-1 moves into `W[4]` at `-18`, none into `W[2]`; `W[1]` has `320` into `W[0]`).
- **Exact link between `d8_stage21_12143` and `seed_d6_1109`:**
  - `d6_1109` `c5` slice sizes: `[19, 40, 327, 8, 359, 8, 348]`.
  - **`12143.W[3] == d6_1109.T[4]`** (`359`) and **`12143.W[4] == d6_1109.T[5]`** (`8`), while `d6_1109.T[3]` mixes `3` vertices of `W[2]` and `5` vertices of `W[4]`, and `|W[1] ∩ T[6]| = 322`.

### B. Exact Twin / Translation Flexibility Across All Three Regimes
| Regime | Pair / Record | Exact Metric |
|---|---|---|
| **`2+6`** (`10×1118=11,180`) | `d6_stage25_1118` (A) vs `d6_stage25_1118_cycle2` (B) | `\|A∩B\|=718`, `\|A\B\|=\|B\A\|=400`, `776` cross-edges (avg deg `1.94`), `0` edges to `A∩B`; `sprint25_1118 == A` |
| **`3+5`** (`33×367=12,111`) | `seed_d5_367` | Best nonzero translation overlap `202/367` (`k=165`) at `t=(6,0,5,1,0)`; `7/367` 1-out free switches |
| **`4+4`** (`108×108=11,664`) | `seed_d4_108` | Best nonzero translation overlap `63/108` (`k=45`) at `t=(2,6,6,0)`; `6/108` 1-out free switches |

---

## 2. Numerical Search Results (`numerical`, C++ SA/LNS + HiGHS)

- **Catalyst independence lower bounds (`catalyst_probe.cpp`, `opt_W_for_S.cpp`):**
  - `α(C_7^2 ⊠ C_5) ≥ 23`, `α(C_7^2 ⊠ Cbar_7) ≥ 21`, `α(C_7^2 ⊠ C_9) ≥ 43`, `α(C_7^2 ⊠ Cbar_9) ≥ 20`
  - `α(C_7^3 ⊠ C_5) ≥ 71` (beats `12,143`'s 70-vertex catalyst), `α(C_7^3 ⊠ Cbar_7) ≥ 68`, `α(C_7^3 ⊠ C_9) ≥ 130`
  - `α(C_5 ⊠ C_7^5) ≥ 658` (unweighted SA from random init, `sz=[121,130,144,113,150]`)
- **`2+6` (`C_7^2 × C_7^6`):**
  - `C_7^2 ⊠ Cbar_7` vs `d7_3686` slices (`c5=[375,726,375,387,714,375,734]`): **`11,449`** (unchanged after alternating `kgraph_alt_opt` Round 0 S-opt; Phase W cancelled after ~2 min at `11,449`).
  - `C_7^2 ⊠ Cbar_5` LP upper bound on `(s_2+s_4-s_3)` subject to `s_0+s_3 = s_1+s_3 = 10` is `8.375` (MILP timed out at 10s).
- **`3+5` (`C_7^3 × C_7^5`):**
  - **New `H = C_7` (`3+5`) catalyst seeded from `seed_d6_1109`:** init **`12,060`**, alternating `kgraph_alt_opt` reached **`12,119`** (`S=[6,8,8,7,19,13,6]`, `W=[19,40,327,8,359,8,348]`, `Δ = +1`).
  - `H = C_7` seeded from `d6_stage25_1118_cycle2`: reached `11,738` (`S=[31,31,1,1,1,1,1]`).
  - **`search_delta5_S` (6 cores, `60M` steps on `C_7^3 ⊠ Cbar_5` against `12143`'s `W=[26,341,8,359,8]`):** max exact score **`12,143`** (`max Δ(S) = 4`; **no `Δ ≥ 5` found**). Found 4 distinct `12,143` profiles: `[5,5,22,28,10]`, `[5,5,21,28,11]`, `[5,5,20,28,12]`, `[5,5,19,28,13]` (plus `[10,11,16,22,10]` at `Δ=4, score=12,117`).
  - **Balanced `S=[9,16,18,17,10]` (`best_S_K5_12511.txt`):** hits `12,111 + 4k` for valid `[k, 367-k, k, 367-k, k]` (`12,311` at `k=50`, `12,511` at `k=100`). Six `800k`-step `opt_W_for_S` runs reached `10,202` (`[24,281,20,290,20]`, `sum=635`) from random init, while warm starts `twin0` (`12,111`), `twin_sh` (`12,111`), and `w12143` (`12,017`) melted at `T0=25..40` and did not re-crystallize past `10,200`.
  - **`d8_direct_lns` (`721 KB` fiber-bitset, no `C_5` restriction):** tested on `12,143` (`T0=2.0`, `T0=0.8`) and `12,119` (`T0=1.5`) for ~90s with `0` improvements above `12,143`.
- **`4+4` (`C_7^4 × C_7^4`):**
  - `H = C_7` seeded from `seed_d5_367`: reached **`11,052`** (`S=[3,3,3,18,71,81,28]`).

---

## 3. Killed / Unsuccessful Attempts
- Unseeded `3+5 H=C_9`, `3+5 H=Cbar_9`, `3+5 H=Cbar_7`, and `4+4 H=C_5` collapsed to 1–2 colors under random initialization and were killed early.
- `W_k32 = [26,341,32,335,32]` (`12,325`) and `W_k8_sym = [0,367,0,8,359,8,367]` (`12,367`) in `delta_search` are **invalid** weight templates because adjacent cycle sums exceed `367`; discarded.
- No witness with `M ≥ 12,144` was produced. All compiled binaries were deleted before finishing.
