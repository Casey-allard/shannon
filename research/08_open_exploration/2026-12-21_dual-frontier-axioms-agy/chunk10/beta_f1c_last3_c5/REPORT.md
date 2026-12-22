# Team `Beta-F1c-Finish-Last3-C5` — Chunk 10 Report

**Targets (final 3 open `Z_2` quotients of $C_7^3 \boxtimes C_5$, $m = [9,9,24,9,24]$):**
1. **`c5 (1,-1,-1)`** (`n = 770` orbits) — **`PROVED` INFEASIBLE**
2. **`c5 (1,1,-1) sw=1`** (`n = 770` orbits) — **`PROVED` INFEASIBLE**
3. **`c5 (-1,-1,-1)`** (`n = 818` orbits) — **`PROVED` INFEASIBLE**

*(Plus independent exact cross-checks confirming the 3 previously closed quotients: `c5 (1,1,1) sw=0` [Chunk 7], `c5 (1,1,-1) sw=0` [Chunk 7], `c5 (1,1,1) sw=1` [Chunk 9] — **all `6 / 6` `Z_2` quotients of $C_7^3 \boxtimes C_5$ at $m = [9,9,24,9,24]$ are now 100% `PROVED` `INFEASIBLE`**.)*

**Deliverables:**
- [prove_all_c5_33is.cpp](prove_all_c5_33is.cpp) (`12.84 s` total on 8 threads, `-O3 -std=c++20 -pthread -Wall -Wextra`, **zero warnings**, compiled binary removed)
- [script.py](script.py) (`9.46 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**)
- [results.json](results.json) (strict RFC 8259 JSON, `allow_nan=False`)
- [k33_aut_orbits.json](k33_aut_orbits.json) (`1,016` canonical $\mathrm{Aut}(C_7^3)$-orbits of $33$-IS) & [k33_meta.json](k33_meta.json)
- [positive_controls.json](positive_controls.json) (`4 / 4` known Chunk 6 witnesses rediscovered)
- `receipts_<quotient>/classification_33is_receipt.json` (`223,393` zero-overflow receipts across all `6` quotients; **`84,092`** on the `3` target quotients; total folder size `~12 MB`)

---

## Executive Verdict: **`PROVED` (All 3 Final Quotients — and All `6 / 6` Overall — Closed with `0` Timeouts, `0` Feasible)**

**No independent set $I \subset C_7^3 \boxtimes C_5$ invariant under any of the 6 $Z_2$ involutions $\sigma(a,b,c,w) = (g(a,b,c), (1-w)\bmod 5)$ exists with fiber vector $m(I) = [9,9,24,9,24]$.**

- **`F1c` crossing check (`CLARABEL`, $D(C_5) = \operatorname{TH}(\overline{C_5})$):**
  $h_D([9,9,24,9,24]) = 34.70450851$, $\mathrm{lhs}(r_0) = 1.0027588$ at $r_0 = 0.3068575838$, $\max r_0 = 0.30657592$ (`th_gauge = 1.000000024`, `certified_in_D = true`).

---

## 1. Exact `33`-IS Classification Proof (`0.51 s` Across All 6 Quotients, Margin `3`!)

Instead of running thousands of `HiGHS` disjunction MILPs, we observed that every $Z_2$-invariant IS $I$ with $m = [9,9,24,9,24]$ has $K = S_2 \cup S_3$ a **`33`-IS of $C_7^3$** (`24 + 9 = 33 = \alpha(C_7^3)`).

### Exact Reduction Theorem (If-and-Only-If)
Mapping $K$ by $h \in \mathrm{Aut}(C_7^3)$ (`|\mathrm{Aut}(C_7^3)| = 16{,}464`) to its canonical orbit representative $K_0$ conjugates $g$ to some $g' = hgh^{-1}$ in the conjugacy class $\mathcal{C}(g) \le \mathrm{Aut}(C_7^3)$. Then $I' = (h \times \mathrm{id})(I)$ exists **if and only if**:
1. $S_3' \subseteq K_0 \cap g'(K_0)$ is a $g'$-invariant subset of size `9` containing no self-conflicting $g'$-orbit ($g'(v) \ne v$ and $v \sim_{C_7^3} g'(v)$).
2. Setting $S_2' = K_0 \setminus S_3'$ (`|S_2'| = 24`), the residual graph $H(S_2', g')$ on $\{v \in V(C_7^3) \setminus N[S_2'] : v \ne g'(v),\ v \not\sim g'(v)\}$ with edge $u - v \iff u \sim v \lor u = g'(v) \lor u \sim g'(v)$ contains a **`9`-independent set** $S_1'$.

*(All other fiber pairs $\{0,2\}, \{0,3\}, \{1,3\}, \{1,4\}, \{2,4\}$ are non-edges of $C_5$, and $S_4' = g'(S_2')$, $S_0' = g'(S_1')$ satisfy their adjacency constraints automatically by $g'$-invariance.)*

### Canonical `33`-IS Orbit Classification of $C_7^3$
- `C_7^2` self-test: **PASS** (`[1, 40, 636, 5188, 23460, 59592, 82408, 56552, 14895, 200]`, `|all_I10| = 980`, `|canon_I10| = 3`).
- Exhaustive `20`-profile $D_7$ enumeration (`11.60 s` on 8 threads): **`1,013` unique 17-orbit vectors** (100% match to Chunk 7; `total_is_enumerated = 4,562` vs Chunk 7's `4,568` due to tie-breaking among the `17` tied `D_7` profiles under `orient_profile_10`).
- Full $\mathrm{Aut}(C_7^3)$ deduplication (`0.53 s`): **`1,016` canonical orbits**, exact stabilizer distribution `{1: 1011, 2: 1, 3: 3, 6: 1}`, exact total **`16,672,544`** labeled `33`-IS in $C_7^3$. *(Three non-isomorphic pairs share identical 2-point 17-orbit vectors: `[92, 93]`, `[481, 483]`, `[784, 818]`.)*
- Independently verified in [script.py](script.py): all `1,016` sets have length `33`, `0` edges in $C_7^3$, and `1,013` unique 17-orbit vectors.

### Exact Results Across All `6` $Z_2$ Quotients (`m = [9,9,24,9,24]`)

| Quotient | Role | `\|C(g)\|` | Pairs `(K_0, g')` | `inter ≥ 9` | `s3_ok` | `R ≥ 9` (Saved) | `max R` | Exact `α(H)` Dist | `max α(H)` | `HiGHS` Audit | `FEAS` | C++ Time |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| **`c5_1m1m1`** (`n=770`) | Target | `147` | `149,352` | `2,634` | `4,404` | `4,404` | `37` | `{3:12, 4:3711, 5:676, 6:5}` | **`6`** (`< 9`) | `55 / 55` exact | **`0`** | `0.03 s` |
| **`c5_11m1_sw1`** (`n=770`) | Target | `294` | `298,704` | `6,888` | `19,786` | `19,740` | `35` | `{3:163, 4:17610, 5:1965, 6:2}` | **`6`** (`< 9`) | `52 / 52` exact | **`0`** | `0.09 s` |
| **`c5_m1m1m1`** (`n=818`) | Target | `343` | `348,488` | `29,972` | `60,101` | `59,948` | `42` | `{4:48915, 5:11005, 6:28}` | **`6`** (`< 9`) | `77 / 77` exact | **`0`** | `0.25 s` |
| `c5_111_sw0` | X-check | `1` | `1,016` | `0` | `0` | `0` | `0` | `{}` (`~bad_w1 = ∅`) | `0` | — | `0` | `0.00 s` |
| `c5_11m1_sw0` | X-check | `21` | `21,336` | `3,721` | `42,100` | `40,433` | `29` | all `< 9` | `< 9` | — | `0` | `0.04 s` |
| `c5_111_sw1` | X-check | `42` | `42,672` | `8,128` | `134,976` | `98,868` | `32` | all `< 9` | `< 9` | — | `0` | `0.10 s` |

- **Independent `HiGHS` MILP audit in [script.py](script.py):** Re-checked **100% of all `35` `α(H) = 6` extreme receipts** (`5 + 2 + 28`) plus top-25 largest `R` and 25 deterministic random receipts per target quotient (**`184` total**): `s3 ⊂ K_0`, `|s3| = 9`, `g'(s3) = s3`, no self-conflicts, exact `R_filt` equality, and **exact `HiGHS` `α(H)` match (`max = 6 < 9`)** on every single case.
- **Note on `|C(g)| = 294` for `c5_11m1_sw1`:** `(a,b) ↦ (b+d, a-d)` and `(a,b) ↦ (-b+d, -a-d)` are two conjugate families of size `7`, giving `3 × 2 × 7 × 7 = 294` (verified directly by enumerating all `hgh⁻¹` over `|\mathrm{Aut}(C_7^3)| = 16{,}464` in both C++ and Python).

### Positive Controls (`4 / 4` PASS — Known Chunk 6 Witnesses Rediscovered Automatically)

| Control | Rediscovered `\|I\|` | Verified `m` | `0`-Edge & `Z_2` Invariance | C++ Time |
|---|---:|---|:---:|---:|
| `m=[3,3,30,3,30]` on `c5_1m1m1` | `69` | `[3,3,30,3,30]` | PASS | `0.010 s` |
| `m=[2,2,31,2,31]` on `c5_1m1m1` | `68` | `[2,2,31,2,31]` | PASS | `0.003 s` |
| `m=[2,2,31,2,31]` on `c5_111_sw1` | `68` | `[2,2,31,2,31]` | PASS | `0.000 s` |
| `m=[1,1,32,1,32]` on `c5_11m1_sw0` | `67` | `[1,1,32,1,32]` | PASS | `0.000 s` |

---

## 2. Chunk 9 Winning Cut Families (`c5cube ≤ 2`, `c7k2 ≤ 3`, `c7c5 ≤ 7`) Audit on Final 3 Quotients

For completeness, [script.py](script.py) also built Chunk 9's exact cut families on all 3 target quotients and audited root LPs and `min_slack >= 0` against verified `0`-edge witnesses:

| Quotient | `n` | Rows (`base → v2`) | Extra Cuts (`2x7x7 / c5cube / c7k2 / c7c5`) | `LP max \|I\|` | Root LP `m=[9,9,24,9,24]` | `max fixed w=3` LP (`base → v2`) | Witness Audit (`min_slack`, tight rows) |
|---|---:|---:|---|---:|---:|---:|---|
| **`c5_1m1m1`** | `770` | `964 → 1,593` | `15 / 175 / 373 / 81` | `80.50 → 80.50` | `0 → 0` | `3.5 → 3.0` | `m=[3,3,30,3,30]`, `\|I\|=69`, `min_slack=0.0`, `903/1,593` tight |
| **`c5_11m1_sw1`** | `770` | `956 → 1,579` | `11 / 175 / 371 / 77` | `80.50 → 80.50` | `0 → 0` | `3.5 → 3.5` | `m=[0,0,33,0,33]`, `\|I\|=66`, `min_slack=0.0`, `868/1,579` tight |
| **`c5_m1m1m1`** | `818` | `967 → 1,583` | `12 / 172 / 369 / 75` | `80.50 → 80.50` | `0 → 0` | `1.0 → 1.0` | `m=[6,6,26,6,26]`, `\|I\|=70`, `min_slack=0.0`, `906/1,541` tight *(excl. `t_lb`)* |

The root LPs remain feasible (`status = 0`) without branching; the exact `33`-IS classification proof bypasses `I_10`–`I_9`–`I_8` MILP branching completely and closes all 3 quotients (and all `6 / 6` overall) in **`0.51 s`** with margin `3` (`max α(H) = 6 < 9`).
