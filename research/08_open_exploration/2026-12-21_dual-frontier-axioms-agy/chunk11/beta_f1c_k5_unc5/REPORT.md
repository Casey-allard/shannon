# Team `Beta-F1c-K5-Or-Unconstrained-C5` — Chunk 11 Report

**Reference parameters (`CLARABEL`, shrunk `F1c` polar):**
- `VARTHETA_C7 = 3.3176672074`, `THETA_LB_C23 = 3.2588407547`, `r_0 = 0.3068575838`, `1/r_0 = 3.2588407547`
- `r_0^-3 = 34.609029` (for $C_7^3 \boxtimes C_5$), `r_0^-4 = 112.785315` (for $C_7^4 \boxtimes \overline{C_7}$)
- `D(C_5) = TH(Cbar_5)`, `D(Cbar_7) = TH(C_7) ∩ {y ≥ 0 : 1_7^T y ≤ 1/r_0}`

**Deliverables (strictly inside `chunk11/beta_f1c_k5_unc5/`, zero compiled binaries, zero `__pycache__`):**
- [script.py](script.py) (`11.28 s`, Python 3.15 `-B -W error`, `rc = 0`, zero warnings)
- [results.json](results.json) (strict RFC 8259 JSON, `161,252` bytes, `allow_nan=False`, full witness vertex lists, full IEEE-754 `y*` dual vectors, and all `CLARABEL` certification residuals)
- C++ sources (all binaries removed): [unconstrained_c5_33is.cpp](unconstrained_c5_33is.cpp), [c5_swap_exact.cpp](c5_swap_exact.cpp), [c5_ystar_and_pc.cpp](c5_ystar_and_pc.cpp), [k5_cb7_hunt.cpp](k5_cb7_hunt.cpp), [k5_cb7_z72_and_ystar.cpp](k5_cb7_z72_and_ystar.cpp), [k5_cb7_perturb_and_z2.cpp](k5_cb7_perturb_and_z2.cpp)
- Raw C++ JSON receipts (all strict RFC 8259): `c5_unconstrained_results.json`, `c5_swap_exact_results.json`, `c5_ystar_results.json`, `k5_cb7_results.json`, `k5_cb7_z72_ystar_results.json`, `k5_cb7_perturb_z2_results.json`

---

## Executive Summary

| Goal | Target | Verdict | Headline Result |
|---|---|---|---|
| **A** | Unconstrained (ZERO `Z_2`) $C_7^3 \boxtimes C_5$, $m=[9,9,24,9,24]$ + broad SA/LS | **`OPEN_NO_WITNESS_FOUND`** | Proved exact structural theorem (disjointness + bipartite PMs, `4/4` Chunk 6 PCs `PASS`) & exact `33`-IS rigidity across all `1,016` orbits; best unconstrained witnesses: **`\|I\| = 73`** (`h_D = 33.003742`) and **`h_D = 33.348632`** (`[2,2,31,2,31]`, `max_r0 = 0.310676`; Chunk 6 ref `[3,3,30,3,30]` has `h_D = 33.527625 < 34.609029`). **No `F1c` kill witness found.** |
| **B** | First `k = 5` probe: $C_7^4 \boxtimes \overline{C_7}$ (`16,807` verts) | **`Z_7^2` `100%` `PROVED` CLOSED**; overall probe below threshold | **100% of ALL `Z_7^2`-translation-invariant ISs** (Case 1 `105` valid profiles + Case 2 `2,744` canonical RREF quotients, `1,650` conflict-free, `5/5` `HiGHS` audited) have **`\|I\| ≤ 196`** and **`h_D(m) ≤ 98.0 < 112.785315`**. All `35` `Z_7` classes hit max `q = 33` (`\|I\| = 231`, `17` lifts 0-edge verified). `6` canonical `Z_2` quotients, `231`-perturbation climb, and `y*`-guided full-graph LS hit max **`\|I\| = 231`**, max **`h_D = 108.000005`** (`lhs = 0.957572`, `max_r0 = 0.310202`). **No `F1c` kill witness found.** |

---

## 1. Goal A — Unconstrained $C_7^3 \boxtimes C_5$ (`1,715` Vertices)

### Target `F1c` Threshold (`CLARABEL`, $D(C_5) = \operatorname{TH}(\overline{C_5})$)
- **`m = [9,9,24,9,24]`:** `h_D = 34.70450851`, `lhs_at_r0 = 1.00275880`, `max_r0 = 0.30657592`, `th_gauge = 1.000000024`.
- **Exact optimal dual `y*`:** `[0.329363, 0.329363, 0.496173, 0.551074, 0.496173]` — note **`F_3` carries the highest weight (`0.5511`), above `F_2, F_4` (`0.4962`) and `F_0, F_1` (`0.3294`)**!

### Exact Unconstrained Structural Theorem (Zero `Z_2` Assumption)
For **any** independent set $I \subset C_7^3 \boxtimes C_5$ with fiber profile $m = [a, a, 33-a, a, 33-a]$:
1. $K_{12} = F_1 \sqcup F_2$, $K_{23} = F_2 \sqcup F_3$, $K_{34} = F_3 \sqcup F_4$, $K_{40} = F_4 \sqcup F_0$ are all `33`-ISs of $C_7^3$, and $F_0 \sqcup F_1$ is a `2a`-IS, with $F_0 \subseteq R(F_1)$ and $F_4 \subseteq R(F_3)$.
2. **All 9 pairwise intersections among $\{F_0,\dots,F_4\}$ except $F_2 \cap F_4$ are EMPTY** (e.g. $F_4 \sqcup F_0 \sqcup (F_1 \cap F_3)$ is a $C_7^3$-IS of size $33 + |F_1 \cap F_3| \le 33 \implies F_1 \cap F_3 = \emptyset$; similarly $F_0 \cap F_3 = F_1 \cap F_4 = F_0 \cap F_2 = \emptyset$), and $F_0 \sqcup F_1 \sqcup (F_2 \cap F_4)$ gives **$|F_2 \cap F_4| \le 33 - 2a$** (at $a=9$: $|F_2 \cap F_4| \le 15$).
3. Since $\alpha(R(F_2)) = \alpha(R(F_4)) = a$, Kőnig's theorem forces **exact bipartite perfect matchings** $F_1 \leftrightarrow F_3$ and $F_0 \leftrightarrow F_3$ in $C_7^3$.
4. **Verification:** All `4 / 4` Chunk 6 `a + b = 33` witnesses pass every assertion in [script.py](script.py) (`F0⊆R1`, `F4⊆R3`, `all_non_24_disjoint`, `|F2∩F4| ≤ 33-2a`, `PM(1,3)`, `PM(0,3)`).

### Exact `33`-IS Rigidity Across All `1,016` Canonical $\mathrm{Aut}(C_7^3)$-Orbits
- External 1-private neighbors (1-swaps): **`min = 0, max = 9, avg = 4.6152`**, `1,014 / 1,016` orbits have ≥ 1 (`{0:2, 1:1, 2:22, 3:67, 4:403, 5:344, 6:142, 7:25, 8:6, 9:4}`).
- Connected 2-swaps: `5,544` total (`avg = 5.4567`, `1,012 / 1,016` orbits).
- External `deg_to_K` distribution: `{1: 4689, 2: 117399, 3: 144577, 4: 43385, 5: 4506, 6: 388, 7: 16}` (`d8 = d9 = 0`).

### Best Unconstrained $C_7^3 \boxtimes C_5$ Witnesses (`15` Unique Profiles, All Verified `0` Edges + `CLARABEL` Certified)

| Source | Run | `\|I\|` | Fiber Profile `m` | `h_D(m)` | `lhs_at_r0` | `max_r0` | `th_gauge` |
|---|---|---:|---|---:|---:|---:|---:|
| `plateau_ls` | `skew_0p70_1p0` | `68` | `[2,2,31,2,31]` | `33.348632` | `0.963582` | `0.310676` | `1.000000015` |
| `ystar_ls` | `ystar_boost_f24` | `68` | `[3,3,29,3,30]` | `33.171198` | `0.958455` | `0.311229` | `0.999999998` |
| `ystar_ls` | `ystar_101023` | `70` | `[6,6,26,6,26]` | `33.091774` | `0.956160` | `0.311477` | `0.999999999` |
| `plateau_ls` | `skew_0p90_1p0` | `71` | `[9,7,24,8,23]` | `33.036023` | `0.954549` | `0.311653` | `1.000000020` |
| `plateau_ls` | `asym_1_2_2_1_1` | `72` | `[12,14,19,9,18]` | `33.031532` | `0.954419` | `0.311667` | `1.000000013` |
| `ystar_ls` | `ystar_boost_15` | `73` | `[19,12,18,12,12]` | `33.003742` | `0.953617` | `0.311754` | `0.999999995` |
| `plateau_ls` | `uniform_max_size` | `73` | `[15,14,15,14,15]` | `32.660497` | `0.943699` | `0.312842` | `0.999999999` |
| `ystar_ls` | `ystar_6627627` | `72` | `[10,10,21,10,21]` | `32.951333` | `0.952102` | `0.311919` | `1.000000007` |

*(Unconstrained naive penalty SA only reached `\|I\| = 62`; switching to 1/2/3-drop pure-IS plateau LS immediately recovered `\|I\| = 73`. Note that in `c5_ystar_and_pc.cpp`, our initial `check_complete_c5` test wrongly imposed $F_0 \subseteq R(F_1 \cup F_3)$ instead of $F_0 \subseteq R(F_1)$ — caught immediately by the Chunk 6 `m=[3,3,30,3,30]` positive control — so unconstrained `[9,9,24,9,24]` stays **honestly `OPEN_NO_WITNESS_FOUND`** with no unconditional proof yet.)*

---

## 2. Goal B — First `k = 5` Probe: $C_7^4 \boxtimes \overline{C_7}$ (`16,807` Vertices)

### Exact `F1c` Crossing Thresholds in $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^\top y \le 1/r_0\}$

| Profile | `sum` | `m` | `h_D(m)` | `lhs_at_r0` | `max_r0` | Beats `F1c`? |
|---|---:|---|---:|---:|---:|:---:|
| `bal_240` | `240` | `[35,35,34,34,34,34,34]` | `111.800586` | `0.991269` | `0.307753` | no |
| `bal_242` | `242` | `[35,35,35,35,34,34,34]` | `112.799786` | `1.000128` | `0.306845` | **YES** |
| `bal_243` | `243` | `[35,35,35,35,35,34,34]` | `113.363012` | `1.005122` | `0.306350` | **YES** |
| `bal_245` | `245` | `[35,35,35,35,35,35,35]` | `114.059426` | `1.011297` | `0.305711` | **YES** |
| `skew_18_72` | `234` | `[18,18,18,18,18,72,72]` | `112.659134` | `0.998881` | `0.306956` | no |
| **`skew_20_68`** | **`236`** | **`[20,20,20,20,20,68,68]`** | **`113.176815`** | **`1.003471`** | **`0.306547`** | **YES** |
| `skew_24_60` | `240` | `[24,24,24,24,24,60,60]` | `114.212180` | `1.012651` | `0.305696` | **YES** |
| `skew_30_48` | `246` | `[30,30,30,30,30,48,48]` | `115.765223` | `1.026421` | `0.304332` | **YES** |

**Key discovery:** Skewed `m = [20,20,20,20,20,68,68]` crosses `F1c` at **only `|I| = 236`** (just `+5` above the trivial product `231 = 33 × 7`!), with exact optimal dual `y* = [0.4034, 0.5323, 0.3875, 0.5323, 0.4034, 0.5000, 0.5000]`.

### `PROVED`: 100% of ALL $Z_7^2$-Translation-Invariant ISs Have $|I| \le 196$ and $h_D(m) \le 98.0 < 112.785315$
Every 2D subspace $P \subset \mathbb{F}_7^5$ falls into one of two cases:
- **Case 1 ($P \subset \mathbb{F}_7^4 \times \{0\}$):** Every fiber size $m_w \in 49\mathbb{Z}_{\ge 0}$, and every $K_3$ triple in $\overline{C_7}$ satisfies $m_i + m_j + m_k \le \alpha(C_7^4) \le 115 \implies m_i + m_j + m_k \le 98$. Exhaustive check of all **`105`** valid nonzero $\{0,49,98\}^7$ profiles yields **`max sum = 196`** and **`max h_D = 98.000004`** (`lhs = 0.868907`, `CLARABEL` certified across all cyclic orbits with `sum ≥ 147`).
- **Case 2 ($P \not\subset \mathbb{F}_7^4 \times \{0\}$):** Canonical RREF basis $\{(a, 0), (b, 1)\}$ with $a \in \mathbb{P}^3(\mathbb{F}_7)$ mapped under $\mathrm{Aut}(C_7^4) = S_4 \ltimes \mathbb{Z}_2^4$ to the **`8`** conflict-free orbits (`(0,0,1,2), (0,1,1,2), (0,1,1,3), (0,1,2,3), (1,1,1,2), (1,1,1,3), (1,1,2,2), (1,1,2,3)`) and $b[\mathrm{pivot}(a)] = 0$ (`343` choices each → **`2,744` quotients total**, `100%` exhaustive).
  - Conflict-free quotients: **`1,650 / 2,744`** (`343`-vertex Cayley graphs).
  - **Exact $\alpha$ distribution (branch-and-bound in C++):** `{2: 56, 3: 590, 4: 1004}`, **`max exact α = 4` (`|I| = 196`, `m = [28]*7`, `h_D = 91.247541`, `lhs = 0.809037`, `max_r0 = 0.329317`)**, **`0` hits `≥ 5`**.
  - **Independent `HiGHS` MILP audit:** **`5 / 5`** Case-2 quotients matched **`exact alpha = 4`** identically; top-5 lifted witnesses (`196` verts each) verified `0` edges in Python.

### Exhaustive `35`-Class $Z_7$ Scan, `231`-Perturbation, `6` $Z_2$ Quotients & Full `y*`-Guided LS
- **All `35` $Z_7$ Cayley classes** (`2,401` verts each, `s_0 ≤ s_1 ≤ s_2 ≤ s_3 ∈ {0,1,2,3}`): `27` conflict-free, `max q = 33` (`|I| = 231`, `17` lifts verified `0` edges and `m = [33]*7`). Notice `α(C_7 ⊠ Cbar_7) = 7` gives the trivial product `33 × 7 = 231`!
- **`231`-perturbation climb (`64` restarts, `10` `K_33` orbits):** stayed at `|I| = 231`.
- **`6` canonical $Z_2$ quotients (`w ↦ 4 - w`, `6,174..8,202` orbits) + `y*`-guided full-graph LS (`21` unique verified profiles):**

| Source | Run | `\|I\|` | Fiber Profile `m` | `h_D(m)` | `lhs_at_r0` | `max_r0` | `th_gauge` |
|---|---|---:|---|---:|---:|---:|---:|
| `ystar_full` | `ystar_5fib` | `216` | `[34,36,39,34,35,18,20]` | `108.000005` | `0.957572` | `0.310202` | `1.000000069` |
| `ystar_full` | `ystar_20_68` | `216` | `[2,2,0,2,2,104,104]` | `108.000001` | `0.957571` | `0.310202` | `0.999999996` |
| `full_hunt` | `skew_0p5_1p0` | `216` | `[0,0,0,0,0,108,108]` | `108.000000` | `0.957571` | `0.310202` | `0.999999996` |
| `z7_s0001_lift` | `s=(0,0,0,1)` | **`231`** | `[33,33,33,33,33,33,33]` | `107.541745` | `0.953508` | `0.311766` | `0.982268726` |
| `z2_cb7_11m1m1` | `unif` | `228` | `[33,33,30,33,33,33,33]` | `106.723176` | `0.946251` | `0.312363` | `0.999999998` |
| `z2_cb7_11m1m1` | `y2068` | `226` | `[32,32,28,32,32,35,35]` | `106.181780` | `0.941450` | `0.312745` | `0.999999980` |
| `z2_cb7_1m1m1m1` | `unif` | `227` | `[33,33,31,33,33,32,32]` | `106.002052` | `0.939857` | `0.313146` | `0.999999998` |

*(Note: `h_D = 108.000005` on `ystar_5fib` is the exact $K_3$-clique bound $34 + 39 + 35 = 108$ within `CLARABEL` `1e-8` tolerance. `cb7_111m1` rediscovered `|I| = 231, m = [33]*7` from scratch without seeding.)*
