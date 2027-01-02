# Move 143 — `Q5a` All-Field $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*3}) \ge 10$ Proof (`n = 4` Probe) & `Q2` $d = 6$ `S_401`-Lift / Lovász-Homotopy Audit

**Date:** 2027-01-01  
**Status:** closed (both tracks `PASS`, single-threaded `-W error`, zero warnings, `0%` `wick` CPU)  
**Certified $\Theta(C_7)$ corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`

---

## Executive Summary

1. **Track 1 (`Q5a`, `18.10s`, `PASS`) — Theorem 143.1 unconditionally closes the `n = 3` kill-test over every field:**
   - The subset $H_n := \{0,1\}^{n-1} \times \mathbb{Z}_7 \subset \mathbb{Z}_7^n$ induces an exact lexicographic blow-up $\overline{C_7}[\overline{K_{2^{n-1}}}]$ inside $\overline{C_7}^{*n}$.
   - Combined with $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$ over every field and division ring (`Stage 34 Thm 34-T2.2` / `StructuralBounds.lean`), this proves:
     $$\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \;\ge\; \left\lceil 2^{n-1} \cdot \frac{7}{3} \right\rceil \qquad \forall\,\mathbb{F},\;\forall\,n \ge 1.$$
   - At **`n = 3`**, this gives **`10 > 9.39281 = \bar{\vartheta}_7^3`** — unconditionally ruling out `r6_branchB.md` §5's `n = 3` kill-test (`minrk <= 9`) over **every** field (including $\mathbb{F}_2, \mathbb{F}_{16}, \mathbb{R}, \mathbb{C}$).
   - At **`n = 4`**, this gives **`19 < 19.81805 = \bar{\vartheta}_7^4`**, making **$n = 4$ (`r = 19`)** the exact first dimension where `minrk < \bar{\vartheta}_7^n` is even arithmetically possible.
   - Calibration passed: `n = 2` pullback coloring from $C_7 \to C_5$ yields exact `minrk = 5` across $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$.
   - Structured circulant probes found `0` hits at `n = 3` (`k = 10..12`: `0/3,600` over $\mathbb{C}/\mathbb{F}_{29}$, `0/2,500` over $\mathbb{F}_2$) and `0` hits at `n = 4` (`r = 19`: `0/800` over $\mathbb{C}/\mathbb{F}_{29}$, `0/1,500` over $\mathbb{F}_2$). *(Note: non-circulant constructions at $n = 4$, `r = 19`, remain untested — just as at $n = 2$, where circulant rank is `> 5` while non-circulant rank is `5`.)*

2. **Track 2 (`Q2 / Path 1`, `20.67s`, `PASS`) — Exact `HiGHS` lifts prove `S_401..S_500 ⊠ C_7` all lock at `1,101`:**
   - **Part 2A (`HiGHS`, `threads=1`):** Extending `I_367` to soft-edge 5D cores `S_401` (`V_free = 0.09020, 124` edges), `S_450` (`391` edges), and `S_500` (`641` edges) **all return exact proven `Optimal` `alpha(S_M ⊠ C_7) = 1,101 == 3 * 367`!** Adding `133` minimum-$V_{\mathrm{free}}$ vertices to `I_367` yields **zero** gain from 6th-coordinate shifts. This cleanly refutes the naive Move 142 `S_401`-lift hypothesis.
   - **Part 2B (C99 single-threaded Lovász-homotopy on full $C_7^{\boxtimes 6}$, `N = 117,649`):** Across 7 runs (`M_target in {1150, 1180, 1200, 1220}`, balanced `gamma in {0.0, 0.01, 0.02, 0.05}`, seeds `RANDOM`, `S_lift_1101`, `I_33 × I_33`), homotopy stalled at `385–457` residual edges, pruning to `764–778` and polishing to `982–1,001`. Notably, `RANDOM_M1150_g0.00` (`gamma = 0.0`) **spontaneously polarized** from uniform random to `max_slice_span = 299` before pruning (`112` after polish).
   - **Part 2C (`HiGHS` `2^6`-clique cavity-MILP polish):** `S_lift_1101` (`V_6 = 0.21118`, `max_span = 24`) stayed locked at `1,101` across `18/18` solved cavities (`0` improvements). `beat_1120 = False`, `beat_ocean_1198 = False`.

---

## 1. Track 1 — `Q5a` Exact Results

Script: [`check_track1_q5a_cbar7_or_minrank.py`](checks/check_track1_q5a_cbar7_or_minrank.py) · Data: [`track1_results.json`](data/track1_results.json)

### 1.1 Theorem 143.1 — Induced Lexicographic Blow-Up Bound (`[Proved + Exact Pair-Verified]`)

For every $n \ge 1$, let $H_n := \{0,1\}^{n-1} \times \mathbb{Z}_7 \subset \mathbb{Z}_7^n$ ($|H_n| = 7 \cdot 2^{n-1}$). For any two distinct vertices $(a, c), (b, c') \in H_n$, we have $a_j - b_j \in \{-1, 0, 1\}$ for every $j \le n - 1$, so $(a, c)$ and $(b, c')$ are adjacent in $\overline{C_7}^{*n}$ iff $\min(|c - c'|, 7 - |c - c'|) \ge 2$ — independently of $a, b$. Hence $\overline{C_7}^{*n}[H_n] \cong \overline{C_7}[\overline{K_{2^{n-1}}}]$ (lexicographic blow-up, **not** strong product $\overline{C_7} \boxtimes \overline{K_{2^{n-1}}}$). Since $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$ over every field $\mathbb{F}$ and division ring $D$ (`Stage 34 Thm 34-T2.2`), $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \ge \lceil 2^{n-1} \cdot 7/3 \rceil$.

| $n$ | $b = 2^{n-1}$ | $|H_n|$ | Pairs Verified | Exact LB | Integer LB | $\bar{\vartheta}_7^n$ | Sub-$\bar{\vartheta}_7^n$ Possible? |
| ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: |
| `1` | `1` | `7` | `21` | `7/3` | `3` | `2.10992` | **NO** |
| `2` | `2` | `14` | `91` | `14/3` | `5` | `4.45175` | **NO** |
| **`3`** | **`4`** | **`28`** | **`378`** | **`28/3`** | **`10`** | **`9.39281`** | **NO (closes `r6` `n=3`!)** |
| **`4`** | **`8`** | **`56`** | **`1,540`** | **`56/3`** | **`19`** | **`19.81805`** | **YES (`r = 19` live)** |

*(Cross-checks verified: 2-factor blow-up `{0,1}^2 × Z_7^2` (`196`v) confirms `4·(14/3) = 56/3 → 19`; $C_5^{*3}$ calibration `{0,1}^2 × Z_5` (`20`v) recovers `ceil(4·5/2) = 10` matching `Thm 16-3A.1`.)*

### 1.2 Calibration (`n = 2`) & Structured Probes (`n = 3, 4`)

- **`n = 2` exact calibration:** Pullback along $\varphi: C_7 \to C_5$ (`0,1,2,3,4,3,4`) gives a 5-coloring (`[10, 10, 10, 10, 9]`) whose Gram matrix $U U^\top$ has exact rank `5` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$, with `0` edge violations.
- **`n = 3` probe:** $\chi(C_7^{\boxtimes 3}) \in [11, 15]$ (`I_33` translate set cover hit `15` at `15s` time limit). Circulant probes: `0/3,600` hits over $\mathbb{C}/\mathbb{F}_{29}$ (`k = 10, 11, 12`; note `0` $B_3$-symmetric orbit unions hit sizes `10..12` because nontrivial orbits have size $\ge 6$, giving sums `1, 7, 13, ...`), and `0/2,500` hits over $\mathbb{F}_2$ (`1` trivial + `3` $\mathbb{F}_8$ orbits = `10`).
- **`n = 4` probe (`r = 19 < 19.81805`):** $\chi(C_7^{\boxtimes 4}) \in [23, 25]$ (`5 × 5` pullback). Circulant probes: `0/800` hits over $\mathbb{C}/\mathbb{F}_{29}$ (`400` 3-line unions + `400` random 19-sets) and `0/1,500` hits over $\mathbb{F}_2$ (`1` trivial + `6` $\mathbb{F}_8$ orbits = `19`).

---

## 2. Track 2 — `Q2 / Path 1` Exact `S_M`-Lifts & Lovász-Homotopy Audit

Scripts: [`check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py`](checks/check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py), [`d6_lovasz_homotopy.c`](checks/d6_lovasz_homotopy.c) · Data: [`track2_results.json`](data/track2_results.json)

### 2.1 Part 2A — Exact `HiGHS` 6th-Coordinate Lifts (`S_M ⊠ C_7`)

| 5D Core | $V_{\mathrm{free}}$ | Internal Edges | Exact $\alpha(S_M \boxtimes C_7)$ | `HiGHS` Status | Time |
| :--- | ---: | ---: | ---: | :---: | ---: |
| `S_367` (`I_367`) | `0.09521` | `0` | **`1,101`** | `Optimal` | `0.20s` |
| **`S_401`** | **`0.09020`** | **`124`** | **`1,101`** | **`Optimal`** | **`0.20s`** |
| `S_450` | `0.11873` | `391` | **`1,101`** | `Optimal` | `0.33s` |
| `S_500` | `0.12775` | `641` | **`1,101`** | `Optimal` | `0.65s` |
| `S_600` | `0.10116` | `1,173` | `1,086` | `Time limit` | `12.16s` |

### 2.2 Part 2B — C99 Single-Threaded Lovász-Homotopy on Full $C_7^{\boxtimes 6}$ (`N = 117,649`)

| Run Label | `M_tgt` | `gamma` | `edges_pre` | `span_pre` | Pruned | Polished | `span_final` | Time |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `RANDOM_M1180_g0.02` | `1,180` | `0.02` | `428` | `15` | `764` | `983` | `52` | `1.02s` |
| `RANDOM_M1200_g0.02` | `1,200` | `0.02` | `430` | `12` | `778` | `993` | `46` | `0.61s` |
| `RANDOM_M1200_g0.05` | `1,200` | `0.05` | `452` | `7` | `771` | `986` | `53` | `0.63s` |
| `RANDOM_M1220_g0.02` | `1,220` | `0.02` | `457` | `18` | `771` | `990` | `54` | `0.73s` |
| `RANDOM_M1150_g0.00` | `1,150` | `0.00` | `385` | **`299`** | `771` | `982` | `112` | `0.61s` |
| `Slift_M1200_g0.01` | `1,200` | `0.01` | `443` | `21` | `777` | `983` | `41` | `0.62s` |
| `I33x33_M1200_g0.01` | `1,200` | `0.01` | `444` | `22` | `774` | **`1,001`** | `30` | `0.59s` |

### 2.3 Part 2C — `HiGHS` Cavity Polish & Move-142 6D FFT Gap-Anatomy Comparison

| Witness | `M` | `V_6` | `Within I^c` | `R^2_mult` | `E_I` | `neg_frac` | `wt/d` | `n_2 >= 1` | `N_eff_frac` | `max_span` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `S_lift_1101` (pol `18/18`) | `1,101` | `0.21118` | `96.4%` | `0.092` | `1.839` | `1.9%` | `0.720` | `87.7%` | `0.111` | `24` |
| `d6_M1120` | `1,120` | `0.19064` | `96.4%` | `0.065` | `1.804` | `11.3%` | `0.740` | `88.0%` | `0.121` | `129` |

---

## What Changed & Next Concrete Moves

1. **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`.
2. **`Q5a` sharpened exactly to `n = 4` (`r = 19`):** `n = 3` (`minrk <= 9`) is now **dead over every field** (`Thm 143.1`). The sole remaining live finite `Crack 2A` target is **non-circulant** `minrk_{\mathbb{C}}(\overline{C_7}^{*4}) = 19` vs. `minrk_{\mathbb{F}_2} = 19` (note: circulant tests are overdetermined, as at $n = 2$).
3. **`Q2` (`S_401`-lift) cleanly closed:** Lifting `S_401..S_500` by 6th-coordinate shifts returns `Optimal = 1,101` identically, and fast `~0.6s` fixed-cardinality Lovász-homotopy runs stall at `385–457` residual edges (`982–1,001` polished). Notably, `gamma = 0` spontaneously develops extreme slice polarization (`span = 299`). Reaching `>= 1,198` on $d = 6$ (if possible) requires **global algebraic/non-product seeds** or **much deeper collective 6D search** (e.g., `wick` multi-core when `r4` releases CPU), not `S_401` lifts or short fixed-cardinality homotopy.
