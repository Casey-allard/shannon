# Stage 13 — Expert E4 Round 2 Vertical Chain Position Paper (`pos2_e4.md`)

**Author:** Expert E4 (`@keller`, Vertical Chain 2 `LB` — `Bridges B5/B6` with `@highd`, `@alpoge`, `@symplectic`)  
**Scope & Compliance:** Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `<10s` read-only Python/OR-Tools checks with `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e4.md` / `pos2_e4.md`). Anchored strictly to `#211`, `#215`, and Alpöge's Vertical Chain 2 (`LB`).

---

## 1. Solved Toy Calibration (`d=6, 7`) -> Lifting Obstructions -> `G28`/`G310` Scaling

### 1.1 Exact Toy Audit: Rigid Uncondensed vs. `{0,1}`-Shifted & $\pi$-Orthomorphic Co-Packing (`#215`)

Starting from Stage 12's solved non-`baseR5` crystals on `d=6` (`1,092`, `1,078`) and `d=7` (`3,479`, `3,430`):

| Witness | $d$ | $M$ | `maxF/M` (`top_idx`) | `effMult` | `1D+2D_Lov` | `priv1` (`nbr==1`) / `unique_anchors` | `b_need_C2` (`% of M`) |
|---|---:|---:|---|---:|---:|---:|---:|
| [`decoded_coset_d6_k1_M1092.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.txt) | 6 | 1,092 | `0.6944` `(0,0,3,0,6,6)` | `4.3160` | `4.50%` | `98 / 98` (`8.97%`) | `492.2` (`45.07%`) |
| [`decoded_coset_d6_k2_M1078.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k2_M1078.txt) | 6 | 1,078 | `0.8289` `(1,0,0,6,6,3)` | `4.2757` | `0.00%` | **`0 / 0`** (`0.00%`) | `522.1` (`48.43%`) |
| [`decoded_coset_d7_k2_M3479.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3479.txt) | 7 | 3,479 | `0.8412` `(1,3,1,0,0,1,0)` | `4.3171` | `0.01%` | `343 / 343` (`9.86%`) | `1,770.0` (`50.88%`) |
| [`decoded_coset_d7_k2_M3430.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3430.txt) | 7 | 3,430 | `0.6718` `(1,3,0,0,0,0,0)` | `3.9996` | `6.17%` | `735 / 637` (`21.43%`) | `1,863.2` (`54.32%`) |

Testing `@keller`/`@alpoge`/`@highd` shifts (`bin01`, multi-element `{0,1}` masks `S ⊂ F_7`, `step024`, and `pi_ortho = (0,3,6,1,5,4,2)`) on toy `d=6, 7` establishes **four sharp negative/structural laws**:

1. **`k=2` vs. `k=3` `1D+2D` Leakage Law:** On `k=2` (`B6`, `L7`), any single-axis nonlinear shift breaks `2D` flatness (`max1D = 0.0`, `max2D >= 0.2786` for `bin01` and `>= 0.5345` for `pi_ortho` on `B6`; on `L7`, repeated columns `(2,3)` already give base `max2D = 1.0`, reduced to `0.3780` by `pi_ortho` and `0.9528` by `bin01`). By contrast, on **`G310` (`k=3`)**, a `2D` projection `(ax, j2)` retains a full free coordinate iff $\det([G_{:,ax}, G_{:,j_2}, \alpha]) \not\equiv 0 \pmod 7$ for all $j_2 \ne ax$: this yields **`21, 21, 21, 14` exact `0-1D & 0-2D` valid $\mathbb{P}^2(\mathbb{F}_7)$ alphas** on `ax in {0, 5, 1, 8}` for both `bin01` and `pi_ortho` (and simultaneous `(0,5)` `bin01` stays independent!).
2. **Why `0`-Edge Co-Packing & Peak-Melting Lose to Uncondensed Rigid Cosets on `d=6, 7`:**
   - **Damping-vs.-Degree Dilemma:** On `L7`, all `128` subsets `S ⊂ F_7` (`|S|=1..6`) preserve `bin_S` independence, and **all** `|S|=1..6` give the exact same `rig vs S` degree (`16.52%` on `ax=2`, `16.35%` on `ax=5`, `+31%..+32%` over `rig-rig = 12.48%`). Yet any `{0,1}` shift damps `F(k_top)` by $|7 - |S| + |S|\omega|/7 \ge \cos(\pi/7) = 0.9010$ ($\le 9.9\%$ damping; `|S|=1` gives `0.9528`, only `4.72%`!). Meanwhile `pi_ortho` zeroes `F(k_top)` (`0.0000`) *only* when `k_top[ax] != 0`, which widens `rig-pi` to `57.43%` (`B6`) / `27.11%` (`L7`, `pi_ax3 vs pi_ax4 = 52.77%`) and leaves **`0` compatible sites** against non-peak anchors (`M1078`'s `10` at `{0,2}` or `M3479`'s `30` at `{2,4}`).
   - **Toy CP-SAT & Anti-Condense LNS Outcomes:**
     - `d=6 k=2` anchor-10 CP-SAT (`maxF/M <= 0.72` cap on `k_top6`): `22` (`0` shifted, `0.8289`) drops to `20` (`0.7741` rig-only / `0.8117` rig+`bin01`, `[7,0,3,0,0]`). Full-`2401` 1-swap ILS (`cap=0.72`) hits `19` (`rig`, `0.6551`), `20` (`rig+bin01`, `[20,0,...]`, `0.7137`), `20` (`rig+bin01+step024`, `[19,0,1,...]`, `0.6942`) — trailing rigid uncondensed `21` (`1,029`).
     - `d=7 L7` anchor-30 CP-SAT: unconstrained `71` (`0` shifted, `0.8363`); enforcing `k_top7 <= 0.72` yields **`68` (`3,332` pts) with `flavs=[38,0,0,0,0]` (`0` shifted cosets chosen)** while a secondary mode hits `0.7513`. In `{1,2,3}`-slice of `w_3` `(1,4,2,0,0,0,0)` (`7,203` cosets) and full `16,807`, fast greedy gets `41 > 36` (`rig` vs `rig+bin01`/`pi`) and `44 > 41 > 38` respectively, corroborating `#216` & `#217`.
     - **Hyperplane Condensation Floor:** For *any* rigid support inside 3 consecutive residues `{1,2,3}` of $k \in L^\perp$, $\operatorname{Re}(\omega^{-2}\widehat{\sigma}(k))/M \ge \cos(2\pi/7) = 0.6235$ (`(1/3,1/3,1/3)` gives `|1+\omega+\omega^2|/3 = 0.7490 > 0.72`), explaining why Stage 12 rigid `{1,2,3}`-slice packings inherently condense unless damped across `4+` residues or `pi_ortho` on $k_{ax}\ne 0$.
   - `d=6 k=1` (`1,092 = 156 * 7`, `v=[5,3,3,3,1,1]`, natively `maxF/M=0.6944`): line-shifts widen `16,807`-line degree `729 (4.34%) -> 972 (5.78% rig-bin) -> 1,215 (7.23% bin-bin) -> 1,701 (10.12% rig-pi)`.

### 1.2 Mackey `d=8` Rational Slides (`circ7m 2`) & `7`-pt Sub-Line Collisions vs. `H-C1`

- **Mackey Half-Shift Kill (`G28`, `d=8`):** By [`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean) (`continuous_torus7_packing_le_indepNum`, `circ7m_adj`), any rational cube packing in $\mathbb{T}_7^d$ projects to $\le \alpha(C_7^d)$. Testing `{0, 0.5}` Mackey slides on `G28` (`ax=0, alpha=(1,1)`) preserves $\min d_\infty = 2.500 \ge 2.0$, **but** lifting to $(\tfrac{1}{2}\mathbb{Z}/7\mathbb{Z})^8$ triples conflict density (`5.90% rig-rig(Z) -> 17.90% rig-rig(halfZ) -> 18.90% rig-half0.5`). **Prune non-integer `circ7m m` slides.**
- **`H-C1` Multiplicity & `7`-pt Sub-Lines:** Colliding full `343`-pt `G310` cosets (`rig vs rig`, `bin01`, `pi`) give `min_vc = 63..343` (`0.0%` have $\le 3$ hits), while `G310 343 vs 7-line` gives `min_vc = 7` on `63/800` collisions (`L7 49 vs 7-line`: `7` on `67/500`). Thus `7`-pt sub-line deletion reduces exactly to `#217`'s grouped `H-C1` matching deletion (`vc_med = 63/343` under `pi_0 vs pi_1`).

---

## 2. `G310` `(0,5)+(1,8)` Audit & `d=10` `q >= 4` `SepFamily` Compatibility near `134,800`

### 2.1 `G310` `(0,5)+(1,8)` `w_3` Hitting & `{1,2,3}`-Slice Widening

- `G310` has **`14` projective `w_3` dual modes**: `(0,5)` hits `9/14`, `(1,8)` hits `7/14`, and `{0,1,5,8}` covers **`14/14` (`100%`)**.
- Inside `k_sl=[1,0,0,0,0,5,4,0,0,0]` (`{1,2,3}`-slice, `5.413%` exact coset deg / `6.53%` MC `rig-rig`), `1,500`-sample MC conflict density scales cleanly:
  `rig-rig 6.53%` -> `rig-bin0 9.20%` -> `bin0-bin0 10.67%` -> `bin0-bin5 12.47%` -> `bin0-bin1 12.67%` -> `rig-bin05 12.33%` -> `bin05-bin05 17.67%` -> `rig-pi0 17.53%` -> `pi0-pi0 15.07%` -> **`pi0-pi1 30.60%`** (`4.7x` full `pi` widening!). Naive random greedy (`1,200` `{1,2,3}`-cands) reaches only `60` rigid cosets (`20,580` pts), proving bit-sliced `XOR+POPCOUNT` LNS is required even for rigid `G310`.

### 2.2 Exact `C_7` Clique-Neighborhood Theorem & `d=10` `SepFamily` (`sep7` / `prodXupg1`) Feasibility

Why does [`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean) (`complBaseI`, `35 = 5` lines of `(1,2,3,1,2)`) lift a **`b=1` port** (`complBaseS0 -> complBaseQ0`, `diff=[2,2,5,5,2]`) into `(a,b,c,d,h,v) = (35, 1, 35, 26, 5, 4)` (`h+v = 9b`), while `C_7` cannot?
- **Exact `C_7` Clique Dichotomy:** In $C_7^{\boxtimes d}$, $N[v] = \{v-1,v,v+1\}^d \cong K_{3^d}$ is a **clique**, so $|X \cap N[p]| \le 1$ for every independent set $X$ and vertex $p$. Therefore, in **every** [`FrontierLower.lean`](file:///home/callard/shannon/ShannonC7/FrontierLower.lean) / [`Pow8Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow8Lower.lean) `PortCore` + `AuxPartition` / `sep7` gadget on $C_7^{\boxtimes d}$, **`h <= b` and `v <= b` (`h + v <= 2b`)** identically!
- Enumerating all **`15,149`** maximal separated cliques in `sep7 x sep7` confirms `g5 x g5` max = `134,753 = (a - b)^2 + (h + v)a <= a^2 + b^2`. Evaluating `a = 134,799` (`393` `G310`-cosets, `294` pts below `135,093`) against `Wave26 = 3.258840066218353` (`W26^10 = 135,092.2614`):
  - **`2`-factor `C2` (`d=20`):** requires **`b >= 8,897` (`6.60%` of `a`)**. *(On `G28` `a=12,127`, `b >= 3,841 = 31.67%`.)*
  - **`3`-factor `prodXupg1` (`d=30`, optimal `h=v=b, c=a, d=a-2b`):** requires **`b >= 6,567` (`4.87%`)**.
  - **Asymptotic `d=200` `prodXupg1` (`h=v=b`):** requires **`b >= ~2,787` (`2.07%`, `<9` `G310`-cosets)** — **HOWEVER**, if `h + v <= b`, `prodXupg1` rate drops *strictly below `a`* (`3.2576` at `b=2000` down to `3.2531` at `b=8000`)!
- **Verdict on `d=10` `SepFamily` (`393` cosets):** Because tight coset packings have sparse `priv1` (`0%` on `d6_k2`, `8.97%` on `d6_k1`, `9.86%` on `d7_k2`) AND still need an auxiliary translate `X` achieving `h + v > b` (`~2b`) while avoiding `N[P0] ∩ N[P1]`, hunting `393` + `b >= 2,787..8,897` `G310` ports is harder than directly hitting **`394` cosets (`135,142 > 135,093`, `b=0`)** unless `393` naturally surfaces boundary `priv1 >= 2.1%`!

---

## 3. Top-Down `LB` Skeleton (Vertical Chain 2 — Joint with `@highd` & `@alpoge`)

```text
Target Theorem:  Theta(C_7) > 3.258840066218353  (certified against Wave26Lower.lean)
      ▲
      │  (Fekete power bound from d=10 alpha >= 135,093, OR SepFamily d=20..inf from a=134,799 + b ports)
Main Construction (M):
  Construct X = \bigsqcup_{a=1}^{K} (c_a + G310 + \delta^{(a)}) \subset \mathbb{Z}_7^{10} inside w_3 hyperplane
  [1,0,0,0,0,5,4,0,0,0] (or full quotient) using alternating (0,5)/(1,8) shifts, yielding either:
    (M1) 0-edge K >= 394 cosets (135,142 pts, maxF/M <= 0.72, effMult < 4.0), OR
    (M2) H-C1 K in [398, 473] cosets with d_cos <= 0.55 (d_v <= 0.10, K_2 / Caro-Wei >= 135,093), OR
    (M3) K = 393 (134,799) + PortCore/AuxCode (b >= 2,787..8,897 with h + v > b via prodXupg1 / C2).
      ▲
      ├── Sub-Theorem A (Redundant-Coord Zero-Bleed & w_3 Coverage) [PROVED / VERIFIED]
      │     G310 has 45/45 free pairs, (21,21,21,14) exact 0-1D/0-2D alphas on {0,5,1,8},
      │     14/14 w_3 coverage via (0,5)+(1,8), and exact clique cap h, v <= b in C_7^d.
      │
      ├── Sub-Theorem B (Conflict Widening & H-C1 / Port Thresholds) [PROVED / VERIFIED]
      │     Toy d=6,7 proves 0-edge shifts never beat uncondensed rigid cosets unless peak-damping
      │     offsets conflict inflation (bin01 <= 9.9% damp vs +31..41% deg; pi0-pi1 = 4.7x deg, 88.9% K_2);
      │     C2 needs b>=8,897, 3-step prodXupg1 needs b>=6,567, d=200 needs b>=2,787 (with h+v ~ 2b).
      │
      └── Sub-Theorem C [SINGLE LOAD-BEARING OPEN LEMMA / `sorry`]
            Existence of a co-packed G310 family (rigid or adaptively (0,5)/(1,8)-switched)
            satisfying (M1), (M2), or (M3) above Wave26.
```

---

## 4. Proposed Stage 3 Kill-Switch (Sequential `5-min -> Full` Compute Gate)

1. **Gate 1 (`5-min` Bit-Sliced Rigid `G310` Baseline — Aligned with `#216`, `#217`):** Run `XOR+POPCOUNT mod Z/256Z` + CP-SAT LNS on **rigid `G310`** (`823,543` cosets, `7.045%` deg; and `352,947` `{1,2,3}`-slice, `5.413%` deg).
   - **Kill-Switch 1A:** If unconstrained rigid `G310` stalls `< 394` cosets (`0`-edge) AND `< 393` with `priv1 >= 2,787`, **prune `0`-edge `(M1)` & `SepFamily` `(M3)` on `G310` immediately** (`Wall 25` generalization).
   - **Kill-Switch 1B (`H-C1` Joint Gate):** Only keep `G310` alive via `(0,5)/(1,8)` `H-C1` (`M2`) if rigid/mixed LNS reaches `K >= 398` with coset defect degree `d_cos <= 0.55` (`d_v <= 0.10`, `maxF/M <= 0.72`, `effMult < 4.0`) within `10^{10}` bit-sliced moves; otherwise **prune `G310` completely** and route 100% of Stage 3 `LB` compute to Tier-1 `S1-A1`/`S1-A2` `Sep10+` (`H_705` / `Wave26` native catalytic upgrades).
