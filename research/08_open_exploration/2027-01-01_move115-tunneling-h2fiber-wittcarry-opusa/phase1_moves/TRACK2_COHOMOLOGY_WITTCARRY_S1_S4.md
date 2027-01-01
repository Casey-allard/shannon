# Move 115 Track 2 (`S1` / `S4`) — Alex's $H^2(N(C); \mathbb{Z}/2\mathbb{Z})$ `30 → 33` Lift Cohomology & Nonlinear Witt-Vector Carry Modulus Sweep

**Campaign:** Move 115 (`2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa`) · **Baseline Commit:** `a79cc7c3ad1796b4e7da5de92f4b73b371696076`  
**Corridor (UNCHANGED):** `3.258858884021` (Move 101 Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954` (`proved (Lean)`). Lean 4 certified lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track2_cohomology_wittcarry.py`](../checks/check_track2_cohomology_wittcarry.py) $\to$ [`data/track2_cohomology_wittcarry.json`](../data/track2_cohomology_wittcarry.json) (`PASS`, strictly single-threaded `python3 -B -W error`, `dim <= 500` & `size <= 250_000` dense `float64` caps, exact bit-packed $\mathbb{F}_2$ + sparse $\mathbb{F}_3, \mathbb{F}_7$ Gaussian elimination, `allow_nan=False`).  
**Cross-Family `agy` Council:** Two isolated `mktemp -d` adversarial review rounds (`gemini-4-neon-low` and `claude-opus-5-5-low`, raw dirs deleted immediately, zero raw transcripts committed). Gemini sharpened the functorial torus-adjusted definition $\Delta_r^{\mathrm{coh}} = \dim\operatorname{coker}(i^*)$ and caught exact-integer boundary rounding hazards in Universal Snapping; Opus identified the decisive same-size separation test (`M=30` and `M=32` inequivalent pairs), highlighted $r \in [1, 3/2)$ open-interval invariance, and recommended full Betti + Euler characteristic + $\mathbb{F}_3/\mathbb{F}_7$ torsion + $D_7 \wr S_3$ isometry verification — all implemented and verified in `check_track2_cohomology_wittcarry.py`.

---

## 0. Prior-Art Lookup, Broken Closed Assumptions, & $\Theta(C_7)$ Implication

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
Executed read-only queries before implementation:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams` (`S1`, `S3`, `S4`, `S6` open; `S2`, `S5` closed)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "cohomology"` and `"Witt"` (`0` direct buckets; reviewed `B40`, `B186`, `B188` in `OBSTRUCTION_MATRIX.json`)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "H^2 cup product 30 33 Witt carry"`, `"PTS30_VFREE_H1 PTS32_GLOBAL_LIFT"`, and `"E_{7m/(2m)} circ7m_shannonCapacity_eq" --code`

Reviewed `stage18/round1/geometry_r1.md` §2.2, `stage37_first_principles_reset/internal_archaeology/02_CROSS_POLLINATION_AND_ANOMALIES.md` (Probe 3), `ShannonC7/ContinuousTorusAndCatalytic.lean` (`circ7m_shannonCapacity_eq`), and Move 113 `TRACK1_BIANCHI_MEMBRANES_S1.md` & `TRACK3_PLOTKIN_BZ_SHEAR_S4.md`.

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks **`LinearPrimeCayley.lean` / `B40` / `B186` / `B188` / `Stage 18 §2.2`** (prime-$\mathbb{F}_7$ linear-code ceilings and single-radius 2D plaquette/cup-product checks) by (2a) evaluating exact $\mathbb{Z}/2\mathbb{Z}$ Čech/nerve and $(U_3(j), \chi_j)$ box-nerve 2-cohomology across $d = 2..6$ on saturated vs desaturated packings and $C_5$ controls, and (2b) introducing explicit **nonlinear Witt-vector cross-coordinate carries** ($6w_i \bmod m$, $\lfloor 6w_i/m \rfloor$) in $(\mathbb{Z}/7m\mathbb{Z})^d$ beyond linear cyclic shifts.

### 0.2 Quantified Implication to $\Theta(C_7)$
- **(2a) Upper (`S1`) Conditional Implication:** If normalized cohomology rank $\frac{1}{d}\dim_{\mathbb{F}_2} H^2(N(C); \mathbb{Z}/2\mathbb{Z})$ or torus-adjusted `freeRank` $\Delta_r^{\mathrm{coh}} / d := (b_2(\mathcal{K}_2) - \operatorname{rk}(i^*))/d$ stayed uniformly bounded away from $0$ (or tracked packing rate) on desaturated $C_7^{\boxtimes d}$ codes while vanishing on `C5_2`/`C5_4_KF` and respecting Künneth tensor powers, it would yield a topological rate-deficit invariant. **Outcome (`M115.T2.3`, `refuted`):** Exact computation proves `freeRank` / $H^2/d$ fails same-size monotonicity (`M=30, 32`), fails $C_5$ calibration (`C5_4_KF` $b_2/d = 18.0$), diverges as $\Omega(k)$ under tensor powers, and collapses to zero torus excess ($b_2 - \binom{5}{2} = 0$) at $d=5$ (`I_367`).
- **(2b) Lower (`S4`) Conditional Implication:** Any zero-conflict packing in $E_{7m/(2m)}^{\boxtimes d}$ beating `{33, 108, 367, 1198}` improves finite-$d$ / Ocean lower bounds (`>= 1198` at $d=6$ beats `3.258858884021` unconditionally since $1198^{1/6} = 3.258938$). **Outcome (`M115.T2.4–T2.6`):** Exact integer Universal Snapping proves $\alpha(E_{7m/(2m)}^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ identically for all $m, d \ge 1$; composite cyclic & Witt-carry maps yield clean algebraic codes (`31, 105, 315, 1050`) with desaturation deficits $\ge 0.128794$ bits/symbol (`> 0.10298804` Ocean, `> 0.07718574` $\vartheta_7$), certifying zero beats against `{33, 108, 367, 1198}` and leaving the certified corridor unchanged.

### 0.3 Claims Table

| Claim ID | Rigor Label | Verified | Summary |
|---|---|---|---|
| **`M115.T2.1`** | `computer-assisted (exact arithmetic)` | `true` | Exact bit-packed $\mathbb{F}_2$ (plus torsion-free $\mathbb{F}_3, \mathbb{F}_7$, Euler, and $D_7 \wr S_3$ checks) homology of $\mathcal{K}_3(S)$ ($d \le 4$: `I_10` `[1,2,1]`, covering codes collapse to $\mathbb{T}^d$) and $\mathcal{K}_2(S)$ ($30 \to 33$ `[1,6,0],[1,11,0] -> [1,9,1] -> [1,4,4]`; `I_108` `[1,4,136]`; `I_367` collapses to `[1,5,10]` signed torus excess `0`; `d6_1109` $b_0=1, b_1=6$). |
| **`M115.T2.2`** | `computer-assisted (exact arithmetic)` | `true` | Exact $(U_3(j), \chi_j)$ cubical $\mathbb{F}_2$ cohomology across $d = 2..6$ (and $U_2(j)$ on $C_5$): $b_2(\text{3cub}) = 0$ for all $d \le 4$ $C_7$ benchmarks (`2`-skel nullity `420, 235, 42` filled by 3-cubes); at $d=5, 6$, optimal `I_367` (`25`) & `d6_1109` (`619`) have smaller $H^2$ than product baselines (`106, 1652`), while $C_5$ controls (`12, 15`) are positive; Bianchi parity $[w \bmod 2] = 0 \in H^2$. |
| **`M115.T2.3`** | `refuted` | `true` | Refutation of `freeRank` $\Delta r / d$ and $\dim H^2(N(C); \mathbb{Z}/2\mathbb{Z})/d$ as rate-level $\Theta(C_7)$ invariants: fails same-size separation (`M=30, 32`), fails $C_5$ calibration (`C5_2: 0` vs `C5_4_KF: 18.0`), diverges under Künneth tensor powers ($\Omega(k)$), and collapses to torus excess `0` at $d=5$ (`I_367`). |
| **`M115.T2.4`** | `proved (written proof, independently reviewed)` | `true` | Exact integer Universal Snapping $\lfloor (x_j D + 2m\,\mathrm{num}) / (mD) \rfloor \bmod 7$ injects every zero-conflict packing in $E_{7m/(2m)}^{\boxtimes d}$ into an equal-size independent set in $C_7^{\boxtimes d}$, proving $\alpha(E_{7m/(2m)}^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ identically for all $m, d \ge 1$. |
| **`M115.T2.5`** | `computer-assisted (exact arithmetic)` | `true` | Composite-modulus & nonlinear Witt-carry ($6w_i \bmod m, \lfloor 6w_i/m \rfloor$) sweep across $d = 3..6$ verified in both $E_{7m/(2m)}^{\boxtimes d}$ and snapped $C_7^{\boxtimes d}$: cyclic reaches `31` ($m=31$), `105` ($m=105$), `300` ($m=300$), `420` ($m=420$); Witt-carry block maps reach `30` ($d=3$), `100` ($d=4$), `315` ($d=5, m=105 > 300$), and `1050` ($d=6, m=210 > 420$). |
| **`M115.T2.6`** | `computer-assisted (exact arithmetic)` | `true` | Desaturation deficit $\log_2(3.5) - \frac{1}{d}\log_2|I_d|$ stays $\ge 0.128794$ bits/symbol across all composite/Witt-carry families (`31`: `0.155956`, `105`: `0.128794`, `315`: `0.147513`, `1050`: `0.134659`) vs Ocean `0.10298804` and $\vartheta_7$ `0.07718574`, yielding zero beats against `{33, 108, 367, 1198}`. |

---

## 1. Part 2a — Exact $H^2(N(C); \mathbb{Z}/2\mathbb{Z})$ Cohomology (`30 → 33` & Scaling to $d = 4, 5, 6$)

### 1.1 Nerve Constructions & Explicit `freeRank` Definitions
For any $S \subset C_q^{\boxtimes d}$ ($q \in \{5, 7\}$), let $\overline{U}_r(S) := \bigcup_{s \in S} (s + [-r, r]^d) \subset \mathbb{T}_q^d$.
- **$\mathcal{K}_2(S)$ (radius $r \in [1, 3/2)$):** Maximal simplices are $\sigma(z) = \{s \in S : s \in z + \{0,1,2\}^d\}$. Because $2r \in [2, 3) < q/2$ holds for **both** $q = 5$ ($2 < 2.5$) and $q = 7$ ($2 < 3.5$), every nonempty finite intersection is a single closed $L_\infty$-box (contractible), so $\mathcal{K}_2(S)$ is a **good cover on both $C_5$ and $C_7$** throughout the entire open-right interval $r \in [1, 3/2)$ (not merely a touching-radius artifact at $r = 1$).
- **$\mathcal{K}_3(S)$ (radius $r = 3/2$):** Maximal simplices lie in $z + \{0,1,2,3\}^d$. On $C_7$ ($3 + 3 = 6 < 7$), $\mathcal{K}_3(S)$ is a good cover; on $C_5$ ($3 + 3 = 6 > 5$), the good-cover property fails, so $\mathcal{K}_3(S)$ is scoped strictly to $d \le 4$ on $C_7$.
- **$(U_3(j), \chi_j)$ Box-Nerve Complex:** Cubical complex across all axes $j \in [d]$ of 3-cluster boxes $U_3(j) \subset \mathbb{Z}_7^{d-1}$ (or 2-cluster boxes $U_2(j)$ on $C_5$), with edges $(u, u+e_a)$, 2-plaquettes $(u; a_1 < a_2)$, and 3-cubes $(u; a_1 < a_2 < a_3)$.

Three distinct rank quantities are measured explicitly:
1. **Raw Betti density:** $\frac{1}{d}\dim_{\mathbb{F}_2} H^2(N(C); \mathbb{F}_2) = \frac{b_2}{d}$.
2. **Torus-adjusted `freeRank` ($\Delta_r^{\mathrm{coh}} / d$) vs. signed torus excess:** Subtracting the ambient $\mathbb{T}^d$ classes via $i^* : H^2(\mathbb{T}^d; \mathbb{F}_2) \to H^2(\mathcal{K}_2(S); \mathbb{F}_2)$ gives $\Delta_r^{\mathrm{coh}} := \dim\operatorname{coker}(i^*) = b_2(\mathcal{K}_2) - \operatorname{rk}(i^*)$. The signed `torus_excess_b2` $:= b_2(\mathcal{K}_2) - \binom{d}{2}$ coincides with $\Delta_r^{\mathrm{coh}}$ only when $i^*$ is injective ($\operatorname{rk}(i^*) = \binom{d}{2}$), and is negative when $b_2 < \binom{d}{2}$ (e.g., `I_10`, `I10_x_024`, `PTS30_VFREE_H1`, `PTS32_GLOBAL_LIFT`).
3. **2-skeleton gluing nullity:** $b_2(\text{2-skel}) / d = (|C_2| - \operatorname{rk}_{\mathbb{F}_2} \partial_2)/d$, which excludes $\partial_3$ and therefore includes trivial 2-cycles filled by 3-cells.

### 1.2 Exact $\mathcal{K}_3(S)$ ($d \le 4$) & $\mathcal{K}_2(S)$ ($d = 2..6$ + $C_5$ Controls) Results (`M115.T2.1`)

All $\mathbb{F}_2$ ranks were verified via exact 1024-bit chunked XOR Gaussian elimination (zero `float64`), cross-checked on $d \le 3$ and `C5_4_KF` over $\mathbb{F}_3$ and $\mathbb{F}_7$ (`torsion_detected = False`, exact Euler characteristic $\chi = \sum (-1)^k f_k = \sum (-1)^k b_k$ on every full complex), and verified invariant under $D_7 \wr S_3$ on `I_33` (`[1, 4, 4, 0, 0]`).

| Benchmark | $q, d, M$ | $\mathcal{K}_3$ $[b_0, b_1, b_2]$ | $\mathcal{K}_2$ $[b_0, b_1, b_2]$ | $\mathcal{K}_2$ $b_2/d$ | Torus Excess $b_2 - \binom{d}{2}$ | $(U_3)$ $b_2(\text{2sk})$ | $(U_3)$ $b_2(\text{3cub})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`I_10`** | `7, 2, 10` | `[1, 2, 1]` | `[1, 6, 0]` | `0.000` | `-1` | `0` | `0` |
| **`I10_x_024`** | `7, 3, 30` | `[1, 3, 3]` | `[1, 6, 0]` | `0.000` | `-3` | `0` | `0` |
| **`PTS30_VFREE_H1`** | `7, 3, 30` | `[1, 3, 3]` | `[1, 11, 0]` | `0.000` | `-3` | `0` | `0` |
| **`I33_drop3`** | `7, 3, 30` | — | `[1, 4, 1]` | `0.333` | `-2` | — | — |
| **`PTS32_GLOBAL_LIFT`** | `7, 3, 32` | `[1, 3, 3]` | `[1, 9, 1]` | `0.333` | `-2` | `0` | `0` |
| **`I33_drop0`** | `7, 3, 32` | — | `[1, 4, 2]` | `0.667` | `-1` | — | — |
| **`I_33`** | `7, 3, 33` | `[1, 3, 3]` | `[1, 4, 4]` | `1.333` | `+1` | `0` | `0` |
| **`T_MDS`** | `7, 3, 9` | `[1, 11, 1]` | `[1, 0, 0]` | `0.000` | `-3` | `0` | `0` |
| **`PTS12_AX0_VORTEX`** | `7, 3, 12` | `[1, 1, 0]` | `[1, 1, 0]` | `0.000` | `-3` | `0` | `0` |
| **`I33_x_024`** | `7, 4, 99` | `[1, 4, 6]` | `[1, 4, 4]` | `1.000` | `-2` | `235` | `0` |
| **`I10_sq`** | `7, 4, 100` | `[1, 4, 6]` | `[1, 12, 36]` | `9.000` | `+30` | `420` | `0` |
| **`I_108`** | `7, 4, 108` | `[1, 4, 6]` | `[1, 4, 136]` | `34.000` | `+130` | `42` | `0` |
| **`I108_x_024`** | `7, 5, 324` | — | `[1, 4, 136]` (Künneth) | `27.200` | `+126` | `5299` | `106` |
| **`I_367`** | `7, 5, 367` | — | `[1, 5, 10]` | **`2.000`** | **`0`** | `1431` | **`25`** |
| **`I367_x_024`** | `7, 6, 1101` | — | — | — | — | `81917` | `1652` |
| **`d6_1109`** | `7, 6, 1109` | — | `[1, 6, —]` | — | — | `41586` | **`619`** |
| **`C5_2`** *(ctrl)* | `5, 2, 5` | — | `[1, 6, 0]` | `0.000` | `-1` | `0` | `0` |
| **`C5_4_KF`** *(ctrl)* | `5, 4, 25` | — | `[1, 8, 72]` | **`18.000`** | **`+66`** | `62` | **`12`** |
| **`C5_tree5`** *(ctrl)* | `5, 5, 50` | — | `[1, 8, 77]` | **`15.400`** | **`+67`** | `1600` | **`15`** |

*(Exact Künneth verification: since $\overline{U}_1(\{0,2,4\}) = [-1, 5] \subset \mathbb{T}_7$ is contractible, $L_\infty$ product invariance yields $\mathcal{K}_2(A \times \{0,2,4\}) \simeq \mathcal{K}_2(A)$, explaining `[1,6,0] -> [1,6,0]` (`I_10 -> I10_x_024`), `[1,4,4] -> [1,4,4]` (`I_33 -> I33_x_024`), and `[1,6,0]^2 -> [1,12,36]` (`I10_sq`) identically. In $(U_3(j), \chi_j)$, Move 113's Bianchi parity $w(\square) \bmod 2$ equals $\delta_{\mathbb{F}_2}(\tilde{d}_7 \bmod 2)$ on every plaquette, so $[w \bmod 2] = 0 \in H^2(U_3(j); \mathbb{F}_2)$ identically.)*

### 1.3 Rigorous Settlement: `freeRank` $\Delta r / d$ and $H^2/d$ Collapse to a Finite-$d$ Artifact (`M115.T2.3`)
Four independent exact obstructions prove that neither $\dim H^2(N(C); \mathbb{Z}/2\mathbb{Z}) / d$ nor `freeRank` $\Delta_r^{\mathrm{coh}} / d$ is a rate-level invariant for $\Theta(C_7)$:
1. **Same-size non-monotonicity:** At $d=3, M=30$, `I10_x_024` (`[1,6,0]`), `PTS30_VFREE_H1` (`[1,11,0]`), and `I33_drop3` (`[1,4,1]`) have identical cardinality yet distinct $b_1 \in \{4,6,11\}$ and $b_2 \in \{0,1\}$; at $M=32$, `PTS32_GLOBAL_LIFT` (`b_2=1`) and `I33_drop0` (`b_2=2`) separate cleanly.
2. **$C_5$ calibration failure:** Optimal `C5_2` (`2.236068`) has $b_2/d = 0.0$ and $U_2$ $b_2(\text{3cub}) = 0$, whereas optimal `C5_4_KF` (`2.236068`) has $b_2/d = 18.0$ (`+66` torus excess) and $U_2$ $b_2(\text{3cub}) = 12$.
3. **Künneth tensor-power divergence:** Whenever $b_1(\mathcal{K}_2(S)) > 0$, Künneth gives $b_2(\mathcal{K}_2(S^{\times k})) \ge \binom{k}{2}b_1^2$, so $b_2 / (kd) = \Omega(k) \to \infty$ (verified `I_10 -> I10_sq`: `0 -> 36`). Even the tensor-invariant log-Poincaré density $p_S(1) = \frac{1}{d}\log_2 \sum b_k$ shifts from `1.403677` (`C5_2`) to `1.584963` (`C5_4_KF`).
4. **Collapse at $d=5$ & inverted $(U_3)$ sign:** On $C_7$, $\mathcal{K}_2$ $b_2/d$ spikes `1.333 -> 34.0` (`I_33 -> I_108`) and collapses to `2.000` (`b_2 = 10 = \binom{5}{2}`, torus excess `= 0`) on `I_367`; meanwhile in $(U_3)$, desaturated `I_367` (`25`) and `d6_1109` (`619`) have *strictly less* $H^2$ than product baselines (`106`, `1652`).

---

## 2. Part 2b — Exact Integer Universal Snapping & Nonlinear Witt-Vector Carry Sweep ($d = 3..6$)

### 2.1 Exact Integer Universal Snapping Equivalence (`M115.T2.4`)
For any $m \ge 1$ and $x, x' \in (\mathbb{Z}/7m\mathbb{Z})^d$ non-adjacent in $E_{7m/(2m)}^{\boxtimes d}$, there exists $j$ with $d_{7m}(x_j, x'_j) \ge 2m$. Fixing any global rational shift $\delta_j = \mathrm{num}/\mathrm{den}$, define exact integer snapping:
$$\pi_\delta(x)_j := \left\lfloor \frac{x_j \cdot \mathrm{den} + 2m \cdot \mathrm{num}}{m \cdot \mathrm{den}} \right\rfloor \bmod 7.$$
Writing $a = \frac{x_j \cdot \mathrm{den} + 2m \cdot \mathrm{num}}{m \cdot \mathrm{den}}$ and $b$ similarly, $a - b \in [2, 5] \pmod 7$ implies $\lfloor a \rfloor - \lfloor b \rfloor = (a - b) + \{b\} - \{a\} \in (1, 6) \cap \mathbb{Z} = \{2, 3, 4, 5\}$ (exact equality when $x_j \equiv x'_j \pmod m$), guaranteeing injectivity and zero-conflict in $C_7^{\boxtimes d}$ without floating-point boundary hazards. Together with $v \mapsto m v$, this proves $\alpha(E_{7m/(2m)}^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ identically for all $m, d \ge 1$.

### 2.2 Composite-Modulus & Nonlinear Witt-Vector Carry Sweep (`M115.T2.5`, `M115.T2.6`)
Swept $m \in \{2..16, 25, 35, 49, 70, 100, 382\}$ plus structural anchors $\{31, 33, 105, 210, 300, 367, 420\}$ across $d = 3, 4, 5, 6$, comparing linear step-7 cyclic subgroups, MILP independent-set extraction on conflicting cyclic bases, and explicit **nonlinear Witt-vector carry maps** triggered by $r_i = (6 w_i) \bmod m$ and $q_i = \lfloor 6 w_i / m \rfloor$:

| Dim $d$ | Best Linear Cyclic (`m`, size) | Best Witt-Carry Construction (`m`, size) | Beat Target | Desat Deficit $\log_2(3.5) - \frac{1}{d}\log_2\|I_d\|$ | Certified $C_7^d$ Deficit (`I_d`) |
|---:|---|---|---:|---:|---:|
| **`3`** | `m=31`: **`31`** (`[1,21,3]`) | `m=10`: **`30`** (`I_10 x_Witt {0,20,40}`) | `33` (`False`) | `0.155956` (`m=31`) / `0.171725` (`m=10`) | `0.125890` (`I_33`) |
| **`4`** | `m=105`: **`105`** (`Lambda_105`) | `m=10`: **`100`** (`I_10 x_Witt I_10`) | `108` (`False`) | `0.128794` (`m=105`) / `0.146391` (`m=10`) | `0.118633` (`I_108`) |
| **`5`** | `m=300`: **`300`** (`[1,223,270,110,100]`) | `m=105`: **`315`** (`Lambda_105 x_Witt {0,210,420}`) | `367` (`False`) | `0.147513` (`m=105`) / `0.161591` (`m=300`) | `0.103428` (`I_367`) |
| **`6`** | `m=420`: **`420`** (`[1,344,168,341,126,182]`) | `m=210`: **`1050`** (`Lambda_105 x_Witt I_10`) | `1198` (`False`) | `0.134659` (`m=210`) / `0.354981` (`m=420`) | `0.121514` (`d6_1109`) |

- **Benchmark thresholds:** $\vartheta_7$ deficit $= \mathbf{0.07718574}$ bits/symbol; Ocean deficit $= \mathbf{0.10298804}$ bits/symbol. All composite and Witt-carry constructions stay strictly $\ge \mathbf{0.128794}$ bits/symbol (`0` beats against `{33, 108, 367, 1198}`), and every witness is verified zero-conflict in both $E_{7m/(2m)}^{\boxtimes d}$ and exact integer-snapped $C_7^{\boxtimes d}$.

---

## 3. A3 Calibration Compass (`PASS`)

All controls in `calibration_suite.py` verified under `python3 -B -W error`: `selftest = PASS`, `K_m_bar (m=1..6)`, `P_6` (`3.00000001`), `H_8` (`3.30169438`), `G_27` (`rk = 7` exact `Fraction`, $\vartheta = 9.00000009$), `W32.3` endpoint & strict probe (`3.28 -> 2.13414634`), `P_13` (`3.6055513`, `13`), `P_17` (`4.12310566`, `17`), `C_9^{\boxtimes 3}` (`I_64`, `|psi(0)-1| = 6.66e-16`), `C5_tree5/7/9` (`50/250/1250`), and `d=20` `C_5` `RADIUS` tree ($\mu = \frac{32505856}{9765625} > 1$).

---

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/checks/check_track2_cohomology_wittcarry.py
```
