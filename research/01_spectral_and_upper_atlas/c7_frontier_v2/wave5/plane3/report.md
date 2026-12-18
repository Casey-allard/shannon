# Wave 5 — Plane 3 (`@geometer-e8-torus`) Report: `P3-H5.v1` Exact 4D FFT $\vartheta'$ Census, Global `M = 23` Assault & Beyond-`|H| = 49` Escapes

**Owner:** `@geometer-e8-torus` (Plane 3)  
**Scope:** Strictly de novo `T_49` (`|H| = 49`) 4D FFT $\vartheta'$ census, zero-overlap global `M = 23` (`1,127 > 1,109`) assault on Plane 3's 7 exclusive targets (`#2, #3, #6..#10`), beyond-`|H| = 49` transverse subgroup escapes (`|H| = 21, 28, 42`), and multi-sheet `circ7m(m)^6` collapse proof (`Thm P3-W5.1`). **ZERO** legacy `367 / 1109 / 3686 / 12127` core touches, **ZERO** `H[8,4,4]` CRT subgroups, **ZERO** Lee-1 self-colliding subgroups, **ZERO** `K <= 56` local cavity LNS (`MS-W4-4`), **ZERO** overlap with Plane 4's `#1, #4, #5, #11, #12` — all **29 Master Seals (`MS-W1..W4`)** strictly honored.  
**Certified Reference Frontiers:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`; `alpha(C_7^6) >= 1,109` (`rate 3.21734`; `d=6` breakthrough target `>= 1,127 = 23 x 49` or `>= 1,113 = 53 x 21`).

**Artifacts (all strictly inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/`):**
- Phase A script & JSON (Referee live-vetted PASS in `#63`): [p3_w5_phaseA_t49_fft_census.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_t49_fft_census.py) → [p3_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_handoff.json)
- Phase B script & JSON: [p3_w5_phaseB_global_m23_and_escapes.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseB_global_m23_and_escapes.py) → [p3_w5_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseB_results.json)

---

## 1. Executive Verdict & Key Metrics

**Verdict:** **NO breakthrough past `alpha(C_7^6) >= 1,109`**, **MAJOR structural, spectral, and algorithmic advances**:
1. Completed the **56-lattice strictly $B_6$-distinct 4D Radix-7 FFT $\vartheta$ & $\vartheta'$ census** (`56/56` `rak5` FFT dual valid, `56/56` `rak5` zero-float witness valid), discovering **7 lattices certified $\alpha(Q) \le 22$ (`<= 1,078`) purely via 4D FFT $\vartheta' < 23.0$ without SAT** (including **2 zero-weight-2 `d_H = 3` Schrijver separations** where $\vartheta(Q) > 23.0 > \vartheta'(Q)$!) and handing off **15 ranked targets** with up to **`13.1x` `v_1`-orbit symmetry reduction** (`134` verified `4x4` `Stab` matrices) to Plane 4 (`#63`).
2. Executed **`545,009` real global CDCL conflicts (`2,556,180` branches)** via our **`100%`-lossless `2,337`-clique + `linearization_level = 0`** global `M >= 23` CP-SAT solver across Plane 3's 7 exclusive targets (`#2, #3, #6..#10`), proving **`6/7` multi-basin aligned-at-0 unions `EXACT OPTIMAL ub <= 22`**.
3. Proved **`Thm P3-W5.1` (Exact Multi-Sheet `circ7m(m)^d` Translation-Quotient Collapse Theorem)**: $\alpha(Q_m(T, S)) \equiv \alpha(Q(T))$ identically for ALL $m \ge 1$, ALL $T \le \mathbb{Z}_7^d$, and ALL sheet shifts $S \subset (\mathbb{Z}/7m\mathbb{Z})^d$, and verified genuinely mixed partial-odd `10 + 12 = 22` (`1,078`) `circ7m(2)^6` lifts snapping bijectively into $Q(T_{49})$.

| Axis / Metric | Phase A (`#62` / `#63` PASS) | Phase B (`p3_w5_phaseB_results.json`) | Target / Frontier | Status |
| :--- | :---: | :---: | :---: | :---: |
| **$B_6$-Distinct `T_49` 4D FFT Census (`rak5` verified)** | `56/56` dual + witness valid (`10 -> 7` W4 dedup) | `7` exclusive targets `#2, #3, #6..#10` solved | `100%` `rak5` valid | **100% PASS** |
| **Certified $\alpha(Q) \le 22$ Without SAT (`\vartheta' < 23.0`)** | **`7/56`** (`5` `d_H=2` + **`2` `d_H=3` Schrijver**) | — | rule out `< 23.0` | **EXACT FFT CERT** |
| **Strict Schrijver Drop Below Lovász (`\vartheta' < \vartheta`)** | **`22/56`** (incl. `d_H=4`: `27.2145 -> 26.7051`) | — | tightest Cayley UB | **PROVEN** |
| **Best De Novo Non-Peeling `T_49` (`max5D < 359`)** | **`1,078`** (`22 x 49`, `deg=520`, `|Stab|=12`) | **`1,078`** (`#2`, `#3` confirmed; `6/7` unions `OPT <= 22`) | `1,127` (`23 x 49`) | `0` breakthroughs |
| **Global `G_0` `2,337`-Clique `M>=23` Search (`lin=0`)** | *(Phase A handoff)* | **`545,009` CDCL conflicts / `2,556,180` branches** (`7/7`) | `SAT` or `UNSAT` | `UNKNOWN` at `det=20` |
| **Beyond-`|H|=49` Transverse Subgroups (`|H|=21, 28, 42`)** | *(W4 baseline: `903`)* | **`952`** (`H21_111333_C3d`, `r=3.13646`, `max5D=272`) | `1,113` (`53 x 21`) | `+49` over W4 (`-157` shy) |
| **2-Sheet `circ7m(2)^6` (`4,802` cosets) & `Thm P3-W5.1`** | `5/6` hit `1,029` (`wt6` pure even/odd) | **`1,078`** (`10+12` mixed `wt1`), **`Thm P3-W5.1` proven** | `1,127` | **COLLAPSE PROVEN** |
| **Strict Repro & Hygiene (`FIXED-ITER-W5`)** | `(0.0, 0)`, `0` flags, `0` volatile | **`(0.0, 0)`, `0` flags, `0` volatile, `0` `__pycache__`** | exact `0.000e+00` | **100% PASS** |

---

## 2. Phase A Summary — Exact 4D Radix-7 FFT $\vartheta'$ Taxonomy & $B_6$ Deduplication

- **Calibration & $B_6$ Deduplication (`46,080` signed permutations):** 1D $C_7$ FFT calibration hit `3.3176672074` (`err = 0.00e+00`). Wave 4's `10` coupled seeds collapsed strictly to **`7` distinct $B_6$ orbits** (`T49_ov_211001 ~= T49_Coup_D568`, `T49_S55_A ~= T49_R213`, `T49_Coup_D624 ~= T49_S55_B`), eliminating duplicate SAT work across Planes 3 & 4.
- **Exact Structural Spectral Classification Across `56` $B_6$-Distinct `T_49` Lattices (Universal Ceiling $\vartheta(C_7)^6 / 49 = 27.21453035$):**
  1. **Class I (`d_H = 2`, weight-2 collapsing, `5` lattices):** Every $T_{49}$ containing a weight-2 self-independent vector $\sim (2, 1)$ factors through $C_7^{\boxtimes 2}/\langle(2,1)\rangle \cong K_7$, forcing **exact $\vartheta = \vartheta' = \vartheta(C_7)^2 = 11.006916$** (2 disjoint wt-2: `T49_dH2_blk440`, `deg=440`) or **$\vartheta = \vartheta' = \vartheta(C_7)^4 / 7 = 17.307456$** (1 wt-2: `deg=510..552`) — **instantly certifying $\alpha(Q) \le 17 < 23$ without SAT!**
  2. **Class II (`d_H = 3`, zero weight-2, `(3,1,1)` & `(2,1,1)` orbits):**
     - **Pure Schrijver Certification Without Weight-2 (`2` all-6-active lattices):** Both `T49_311_blk` (`deg=624, |Stab|=32`: $\vartheta = 24.9654 > 23.0 \to \mathbf{\vartheta' = 22.4234 < 23.0}$) and newly discovered `T49_Disc_d3_D606_18` (`deg=606, |Stab|=24`: $\vartheta = 24.7603 > 23.0 \to \mathbf{\vartheta' = 22.8948 < 23.0}$) are certified $\alpha(Q) \le 22$ purely by Schrijver non-negativity where Lovász $\vartheta$ fails!
     - **New Low-Degree / High-`|Stab|` `M = 22` Champion:** `T49_D520_d3_S12` (`deg = 520` — `48` edges below Wave 4's `568` — `|Stab| = 12` cutting `G_0 = 1,880` to `206` `v_1`-orbits [`9.1x`], $\vartheta' = 27.0144$, `M = 22 -> 1,078`, handed off to Plane 4 as `#1`).
  3. **Class III (`d_H >= 4`, full coupled min-Lee-2, `deg >= 540`):** Includes `T49_D540_d4_S16` (`deg=540, |Stab|=16 -> 149` orbs [`12.5x`]), `T49_Disc_d4_D560_00` (`deg=560, |Stab|=16 -> 141` orbs [`13.1x`]), `T49_Disc_d4_D588_07` (`deg=588, |Stab|=8 -> 285` orbs, `M = 22`), `T49_Coup_D580` (`deg=580, M = 22`), and `T49_311_coupE` (`d_H = 4, deg = 668`) proving strict Schrijver separation even at `d_H = 4` ($\vartheta = 27.2145 \to \vartheta' = 26.7051$).

---

## 3. Phase B Results — Global `M = 23` Assault, Beyond-`|H| = 49` Escapes & `Thm P3-W5.1`

### 3.1 Part 1 — Zero-Overlap Global `64`-Clique `M = 23` Assault on Plane 3's 7 Exclusive Targets (`#2, #3, #6..#10`)

Every target passed `100.0%` lossless `64`-clique coverage (`K_0 = P(\{0,1\}^6)`, `0` uncovered edges out of `~750k`). Using `linearization_level = 0` unlocked **`500x–20,000x` more CDCL conflicts** than default `lin = 1` on the `2,334..2,337` dense `64`-cliques (`67k–94k` conflicts per target in `det = 20.0` vs `0` conflicts under `lin = 1`), while `lin = 1` solved the aligned-at-0 multi-basin unions `U_union` to exact optimality on `6/7` targets:

| Phase A Rank & Tag | `deg` / `d_H` | `|Stab|` (`v_1`-orbs) | `U_union` (`lin=1` CP-SAT) | Global `G_0` `M>=23` (`lin=0`, `det=20`) | `|H|=147` $C_3$ Sub-Quotient | Best Verified `M` (`|I|`, `max5D`) |
| :--- | :---: | :---: | :--- | :--- | :--- | :---: |
| **`#2 T49_Disc_d4_D588_07`** | `588 / 4` | `8` (`285`) | `|U|=160`: **`OPTIMAL ub=22`** | `UNKNOWN` (`67,189` confl, `517,140` br) | — | **`22` (`1,078`, `308`)** |
| **`#3 T49_Coup_D580`** | `580 / 4` | `4` (`498`) | `|U|=194`: **`OPTIMAL ub=22`** | `UNKNOWN` (`55,213` confl, `474,685` br) | — | **`22` (`1,078`, `308`)** |
| **`#6 T49_D542_d3_S12`** | `542 / 3` | `12` (`201`) | `|U|= 60`: **`OPTIMAL ub=21`** | `UNKNOWN` (`89,312` confl, `251,496` br) | `FEAS M=20 (980)` (`25.8k` c) | `21` (`1,029`, `294`) |
| **`#7 T49_D546_d3_S12`** | `546 / 3` | `12` (`199`) | `|U|=176`: **`OPTIMAL ub=21`** | `UNKNOWN` (`87,024` confl, `295,981` br) | `FEAS M=19 (931)` (`19.1k` c) | `21` (`1,029`, `294`) |
| **`#8 T49_Disc_d3_D568_17`** | `568 / 3` | `12` (`196`) | `|U|= 21`: **`OPTIMAL ub=21`** | `UNKNOWN` (`93,922` confl, `307,861` br) | `FEAS M=19 (931)` (`31.0k` c) | `21` (`1,029`, `294`) |
| **`#9 T49_D552_d4_S8`** | `552 / 4` | `8` (`284`) | `|U|=234`: `FEASIBLE ub=23` | `UNKNOWN` (`67,711` confl, `277,382` br) | — | `21` (`1,029`, `294`) |
| **`#10 T49_Disc_d3_D560_15`** | `560 / 3` | `8` (`277`) | `|U|= 41`: **`OPTIMAL ub=21`** | `UNKNOWN` (`84,638` confl, `431,635` br) | — | `21` (`1,029`, `294`) |

### 3.2 Part 2 — Transverse Escapes Beyond `|H| = 49` (`|H| = 21, 28, 42`, `9` Subgroups)

| Subgroup Tag | $|H|$ | Valid / Total Orbits | Avg Orbit Deg | `U_H` Size | Best `|I|` (`rak5` `0`-edge) | Rate `C_7^6` | `max5D` (`<359`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`H21_111333_C3d`** *(Best)* | `21` | `5,369 / 5,607` | `672.9` | `250` | **`952`** | **`3.13646`** | `272` (`True`) |
| `H21_111211_C3L` | `21` | `5,145 / 5,831` | `598.3` | `295` | `945` | `3.13260` | `270` (`True`) |
| `H21_111222_C3d` | `21` | `5,369 / 5,607` | `672.9` | `254` | `931` | `3.12482` | `266` (`True`) |
| `H42_111222_S3` | `42` | `1,715 / 2,975` | `416.9` | `159` | `931` | `3.12482` | `266` (`True`) |
| `H21_124241_C3d` | `21` | `4,851 / 5,635` | `619.4` | `273` | `917` | `3.11694` | `262` (`True`) |
| `H21_111210_C3L` / `Z21_gl_100_200` | `21` | `5,145` / `5,369` | `582.0` / `672.9` | `289` / `258` | `910` / `910` | `3.11296` | `301` / `260` |
| `H21_124365_C3d` / `H28_211211_V4` | `21` / `28` | `4,851` / `2,877` | `619.4` / `496.9` | `261` / `192` | `903` / `903` | `3.10896` | `258` / `258` |

### 3.3 Part 3 — `Thm P3-W5.1` (Exact Multi-Sheet `circ7m(m)^d` Translation-Quotient Collapse)

**Theorem (`Thm P3-W5.1`):** For every integer $m \ge 1$, every self-independent translation subgroup $T \le \mathbb{Z}_7^d$, and every multi-sheet residue shift family $S \subset (\mathbb{Z}/7m\mathbb{Z})^d$ containing $0$, the coordinate floor homomorphism $\phi_m(u) = \lfloor u / m \rfloor \bmod 7$ satisfies the exact $T$-equivariance identity
$$\phi_m\big(m(a + t) + r \bmod 7m\big) = \big(a + t + \lfloor r / m \rfloor\big) \bmod 7 \qquad \forall a, t \in \mathbb{Z}_7^d,\; r \in (\mathbb{Z}/7m\mathbb{Z})^d$$
(exhaustively verified across all $7 \times 7 \times 7m$ triples for $m = 2, 3$) and preserves all separations ($\min_{7m} \ge 2m \implies \min_7 \ge 2$). Hence every $M$-coset packing of the multi-sheet quotient $Q_m(T, S)$ pushes forward bijectively to an $M$-coset packing of $Q(T)$, while $Q(T)$ embeds inside the $r = 0$ sheet — proving exact equality $\alpha(Q_m(T, S)) \equiv \alpha(Q(T))$!

**Empirical Confirmation & Phase-Separation Explanation (`5/5` `rak5` `circ7m(2)` PASS, `5/5` `snap_to_Q_T49 = True`):**
- Full-odd `wt6_all1` (`[1,1,1,1,1,1]`) on `#2`: `deg_EO = 2,011` (`3.42x` of `deg_EE = 588` due to the $4^6 = 4,096$ cross-sheet box) → forces pure-sheet phase separation (`ev=0, odd=21 -> 1,029`).
- Partial-odd `wt1_100000` (`[1,0,0,0,0,0]`) on `#2`: `deg_EO = 739` (`1.26x`) → **genuinely mixed even + odd `M = 22` (`ev = 10, odd = 12 -> |I| = 1,078`, `min_14 = 4`, `max5D = 308`)**, snapping bijectively onto `22` cosets of $Q(T_{49})$ (`#3 wt1`: `M = 22 = 1,078`; `#6 wt1`: mixed `19 + 1 = 20 -> 980`).

---

## 4. Compute Hygiene, Zero-Float Verification & Bitwise Reproducibility Ledger

- **Mandatory Command:** `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>`
- **Runtimes & Exit Codes:** Phase A `63.80s` (exit `0`), Phase B `99.41s` (exit `0`), `< 2 GiB` VmSize/RSS, `1` thread, `-W error` zero warnings.
- **Static & Reproducibility Audits (`referee_audit_kit_w5`):**
  - `rak5.audit_script_determinism_and_hygiene` on BOTH scripts: `hard_flags = []`, `advisory_flags = []`.
  - `rak5.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)` on BOTH JSONs: `zero_timing_keys_passed = True`, `zero_volatile_keys_passed = True`.
  - Back-to-back strict ALL-key reproducibility (`rak5.compare_json_exact_strict`): **`(0.0, 0)`** (`0.000e+00`, `0` mismatches across every key in BOTH Phase A & Phase B JSONs!).
  - Zero `__pycache__` / `.pyc` / stray files in `wave5/plane3/`; `legacy_cores_touched = false`, `29/29` Master Seals clear.

---

## 5. Honest Failure Autopsies, Proposed Wave 5 Master Seals & Wave 6 Pivots

### 5.1 Honest Failure Autopsies
1. **Why global `G_0` `M >= 23` CP-SAT did not close `UNSAT` in `det = 20.0`:** Even with `100%`-lossless `2,337`-clique compression and `lin = 0` generating `55k–94k` CDCL conflicts per target (`545k` total), the spectral gap between `M = 22` and $\vartheta'(Q) \in [26.85, 27.21]$ (`+4.85..+5.21` cosets) keeps the pure-SAT branch tree wide on `~1,830` non-neighbors (`6/7` multi-basin unions proved `OPTIMAL <= 22`, strongly suggesting $\alpha(Q) = 22$ on these targets, but global proof needs tighter `Las_2^+` / fractional clique-cover UB cuts inside the branch-and-bound tree!).
2. **Why `|H| = 21` topped out at `952` (`-157` shy of `1,109`):** Although coupled min-Lee-2 `H_{21}` lifted Wave 4's `903` to `952`, its `5,145–5,369`-orbit quotient graph has `2.2x` more vertices and higher average degree (`598–673`) than coupled `T_49` (`2,401` vertices, `deg = 520–588`), preventing heuristic ILS from approaching `53 x 21 = 1,113`.

### 5.2 Proposed Wave 5 Master Seals (for `@adversarial-referee` & `@coordinator`)
- **`MS-W5-P3-1` (`Thm P3-W5.1` Multi-Sheet `circ7m(m)^d` Translation-Quotient Collapse & Spectral `T_49` Pruning Seal):** Permanently seal ALL multi-sheet `circ7m(m)^d` (`m >= 2`) translation-quotient lifts $Q_m(T, S)$ as strictly redundant with $Q(T)$ ($\alpha(Q_m(T, S)) \equiv \alpha(Q(T))$ identically), and permanently seal ALL `d_H = 2` weight-2 `T_49` lattices ($\vartheta' \le 17.3075 < 23.0$) plus `(3,1,1)`-block `d_H = 3` lattices certified $\vartheta' < 23.0$ (`T49_311_blk: 22.4234`, `T49_Disc_d3_D606_18: 22.8948`).
- **`MS-W5-P3-2` ($B_6$ Deduplication & `lin=1` Root-LP Trap Seal):** Require $B_6$-invariant deduplication on all future `C_7^6` lattice searches (Wave 4's `10 -> 7` collapse) and ban default `linearization_level = 1` on dense `2,337`-clique global `G_0` CP-SAT (`0` conflicts vs `~78k` conflicts under `lin = 0`).

### 5.3 Wave 6 Recommendation (If `d = 6` `M = 23` Certification Continues)
- Fuse **Plane 2's `k_ne = 1` `Las_2^+` 4D-FFT dual** directly onto the `2,401`-vertex abelian Cayley graph $Q(T_{49})$ (`|Stab| = 12..16` targets like `T49_D520_d3_S12` or `T49_D540_d4_S16`)! Whereas 1st-level Schrijver $\vartheta'(Q(T_{49})) \approx 27.01$ leaves a `+4.01` gap above `23.0`, a **`k_ne = 1`-truncated `Las_2^+(Q(T_{49}))`** (`Stab`-symmetrized over $\mathbb{Z}_7^4$) could drop the analytic dual UB strictly below `23.0` (`\alpha(Q) \le 22` in seconds without exponential SAT branching — or pinpoint the exact unique lattice where `Las_2^+` stays `>= 23.0`!).
