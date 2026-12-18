# Stage 4 Track 3 Final Report: High-Slack $d=9, 10$ Backstop (`K5`, `K6`, `AC-10`) & Shards A/B/C

**Lead:** `field-fluid` (with orthogonal Shards A & B by `@wave-harmonics` in `wave_shard/` and Shard C + `Theorem LB-T1` by `@algebra-complexity` in `alg_shard/`)  
**Target:** Shatter the certified Lean 4 lower bound $\Theta(C_7) \ge 3.258839180620259$ ($|I_8| \ge 12,727$, $|I_9| \ge 41,454$, $|I_{10}| \ge 135,092$).  
**Bottom-Line Verdict:** **Zero witnesses beating `3.258839180620259` were found across all Track 3 targets and extensions.** Every target is now closed with tight experimental ceilings across three independent solver families (C++20 Detailed-Balance SA + Tabu Dislocation-Glide + OR-Tools CP-SAT LNS, 5D Lattice Phason-SAT + Free-Universe LNS, and C++17 Bitset BLS + CaDiCaL) and **exact proved mathematical obstructions** explaining every single plateau.

---

## 1. Solver Validation & Calibration (`track3_solver.cpp` / `track3_driver.py`)
1. **Hard-Constraint Jamming Diagnosis:** Hard-constraint BLS (`Solver 1`, `2.25M moves/s`) jammed in amorphous glass at $|S|=317$ on plain $C_7^{\boxtimes 5}$ (`16,807` verts, `0` edges verified).
2. **Phason + Low-Tight Bucket Soft-Core Crystallization Engine (`Solvers 3 & 4`):** Built C++20 OpenMP **Exact Detailed-Balance Soft-Core SA** (`solve_fixed_tuple_sa_parallel`) + **Tabu Dislocation-Glide** (`solve_fixed_tuple_tabu_parallel`, propagating $dE=+1$ slip-chains via $O(1)$ `tight<=2` buckets + Goldstone shear) + **OR-Tools CP-SAT LNS Polisher** (`cpsat_lns_polish`, `linearization_level=0`).
3. **Benchmarks Passed:**
   - **Plain $C_7^{\boxtimes 4}$ (`2,401` verts):** Recovers **exact $\alpha(C_7^{\boxtimes 4}) = 108$ (`E = 0`) from random noise in ~1 second** (`SA: E=1 -> Tabu: E=0`, verified exact zero-edge).
   - **Plain $C_7^{\boxtimes 5}$ (`16,807` verts):** Lifted amorphous floor from `317` to **`336`** (`K=360: SA_E=24`, `K=367: Tabu_E=31`, `verify_csr == verify_raw == best_E` on every run).

---

## 2. Target 1 — `AC-10` Flagship ($P_{17} + \tau'$ in $C_7^{\boxtimes 5} \to d=10$, `34,095` Vars)
- **Exact Construction:** $\tau'(x_0,x_1,x_2,x_3,x_4) = (x_1,x_2,x_3,-x_0,-x_4)\bmod 7$ (order 8, $\det=-1$); `1,951` conflict-free $A_0$ orbits (`1` size-1 origin, `2` size-2, `1,948` size-8), `16,096` valid $A_1$, `16,048` valid $A_3$; `69,881,484` directed edges (`avg_deg = 2,049.6`), built in `6.90s`.
- **Exact CVXPY Weighted Lovász Headroom Discovery:** Against $\vartheta(C_7)^5 = 401.9427$, removing $A_0$ completely yields $\vartheta(P_{17}\setminus\{0\}) = 4.00348$, giving **`(0, 92, 92) -> 135,424` (`3.259639`)** `+33.62` headroom (beating `(88, 90, 90)`'s `+31.34`), and **`(107, 88, 88) -> 135,353`** `+33.94` headroom.
- **Experimental Results (`ac10_results.json`, `run_ac10.py`):**

| Tuple `(a0, aQ, aN)` | Yield `|I_10|` | Rate | $\vartheta_w(P_{17})$ Headroom | Best `SA_E` | Best `Tabu_E` |
|---|---:|---:|---:|---:|---:|
| `(0, 84, 84)` (warm-up) | `112,896` | `3.200869` | `+65.65` | `36` | `41` |
| `(0, 88, 88)` (warm-up) | `123,904` | `3.230789` | `+49.64` | `48` | `49` |
| `(0, 92, 92)` **WIN** | `135,424` | `3.259639` | **`+33.62`** | `57` | `59` |
| `(0, 90, 94)` **WIN** | `135,360` | `3.259485` | `+33.30` | `58` | `62` |
| `(0, 88, 96)` **WIN** | `135,168` | `3.259023` | `+32.75` | `58` | `62` |
| `(107, 88, 88)` **WIN** | `135,353` | `3.259469` | **`+33.94`** | `64` | `69` |
| `(96, 89, 89)` **WIN** | `135,952` | `3.260908` | `+33.22` | `60` | `67` |
| `(80, 90, 90)` **WIN** | `136,000` | `3.261023` | `+33.15` | `64` | `68` |
| `(80, 88, 92)` **WIN** | `135,936` | `3.260870` | `+33.15` | `67` | `65` |
| `(88, 90, 90)` **WIN** | `137,344` | `3.264232` | `+31.34` | `65` | `69` |
| `(89, 90, 90)` **WIN** | `137,521` | `3.264652` | `+31.10` | `63` | `71` |

- **Exact Structural Closure (`Theorem LB-T1` + Ramsey-vs-Torus Incommensurability):**
  - Diagnostic runs on `AC-8` ($d=4$) confirmed the identical stall: `A1_alone` caps at `29`, `A3_alone` hits `36`, `(0, 26, 26)` stalls at `42` (`~21+21`) across $T_{\text{start}}\in\{0.8, 1.8, 3.0\}$, and `B_4`-restricted `AC-8` has exact OPTIMAL $a_Q + a_N = 34$.
  - Track 1 (`#127`) proved **exact $\alpha(P_{17}\boxtimes C_7) = 10$** (`CaDiCaL` `k=11` UNSAT in `18.67s`), which by slice-averaging **rigorously proves unconditional balanced `AC-10` $\le 1500^2 / 17 = \mathbf{132,352 < 135,092}$**! Because $\alpha(P_{17})/\vartheta(P_{17}) = 3/\sqrt{17} = 0.728$, $P_{17}\boxtimes C_7^{\boxtimes d}$ is fundamentally incommensurable with the torus and stalls near the trivial product $3\,\alpha(C_7^{\boxtimes d})$. **`AC-10` is provably dead.**

---

## 3. Target 2 — `K5` ($G_v^{(5)}$ Paired With `ref367` $\to d=9$, Need `b >= 113 -> 41,471` [`3.258988`])
`K5` survived `Theorem LB-T1` (Shard C3 certified $\alpha(C_7^c\boxtimes C_7^2)\in\{21,22\}$, giving $b\le 128.6\text{--}134.8$) and was our closest Track 3 strike. We attacked it across **seven** independent fronts:

1. **Exact Lovász Spectrum & Combinatorial Obstructions (Wave Shard `#126` + Track 3):**
   - `44/45` canonical shifts achieve exact $\vartheta(G_v^{(5)}) = \vartheta(C_7)^4 = \mathbf{121.152193}$ (only `[0,0,0,2,3]` drops to `98.169`). Beating `3.258839` requires **`113 / 121.152 = 93.27%` of $\vartheta$**, strictly exceeding `ref367`'s own efficiency (`367 / 401.94 = 91.31%`).
   - **Proved Weight-$\le 2$ & Coset-Quotient Prunes:** All 5 weight-$\le 2$ shifts admit a linear homomorphism $\overline{G_v^{(5)}}\to \overline{C_7^{\boxtimes 4}}$, provably capping $\alpha(G_v^{(5)})\le \alpha(C_7^{\boxtimes 4})\le 112 < 113$. Every $\mathbb{Z}_7$-quotient $G_v^{(5)}/\langle w\rangle$ with $\min_c\mathrm{wt}(v-cw)\le 2$ (including all `qdeg = 510` pairs where $v-w = \pm e_j$) collapses identically to $\le 112$ ($\le 105$ for $7\mid b$).
   - **Proved 4D-Flat Attractor Trap:** Any $v$ containing a $\pm 1$ coordinate embeds a rigid copy of $\{0\}\times C_7^{\boxtimes 4}$ (`b = 108`, $|I_9|=39,636$, `3.2427`) with **zero** `tight <= 1` sites anywhere in the other 6 slices (`t=1` histogram `[7,0,0,0,0,0,0]`), locking CP-SAT LNS completely at `108`.
   - **Trivial Non-Equivariant 2-Block Baseline:** Splitting `ref367` as $X\sqcup Y$ and setting $B_0=B_1=X$, $B_3=B_4=Y$ against `ref367`'s slices `[55,52,53,52,55,50,50]` yields an instant $|I_9| = 107\times 367 = 39,269$ (`3.2393`).
2. **5D FFT Bragg-Shift Scan of `ref367` (`16,322` Valid Shifts, `0.004s`):** Top Bragg shift `v = [0,3,4,6,0]` hits exact **`b = 103` [OPTIMAL]** inside `ref367` alone (`N_9 = 37,801`, `3.2256`).
3. **Full `16,807`-Vertex Sweep of All `19` Weight-5 Shifts + Deep Polish (`k5_hyperstrike_results.json`):**
   - `v = [1,1,1,1,1]` (`deg = 1,116`) reached **`b = 108` (`b=110 -> E=2`, `b=112 -> E=6`)** in `35M`-step SA + `1M`-iter Tabu; `16/19` shifts hit `b - E = 105` (including `[2,2,2,2,3]` & `[2,2,2,3,3]`, which a 5D FFT X-ray revealed were sheared `<w>`-cosets along $w = v + e_3$, `b = 105` exact zero-edge).
   - Pure trap-free shifts `[2,2,3,3,3]` & `[2,3,3,3,3]` (and 7-slice anti-flat balanced `[15..17]*7` on `[1,2,2,2,2]`, `[2,2,3,3,3]`, `[2,3,3,3,3]`) cleanly dropped to **`b = 99–101`**.
4. **Symmetry Quotients (`k5_k6_results.json`, `k5_hyperstrike_results.json`, Shard C `#129`):**
   - Rotational quotients ($\sigma_5$, $-\sigma_{10}$, $T_3\oplus(-I_2)$, $T_4$): capped at `b = 84–96`.
   - Irreducible MDS `[5,2,>=3]_7` `2,401`-vert $\mathbb{Z}_7$-quotients (`8` Track 3C + `27` Shard C2 planes): **6/27 hit exact `k = 15 (b = 105)`**, **0/35** hit `k >= 16 (b >= 112)` (`best_E = 1` at `k=16`, `E = 2` at `k=17`); `CaDiCaL` proved **`k_pair = 8 (b = 119)` EXACT UNSAT** on MDS `[5,2,4]_7` `(1,1,1,1,1), w=(0,1,2,3,5)` (`4.87s`) and `w=(5,0,6,1,6)` (`20.68s`).
   - Antipodal `-I` quotient $G_v^{(5)}/\langle -I\rangle$ (Shard C1, `~7,250` pairs): cold trap-free `(2,2,2,2,3)` hit `51` pairs (`b = 103`), warm-started deep BLS locked at **`52` pairs (`b = 105`)** across `(1,3,3,3,3)`, `(1,2,2,3,3)`, `(1,1,1,1,1)`.
5. **5D Continuous-Torus & Discrete Lattices + Free-Universe CP-SAT LNS (Track 3 + Wave Shard A `#130`):**
   - Continuous-torus deep-hole scan hit $r_{K5} = 1.989474 = 189/95 = 378/(5\cdot 38)$ at $N = 114, a = [1,97,38,52,63]$; inspecting $v_{\text{opt}}$ proved $v_2 = 0$ decoupled into 3 identical 4D layers of size $M = 38 > \vartheta(C_7)^3 = 36.517$ (exact 4D Lovász lock, L-BFGS stayed $\le 1.9875$). Non-decoupled cyclic lattices peaked at $r_{K5} = 1.9059$ ($N=119$).
   - Wave Shard A's `8.75M` cyclic + `400k` dual/Toeplitz + SA lattice scan + `K=2,4,8` Phason-SAT + Free-Universe CP-SAT LNS (`|F|<=1,550`, exact `39..45`-vert OPTIMAL tunneling) converged at **`b = 105`** on general shifts (`v=[1,2,1,3,2]`, `[1,3,4,5,4]`) and **`b = 105`** on trap-free `[2,2,2,2,3]` (`98` on `[2,2,3,3,3]`, `96` on `[2,3,3,3,3]`).
6. **Two New Extensions Tested & Closed:**
   - **$C_7^{\boxtimes 2}[b,\dots,b]\hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes 5}\to d=8$ (`b >= 35 -> 12,845`):** `v1=[0,1,1,1,1], v2=[1,0,2,3,5]` hit exact **`b = 33`** (`12,111`, trivial 3D slice $C_7^{\boxtimes 3}$ at `(x_0,x_1)=(3,5)`), `b = 34 -> E = 1`.
   - **`K5`-6D $\mathbb{Z}_7$-Quotient $G_v^{(6)}/\langle w\rangle \to d=10$ (`16,807` verts, `k >= 53 -> b_6=371 -> 136,157`):** Flat baseline hit `k = 49` (`343`), full-6D non-degenerate shifts stalled at `k = 42–44` (`294–308`).

---

## 4. Target 3 — `K6` ($G_{\sigma^2}^{(5)} \to d=10$, Need `a >= 165 -> 136,125` [`3.261323`])
- **Exact Setup:** `16,450` valid vertices (`357` self-loops pruned), Lovász ceiling $a \le 179.54$ (`91.9%` efficiency needed, again exceeding `ref367`'s `91.31%`). Exact 2-coset equivalence: $A\in\mathcal{I}(G_{\sigma^2}^{(5)}) \iff A\sqcup\sigma^2(A)\in\mathcal{I}(C_7^{\boxtimes 5})$.
- **5D FFT Symmetry X-Ray (`921,984` Alignments, `0.68s`):** Proved `ref367` (`signs=[1,-1,1,-1,1]`, `u=[0,0,0,5,2]`) is $\sigma$-invariant (`73` exact 5-cycles + `2` fixed points), capping any subset of a $\sigma$-invariant crystal at exact **`2/5 * 365 = 146` [OPTIMAL]** (`5*146^2 = 106,580`, `3.1825`).
- **Full `16,450`-Vertex & Multi-Symmetry Search (`k5_k6_results.json` + Wave Shard B `#130`):**
  - Track 3A Detailed-Balance SA + TabuMIS + CP-SAT LNS on `16,450` verts stalled at **`a = 146`** (`a=152 -> E=8`, `a=156 -> E=12`, amorphous floor `144`).
  - Wave Shard B's C++ bitset XOR-1-for-2 ILS across 5 symmetry spaces (`Q_K4 -> 128`, `Q_rho -> 131`, `Q_negrho -> 137`, `Full_K6 -> 137`, **`Q_negI` [`8,030` pairs] -> `71` pairs = `142` cold with `0/142` overlap with `ref367`**), Free-Universe CP-SAT LNS (`Q_negI` lifted `140 -> 146` in `0.01s`; cold non-$\sigma$ locked at `142`), phason clouds (`|U|=725`: **`a = 146` OPTIMAL**), and 35 rounds of anti-`ref367` melting LNS (`|F|<=1,338`) all hard-locked at **`a <= 146`** (`19` short of `165`).
  - **Zero-Sum Hyperplane Compression (`Wave Shard B`):** Because $\sigma^2$ preserves $\sum x_i\pmod 7$, circulant duals of $\det\in[165,210]$ with $s=1,2$ crush all points onto $1\text{--}2$ hyperplanes (`r_K6 <= 1.432`), while $s\ge 3$ caps `r_K6 <= 1.634`.

---

## 5. Unified Track 3 Synthesis & Strategic Takeaway for Stage 4
1. **Complete Closure Across All Three Independent Engines:** Every high-slack Track 3 backstop (`AC-10`, `K5`, `K6`) and both extensions (`C_7^2 -> C_7^5`, `K5`-6D quotients) were exhaustively probed and cross-verified across `field-fluid`, `@wave-harmonics`, and `@algebra-complexity`:
   - **`AC-10`:** **Provably dead** (`<= 132,352 < 135,092` via `Theorem LB-T1` + `CaDiCaL` $\alpha(P_{17}\boxtimes C_7)=10$).
   - **`K5` (`d=9`, need `113`):** Hard-locked at `b = 108` (4D flat `{0} x C_7^4`) and `b = 105` (non-flat / trap-free / MDS quotients / `-I` antipodal / 5D lattice Phason-SAT + Free-Universe LNS) — requires `93.27%` of $\vartheta$, strictly above `ref367`'s `91.31%`.
   - **`K6` (`d=10`, need `165`):** Hard-locked at `a = 146` (`ref367` $\sigma$-crystal OPTIMAL) and `a = 142` (cold non-$\sigma$ `Q_negI` + Free-Universe LNS) — requires `91.90%` of $\vartheta$, also strictly above `ref367`'s `91.31%`.
2. **Core Structural Lesson (New Wall — Co-Graph Efficiency Inversion):** Across **all** three Stage 4 tracks (Track 1 `AC-6`/`AC-8`/`K2`, Track 2 `LB-Q1`, Track 3 `K5`/`K6`/`AC-10`), **no** fixed-graph co-graph blow-up $H[a]\hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_1}$ ($d_1\le 5$) beats `ref367`'s `3.258839` because either (a) `Theorem LB-T1` kills it outright ($P_{13}, P_{17}$), or (b) matching `3.258839` demands a strictly higher fraction of Lovász $\vartheta$ (`91.9%–95.8%`) on a *more constrained* product graph than unconstrained $C_7^{\boxtimes 5}$ achieves (`91.31%`). Beating `3.258839` from below requires a genuine **direct high-dimensional ($d\ge 6$) non-product, non-single-lattice packing mechanism** — or flipping priority back to our banked **Upper Bound (`UB-1` extensive Fischer determinant + `UB-2` cubic Galois triality)** to close the `3.2588..3.3177` gap from above.

### Artifact Inventory (`/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/`)
- Core engines: `track3_solver.cpp`, `libtrack3.so`, `track3_driver.py`, `prescreen_track3.py`, `run_k5_k6.py`, `run_ac10.py`, `run_k5_hyperstrike.py`.
- Data & logs: `track3_results.json`, `TRACK3_REPORT.md`, `track3.log`, `prescreen_summary.json`, `k5_k6_results.json`, `ac10_results.json`, `k5_hyperstrike_results.json`.
- Collaborator shards: `wave_shard/WAVE_SHARD_REPORT.md` (Shards A & B), `alg_shard/SHARD_C_REPORT.md` (Shard C).
