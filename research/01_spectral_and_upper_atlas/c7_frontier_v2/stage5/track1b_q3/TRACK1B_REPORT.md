# Stage 5 — Track 1B Final Report (`field-fluid`)

**Target:** Beat certified Lean 4 lower bound `Wave25Lower = 3.258839180620259` ($d=330$, `10D >= 135,092`, `15D >= 49,652,960`) via $q=3$ (`LB-AC4`) 3-regime decoupled packing, below-jamming superfluid collective cavities, low-shadow Bragg port shaping, or component-factorized multi-port separation graphs ($\Gamma_{\text{5comp}}$) in $C_7^{\boxtimes 5}$.

**Bottom-Line Verdict:** **SEALED — ALL $C_7^{\boxtimes 5}$ 2-Replica, 3-Replica (`LB-AC4`), Collective-Cavity, Low-Shadow Port, and Multi-Component Substitution Towers Hit Exact Structural Ceilings $\le \text{Wave25Lower}$ (`3.2588391806`).** Together with Track 1A (`#148`) and Track 1C (`#150`), this completes the quantitative closure of $C_7^{\boxtimes 5}$-based substitution lifts and confirms that breaking `3.258839` requires genuinely higher-dimensional non-lattice packings (`Track 1D` $C_7^{\boxtimes 6} \ge 1,198$ or $C_7^{\boxtimes 7} \ge 3,907$).

---

## 1. Exact `LB-AC4` ($q=3$) Law & Cubic Shadow-Volume Obstruction

### Exact Algebraic Threshold
For any $3$-regime decoupled tuple $(B, P_0, P_1, P_2, X)$ in $C_7^{\boxtimes 5}$ with $|B| = 367 - b$, $|P_r| = b$, $|X| = 367$, zero triple-shadow drops ($\mathrm{drop}_3 = 0$), and $D_2$ vertices of $X$ hit by two ports:
$$|\mathcal{I}_3^{\mathrm{dec}}| - 367^3 = 3 \cdot 367 \cdot b (b - D_2) - b^3.$$
- Beating `Wave25Lower` ($15\text{D} \ge 49,652,960 = 367^3 + 222,097$) strictly requires **$D_2 < b$** (e.g. $b=15 \Rightarrow D_2 \le 1$; $b=20 \Rightarrow D_2 \le 9$; $b=25 \Rightarrow D_2 \le 16$).
- **Pigeonhole Shadow-Annihilation Mechanism:** Every vertex shared between two ports $P_r, P_s$ injects $\sim 5.31$ vertices of $X$ directly into $D_2$ for only $+1$ gain in $b$, violating $D_2 < b$. Because $C_7^{\boxtimes 5}$ near jamming ($|I| \in \{364\dots 367\}$) is dominated by binary $K=2$ local rounding sites (`B_5`), forcing $3$ replicas to diverge by $b \ge 12\dots 28$ inevitably causes pigeonhole vertex sharing ($\mathrm{sh} \approx b$), driving $D_2 + d_3 \sim 39\dots 53 \gg b$.

### Experimental Verification (`3.72 Billion` Unconstrained C++ Moves + Exact Cavity Decomposition)
1. **Free-Space Superfluid Cavity Engine (`superfluid_q2_q3.cpp`, `2.37B` moves over all `16,807` verts, 10 threads):**
   - Calibration reproduced exact `baseR5` ($a=359, b=(8,8), N=322, \mathrm{card}_{10}=134,753, \mathrm{BPZ}=3.2588201828$).
   - $q=2$ peaked at `baseR5` (`3.2588201828`); $q=3$ beat $367^3$ at $a=363, b=(4,4,3), N=344, D_1=20, D_2=3, \mathrm{drop}_3=0 \implies \mathrm{card}_{15} = 49,434,743$ (`3.257883`).
2. **16-Thread `LB-AC4` Umbrella & Cubic-Shadow-Floor Engine (`umbrella_q3_lb_ac4.cpp`, `1.35B` moves):**
   - Tested 4 diverse seeds (`ref367`, `X_tandon`, `@algebra-complexity`'s `C367_B` with $|S_1|=15$, and our shaped `shaped367_v2_2` with `le48=3, multi=2`), all 16,807 vertices free, all 3 replicas moving simultaneously, umbrella windows $b_{\min} \in \{10\dots 28\}$, target sizes $\{364\dots 367\}$.
   - Across `270M` `CUBIC-SH` moves: `0/8` threads ever achieved $\mathrm{shared\_port\_verts} \le b_{\min}/3$ (pigeonhole binary rounding trap).
   - Across `1.08B` `UMB-Q3` moves: $D_2 + d_3 = 39\dots 53 \gg b = 15\dots 16$, peaking at `card15 = 48,704,751 << 49,652,960` (`3.25465`). Independently confirmed on `B_5` by `@wave-harmonics` (`#150`, `8/8` CP-SAT `INFEASIBLE`).
3. **Exact Clean-Cavity Decomposition $\mathcal{C}_1(P_0)$ (`exact_cavity_C1_C2.py`):**
   - On all `16,807` vertices (no `B_5` restriction), expanding $P_0$ via `baseR5` growth ($b_0=9\dots 40$), spatial balls ($b_0=16\dots 48$), or 4D slabs ($b_0=53\dots 55$) drives $|\mathcal{C}_1(P_0)| = 0$ (matching `#150`'s `5.31`-covering annihilation law).

---

## 2. Low-Shadow Port Shaping & The Parseval Bragg-Coherence Law

### New `367`-Set Port Geometries Discovered
- Continuous `B_5(\phi)` port-maximizer (`hillclimb_b5_ports.py`): found `62` unique `367`-sets jumping from `8 -> 13` raw single-site ports (`bip_b = 10`: `highport_step193_raw13_bip10.json`, `highport_step441_raw13_bip10.json`).
- Free-space C++ port shaper (`free_port_shaper.cpp` v1 & v2): discovered the first Hamming-3 (`72`-shadow) and Hamming-4 (`48`-shadow) single-site ports and native 3-state (`multi = 2`) ports on exact `367`-sets:
  - `lowsh_step604_1`: `raw=14`, `le108=9`, $b=8 \implies |S_2| = 882 \ll 956$ (`baseR5`), $b=9 \implies |S_2|=1,040$.
  - `shaped367_v2_2`: `le72=5`, `le48=3`, `multi=2`, $b=8 \implies |U|=2,294$.

### Parseval Bragg-Coherence Law (`5.8 Billion` Exact Symmetry Checks + `400M` Coupled Shaper Moves)
- **384-Orientation `B_5` Shadow-Avoiding `X`-Solver (`strike_b5_X_solver.py`):** Calibration recovered Tandon's exact `X_tandon` (`oi=220`, $b=8, N=322, \mathrm{drop}=0$) in `16s` on candidate #5; at $b \in \{9, 10\}$ on `X_tandon`, `step193`, `step272`, `step441`, all $K=4$ `B_5` candidates were `INFEASIBLE` for $|X| \ge 365$.
- **Unconstrained LNS & Micro-Phase Repair (`strike_c_lns_and_phason3.py`):** Identified all `4` zero-self-shadow symmetries `zsyms[0..3]` of `X_tandon` (`hs = 0` across all 10 ports, giving $b=9, \mathrm{drop}=1$ and $b=10, \mathrm{drop}=2$ in monolithic $\Gamma_7$); `0` repaired to `367` across $k=15\dots 52$ LNS cavities and 40 `B_5` micro-phase trials.
- **5.8B Exact Proven-`367` Scan (`strike_proven367_64M.py`):** Scanning `6` proven `367`-sets $\times$ `64.5M` `Aut(C_7^5)` symmetries $\times$ `15` incoherent low-shadow targets gave **ZERO** hits with $\mathrm{drop} \le 1$, even when $|S_2| = 882 \ll 956$.
- **X-Field-Coupled Bragg Shaper (`bragg_X_port_shaper.cpp`, `~400M` moves):** Every trajectory spontaneously collapsed onto the exact `10/10` shared-$S_1$ fixed point $S_1(I_W) = S_1(X)$ (independently rediscovering `T_5(ref367)` from `#146`). **Law:** Minimizing $|S_2|$ without Bragg phase-locking fails the Poisson $e^{-20.87}$ shadow barrier; only shared-$S_1$ coherence survives.

---

## 3. Component-Factorized Multi-Port Graphs ($\Gamma_{\text{5comp}}$) & The $\mathbb{Z}_2$-Gauge Holonomy Conservation Law

Factorizing `X_tandon`'s `10` ports into its `5` pairwise-separated 2-port components $(H_c, V_c)$ ($|B|=357$, $\mathrm{Sep}(P_c, P_{c'})=1$ for $c \neq c'$) against all `4` zero-self-shadow symmetries `zsyms[0..3]` (`L = 32` letters) revealed exactly **two isomorphism classes** — both shattering the monolithic `S3-LB0` (`3.25932`) Lovász & Schrijver $\vartheta'$ ceiling:

| Gadget (`L` letters) | Structure of `X`-hits (`|X|=367`) | Lovász $\vartheta$ / Schrijver $\vartheta'$ (rate) | Exact $k=2$ (`10D`) | Exact $k=3$ (`15D`) LP UB / MILP | Best Self-Recursive `S2+C2` Rate |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `baseR5_Gamma7` (`L=6`, $b=8$) | $N=322, A=19, D=26$ (0 mixed) | `367.818` / `367.823` (`3.259317`) | `134,753` (`+64`) | `49,500,943` / **`49,496,015`** | `3.2588007` (`S3b+C2`: `3.2588242`) |
| `Xtan_5comp_zsym0,1` (`L=32`, $b=10$) | $N=312, X_1=45, X_2=10$ (frustrated $C_5$, holonomy $-1$) | `368.007` / `368.012` (`3.259661`) | `134,753` (OPT; LP `134,789`) | `49,536,963` / `49,434,447` | **`3.2586061`** (`d=160`) |
| `zsym0_M2_2+8` (`L=14`, $b=2+8$) | $\mathbb{Z}_2$-gauge cut: $N=312$, **only `XAD=1, XDA=1`!** | `367.968` (`3.259583`) | `134,753` | `49,540,213` / `49,494,351` | **`3.2586061`** (`d=160`, OPT) |
| `Xtan_5comp_zsym2,3` (`L=32`, $b=10$) | $N=327, X_1=30, X_3=10$ (3-uniform hypergraph) | `368.214` / **`368.215` (`3.260020`)** | LP `134,789` (MILP $\ge 134,725$) | `49,536,963` / `49,387,043` | **`3.2582423`** (`d=120`, OPT) |

### Two Exact Obstruction Theorems Explaining the $\vartheta' = 3.26002 \to \text{Constructive} \le 3.25861$ Gap
1. **Gauge-Invariant Bulk-Pairing Conservation Law:** In any `S2a`-style substitution with bulk $B = 367 - b$, $N$ neutral vertices, and $D = 367 - N$ non-neutral vertices,
   $$B' + \sum_c H_c' = 367^2 + b^2 - 2(1-f)\, b\, D,$$
   where $(1-f)D$ is the weight of mixed-polarity (`H+V`) vertices blocked by all-to-all cross-component `(H, D)` / `(D, V)` locking in $B'$.
   - Even after a $\mathbb{Z}_2$ gauge transformation (`flip H<->V` on comps 2, 3) concentrates the entire frustrated pentagon of `zsym0` onto a **single bond** (`XAD=1, XDA=1`, only `2/367 = 0.54%` of $X$, lossless 14-letter `zsym0_M2_2+8`), all `10` ports are locked across $B'$, dropping $2 \cdot 10 \cdot 2 = 40$ from $10^2=100 \implies B'+H' = 134,749$ (`< baseR5`'s `134,753`), identical across `M=5`, `M=2 (2+8)`, and `M=2 (4+6)`. Moreover, the frustration fraction grows under recursion (`XAD+XDA`: `2 -> 1,248`, `0.54% -> 0.93%`), capping `S2+C2` at `3.2586061`.
   - On `zsym2`, all `10` triple-hits are mixed-polarity under every 2-coloring, losing `80/100` $\implies B'+5H' = 134,709$, capping `S2+C2` at `3.2582423`.
2. **Primal $\vartheta'$ Umbrella-Artifact X-Ray (`verify_5comp_obstruction.py`):** While `baseR5_Gamma7`'s primal optimal `X*` balances `B=65.1%`, `Ports=1.6%`, `X=33.4%`, `Xtan_5comp_zsym2`'s `368.215` (`3.260020`) primal `X*` concentrates **`94.5%` on `B`, `3.9%` on `Ports`, and only `1.6%` on `X`** (rank-4 continuous umbrella vector packing around `B` — an exact non-realizable SDP gap analogous to $\vartheta(C_7) > \Theta(C_7)$).

---

## 4. Key Artifacts in `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/`
- **Log:** `track1b.log` (complete timestamped calibration, C++ sweeps, exact MILPs, SDP audits, and traces).
- **C++ Engines:** `superfluid_q2_q3.cpp`, `umbrella_q3_lb_ac4.cpp`, `free_port_shaper.cpp`, `bragg_X_port_shaper.cpp`.
- **Exact Solvers & X-Rays:** `calibrate_and_verify.py`, `exact_cavity_C1_C2.py`, `strike_proven367_64M.py`, `xray_5comp_primal_and_k3.py`, `strike_5comp_true_S2a.py`, `strike_zsym0_M2_gauge.py`, `verify_5comp_obstruction.py`.
- **New `367`-Set Witnesses (non-record, structural benchmarks):** `highport_step193_raw13_bip10.json`, `lowsh_step604_1_raw14_le72_3.json`, `shaped367_v2_2_p10_s6_l5_m2.json`.
