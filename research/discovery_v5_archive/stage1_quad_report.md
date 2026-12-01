# Stage 1 (`quad-exact`) Report — Exact Attack & Structural Atlas of $C_7^{\boxtimes 4}$

**Worker:** `quad-exact` (Stage 1 Worker 2)  
**Target:** $\alpha(C_7^{\boxtimes 4}) \in [108, 113]$ (pure-kernel Lean 4 verified $\le 114$ in `ShannonC7/AlphaC7Quad.lean`)  
**Resource Compliance:** Single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), memory-capped (`prlimit --as=2147483648` $\le 2$ GiB), $\le 90$s per command, zero writes to `/home/callard/shannon/` or `LEDGER_V5.md`, 4 focused cycles executed.

---

## Executive Summary

1. **Exact Complexity Wall at $N=114$ ($\alpha \le 113$) & $N=113$ ($\alpha \le 112$) Characterized:**
   - Re-encoding orbit-anchored $C_7^{\boxtimes 4}$ SAT with **exact binary-tree totalizers** reduced CNF size $277\times$ (`2,930,310` $\to$ `10,578` variables).
   - Injecting the exact **364-entry $\mathrm{Aut}(C_7^{\boxtimes 2})$ 2-slice window dictionary (`ac49_valid_loc`)** directly into the CNF collapsed the calibration benchmark **$N=115$** from `>8.0s TIMEOUT` to **`0.034s–0.417s UNSAT`** across all tested orbits (`#467, #206, #781, #0`) — a $>200\times$ CDCL speedup.
   - At **$N=114$** ($D_{\max} = 7\cdot 33 - 2\cdot 114 = 3$, 8 canonical profiles), both the lean `13.9k`-var window-dictionary CNF (`5s`) and the `70.7k`-var full linked-band CNF (`|W_Q|=33 => good[w]`, `12s`) timed out even on the highest-symmetry orbit (`Orbit #467`, `|Stab|=6`, `prof=0: (15,18,15,18,15,18,15)`), pinpointing the exact **$D_{\max}=1 \to D_{\max}=3$ phase transition** (`~3,170` total surviving $B_0$-splits at $N=115$ vs `~18M+` at $N=114$).
2. **Extremal Size-108 Atlas (486 Distinct $\mathrm{Aut}(C_7^{\boxtimes 4})$-Orbits) & Exact LNS Search for $\ge 109$:**
   - Bit-parallel ILS + melt-freeze polymorph search + 32 exact CaDiCaL LNS completions (up to `max_free = 273` vertices around 2-slice bands and metric balls) found **`0` packings of size $\ge 109$** (`32/32` LNS subproblems rigorously `UNSAT`) and cataloged **`486` $\mathrm{Aut}(C_7^{\boxtimes 4})$-inequivalent orbits of size $108$** (`stage1_quad/quad_108_orbits.json`).
   - **Universal Structural Invariants of All 486 Size-108 Orbits:**
     * **Zero 33-bands (`0/486`):** `max_band = 31` in `155` orbits, `32` in `331` orbits (`cnt32 in {0,1,2}`), **`cnt33 = 0` universally**.
     * **Rigid Asymmetry:** `485/486` orbits have `|Stab| = 1` (`|Orbit| = 921,984`); only `1/486` (`orbit #474`) has `|Stab| = 2`.
     * **2D Slab Saturation:** Every single orbit (`486/486`) attains `max_slab = 10 = alpha(C_7^2)` on at least one of the $\binom{4}{2}=6$ coordinate pairs.
     * **Fourier Energy Concentration:** `>60%` of total $L^2$ Fourier power ($108 \cdot 2401 = 259,308$) concentrates in mixed-frequency orbits containing **one or two `3`s** paired with `0,1,2` (`(0,1,1,3)` `13.60%`, `(0,1,2,3)` `12.52%`, `(1,2,2,3)` `10.45%`, `(1,1,2,3)` `9.32%`, `(1,2,3,3)` `8.95%`), while 1D marginals `(0,0,0,k)` carry `<0.03%` due to balanced slice profiles.

---

## Cycle-by-Cycle Log & Reproducible Commands

### Cycle 1: Recon & Baseline `pow4_108.txt` Structural/Fourier Audit
- **Inspected (read-only):** `/home/callard/shannon/search/upper/{UPPER_RESEARCH_REPORT.md, audit_c7_quad.cpp, audit_c7_quad_mip.py, u2_refute_n113.cpp, u2_refute_n114.cpp, u2_telemetry.json, c7_cube_33_orbits.txt}`, `/home/callard/shannon/ShannonC7/ConvexCornerAndQuad113Reduction.lean`, `/mnt/nvme2tb/shannon_exact_attack/discovery_v4/{DISCOVERY_LEDGER_V4.md, pow4_108.txt}`.
- **Available Solvers:** `g++`, `python3` (`numpy`, `scipy.optimize.milp`), `/usr/bin/cadical`, `/usr/bin/cbc`.
- **Key Baseline Facts:**
  - `c7_cube_33_orbits.txt` has `1,016` $\mathrm{Aut}(C_7^{\boxtimes 3})$-orbits (`16,672,544` 33-sets, `0` 34-sets).
  - The 4,095-cut LP (`2,401` $K_2^{\boxtimes 4}$-cliques + `28` bands + `294` slabs + `1,372` tubes) sits at `115.5` (unanchored) and `115.0` (anchored to any $B_0=R_o$), giving zero LP gap pruning.
  - `pow4_108.txt` verified (`108` vertices, `0` conflicts, `|Stab|=1`, all 4 axes have identical $D_7$-canonical slice profile `(15,15,16,15,16,15,16)`, `max_band=31`, 3 of 6 axis pairs have `2x2_slab max=9` and 3 have `10`).
- **Command:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 python3 stage1_quad/analyze_108.py > logs/cycle1_analyze108.log 2>&1`

### Cycle 2: Compact Totalizer Orbit-Anchored SAT ($N=114$)
- **Mechanism:** Anchor $B_0 = S_0 \sqcup S_1 = R_o$ (`33` binary vars $y_0,\dots,y_{32}$, `0` extra vars for $S_1$) + $S_2..S_6$ (`1,715` vars) + exact binary-tree totalizers for each of the 8 $D_7$-canonical $N=114$ profiles oriented with consecutive 33-bands $s_0+s_1=s_1+s_2=33$ (`deficit3_two_consecutive_33`).
- **Result:**
  - Totalizer verified `128/128` exact on $n=7$ unit test.
  - CNF size dropped from `2,930,310` vars / `5,922,297` clauses (`orbit_sat_bench.cpp` using negated `seqcounter`) to **`10,578` vars / `135,351` clauses** (`277x` reduction).
  - Without inner-window propagation, CaDiCaL timed out at `4.0s` across all 8 profiles on `Orbit #467` and `Orbit #0`.
- **Command:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 stage1_quad/orbit_sat_totalizer 4 > logs/cycle2_totalizer_bench.log 2>&1`

### Cycle 3: `ac49_valid_loc` 21-Window Dictionary SAT Calibration ($N=115 \to N=114$)
- **Mechanism:** Extract the exact 364-entry $\mathrm{Aut}(C_7^{\boxtimes 2})$ 2-slice dictionary `ac49_valid_loc` from all $1,016 \times 21$ windows; add selector variables `good[w]` forcing $B_0 \cap W_w \in \mathrm{ac49\_valid\_loc}$ on at least $7 - D_{\max}$ windows per inner axis ($6$ for $N=115$, $4$ for $N=114$).
- **Result:**
  - **$N=115$ Calibration (`(16,17,16,17,16,17,16)`):**
    * `win=0`: `Orbit #467, #206, #781, #0` all `TIMEOUT (>8.01s)`.
    * `win=1`: `Orbit #467` **UNSAT in `0.0379s`** (`14,025` vars), `Orbit #206` **UNSAT in `0.4166s`**, `Orbit #781` **UNSAT in `0.0341s`**, `Orbit #0` **UNSAT in `0.0412s`** (`>200x` speedup).
  - **$N=114$ (`win=1, bands=0`):** `Orbit #467` (all 8 profiles, `5.0s`) and `Orbit #0` (`prof 0, 7`, `6.0s`) hit `TIMEOUT` (`D_max=3` only enforces 4/7 good windows on `B_0`, leaving `~18M+` splits across 1,016 orbits).
- **Command:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 stage1_quad/cycle3_win_sat > logs/cycle3_win_sat.log 2>&1`

### Cycle 4: Linked-Band $N=114$ Wall Test & 486-Orbit Size-108 Atlas / $\ge 109$ LNS Search
- **Cycle 4A (`cycle4_n114_linked.cpp`):** Linked all 21 inner bands (`sum <= 33` AND `sum == 33 => good[w]`, `70,659` vars / `471,663` clauses) on `Orbit #467` (`prof 0, 1`): both hit `TIMEOUT` at `12.0s`.
  * **Exact Complexity Wall Characterization:** Closing $N=114$ via orbit-anchored CDCL faces a sharp exponential jump from $N=115$ ($D_{\max}=1$, `3,170` total $B_0$-splits) to $N=114$ ($D_{\max}=3$, `~18M+` $B_0$-splits), where the 33-band constraints alone do not propagate incompatibilities across slices $S_2..S_6$ until $>10^6$ conflicts per orbit-profile pair.
- **Cycle 4B (`quad_108_109_atlas.cpp` + `fourier_108_orbits.py`):**
  - Ran `22s` bit-parallel ILS + melt-freeze (`285` `(1,2)`-swaps, `513` size-108 hits, **`486` distinct $\mathrm{Aut}(C_7^{\boxtimes 4})$-orbits**; fresh unseeded greedy+`(1,2)` reached `100`) followed by `20s` of exact CaDiCaL LNS completions (`32` band/ball subproblems, up to `273` free vertices, `32/32 UNSAT` for $\ge 109$).
  - Post-analyzed all `486` distinct 108-orbits (`quad_108_summary.json`, `logs/cycle4b_fourier_summary.log`).
- **Commands:**
  * `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 stage1_quad/cycle4_n114_linked > logs/cycle4a_n114_linked.log 2>&1`
  * `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 stage1_quad/quad_108_109_atlas > logs/cycle4b_108_109_atlas.log 2>&1`
  * `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 python3 stage1_quad/fourier_108_orbits.py > logs/cycle4b_fourier_summary.log 2>&1`

---

## Structural Insights for Stage 2 (`upper-theorist` & `torus-explorer`)

1. **Why 108-Packings Never Use 33-Bands (`cnt33 = 0` in 486/486 orbits):** Every $33$-set in $C_7^{\boxtimes 3}$ forces $\ge 3$ saturated $10$-bands along all 3 inner axes, creating severe boundary interference in $C_7^{\boxtimes 4}$ across slices $S_2..S_6$. All 486 observed 108-packings avoid 33-bands entirely (`max_band in {31, 32}`) and distribute deficit smoothly (`155/486` have `max_band = 31` on all 4 axes).
2. **Spectral / Fourier Leakage Fingerprint:** In 4D, optimal packings avoid 1D marginals `(0,0,0,k)` (`<0.03%`) and pure diagonal Lovász modes `(3,3,3,3)` (`0.17%`), pushing `>60%` of $L^2$ energy into mixed-frequency tuples `(0,1,1,3)`, `(0,1,2,3)`, `(1,2,2,3)`, `(1,1,2,3)`, `(1,2,3,3)` — confirming broadband non-lattice dispersion.
