# Stage 5 Track 1C & Track 2 Quantitative Audit Report

**Agent:** `wave-harmonics`  
**Tracks:** Track 1C (Coupled $2/3$-Replica $B_5$ Phason SAT, Continuous $B_5(\phi)$ Phase Torus & Collective Cavities) + `< 10s`-Gated Track 2 (`F-LB3`/`LB-AC2` $d=6$ Non-Centrosymmetric 2-Coset Pre-Filter)  
**Target:** Strictly beat certified Lean 4 `Wave25Lower.lean` (`3.258839180620259`; 1-step 10D `>= 135,092`; 1-step 15D `LB-AC4 >= 49,652,960`; or `alpha(C_7^5) >= 368`)  
**Verdict:** **Clean, quantitative kill-switch on BOTH Track 2 (`2.05s`) and Track 1C (`baseR5` unbroken in $d=5$ coupled $B_5$ replicas & macroscopic cavities)**, accompanied by **three exact structural discoveries** (`5D FFT` continuous $B_5(\phi)$ phase torus explaining `C367_B`, `5.31`-covering macroscopic cavity annihilation law, and exact `LB-AC4` $b - \delta_2$ shadow barrier).

---

## 1. Track 2 (`F-LB3`/`LB-AC2` $d=6$ 2-Coset Pre-Filter) — Pruned in `2.05s` (`#144`)
- **Cyclic coarse 6D scan (`track2_prefilter.cpp`):** `86,000` restarts across $N_0 \in [605, 655]$ (`1.05s`): `max r_coarse = 2.0792 < 2.10`, best non-centrosymmetric ($2\tau \notin \Lambda_0$) `r_comb = 1.7866`, `k_kiss = 19`, **`0` passed** gates ($r_{\min} \ge 1.90, k_{\mathrm{kiss}} \le 3$).
- **Non-cyclic 2-generator scan (`track2_noncyclic_check.cpp`):** `16` factorizations, `6,400` restarts (`1.00s`): `max r_coarse = 2.0588`, best NC `r_comb = 1.8239`, `k_kiss = 19`, **`0` passed**.
- **Outcome:** Pruned immediately in `2.05s` total with zero SAT compute wasted.

---

## 2. Exact $B_5$ Structural Anatomy, `5D FFT` Phase Torus & `368` Frontier
1. **Exact Calibration & Alignment (`calib_and_align.py`, `b5_aligned_ref367.json`):**
   - Verified `witness_k5_367.json` (`367`, zero-edge) and exact Lean 4 `TandonDataLower.lean` tries (`tB5=359, tS5=8, tPH5=8, tPV5=8`, `X_tandon = tX05 ∪ tXV5 ∪ tXH5` of size `367`, `I10 = 134,753`, `drop = 0`, pure-BPZ `K4a(R70) = 3.258748449`).
   - Both `I_orig = B ∪ S` (`|S1|=8, H=(0,8,0,0,0)`) and `X_tandon` (`|S1|=10, H=(0,10,0,0,0)`, `5` matched adjacent Hamming-2 port pairs) sit `367/367` inside `K = 2` corners of $B_5 = 3T+T^2-T^3-T^4$ (`det = 382`, `max_linf = 0.520`).
2. **Uniqueness of $B_5$ Among 5D Circulant Lattices (`scan_5d_lattices_strike.py`):**
   - Exhaustive scan of all `a_i in [-4..4]` with `det in [368, 435]` (`62` canonical 5D circulant lattices): $B_5$ (`det = 382, r_inf = 1.9791`) is the **unique** top lattice; runner-up (`det = 393, r_inf = 1.8168`) drops to `alpha = 319` under `K = 2` phason CP-SAT.
3. **5D FFT Bragg Discovery of the Continuous $B_5(\phi)$ Phase Torus (`b5_phase_torus_strike.py`, `#147`):**
   - 5D FFT of `@algebra-complexity`'s non-isomorphic `C367_B` (`|S1|=15, |S2|=228, H=(6,6,2,1,0)`, `d_H = 104` from `ref367`) revealed the **exact same 10 $B_5$ Bragg wave-vectors** as `X_tandon`, with broken $C_5$ symmetry and stronger primary peak (`60,856.6` vs `58,796.5`).
   - Exact $B_5$ alignment on `C367_B` hits **`367/367` unique lattice sites** (`max_linf = 0.5274`, `rank_hist = {1: 351, 2: 366, 3: 367}`) at $\phi_B = [1.8363, 6.7083, 0.8813, 6.0206, 0.0018]$.
   - `K = 3` CP-SAT around $\phi_B$ and symmetric phases (`diag_0.500`, `ptsB_K3`, `nearB_02`, `nearB_05`, `phiB_K3_maxH3` with `|S1|=15, H=(7,5,2,1,0)`) solved to `OPTIMAL = 367` in `2–3s` each, uncovering a continuous family of non-isomorphic `367` crystals on $B_5(\phi)$, while `K = 4` CP-SAT (`phiB_K4_368check`) and `891.2M` C++ SA moves (`port_crystal_hunter` `158.5M` steps + `c5_orbit_sa` `732.7M` orbit steps across $C_5, C_6, C_4, C_3$ on full $C_7^{\boxtimes 5}$) confirmed zero `>= 368` independent sets (`c5_orbit_sa` unguided scratch caps: `C5=338, C3=334, C4=326, C6=323`).

---

## 3. Exact Quantitative Obstructions Sealing Track 1C ($q=2$ & $q=3$)

### A. $q = 2$ Collective Ports, Shared-$S_1$ Symmetry & Drop-Tolerant BPZ Regimes
- **Drop-tolerant pure-BPZ thresholds (`strike_drop_tolerant_b12_b40.py`):** Exact Lean 4 `S2a/S3b/K4a` DP confirms `drop >= 1` still beats `3.25883918`: `b=12, c=366 -> 3.258913`; `b=14, c=365 -> 3.258844`; `b=16, c=365 -> 3.259092`; `b=18, c=364 -> 3.259037`; `b=20, c=363 -> 3.258999`.
- **Exact `X_tandon` 10-port / 9-port audit (`strike_xtandon_10ports.py`, `strike_phaselock_xtandon.py`, `strike_xtandon_b9_b10.py`):**
  - Against phase-locked `rotX = T(X_tandon)` (`0/10` self-shadow hits across `1,080` vertices!), all `16` canonical `b = 10` splits have `forb = 1,240..1,268`, `min_drop = 2` (exclusively two cross-shadow collisions `P0[5]∩P1[8]` and `P0[9]∩P1[4]`, giving `c = 365, N = 312, I10 = 134,749, deep_BPZ = 3.258385`), and all `160` canonical `b = 9` splits have `forb = 1,098..1,128`, `min_drop = 1` (`c = 366, N = 317, I10 = 134,752, deep_BPZ = 3.258554`).
  - Exhaustive `46`-crystal $\times$ `64.5M` = `2.97B`-symmetry scan (`sym_scan_x`) on `b = 9` and `b = 10`: `0` zero-drop hits (`best_min_drop = 1` and `2`).
- **Dual Both-Free `q = 2` CP-SAT (`B_5(X_tandon)` `K2+c2`, `V = 934`, fixed `X = rotX`):**
  - `b = 8` max `N`: **PROVED `OPTIMAL`** `w5 = [359, 322, 19, 26, 8, 8, 8]` (`baseR5`, `14.1s`).
  - `(367,367) b >= 9` (`17.9s`), `(367,366) b >= 12` (`3.1s`), `(367,365) b >= 16` (`1.2s`), `(367,364) b >= 20` (`1.4s`): **ALL PROVED `INFEASIBLE`**.
- **64.5M Shared-$S_1$ Clean-Port Cross-Scanner (`shared_s1_scan.cpp`, `0.008–0.012s`/pair):**
  - `X_tandon x X_tandon` immediately recovers `max_clean = 10` (`ov = 32`, driven by `|Stab(S1)| = 40`).
  - All `10` new broken-symmetry `B_5(phi_B)` crystals (`|S1| = 15, |Aut| = 1`, including `C367_B` and `phiB_K3_maxH3`) peak at `max_clean = 3..4` and `min_drop = 10` (`forb = 1,237`), proving that higher `|S1|` without high `|Stab(S1)|` cannot bypass the $e^{-20.87}$ Poisson shadow barrier.

### B. Exact Full-`16,807` Macroscopic Cavity Annihilation Law (`cavity_exact_strike.py`)
- Across **35 macroscopic cavities** carved from `X_tandon` (`NO K=2 restriction` — exact CP-SAT over the full `16,807`-vertex cavity $V \setminus N[B]$):
  - **5D balls (`b0 = 14..75`), 4D slabs (`b0 = 55, 107`), 3D tubes (`b0 = 30, 47`), $B_5$ Bragg hyperplanes (`b0 = 43..98`), `X`-void greedy clusters (`b0 = 14..50`):**
  - Every non-`Xt10` cavity suffered **`|V \ (N[B] ∪ N[X ∩ N[P_0]])| <= 2`** (e.g. `Slab2_x0=01` `b0 = 107`: `freeB = 724` -> **`cav2 = 1`**; `Ball_c3_b75`: `freeB = 621` -> **`cav2 = 0`**).
  - **Physical Mechanism:** Because `X` covers all `16,807` vertices with mean multiplicity `5.31` (`cov == 0: 0`), `P_0` hits essentially every `X`-vertex inside or bordering $V \setminus N[B]$, so $N[X \cap N[P_0]]$ annihilates `99.8%+` of the cavity interior. Even un-pruned $q = 3$ $V \setminus N[B]$ peaked at `I_15 = 49,356,103 < 367^3 = 49,430,863`.

### C. Coupled 3-Replica $B_5$ Phason CP-SAT ($q = 3$, `LB-AC4`: `track1c_q3_b5_3replica.py`)
- **Exact `LB-AC4` algebraic threshold:** For equal-size `367`-sets, $I_{15}(b,\delta_2) - 367^3 = 3b\cdot 367(b-\delta_2) - b^3$ (requiring $\delta_2 < b$ to beat $367^3$, and $b(b-\delta_2) \ge 202 + b^3/1101$ to beat `49,652,960`). Under the `>= 106` verts/port shadow floor (`#148`), three unaligned pairs yield $\mathbb{E}[\delta_2] \approx 6.94 b \gg b$.
- **8/8 Coupled 3-Replica $B_5$ Fixed-$I_0$ CP-SAT Configurations PROVED `INFEASIBLE` (`2.0–7.5s` each):**
  - `B_5(X_tandon)` `K2+c2 (M=934)` vs `rotX`: `(367,367,367) b>=10` (`7.5s`), `(367,366,366) b>=16` (`4.3s`), `(367,365,365) b>=20` (`6.6s`), `(367,365,365) b>=26` (`6.2s`).
  - `B_5(X_tandon)` `K=3 (M=1,146)` vs `rotX`: `(367,367,367) b>=12` (`2.2s`), `(367,365,365) b>=22` (`2.9s`).
  - `B_5(phi_B)` (`C367_B`, `K=3, M=1,146`) vs `rotX`: `(367,367,367) b>=12` (`2.9s`), `(367,365,365) b>=22` (`2.0s`).
- `O(243)` `shadow_min_turbo` (`190.9M` steps) + `sym_scan_x_v2` (`D1 >= 5`) across `14` `q=3` buckets (`b0 = 15..28`) yielded `min_drop = 16..32` (`max I_15 = 48,827,272`), and `coev_turbo_v3` `q=3` confirmed the $b < \delta_2$ valley below `367^3 = 49,430,863`.

---

## 4. Saved Key Artifacts (`/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/`)
- **Logs & Reports:** `TRACK1C_REPORT.md`, `track1c.log`, `b5_aligned_ref367.json`, `seed_data.txt`
- **C++20/OpenMP Engines:** `track2_prefilter.cpp`, `track2_noncyclic_check.cpp`, `sym_scan_x_v2.cpp`, `shared_s1_scan.cpp`, `shadow_min_turbo.cpp`, `x_polish_turbo.cpp`, `coev_turbo_v3.cpp`, `port_crystal_hunter.cpp`, `c5_orbit_sa.cpp`
- **Python Exact CP-SAT & Verification Pipelines:** `calib_and_align.py`, `track1c_q2_b5.py`, `strike_xtandon_b9_b10.py`, `strike_xtandon_10ports.py`, `strike_phaselock_xtandon.py`, `cavity_exact_strike.py`, `scan_5d_lattices_strike.py`, `b5_phase_torus_strike.py`, `strike_b5_k3_s1_breakthrough.py`, `track1c_q3_b5_3replica.py`
- **Discovered $B_5(\phi)$ `367` Crystals:** `crystals_367/` (`phiB_K3_maxH3`, `phase_diag_0.500`, `phase_nearB_02`, `phase_nearB_05`, `phase_ptsB_K3`, etc.)
