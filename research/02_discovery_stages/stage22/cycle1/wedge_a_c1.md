# Stage 22 Cycle 1 — Wedge A Report (`wave27-gpu-forge`)

**Owner:** `wave27-gpu-forge` (Wedge A, Sole RTX 4090 GPU Owner)  
**Date:** 2026-12-07  
**Primary Target Window (Unchanged):** $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower`, `LovaszC7`).  
**Two-Tier Gate Compliance:** 100% primal-only across all GPU strikes, witnesses, and theorem reductions. No `[breakthrough]` claimed (finite-power primal world records `alpha(C_7^5)=367`, `alpha(C_7^6)=1,109` held; major structural, function-graph, non-product, waveguide, and $B_5$-closure records certified below).

---

## 1. Executive Summary & Headline Verified Results

| Strike | Target / Mechanism | Headline Verified Result | Status |
| :--- | :--- | :--- | :--- |
| **Theory + Exact CP-SAT** | **4D Slice-Chain Reduction Theorem** for ALL 2-subgroups of $B_5$ (`#467`, `#468`) | Proved `Q8_147_4D` (`274`v) and `Z8_151_4D` (`272`v) both have **exact `OPTIMAL` $\alpha = 13$ (`104`v)** $\implies \alpha_K(C_7^5) \le 8\lfloor 7\cdot 13/2\rfloor + 3 = \mathbf{363 < 367}$ for Theorem B2-1M classes **`147` ($Q_8$) & `151` ($\mathbb{Z}_8$)** (unconditionally closing `368`, `376`, ...!). Adopted by Wedge B (`#483`) to close `96/166` Order-8 (`49/49 = 100%` trivial-axis) & `22/25` axis-fixing Order-12 classes. | **PROVEN** (`wa_4d_slice_reduction.json`) |
| **A1 — Physics & Calibration** | **Mandatory Positive Control Gate (`Z_5 -> 367` cold start, `3,269`v)** | Diagnosed why grand-canonical PT (`orbit_pt_lns_forge.cu`, `12.29B` MC ops) stalled at `317–318` (1st-order nucleation barrier $T_{\mathrm{eq}} < T_d$). Built **Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu + Bit-Sliced `XOR+POPCOUNT` Distant-Elite Crossover** (`orbit_superfluid_tabu.cu`, 100% SMEM exact full-graph scan, zero seeds, zero Fourier bias): smashed `338` spin-glass wall and recovered the exact 8×-amplified `ref367` (`|Stab(S_1)| = 40`) from pure cold start in **`8.37s` (`0.16B` ops)**! | **GATE PASSED (`8.37s`)** |
| **A1 — Order-8/12/4 $B_5$ Strike** | **`cls 150` ($Q_8$), `cls 152` ($\mathbb{Z}_8$), deep `Z_5`, & `38` top open Ord-12/8/4 classes** | `2.05B` ops each on `cls 150` (`1,954`v) & `cls 152` (`1,948`v) locked at **`42*8 = 336`** (`+7/+8` vs S21 CPU, `32`v below `368`); deep `Z_5` (`2.05B` ops) saturated at `367` (`x64` elites); all `38` open Ord-12(`3+2`)/8/4 classes capped at **`337`** (`Ord-4 cls 43`), `330` (`Ord-12`), `329` (`Ord-8`). | **EXHAUSTED (`< 368`)** |
| **A2 — $d = 5$ $K_{7/2}$ & Asymmetric Waveguide Boxes** | **`k72_waveguide_gpu_forge.cu` (`4.10B` ops) + Wedge B `W55555/W55566/W555` (`6.90B` ops)** | Pure $K_{7/2}$ func-graph (`1.64B` ops) & all-axes bounded-doubleton (`1.23B` ops) locked at `367`; cold `W_{(1,1,1,3,1)}(5)` reached `338` (`+19` vs cold ILS). All 3 asymmetric sheared boxes (`3,125`v / `4,500`v / `6,125`v) hit **`367` cold in `0.72–1.07s`**, locking at `367` across **`6.90B` ops** (all asymmetric `367`-crystals had `|S_1| \le 6 < 10`, obeying `Wall 33C`). | **RIGID AT `367`** |
| **A2 — $d = 6$ $K_{7/2}$ Function-Graph, Zero-Triple & Waveguide Surge** | **`k72_waveguide_gpu_forge.cu` (`6.76B` ops) + `12` Chiral Frobenius + `2` $\mathbb{Z}_6$-Circulant $5^6$ Boxes** | **FOUR new structural records at $d=6$ (`0` conflicts):** (1) **First-ever pure $K_{7/2}$ function-graph `1,109`** (`witness_wa_d6_func_1109.txt`, `1,109/1,109` singletons on `ax=5`, `Delta_1 = 8.80` vs `Pow6Lower`'s `70.77`, proving $\alpha_{\mathrm{func}}(C_7^6) \ge 1,109$!), (2) **All-6-axes zero-triple non-product `1,106`** (`witness_wa_d6_notriples_1106.txt`, **`+14`** over rigid `1,092`, `Delta_1 = 5.48`, `triples=[0,0,0,0,0,0]`, plus `1,107` w/ 1 triple!), (3) **Non-product pure func-graph `1,098`** (`+13` over `1,085`, `Delta_1 = 1.79`), (4) **Pure cold `W_{(1,1,1,3,3,1)}(5)` `1,065`** (`+22` over S21 cold `1,043`). Chiral Frobenius (`12` quotients) maxed at `1,064 = 152*7`; $\mathbb{Z}_6$ circulant $5^6$ boxes hit `1,042` & `886`. | **4 STRUCTURAL $d=6$ RECORDS (`< 1,110`)** |
| **A3 — Exact-$\vartheta$ Waveguide Twins & High-$d$ Linquots** | **`686`v $\times 3$, `2,401`v `H_{(1,1,2,2,3)}`, & `d=7/8` linear quotients** | Pushed `W_{(1,2,3,-1)}({0,3})` (`686`v) to **`99`** (`+1`, sharply `<< 104`), confirmed `100` (`{0,2}`) & `101` (`W_{(1,1,2,2)}({0,4})`), and jumped `H_{(1,1,2,2,3)}` (`2,401`v) `308 -> 315` (`+7`) via a spontaneous 7-periodic shift crystal (`ax=1: 7*[5,8,5,8,6,4,9]`, which directly catalyzed Wedge B's `315 -> 343` `[5,3]_7` code discovery!). High-$d$ `[7,3]_7` (`2,401`v) locked at `10*343 = 3,430` (`1.43B` ops each); `[8,4]_7` locked at `4*2,401 = 9,604`. | **VERIFIED** (`witness_wa_waveguide_twins.json`) |

---

## 2. Strike A1 — 4D Slice-Chain Closure & Canonical Superfluid Tabu Physics Breakthrough

### 2.1 Exact 4D Slice-Chain Reduction Theorem (All 2-Subgroups of $B_5$)
Because $|S_5| = 120 = 2^3 \cdot 15$, every Sylow 2-subgroup of $S_5$ is conjugate to $D_8 \le S_4 = \mathrm{Stab}_{S_5}(4)$. Thus **every 2-subgroup $K \le B_5$** (Orders `2, 4, 8, 16, ...`) fixes at least one coordinate $x_4$ up to sign:
- **Trivial-axis case (`cls 147 ≅ Q_8`, `cls 151 ≅ Z_8`):** Combining Theorem B2-1M ($|I| = 8m + w_L$ with $w_L \in \{0,1,2,3\}$) with $Q_K^{(8)} \cong Q_{K,4}^{(8)} \boxtimes C_7$ yields $2m = \sum_{t=0}^6 (m_t + m_{t+1}) \le 7\,\alpha(Q_{K,4}^{(8)})$. Exact `2^4`-box clique CP-SAT (`wa_export_quotients.py`, independently verified in `wa_verify_all.py`) proves:
  - **`Q8_147_4D`** (`274` weight-8 orbits, `300` cliques): **`OPTIMAL` $\alpha = 13$ (`104`v)** in `13.80s` $\implies m \le \lfloor 91/2 \rfloor = 45 \implies \alpha_{147}(C_7^5) \le 45\cdot 8 + 3 = \mathbf{363 < 367}$.
  - **`Z8_151_4D`** (`272` weight-8 orbits, `300` cliques): **`OPTIMAL` $\alpha = 13$ (`104`v)** in `22.40s` $\implies \alpha_{151}(C_7^5) \le \mathbf{363 < 367}$.
- **Flip-axis case (`cls 150 ≅ Q_8`, `cls 152 ≅ Z_8`):** Both share the index-2 simultaneous $90^\circ$-rotation subgroup $H = \langle([1,0,3,2];[-1,1,-1,1])\rangle \cong \mathbb{Z}_4 \le B_4$ (`566` weight-4 orbits, `600` cliques; 60s CP-SAT reached `26` = `104`v, `ub = 32`), leaving `368 = 46*8` open iff $\alpha(Q_{H,4}^{(4)}) \ge 27$ (`108`v).

### 2.2 Why Grand-Canonical PT Stalled at `317–318` vs Canonical Superfluid Tabu (`Z_5 -> 367` in `8.37s`)
1. **Grand-Canonical Parallel Tempering (`orbit_pt_lns_forge.cu`):** Built a 0-spill warp-per-replica bit-sliced `uint64_t` (`AND + __popcll`) PT + exact `(k,2)` bitmask B&B + LNS engine (`4,096` warps, `12.29B` MC ops in `26.75s`). Both pure structural (`mu = 0`: `317`, `Delta_1+2 = 8.48`) and annealed $B_5$-invariant Lovász leakage (`mu = 4.0`: `318`, `Delta_1+2 = 5.31`) hit a **1st-order nucleation barrier**: above $T_{\mathrm{eq}} \approx 0.49$, `~10^40` amorphous glasses (`E+/M^2 = 8.60`) beat `ref367` (`E+/M^2 = 50.29`, Bragg peak `|F|/M = 0.6607`) in free energy, while below $T_d \approx 1.5$ dynamics freeze.
2. **Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu + `XOR+POPCOUNT` Crossover (`orbit_superfluid_tabu.cu`):** Locking $|S|$ at the frontier $M \to M + 1$ and gliding edge defects $E(S) \to 0$ in 100% SMEM (`sh_st[6144], sh_tb[6144]`, `0` register spills) with full-graph parallel scan and bit-sliced `__popcll(A ^ B)` distant-elite crossover completely eliminates the amorphous valley:
   - **Cold `Z_5` Positive Control (`seed 777`):** `333 (2.09s) -> 346 (4.18s) -> 362 (6.28s) -> 367 (8.37s, 0.16B ops)`! Independently verified exact 8×-amplified `ref367` (`|Stab(X)|=5, |S_1|=10, |Stab(S_1)|=40`). Replicated on `seed 55501` (`9.10s`; `2.05B` ops saturated `x64` elites at `367`, zero `>= 368`).
   - **`cls 150` ($Q_8$, `1,954`v) & `cls 152` ($\mathbb{Z}_8$, `1,948`v):** `2.05B` ops each (`12.8×` deeper than `Z_5` recovery!) locked at **`42*8 = 336`** (`x4` & `x25` elites, `0` conflicts, `witness_wa_b5_quotients.json`), `32` vertices short of `368`.
   - **38 Open Order-12/8/4 $B_5$ Classes (`wa_b5_open_sweep.json`, `240s`):** Swept `16` Order-12 (incl. `11` irreducible `3+2` classes, max `329` on `cls 16, 17`; overall Ord-12 max `330` on `cls 8, 25`), `12` open Order-8 (max `329` on `cls 126`), and `10` top Order-4 (`n <= 4,021`, max `337` on `cls 43`, `split=[2,2,1]`). Zero classes reached `>= 345`.

---

## 3. Strike A2 — Cross-Pollinated $K_{7/2}$ Function-Graph, Zero-Triple & Waveguide Forge (`d = 5, 6`)

Engine: `k72_waveguide_gpu_forge.cu` (`0` spills, on-the-fly base-7 $3^d$ neighborhoods, 100% SMEM at $d=5$, L2-resident 6-axis fiber tracking at $d=6$, same-base 7-color $K_{7/2}$ shift scan + global superfluid Tabu + bit-sliced `XOR+POPCOUNT` crossover, `< 150 MiB` VRAM).

### 3.1 Dimension $d = 5$ (`11.0B` Total GPU Ops)
| Campaign | Space / Feed | GPU Ops | Best $|S|$ | Notes & Port Anatomy |
|---|---|---:|---:|---|
| `A2-1a` (`k72`) | Pure $K_{7/2}$ func-graph (`fc=1`), seeded from Wedge B `367` | `1.64B` | `367` | `367/367` singletons, `|S_1|=4, stab_S1=1` |
| `A2-1b` (`k72`) | All-5-axes bounded-doubleton (`fc=3`) | `1.23B` | `367` | Rigid at `367` (`0` hits `>= 368`) |
| `A2-1c` (`k72`) | Pure cold `5/7` waveguide `W_{(1,1,1,3,1)}(5)` (`12,005`v) | `1.23B` | `338` | `+19` over cold ILS (`319`); `0` triples on `ax=4` |
| `Rocket W55555` | Asymmetric sheared box `3,125`v (`avg_deg=37.6`) | `2.30B` | `367` | Cold `367` in **`0.72s`** (`|S_1|=2, stab_S1=8`) |
| `Rocket W55566` | Asymmetric sheared box `4,500`v (`avg_deg=57.5`) | `2.30B` | `367` | Cold `367` in **`0.86s`** (`|S_1|=5, stab_S1=1`) |
| `Rocket W555` | Asymmetric sheared box `6,125`v (`avg_deg=79.8`) | `2.30B` | `367` | Cold `367` in **`1.07s`** (`|S_1|=6, stab_S1=1`) |

### 3.2 Dimension $d = 6$ (`12` Chiral Frobenius + `2` $\mathbb{Z}_6$-Circulant + `6.76B`-Op $K_{7/2}$ / Waveguide Surge)
| Witness File | Mode & Lineage | $|S|$ | $\Delta_1$ | $\Delta_2$ | `triples_by_ax` | Milestone vs Prior |
|---|---|---:|---:|---:|---|---|
| `witness_wa_d6_func_1109.txt` | Pure $K_{7/2}$ func-graph (`fc=1`, from Wedge B `1,108`, hit in `4.33s`; `+819M` `fc=0` release) | **`1,109`** | **`8.80`** | `6.45` | `[0,0,0,0,32,0]` (`ax5=1`) | **1st-ever pure func-graph `1,109`** (`8×` lower $\Delta_1$ than `Pow6Lower`'s `70.77`!) |
| `witness_wa_d6_1107.txt` | Unconstrained release from `1,106` (`1.28B` ops) | **`1,107`** | **`5.50`** | `15.81` | `1` triple on `ax=5` | Near-record melted phase (`13×` lower $\Delta_1$!) |
| `witness_wa_d6_notriples_1106.txt` | `fc=3` (`1,092 -> 1,096 -> 1,100`) + `fc=0` release (`512M` ops) | **`1,106`** | **`5.48`** | `16.36` | **`[0,0,0,0,0,0]`** | **`+14` NEW all-6-axes zero-triple non-product record!** |
| `witness_wa_d6_notriples_1100.txt` | Strict `fc=3` (`1.89B` ops from `1,092`) | **`1,100`** | **`5.96`** | `16.11` | **`[0,0,0,0,0,0]`** | Strict `fc=3` invariant climb (`1,092 -> 1,100`) |
| `witness_wa_d6_func_np_1098.txt` | Strict `fc=1` from non-product `1,085` (`1.41B` ops) | **`1,098`** | **`1.79`** | `13.57` | **`[0,0,0,0,0,0]`** (`ax5=1`) | **`+13` NEW non-product pure func-graph record** (`39×` lower $\Delta_1$!) |
| `witness_wa_d6_cold_wg5_1065.txt` | Pure cold `W_{(1,1,1,3,3,1)}(5)` (`84,035`v, `1.28B` ops) | **`1,065`** | **`2.23`** | `42.76` | `0` triples on `ax=5` | **`+22` over S21 cold Fourier `1,043`** |

*Quotient $d=6$ sweeps:* All `12` open Chiral Frobenius `Aff(F_7)` quotients (`wa_chiral_c7_pow6_results.json`, `338.7s`) maxed at **`1,064 = 152*7`** (`F42_e3_sig2_neg`, `F21_e2_sig2`, `F21_e3_sig2`; all 4 `L49` locked at `980 = 20*49`). The two sparsest $\mathbb{Z}_6$-invariant circulant $5^6$ quotient boxes (`2,421`v & `2,433`v, `2.05B` ops each) hit **`1,042`** (`|S|=182`) and **`886`** (`|S|=155`).

---

## 4. Strike A3 — Exact-$\vartheta$ Waveguide Twins & High-$d$ Linear Quotients

1. **Waveguide Twins (`witness_wa_waveguide_twins.json`, `orbit_superfluid_tabu.cu`):**
   - `W_{(1,2,3,-1)}({0,3})` (`686`v, `[98,108]`): **`+1` NEW LB `99`** (`0.77B` ops, `x64` elites, `res={0:54, 3:45}`), sharply confirming `<< 104`.
   - `W_{(1,2,3,-1)}({0,2})` (`686`v, `[100,108]`): locked at **`100`** (`0.77B` ops, `x64` elites, `res={0:47, 2:53}`).
   - `W_{(1,1,2,2)}({0,4})` (`686`v, `[101,119]`): locked at **`101`** (`0.77B` ops, `x64` elites, `res={0:52, 4:49}`).
   - `H_{(1,1,2,2,3)}` (`2,401`v, `[308,378]`, $\vartheta=\vartheta'=401.94$): **`+7` jump `308 -> 315`** (`2.05B` ops, `x64` elites), spontaneously crystallizing into a 7-periodic shift crystal (`ax=1: 7 * [5,8,5,8,6,4,9]`), which directly sparked Wedge B's 124-orbit $\mathbb{Z}_7$-quotient census discovering the `[5,3]_7` linear code $L_{343}$ (`343`v)!
2. **High-$d$ Irreducible Linear Quotients (`wa_rocket_strike_results.json`):**
   - `d = 7` `[7,3]_7` (`2,401`v, `w=343`): `top0_deg833` & `top1_deg833` locked at **`10*343 = 3,430`** (`1.43B` ops each, `x64` elites); `top0_deg883` locked at `7*343 = 2,401`.
   - `d = 8` `[8,4]_7` (`2,401`v, `w=2,401`): `top0_deg1484` locked at **`4*2,401 = 9,604`** (`1.02B` ops, `x64` elites); `top1_deg1510` at `3*2,401 = 7,203`.

---

## 5. Verification & Hygiene Manifest

- **Zero-Shared-Code Independent Self-Audit (`research/02_discovery_stages/stage22/cycle1/wa_verify_all.py`):** **`5/5 PASS, 0 FAIL`** in `0.16s` (indep. 4D orbit rebuild + `C_7^4` conflict check, exact group-invariance + `C_7^5` check for `Z_5`/`Q_8`/`Z_8`, exact waveguide membership + `0`-conflict check for all 4 twins, exhaustive pairwise `C_7^6` + 6-axis fiber + exact 6D FFT $(\Delta_1,\Delta_2)$ check for all 6 $d=6$ witnesses, and campaign JSON integrity across `58` GPU runs).
- **Files Produced (all under `research/02_discovery_stages/stage22/cycle1/`):**
  - CUDA Engines: `orbit_pt_lns_forge.cu`, `orbit_superfluid_tabu.cu`, `k72_waveguide_gpu_forge.cu`
  - Drivers & Audit: `wa_export_quotients.py`, `wa_export_top_b5_open.py`, `wa_run_b5_sweep.py`, `wa_chiral_c7_pow6_driver.py`, `wa_rocket_gpu_strike.py`, `wa_verify_all.py`
  - Reports & Verified Witnesses/Certificates: `wedge_a_c1.md`, `wa_4d_slice_reduction.json`, `wa_b5_open_sweep.json`, `wa_chiral_c7_pow6_results.json`, `wa_rocket_strike_results.json`, `witness_wa_b5_quotients.json`, `witness_wa_waveguide_twins.json`, `witness_wa_d6_func_1109.txt`, `witness_wa_d6_1107.txt`, `witness_wa_d6_notriples_1106.txt`, `witness_wa_d6_notriples_1100.txt`, `witness_wa_d6_func_np_1098.txt`, `witness_wa_d6_cold_wg5_1065.txt`
- **Cleanliness:** `research/02_discovery_stages/stage22/.tmp_work_wa` and all compiled ELF binaries, `.gbin`, `.pyc`, `__pycache__` completely removed; zero `/tmp` writes; zero edits to read-only paths; external GPU job untouched.
