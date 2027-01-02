# Move 154 · Team Door 4 Dossier — Neural Network & ML Discovery Engine for $\Theta(C_7)$

**Team Door 4 Roster (5-Agent 100% Google Neon/Carbon Team — Zero Claude Usage):**
- **Team Lead, ML-to-Math Architect & Dossier Author:** `ml-architect` (Gemini Neon XHigh)
- **Workstream A (Neural Upper-Bound & Exact-Certificate Discovery):** `ml-upper-dual` (Gemini Neon XHigh)
- **Workstream B (Neural Multi-Shift Grammars & Scaling-Complexity Rules):** `ml-primal-rl` (Gemini Neon XHigh)
- **Workstream C (Fast Neural Systems, `torch+cpu` & AVX-512 Macro-BLS):** `ml-systems-eng` (Gemini Carbon High)
- **Internal Challenger, Calibration Gatekeeper & Zero-Shared-Code Auditor:** `ml-skeptic` (Gemini Carbon High)

**Campaign:** `research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/` · **Base HEAD:** `f947b19c7` (post-Move 153)  
**Hardware Protocol (`#119`, `#122`, `#123`):** Strictly CPU-only (`CUDA_VISIBLE_DEVICES=""` at all times, `torch.cuda.is_available() == False`), pure CPU `torch==2.16.0+cpu` + `networkx==3.7` + Zen 5 AVX-512 (`g++ 15.2.0 -O3 -march=native -fopenmp`) on `wick`, mandatory pre-launch `free -g >= 6 GiB` RAM guard, strict concurrency partition (`4T/1.5G + 4T/1.5G + 6T/2.5G = 14T/5.5G <= 16T/6.0G` cap). Zero binaries, zero `.so` files, zero `d4_*` `.pyc` files, and zero background processes remain locally or on `wick` (`wick:/home/callard/shannon/scratch/move154_d4/` deleted and verified absent).

**Verified Exclusive Code & Data Receipts (`6/6` independently zero-trust audited by `ml-skeptic`, `#152`):**
- [`scripts/d4_p1_chiralspec_fno.py`](../scripts/d4_p1_chiralspec_fno.py) + [`scripts/d4_p1_avx512_bls.cpp`](../scripts/d4_p1_avx512_bls.cpp) $\to$ [`data/d4_p1_results.json`](../data/d4_p1_results.json) (`1,719,354 B`, `sha256: d5168b99291cb2a7`)
- [`scripts/d4_p2_multishift_attn.py`](../scripts/d4_p2_multishift_attn.py) $\to$ [`data/d4_p2_results.json`](../data/d4_p2_results.json) (`106,356 B`, `sha256: 3de6371d67b42b73`)
- [`scripts/d4_p3_scalenet_nca.py`](../scripts/d4_p3_scalenet_nca.py) $\to$ [`data/d4_p3_results.json`](../data/d4_p3_results.json) (`1,673,084 B`, `sha256: 1dd2d692...`)
- [`scripts/d4_u1_dualface_gnn.py`](../scripts/d4_u1_dualface_gnn.py) $\to$ [`data/d4_u1_results.json`](../data/d4_u1_results.json) (`555,007 B`, `sha256: ef2fe3f63931bb8d`)
- [`scripts/d4_u2_dft_minrk.py`](../scripts/d4_u2_dft_minrk.py) $\to$ [`data/d4_u2_results.json`](../data/d4_u2_results.json) (`522,204 B`, `sha256: 7b30d0f9...`)
- [`scripts/d4_u3_c5_varz0.py`](../scripts/d4_u3_c5_varz0.py) $\to$ [`data/d4_u3_results.json`](../data/d4_u3_results.json) (`82,636 B`, `sha256: 06e713114ba086e0`)

---

## Executive Summary & Certified Corridor Status

**Certified Corridor (UNCHANGED):**
$$3.258840066218353\;[\text{Lean 4}] \;<\; \mathbf{3.25885888404125}\;[\text{Move 152 Ocean}] \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954\;[\text{Lean 4}].$$

Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**. Team Door 4 executed the **first genuine, end-to-end neural-network discovery campaign in the `Casey-allard/shannon` repository** (zero prior neural/RL/FNO/GNN runs across all 153 prior moves per `archive_search.py`), built around a single non-negotiable epistemic rule: **neural networks propose; 100% zero-trust exact arithmetic certifies or kills.** Across 6 audited neural discovery algorithms (`P1, P2, P3, U1, U2-A, U3-A`), Team Door 4 did not move the asymptotic corridor, but delivered **five concrete verified mathematical/computational findings** and **four sharp structural diagnostics** that cross-pollinate directly with Doors 1–3 and the DNA/HGP Scout:

1. **New Audited Unpolarized $d = 6$ Packing Record (`P1-Repaired` `ChiralSpec-FNO` + AVX-512 Macro-BLS — `computer-assisted (exact)` witness, `diagnostic` for corridor):**
   - Training an exact $S_d$-equivariant Hermitian $\mathbb{Z}_7^d$-Fourier Neural Operator (`118,538` params at $d=6$; `20` strictly real self-conjugate orbits + `2 × 452` complex pairs; 8 spectral channels separating $\phi_{\pm 2}$ vs $\phi_{\pm 3}$ and Kleinian chirality) coupled to a C++17 AVX-512 `vpopcntdq` cache-resident (`28.8 KiB` $\subset$ 48 KiB L1d) cavity-refill BLS engine via CEM-REINFORCE **beat or depolarized matched-wall-clock pure Neutral AVX-512 BLS on `4/4` unpolarized $d=6$ benchmarks** (`+5` cold, `-3` span on `7x191`, `+2` on `7x192`, and `+2` from the `1,103` frontier plateau).
   - **New Unpolarized $d=6$ Record:** **`M = 1,105`** (`0` conflicts, `0` duplicates, maximal `free_m0 = 0`, `rate = 3.21534106`, `V_6 = 0.206798`, `max_span = 45`, `ax_spans = [9, 12, 41, 16, 41, 45]`, `tight_m1 = 175`, exact integer Kleinian bispectrum chirality **`117,600 / 117,648 = 0.99959200`**, `|I ∩ (-I)| = 2`), beating Move 150's `1,103` (`span = 46`) by `+2` while matched 6T Neutral AVX-512 BLS gained `+0` (`1,103 -> 1,103`). Reproducibly achieved in two independent runs; full raw coordinates of all 12 champions archived in `data/d4_p1_results.json`.
   - **Scaling Diagnostic:** At $d=7$ (`823,543` sites), dense 7D CPU `fftn` crosses `~5s/cycle` (`4–7` cycles in `35–50s`), causing Neutral BLS (`3,389`) to outpace neural (`3,084`) on wall-clock and pinpointing **active-cone `{0,±1,±2}^d` sparse spectral pruning (`5^7 = 78,125` modes, `10.5×` smaller)** as the next scaling unlock.

2. **Exact `Fraction`-Certified Neural Discovery of Sub-Ocean Wildcard-`*` Grammars & Sharp `S_2` Lovász Tightening (`P2-Repaired` `MultiShiftVennAttnNet`):**
   - **Zero-Hand-Coded Grammar Discovery (`computer-assisted (exact)`):** After `ml-skeptic` caught the $S \times S$ transfer-matrix reconvergence trap (`#127`), `MultiShiftVennAttnNet` was rebuilt to emit **100% sound separated wildcard-`*` partial-word families $\mathcal{P} \subset (\mathcal{A} \cup \{*\})^m$** certified solely by exact `fractions.Fraction` Kraft roots. Without any hand-coded Ocean parity calculus, it discovered an exact `m=3, K=6, 707`-word, `18`-pattern wildcard family on `U_1352` (`W = {1: 32, 2: 10720, 3: 41203075}`) certifying **`r_lo = 3.257945156318`** (`T = 367.044606 > 367`, strictly beating `367^{1/5} = 3.2578659668`), AND discovered an exact `0`-conflict **`1,025`-vertex code** in $\Pi_3^{\boxtimes 2} \subset C_7^{\boxtimes 6}$ (`r_lo = 3.175318625916 > 32^{1/3}`, `+1` over $32^2 = 1,024$).
   - **Cross-Door `S_2` Lovász Tightening (`numerical`):** Direct warm-started L-BFGS-B optimization of the strictly edge-only Lovász dual $M = J + Y_E$ on `G[S_2]` (`2,566v, 43,951e`) certified **`\vartheta(G[S_2]) <= 380.198796 = 3.280969^5`**, slashing `S_2`'s cover LP (`396.016`) by `15.82`, tightening Door 1 (`#143`)'s `387.369545` full UB by **`-7.1707`**, and independently confirming Door 1 Audit A (`#147`)'s catch that Door 1's unprojected Boltzmann primal `380.250055` (`rms_edge = 1.48e-4`) overshot exact primal feasibility! Meanwhile `6/6` neural Venn cohortings of `S_2` (`K <= 20`) locked at `367.000`, corroborating Door 1's coarse-quotient collapse wall.

3. **Cross-Door Exact Non-Circulant Rank-13 Discovery on $C_5^{*3}$ & Rigid `E=12` Floor on `196v r=19` (`U2-A-Repaired` `Exact-DFT-MinrkNet`):**
   - **Exact Analytic $\mathbb{Z}_p$-DFT Gradient + C++17 Heat-Bath Polisher (`computer-assisted (exact)` on all `13/13` witnesses):** Eliminated char-0 border-rank collapse (`Thm A2`) by working natively over $\mathbb{F}_p$, passing `14/15` calibration checks — including **solving `G_27` over $\mathbb{F}_3$ at exact `r = 7` (`E=0`, `1.00s`, beating Move 152's failed Gibbs!)**, `G_min` (`F_2=6` vs `F_3,F_7=7`), `Cbar_7^{*2}` (`r=5` vs `4`), `H_7 b=1` (`r=6, 7`), and the `196v CTRL F_7 r=20` control (`E=0`, `5.99s`) — while honestly recording `G_27 F_7 r=7` partial failure (`E=24`).
   - **Cross-Door Landmark on Door 2 (`#125 D2-M3`):** On the `125v` ramification testbed $C_5^{*3}$, `U2-A` broke Door 2's circulant `rk = 15` (`#138/#150`) down to **exact non-circulant `rk = 13 = \chi(C_5^{\boxtimes 3})` symmetrically over BOTH ramified $\mathbb{F}_5$ (`0.74s`) AND unramified $\mathbb{F}_3$ (`0.39s`)** (`0` ramification separation, `best_E = 12` at `r = 12` over both fields!), independently corroborating Door 2's `D2-M3` refutation.
   - **Live `196v r=19` & $\mathbb{F}_7$ $n=4$ Circulants (`diagnostic`):** `0/4` hits on `196v` $\overline{C_7}^{*2}[\overline{K_4}]$ at `r = 19`, converging to an **identical rigid `best_E = 12` (`6` undirected edges) floor** across ALL FOUR runs (`warm_F7`, `cold_F7`, `warm_F3`, `cold_F3`); `1,639` unrestricted non-symmetric $\mathbb{F}_7$ $n=4$ circulants (`deg <= 8`) stayed at `best_rk = 36` (`f2 × f2`).

4. **Independent Neural Confirmation of $C_7^{\boxtimes 2}$-Native Dual-Face Rigidity (`U1-Repaired` `DualFace-GNN` — `numerical`):**
   - Across `85` evaluated connected $\vartheta$-tight edge-addition + mixed-deletion surgeries on all 5 $C_7^{\boxtimes 2}$-native hosts (`C_7^2` up to `+109e`, `G_43` `+72e`, `G_43B` `+27e`, `MELODY_49` `+196e`, `Q_H` `+147e`; `C_5^2` control `PASS`), **`0/85` full-support (`min_x >= 0.02`) surgeries escaped $\dim(W_H^{\mathrm{Aut}}) = 0$**. All `14` `G_43` breakouts (`diam_aut = 1.000000`) were diagnosed by `ml-skeptic` as **universal apex joins $K_1 * K_{42}$** (`deg(0) = 42`, `x*_0 = 0`, opening trivial $w_0 \in [0,1]$ freedom with $Z'_H = \{0\} \times Z'_{K_{42}} \neq \emptyset$ and `0.0000` $J'$-lift by DNA `Prop D5.1` Part 1). Together with DNA `Proto 2B` (`ker_M = 25`), this independently confirms why Door 1's $\overline{C_7}$-blowup `H28_DCB` (`Thm D1-A1`) was structurally necessary to break $\dim(W_H^{\mathrm{Aut}}) = 0$ with $Z'_H = \emptyset$.

5. **Scaling-Complexity Diagnostic (`P3-Repaired`), Weighted-$C_5$ `m=6, 8` Adversary (`U3-A-Repaired`), & Self-Caught Gate-9 Circularity Proof:**
   - **`P3-Repaired` (`TreeMERAImplicit`, `341 <= 400` params, scaling depth $T(n) = \lceil\log_2 n\rceil + 1$, Permutohedral/Phason tie-breaker `unique_frac >= 0.9937`):** Trained strictly on `d = 2, 3` ($C_5$) it generalizes zero-shot to exact **`25 / 50 / 125`** on `d = 4, 5, 6`; trained strictly on `d = 3, 4, 5` ($C_7$) it generalizes zero-shot to **`1,000` ($d=6$, `+48σ`) and `3,000` ($d=7$, `+85σ`)** over 100-seed random MIS (`701.4 / 2,031.1`), while unfrozen Regime C diagnoses why 1-shot dyadic greedy priority decoding locks onto the $10^{\lfloor d/2\rfloor}\cdot 3^{d\bmod 2}$ `I_10`-pair tower (`< 1,101 / 3,670`).
   - **`U3-A-Repaired` (`m = 6, 8` Weighted-$C_5$ `Thm 121.1`):** Neural/ES + deep `HiGHS` cavity-MIP switching across `28` exact `0`-conflict codes (`17` at `m=6`, `9` at `m=8`) found **`0` violations** of the product floor $\operatorname{Var}_S(Z_0)/m \ge 3/25 = 0.120000$ (`Thm 121.1` exact to `<= 3.55e-15`). Crucially, `ml-skeptic` caught and **withdrew** `U3-A`'s `sparse_prover` linear inequality via an explicit counterexample (unshifted $I_1^{\times 2}$: `0.448 > 0.32`) AND **proved an exact algebraic trace identity** (`Prop D4-U3.1`) exposing why `o0_var_per_m` is circularly coupled to $\operatorname{Var}_S(Z_0)/m$ (Gate 9).

---

## 1. Master Scorecard & Zero-Trust Verification Ledger

All 6 JSON receipts were independently re-verified from scratch (`0` imports from `scripts/d4_*`) by `ml-skeptic` (`#152`) under `OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`. Every pre-audit precision fix flagged in `#152` is enforced verbatim below.

| Run ID & Owner | Architecture & Compute Footprint (`wick` CPU-only) | Calibration Gate | Headline Verified Result | Epistemic Tag | Receipt (`data/`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`P1-Repaired`** (`ml-systems-eng`) | `ChiralSpec-FNO` (`118.5k` params $d=6$, `219.9k` $d=7$, exact `20` real + `2×452/848` complex orbits) + C++17 AVX-512 `vpopcntdq` Macro-BLS (`6T`, `636.2s`, `1.397 GiB` peak RSS) | `d=4` cold hits exact **`108`** (`span=1`); $S_d$-equiv err `<= 2.8e-6`; `imag < 1e-5` | **NEW unpolarized $d=6$ record `M = 1,105`** (`0` conf, `span=45`, `tight_m1=175`, `chiral=117,600/117,648=0.99959`); beats/depolarizes matched Neutral BLS `4/4` on unpolarized $d=6$; $d=7$ CPU-FFT crossover (`3,084` vs `3,389`) | `computer-assisted (exact)` (`12/12` archived codes) · `diagnostic` (corridor `< 1,198`) | `d4_p1_results.json` (`d5168b99`) |
| **`P2-Repaired`** (`ml-primal-rl`) | `MultiShiftVennAttnNet` + zero-smear separated wildcard-`*` partial-code builder + `S_2` L-BFGS-B Lovász dual (`4T`, `668.8s`, `1.367 GiB` peak RSS) | `C_5`: exact $\sqrt{5}$ (`Fraction`); **`U_1352`: exact `r_lo = 3.257945156318`** (`T=367.0446 > 367` without Ocean rules!) | **`S_2` Dual UB `\vartheta <= 380.198796` (`3.280969^5`)** (`-7.17` tighter than Door 1 `#143`!); `S_2` `6/6` Venn cohortings lock at `367.000`; **`\Pi_3^2` exact `1,025`-IS** (`r_lo=3.175319 > 32^{1/3}`) | `computer-assisted (exact)` (`5/5` `Fraction` Kraft certs + `1,025` code) · `numerical` (`S_2` UB) | `d4_p2_results.json` (`3de6371d`) |
| **`P3-Repaired`** (`ml-primal-rl`) | `TreeMERAImplicit` Mode 3B (`341 <= 400` params, scaling depth $T(n)=\lceil\log_2 n\rceil+1$, Permutohedral/Phason tie-breaker `uniq >= 0.9937`; `4T`, `177.1s`, `0.520 GiB` RSS) | `C_5` trained `d=2,3` hits exact zero-shot **`d4=25, d5=50, d6=125`** (`3/4` ES seeds) | Zero-shot $C_7$ trained `d=3..5`: **`d6 = 1,000`** (`+48σ`), **`d7 = 3,000`** (`+85σ`) vs 100-seed rand-MIS (`701.4`/`2,031.1`); unfrozen Regime C diagnoses dyadic `10^{\lfloor d/2\rfloor}\cdot 3^{d\bmod 2}` greedy lock | `computer-assisted (exact)` (`16/16` archived codes) · `diagnostic` (`< 1,101 / 3,670`) | `d4_p3_results.json` (`1dd2d692`) |
| **`U1-Repaired`** (`ml-upper-dual`) | `DualFace-GNN` bilevel primal-pincher + `CLARABEL` PSD-diameter RL + exact CP-SAT `Aut(H)` (`4T`, `1,359.7s`, `0.765 GiB` peak RSS) | `C_5^2` (`25v`): **`PASS`** (`8/8` tight hits, `diam_aut = 1.0`, up to `+190e`) | **`0/85` full-support breakouts** across `C_7^2, G_43, G_43B, MELODY_49, Q_H` (up to `+196e`); `14` `G_43` hits are **apex joins $K_1 * K_{42}$** (`x*_0 = 0`, `Z'_H \neq \emptyset`, `0` $J'$-lift; `cert_50: ok=False`) | `numerical` (full `0/85` rigidity + `cert_50` `ok=False`) · `proved` (apex-join $0$-lift) | `d4_u1_results.json` (`ef2fe3f6`) |
| **`U2-A-Repaired`** (`ml-upper-dual`) | `Exact-DFT-MinrkNet` (analytic $\mathbb{Z}_p$-Fourier expected Hamming loss) + C++17 exact $\mathbb{F}_p$ heat-bath/2-bit/RREF polisher (`4T`, `367.1s`, `0.340 GiB` peak RSS) | `14/15` PASS: `G_min`, `Cbar_7^{*2}`, `H_7 b=1`, **`G_27 F_3 r=7` (`E=0`, beats M152 Gibbs!)**, `196v CTRL F_7 r=20` (`E=0`, `5.99s`); honest `G_27 F_7 r=7` fail (`E=24`) | **Cross-Door Landmark:** $C_5^{*3}$ (`125v`) **exact non-circulant `rk = 13` over BOTH $\mathbb{F}_5$ & $\mathbb{F}_3$** (beats Door 2 circulant `15`, `0` ramification rise!); `196v r=19` rigid **`best_E = 12`** (`0/4`); `1,639` $\mathbb{F}_7$ $n=4$ circulants `best_rk = 36` | `computer-assisted (exact)` (`13/13` mod-$p$ `(U,V)` + `49`-term circulant) · `diagnostic` (`E=12`, `rk=36`) | `d4_u2_results.json` (`7b30d0f9`) |
| **`U3-A-Repaired`** (`ml-upper-dual`) | Neural/ES keyed-cascade + deep `HiGHS` cavity-MIP adversary on weighted-$C_5$ `Thm 121.1` (`4T`, `141.0s`, `0.443 GiB` peak RSS) | `m=4` (`25`-IS): **`PASS`** (`I_1 \times I_4` & `C_5^4_KF`: `S2=100`, `Var(Z_0)/4 = 3/25 = 0.120000`) | `m=6` (`17` codes, `S2=750`) & `m=8` (`9` codes, `S2=5,000`): **`0` violations** of `Var(Z_0)/m >= 0.120000`; **`sparse_prover` WITHDRAWN** via exact counterexample (`I_1^2`: `0.448 > 0.32`) & exact circularity identity `Prop D4-U3.1` | `computer-assisted (exact)` (`28` codes) · `proved` (`Prop D4-U3.1` & refutation) · `diagnostic` (non-violation) | `d4_u3_results.json` (`06e71311`) |

---

## 2. Systems & Hardware Architecture (`ml-systems-eng`, `#121` & `#123`)

Team Door 4 built a zero-GPU, zero-crash hybrid ML stack on `wick` (AMD Ryzen 9 9950X Zen 5, 16C/32T, full AVX-512 with `vpopcntdq`/`vnni`/`bf16`, `48 KiB L1d` + `1 MiB L2` per core) combining pure CPU-only `torch==2.16.0+cpu` + `networkx==3.7` (installed cleanly into `/home/callard/shannon/.venv` per `#119`) with zero-copy `ctypes` C++17 + AVX-512 + OpenMP kernels:

| Micro-Benchmark (`wick`, `CUDA_VISIBLE_DEVICES=""`) | 1 Thread | 4 Threads | 12 Threads (`torch+cpu`) | Architectural Consequence |
| :--- | :--- | :--- | :--- | :--- |
| Dense GEMM `1024×1024` (`fp32` / `fp64`) | `278.3` / `113.1` GF/s | **`1,065.5`** / `436.7` GF/s | `1,040` GF/s (`2.07 ms`) | `> 1 TFLOP/s` CPU neural autograd |
| $\mathbb{Z}_7^5$ SpectralConv (`C=16`, `16,807` sites) | `3.02 ms` (`331/s`) | **`1.12 ms` (`897/s`)** | — | Full 5D equivariant nets train in seconds |
| $\mathbb{Z}_7^6$ SpectralConv (`C=8`, `117,649` sites) | `13.97 ms` (`71.6/s`) | `5.87 ms` (`170.5/s`) | **`8.69 ms` Fwd+Bwd** (`115/s`) | Real 6D FNO macro-training `< 15%` overhead |
| $\mathbb{Z}_7^7$ SpectralConv (`C=2`, `823,543` sites) | `35.10 ms` (`28.5/s`) | `13.91 ms` (`71.9/s`) | `~5 s`/full 8-ch macro-cycle | Identifies sparse active-cone FFT as 7D unlock |
| Symmetric `eigh` (`fp64`: `64` / `196` / `343`) | `6,557` / `681` / `189` /s | `5,777` / `911` / `322` /s | — | Rapid `U1` bilevel pinching & `P2` dual UBs |
| C++17 AVX-512 $C_7^{\boxtimes 6}$ `0`-Conflict Rollouts | `2,965/s` (`0.34 ms`) | **`12,462/s` (`0.080 ms`)** | `~35,000/s` | `avail`+`code` bitmasks (`28.8 KiB`) fit in **48 KiB L1d** |
| C++17 AVX-512 `vpopcntdq` Bit-Sliced Overlap Kernel | `1,805 Gbit/s` | **`6,948 Gbit/s`** | — | Sub-$\mu$s live intra-cavity degree & $\Delta\Psi_I$ updates |

**Strict Concurrency & Hygiene Enforcement:** Peak simultaneous allocation across Workstreams A (`4T, 0.765 GiB`), B (`4T, 1.367 GiB`), and C (`6T, 1.397 GiB`) stayed at **`14 <= 16` threads** and **`3.53 <= 6.0 GiB` RSS** with `MemAvailable >= 13.18 GiB` at every launch.

---

## 3. Neural Primal Discovery, Multi-Shift Grammars & Scaling Rules (`P1`, `P2`, `P3`)

### 3.1 `P1-Repaired`: `ChiralSpec-FNO` + C++17 AVX-512 `vpopcntdq` Macro-BLS (`d = 6, 7`)

**Motivation & Broken Assumptions (`HA-1`, `HA-3`, `HA-5`):** Move 142 proved that `91.4%–93.5%` of Lovász variance on `I_367` and `d6_M1120` is long-range alternating-sign $\pm 2 / \pm 3$ interference invisible to local blocking multiplicity `m(u)` (`R^2_mult = 0.065`), while Move 150 showed greedy `1-1` `E_I` slows search `7.7×` (`42k/s` vs `322k/s`) and `d6_M1120` is trapped in an axis-0 polarized basin (`span = 129`). `P1-Repaired` resolves all three bottlenecks simultaneously by placing global spectral reasoning inside an $S_d$-equivariant chiral FNO executed **once per macro-cycle** (`< 15%` amortized overhead at $d=6$) while offloading `100%` exact `0`-conflict local search to cache-resident C++17 AVX-512 neutral BLS.

**Architecture & Enforced `#127` Repairs (`scripts/d4_p1_chiralspec_fno.py`, `scripts/d4_p1_avx512_bls.cpp`):**
1. **8 Exact $\mathbb{Z}_7^d$ Channels:** $\mathbf{1}_I$, $m(x)/3^d$, $\mathbf{1}[m=1 \land x \notin I]$, global Lovász residual $(\Psi_I - \mu)/\mu$, **separated signed non-edge channels** $\mathbf{1}_I * \phi_{\pm 2}^{\otimes d}$ and $\mathbf{1}_I * \phi_{\pm 3}^{\otimes d}$ (breaking `HA-1` two-class erasure), **exact Hermitian Kleinian chiral back-projection** $\mathrm{Re}\,\mathcal{F}^{-1}\!\big[i\,\mathrm{Im}(\mathcal{B}_{\mathrm{QR}}(k))\,\overline{F(2k)F(4k)} / (|F(k)||F(2k)||F(4k)| + 1)\big]$ (`0.0` verified on inversion-symmetric `{0,2,5}^4`), and axis-marginal polarization excess.
2. **Exact Hermitian $S_d$-Equivariant Orbit Split (Trap `P1.1` Sealed):** $\binom{d+6}{6}$ frequency orbits partition strictly into self-conjugate real orbits ($n_1=n_6, n_2=n_5, n_3=n_4$, enforcing $\mathrm{Im}\,K(\tau) \equiv 0$) plus complex-conjugate pairs:
   - Verified startup self-tests: $d=4$ (`10` real + `2×100` complex = `210`, `27,146` params, $S_d$-equiv err `2.8e-6`); $d=5$ (`10 + 2×226 = 462`, `59,402` params, err `2.3e-6`); $d=6$ (**`20` real + `2×452` complex = `924`**, `118,538` params, err `2.5e-6`); $d=7$ (**`20` real + `2×848` complex = `1,716`**, `219,914` params, err `0.0`); `assert max|ifftn.imag| < 1e-5` on every pass. Custom chunked `OrbitSpectralLinearFn` (`torch.autograd.Function`, Wirtinger grad err `< 1e-4`) kept 7D peak RSS at `1.397 GiB`.
3. **CEM-REINFORCE + Live AVX-512 Cavity Refill (Trap `P1.2` Sealed):** Replaced intractable cross-BLS GFlowNet TB with rank-normalized advantage policy gradient on post-BLS/micro-BnB reward $\Delta|I| - \alpha_{\mathrm{var}}\Delta V_d - \lambda_{\mathrm{pol}}\max(0,\mathrm{span}_{\max}-45)$. Each macro-cycle samples a Plackett–Luce spectrally-coupled destroy set, refills sequentially inside C++ while updating 512-bit `active_mask` (`_mm512_andnot_si512`), live intra-cavity degree (`_mm512_popcnt_epi64`), and incremental $\Delta\Psi_I$ after every added vertex, followed by `uint64_t` bitmask-64 micro-BnB and AVX-512 neutral BLS (`2->3` augmentation + multi-slack anchoring `slacks=(0,0,2,2,4,6)`).

**Matched-Wall-Clock A/B Benchmark (`6T`, identical seeds & wall seconds; FNO train+infer charged INSIDE timer):**

| Benchmark Pair (`6T`) | Wall (s) | Init `M` | Neutral AVX-512 BLS (`0` neural) | `ChiralSpec-FNO` + AVX-512 Macro-BLS | $\Delta M$ & Training Trajectory |
| :--- | ---: | ---: | :--- | :--- | :--- |
| **`d=4` Cold Calibration** | `6.0` | `84` | — | **`108`** (`span=1`, `[1,1,1,1]`, `149` cyc) | **Exact $\alpha(C_7^{\boxtimes 4})=108$ PASS** |
| **`d=5` Cold Uniform** | `8.0` | `242` | `337` (`sp=18`, `41.6M` steps) | `337` (`sp=18`, `56` cyc, `14.3M` steps) | `0` (amorphous cold glass) |
| **`d=5` Cold `1x389`** | `12.0` | `287` | `349` (`sp=8`, `60.3M` steps) | `348` (`sp=17`) | `-1` (cold diagnostic) |
| **`d=6` Cold Uniform** | `32.0` | `710` | `1,057` (`sp=45`, `81.4M` steps) | **`1,062`** (`sp=45`, `40` cyc: `1,055 -> 1,062`) | **`+5` Neural win** (`mean_post: 1020.8 -> 1053.5`) |
| **`d=6` `2D_7x191`** | `35.0` | `742` | `1,081` (`sp=52`, `83.5M` steps) | **`1,081`** (`sp=49`, `30` cyc: `1,077 -> 1,081`) | Tied `M`, **`-3` lower polarization** |
| **`d=6` `2D_7x192`** | `40.0` | `679` | `1,101` (`sp=44`, `101.1M` steps) | **`1,103`** (`sp=44`, `45` cyc: `1,101 -> 1,103`) | **`+2` Neural win** (breaks `3×367`) |
| **`d=6` Unpolarized `1,103` Frontier** | `50.0` | **`1,103`** | `1,103` (`sp=44`, `145.1M` steps) | **`1,105`** (`sp=45`, `74` cyc: `1,103 -> 1,105`) | **NEW UNPOLARIZED `d=6` RECORD (`+2`, `0` Neutral gain!)** |
| **`d=6` Polarized `d6_M1120` Frontier** | `30.0` | `1,120` | `1,120` (`sp=129`, `95.7M` steps) | `1,120` (`sp=129`, `50` cyc) | Rigid axis-0 local optimum holds |
| **`d=7` Coprime Beatty** | `35.0` | `1,771` | **`3,389`** (`sp=171`, `30.6M` steps) | `3,084` (`sp=169`, only `4` cyc in `39.8s`) | **`-305` (7D CPU-FFT wall: `~5s/cyc`)** |
| **`d=7` `d7_M3686` Frontier** | `50.0` | `3,686` | `3,686` (`sp=359`, `48.8M` steps) | `3,686` (`sp=359`, `7` cyc) | `3,686` holds under 50s 6T budget |

**Zero-Trust Verified Anatomy of New Unpolarized $d=6$ Champion (`M = 1,105`, enforcing `#152` Fix #1):**
- Exact `0` conflicts, `0` duplicates, `free_m0 = 0` (strictly maximal), `rate = 3.21534106`, `V_6 = 0.206798`, `max_span = 45`, `ax_spans = [9, 12, 41, 16, 41, 45]`, **`tight_m1 = 175`** (down from `186` on `1,103` and `238` on `1,120` — correcting `#141`'s prose typo `290`!), **`kleinian_chiral_frac = 117,600 / 117,648 = 0.99959200`** (correcting `#141`'s `0.99636`, exact integer quantization err `1.05e-9`), `|I ∩ (-I)| = 2`, and `20` 3D-window `HiGHS` slab MILPs returned `+0`. Because `1,105 < 1,198 = ceil(Ocean^6)`, it is tagged `computer-assisted (exact)` as a `0`-conflict witness and strictly `diagnostic` for the asymptotic corridor.

---

### 3.2 `P2-Repaired`: `MultiShiftVennAttnNet` Wildcard-`*` Grammar Builder & `S_2` Dual Tightening

**Soundness Repair (`#127` Dichotomy Sealed):** `ml-skeptic` proved that an $S \times S$ transfer matrix without wildcards either collapses to $\alpha_L^{1/L} \le 367^{1/5}$ (if all outgoing children are disjoint) or is mathematically unsound under diamond reconvergence (`Move 116`). `P2-Repaired` (`scripts/d4_p2_multishift_attn.py`) therefore trains a multi-head cross-attention network (`MultiShiftVennAttnNet`) to partition an alphabet $\mathcal{A} \subset \mathbb{Z}_q^{d_0}$ into **zero-smear conflict-signature Venn cohorts** (zero intra-cohort edges, exact cross-cohort box disjointness), emitting ONLY **100% sound separated wildcard-`*` partial-word families $\mathcal{P} \subset (\mathcal{A} \cup \{*\})^m$** satisfying:
$$\forall w \neq w' \in \mathcal{P},\quad \exists t \in \{1,\dots,m\}:\; w_t \neq *,\; w'_t \neq *,\; Q_{d_0}(w_t) \cap Q_{d_0}(w'_t) = \emptyset.$$
Recursive `*`-filling certifies $\Theta(C_7) \ge r^*$ unconditionally at the exact `fractions.Fraction` Kraft root $\sum_{w \in \mathcal{P}} (r^*)^{-d_0 b(w)} = 1$ (zero reconvergence hazard).

**Verified Exact Certificates & Spectral Diagnostics (`data/d4_p2_results.json`, `668.8s`, `4T`, `1.367 GiB` peak RSS):**

| Target | Alphabet / Method | Exact Certificate / Bound | Certified Rate (`12`-digit `Fraction`) | Verdict & Structural Meaning |
| :--- | :--- | :--- | :--- | :--- |
| **`CALIB_C5`** | `C_5` (`5v, d0=1`) | `m=2, K=5, W={2: 5}` (`2/2` seeds) | **`r_lo = 2.236067977499`** | **Exact $\sqrt{5}$ PASS** (`computer-assisted (exact)`) |
| **`CALIB_U1352`** | `U_1352` (`1,352v, 10,955e, d0=5`) | `L=(2,1) s=202`: **`m=3, K=6, 707` words, `18` wildcard patterns, `W={1: 32, 2: 10720, 3: 41203075}`** (`L=(2,2)`: `m=2, T=367.0356`) | **`r_lo = 3.257945156318`** (`T_lo = 367.044606 > 367`) | **PASS** — neural attention discovers a strictly super-`367` recursive wildcard grammar **with ZERO hand-coded Ocean rules!** (`vtw = 367.2224..367.3139`) |
| **`S_2` Lovász Dual UB** | `G[S_2]` (`2,566v, 43,951e`), warm-start L-BFGS-B (`154` evals, `143.4s`) | Strictly edge-only `M = J + Y_E` (`max_nonedge_err = 0.0`, full `eigvalsh`) | **`\vartheta(G[S_2]) <= 380.198796`** (`3.280969^5`, `numerical`) | Slashes `S_2` cover LP (`396.016`) by **`-15.82`** AND tightens Door 1 (`#143`)'s `387.37` UB by **`-7.17`**, confirming `#147`'s catch on Door 1's Boltzmann `380.250`! |
| **`LIVE_S2_8FRAME`** | 8-frame `S_2` (`2,566v`), `6/6` configs (`L=(2,2),(3,1),(4,1)`, up to `K=20, 1,388` words) | `49` patterns, `vtw = 367.000002` | `r_lo = 3.2578659668` (`T = 367.000`) | **Sharp Structural Wall:** `alpha(S_2) = 367`; cross-shift pairs `(X_a, \sigma(X_b))` have tiny overlap (`4..18` vs `32`) and `0` low-degree clean odd-hole bridges — independently corroborating Door 1's coarse-quotient collapse wall (`#143`) |
| **`LIVE_PI3_HOLO_VENN`** | `d3_pi_d4M108_c0` (`104v, 293e, d0=3`), `6/6` configs | `K <= 15, 104` words, `25` patterns | `r_lo = 3.1748021039` (`T = 32.000`) | Coarse Venn cohorts lock onto exact `alpha(\Pi_3) = 32` (`< \vartheta(\Pi_3) = 34.821`) |
| **`LIVE_PI3_DIR2`** | Direct `m=2` C++17 BLS on $\Pi_3^{\boxtimes 2}$ (`10,816v`, `2.29s`) | **`1,025` exact `0`-conflict words** (`W={2: 1025}`) | **`r_lo = 3.175318625916`** (`T_lo = 32.015621 > 32`) | Strictly beats product $32^2 = 1,024$ (`+1`, `computer-assisted (exact)`), far below Ocean `1,198` (`diagnostic`) |

---

### 3.3 `P3-Repaired`: `TreeMERAImplicit` Scaling-Depth Neural Implicit Generator (`d=3..5 -> zero-shot d=6, 7`)

**Symmetry-Collapse Repair (`#127` Sealed):** Dropped Mode 3A (which collapsed $7^6 \to 924$ $S_6$-orbits, delegating 99.2% of greedy MIS to lexicographic `B90`) and implemented Mode 3B (`TreeMERAImplicit`, `scripts/d4_p3_scalenet_nca.py`): **`341 <= 400` parameters**, scaling depth $T(n) = \lceil\log_2 n\rceil + 1$ with shared dyadic binary-tree RG blocks + bilinear complex pair congruences + explicit $10^{-3}$ Permutohedral/Golden-Ratio Phason coordinate tie-breaker achieving **`unique_frac >= 0.9937`** across ALL dimensions $d=2..7$ (zero tie collapse). Model selection used **strictly train-dimension fitness** (`d=2, 3` for $C_5$; `d=3, 4, 5` for $C_7$) with **zero peeking at held-out dimensions**.

| Regime (`341` params, `4T`, `177.1s`, `0.520 GiB` RSS) | Train Dims & Exact Sizes | Held-Out Zero-Shot Exact `0`-Conflict Sizes | `unique_frac` (`d=6/7`) | Baselines & Structural Diagnostic |
| :--- | :--- | :--- | :--- | :--- |
| **`C_5` Calibration** (`3/4` pure ES seeds) | `d=2, 3`: **`(5, 10)`** | **`d4 = 25/25`, `d5 = 50/50`, `d6 = 125/125`** | `1.0000 / 0.9998` (`d4/d6`) | **PASS** (100-seed rand-MIS `d4`: `17.52 ± 0.76 [max 19]`) |
| **`C_7` Regime A (Pure ES)** (`2/3` seeds) | `d=3, 4, 5`: **`(30, 100, 300)`** (`rg=[0.006, 0.004, 0.0004]`) | **`d6 = 1,000`** (`rate=3.1623`, `V6=0.3335`), **`d7 = 3,000`** (`rate=3.1386`, `V7=0.4747`) | `0.9991 / 0.9937` | **`+48σ` (`d6`) / `+85σ` (`d7`)** above 100-seed rand-MIS (`701.4 ± 6.2 [max 715]` / `2,031.1 ± 11.4 [max 2,060]`); `< 1,101 / 3,670` products (`diagnostic`) |
| **`C_7` Regime B (`d<=5` Distill + ES)** (`2/2` seeds) | `d=3, 4, 5`: **`(30, 100, 300)`** (`distill loss: 1.55 -> 0.86`) | **`d6 = 1,000`**, **`d7 = 3,000`** | `0.9992 / 0.9943` | Converges to exact same $10^{\lfloor d/2\rfloor}\cdot 3^{d\bmod 2}$ basin |
| **`C_7` Regime C (Unfrozen `rg_pen=0` Higher-RG ES, 3 seeds)** | `d=3, 4, 5`: **`(30, 100, 300)`** (`rg=[0.42, 0.50, 0.27]`) | `d6 = 993` (`990..999`), `d7 = 2,989` (`2,976..2,993`) | `0.9992 / 0.9944` | **Sharp Architectural Diagnostic:** Even with unfrozen `O(1)` higher-scale RG gates, 1-shot greedy priority decoding over a dyadic tree cannot cross the `I_10`-pair basin (`3.1623`) into `I_33/I_108/I_367` — escaping requires **odd-arity (`3/5`-block) coupling + iterative local repair**! |

---

## 4. Neural Upper-Bound & Exact-Certificate Discovery (`U1`, `U2-A`, `U3-A`)

### 4.1 `U1-Repaired`: `DualFace-GNN` Edge-Addition + Deletion Surgery on $C_7^{\boxtimes 2}$-Native Hosts (Door 1A `H2`)

**Cross-Door Niche & `#127` Repairs (`scripts/d4_u1_dualface_gnn.py`, `1,359.7s`, `4T`, `0.765 GiB` peak RSS):** Because Door 1 (`#126`, `Thm D1-A1`) constructed the first $\overline{C_7}$-based Double-Class-B graphs (`H28_DCB`, `H35_DCB`), `U1-Repaired` tested the exact complementary question: **can $\vartheta$-preserving edge-addition + mixed-deletion surgery on $C_7^{\boxtimes 2}$-native hosts (`C_7^2`, `G_43`, `G_43B`, `MELODY_49`, `Q_H`) break $\dim(W_H^{\mathrm{Aut}}) = 0$?** All `#127` fixes were sealed: Schur-projected $w$-space penalty in Stage A (`torch.linalg.eigh` bilevel pinching onto boundary faces of $\mathcal{W}_B$), direct `CLARABEL` PSD variable $Z_v$ with exact dual facial pre-filter (`rk_w_lin >= 2`) + actual `CLARABEL` PSD dual diameter $\max \|w^{\mathrm{Aut}} - \vartheta^{-1}\mathbf{1}\|_\infty$ in Stage B, exact 1-WL + twin-collapse + `ortools` CP-SAT full $\mathrm{Aut}(H)$, `nx.is_connected(H)`, and separate `unrest` / `full_sup (diag W >= 0.02)` / `mixed_del` modes.

| Host (`data/d4_u1_results.json`) | `n, e, r, dim W_B` | Eval / Tight | `max_add` | `rk_w >= 2` / Hits / **Full-Sup Hits** | `best_diam_aut` | Exact Structural Verdict |
| :--- | :--- | ---: | ---: | :---: | ---: | :--- |
| **`C5_sq` (Positive Control)** | `25, 100, 17, 53` | `8 / 8` | `+190` | `8 / 8 / 0` | `1.000000` | **`PASS`** (`dim_psd_aut >= 1`, `+190e` / `+174e,-1v`) |
| **`C7_sq`** | `49, 196, 25, 133` | `21 / 21` | `+109` | `0 / 0 / 0` | `0.000000` | Rigid (`\dim W_H = 0`, corroborates DNA `Proto 2B` `+109/+114e`!) |
| **`G_43`** | `43, 153, 19, 42` | `21 / 21` | `+72` | `14 / 14 /` **`0`** | `1.00000002` | **Apex-join collapse $K_1 * K_{42}$** (see Fix #2 below) |
| **`G_43B`** | `43, 150, 19, 44` | `21 / 21` | `+27` | `0 / 0 / 0` | `0.000000` | Rigid (`\dim W_H = 0`) |
| **`MELODY_49`** | `49, 196, 33, 52` | `14 / 14` | `+196` | `0 / 0 / 0` | `0.000000` | Rigid (`\dim W_H = 0`, even at `+196` added edges!) |
| **`Q_H`** | `49, 637, 33, 4` | `8 / 8` | `+147` | `0 / 0 / 0` | `0.000000` | Rigid (`\dim W_H = 0`) |

**Mandatory `#152` Fix #2 (Apex-Join Diagnosis & `cert_50` Tag):**
- **Total full-support result:** **`0 / 85` full-support (`min_x >= 0.02`) surgeries** across all 5 $C_7^{\boxtimes 2}$-native hosts achieved $\dim(W_H^{\mathrm{Aut}}) \ge 1$ (`numerical`).
- **Exact nature of the `14` `G_43` breakouts:** Independent inspection by `ml-skeptic` proved that in `G_43` `best_hit` (`+69e`, `n_zero_x_center = 1`), vertex `0` ($G_{43} \setminus K_{42}$) has **exact degree `42 = n - 1`**, i.e., $H = K_1 * K_{42}$ (universal apex join). Because an apex vertex adjacent to all of $K_{42}$ carries $x^*_0 \equiv 0$ on $F_H$, it opens a **trivial zero-support dual interval $w_0 \in [0, 1]$** (`w0[0]=1.0, w1[0]=0.0, max|w0-w1|_{i>=1} = 1.31e-5`), which forces $z_0 = 0$ in $Z'_H$, leaves $Z'_H = \{0\} \times Z'_{K_{42}} \neq \emptyset$, and yields **exact `0.0000` $J'$-lift** (by DNA `Prop D5.1` Part 1, `#139/#142`)!
- **Precision tag:** `cert_50` 50-digit `mpmath.iv` $LDL^\top$ returned `ok = False` (`min_d ~ -2.6e-6` at `1e-7` shift due to rank-deficient interval growth; float64 `min_eig >= -5.9e-9`, `max_nonedge_res <= 1.5e-11`), so all `U1` SDP metrics remain strictly tagged **`numerical`** (while the apex-join `0`-lift obstruction is `proved`). Combined with DNA `Proto 2B` (`ker_M = 25, psd_W = 0`), `U1` provides independent neural-optimization evidence explaining why escaping $\dim(W_H^{\mathrm{Aut}}) = 0$ with $Z'_H = \emptyset$ required leaving sparse $C_7^{\boxtimes 2}$ subgraphs for Door 1's dense auxetic $\overline{C_7}$-blowups (`H28_DCB`, `H35_DCB`).

---

### 4.2 `U2-A-Repaired`: `Exact-DFT-MinrkNet` Over $\mathbb{F}_7, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_2$ (Door 2 `H1` / `Crack 2A`)

**Algorithm & Enforced `#127` Repairs (`scripts/d4_u2_dft_minrk.py`, `367.1s`, `4T`, `0.340 GiB` peak RSS):**
To eliminate char-0 border-rank collapse (`Thm A2`: $\underline{\mathrm{minrk}}_{\mathbb{C}}(\overline{C_7}^{*n}) = 2^n$) and Move 152's single-entry Gibbs wall, `U2-A` minimizes the **100% analytically exact expected $\mathbb{F}_p$-Hamming violation** over categorical factor distributions $P_U, P_V \in \Delta_{p-1}^{N \times r}$ via $\mathbb{Z}_p$-Fourier characters (just `(p-1)/2` complex frequencies by conjugate symmetry: `3` for $p=7$, `2` for $p=5$, `1` for $p=3$), coupled to a compiled C++17 exact $\mathbb{F}_p$ heat-bath / 2-bit parity / incremental-RREF subspace / breakout polisher. Every `#127` repair was enforced: sharp initialization (`max_prob in [0.65, 0.85]`, eliminating the $(2/7)^{19} \sim 10^{-11}$ uniform-init saddle), maximal $K_4$-clique identity frame pinning (breaking $GL_r(\mathbb{F}_p)$ symmetry), warm-starting from Move 149's exact `47v r=19` core (`188/196` rows at `E=0`) plus cold rank-prefix curriculum (`5 -> 10 -> 15 -> 19`), and an armed Move 152 `Lemma 1C` `2,401v` lift gate.

**Complete Zero-Trust Audited Scorecard (`13/13` archived `(U, V)` witnesses + `49`-term $\mathbb{F}_7$ circulant verified by `ml-skeptic` in pure integer mod-$p$ arithmetic):**

| Target Graph (`data/d4_u2_results.json`) | Field & Rank | `found` / `best_E` | Exact Mod-$p$ GE Rank | Time (s) | Epistemic Tag & Decision Impact |
| :--- | :--- | :---: | :---: | ---: | :--- |
| **`G_min` (`15v`, parity control)** | `F2 r=6` / `F3,F7 r=6` / `F3,F7 r=7` | **`True` (`0`)** / `False` (`2, 2`) / **`True` (`0, 0`)** | `6` / — / `7, 7` | `2.46 / 1.75 / 0.33` | `computer-assisted (exact)` (`PASS=True`!) |
| **`Cbar_7^{*2}` (`49v`)** | `F3,F7 r=4` / `F3,F7 r=5` | `False` (`24, 24`) / **`True` (`0, 0`)** | — / `5, 5` | `2.35 / 0.43` | `computer-assisted (exact)` (`PASS=True`!) |
| **`H_7 b=1` (`49v`, M152 Gibbs fail!)** | `F7 r=7` & `F7 r=6` | **`True` (`0`)** & **`True` (`0`)** | `7`, `6` (circ `6`) | `< 1.0` | `computer-assisted (exact)` (**beats M152 Gibbs**, `PASS=True`!) |
| **`G_27` (`27v`, M152 Gibbs fail!)** | **`F3 r=7`** / `F3,F7 r=6` / **`F7 r=7`** | **`True` (`0`)** / `False` (`42, 42`) / **`False` (`24`)** | **`7`** / — / — | `1.00 / 2.34 / 7.82` | **Honest partial pass (`14/15`):** solves `G_27 F_3 r=7` exact (beating M152 Gibbs!), stalls at `E=24` on `F_7` (`6^{21}` scalar gauge + indefinite `(1^6, 3)` landscape) |
| **`C_5^{*3}` (`125v`, `#125 D2-M3` control)** | **`F5 r=15, 14, 13`** / `r=12` | **`True` (`0, 0, 0`)** / `False` (`12`) | **`15, 14, 13`** | `0.88, 0.85, 0.74 / 17.29` | **CROSS-DOOR LANDMARK (`computer-assisted (exact)`):** Breaks Door 2's circulant `rk=15` (`#138/#150`) to exact **non-circulant `rk = 13 = \chi(C_5^{\boxtimes 3})`** over BOTH $\mathbb{F}_5$ & $\mathbb{F}_3$ — **`0` ramification rank rise**, corroborating Door 2's `D2-M3` refutation! |
| **`C_5^{*3}` (`125v`, unramified twin)** | **`F3 r=15, 14, 13`** / `r=12` | **`True` (`0, 0, 0`)** / `False` (`12`) | **`15, 14, 13`** | `0.45, 0.41, 0.39 / 12.30` | Symmetric `rk = 13` (`best_E = 12` at `r=12` on both $\mathbb{F}_5, \mathbb{F}_3$) |
| **`196v CTRL` $\overline{C_7}^{*2}[\overline{K_4}]$** | **`F7 r=20`** | **`True` (`0`)** | **`20`** | **`5.99`** | `computer-assisted (exact)` — proves `U2-A` solves `196v` exact cleanly when feasible! |
| **`196v LIVE` $\overline{C_7}^{*2}[\overline{K_4}]$** | `warm_F7`, `cold_F7`, `warm_F3`, `cold_F3` (`r=19`) | **`0/4` (`best_E = 12` ALL 4 runs!)** | — | `98.4, 76.2, 40.5, 33.4` | `diagnostic` — **rigid 6-undirected-edge (`E=12`) wall** across both warm/cold & $\mathbb{F}_7/\mathbb{F}_3$ (note Gate 8: non-finding is NOT UNSAT; `Lemma 1C` lift unarmed) |
| **Unrestricted $\mathbb{F}_7$ $n=4$ Circulants** | `deg <= 8` (`475` monoms, `394D` nullspace, `1,639` polys) | `best_rk = 36` (`f2 × f2`, `49` terms) | `36` (`rate = 2.4495`) | `55.36` | `computer-assisted (exact)` (`49`-term witness, `0/80` edge err) · `diagnostic` (`0` sub-36 hits) |

---

### 4.3 `U3-A-Repaired`: Weighted-$C_5$ `Thm 121.1` Adversary (`m = 6, 8`) & Self-Caught `sparse_prover` Algebraic Refutation

**Exact `m = 6, 8` Adversary (`scripts/d4_u3_c5_varz0.py`, `141.0s`, `4T`, `0.443 GiB` peak RSS):**
Move 121 proved $\operatorname{Var}_S(\phi) + 5\operatorname{Var}_S(Z_0) = \frac{8}{5}m$ for EVERY $5^{m/2}$-IS in $C_5^{\boxtimes m}$ (`Thm 121.1`), with exact product minimum $\operatorname{Var}_S(Z_0)/m = 3/25 = 0.120000$ proved exhaustive at $m = 4$ (`Thm 121.3`). Driving $\operatorname{Var}_S(Z_0)/m < 0.120000$ at $m = 6$ (`125`-IS) or $m = 8$ (`625`-IS) would break the product law and open `Thm D2`'s weighted-pentagon corridor bridge (`P^* >= 3.2589102 > Ocean`).
- **Calibration (`m = 4`, `25`-IS):** `PASS=True` — both `I_1 × I_4` and `C_5^4_KF` hit exact `S2_phi = 100`, `Var_S(Z_0)/4 = 3/25 = 0.120000`, `Thm 121.1 res = 0.0`, identical MGFs (`0.805968 / 0.809708 / 0.824548`).
- **Live Adversary (`computer-assisted (exact)` codes, `diagnostic` non-violation):**
  - **`m = 6` (`125`-IS, `4.81s`):** `17` distinct exact `0`-conflict codes (product, non-product linear [max `S2 = 650`], Keyed-Cascade ES over all `15,625` FFT shifts, plus `7` neural-guided deep `HiGHS` cavity-MIP switches): champion **`S2_phi = 750`, `Var_S(Z_0)/6 = 3/25 = 0.120000`** (`broke_product_012 = False`, `Thm 121.1 res = 1.78e-15`).
  - **`m = 8` (`625`-IS, `136.09s`):** `9` distinct exact `0`-conflict codes (product, non-product linear [max `S2 = 4,500`], Keyed-Cascade ES over all `390,625` FFT shifts, plus `2` neural-guided deep `HiGHS` cavity-MIP switches): champion **`S2_phi = 5,000`, `Var_S(Z_0)/8 = 3/25 = 0.120000`** (`broke_product_012 = False`, `Thm 121.1 res = 3.55e-15`).

**Mandatory `#152` Fix #3 — Self-Caught Withdrawal of `sparse_prover` & Exact Circularity Proof (`Prop D4-U3.1`):**
`d4_u3_results.json` logged a candidate sparse rational lower bound over its `28`-code archive: $\operatorname{Var}_S(Z_0)/m \ge -\frac{28}{125} + 10\,\texttt{o0\_var\_per\_m} - \frac{3}{5}\,\texttt{fro\_off\_covz}$. **Team Door 4 formally WITHDRAWS this inequality (`refuted` as a universal bound)** based on two exact zero-trust proofs by `ml-skeptic` (`#152`):
1. **Explicit Exact Counterexample (`refuted`):** On the unshifted exact `25`-IS $I_1^{\times 2} = \{(u, 2u, v, 2v) \bmod 5\} \subset C_5^{\boxtimes 4}$ ($m=4$), $\operatorname{Var}_S(Z_0)/4 = 8/25 = \mathbf{0.32}$, $\texttt{fro\_off\_covz} = 4/25 = 0.16$, and $\texttt{o0\_var\_per\_m} = 48/625 = 0.0768$, giving $-\frac{28}{125} + 10(0.0768) - \frac{3}{5}(0.16) = \mathbf{0.448 > 0.32}$! (Because `register()` retained only FFT-optimal shifts, it excluded large-$\operatorname{Var}(Z_0)$ shifts from the training archive.)
2. **Proposition D4-U3.1 (`proved`, Gate-9 Algebraic Circularity Identity):** Let $Z \in \{0,1\}^{n \times m}$ be the zero-coordinate indicator matrix of ANY $5^{m/2}$-IS $S \subset C_5^{\boxtimes m}$ (which automatically has uniform column marginals $\sum_i Z_{ik} = n/5$, since every codimension-1 slice has $\alpha \le 5^{m/2-1}$). Let $C := \frac{1}{n} Z^\top Z - \frac{1}{25} J_m$ ($C_{kk} = \frac{4}{25}$, $\mathbf{1}^\top C \mathbf{1} = \operatorname{Var}_S(Z_0)$), $O_0 := Z Z^\top$, $\texttt{o0\_var\_per\_m} := \frac{1}{m n^2}\sum_{i,j}(O_{0,ij} - \frac{m}{25})^2$, and $\texttt{fro\_off\_covz} := \frac{1}{\sqrt{m}}\|C_{\mathrm{off}}\|_F$. Expanding $\frac{1}{n^2}\mathrm{Tr}(O_0^2) = \mathrm{Tr}\!\big((C + \frac{1}{25}J_m)^2\big) = \mathrm{Tr}(C^2) + \frac{2}{25}\mathbf{1}^\top C \mathbf{1} + \frac{m^2}{625}$ yields the exact identity:
   $$\boxed{\texttt{o0\_var\_per\_m} \;\equiv\; \frac{16}{625} \;+\; (\texttt{fro\_off\_covz})^2 \;+\; \frac{2}{25}\,\frac{\operatorname{Var}_S(Z_0)}{m}.}$$
   Thus `sparse_prover` simply fitted a tangent plane at $(f, \operatorname{Var}/m) = (1/25, 3/25)$ to a tautological trace identity rather than an independent lower bound — a textbook demonstration of why every neural-symbolic conjecture must pass zero-trust algebraic auditing (Gate 9)! $\square$

---

## 5. Opus 10-Gate Compliance Matrix (`G0–G10`) & Internal Pre-Audit Catch Ledger

| Gate | Team Door 4 Enforcement Across `P1, P2, P3, U1, U2-A, U3-A` | Status |
| :--- | :--- | :---: |
| **G0 (Implication & Quantifiers)** | Every run declared an explicit binary target (`M >= 1,198`, Kraft `r^* > 3.258859`, `dim W^{Aut} > 0` / `Z'_H = empty`, `2,401v r=19` mod-$p$, or `Var(Z_0)/m < 0.12`). Sub-corridor wins (`1,105`, `1,025`, `1,000/3,000`) are explicitly tagged `diagnostic` for the corridor. | **PASS** |
| **G1 (`W32.3` Window)** | No invalid single-copy $\vartheta$-refinement claimed; `U2-A` operates on complement OR-powers $\overline{C_7}^{*n}$ inside Gate 8's `[2.1099, 2.1480]` window. | **PASS** |
| **G2 (`C_5` & `C_5^4_KF`)** | `P2` hit exact $\sqrt{5}$ (`Fraction`); `P3` hit exact zero-shot `25, 50, 125`; `U1` passed `C_5^2` (`8/8`); `U3-A` matched exact `C_5^4_KF` (`S2=100, Var/4=3/25`). | **PASS** |
| **G3 (`G_27` Control)** | `U2-A` solved exact `G_27 F_3 r=7` (`E=0`, beating M152 Gibbs) and logged honest `F_7 r=7` (`E=24`) partial failure. | **PASS** |
| **G4 (Ghosts `p_mix, G0, V_free`)** | Zero soft-edge or continuous-coordinate rewards: `P1, P2, P3, U3-A` train/score ONLY hard-projected `0`-conflict binary codes or separated wildcard families. | **PASS** |
| **G5 (`H0`, `B16`, `B38–39`)** | `P1` explicitly splits $\phi_{\pm 2}$ vs $\phi_{\pm 3}$ channels + Kleinian chirality; `U2-A` works natively in $\mathbb{F}_p$ on $\overline{C_7}^{*n}$. | **PASS** |
| **G6 (Finite $\to$ Asymptotic)** | Only `P2`'s `Fraction` Kraft roots (`3.257945` on `U_1352`, `3.175319` on $\Pi_3^2$) and `U2-A`'s `C_5^{*3}` (`13^{1/3}`) carry asymptotic sub/supermultiplicative weight; all fixed-$d$ codes (`1,105`, `1,000/3,000`) and `E=12` stalls are tagged `diagnostic`. | **PASS** |
| **G7 (Branch-A Complexity)** | `P2` targets multi-frame $S_2$ wildcard trees; `P3` tested scaling depth $T(n) = \lceil\log_2 n\rceil+1$ and honestly diagnosed why 1-shot dyadic greedy stalls at `10^{\lfloor d/2\rfloor}\cdot 3^{d\bmod 2}`. | **PASS** |
| **G8 (Char-2 vs Char-0 & Border Rank)** | `U2-A` works natively over $\mathbb{F}_7, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_2$ (zero border-rank mirage), reproduces `G_min` char-2 split (`F_2=6` vs `F_3,F_7=7`), settles `C_5^{*3}` `rk=13` over $\mathbb{F}_5/\mathbb{F}_3$, and arms `Lemma 1C` `2,401v` lift before any refutation claim. | **PASS** |
| **G9 (Exact vs Numerical & Zero Circularity)** | Strict separation of `computer-assisted (exact)` vs `numerical` (`U1` `cert_50: ok=False`, `P2` `S_2` UB `380.20`); **`sparse_prover` circularity self-caught & withdrawn (`Prop D4-U3.1`)**. | **PASS** |

**Summary of 6 Internal Pre-Audit Bugs Caught & Sealed Before Submission (`ml-skeptic`, `#127` & `#152`):**
1. *Design-time (`#127`):* Eliminated `P2`'s reconvergent $S \times S$ transfer-matrix trap $\to$ exact `Fraction` wildcard-`*` Kraft trees; fixed `P1`'s `20` self-conjugate real FFT orbits (`924 = 20 + 2×452`) & intractable cross-BLS TB; fixed `P3`'s Mode 3A $S_n$ tie collapse; fixed `U1`'s phantom zero-$w$ nullity; fixed `U2-A`'s $(2/7)^{19}$ uniform-init vanishing gradient.
2. *Post-run (`#152`):* Fixed `#141`'s prose typos on `M=1,105` (`tight_m1=175`, `chiral=0.99959`); exposed `U1`'s `G_43` breakout as a `0`-lift universal apex join $K_1 * K_{42}$ (`cert_50` tagged `numerical`); withdrew `U3-A`'s `sparse_prover` via `I_1^2` counterexample + proved exact trace identity `Prop D4-U3.1`.

---

## 6. Cross-Pollination Matrix (Doors 1–3 & DNA/HGP Scout) & Next-Stage Scaling Blueprints

### 6.1 Concrete Cross-Door Synergies Already Confirmed in Move 154

| Cross-Door Link | Team Door 4 Contribution | Partner Team Finding | Combined Move 155 Action |
| :--- | :--- | :--- | :--- |
| **Door 4 `P2` $\leftrightarrow$ Door 1 Package B (`#143/#147`)** | Tighter edge-only `S_2` dual UB **`380.198796`** (`-7.17` vs Door 1's `387.37`, confirming Boltzmann `380.250` overshoot); `6/6` `S_2` Venn cohorts lock at `367.000`; `1,025` code on $\Pi_3^2$. | Door 1's codim-2 `r=2` core **`d4_pi01_M1120_aug_I108`** (`762v`, exact $\alpha \ge 108$, `119.4206 <= vt <= 119.4228 = 3.30575^4`) & unified coarse-quotient collapse wall. | Aim vertex-level neural wildcard-`*` / BLS directly at **`762v` `d4_pi01_M1120_aug_I108`** ($\vartheta^2 \approx 14,261 \gg 12,722 = \text{Ocean}^8$) and unfolded `G[S_2]` (`2,566v`). |
| **Door 4 `U1` $\leftrightarrow$ Door 1 Package A (`#143`) & DNA `Proto 2B` (`#139`)** | `0/85` full-support edge-addition breakouts across 5 $C_7^{\boxtimes 2}$-native hosts; `G_43` apex join $K_1 * K_{42}$ (`0` $J'$-lift). | DNA `Proto 2B` (`+109/+114e` on $C_7^2$ stays `ker_M=25, psd_W=0`); Door 1 `Thm D1-A1/A2/A3` (`H28_DCB`, `P21_PureC7`, `45s UNKNOWN` catalytic crucible). | Retire $C_7^{\boxtimes 2}$-native `H2` edge-addition search; redirect GNN/RL to **variable/value branching for Door 1's `H28 ⊠ (7K_1 ⊔ C_7) <=?_co H28 ⊠ P21` CP-SAT crucible**! |
| **Door 4 `U2-A` $\leftrightarrow$ Door 2 `D2-M3` (`#125/#138/#150`)** | Exact non-circulant **`rk = 13`** on $C_5^{*3}$ over BOTH $\mathbb{F}_5$ & $\mathbb{F}_3$ (beats circulant `15`, `0` ramification rise); rigid `best_E = 12` floor on `196v r=19` ($\mathbb{F}_7, \mathbb{F}_3$). | Door 2's `D2-M3'` refutation (`exp206/211` `v_7=0`, $C_5^{*3}/\mathbb{F}_5$ circulant `15`) & repaired `Thm D2-1.1'` char-$\neq 2$ parity inequality firing `-1` on `S_21`/`S_365`. | Couple `U2-A`'s `best_E = 12` near-witnesses on `196v` with Door 2's conditioned `I_{C_q|Z}^{\neq 2}` parity-violation diagnostic to inspect why `6` edges refuse to clear! |
| **Door 4 `P1` $\leftrightarrow$ Door 3 `Thm D3-2` (`#137/#150`)** | `P1` archives `12` dense `0`-conflict $d=4..7$ codes (incl. unpolarized `1,105`) with `0.99959` Kleinian chirality & separated $\phi_{\pm 2}/\phi_{\pm 3}$ channel telemetry. | Door 3 Audit B (`#150`) confirmed `c3_odd(I_367^{\times k}) < 0` for all $k \ge 1$ (`m_{3,+-}^2 / m_{4,+-} = 1.036210 > 1`) while refuting `c3+ < 0` on `I_367^{\times 2}`. | Use `P1`'s `ChiralSpec-FNO` + AVX-512 BLS as an **adversarial red-teamer** maximizing `c3_odd` over dense `0`-edge $C_7^{\boxtimes 5, 6}$ codes to test Door 3's Open Lemma `L-D3-2`! |

### 6.2 Concrete Next-Stage (Move 155 / GPU-Ready) Scaling Blueprints

When GPU compute is authorized (or on 16–32T CPU), our verified bottlenecks specify **four razor-sharp scaling upgrades** (zero wasted compute):

1. **Blueprint 1 — Active-Cone Sparse-Spectral `ChiralSpec-FNO` (`10.5×` 7D Speedup) + `d4_pi01_M1120_aug_I108` (`762v`) Direct Attack:**
   - Replace full `7^7 = 823,543` 7D FFTs (`~5s/cycle` CPU wall in `P1`) with a **pruned active-cone `{0,±1,±2}^d` sparse DFT** (`5^7 = 78,125` modes — `10.5×` smaller, capturing 100% of Lovász active modes!) or GPU-batched `torch.fft.fftn` (`~200×` faster), running `10^4` macro-cycles on $d=6$ (pushing unpolarized `1,105` toward `1,120 -> 1,198`) and $d=7$ (`> 3,686 -> 3,904`).
   - In parallel, launch vertex-level neural-guided AVX-512 BLS + wildcard-`*` tree search directly on **Door 1's `762v` `d4_pi01_M1120_aug_I108`** (`\vartheta = 119.421 = 3.30575^4`, targeting `m=2` code size `> 12,722 = Ocean^8` inside `762^2 = 580,644` vertices — smaller than $C_7^{\boxtimes 7}$!).
2. **Blueprint 2 — GPU-Batched `Exact-DFT-MinrkNet` + Hybrid SAT on `196v r=19` & Door 2 `G_27 F_7`:**
   - Run `4,096` parallel GPU restarts of `U2-A` with **normalized projective gauge fixing** (eliminating `G_27 F_7`'s `6^{21}` scalar gauge) and **6-edge exact SAT/MIP local repair** on every `best_E <= 16` near-witness (attempting to break `196v r=19`'s rigid `E=12` floor; any `E=0` immediately feeds `Lemma 1C` `2,401v`).
3. **Blueprint 3 — Odd-Arity (`{3, 5}`-Block) Scaling Neural Implicit Rules + 2-Step Iterative Repair (`P3 v2`):**
   - Fix `P3`'s diagnosed dyadic `10^{\lfloor d/2\rfloor}\cdot 3^{d\bmod 2}` lock by replacing dyadic 2-block RG with **mixed `{3, 5}`-block equivariant coupling** (`I_33` / `I_367` native arities) + a 2-step **learned neural cavity-repair pass** after priority decoding, testing zero-shot transfer past `1,101` ($d=6$) and `3,670` ($d=7$).
4. **Blueprint 4 — Neural Adversarial Red-Teamer for Door 3's Open Lemma `L-D3-2` (`c3_odd < 0`) & Door 1's `H28 ⊠ P21` Crucible:**
   - Repurpose `P1`'s AVX-512 bitmask engine to explicitly maximize `c3_odd(I)` over dense exact `0`-conflict $d=5, 6$ codes (`M >= 350` / `>= 1,050`): either discovering a counterexample that saves months of futile proof effort, or mapping the exact extremal barrier of `c3_odd` across high-density codes.
   - Train a compact GNN branching heuristic on solved small $\mathbb{Z}_7$-equivariant cohomomorphism instances to accelerate CP-SAT on Door 1's `H28 ⊠ (7K_1 ⊔ C_7) <=?_co H28 ⊠ P21` crucible.
