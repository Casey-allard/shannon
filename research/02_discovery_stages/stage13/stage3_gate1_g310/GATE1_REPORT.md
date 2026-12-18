# Stage 3 Gate 1 Report — Rigid `G310` ($d=10$) GPU + CP-SAT LNS Search

**Date:** 2026-12-06  
**Author:** Expert E4 (`@keller`)  
**Workspace:** [`/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/`](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/)  
**Total Wall-Clock Compute:** **`292.02s`** (`210.55s` RTX 4090 GPU + `81.47s` CPU OR-Tools CP-SAT LNS & verification, strictly `< 5 min`)

---

## 1. Exact Kernel & Quotient Setup

- **Kernel `G310` ($d=10, k=3, |L_3|=343$):** `[[2,0,0,5,2,1,0,4,1,3], [4,2,3,5,6,1,3,4,0,0], [0,4,2,4,2,6,3,5,2,2]] mod 7`, RREF pivot cols `[0,1,2]`, non-pivot cols `[3..9]`, `0` intra-coset edges in $C_7^{\boxtimes 10}$.
- **Quotient $Q_{G310} = \mathbb{Z}_7^{10}/L_3 \cong \mathbb{Z}_7^7$:** `N = 823,543` cosets, `|S_bad_nz| = 58,016` (`7.0447%` degree), $\vartheta(Q_{G310}) = 471.014$.
- **Domain A (`w_3` `{1,2,3}`-slice):** `k_sl = [1,0,0,0,0,5,4,0,0,0]` (`352,947` cosets, residue edge counts `[6368, 8692, 8566, 8566, 8566, 8566, 8692]`, average degree `6.7058%`).

---

## 2. Search Trajectory & Final Verified Metrics

1. **GPU Search ([`g310_gate1_gpu.cu`](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/g310_gate1_gpu.cu), RTX 4090, `R = 128` Replicas x `256` Threads):**
   - **Domain A (`105.0s`):** `79,243,507` coset toggles (`17,340+` rounds) $\implies$ **`K_domainA = 289`** (**`M_domainA = 99,127`**).
   - **Domain B (`105.0s`, `64` seeded from Domain A + `64` cold):** `31,494,686` coset toggles (`7,140+` rounds) $\implies$ **`K_domainB_gpu = 302`** (**`M_domainB_gpu = 103,586`**; *both* `seeded = 302` and `cold = 302`).
2. **CPU OR-Tools CP-SAT LNS Polish ([`gate1_cpsat_and_verify.py`](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/gate1_cpsat_and_verify.py), `10` threads, `53.52s`):**
   - `1,169` LNS rounds (`24..32` unfrozen cosets across random, min-tightness pocket, and Hamming-clustered neighborhoods) held **`K_final = 302`** (**`M_final = 103,586`**).
3. **Self-Verification & Exact Spectral Audit ([`gate1_summary.json`](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/gate1_summary.json)):**
   - Verified **`0` quotient conflicts** across all $302 \times 301 / 2 = 45,451$ coset pairs and **`0` decoded edges** across all $103,586$ vertices in $C_7^{\boxtimes 10}$.
   - **Rate:** $M^{1/10} = \mathbf{3.173438646}$ (`64.12%` of $\vartheta(Q_{G310}) = 471.014$; `31,507` vertices / `92` cosets below `Wave26` $135,092.2614$, rate $3.258840066$).
   - **Exact $7^{10}$ Fourier Spectrum (via $G_{310}^\perp$ `7^7`-FFT):**
     - `1D+2D_AC% = 0.000000%`
     - `leak012_pct = 1.595766%`
     - `maxF/M = 0.730826` (worst dual mode `top_xi = [6, 0, 0, 0, 1, 0, 4, 0, 0, 0]`, a `w_3` mode!)
     - `effMult = 4.529401` (`> 4.0`, near Bernoulli `4.644736` despite zero `1D+2D` bleed!)
   - `priv1`: skipped (`N/A` because `K = 302 < 390`).

---

## 3. Kill-Switch 1A Verdict

- **Verdict:** **`PRUNE (M1)/(M3)`** — Unconstrained rigid `G310` saturates cleanly around **`K = 302` (`M = 103,586`)** across both seeded and cold-start GPU trajectories and `1,169` CP-SAT LNS rounds (`292s`), failing `M1` (`K >= 394` / `M >= 135,142`) and `M3` (`K = 393` + `priv1 >= 2,787`), while still exhibiting `w_3` condensation (`maxF/M = 0.7308`) and `effMult = 4.5294 > 4.0`.
- **Deliverable Coset Witness:** [`best_g310_cosets.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310/best_g310_cosets.txt) (`302` flat `7^7` non-pivot coset IDs in `[0, 823542]`, `2.1 KB`).
- **Next Gate Posture:** **HALTED pending user approval** (DO NOT start Gate 2 `H-C1` without explicit user go-ahead).
