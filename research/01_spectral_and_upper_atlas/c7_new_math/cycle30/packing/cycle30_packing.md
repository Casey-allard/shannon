# Cycle 30 Target C — Cohomology, Ihara/Bartholdi Graph Zetas & Chertkov–Chernyak Loop Series (`M30-P1` & `M30-P2`)

**Author:** `@inventor-packing`  
**Verification Script:** [verify_cycle30_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/packing/verify_cycle30_packing.py)  
**Verified Output JSON:** [cycle30_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/packing/cycle30_packing_results.json)  
**Probe 1/2 Cross-Check:** [probe_strassen_tripartite_and_ihara.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/coder/probe_strassen_tripartite_and_ihara.py) & [probe_concat_codes_and_mrrw_linear.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/coder/probe_concat_codes_and_mrrw_linear.py)

---

## Executive Summary (Cycle 30 / Final Sprint 2 of 2 — 30-Cycle Target C Verdict)

1. **`Thm P30.1` (`M30-P1`, Independence-Complex Cohomology & Ihara/Bartholdi Zeta Functions):**
   - **Exact Simplicial Betti Numbers & Euler Characteristic `I_G(-1)` (`P30.1a`):** Exact SVD homology of $\Delta(G)$ verifies $1 - \chi(\Delta(G)) = I_G(-1)$ identically: `C5` (`betti=[1, 1], I(-1)=1`), `C7` (`[1, 1, 0], 1`), `C7_compl` (`[1, 1], 1`), `Schlafli27` (`[1, 64, 0], 64`), `Gilbert32` (`[1, 16, 151, 0], -135`), `C5_sq` (`[1, 0, 0, 141, 0], 141`), `Haemers27` (`[1, 0, 0, 0, 26, 0], -26`), plus exact `K(7,3)` (`I(-1) = -22`) and `C7_sq` (`I(-1) = 267`) (matching Probe 1 `#786`). Neither $|I_G(-1)|$, $\sum \beta_k$, nor top homology dimension satisfies `G1`, `G3`, or $\alpha \le f$ (`C5: 1, 2, 2 < sqrt(5)` while `C5_sq: 141 > 1^2`).
   - **Exact Ihara Mahler Measure Theorem & Bartholdi Zeta (`P30.1b`):** For every $d$-regular graph ($d \ge 2$), all roots $\mu_j^\pm$ of $\zeta_G(u)^{-1} = (1-u^2)^{E-N}\det(I - uA + (d-1)u^2 I)$ satisfy $|\mu_j^\pm| \ge 1$, proving **the exact Mahler measure $M(\zeta_G^{-1}) = (d - 1)^N$** (`M^{1/N} = d - 1` verified to `< 1e-10` across all 9 graphs; Probe 1 `#786` matched). `C7_sq` is the unique non-Ramanujan graph among all 9 (`rho_2(B) = 3.98384 > sqrt(7) = 2.645751`). Both Ihara ($\rho(B)=M^{1/N}=d-1$) and Bartholdi $t \in [0,1]$ (`C5: 1.0 -> 1.5 -> 2.0 < sqrt(5)`) fail `G1`.

2. **`Thm P30.2` (`M30-P2`, Chertkov–Chernyak Loop-Series Signed Tensor-Network Duals):**
   - **Exact 2-Core Loop Expansion & Odd-Loop Explosion (`P30.2a`):** Derives and verifies $I_G(\lambda) = Z_{\mathrm{Bethe}}(G, \lambda)\sum_{C \subseteq E:\, d_C(v)\neq 1} \rho^{|C|}\prod_v m_{d_C(v)}$ ($\rho = -r/(1+r)$) across all 2-cores of `C5` (`2`, `rel <= 2.31e-15`), `C7` (`2`, `rel <= 2.48e-15`), and `C7_compl` (`3,084`, `rel <= 3.27e-14`). Truncating at loop length $\le 3$ explodes to **`-1,168,116.9548 < 0`** on `C7_compl` at $\lambda=100$ (non-convex negative partition function) and misses `C5`/`C7` loops (`Z_Bethe`).
   - **Bethe $N/2$ Ceiling & Signed Ihara Loop Resummations (`P30.2b`):** Proves $\lim_{\lambda\to\infty}\ln Z_{\mathrm{Bethe}}(G,\lambda)/\ln\lambda = N/2$ for every $d$-regular graph (`C5->2.5, C7->3.5` failing `G1/G4`), and proves the exact cycle identity $I_{C_m}(\lambda) = Z_{\mathrm{Bethe}}(C_m,\lambda)\,\zeta_{C_m}(-\rho(\lambda))^{-1/2}$ (`rel < 1e-6` on `C5, C7`). Across general graphs at $\lambda=10000$, $Z_B \zeta_G(-\rho)^{-1/2}$ fails `G1` (`C5 = 2.174753 < sqrt(5)`), fails `G3` (`C5_sq = 7.856086 > 2.174753^2`), and violates $\alpha \le f$ on `K(7,3)` (`14.035478 < 15.0`); while $Z_B \zeta_G(\rho)^{+1/2}$ fails `G3` (`C5_sq = 9.502323 > 2.430137^2`) and `G4` (`C7 = 3.432276 > 3.317667`).

---

## 1. `Thm P30.1` (`M30-P1` Independence Cohomology & Ihara/Bartholdi Zetas)

### Observed Results (`verify_cycle30_packing.py`, `0.663s` for Section 1)

| Graph | $N$ | $d$ | $\alpha$ | $I_G(-1)$ | Simplicial Betti $\beta(\Delta(G))$ | $\rho(B_G)$ | $\rho_2(B_G)$ | Ramanujan? | $M(\zeta_G^{-1})^{1/N}$ | Bartholdi $t=0.5$ |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `C5` | 5 | 2 | 2 | 1 | `[1, 1]` | 1.0 | 1.000000 | True | 1.0000 | 1.5000 |
| `C7` | 7 | 2 | 3 | 1 | `[1, 1, 0]` | 1.0 | 1.000000 | True | 1.0000 | 1.5000 |
| `C7_compl` | 7 | 4 | 2 | 1 | `[1, 1]` | 3.0 | 1.732051 | True | 3.0000 | 3.5000 |
| `C5_sq` | 25 | 8 | 5 | 141 | `[1, 0, 0, 141, 0]` | 7.0 | 2.645751 | True | 7.0000 | 7.5000 |
| `Haemers27` | 27 | 10 | 6 | -26 | `[1, 0, 0, 0, 26, 0]` | 9.0 | 3.000000 | True | 9.0000 | 9.5000 |
| `Schlafli27` | 27 | 16 | 3 | 64 | `[1, 64, 0]` | 15.0 | 3.872983 | True | 15.0000 | 15.5000 |
| `Gilbert32` | 32 | 15 | 4 | -135 | `[1, 16, 151, 0]` | 14.0 | 3.741657 | True | 14.0000 | 14.5000 |
| `K_7_3` | 35 | 4 | 15 | -22 | — | 3.0 | 1.732051 | True | 3.0000 | 3.5000 |
| `C7_sq` | 49 | 8 | 10 | 267 | — | 7.0 | **3.983840** | **False** | 7.0000 | 7.5000 |

---

## 2. `Thm P30.2` (`M30-P2` Chertkov–Chernyak Loop Series & Ihara Resummations)

### Observed Results (`verify_cycle30_packing.py`, `0.015s` for Section 2)

**A. Exact 2-Core Loop Verification & Odd-Order Truncation Blowup (`P30.2a`):**
- `C5` (`2` loops): $\lambda=1 \to Z_{\mathrm{ex}} = Z_{\mathrm{CC}} = 11.0$ (`rel=1.61e-16`), $Z_{\mathrm{Bethe}}=11.090170$; $\lambda=100 \to 50501.0$ (`rel=2.31e-15`), `trunc<=3 = 128389.1821`.
- `C7` (`2` loops): $\lambda=1 \to Z_{\mathrm{ex}} = Z_{\mathrm{CC}} = 29.0$ (`rel=2.45e-16`), $Z_{\mathrm{Bethe}}=29.034442$; $\lambda=100 \to 7140701.0$ (`rel=2.48e-15`), `trunc<=3 = 14188608.4877`.
- `C7_compl` (`3,084` loops): $\lambda=1 \to 15.0$ (`rel=2.07e-14`), `trunc<=3 = 14.1582`; $\lambda=100 \to 70701.0$ (`rel=3.27e-14`), **`trunc<=3 = -1168116.9548`**.

**B. Bethe & Ihara Resummation Exponents at $\lambda = 10000.0$ (`P30.2b`):**

| Graph | $\alpha$ | Exact | $Z_{\mathrm{Bethe}}$ | $Z_B\,\zeta_G(\rho)^{+1/2}$ | $Z_B\,\zeta_G(-\rho)^{-1/2}$ |
|---|---:|---:|---:|---:|---:|
| `C5` | 2 | 2.174753 | 2.502714 | 2.430137 | **2.174753** (`G1 fail < sqrt(5)`) |
| `C7` | 3 | 3.211296 | 3.503800 | **3.432276** (`G4 fail > 3.317667`) | 3.211296 |
| `C7_compl` | 2 | 2.211285 | 3.050140 | 3.274511 | 2.754637 |
| `C5_sq` | 5 | 5.250623 | 8.678733 | **9.502323** (`G3 fail`) | **7.856086** (`G3 fail`) |
| `Haemers27` | 6 | 6.464431 | 8.539466 | 9.394261 | 7.840949 |
| `Schlafli27` | 3 | 3.413336 | 6.803539 | 7.272890 | 6.441573 |
| `Gilbert32` | 4 | 4.519839 | 8.339244 | 8.953433 | 7.802580 |
| `K_7_3` | 15 | 15.211437 | 15.250700 | 16.477180 | **14.035478** (`< 15` `Rule #1` fail) |
| `C7_sq` | 10 | 10.748702 | 17.010318 | 18.630368 | 15.154315 |

---

## 3. Gate Table, Calibrations & 30-Cycle Target C Master Verdict

- **Sound Baseline `gate_harness.py`:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False`).
- **Ihara Resummations ($\lambda=10000$):** `CC_Ihara_neg` `G1=False, G2=True, G3=False` (`C5*C5: 7.856086 > 2.174753^2 = 4.729551`); `CC_Ihara_pos` `G1=True, G2=True, G3=False, G4=False`.
- **Mandatory Controls Verified (`0.935s`, exit `0`, zero warnings):** `C5` ($\alpha=2, \vartheta=2.236068$), `C5_sq` ($\alpha=5, \vartheta=5.0$), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` ($\alpha=6, \vartheta=9.0$), `K(7,3)` ($\alpha=15, \vartheta=15.0$), `C7_compl` ($\alpha=2, \vartheta=2.109916$), `Alon (1998)`, `Rule #1`.

### 30-Cycle Target C Verdict (`@inventor-packing`)
Across Cycles 26–30 (following Cycles 1–25 geometric/SOS/entropy closures), `@inventor-packing` systematically ruled out all remaining packing/combinatorial/tensor-network candidates for breaking $\vartheta(C_7) = 3.3176672074$:
- **Polytopal & Spectral Cuts (Cycle 26 & 28):** `F157` CdV/SAP, `F175/F176/F186` thresholds, `Las_3^+`, $G_3^{\boxtimes m}$ fixed-wt collapse, `F126` odd-cut PSD-rank obstruction, and `F172` Euclidean Ramseyness of $D_m$-transitive Lovász umbrellas.
- **Hardcore Polynomials & Transfer Networks (Cycles 27–30):** `F113` real-rootedness/edge-Bethe, `F265` bipartite strip PEPS & Boundary-MPS (`r=16`), positive/PSD/DNN odd-torus MPO contractions, high-fugacity Pirogov–Sinai (`R_u -> 0`), complex-fugacity contours, $\bigwedge^k(W_0^L)$ / $\det(I-zW_0)$, simplicial cohomology (`Betti`/`I(-1)`), Ihara/Bartholdi zetas (`M=(d-1)^N`), and Chertkov–Chernyak loop series (`trunc<=3 < 0`, Ihara resummations failing `G1/G3/Rule #1`).
Every remaining geometric/statistical-physics invariant either tracks $\alpha(G)$ (`< sqrt(5)` on $C_5$, failing `G1` & `G3`), loses odd-torus cancellation (`2\lambda_1` / `N/2` blowup), or collapses to $\vartheta(C_7) = 3.3176672074$.
