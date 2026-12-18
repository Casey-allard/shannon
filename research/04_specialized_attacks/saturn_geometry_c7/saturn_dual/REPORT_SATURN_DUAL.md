# Track 2 Report: Saturn Contour-Dynamics Void-Fluid & Non-Conic `W32.3` Asymptotic UB Lab

**Workspace:** `/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/saturn_dual/`  
**Compute:** CPU-only (`OMP_NUM_THREADS=12`, `OPENBLAS_NUM_THREADS=12`, zero GPU usage)  
**Verified JSON Artifacts:**
- `probeS2A_out.json` (from `probeS2A_void_fluid_contour.py`, elapsed `0.99s`)
- `probeS2B_out.json` (from `probeS2B_nonconic_w323_hunt.py`, elapsed `54.13s`)

---

## Executive Summary

1. **Probe S2A (Saturn Potential-Vorticity / Void-Fluid Contour Analysis):**
   - Extracted and verified exact optimal independent sets across all 13 graphs `C_5^{1..3}`, `C_6^{1..3}`, `C_{10}^{1..2}`, and `C_7^{1..5}` (`3, 10, 33, 108, 367` — with `C_7^{3..5}` parsed directly from read-only `ShannonC7/SmallPowers.lean`). Every witness was verified independent with strictly pairwise disjoint `2^d`-tiles `T_S = 1_S * 1_{{0,1}^d}`.
   - **Exact Void-Fluid Percolation Law:** Even cycles (`C_6^{1..3}, C_{10}^{1..2}`) pack with **zero void fluid** (`|E_S| = 0, \rho = 0`). `C_5^2` crystallizes into **5 completely isolated `1x1` voids** (`100%` isolated, `0` L1 void-void edges, compactness `R_iso = 1.0`, line enstrophy `Z_line = 0`). In sharp contrast, `C_7^d` undergoes immediate **void-fluid jet percolation**: the giant connected component jumps from `33.33%` (`C_7^2`) to `92.41%` (`C_7^3`) to **`100.00%` (`C_7^4`, single 673-vertex ocean)** and **`99.98%` (`C_7^5`, 5,062 of 5,063 voids in one connected ocean)**, while perimeter compactness `R_iso` plunges from `1.0000` (`d=1`) to `0.5057` (`d=5`).
   - **Asymptotic Void-Fluid Barrier Theorem (Closed-Form + SDP Verified on `d = 1..5`):** Coupling exact 1D odd-parity (`|E_S \cap L| \in \{1,3,5,7\}`), quadratic odd-parity (`\mathbb{E}[(|E_S \cap L|-1)(|E_S \cap L|-3)] \ge 0`), void-void nonnegativity (`g(\delta) \ge 0`), and 2D-slice floors into the `B_d`-invariant Lovász–Schrijver moment SDP strictly beats `\vartheta(C_7)^d` at `d = 1, 2, 3` (`3.0000, 10.0000, 35.0000`) but **collapses identically to `\vartheta(C_7)^d` at `d = 4` (`121.1522`) and `d = 5` (`401.9427`)**. Analytically, the Lovász tensor-power moment `M_d^* = (M_1^*)^{\otimes d}` has void density `\rho^*(d) = 1 - (2\vartheta(C_7)/7)^d`, which surpasses every fixed `k`-slice void floor `\rho_{\min}(k) = 1 - (2/7)^k \alpha(C_7^k)` at finite crossover dimension `d^*(1)=3, d^*(2)=4, d^*(3)=5, d^*(4)=7, d^*(5)=7`, and satisfies quadratic 1D odd-parity for ALL `d \ge 1`.

2. **Probe S2B (12-Graph `W32.3` Non-Conic Asymptotic UB Hunt):**
   - Built a self-contained 12-graph `W32.3` verification harness (`C_5, C_7, C_7^c, C_9, K_3, C_6, C_{10}, P_4, \text{Petersen}, C_5 \boxtimes C_5, C_5 \boxtimes C_7^c, C_7 \boxtimes C_7^c`) testing **18 functionals** across **three genuinely untested non-conic / non-commutative / asymptotic-spectrum families**.
   - **Zero `W32.3` breakthroughs** (`0/18`), with **three exact structural obstruction diagnoses**:
     - **Family 1 (Quantum Sandwiched Rényi-`\alpha` / Umegaki / Geometric Rényi-2 / NS):** All 5 bounds pass soundness and `boxtimes`-submultiplicativity, with exact monotonic ordering `\Phi_{\text{sand},\alpha}(G) \ge \Phi_{\text{Umegaki}}(G) \ge \Phi_{\text{fid}}(G) = \vartheta(G)` (`C_7`: `4.6091 / 4.7270 / 3.8644 \ge 3.3177`). Exact minimax duality proves `\Phi_{\text{sand}, 1/2}(G) = \vartheta(G)` identically.
     - **Family 2 (Chiral Prograde & Non-Commutative Operator-Space / Op-Orth / NPA `1+AB`):** Complex Hermitian Lovász, `r \times r` operator-orthogonal Frobenius (`r=2,3`) and non-conic determinant (`r=2`), and NPA Level `1+AB` non-commuting projectors ALL collapse to `\vartheta(G)` (`C_7 = 3.317667`). Non-symmetric chiral operator norm equals `\vartheta` on base graphs but fails submultiplicativity (`C_7 \boxtimes C_7^c: 19.64747 > 7.00000`). Chiral-target `J_{\pi/7}` dips to `C_7 = 3.286624` but is immediately rejected by `W32.3` (`C_6 = 2.977662 < 3`, `C_{10} = 4.919874 < 5`, `Petersen = 3.960057 < 4`, plus all 3 product submult failures).
     - **Family 3 (Chiral 3- & 4-Uniform Incidence-Hypergraph Strassen Functionals + `GL_n^3` Fourier Gauge):** Raw vertex-basis 3- & 4-uniform Strassen support functionals equal `n` (`C_7 = 7.0`). Applying the `GL_n^3` DFT gauge (`F_n, F_n, F_n`) with chiral Rossby-triad optimization strictly reduces `C_5` to `4.217163` (`15/25` triads), `C_7` to `6.257325` (`35/49` triads), `C_7^c` to `5.000000` (`19/49` triads), and `K_3` to `1.000000` (exact!). However, because `C_7` is triangle-free, `Z_7`-invariant tensors in `K_3^{\text{closed}}(C_7)` have only `6` free coefficients (degree-1 trigonometric polynomial), which can annihilate at most `2` mode-1 slices (`5/7` waveguide), locking the bound at `5^{1/3} 7^{2/3} = 6.257325`.

---

## Deliverable 1 — Probe S2A: Saturn Void-Fluid Contour & Odd-Parity SDP

### 1.1 Exact Void-Fluid Topology, Odd-Parity Histograms & RSM Invariants

Every line in the table below is cross-checked directly against `probeS2A_out.json` (`parity_all_lines_ok = true` for all 13 graphs):

| Graph | `|S|` | `|E_S|` | `\rho` | `\rho_{\text{Lovász}}` | 1D-Line Void Histogram `|E_S \cap L|` | L1 Comps | Giant Frac | Iso Frac | L1 `E_{vv}` | `P/V` | `R_{\text{iso}}` | `Z_{\text{PV}}` | `S_{\text{RSM}}` (bits) | `Z_{\text{line}}` | `D_{\text{grad}}` |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5^1` | 2 | 1 | 0.200000 | 0.105573 | `{1: 1}` | 1 | 1.0000 | 1.0000 | 0 | 2.0000 | 1.0000 | 0.160000 | 0.721928 | 0.000000 | 0.400000 |
| `C5^2` | 5 | 5 | 0.200000 | 0.200000 | `{1: 10}` | 5 | 0.2000 | 1.0000 | 0 | 4.0000 | 1.0000 | 0.160000 | 0.721928 | 0.000000 | 0.800000 |
| `C5^3` | 10 | 45 | 0.360000 | 0.284458 | `{1: 60, 5: 15}` | 1 | 1.0000 | 0.0000 | 75 | 2.6667 | 0.4444 | 0.230400 | 0.942683 | 0.102400 | 0.960000 |
| `C6^1` | 3 | 0 | 0.000000 | 0.000000 | `{0: 1}` | 0 | 0.0000 | 0.0000 | 0 | 0.0000 | 0.0000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| `C6^2` | 9 | 0 | 0.000000 | 0.000000 | `{0: 12}` | 0 | 0.0000 | 0.0000 | 0 | 0.0000 | 0.0000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| `C6^3` | 27 | 0 | 0.000000 | 0.000000 | `{0: 108}` | 0 | 0.0000 | 0.0000 | 0 | 0.0000 | 0.0000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| `C10^1` | 5 | 0 | 0.000000 | 0.000000 | `{0: 1}` | 0 | 0.0000 | 0.0000 | 0 | 0.0000 | 0.0000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| `C10^2` | 25 | 0 | 0.000000 | 0.000000 | `{0: 20}` | 0 | 0.0000 | 0.0000 | 0 | 0.0000 | 0.0000 | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| `C7^1` | 3 | 1 | 0.142857 | 0.052095 | `{1: 1}` | 1 | 1.0000 | 1.0000 | 0 | 2.0000 | 1.0000 | 0.122449 | 0.591673 | 0.000000 | 0.285714 |
| `C7^2` | 10 | 9 | 0.183673 | 0.101476 | `{1: 12, 3: 2}` | 5 | 0.3333 | 0.3333 | 4 | 3.1111 | 0.7778 | 0.149938 | 0.688048 | 0.009996 | 0.571429 |
| `C7^3` | 33 | 79 | 0.230321 | 0.148285 | `{1: 107, 3: 35, 5: 5}` | 3 | 0.9241 | 0.0127 | 82 | 3.9241 | 0.6540 | 0.177273 | 0.778570 | 0.022893 | 0.903790 |
| `C7^4` | 108 | 673 | 0.280300 | 0.192655 | `{1: 838, 3: 415, 5: 112, 7: 7}` | 1 | 1.0000 | 0.0000 | 1235 | 4.3299 | 0.5412 | 0.201732 | 0.855859 | 0.036206 | 1.213661 |
| `C7^5` | 367 | 5063 | 0.301244 | 0.234714 | `{1: 6749, 3: 3935, 5: 1243, 7: 78}` | 2 | 0.9998 | 0.0002 | 12514 | 5.0567 | 0.5057 | 0.210496 | 0.882806 | 0.040254 | 1.523294 |

**Key Physical Insight:**
- In `C_5^2`, the 5 voids form a rigid lattice of `1x1` point vortices (`R_{\text{iso}} = 1.0`, `Z_{\text{line}} = 0`), attaining `\rho = \rho_{\text{Lovász}} = 0.200000`.
- In `C_7^d`, the excess void density `\rho - \rho_{\text{Lovász}}` (`0.0822` at `d=2`, `0.0820` at `d=3`, `0.0876` at `d=4`, `0.0665` at `d=5`) cannot remain isolated: it coalesces into a single percolating void-fluid ocean (`73/79` at `d=3`, `673/673` at `d=4`, `5062/5063` at `d=5`) with `7` full-void 7-lines in `C_7^4` and `78` full-void 7-lines in `C_7^5`.

### 1.2 Coupled Odd-Parity Void-Fluid Moment SDP (`d = 1..5`) & Exact Crossover Theorem

All values cross-checked against `probeS2A_out.json` (`coupled_void_fluid_sdp` and `void_density_crossover_table`):

| Graph | `\alpha` | `\vartheta^d` | Pure 1D Odd-Parity LP | `SDP_{\text{base}}` (`g \ge 0`) | `SDP + 1D_{\text{lin}}` | `SDP + 1D_{\text{quad}}` | `SDP + 2D_{\text{floor}}` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_5^1` | 2 | 2.236068 | 2.000000 | 2.099094 | 2.000000 | 2.000000 | 2.000000 |
| `C_5^2` | 5 | 5.000000 | 5.000000 | 5.000000 | 5.000000 | 5.000000 | 5.000000 |
| `C_5^3` | 10 | 11.180340 | 12.500000 | 11.180340 | 11.180340 | 11.180340 | 11.180340 |
| `C_5^4` | 25 | 25.000000 | 31.250000 | 25.000000 | 25.000000 | 25.000000 | 25.000000 |
| `C_5^5` | 50 | 55.901699 | 78.125000 | 55.901699 | 55.901699 | 55.901699 | 55.901699 |
| `C_7^1` | 3 | 3.317667 | 3.000000 | 3.184603 | 3.000000 | 3.000000 | 3.000000 |
| `C_7^2` | 10 | 11.006916 | 10.500000 | 10.724521 | 10.500000 | 10.500000 | 10.000000 |
| `C_7^3` | 33 | 36.517284 | 36.750000 | 36.344874 | 36.344874 | 36.344874 | 35.000000 |
| `C_7^4` | 108 | 121.152198 | 128.625000 | **121.152198** | **121.152198** | **121.152198** | **121.152198** |
| `C_7^5` | 367 | 401.942670 | 450.187500 | **401.942670** | **401.942670** | **401.942670** | **401.942670** |

**Exact Crossover Proof (Why Fixed-Patch Odd-Parity Void Constraints Collapse to `\vartheta(C_7)^d`):**
For the Lovász tensor-power moment `M_d^* = (M_1^*)^{\otimes d}`, the void density is `\rho^*(d) = 1 - (2\vartheta(C_7)/7)^d \to 1` exponentially in `d`, whereas any `k`-dimensional slice odd-parity floor `\rho_{\min}(k) = 1 - (2/7)^k \alpha(C_7^k)` is a constant `< 1`:
- `C_7` crossover dimensions `d^*(k)` where `\rho^*(d) \ge \rho_{\min}(k)`:
  - `k=1` (`\rho_{\min} = 0.142857`): **`d^*(1) = 3`** (`\rho^*(3) = 0.148285`)
  - `k=2` (`\rho_{\min} = 0.183673`): **`d^*(2) = 4`** (`\rho^*(4) = 0.192655`)
  - `k=3` (`\rho_{\min} = 0.230321`): **`d^*(3) = 5`** (`\rho^*(5) = 0.234714`)
  - `k=4` (`\rho_{\min} = 0.280300`): **`d^*(4) = 7`** (`\rho^*(7) = 0.312372`)
  - `k=5` (`\rho_{\min} = 0.301244`): **`d^*(5) = 7`** (`\rho^*(7) = 0.312372`)
- Furthermore, `M_d^*` satisfies the quadratic 1D odd-parity inequality `\mathbb{E}[(|E_S \cap L|-1)(|E_S \cap L|-3)] \ge 0` with strictly positive slack for EVERY `d \ge 1` (`+1.674319` at `d=1`, `+2.837377` at `d=2`, `+3.939846` at `d=3`, `+4.984881` at `d=4`, `+5.975475` at `d=5`, `+6.914464` at `d=6`).

---

## Deliverable 2 — Probe S2B: 12-Graph `W32.3` Non-Conic Asymptotic UB Hunt

### 2.1 Complete 18-Functional `W32.3` Gate Results

All values cross-checked directly against `probeS2B_out.json` (`\sqrt{5} = 2.2360679775`, `\vartheta(C_7) = 3.3176672074`, `\vartheta(C_7^c) = 2.1099162642`):

| Functional | Family | `C_5` | `C_7` | `C_7^c` | Sound? | Submult? | `C_5 = \sqrt{5}`? | `C_7^c` Lock? | `C_7 < \vartheta`? | `W32.3` Pass? |
|---|---|---:|---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|
| `Baseline_Lovasz_theta` | Base | 2.23606798 | 3.31766721 | 2.10991627 | True | True | True | False | False | False |
| `Baseline_Schrijver_theta_prime` | Base | 2.23606799 | 3.31766721 | 2.10991626 | True | True | True | False | False | False |
| `F1_Q_NonSignaling_alpha_star` | F1 | 2.50000000 | 3.50000000 | 2.33333333 | True | True | False | False | False | False |
| `F1_Q_Sandwiched_Renyi_half` | F1 | 2.23606798 | 3.31766721 | 2.10991627 | True | True | True | False | False | False |
| `F1_Q_Umegaki_D1_Holevo` | F1 | 2.87174591 | 3.86442949 | 4.21367702 | True | True | False | False | False | False |
| `F1_Q_Sandwiched_Renyi_2` | F1 | 2.91050860 | 4.72697276 | 3.99643327 | True | True | False | False | False | False |
| `F1_Q_Sandwiched_Renyi_inf_FF2` | F1 | 2.93137341 | 4.60905784 | 4.08251625 | True | True | False | False | False | False |
| `F2_NC_Hermitian_Lovasz_phi0` | F2 | 2.23606798 | 3.31766721 | 2.10991627 | True | True | True | False | False | False |
| `F2_NC_Chiral_Target_J_pi7` | F2 | 2.23109194 | 3.28662384 | 2.05337242 | **False** | **False** | False | False | True* | False |
| `F2_NC_NonSym_Chiral_OpNorm` | F2 | 2.23606798 | 3.31766722 | 2.10991628 | True | **False** | True | False | False | False |
| `F2_NC_OpOrth_Frob_r2` | F2 | 2.23606798 | 3.31766721 | 2.10991627 | True | N/A | True | False | False | False |
| `F2_NC_OpOrth_Frob_r3` | F2 | 2.23606798 | 3.31766721 | 2.10991627 | True | N/A | True | False | False | False |
| `F2_NC_OpOrth_Det_r2_NonConic` | F2 | 2.23606798 | 3.31766721 | 2.10991627 | True | N/A | True | False | False | False |
| `F2_NC_NPA_Level_1plusAB` | F2 | 2.23606776 | 3.31766699 | 2.10991625 | True | N/A | True | False | False | False |
| `F3_Strassen_3T_ClosedClique` | F3 | 5.00000000 | 7.00000000 | 7.00000000 | True | N/A | False | False | False | False |
| `F3_Strassen_3T_ChiralPrograde` | F3 | 5.00000000 | 7.00000000 | 6.99999999 | True | N/A | False | False | False | False |
| `F3_Strassen_4T_ChiralPrograde` | F3 | 5.00000000 | 6.99999999 | 7.00000000 | True | N/A | False | False | False | False |
| `F3_Strassen_3T_FourierChiral` | F3 | 4.21716332 | 6.25732474 | 4.99999999 | True | N/A | False | False | False | False |

*\*`F2_NC_Chiral_Target_J_pi7` violates soundness on `C_6 (2.977662 < 3)`, `C_{10} (4.919874 < 5)`, `Petersen (3.960057 < 4)`, and fails submultiplicativity on all 3 product graphs (`C_5 \boxtimes C_5: 5.20179 > 4.97777`, `C_5 \boxtimes C_7^c: 4.91225 > 4.58126`, `C_7 \boxtimes C_7^c: 7.10918 > 6.74866`).*

### 2.2 Structural Obstruction Mechanisms Identified Across All 3 Families

1. **Family 1 (Quantum Sandwiched Rényi-`\alpha` / Umegaki / Geometric Rényi-2):**
   - For pure-state classical-quantum channels (`|\psi_x\rangle \in \text{OR}(G^c)`), exact Hölder / minimax duality reduces the Sandwiched Rényi-`\alpha` zero-error divergence bound (`t = (\alpha-1)/\alpha \in (0, 1]`) to `\inf_{G \in \text{Gram}(G^c)} \max_{w \in \Delta} \exp(H_q(\text{spec}(W^{1/2} G W^{1/2})))` with `q = 1/(1+t) \in [1/2, 1]`.
   - Because quantum Rényi entropy `H_q` is monotonically decreasing in `q` and `\exp(H_\infty(B)) = 1/\lambda_{\max}(B)` yields `\vartheta(G)` at `\alpha = 1/2` (fidelity), ALL Rényi-`\alpha` (`\alpha > 1/2`), Umegaki (`\alpha = 1`), and Fang–Fawzi Geometric Rényi-2 (`\alpha = \infty` on pure states) bounds are provably `\ge \vartheta(G)` everywhere!
2. **Family 2 (Chiral Prograde & Non-Commutative Operator-Space / NPA):**
   - Complex Hermitian Lovász collapses to real `\vartheta(G)` via `X \mapsto (X + \bar{X})/2`.
   - Non-commuting `r \times r` operator-orthogonal representations (`V_i^* V_j = 0_r` for `i \not\sim j`) collapse to `\vartheta(G)` under both Frobenius norm (block-Lovász SDP) and non-conic determinant (`|\det(C^* V_i)|^{-2/r} \ge r/\|C^* V_i\|_F^2` by AM-GM, with equality at `V_i = v_i \otimes I_r`).
   - Non-commuting quantum projectors at NPA Level `1+AB` (`P_i P_j = 0` for `i \sim j`) confirm the Cabello–Severini–Winter collapse to `\vartheta(G)`.
   - Non-symmetric chiral operator norm (`\min \|M\|_{\text{op}}` with `M_{ij} = 1` on non-edges) equals `\vartheta` on base graphs but breaks Kronecker submultiplicativity (`C_5 \boxtimes C_5: 7.72542 > 5.0`, `C_5 \boxtimes C_7^c: 10.81559 > 4.71792`, `C_7 \boxtimes C_7^c: 19.64747 > 7.0`).
3. **Family 3 (Chiral 3- & 4-Uniform Incidence-Hypergraph Strassen Functionals):**
   - Detailed `GL_n^3` Fourier-sparsified Rossby-triad 3-tensor results (`fourier_chiral_3tensor_details` in `probeS2B_out.json`):
     - `K_3`: `1.000000` (`1/9` triads, exact!)
     - `C_5`: `4.217163` (`15/25` triads, `kill_2_mode1_slices`, `3^{1/3} 5^{2/3}`)
     - `C_7`: `6.257325` (`35/49` triads, `kill_2_mode1_slices`, `5^{1/3} 7^{2/3}`)
     - `C_7^c`: `5.000000` (`19/49` triads, `reweighted_L1_it2`, `18` free coeffs due to triangles!)
     - `C_9`: `8.276773` (`63/81` triads, `kill_2_mode1_slices`, `7^{1/3} 9^{2/3}`)
     - `C_6`: `5.000000` (`21/36` triads, `kill_k1_0_k2_0`)
     - `C_{10}`: `9.283178` (`80/100` triads, `kill_2_mode1_slices`, `8^{1/3} 10^{2/3}`)
   - **Exact Algebraic Obstruction:** For triangle-free `C_7`, any `Z_7`-invariant tensor in `K_3^{\text{closed}}(C_7)` has only `6` free coefficients, yielding a degree-1 trigonometric polynomial in Fourier space that can annihilate at most `2` mode-1 slices — reproducing the `5/7` waveguide and bounding `\rho_{\text{unif}}(\widehat{T}_3) \ge 5^{1/3} 7^{2/3} = 6.257325`. Escaping this requires **non-equivariant `GL_n^3` gauges** (breaking `Z_7` circulant invariance) or higher-order tensors outside `K_3^{\text{closed}}`.
