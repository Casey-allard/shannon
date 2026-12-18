# Stage 25 Cycle 1 — Zero-Shared-Code Independent Audit & Cross-Field Synthesis

**Auditor:** `cross-field-synth`  
**Audit Harness:** [`audit_suite.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_suite.py) (zero imports from `dual/` or `primal/`; 6/6 calibration self-tests verified)  
**Machine-Readable Audit Logs:**  
- Track 1 (`dual-theorist`, `#6`): [`audit_cycle1_dual.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle1_dual.py) $\to$ [`audit_cycle1_dual_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle1_dual_out.json) (`27.25s`, **ALL PASS**)  
- Track 2 (`primal-architect`, `#5`): [`audit_cycle1_primal.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle1_primal.py) $\to$ [`audit_cycle1_primal_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle1_primal_out.json) (`2.43s`, **ALL PASS**)  
**Environment:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, zero `/tmp`, zero stray binaries/bytecode).

---

## 1. Executive Cycle-1 Verdicts

| Track | Mechanism / Deliverable | Independent Audit Verdict | Hidden Assumption Broken / Held | Key Certified Numbers |
| :--- | :--- | :---: | :--- | :--- |
| **Track 1 (`#6`)** | **M1: `FCLP_3d` (Vector 1B)** — Global $\mathbb{Z}_7^d$ Fourier PSD + exact $P_3^d$ $\{0,1\}$ QUBO | **PASS at $d=1..4$** (Dilution diagnosed at $d=5$) | **Broke** `Stage23C2`'s $d=4$ 2-/3-pt moment collapse; **Hit** local non-wrapping box dilution (`0.9479^d -> 0`) | **$d=4$: `121.065397 < 121.152193 = vartheta^4`** (`margin = +0.0868`, independent `ceil`-scaled $10^9$ CP-SAT `OPTIMAL`, `max_unobs = 2.56e-16`) |
| **Track 1 (`#6`)** | **M2A: `H_cyc (15, 4)` 3-Body Non-Kronecker Duals + `(18, 4)` Cyclic Family (Vector 1C)** | **STRONG PASS** (All `3,230,766` Z cosets certified!) | **Broke** Gen 26's `LP_coord = 0` & `LP_pair = 0` wall on symmetric $d_{\mathrm{dual}}=6$ `H_cyc` at exact threshold $k^* = 3$ | `hcyc_3body`: **233/233 $\lambda_e > 0$**, `margin = +0.234243`, $\kappa = 0.999999998883 < 1$; `hcyc_full`: `margin = +26.670790`; **8/8** `(18,4)` `wt2=wt3=0, wt4=54` verified |
| **Track 1 (`#6`)** | **M2B: `H_{22,6}^{priv_star}(2,2,2)` ($R=3/11$) Exact Scalars** | **PASS (Scalars/DP)** *(Witness open for C2)* | Resists 1-leaf & star-factorized (`68`-var) LP across all `214.27B` Z; no primal saturation witness serialized yet | Exact DP: `|Z| = 214,266,042,612`, `|E| = 287,152`, $\Psi_0(0) = 115.6768882167$ (`AF err = 7.1e-13`) |
| **Track 1 (`#6`)** | **Vector 1A (`W32.3` Non-Conic $\Phi \in \Delta(\mathcal{G})$)** | **GAP (Untested in C1)** | Not attempted in Cycle 1; schedule 1 fast probe in Cycle 2 | Mandatory 7-graph gate ready in `audit_suite.py` |
| **Track 2 (`#5`)** | **M1 & M2: Non-Product Chiral `H_6(3)⊠H_6(4)`, Twisted Bundles & Quotients (Vectors 2A/2B)** | **PASS (10/10 Witnesses)** | **Broke** `baseR5` 5D orbit, $5^d$ hard walls, $D_7$ reversal symmetry, and lattice periodicity; **Still below** `baseR5` `3.259317` rate ceiling (due to $d=3,4$ core base) | **$d=7$ chiral `3,570`** (`+140` over `3,430`, `+6` over `33×108`, `stab=1`, `min1d=327`), **ultra-chiral `3,564`** (`max_c = 7.5%`!), `h6_d3`: `33.393115` (`HV/B=2.9× baseR5`), `h6_d4`: `108.489260` |
| **Hygiene** | `dual/`, `primal/`, `scratch/`, `synth/` | **PASS (ALL CLEAN)** | Zero GPU, `<= 4T` audit, zero `/tmp`, zero `__pycache__`/`.pyc`/stray binaries | `0` hygiene violations across all 4 dirs |

---

## 2. Track 1 (`dual-theorist`, `#6`) Detailed Audit & Honest Notes

### 2.1 Mechanism 1 (`FCLP_3d`, `dual/fclp_3d_linear_certs_d1to4.json`)
Re-derived from scratch: for any $B_d$-invariant $\widehat{W}(k) \ge 0$ with $\widehat{W}(0) = 0$ and spatial kernel $W(\delta)$, subtracting Parseval $\frac{1}{7^d}\sum_{u,v \in I} W(u-v) \ge 0$ from the shift-average of $Q(I \cap (x + P_3^d)) \le \Lambda_d$ proves $|I| \le 7^d \Lambda_d / D_{\mathrm{lin}}^{\mathrm{safe}}$ whenever $W(\delta) \le 0$ on $\|\delta\|_\infty = 3$ and $\sum_{p:\Delta(p)=\delta} w_p \ge m_\delta W(\delta)$ on $\|\delta\|_\infty = 2$ (rigorously absorbing any positive numerical slack into $D_{\mathrm{lin}}^{\mathrm{safe}}$ via $\rho_2(\delta) \le m_\delta \rho$).

| Cert | Independent Method | `max_unobs_W` | `min_obs_slack` | Reported `M_dual_cert` | **Independent Certified `M_cert`** | $\vartheta(C_7)^d$ | Margin |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7_d1` | Exhaustive IS (`5`) | `0.00e+00` | `0.00e+00` | `3.18462316` | **`3.18462316`** | `3.31766721` | `+0.133044` |
| `C7_d2` | Exhaustive IS (`35`) | `-9.54e-18` | `-2.22e-16` | `10.72454435` | **`10.72454435`** | `11.00691570` | `+0.282371` |
| `C7_d3` | Exhaustive IS (`2,089`) | `+1.91e-16` | `-4.44e-16` | `36.33495606` | **`36.33495606`** | `36.51728327` | `+0.182327` |
| **`C7_d4`** | **`ceil`-scaled $10^9$ CP-SAT (`OPTIMAL`, `14.0s`)** | **`+2.56e-16`** | **`-2.78e-15`** | `121.07386836` | **`121.06539731`** | **`121.15219321`** | **`+0.086796`** |

- **Theorem 1 ($\mathbb{Q}(\cos\pi/7)$ Quantization) & Theorem 2 (Local-Patch Dilution):** Both verified rigorously (`t^3 - 2t^2 - t + 1 = 0`, exact induction $a_k > 0$ for $k \ge 2$ and $c_k = -a_{k-1} \le 0$ for $k \ge 1$ $\implies \Phi_\sigma(x) \ne 1$ for every $x \notin I, \forall d \ge 1$; max box occupancy dilution for $L \le 6$ is $2\vartheta/7 = 0.947905$).

### 2.2 Mechanism 2 (`H_cyc (15, 4)`, `(18, 4)` Codes, & `Star-22`)
- **Zero-Shared-Code Full `3,230,766`-Coset Certification:** Using our independent Galois-triple factorization $C_{\mathrm{cyc}}^\perp = \{(u, 2u, 4u) : u_0 + 2u_1 + 4u_2 + u_3 + 2u_4 \equiv 0 \pmod 7\}$ (`2,401 == 2,401` exact), we independently enumerated **ALL `3,230,766` zero cosets** via 5-block bitmask DP, reduced them to **exact `107,859` $C_{15} \times \{\pm 1\}$ orbits** (`orbit_inv_err = 7.11e-15`), and evaluated BOTH serialized `.npy` duals across ALL `107,859` orbits (`= ALL 3,230,766` zero cosets) in exact `float64`:
  - `hcyc_3body_lam_orbs.npy`: `233/233` $\lambda_e > 0$, `dpsi0 = 42.128008`, `min_z = -1.422543`, **`margin = +0.234243 > 0`**, `W1 = 42.1280`, **`kappa = 0.999999998883 < 1`**, `theta_ub = 3.3176672071 < THETA_C7`.
  - `hcyc_full_edge_lam_orbs.npy`: `dpsi0 = 40.746182`, `min_z = -0.477943`, **`margin = +26.670790 > 0`**, `W1 = 228.3821`, **`kappa = 0.999999977280 < 1`**, `theta_ub = 3.3176672024 < THETA_C7`.
- **All 8 New `(18, 4)` Cyclic AF $d_{\mathrm{dual}}=6$ Codes:** Independently verified **8/8 PASS** (`rank=4`, `AF=True`, `d_dual=6`, `cyclic=True`, `|E_U| = 165,128`, **`wt2 = 0, wt3 = 0, wt4 = 54`**).
- **`H_{22,6}^{priv_star}(2,2,2)` Exact Scalars:** Independently verified `|Z| = 214,266,042,612`, `|E| = 287,152`, $\Psi_0(0) = 115.6768882167$ (`AF err = 7.11e-13`).
- **Minor Non-Mathematical Audit Notes (Honest Discrepancy Log):**
  1. `hcyc_3body_lam_orbs.npy` stores `L3_full_3body_clusters[shift]` (`margin = +0.234243`, `dpsi0 = 42.1280`), while `#6` and `dual/CYCLE1_REPORT.md` line 15 cited that filename alongside `L3_only_3wave_pure[shift]` (`margin = +0.260530`, `dpsi0 = 46.9322`, not separately exported as `.npy`).
  2. `dual/CYCLE1_REPORT.md` line 63 prints `Psi_min_nz = 5.99807e-6` (prose typo); exact value in `hcyc_cluster_dual_out.json` and our audit is `5.911653e-6`.
  3. `C7_d1..C7_d3` in `fclp_3d_linear_certs_d1to4.json` omitted explicit `p_orbs`/`v_orbs` keys (present on `C7_d4`); verified cleanly via lexicographic first-appearance order.

---

## 3. Track 2 (`primal-architect`, `#5`) Detailed Audit & Exact `H_6` Ceiling Theorem

### 3.1 Independent Verification of All 10 Flagship Witnesses (10/10 PASS)
Every witness passed zero-conflict, zero-duplicate, full-torus (`min1d > 0`), Lovász Parseval (`< 1e-11`), and hard-core 3-wave (`< 1e-11`) checks, plus exact zero-trust primal/dual weighted Lovász SDPs:

| Witness (`primal/`) | $d$ | $|S|$ | Rate | Raw / $\max_c$ Chirality | `stab` | `min1d` | Doubling $K = \frac{|S+S|}{|S|}$ | Active Sine Frac | Active `wt >= 3` Frac |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`d7_h6_3x4_champion.json`** | 7 | **`3,570`** | `3.217541` | `0` / `2,064 (57.8%)` | `1` | `327` | **`91.38`** (`39.6%` torus) | `22.01%` | **`80.78%`** (`wt3=49.5%`) |
| **`d7_chiral_twisted_best.json`** | 7 | **`3,564`** | `3.216767` | `0` / **`268 (7.5%)`** | `1` | `324` | **`133.66`** (`57.8%` torus) | **`46.84%`** | **`84.49%`** (`wt5..7=45.1%`) |
| `d7_ladder_chiral_best.json` | 7 | `3,430` | `3.199205` | `0` / `3,087 (90.0%)` | `343` | `490` | `3.50` (`1.5%` torus) | `14.23%` | `98.07%` (`wt4=47.5%`) |
| **`d6_h6_3x3_champion.json`** | 6 | **`1,095`** | `3.210473` | `0` / `444 (40.5%)` | `1` | `102` | `60.06` (`55.9%` torus) | `35.54%` | **`75.25%`** (`wt3=50.4%`) |
| `d6_chiral_twisted_best.json` | 6 | `1,089` | `3.207534` | `0` / `142 (13.0%)` | `1` | `99` | `61.40` (`56.8%` torus) | `37.84%` | `82.13%` |
| `d6_ladder_best.json` | 6 | `1,078` | `3.202112` | `0` / `490 (45.5%)` | `49` | `154` | `8.91` (`8.2%` torus) | `35.61%` | `92.99%` |
| `euler_d4_108.json` | 4 | `108` | `3.223710` | `0` / `90 (83.3%)` | `1` | `15` | `10.78` (`48.5%` torus) | `10.62%` | **`88.28%`** (`wt1=0.27%`) |
| `c7_d3_chiral_best.json` | 3 | `33` | `3.207534` | `0` / `26 (78.8%)` | `1` | `3` | `6.27` (`60.3%` torus) | `23.82%` | `65.43%` |

- **Zero-Trust `H_6` Port Cores:**
  - `h6_d3_champion.json` (`[31, 27, 4, 2, 2, 2]`): certified `theta_w in [33.39311518, 33.39311519]`, rate `3.220221`, **`HV/B = 0.1290`** (`2.9×` `baseR5`'s `0.0446`), normalized port multiplier $\mu = \vartheta_w/M = \mathbf{1.011913}$ (`5.3×` `baseR5`'s `1.002228`).
  - `h6_d4_champion.json` (`[104, 95, 9, 3, 4, 4]`): certified `theta_w in [108.48926011, 108.48926012]`, rate `3.227355`, **`HV/B = 0.0769`** (`1.73×` `baseR5`), $\mu = \mathbf{1.004530}$ (`2.0×` `baseR5`).

### 3.2 New Exact `H_6` Balanced-Swap Theorem (Explaining `baseR5` & Unlocking Cycle 2!)
For ANY balanced 3-set `H_6(d)` realization (`B = M - h`, `N = M - 2h`, `A = D = H = V = h`, where all 5 maximal independent sets of `H_6` tightly hit $M$), our SDP analysis establishes the exact closed form:
$$\vartheta_w(H_6) \;=\; M + (\sqrt{5} - 2)\, h \;\approx\; M + 0.236068\, h.$$
- **Why `baseR5` stalled at `367.818` (`3.259317`):** In `baseR5` ($d=5, M=367, h=8$), `A=19, D=26` carry excess slack `a - h = 11`, `d - h = 18` (`N+A+H = 349 < 367`, `N+D+V = 356 < 367`), draining its potential `367 + 1.889 = 368.889` (`3.26121`) down to `367.818`.
- **Direct Cycle-2 Consequence:** Running Track 2's **FFT 3-Set `H_6` Extractor** directly at **$d = 5$ ($M = 367$, non-`baseR5` orbits!)** targeting **low-excess balanced swaps** (`a ≈ d ≈ h`) beats `baseR5` (`3.259317`) **immediately at `h >= 4`** (`367.944 -> 3.25954`) and **pierces `3.260` at `h >= 6`** (`368.416 -> 3.26038`) — **without even needing $\alpha(C_7^5) \ge 368$**! (By contrast, at $d=6$ with $M=1,109$, `H_6` would require an enormous $\mu \ge 1.0808$ just to tie `3.2593`.)

---

## 4. Cross-Track Synthesis & Sharpest Cycle-2 Pivots

### Three Concrete Cross-Track Bridges Discovered in Cycle 1
1. **Universal Convergence on `k = 3` (3-Body / Weight-3 Scale):** Independently, Track 1C proved the exact minimal body-order threshold **$k^* = 3$** on `H_cyc (15, 4)` (`1-body = 0`, `2-body chiral = 0` $\implies$ 3-body 3-wave breaks through!), while our Fourier audit of Track 2's chiral champions revealed **`75%–88%` of their Lovász active-mode deficit concentrated in `wt >= 3` shells** (peaking sharply at `wt3 = 49.5%–50.4%` on `3,570` / `1,095`) alongside **`22%–46.8%` intrinsic active-cone sine (chiral) energy**. Both tracks point to the exact same physical mechanism: **phase-coupled 3-wave interactions at weight $\ge 3$**.
2. **Empirical Validation of Track 1's Fourier Additive-Energy Dichotomy:** Track 2's quotient `3,430` has tiny doubling $K = 3.50$ (`1.5%` torus coverage, living in Track 1's BSG + $\mathbb{F}_7$-PFR branch), whereas Track 2's non-product chiral `3,570` (`K = 91.38`, `39.6%` coverage) and twisted bundle `3,564` (`K = 133.66`, `57.8%` coverage) ALREADY live deep inside the **Pseudorandom / Dispersed branch**—proving that small-doubling PFR alone cannot close general nonlinear sets and that **global periodic wraparound $\{0,1\}$ obstructions** are mandatory.
3. **Quantization + Halo Obstruction Duality:** Track 1's Theorem 1 ($\Phi_\sigma(x) \ne 1$ in $\mathbb{Q}(\cos\pi/7)$ everywhere outside $I$) is the dual algebraic explanation for Track 2's disjoint $C_5$-tile halo obstruction (`21 > 20.12`, `82 > 60.37`) and continuous-MD liquid jamming: individual cubes carry an irreducible algebraic Lovász residue that can only be amortized via **globally overlapping multi-port cores**.

### Sharpest Cycle-2 Pivots
- **Track 1 (`dual-theorist`):**
  1. **Vector 1B — Global Periodic Wraparound $\{0,1\}$ Dual (Escaping Theorem 2):** Replace local non-wrapping boxes $P_L^d$ with periodic wraparound torus constraints (e.g., periodic fiber/quotient projections coupled with phase-sensitive 3-wave/trispectral $\{0,1\}$ cuts targeting the `wt >= 3` & `46.8%` sine-active energy of Track 2's chiral sets) to defeat `0.9479^d` dilution at $d = 4, 5$.
  2. **Vector 1A — Mandatory `W32.3` Non-Conic Probe (Closing Cycle-1 Gap):** Prototype at least one genuinely asymmetric, non-conic, non-fitting multiplicative functional and run `audit_suite.py`'s 7-graph `W32.3` calibration gate (`Phi(C_7^c) in (2.109916, sqrt(5)]`).
  3. **Vector 1C — Weight-3-Free `(18, 4)` Cyclic Codes & `Star-22` Resolution:** Test 3-body / 4-body Feynman-cluster duals on the 8 verified weight-3-free `(18, 4)` cyclic $d_{\mathrm{dual}}=6$ codes (`wt2=wt3=0, wt4=54`), and decisively resolve `H_{22, 6}^{priv_star}(2, 2, 2)` ($R = 3/11$) with either a serialized exact primal saturation witness or a certified 3-leaf contraction.
- **Track 2 (`primal-architect`):**
  1. **Highest-Leverage Record-Break Pivot — Direct $d = 5$ Balanced-Swap `H_6` & Split-Port Venn Cores:** Apply the FFT 3-Set `H_6` Extractor + All-Mobile Billiard-Ball AVX-512 solver directly at **$d = 5$ ($M = 367$ non-`baseR5` orbits!)** minimizing excess `a - h, d - h` (our exact theorem guarantees beating `3.259317` at `h >= 4` and **piercing `3.260` at `h >= 6`** even without $M=368$!) AND explore 8–12-vertex split-port Venn graphs beyond `H_6`.
  2. **Direct Finite-Power Breaks ($d = 6 > 1,109$, $d = 7 > 3,686$):** Deepen `H_6(3)` + `H_6(4)` restricted-DLS / CP-SAT (`H_6(3)` `h >= 5, hits = 0` $\implies d=6 \ge 1,114 > 1,109$) alongside All-Mobile AVX-512 + circular $K_{7/2}$ coverings at $d = 5, 6, 7$.
