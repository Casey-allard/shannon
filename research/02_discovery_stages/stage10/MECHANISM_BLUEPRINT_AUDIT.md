# $\Theta(C_7)$ Inverse Mechanism Blueprint Audit & Cross-Disciplinary Assessment
**(Post-Stage 10 — Incorporating Metadata Probes `M1–M5` and Audits of `SO(10)`, String Theory, and `W(3,3)`)**

> **Ground Truth:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`ShannonC7/Wave26Lower.lean`, `LovaszC7.lean`); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`; product `Theta(C_7 ⊠ C_7^c) = 7`; slack `Delta = 0.0588271412`, log-rate budget `eta_max = ln(vartheta / W26) = 0.0178905634`.

---

## Part I — What Exactly Must Be Proved

Any genuine breakthrough on $\Theta(C_7)$ must clear one of three sharp mathematical gates:

1. **Gate `UB-1` (Asymptotic Packing Obstruction on $C_7^d$):**
   Prove an upper bound $\alpha(C_7^d) \le M_d$ with $\limsup_{d \to \infty} M_d^{1/d} < \vartheta(C_7) \approx 3.317667207395$, OR prove $\alpha(C_7^d) < \vartheta(C_7)^d$ at some finite $d$ coupled to a super-multiplicative / amortized reduction $\alpha(C_7^{kd}) \le M_d^k \cdot o(\dots)$ that **escapes finite-dimensional decay** (recall in Wall 20 that even a $d=4$ finite improvement over $\vartheta$ must remain strong enough not to dilute at $O(1/d)$).
2. **Gate `UB-2` (`W32.3` Single-Letter / Submultiplicative Functional):**
   Construct a graph functional $\Phi : \mathcal{G} \to \mathbb{R}_{>0}$ satisfying:
   - **Soundness:** $\alpha(G) \le \Phi(G)$ for all graphs $G$,
   - **$\boxtimes$-Submultiplicativity:** $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ (hence $\Theta(G) \le \Phi(G)$),
   - **Tight Improvement:** $\Phi(C_7) < 3.317667207395$.
   - **Mandatory Necessity Lock (`W32.3`):** If $\Phi(C_5) = \sqrt{5}$, then since $C_7^c \le_{\mathrm{cohom}} C_5$ (by $\left(\frac{-1}{7}\right) = -1$) and $\Theta(C_7 \boxtimes C_7^c) = 7$, monotonicity & submultiplicativity force:
     $$\Phi(C_7^c) \in \left(\frac{7}{3.3176672074},\ \sqrt{5}\right] = (2.109916264,\ 2.2360679775].$$
     Any candidate functional with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7^c) \le 2.109916264$ is **instantly falsified**.
3. **Gate `LB` (Certified Lower Bound $> 3.258840066218353$):**
   Produce an explicit independent realization beating Wave 26 (`d=340` rate `3.258840066218353`). Note from `M3`: iterating `S3b` ($d=340 \to 82{,}620$) converges downward to the $\{B,A,D\}$ fixed point `3.258826789541799` as $N,H,V \to 0$; Wave 26's advantage (`+0.00001328`) comes specifically from its top-level `R170_w26` catalytic composition (`9.422%` $N$ and `5.589%` $H+V$). Thus exceeding Wave 26 requires either higher multi-letter catalysis inside `H_705` or non-lattice constructive codes at prime dimensions $d \ge 7$ ($7, 11, 13$) escaping the $d=6=2\cdot 3$ Korobov crash.

---

## Part II — What Is Strictly Off-Limits (`Walls 1–22`)

The following mechanism classes have **proven impossibility or collapse barriers** across Stages 1–10 and MUST NOT be re-tested in disguised forms:

| Obstruction Family | Sealed Walls | Exact Mathematical Reason It Fails |
| :--- | :--- | :--- |
| **Conic, SDP, Quantum Entanglement & `O(N)` Hierarchies** | Walls 1, 15, 18, 19 | `Las_r^+`, `SEP`/`DPS`/`PPT`/`CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford hierarchy, 32 Stage 1 no-go classes, $T_c$ SOS (`C_7^c` violates `W32.3`), and **any** $\otimes$-closed $\mathcal{K} \subseteq \mathrm{COP}$ collapse to $\vartheta$; bounded-$k$ `COP_0 = vartheta`. |
| **Field-Linear Rank, Haemers Rank & Tensor-Rank CVZ** | Walls 2, 15, 19 | $\mathrm{minrk}_{\mathbb{F}}(C_7^d) \ge 3.5^d > \vartheta^d$ for **ALL** fields $\mathbb{F}$ and $d$; via Schur–Weyl + Bukh–Cox (Wall 19), **EVERY** tight or non-tight clique $m$-tensor CVZ functional has $\Phi_\theta \ge 2.5$ ($C_5$) and $\ge 3.5$ ($C_7$). |
| **Zerosumfree / Tropical / Semiring Quotients** | Walls 3, 5, 8, 9, 20 | Positive semirings collapse to $\bar{\chi}/\bar{\chi}_f$; abelian/translation/CRT quotients, `H1–H3`, `H4+marg` (`3.3020` at $d=4$, `3.53x` gap decay), 2-arc (`10.50`), Period-7 orbit (`35.0` at $d=3$), and `2D-Plaquette + WH-2` (`= \vartheta^4` at $d=4$) lose the global odd-cycle constraint. |
| **Perturbative Loop Moments, Gram Flatness & Single-Lattice Parseval** | Walls 6, 7, 10, 14 | Smooth Krein $k$-loops (`k >= 3`) fail 7-mode 3-waves / Muirhead Hessians; Gershgorin / pruned Bernoulli forces $\vartheta$; single-lattice Parseval (`||v_0||_2 \sim 2.111`) crushes $d=6$ Bragg stars (`K=2` SAT `<= 1,091`); Fubini average $\mathbb{E}[\sum p_1] = (3\vartheta/7)^d = 1.4219^d$ explodes past 367 above $d=16.78$. |
| **Poisson/Bernoulli Flatness, MP Bulk & Continuous Bispectral Cancellation** | Walls 11, 17, 18, 21 | Bernoulli hard-core fluctuations decay (`Var(P_1) <= 0.7659^d -> 0`), `D_KL/d < eta_max` at `d >= 6`; 2D-rect $(\Sigma, \mathbf{S})$ matches Marchenko–Pastur bulk; continuous $p^*$ profiles hit `99.95–99.98%` bispectral cancellation (`R_constr ~ 0.35^d`, `act_E = O(1)`), failing only at binary `{0,1}` quantization (`M1`). |
| **Exhausted Local & Small-Lattice LB Tracks** | Walls 4, 12, 13, 16, 22 | Local moves (`K <= 64`) freeze; $7^5+1=44\cdot 382$ Korobov vanishes for $d=6..8$; `H_705` single swaps lock `134,753`; non-`H_705` 5D `182B FFT + 1.02e10 GPU = 3.257911`; `Cl(0,6) 3+3` (`1195.40`) & `±3 Cl(0,6)` GPU (`1,037/3,362`) trail certified `1,109/3,686`. |

---

## Part III — Empirical Metadata From Probes `M1–M5`

### 1. Why `C_7` Splinters From `C_5` & Flips Strictly Above `6` (`R1` Summary + `M3` Horizons)
The $C_5 \to C_7$ and $> 6$ shift operates along two locked axes (`FINAL_REPORT.md` & `m3_ultrahigh_d_scaling.json`):
- **Cycle-Order Bifurcation (`n = 6 -> 7`):** Four simultaneous transitions at the first non-bipartite odd cycle past $6$:
  1. **Chiral Complement Flip:** $\left(\frac{-1}{5}\right)=+1$ (self-complementary $C_5$) $\to$ $\left(\frac{-1}{7}\right)=-1$ ($C_7^c \le_{\mathrm{cohom}} C_5$, `W32.3`).
  2. **Cubic Pisot–Galois Spectrum (`t^3 + 7t^2 - 49t + 49 = 0`):** Quadratic eigenvalues on $C_5$ vs cubic on $C_7$: $\vartheta = 3.3176672074$, $\lambda_2 = 1.2741266791$, **anti-Perron root $\lambda_3 = -11.5917938865$**, and conjugate multiplier **$r_2 = 1/(2\cos(3\pi/7)) = 2.2469796037 > 1$** (vs $r_1 = 0.5549581321 < 1$). Strictly for $n > 6$, $|\lambda_{\lfloor n/2\rfloor}| > n$ and $r_2 > 1$.
  3. **2-Band Opposite-Sign Cavity:** Dual `p^*` weight splits into competing scales ($q_1+q_2 = 0.34929 > q_0 = 0.30142$, rank-5 dual vs rank-3 on $C_5$).
  4. **Two Non-Edge Scales $\{\pm 2, \pm 3\}$:** Produces the 2D fractal Rauzy tile $\mathcal{R}_7$ and glass-like 5D $B_5(\phi)$ crystals (`C367_B`, `X_tandon`, `WIT_CAL5`) rather than the 1D rank-1 lattice $I_5^{d/2}$.

- **Ultra-High-Dimension Scaling Table (`M3`, `m3_ultrahigh_d_scaling.json`, `d = 1 .. 10,000`):**

| $d$ | Covered Vol `(2*W26/7)^d` | `C_5` Vol `(2*sqrt(5)/5)^d` | $\log_{10}(r_2^d)$ | $\log_{10}(\|\lambda_3/\vartheta\|^d)$ | $\log_{10}((5/\vartheta)^d)$ | $\log_{10}\text{Fubini } (3\vartheta/7)^d$ | `Bern_std(P_1)` | `D_KL / d` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | `9.3e-01` (`-0.0`) | `-0.0` | `0.4` | `0.5` | `0.2` | `0.2` | `6.347e-01` | `1.69e-01` |
| **3** | `8.1e-01` (`-0.1`) | `-0.1` | `1.1` | `1.6` | `0.5` | `0.5` | `6.336e-01` | `5.62e-02` |
| **5** | `7.0e-01` (`-0.2`) | `-0.2` | `1.8` | `2.7` | `0.9` | `0.8` | `5.072e-01` | `2.29e-02` |
| **6** | `6.5e-01` (`-0.2`) | `-0.3` | **`2.1`** | **`3.3`** | `1.1` | `0.9` | `4.467e-01` | **`1.52e-02`** (`< eta_max`) |
| **10** | `4.9e-01` (`-0.3`) | `-0.5` | `3.5` | `5.4` | `1.8` | `1.5` | `2.635e-01` | `3.36e-03` |
| **20** | `2.4e-01` (`-0.6`) | `-1.0` | `7.0` | `10.9` | `3.6` | `3.1` | `6.945e-02` | `1.20e-04` |
| **170** | `5.4e-06` (`-5.3`) | `-8.2` | `59.8` | `92.4` | `30.3` | `26.0` | `1.426e-10` | `5.98e-23` |
| **340** | `2.9e-11` (`-10.5`) | `-16.5` | `119.5` | `184.7` | `60.6` | `52.0` | `2.032e-20` | `6.07e-43` |
| **3,000** | `10^-93.0` | `10^-145.4` | `1054.8` | `1630.0` | `534.4` | `458.6` | `0.000e+00` | `0.00e+00` |
| **10,000** | `10^-310.0` | `10^-484.6` | `3516.0` | `5433.2` | `1781.4` | `1528.6` | `0.000e+00` | `0.00e+00` |

  **Key Crossings (`M3`):**
  1. `D_KL / d < eta_max (0.01789056)` hits **strictly at integer `d >= 6`** (`0.02289 -> 0.01516`).
  2. `Fubini (3*theta/7)^d > 367` crosses at `d > 16.78`; `std(P_1) < 0.05` at `d > 22.46`; covered fraction drops below `10^{-6}` past `d > 193.52` (by `d=340`, `(1 - 2.87e-11)` of $\mathbb{Z}_7^d$ is uncovered void — yet unlike $C_5$, $C_7$'s *covered* fraction `0.9311^d` actually **exceeds** $C_5$'s `0.8944^d` by `10^{+5.93}x` at `d=340` because $\vartheta(C_7)/7 = 0.474 > \sqrt{5}/5 = 0.447$!).
  3. **Iterated `S3b` Tower (`d = 340 .. 82,620`):** Rate declines `3.2588400662` (`lvl=0, d=340`, `B=46.33%, N=9.42%, A=19.43%, D=19.23%, HV=5.59%`) $\to$ `3.2588271929` (`d=1,020`) $\to$ `3.258826789541800` (`d=27,540..82,620`, pure `{B=50.65%, A=24.81%, D=24.55%}`).

### 2. `{0,1}` $(\sigma, S = B_d \sigma)$ Idempotence Defect Scaling (`M1`, `d = 1..5`)
Comparing continuous `p^*` random-phase initialization (`pstar_rand`) vs best exact `{0,1}` witness perturbation (`witness_warm`, `m1.log` / `m1_idempotence_scaling.json`):
- **At $C_5$ ($c = \sqrt{5}$):** `witness_warm` attains **zero defect** (`def/M = 2.7e-15` at $d=2$, `4.7e-14` at $d=4$) on even dimensions where $I_5^{d/2}$ saturates $\vartheta(C_5)$.
- **At $C_7$ ($c \in \{3.25884, 3.29, \vartheta/M^*\}$):**
  - At $d=1,2$, Delsarte LP $M^* = 3, 10$ matches $\alpha$, so `witness_warm` gives `def/M = 0.00000`.
  - Above $d=2$: at `W26` (`3.25884`), `witness_warm` drops to `0.00005` (`L_tot = 0.0184`) at $d=5$; at `3.29`, `def/M` grows `0.03802` ($d=3$) $\to$ `0.07895` ($d=4$) $\to$ `0.05498` ($d=5$); and at **$c = \vartheta(C_7)$ (`M_tgt = 121.15` at $d=4$, `401.94` at $d=5$)** `witness_warm` defect jumps **`0.02252` ($d=3, M^*=35$) $\to$ `0.15629` ($d=4$) $\to$ `0.18901` ($d=5$)**.
  - **Crucial Structural Signature:** In `witness_warm` at $c = \vartheta$, **98.7% ($d=4$) to 99.7% ($d=5$) of the idempotence defect lives in `L_box` (`S^2 - S`)** (`box/M = 0.15434` vs `bin/M = 0.00195` at $d=4$; `0.18836` vs `0.00065` at $d=5$), with **`24.3%–25.5%` of $\|S^2 - S\|^2$ spectral energy (`d_S_A_frac`) forced into the forbidden $A$-cone**, while low-shell `Z`-cone weight **`uZ_low_frac` collapses `1.0` ($d=2$) $\to$ `0.300` ($d=3$) $\to$ `0.0276` ($d=4$) $\to$ `0.00217` ($d=5$)** (compared against `0.333` / `0.149` for $C_5$). Meanwhile `pstar_rand` climbs `def/M = 0.036` ($d=2$) $\to$ `0.120` ($d=3$) $\to$ `0.212` ($d=4$) $\to$ `0.430..0.521` ($d=5$), rounding to invalid sets (`45(10e)` / `18(3e)`).

### 3. Non-Quotiented Holonomy, Blocking Multiplicity & 5D Crystal Signatures (`M2`, `d = 1..7`)
From `m2.log` / `m2_holonomy_and_blocking.json`:
- **Zero Void Holes & $d=6$ Boundary Fragility Rebound:** Every champion IS `d=1..7` has `b_0(void) = 0.0000` (strictly maximal). The 1-hit boundary fraction `b_1` decays `0.5000 -> 0.1282 -> 0.0129 -> 0.0017 -> 0.00043..0.00091` across `d=1..5`, then **jumps 10x at `d=6` (`M=1,109`) to `0.00532`** while blocking variance `var_b` explodes `2.26` ($d=5$) $\to$ `8.34` ($d=6$) $\to$ `18.97` ($d=7$) (surpassing even non-hard-core Bernoulli variance `7.52` at $d=6$, `11.58` at $d=7$), with `max_b = 43` at $d=7$ and `32` axial triples (`(2,2,3)` gaps) appearing strictly at `d=6`!
- **Persistent Two-Scale Jamming (`±2` vs `±3`):** Unlike `C_5` (`100%` `+2` min-separation across `d=2..4`), `C_7` locks `minsep` share at **`(+2: 58.2%–58.4%, +3: 41.6%–42.3%)`** uniformly across `d=5, 6, 7`.
- **Bit-Sliced Balanced Ternary `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ Fingerprint (`d=5`, 367-crystals):** All four inequivalent 367-crystals (`S5`, `X_tandon`, `C367_B`, `WIT_CAL5`) sit in distinct `sum_mod256` residue classes (`120, 228, 44, 164`) yet share nearly identical shell populations (`shells ~ {0:266..272, 1:512..525, 2:528..529, 3:516..523}`) and Hamming distance histograms (`d=2: 43,078..43,198`, `d=3: 41,354..41,566`).

### 4. Dual Convex Corner Anatomy `[GAP-UB2]` (`M4`, `STAB(G)^\circ \setminus \mathrm{TH}(\bar{G})`)
From `m4.log` / `m4_dual_corner_geometry.json`:
- **`C_5` (`11` nonzero antiblocker vertices, `3` orbits) & `C_7` (`15` vertices, `3` orbits):** Every $\{0,1\}$ antiblocker vertex (`nz=1, 2`) sits **strictly ON $\partial \mathrm{TH}(\bar{G})$** (`mu_TH = 1.000000`). **Only** the uniform ray $\frac{1}{\alpha}\mathbf{1}$ protrudes (`mu_TH = 1.118034` on `C_5`, **`1.105889` on `C_7`**).
- **`C_7^c` (`29` vertices, `5` orbits):** Similarly, all four $\{0,1\}$ vertex orbits (`sum = 1, 2, 3`) have `mu_TH = 1.000000`; only $\frac{1}{2}\mathbf{1}$ protrudes (**`mu_TH = 1.054958`** $= 3.5 / \vartheta(C_7^c)$).
- **Kronecker Product $C_7 \boxtimes C_7^c$ (`n = 49`):** Globally $\alpha = \vartheta = 7$, so the uniform ray `(1/7)*1` has `mu_TH = 1.000000`. Yet the cross-factor Kronecker ray `(1/3)*1 ⊗ [0,1,0,0,1,0,1]` still **protrudes outside $\mathrm{TH}$ by `mu_TH = 1.10589018`** — showing `GAP-UB2` cannot simply kill Kronecker rays individually without preserving submultiplicative balance!

### 5. `W(3,3) = GQ(3,3)` Exact Symplectic Geometry Audit (`M5`)
From `m5.log` / `m5_w33_audit.json` (40 projective points of $\mathrm{PG}(3, \mathbb{F}_3)$ with $\omega(x,y) = x_0 y_1 - x_1 y_0 + x_2 y_3 - x_3 y_2 \bmod 3$):
- **Verified Parameters & Spectrum:** `srg(40, 12, 2, 4)`, spectrum `{-4: 15, 2: 24, 12: 1}`. Explicit Bose–Mesner matrices $J - 2.5A$ and $J - \frac{4}{3}\bar{A}$ prove exact $\vartheta(W(3,3)) = 10$ and $\vartheta(\overline{W(3,3)}) = 4$.
- **Exact Classical vs Quantum Separation (`M5`):** OR-Tools CP-SAT proves **$\alpha(W(3,3)) = 7 < 10 = \vartheta(W(3,3))$** (no ovoid exists!) and $\alpha(\overline{W(3,3)}) = 4 = \vartheta(\overline{W(3,3)})$. On the 27-vertex non-neighborhood of vertex 0 (`degs=[8], lam=[1], mu=[0,3]`), $\alpha = 6$ (complement $\alpha = 3$).
- **Exact Fitting / Haemers Ranks & Automorphisms:** Canonical $\mathbb{F}_3$-symplectic fitting matrix $M_{\omega} = (1 - \omega^2) \bmod 3 = (A + I) \bmod 3$ has exact $\mathbb{F}_3$-rank **`11`** (`> 10 = vartheta(W(3,3))` — does not beat $\vartheta$ even on `W(3,3)`!). Over $\mathbb{F}_2, \mathbb{F}_5, \mathbb{F}_7$, minimal diagonal+`A` ranks are `40`, `16`, `16`. Group orders `|Aut(W(3,3))| = |W(E_6)| = 51,840 \equiv 5 \pmod 7` and `|W(D_5)| = 1,920 \equiv 2 \pmod 7`.
- **Homomorphisms (`M5` CP-SAT):** `W33 -> C7`, `W33 -> C7c`, `W33bar -> C7`, `W33bar -> C7c` are all **`False`** (neither $W(3,3)$ nor $\overline{W(3,3)}$ reduces to $C_7/C_7^c$), whereas `C7c -> W33bar` (`C7c -> W33`, `C7 -> W33`, `C7 -> W33bar`) are `True`, proving only trivial bounds $\Theta(C_7) \le 4, 10$.

---

## Part IV — Negative-Space Shape & Cross-Disciplinary Audit

### 1. Direct Assessment: `SO(10)`, String Theory, and `W(3,3)`

| External Physics / Math Framework | Verdict for $\Theta(C_7)$ | Exact Wall / Metadata Verdict & Structural Reason |
| :--- | :--- | :--- |
| **`SO(10)` (or compact Lie / GUT symmetries)** | **OFF-LIMITS** (fails Walls 1, 6, 10, 15, 19, 22) | Continuous orthogonal/unitary invariants (`O(N)`, representation tensors, positive Gram matrices) **cannot improve below $\vartheta(C_7)$**; Schur–Weyl (Wall 19) locks all tensor CVZ bounds to `>= 3.5`; `|W(D_5)| = 1,920` (`mod 7 = 2`), and our own `Cl(0,6)` spinor searches (Wall 22) stalled at `1,037/3,362`. |
| **`W(3,3)` (`GQ(3,3)`, `Sp(4, F_3)`, `W(E_6)`, 2-qutrit Pauli geometry)** | **GRAPH ITSELF: NO; CONTEXTUALITY ANALOGY: YES** (`M5` + Wall 15) | `M5` proves $W(3,3)$ gives only $\Theta(C_7) \le 4$, `7` fails to divide `51,840`, $\mathbb{F}_3$ symplectic rank `11 > 10 = vartheta`, AND **Wall 15 proves $\mathrm{minrk}_{\mathbb{F}}(C_7^d) \ge 3.5^d$ over ALL fields $\mathbb{F}$**. Yet its $\alpha(W(3,3))=7 < 10=\vartheta$ non-ovoid CSW gap IS conceptually exact: beating $\vartheta(C_7)$ means proving an **asymptotic classical-vs-quantum contextuality gap** on $C_7^d$! |
| **String Theory — Part A (Perturbative Worldsheet, CFT Bootstrap, Feynman Loops, Narain/Toroidal Lattices)** | **OFF-LIMITS** (fails Walls 1, 6, 7, 10, 13, 14, 19–21) | Worldsheet/conformal SDPs reduce to `NPA/Las` (`= \vartheta`); perturbative loops crash via 7-mode 3-wave Muirhead Hessians (`|\lambda_3/\vartheta|^d`, Wall 7); toroidal compactifications hit single-lattice Parseval (`Wall 10`) & Korobov loss (`Wall 13`). |
| **String Theory — Part B (Non-Perturbative Dirac/Flux Quantization + Global Odd-Cycle Holonomy)** | **EXACT MATCH TO `UB-1` SURVIVING SHAPE** (`M1`, `M2`, Wall 21) | Notice why: `p^*` continuous wavefunctions match $\vartheta^d$ at `99.98%` cancellation until discrete **$\{0,1\}$ $(\sigma, S=B_d\sigma)$ quantization** is enforced (`M1`: `box/M` defect jumps to `0.154 -> 0.188`, `d_S_A = 25%`, `uZ_low -> 0.002`). Like non-perturbative flux quantization & global holonomy (not perturbative loops!), only **non-quotiented global odd-7-cycle incompatibility coupled directly to $\{0,1\}$ integrality** remains unsealed. |

### 2. Negative-Space Shape of the Missing Mechanism
Any surviving proof for $\Theta(C_7) < \vartheta(C_7)$ MUST simultaneously satisfy **six non-negotiable geometric/analytic invariants**:
1. **Non-linear / Non-conic / Non-linear-rank:** Must NOT factor through PSD cones, $\mathrm{COP}$ subcones, or matrix/tensor rank over any field (`Walls 1, 2, 15, 19`).
2. **Respects `W32.3` Chiral Balance:** Must cleanly separate $C_7^c$ (`Phi(C_7^c) \in (2.109916, \sqrt{5}]`) while locking $\Phi(C_5) = \sqrt{5}$ (`Wall 18`).
3. **Breaks Above Binary/Unit-Box Quantization Without Breaking `p^*`:** Must vanish or flatten on smooth continuous $p^*$ profiles (since `M1` / Wall 21 show `p^*` passes all moment & linear constraints!) and trigger strictly on **`sigma in {0,1}`, `S = B_d sigma in {0,1}`** (`M1` shows `99%` of the $c = \vartheta$ defect is `S^2 - S` spilling into $A$-cone).
4. **Non-Quotiented Across Global $\mathbb{Z}_7^d$:** Cannot compress through fixed-point, abelian, 1D-line, or 2D-plaquette quotients (`Wall 20`); must witness the non-trivial odd-7-cycle holonomy in the `{+2: 58%, +3: 42%}` multi-scale coupling (`M2`).
5. **Escapes High-$d$ Bernoulli Concentration (`d >= 6`):** Above $d=6$, typical occupancy statistics become indistinguishable from Bernoulli (`M3`: `D_KL/d < eta_max`, `std(P_1) < 0.05` past $d=22$), so any surviving bound must act on **deterministic hard-core zero-defect incompatibility** (`b_0 = 0`, global 2-step vs 3-step contour closure) rather than second-moment or density variance (`Walls 17, 18, 21`).
6. **Survives Ultra-High-$d$ Pisot & Anti-Perron Scaling:** Must remain well-behaved as $r_2^d \approx 2.247^d$ and $|\lambda_3/\vartheta|^d \approx 3.494^d$ diverge (`M3`: $10^{3516}$ and $10^{5433}$ at $d=10{,}000$), precluding naive finite-moment or low-$d$ perturbative expansions (`Wall 7`).

### 3. Five Genuine Cross-Disciplinary Equivalencies & Falsifiable Kill-Switches

| # | Cross-Disciplinary Equivalency | Door | Exact Structural Mapping to $\Theta(C_7)$ | Immediate Falsifiable Kill-Switch (`C_5 / C_7^c / C_7`) |
|---|---|---|---|---|
| **E1** | **Statistical Physics: Zero-$T$ Pirogov–Sinai Contour / Lee–Yang Cluster Expansion** | `UB-1` | Maximal IS (`b_0=0`) = zero-$T$ hard-core lattice gas; maps forbidden odd-7-cycle domain walls (`(+2/+3)` mismatch in `M2`) to contour Peierls/Kotecký–Preiss bounds bypassing $T_c$ SOS (`Wall 18`) and Bernoulli MP bulk (`Wall 21`). | Must evaluate to $\le 5^{d/2}$ on $C_5^d$ ($d$ even), NEVER yield `< 3.25884` on $C_7$, and strictly improve upon local 2D plaquettes (`\vartheta^4`) at $d=4$. |
| **E2** | **Non-Perturbative Gauge / Discrete $(\sigma, S=B_d\sigma)$ Idempotence Uncertainty** | `UB-1` | Direct `{0,1}` quantization (`sigma^2=\sigma, S^2=S`) forces `box/M = 0.154..0.188` spectral leakage into $A$-cone (`M1`). Couples global odd-7-cycle holonomy parity (`M2`) to an exact Fourier–physical uncertainty inequality separating `c = \vartheta` from `p^*`. | Test directly at $d=4,5$ against `M1`'s `p^*` spectrum vs `S4/S5`: if the inequality cannot score strictly worse on $c=\vartheta$ than $M=\alpha_4\le 112$, kill immediately. |
| **E3** | **Aperiodic Quasicrystals: Rauzy Tile $\mathcal{R}_7$ & $\mathbb{R}^{2d}$ Cut-and-Project Discrepancy** | `UB-1`/`LB` | Unlike $C_5$'s rank-1 window, cubic Pisot conjugate $r_2 = 2.24698 > 1$ (`M3`: $10^{119.5}$ at $d=340$) embeds $\mathbb{Z}_7^d$ into two coupled internal $\mathbb{R}^{2d}$ spaces (`+2` vs `+3`). Proves discrete point packing loses volume density relative to smooth $\vartheta$ tileability. | Must give zero discrepancy loss on $C_5$ Fibonacci tilings and NOT rely on single-lattice Parseval (`Wall 10`). |
| **E4** | **Non-Linear Hypergraph Containers / CSW Contextuality Monotone (`[GAP-UB2]`)** | `UB-2` | Lives strictly in the `STAB^\circ \setminus TH` corner (`M4`: `1.10589` on $C_7$, `1.05496` on $C_7^c$), using non-linear entropy / Bukh–Cox VC / quantum-classical contextuality bounds (`M5` analogy) rather than cones or tensor rank (`Walls 15, 19`). | **Instant `W32.3` Guillotine:** Check $\Phi(C_5)=\sqrt{5}$, $\Phi(C_7) < 3.31767$, $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$, AND $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ on $C_7 \boxtimes C_7^c$ (`mu_TH` Kronecker corner check `M4`). |
| **E5** | **Algebraic Coding (`Prime d >= 7`) & High-Catalysis `H_705` Realizations** | `LB` | Uses bit-sliced balanced ternary `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ + algebraic non-lattice codes at prime $d \in \{7,11,13\}$ (avoiding $d=6=2\cdot 3$, `Wall 13`) OR boosts `N/H/V` catalytic retention inside `H_705` beyond `W26`'s `3.25884` vs `S3b`'s `3.258827` (`M3`). | Exact edge-freeness verification hitting $d=7 > 3,686$, $d=8 > 12,127$, or `BPZ` effective rate `> 3.258840066218353`. |

---

## References (Verified Workspace Sources)
- Campaign Synthesis: [`FINAL_REPORT.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/FINAL_REPORT.md)
- Track Syntheses: [`redteam_r1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_r1.md), [`redteam_ub1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_ub1.md), [`redteam_ub2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_ub2.md), [`redteam_lb.md`](file:///home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_lb.md)
- Metadata Probes & Raw Outputs: [`m1_idempotence_scaling.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m1_idempotence_scaling.json), [`m2_holonomy_and_blocking.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json), [`m3_ultrahigh_d_scaling.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m3_ultrahigh_d_scaling.json), [`m4_dual_corner_geometry.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m4_dual_corner_geometry.json), [`m5_w33_audit.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m5_w33_audit.json)
- Compact Living Theory Brain & Registries: [`CORE_THEORY_MAP.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md), [`DEAD_ENDS_REGISTRY.md`](file:///home/callard/shannon/DEAD_ENDS_REGISTRY.md), [`HANDOFF.md`](file:///home/callard/shannon/HANDOFF.md), [`BREAKTHROUGHS.md`](file:///home/callard/shannon/BREAKTHROUGHS.md)
