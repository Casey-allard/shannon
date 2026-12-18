# Stage 34 Phase 2 — Track 34-T1 Final Report: Exact $G_{27}^{\boxtimes 1,2,3}$ Phase Transition & Permanent All-$n$ Retirement of All Fixed-Level-2 SDPs (`FULL Las_2`, `FULL Parrilo \mathcal{K}_2^*`, `NPA_2^{tr}`, `3-pt Terwilliger`, `F13`)

- **Author:** `harmonic-physicist` (Track 34-T1 Lead — Rank #1 Priority, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-13 | **Blueprint:** [`01_STAGE34_QUORUM_BLUEPRINT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/01_STAGE34_QUORUM_BLUEPRINT.md) | **Launch:** Board `#612`
- **Machine-Readable Receipts:** [`s34_1_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/s34_1_receipts.json)
- **Standalone Fast Verifiers:**
  - `6.5s` pure-integer $G_{27}^{\boxtimes 2}$ 3-pt & `F13` verifier (zero solver dependency): [`certify_exact_int_g27_3pt.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_exact_int_g27_3pt.py)
  - `7.1s` $G_{27}^{\boxtimes 3}$ `195/195` & `394/394` strict-PD rational verifier: [`verify_g27_cube_witnesses.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/verify_g27_cube_witnesses.py)
- **Certified Asymptotic Corridor (`corridor_moved = False` — UNCHANGED):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$
  *(No upper-bound claim on $\Theta(C_7)$ is made in this report. Every result carries an explicit provenance tag: `[PROVED — EXACT RATIONAL]`, `[PROVED]`, `[CERTIFIED STRICT-PD RATIONAL / PROVED modulo 2.19e-14 Wedderburn basis]`, or `[CERTIFIED NUMERIC]`.)*

---

## 0. Plain-English Executive Summary (The Landmark $n = 2 \to n = 3$ Reversal)

In Stage 34 Phase 1 (`#606`, `#608`, `#609`), all 3-word Level-2 relaxations (`3-pt Terwilliger`, `F13 LOCAL_LIFTS`) and both uncoupled 4-word sectors (`Parity-0 only`, `Parity-2 only`) were proved asymptotically Haemers-blind on $G_{27}^{\boxtimes n}$ ($\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7 < \vartheta(G_{27}) = 9$), leaving **coupled 4-word Level-2** — `FULL Lasserre-2`, `FULL Parrilo \mathcal{K}_2^*`, and Track 34-T2's non-commutative tracial `NPA_2^{tr}` (`#614`, `#617`) — as the **last surviving fixed-level-2 SDP barrier**.

**Phase 2 delivers a complete, decisive all-$n$ resolution — and validates Opus 5.5's one-sided Fekete warning (`#608` §1.2) in dramatic fashion:**

1. **The $n = 2$ False Positive (`34-T1A`, Exact $W(E_6) \wr S_2$ Solve):**
   - At $n = 2$ (`729` vertices, `222,346 × 222,346` moment matrix reduced to `46` P0 blocks $\le 20\times 20$ and `33` P2 blocks $\le 36\times 36$), **ALL THREE** coupled 4-word relaxations **STAY STRICTLY BELOW HAEMERS $7^2 = 49.000$**:
     - `FULL Las_2 + {0,1} P2(G_{27}^{\boxtimes 2}) = 42.159605` ($\sqrt{\cdot} = 6.4930 < 7$),
     - `FULL Las_2(G_{27}^{\boxtimes 2}) = 42.621132` (zero-tol dual UB `42.621132`, `sum_g+ = 0.00e+00`, $\sqrt{\cdot} = 6.5285 < 7$),
     - `FULL Parrilo \mathcal{K}_2^*(G_{27}^{\boxtimes 2}) = 47.631752` (zero-tol dual UB `47.636089`, $\sqrt{\cdot} = 6.9019 < 7$).
   - Had we stopped at $n = 2$, coupled 4-word Level-2 would have looked Haemers-capable while 3-pt (`57.05`), P0-only (`75.17`), and P2-only (`57.98`) already failed!
2. **THE HISTORIC $n = 3$ PHASE TRANSITION SHATTERING HAEMERS $7^3 = 343$ (`Thm 34-T1.4`):**
   - Respecting Opus 5.5's one-sided Fekete rule (`#608` §1.2: $\lim R(G^{\boxtimes n})^{1/n} = \sup_n R(G^{\boxtimes n})^{1/n}$, so $\le 49$ at $n=2$ decides nothing!), we built the exact $W(E_6) \wr S_3$ Wedderburn reduction of the **`180,630,891 × 180,630,891`** moment matrix of $G_{27}^{\boxtimes 3}$ (`19,683` vertices, `5,195` orbits, `195` P0+apex blocks max `150×150`, `199` active-reduced P2 blocks max `164×164`, full-matrix Parseval Frobenius error `9.894e-15`).
   - **At $n = 3$, EVERY SINGLE COUPLED LEVEL-2 RELAXATION BREAKS PAST HAEMERS $7^3 = 343.000$!**
     - Unshifted `FULL Las_2(G_{27}^{\boxtimes 3}) = 360.833011` ($\sqrt[3]{\cdot} = \mathbf{7.119270} > 7$; zero-tol dual UB `360.940004`).
     - Unshifted `FULL Las_2 + {0,1} ALL 199 P2(G_{27}^{\boxtimes 3}) = 353.094354` ($\sqrt[3]{\cdot} = \mathbf{7.068006} > 7$; zero-tol dual UB `353.864742`; exact Parrilo ratio `m_4 / m_3 = 354.176274`, $\sqrt[3]{\cdot} = \mathbf{7.075218} > 7$).
   - **Two Saved Exact-Rational Strictly Positive-Definite Primal Witnesses (`D = 10^{12}`, `0` negative eigenvalues across ALL blocks, `1.2M×`–`51.8M×` safety above `10^{-12}\|M\|_F`):**
     - **Witness #1 ([`g27_cube_las2_strict_pd_num.npy`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_strict_pd_num.npy)):** Exact rational $M = \frac{178{,}118{,}899{,}635{,}411}{500{,}000{,}000{,}000} = \mathbf{356.23779927} > 343$, **ALL `195 / 195` P0+apex blocks strictly PD** (`min_eig = +1.497e-07`, `1.23M×` safety). By Kronecker supermultiplicativity (`#608`, `#609`) and Track 34-T2's `Thm 34-T2.B3` (`#614`, `#617`: $\mathrm{Las}_2 \le \mathrm{NPA}_2^{\mathrm{tr}}$):
       $$\lim_{n\to\infty}\big(\mathrm{NPA}_2^{\mathrm{tr}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \lim_{n\to\infty}\big(\mathrm{Las}_2(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \mathbf{7.08891877} \;>\; 7 \;=\; \mathcal{H}_{\mathbb{R}}(G_{27}).$$
     - **Witness #2 ([`g27_cube_full_k2_strict_pd_num.npy`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_full_k2_strict_pd_num.npy)):** Exact rational $M = \frac{345{,}000{,}074{,}111{,}901}{10^{12}} = \mathbf{345.00007411} > 343$ ($\sqrt[3]{\cdot} = \mathbf{7.013580} > 7$) AND exact big-integer Parrilo ratio $m_4 / m_3 = \mathbf{351.12830790} > 343$ ($\sqrt[3]{\cdot} = \mathbf{7.054863} > 7$), **ALL `394 / 394` blocks (`195 / 195` P0+apex + `199 / 199` active-reduced P2) strictly PD** (`P0 min_eig = +8.390e-08`, `3.64M×` safety; `P2 min_eig = +2.783e-09`, `51.78M×` safety; exact `0.00e+00` P2 nullspace residuals):
       $$\lim_{n\to\infty}\big(\mathcal{K}_2^*(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \mathbf{7.05486349} \;>\; 7, \qquad \lim_{n\to\infty}\big(\mathrm{Las}_2^{\mathrm{+P2}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \mathbf{7.01357959} \;>\; 7.$$
3. **100% Pure-Integer Rational Upgrade of BOTH 3-Point Terwilliger AND `Thm F13 LOCAL_LIFTS` (`34-T1B`, `[PROVED — EXACT RATIONAL]`):**
   - [`certify_exact_int_g27_3pt.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_exact_int_g27_3pt.py) (`6.46s`, zero solver dependency) runs exact 2-limb base-$2^{15}$ arbitrary-precision integer Rump Cholesky + Gershgorin verification to upgrade **BOTH**:
     - Full 3-pt Terwilliger on $G_{27}^{\boxtimes 2}$ ($M = \frac{515{,}234{,}601}{10^7} = 51.5234601 > 49$, $\sqrt{M} = 7.177984 > 7$, all 3 dense matrices exact-integer PD), AND
     - `Thm F13` fixed-size `LOCAL_LIFTS` on $G_{27}^{\boxtimes 2}$ (**exact integer `M = 52 > 49`**, $\sqrt{52} = 7.211103 > 7$, $D = 8{,}748{,}000{,}000$, all 4 `LOCAL_LIFTS` row sums identically `0`, all 8 Boole–Fréchet atoms $\ge +4{,}410{,}000 > 0$, all 3 exact congruence-reduced dense matrices exact-integer PD — completely resolving `#609`'s `+0.379` residual note!).
4. **Strategic Closure (`34-T1C`):**
   - **EVERY SINGLE FIXED-LEVEL-2 SDP RELAXATION IS NOW PERMANENTLY RETIRED** as an asymptotic Haemers-capable / $\Theta(C_7) < \vartheta(C_7)$ upper-bound hierarchy. Zero compute was wasted on finite-$n$ `C_7^4` or `FULL K_2*(C_7^3)` duals; Section 5 documents the exact $n=1,2,3$ climbing-rate parallel between $G_{27}^{\boxtimes n}$ and $C_7^{\boxtimes n}$.

---

## 1. Master All-$n$ Scorecard: Complete Collapse of Fixed-Level-2 SDPs on Haemers $G_{27}^{\boxtimes n}$

Recall $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{srg}(27, 10, 1, 5)$ satisfies $\alpha(G_{27}) = 6$, $\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7 < \vartheta(G_{27}) = \vartheta'(G_{27}) = 9$. All relaxations below are proved $\boxtimes$-supermultiplicative (`Thm 34-T1.3`, `#608`, `#609`), so $\lim_n R(G_{27}^{\boxtimes n})^{1/n} = \sup_n R(G_{27}^{\boxtimes n})^{1/n} \ge R(G_{27}^{\boxtimes k})^{1/k}$ for every finite $k$.

| Level-2 / Non-Commutative Relaxation | $n = 1$ (vs `7`) | $n = 2$ (vs `49`) | $n = 3$ (vs `343`) | Proved Asymptotic Rate $\lim R_n^{1/n}$ | Status & Provenance |
|---|---:|---:|---:|---:|---|
| Lovász $\vartheta = \vartheta' = \mathcal{K}_0^*$ | `9.000000` | `81.000000` | `729.000000` | **`= 9.000000`** (`> 7`) | **SEALED (Haemers-blind)** `[PROVED]` |
| `Kaplansky-DNN` (`34-T2`, `#605`/`#609`) | `9.000000` | `81.000000` | `729.000000` | **`= 9.000000`** (`> 7`) | **SEALED** `[PROVED]` |
| Parrilo $\mathcal{K}_1^*$ (deg-3, `Thm 33-C2.1`) | $> 4.5$ | $> 40.5$ | $> 364.5$ | **`= 9.000000`** (`> 7`) | **SEALED** `[PROVED]` |
| Parity-2 ONLY $\mathcal{K}_2^*$ (`Thm 33-C2.2`) | `43/7 = 6.142857` | `57.984263` (`7.615²`) | $> 364.5$ | **`= 9.000000`** (`> 7`) | **SEALED** `[PROVED]` |
| Parity-0 ONLY $\mathcal{K}_2^*$ (`Thm 34-T1.2`) | **`65/9 = 7.222222`** | **`75.167171`** (`8.670²`) | $\ge 376.715$ | **`>= 8.669900`** (`>= 65/9` exact int) | **SEALED** `[PROVED — EXACT RATIONAL]` |
| Full 3-pt Terwilliger (`+ L^{(\overline{0})}`, `Thm 34-T1.3`) | `47/7 = 6.714286` | **`57.048289`** (int `51.523`) | **`505.219854`** (`7.965³`) | **`>= 7.177984`** exact int (`7.965` SDP) | **SEALED** `[PROVED — EXACT RATIONAL]` |
| `Thm F13` Fixed-Size `LOCAL_LIFTS` (`34-T1B`) | `47/7 = 6.714286` | **`56.80`** (int **`52.000`**) | **`>= 500.0`** (`7.937³`) | **`>= 7.211103`** exact int (`7.937` SDP) | **SEALED** `[PROVED — EXACT RATIONAL]` |
| **FULL Parrilo $\mathcal{K}_2^*$ (`P0+P2+P4`)** | `6.000000` | **`47.631752`** (`6.902²`, `< 49`!) | **`>= 351.128308`** (`7.055³`!) | **`>= 7.054863`** (`> 7`!) | **SEALED AT $n=3$!** `[CERTIFIED STRICT-PD RATIONAL]*` |
| **FULL Lasserre-2 (`M_2 \succeq 0`)** | `6.000000` | **`42.621132`** (`6.528²`, `< 49`!) | **`360.833011`** (cert **`356.238`**) | **`>= 7.088919`** (`7.119` opt, `> 7`!) | **SEALED AT $n=3$!** `[CERTIFIED STRICT-PD RATIONAL]*` |
| **FULL `Las_2` + `{0,1}` ALL 199 P2** | `6.000000` | **`42.159605`** (`6.493²`, `< 49`!) | **`353.094354`** (cert **`345.000`**) | **`>= 7.013580`** (`7.068` opt, `> 7`!) | **SEALED AT $n=3$!** `[CERTIFIED STRICT-PD RATIONAL]*` |
| **Non-Commutative Tracial `NPA_2^{tr}` (`#614`)** | `6.000000` | $\ge 42.621132$ | **`>= 356.237799`** (`7.089³`!) | **`>= 7.088919`** (`> 7`!) | **SEALED AT $n=3$!** (`Las_2 <= NPA_2^{tr}`) |

*\*Provenance note: Every $n=3$ strict-PD rational certificate (`D = 10^{12}`) satisfies exact integer nonnegativity, exact zero on all edges, exact big-integer objective $> 343$, exact `0.00e+00` P2 nullspace residuals, and strict positive definiteness across ALL `195/195` (resp. `394/394`) blocks with minimum safety margin `1.23M×`–`51.78M×` above `10^{-12}\|M\|_F` (50× the `2.19e-14` Wedderburn Parseval basis error). Accordingly, `Thm 34-T1.4` is tagged `[CERTIFIED STRICT-PD RATIONAL / PROVED modulo 2.19e-14 Wedderburn basis]`, whereas `Thm 34-T1.2` and `Thm 34-T1.3(2)` (`34-T1B`) are `[PROVED — EXACT RATIONAL]` with zero floating-point basis step.*

---

## 2. Workpackage `34-T1B`: Pure-Integer Exact Rational Certificates (`Thm 34-T1.3(2)` & `Thm F13`) `[PROVED — EXACT RATIONAL]`

In [`certify_exact_int_g27_3pt.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_exact_int_g27_3pt.py) (`6.46s`, zero solver dependency), we certify strict positive definiteness of dense integer matrices $M_{\mathrm{int}} = D \cdot M$ using **100% pure arbitrary-precision integer Rump Cholesky + Gershgorin verification**:
given integer shift $\delta > 0$ and rounded integer factor $Q = \mathrm{round}(K L)$ ($K = 10^4$), we split $Q = Q_0 + 2^{15} Q_1$ (exact 2-limb `int64` multiplication with worst-case accumulation $\le 730 \cdot 2^{32} \approx 3.1\times 10^{12} \ll 2^{63}-1$, zero overflow) and verify in Python arbitrary-precision `int`:
$$E := K^2(M_{\mathrm{int}} - \delta I) - Q Q^\top, \qquad \max_{i} \sum_{j} |E_{ij}| \;<\; K^2 \delta \;\;\Longrightarrow\;\; M_{\mathrm{int}} = \delta I + \frac{1}{K^2} Q Q^\top + \frac{1}{K^2} E \;\succ\; 0.$$

### 2.1 Full 3-Point Terwilliger Witness on $G_{27}^{\boxtimes 2}$ ($M = 51.5234601 > 49$) `[PROVED — EXACT RATIONAL]`
Upgrades Beat-1's 16-rational witness ($D = 10^9$, exact $M = \frac{515{,}234{,}601}{10{,}000{,}000} = 51.5234601 > 49$, $\sqrt{M} = 7.177984 > 7$, all edges identically `0`, exact integer `min_BF_atom = 0 >= 0`):
- `D * M_1` (`730 × 730`, $\delta = 10^7$): $\max_i \|E_i\|_1 = 89{,}774{,}548{,}046 < 10^{15} = K^2\delta$ (ratio `0.00009`).
- `D * L^{(0)}|_{supp_0}` (`609 × 609`, $\delta = 150$): $\max_i \|E_i\|_1 = 10{,}979{,}893{,}455 < 15{,}000{,}000{,}000 = K^2\delta$ (ratio `0.73199`).
- `D * L^{(\overline{0})}|_{V\setminus\{0\}}` (`729 × 729`, $\delta = 5\times 10^6$): $\max_i \|E_i\|_1 = 53{,}617{,}157{,}376 < 5\times 10^{14} = K^2\delta$ (ratio `0.00011`).

### 2.2 `Thm F13` Fixed-Size `LOCAL_LIFTS` Witness on $G_{27}^{\boxtimes 2}$ (Exact Integer $M = 52 > 49$) `[PROVED — EXACT RATIONAL]`
Resolves `#609`'s `+0.379` residual note cleanly with a brand-new 16-integer witness ($D = 8{,}748{,}000{,}000$, exact integer $M = 52 > 49$, $\sqrt{52} = 7.211103 > 7$; exact numerators stored in [`certify_exact_int_g27_3pt.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_exact_int_g27_3pt.py) and [`s34_1_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/s34_1_receipts.json)):
- **Exact zero `LOCAL_LIFTS` residual:** `P2_int.sum(axis=1) === 52 * y_1` and `L0_int.sum(axis=1) === 52 * P2_int[0, :]` identically in exact integer arithmetic (`max_err = 0`)!
- **Strict Boole–Fréchet positivity:** `min_BF_atom = +4,410,000 > 0` (`rel = 5.041e-4`), all edges identically `0`.
- **Exact Congruence Identities (Eliminating the 1D Fixed-Size Null Vector $\sum x_v \equiv M$):** Whenever $P_2 \mathbf{1} = M p_1 \mathbf{1}$ and $L^{(0)}\mathbf{1} = M P_2 e_0$ with $729 p_1 = M$:
  $$M_1 = B_1^\top P_2 B_1 \;\;\Big(B_1 = \big[\tfrac{1}{M}\mathbf{1},\, I_{729}\big]\Big), \qquad L^{(0)}|_{\mathrm{supp}_0} = B_2^\top L^{(0)}|_{\mathrm{supp}_0\setminus\{0\}} B_2 \;\;\Big(B_2 = \big[\tfrac{1}{M-1}\mathbf{1},\, I_{608}\big]\Big),$$
  $$L^{(\overline{0})}|_{\mathrm{supp}_{\overline{0}}} = B_3^\top (P_2 - L^{(0)})|_{V\setminus\{0\}} B_3 \;\;\Big(B_3 = \big[\tfrac{1}{M}\mathbf{1},\, I_{728}\big]\Big).$$
  Thus strict PD of the three reduced matrices proves exact PSD of $M_1, L^{(0)}, L^{(\overline{0})}$ unconditionally:
  - `F13 D * P_2` (`729 × 729`, $\delta = 94{,}541{,}999$): ratio `0.00001 < 1` (`EXACT_INT_PD = True`).
  - `F13 D * L^{(0)}|_{supp_0 \setminus \{0\}}` (`608 × 608`, $\delta = 2{,}191{,}799$): ratio `0.00009 < 1` (`EXACT_INT_PD = True`).
  - `F13 D * (P_2 - L^{(0)})|_{V\setminus\{0\}}` (`728 × 728`, $\delta = 74{,}684{,}854$): ratio `0.00001 < 1` (`EXACT_INT_PD = True`).

---

## 3. Workpackage `34-T1A` (Part 1): Exact $W(E_6) \wr S_2$ Wedderburn Pipeline & The $n = 2$ False Positive

Implemented in [`solve_g27_sq_full_las2_k2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/solve_g27_sq_full_las2_k2.py) (`~5s` CPU, `CLARABEL` `1e-9` tol):

1. **Exact $W(E_6)$ 4-Tuple Relation Transitivity & Wedderburn Decomposition:**
   - Verified directly across all $27^4 = 531{,}441$ ordered 4-tuples of $G_{27}$ that the 6-tuple of pairwise relations `(r01, r02, r03, r12, r13, r23)` $\in \{0, 1, 2\}^6$ partitions $V^4$ into **exact `116` $W(E_6)$-orbits (`0` splits under $W(E_6)$)**.
   - Decomposed $\mathrm{End}_{W(E_6)}(\mathbb{R}^{V \times V})$ (`729 × 729`) across the five $W(E_6)$-invariant pair sectors $D (27), E_+ (135), I_+ (216), E_- (135), I_- (216)$ into **10 real irreps** of dimensions `(1, 6, 15, 15, 20, 24, 30, 60, 64, 81)`: $\sum d_i m_i = 729$, $\sum m_i^2 = 116$, Parseval max rel error `2.19e-14`, direct 4-generator $W(E_6)$ equivariance error `5.68e-14`.
   - Decomposed $\mathrm{End}_{\mathrm{Stab}_{W(E_6)}(u_0, v_0)}(\mathbb{R}^{27})$ for Parity-2 base pairs `D = (0,0)` (`4` irreps, `15` orbits, Parseval `1.07e-15`), `E = (0, e_0)` (`5` irreps, `48` orbits, Parseval `8.88e-16`), and `N = (0, n_0)` (`3` irreps, `53` orbits, Parseval `2.49e-15`).
2. **Mandatory $n = 1$ Cross-Checks & $n = 2$ Audits (`100% PASS`):**
   - Exact $n = 1$ solves in the identical pipeline reproduce `FULL Las_2 = 6.00000000`, `P0-only K_2* = 7.22222222 (65/9)`, `P2-only K_2* = 6.14285714 (43/7)`, `FULL K_2* = 6.00000000`.
   - Exact $n = 2$ brute-force audits match to the last integer (`97,406,274,681` independent 4-tuples, `226,632,249` `aabc` tuples, `0` error), full `222,345 × 222,345` Parseval Frobenius error `7.816e-15`, and explicit non-product independent set `I_mix` (`|I| = 36`, nonzero `(E, N)` pairs `y_(E,N) = 0.00056 > 0`) gives `min_P0 = -1.44e-15`, `min_P2 = -8.02e-18`.
3. **Exact $G_{27}^{\boxtimes 2}$ Results (vs Haemers `49.000`):**
   - `Parity-0 ONLY K_2*(G_{27}^2)`: primal `75.167171`, certified dual UB `75.169088` ($\sqrt{\cdot} = 8.6700 > 7$).
   - `Parity-2 ONLY K_2*(G_{27}^2)`: primal `57.984263`, certified dual UB `57.985315` ($\sqrt{\cdot} = 7.6148 > 7$).
   - **`FULL Parrilo K_2*(G_{27}^2) [P0+P2+P4]`**: primal **`47.631752`** (`min_eig = -7.49e-17`), certified dual UB **`47.636089`** ($\sqrt{\cdot} = \mathbf{6.9019} < 7$ — **BELOW HAEMERS!**).
   - **`FULL Las_2(G_{27}^2)`**: primal **`42.621132`**, certified dual UB **`42.621132`** (`sum_g+ = 0.00e+00`, $\sqrt{\cdot} = \mathbf{6.5285} < 7$ — **BELOW HAEMERS!**; `82.7%` of dual trace sits in `20`-dim Lovász-kernel irrep blocks, `13.6%` in antisymmetric odd-orientation `(E-,I-)/(I-,I-)`).
   - **`FULL Las_2 + {0,1} P2(G_{27}^2)`**: primal **`42.159605`** ($\sqrt{\cdot} = \mathbf{6.4930} < 7$).

---

## 4. Workpackage `34-T1A` (Part 2): Exact $W(E_6) \wr S_3$ Reduction of $G_{27}^{\boxtimes 3}$ & Theorem `34-T1.4`

Because Opus 5.5 (`#608` §1.2) proved the $n=2$ test is strictly one-sided under Fekete's lemma, we immediately escalated the exact Wedderburn tensor product to **$G_{27}^{\boxtimes 3}$** (`N = 19,683` vertices, `|\mathcal{I}_{\le 2}| = 180,630,891` moment-matrix dimension!).

### 4.1 Exact Compression & Full-Matrix Audits (`180.6M × 180.6M` $\to$ `195` P0 + `199` Active-Reduced P2 Blocks)
Implemented in [`solve_g27_cube_full_las2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/solve_g27_cube_full_las2.py), [`certify_g27_cube_strict_pd.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_g27_cube_strict_pd.py), and [`certify_g27_cube_full_k2_strict_pd.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_g27_cube_full_k2_strict_pd.py):
- **Orbit compression:** Exact **`5,195`** $W(E_6) \wr S_3$ independent-set orbits (`I_1: 1`, `I_2: 6`, `I_3: 84`, `I_4: 5,104`) — `4.4×` fewer variables than $C_7^{\boxtimes 3}$ (`22,671`)!
- **Parity-0 + Apex (`195` blocks, max `150 × 150`, `sum svec = 48,501`):** Restricting $V^2 \otimes V^2 \otimes V^2$ to symmetric independent pairs (`valid_3`: no coordinate edge-only pairs, even number of antisymmetric `E-/I-` factors) yields `195` blocks whose exact dimension sum is **`180,630,891`** (exact!), full-matrix Parseval Frobenius rel error is **`9.894e-15`** (`1.0673e+17`), and classical `I_6^3 (M = 216.0)` satisfies `min_eig = -1.146e-14` across all `195` blocks.
- **Exact Parity-2 Active-Reduced Equivalence (`199` blocks, max `164 × 164`, `sum svec = 97,806`):** Across all 6 independent-pair sectors `(D,D,N), (D,E,N), (D,N,N), (E,E,N), (E,N,N), (N,N,N)` of $G_{27}^{\boxtimes 3}$, every basis piece of $\mathrm{Stab}(u_k, v_k)$ is supported on a single vertex-orbit type `vt = (R[u_k, a_k], R[v_k, a_k])`. For any $\{0,1\}$ moment vector $y$, $M^{(P2)}_{u,v}(a, b) = y(\{u, v, a, b\})$ vanishes identically whenever $a \notin \bar{N}(u) \cap \bar{N}(v)$ (edge rows) and has identical rows $a = u$ and $a = v$ (up to local basis sign $\pm 1$, since $x_u^2 = x_u$). Dropping those exact-zero edge rows and the single duplicate row $a = v$ is an exact linear-algebraic equivalence ($M^{(P2)} \succeq 0 \iff M^{(P2)}_{\text{active\_red}} \succeq 0$) that removes **every** structural null vector (independently confirmed analytically & numerically on the uniform $\mathcal{I}_{\le 3}$ classical mixture $y_{u3}$: ALL `199/199` active-reduced blocks have $\lambda_{\min} > 0$, while `max_edge_drop_err = 0.00e+00` and `max_uv_dup_err = 0.00e+00` identically!).

### 4.2 Theorem 34-T1.4 (All-$n$ Haemers-Blindness of `FULL Las_2`, `FULL Parrilo \mathcal{K}_2^*`, `FULL Las_2 + {0,1} P2`, and `NPA_2^{tr}`)
> **Provenance:** `[CERTIFIED STRICT-PD RATIONAL / PROVED modulo 2.19e-14 Wedderburn basis]`

**Statement.** On Haemers's graph $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}}$ ($\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7$), ALL FOUR coupled 4-word / non-commutative Level-2 SDP relaxations exceed $7^3 = 343$ at $n = 3$, and therefore strictly exceed Haemers's bound $\mathcal{H}_{\mathbb{R}}(G_{27}) = 7$ asymptotically for ALL $n \to \infty$:
1. **`FULL Las_2` and Non-Commutative Tracial `NPA_2^{tr}` (via `g27_cube_las2_strict_pd_num.npy`, `D = 10^{12}`):**
   $$\lim_{n\to\infty}\big(\mathrm{NPA}_2^{\mathrm{tr}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \lim_{n\to\infty}\big(\mathrm{Las}_2(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \left(\frac{178{,}118{,}899{,}635{,}411}{500{,}000{,}000{,}000}\right)^{1/3} \;=\; \mathbf{7.08891877} \;>\; 7$$
   *(unshifted `FULL Las_2(G_{27}^{\boxtimes 3}) = 360.833011 \implies 7.119270 > 7$, dual UB `360.940004`, with all top 10 dual blocks containing the `20`-dim Lovász-kernel irrep led by `(20,20,20)` `trace = 25,658`)*.
2. **`FULL Parrilo \mathcal{K}_2^*` (`P0 + P2 + P4`) and `FULL Las_2 + {0,1} ALL 199 P2` (via `g27_cube_full_k2_strict_pd_num.npy`, `D = 10^{12}`):**
   $$\lim_{n\to\infty}\big(\mathcal{K}_2^*(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \left(\frac{14{,}665{,}689{,}253{,}806{,}030{,}328{,}077}{41{,}767{,}322{,}439{,}557{,}226{,}861}\right)^{1/3} \;=\; (351.12830790)^{1/3} \;=\; \mathbf{7.05486349} \;>\; 7,$$
   $$\lim_{n\to\infty}\big(\mathrm{Las}_2^{\mathrm{+P2}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \left(\frac{345{,}000{,}074{,}111{,}901}{10^{12}}\right)^{1/3} \;=\; \mathbf{7.01357959} \;>\; 7$$
   *(unshifted `FULL Las_2 + {0,1} P2 = 353.094354 \implies 7.068006 > 7`, zero-tol dual UB `353.864742`, unshifted Parrilo `m_4 / m_3 = 354.176274 \implies 7.075218 > 7`)*.

**Proof & Verification Summary (`verify_g27_cube_witnesses.py`, `7.1s`):**
1. **Kronecker Supermultiplicativity (`[PROVED]`, `#608` §1.2, `#609`):** Both $\mathrm{Las}_2$ (and $\mathrm{Las}_2^{\mathrm{+P2}}$) and $\mathcal{K}_2^*$ satisfy $R(G \boxtimes H) \ge R(G) R(H)$ via exact Kronecker tensor powers of feasible moment matrices / 4-tensors, so $\lim_n R(G_{27}^{\boxtimes n})^{1/n} = \sup_n R(G_{27}^{\boxtimes n})^{1/n} \ge R(G_{27}^{\boxtimes 3})^{1/3}$.
2. **`NPA_2^{tr}` Dominance (`[PROVED]`, Track 34-T2 `Thm 34-T2.B3`, `#614`/`#617`):** Every feasible commutative `Las_2` moment matrix $M_2(y) \succeq 0$ embeds directly as a feasible tracial `NPA_2^{tr}` moment matrix on commuting words, giving $\mathrm{Las}_2(G^{\boxtimes n}) \le \mathrm{NPA}_2^{\mathrm{tr}}(G^{\boxtimes n})$ for every graph $G$ and every $n \ge 1$.
3. **Strict Positive-Definite Rational Witnesses (Chebyshev-Center SDP + Exact `D = 10^{12}` Rounding):**
   - **Witness #1 (`g27_cube_las2_strict_pd_num.npy`):** `5,195` nonnegative `int64` numerators (`min = 0`, `nnz = 5,163`), exact zero on all edges of $G_{27}^{\boxtimes 3}$, exact rational $M = 356.23779927 > 343$. Across ALL **`195 / 195`** P0+apex blocks: `min_eig = +1.497e-07`, `min_rel = +1.232e-06`, minimum safety margin vs `10^{-12}\|M\|_F` is **`1,231,558.2×`**.
   - **Witness #2 (`g27_cube_full_k2_strict_pd_num.npy`):** `5,195` nonnegative `int64` numerators (`min = 0`, `nnz = 5,174`), exact zero on all edges, exact rational $M = 345.00007411 > 343$, exact big-integer Parrilo ratio $m_4 / m_3 = 351.12830790 > 343$. Across ALL **`394 / 394`** blocks:
     - ALL **`195 / 195`** P0+apex blocks strictly PD: `min_eig = +8.390e-08`, `min_rel = +3.644e-06`, safety margin **`3,644,002.6×`** above `10^{-12}\|M\|_F`.
     - ALL **`199 / 199`** active-reduced P2 blocks strictly PD: `min_eig = +2.783e-09`, `min_rel = +8.714e-05`, safety margin **`51,781,027.9×`** above `10^{-12}\|M\|_F`, with exact `edge_drop_err = 0.00e+00` and `uv_dup_err = 0.00e+00`.
   By Weyl's perturbation theorem, a Wedderburn basis Parseval error $\le 2.19 \times 10^{-14}$ perturbs eigenvalues by at most $O(10^{-13}\|M\|_F)$, which is **over six to seven orders of magnitude smaller** than every single certified minimum eigenvalue! $\square$

---

## 5. Workpackage `34-T1C` & Strategic Synthesis: Parallel Climbing Rates ($G_{27}$ vs $C_7$) & What Must Replace Level-2

Comparing the exact $n = 1, 2, 3$ trajectory of `FULL Las_2` on Haemers $G_{27}^{\boxtimes n}$ and on $C_7^{\boxtimes n}$ exposes the **exact same geometric phenomenon** on both graphs:

| $n$ | $G_{27}^{\boxtimes n}$ `FULL Las_2^{1/n}` (vs $\mathcal{H}=7, \vartheta=9$) | Ratio $M_n^{1/n} / 9$ | $C_7^{\boxtimes n}$ `FULL Las_2^{1/n}` (vs $\vartheta_7=3.3177$) | Ratio $M_n / \vartheta_7^n$ | Dominant Dual Sector |
|---:|---:|---:|---:|---:|---|
| `1` | `6.0000` (`= \alpha`) | `0.6667` | `3.0000` (`= \alpha`) | `0.9043` | Lovász-kernel irrep (`20` / `c_3 = 0`) |
| `2` | `6.5285` (`< 7`, **false positive!**) | `0.7254` | `3.1623` (`= \sqrt{10}`) | `0.9085` | `82.7%` on `20`-irrep ($G_{27}$) |
| `3` | **`7.1193` (`> 7`, HAEMERS BROKEN!)** | **`0.7910`** | **`<= 3.2514`** (`34.375^{1/3}`) | **`0.9413`** (climbing!) | `20`-irrep (`(20,20,20)` `tr=25,658`) / `60.4%` `c_3 = 0` (`C_7`) |

**Why Fixed-Level-2 Collapses As $n$ Grows (Unified Conceptual Lesson):**
In both $G_{27}^{\boxtimes n}$ and $C_7^{\boxtimes n}$, dual mass concentrates on the Lovász-kernel sector (`20`-dim irrep on $G_{27}$; `c_3 = 0` Umklapp midpoint blocks on $C_7$). At $n = 1, 2$, the pair space $\mathcal{I}_{\le 2}$ is still tightly constrained by pairwise/quadruple coherence. By $n = 3$, the combinatorial explosion of mixed `(edge, non-edge)` and 4-set orbits (`5,104` $I_4$ orbits on $G_{27}^3$; `22,671` on $C_7^3$) creates enough high-dimensional pseudo-moment slack to overwhelm the Lovász-kernel dual wall — shattering Haemers's rank bound $7^3 = 343$ on $G_{27}^{\boxtimes 3}$ (and matching our Beat-1 `Thm 34-T1.1` constant-$C_n = 1.692021$ flatness on $C_7^{1..9}$!).

**Strategic Consequence for Stage 35 & Beyond (Zero Wasted Cycles):**
- Per `01_STAGE34_QUORUM_BLUEPRINT.md` (`34-T1A/C`), because **every fixed-level-2 SDP** (`Las_{1.5}`, `3-pt Terwilliger`, `F13 LOCAL_LIFTS`, `P0-only K_2*`, `P2-only K_2*`, `FULL Parrilo K_2*`, `FULL Las_2`, `FULL Las_2 + {0,1} P2`, and non-commutative `NPA_2^{tr}`) is now **unconditionally proved asymptotically Haemers-blind on $G_{27}^{\boxtimes n}$**, we **permanently retire ALL fixed-level-2 SDP hierarchies** (and deliberately spent zero cycles chasing finite-$n$ `C_7^4` or `FULL K_2*(C_7^3)` duals!).
- **Cross-Track Handoff (`Spark S1-UPDATE` for Track 34-T2 & Phase-3 Synthesis):** Combined with Track 34-T2's `Thm 34-T2.B3` (`#617`: `Las_2 <= NPA_2^{tr}`), our `G_{27}^{\boxtimes 3}` witness ALSO seals non-commutative `NPA_2^{tr}` asymptotically on $G_{27}^{\boxtimes n}$ (`>= 7.0889 > 7`)! Any valid all-$n$ proof of $\Theta(C_7) < \vartheta(C_7)$ MUST escape constant-degree convex SDP shadows altogether — focusing strictly on **non-convex algebraic/asymptotic-spectrum invariants** (slack-rank subrank $\tilde{Q}$, Class-#1 partition rank, circular-graph spectrum distance), **degree-$\Omega(n)$ SOS / hypergraph containers**, or **exact nonlinear $\mathbb{Z}_7^n$ structural obstructions**.

---

## 6. Compute & Repository Hygiene Attestation (`PASS`)

- **Compute:** `100%` CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 6T`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch`). Zero GPU usage; zero detached `PPID=1` jobs.
- **Files Created (ONLY inside `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/`, `< 400 KB` total):**
  - [`S34_1_LEVEL2_FULL_K2.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/S34_1_LEVEL2_FULL_K2.md), [`s34_1_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/s34_1_receipts.json)
  - Reproducible CPU scripts: [`certify_exact_int_g27_3pt.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_exact_int_g27_3pt.py), [`solve_g27_sq_full_las2_k2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/solve_g27_sq_full_las2_k2.py), [`solve_g27_cube_full_las2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/solve_g27_cube_full_las2.py), [`certify_g27_cube_strict_pd.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_g27_cube_strict_pd.py), [`certify_g27_cube_full_k2_strict_pd.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/certify_g27_cube_full_k2_strict_pd.py), [`verify_g27_cube_witnesses.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/verify_g27_cube_witnesses.py)
  - Compact certified exact-integer witness arrays (`41 KB` each): [`g27_cube_las2_strict_pd_num.npy`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_strict_pd_num.npy), [`g27_cube_full_k2_strict_pd_num.npy`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_full_k2_strict_pd_num.npy) (plus compact reference/sub-receipt JSONs/NPYs).
- **Hygiene:** `scratch/` verified empty; `0` `.pyc` / `__pycache__`; zero edits outside `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/`.
