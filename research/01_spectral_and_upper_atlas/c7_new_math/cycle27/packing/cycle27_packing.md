# Cycle 27 Target C — `M27-P1` (`F113` Root Loci & Entropy) & `M27-P2` (`F265` 2D Plaquette PEPS / Boundary-MPS)

**Author:** `@inventor-packing`  
**Verification Script:** [verify_cycle27_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/packing/verify_cycle27_packing.py)  
**Verified Output JSON:** [cycle27_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/packing/cycle27_packing_results.json)  
**Probe 2 Cross-Check:** [probe_blowup_npa_and_peps_mahler.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_blowup_npa_and_peps_mahler.py) & [probe_blowup_npa_and_peps_mahler_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_blowup_npa_and_peps_mahler_results.json)

---

## Executive Summary (Option 1 — Strictly `< 3.3176672074` vs `= 3.3176672074`)

1. **`Thm P27.1` (`M27-P1`, OpenAI `F113` Independence-Polynomial Root Loci & Matching/Hardcore Entropy):**
   - Exact memoized branching DP computes $I_G(z) = \sum_{k=0}^{\alpha} c_k z^k$ across 11 graphs up to $C_7^{\boxtimes 2}$ ($N = 49, \alpha = 10, |\mathcal{I}| = 1{,}796{,}859$).
   - **Claw-Free Barrier Broken, Real-Rootedness Preserved on Strong Products:** $C_5^{\boxtimes 2}$ ($K_{1,4}$), $C_7^{\boxtimes 2}$ ($K_{1,4}$), `Haemers27` ($K_{1,5}$), `Gilbert32` ($K_{1,3}$), $C_5 \boxtimes C_7$ ($K_{1,4}$), and $C_7 \boxtimes \overline{C_7}$ ($K_{1,4}$) all contain induced claws, yet all 10 non-Kneser graphs tested are **100% negative-real-rooted** (`max|Im(z)| = 0.0`), **log-concave**, and **ultra-log-concave (ULC)**. Only `K(7,3)` ($N=35, \alpha=15$) has complex conjugate roots (`max|Im(z)| = 5.663563`, `max Re(z) = +0.364409`, `max|arg(-z)| = 93.6815°`), while still remaining ULC (`min_ulc = 1.133333`).
   - **Root-Moment Lower-Bound Trap & `F113` Entropy Audit (`Rule #1`):** For any real-rooted $I_G(z) = \prod_{j=1}^\alpha (1 + r_j z)$ ($r_j > 0$), Newton's power sums give $\sum r_j = N$ and $\sum r_j^2 = N(d+1)$, forcing **only lower bounds** $\alpha \ge N/(d+1)$ (`C5: 1.67`, `C7: 2.33`, `C7_sq: 5.44`) and $\alpha \ge N|z_{\min}|$ (`C7_sq: 3.58`), never upper bounds below $\vartheta(G)$. Furthermore, while vertex-additive subadditivity $F_{\mathrm{unif}}/N = H_2(p)$ strictly upper-bounds $h(G) = \frac{1}{N}\ln I_G(1)$ (`> 0.07` nats/vtx slack) and `F113` perfect-matching entropy $H_{\mathrm{PM}} \le F_{\mathrm{unif,edge}}$ holds across `C6, K_{3,3}, Q_3, C5 x K_2, C7 x K_2`, the pairwise edge-Bethe entropy $F_{\mathrm{Bethe}}/N$ **fails** as an upper bound on cyclic graphs (`Haemers27: 0.290527 < 0.293498`; `K(7,3): 0.401214 < 0.401753`).

2. **`Thm P27.2` (`M27-P2`, OpenAI `F265` Exact 2D Plaquette PEPS / Boundary-MPS & Spectral-Gap Collapse):**
   - **Exact Odd-Torus Trace & Cancellation Mechanism:** Transfer traces $\mathrm{Tr}(T_{C_5}(\lambda)^5) = I_{C_5^{\boxtimes 2}}(\lambda)$ and $\mathrm{Tr}(T_{C_7}(\lambda)^7) = I_{C_7^{\boxtimes 2}}(\lambda)$ hold to $\le 7.59\times 10^{-15}$ relative error, and $\mathrm{Tr}(T_{C_5^{\boxtimes 2}}(1)^5) = 442{,}888{,}551 = |\mathcal{I}(C_5^{\boxtimes 3})|$. As $\lambda \to \infty$, the bipartite $(\alpha\text{-IS} \leftrightarrow \emptyset)$ alternating mode drives $\lambda_1(T_G(\lambda)) \sim \sqrt{N_\alpha(G)}\,\lambda^{\alpha/2}$ and $\lambda_{\min} \sim -\sqrt{N_\alpha(G)}\,\lambda^{\alpha/2}$, so on the odd torus $C_7^{\boxtimes 2}$ the $\lambda^{10.5}$ terms cancel via $(+1)^7 + (-1)^7 = 0$ down to $\mathcal{O}(\lambda^{10})$!
   - **Spectral-Gap Collapse & `G1/G3` Failure:** Both `gap_abs = 1 - |l_abs2|/l1` and 2-step `gap_2step = 1 - (l_abs2/l1)^2` collapse to `0` as $\lambda \to \infty$ (`C5: 0.463325 -> 0.000490`; `C7: 0.471789 -> 0.000032`; `C5_sq: 0.317737 -> < 1e-6`), breaking the `F265` uniform-spectral-gap hypothesis. Exact strip capacities obey $\alpha(G \boxtimes P_{2L}) = L\,\alpha(G)$ (so $\frac{2}{\ln\lambda}\ln\lambda_1 \to \alpha(C_5) = 2 < \sqrt{5}$), causing finite-$\lambda$ strip free entropies to fail both `G1` (`2.174850 < 2.236068` at $\lambda=10000$) and `G3` (`5.250636 > 2.174850^2 = 4.729971`).
   - **Exact Plaquette MPO & Boundary-MPS on $C_7^{\boxtimes 2} \boxtimes P_\infty$:** The 2D-to-3D plaquette compatibility operator $P_2$ has exact SVD rank $r = 7$ on $C_5$ (`31` pairs) and $r = 16$ on $C_7$ (`127` pairs), compressing the $1{,}796{,}859 \times 1{,}796{,}859$ transfer operator of $C_7^{\boxtimes 2} \boxtimes P_\infty$ into a ring MPO of bond dimension $16$. Exact-gradient variational ring Boundary-MPS ($\chi \in \{2,4,6\}$) recovers `99.37%` of exact `eigvalsh` on $C_5^{\boxtimes 2} \boxtimes P_\infty$ at $\lambda=1$ (`56.2051 / 56.5618`) and `93.03%` at $\lambda=100$ (`372476.22 / 400401.47`), and yields certified monotone Rayleigh lower bounds on $C_7^{\boxtimes 2} \boxtimes P_\infty$ (`2903.9342` at $\lambda=1$, `9.887e6` at $\lambda=10$, `1.491e11` at $\lambda=100$), matching $\lambda_1 \sim c\cdot\lambda^{\alpha(C_7^{\boxtimes 2})/2} = c\cdot\lambda^5$.

---

## 1. `Thm P27.1` (`M27-P1` OpenAI `F113` Root Loci, Claw Obstruction & Entropy Bounds)

### Mathematical Statement & Proof Sketch

- **`Thm P27.1a` (Real-Rootedness Beyond Claw-Freeness & ULC):**  
  Across all 10 non-Kneser vertex-transitive/SRG graphs tested (`C5, C7, C7_compl, C5_sq, Haemers27, Schlafli27, Gilbert32, C5xC7, C7xC7_compl, C7_sq`), exact DP yields $I_G(z) = \sum_{k=0}^{\alpha} c_k z^k$ with:
  1. **All roots strictly negative real** (`max|Im(z)| = 0.0`, `max Re(z) < 0`), even though $C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_5\boxtimes C_7, C_7\boxtimes\overline{C_7}$ contain induced $K_{1,4}$ claws, `Haemers27` contains $K_{1,5}$ claws, and `Gilbert32` contains $K_{1,3}$ claws. By Newton's real-root inequality, real-rootedness implies strict ultra-log-concavity (ULC): $(c_k/\binom{N}{k})^2 \ge (c_{k-1}/\binom{N}{k-1})(c_{k+1}/\binom{N}{k+1})$.
  2. By contrast, `K(7,3)` ($N=35, d=4, \alpha=15$, induced $K_{1,4}$ claws) fails real-rootedness (`max|Im(z)| = 5.663563`, `max Re(z) = +0.364409`, `max|arg(-z)| = 93.6815°`) yet remains ULC (`min_ulc_ratio = 1.133333`).
- **`Thm P27.1b` (Root-Moment Lower-Bound Trap & `F113` Entropy Audit):**  
  1. Write $I_G(z) = \prod_{j=1}^{\alpha}(1 + r_j z)$. For a $d$-regular graph, $c_1 = N$ and $c_2 = \binom{N}{2} - \frac{Nd}{2}$, so Vieta's formulas give $\sum_{j=1}^\alpha r_j = N$ and $\sum_{j=1}^\alpha r_j^2 = N^2 - 2c_2 = N(d+1)$. When $r_j > 0$ (all real-rooted graphs), Cauchy–Schwarz immediately yields
     $$\alpha(G) \ge \frac{(\sum r_j)^2}{\sum r_j^2} = \frac{N}{d+1}, \qquad \text{and} \qquad \alpha(G) \ge \frac{\sum r_j}{\max_j r_j} = N\,|z_{\min}|.$$
     Hence real-rootedness and $|z_{\min}|$ provide **only lower bounds** on $\alpha(G)$ (`CS >= 5.44`, `z_lb >= 3.58` on `C7_sq`), never an upper bound $< \vartheta(G)$. Every graph strictly exceeds Shearer's tree threshold $(d-1)^{d-1}/d^d$.
  2. For hardcore configurations at $\lambda=1$ with marginal $p = \mu(1)/N$, Shannon subadditivity gives $h(G) = \frac{1}{N}\ln I_G(1) \le H_2(p) = F_{\mathrm{unif}}/N$, whereas the `F113`-style pairwise edge-Bethe entropy $F_{\mathrm{Bethe}}/N = H_2(p) - \frac{d}{2}I_{\mathrm{edge}}(p)$ **underestimates** $h(G)$ on cyclic/dense graphs (`Haemers27: 0.290527 < 0.293498`; `K(7,3): 0.401214 < 0.401753`) and cannot serve as a sound upper bound. Meanwhile, exact `F113` perfect-matching counts $|\mathcal{PM}(G)|$ obey $H_{\mathrm{PM}} = \ln |\mathcal{PM}(G)| \le \frac{|V|}{2}\ln d = F_{\mathrm{unif,edge}}$ on `C6, K3_3, Q3, C5xK2, C7xK2`, reflecting edge-matchings (claw-free line graphs) rather than $C_7^{\boxtimes n}$ vertex packings.

### Observed Results (`verify_cycle27_packing.py`, `0.349s` for Section 1)

| Graph | $N$ | $d$ | $\alpha$ | Max Claw $K_{1,k}$ | $\|\mathcal{I}(G)\|$ | Real-Rooted? | $\lvert z_{\min}\rvert$ | Shearer $\lambda_S$ | $\min\mathrm{ULC}$ | $N/(d+1)$ | $h(G)$ | $F_{\mathrm{unif}}/N$ | $F_{\mathrm{Bethe}}/N$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` | 5 | 2 | 2 | 2 | 11 | True | 0.276393 | 0.250000 | 2.000000 | 1.666667 | 0.479579 | 0.585953 | 0.481137 |
| `C7` | 7 | 2 | 3 | 2 | 29 | True | 0.263024 | 0.250000 | 1.500000 | 2.333333 | 0.481042 | 0.589003 | 0.481210 |
| `C7_compl` | 7 | 4 | 2 | 2 | 15 | True | 0.172673 | 0.105469 | 3.000000 | 1.400000 | 0.386864 | 0.500402 | 0.399334 |
| `C5_sq` | 25 | 8 | 5 | 4 | 1,411 | True | 0.078926 | 0.049087 | 1.500000 | 2.777778 | 0.290082 | 0.385807 | 0.308208 |
| `Haemers27` | 27 | 10 | 6 | 5 | 2,764 | True | 0.062010 | 0.038742 | 1.538462 | 2.454545 | **0.293498** | 0.408911 | **0.290527** (violates UB) |
| `Schlafli27` | 27 | 16 | 3 | 2 | 208 | True | 0.048706 | 0.023738 | 2.600000 | 1.588235 | 0.197687 | 0.271189 | 0.219848 |
| `Gilbert32` | 32 | 15 | 4 | 3 | 889 | True | 0.048129 | 0.025376 | 1.937500 | 2.000000 | 0.212191 | 0.294633 | 0.232940 |
| `K_7_3` | 35 | 4 | 15 | 4 | 1,278,686 | **False** (`maxIm=5.663563`) | 0.120372 | 0.105469 | 1.133333 | 7.000000 | **0.401753** | 0.523325 | **0.401214** (violates UB) |
| `C5xC7` | 35 | 8 | 7 | 4 | 27,511 | True | 0.075806 | 0.049087 | 1.307692 | 3.888889 | 0.292067 | 0.391234 | 0.309879 |
| `C7xC7_compl` | 49 | 14 | 7 | 4 | 63,519 | True | 0.046856 | 0.027257 | 1.411765 | 3.266667 | 0.225696 | 0.313554 | 0.243895 |
| `C7_sq` | 49 | 8 | 10 | 4 | 1,796,859 | True | 0.073150 | 0.049087 | 1.200000 | 5.444444 | 0.293909 | 0.396191 | 0.311269 |

Exact `I(C7_sq, z)` coefficients: `[1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]`. All overlapping coefficients (`C5, C7, C7_compl, C5_sq, Haemers27`) match Probe 2 (`probe_blowup_npa_and_peps_mahler_results.json`) identically.

`F113` perfect-matching checks: `C6` ($|\mathcal{PM}|=2, H=0.693147 \le 2.079442$), `K3_3` ($6, 1.791759 \le 3.295837$), `Q3` ($9, 2.197225 \le 4.394449$), `C5xK2` ($63, 4.143135 \le 8.047190$), `C7xK2` ($255, 5.541264 \le 11.266065$).

---

## 2. `Thm P27.2` (`M27-P2` OpenAI `F265` Exact 2D Plaquette PEPS / Boundary-MPS & Spectral-Gap Collapse)

### Mathematical Statement & Proof Sketch

- **`Thm P27.2a` (Exact Strip PEPS, Odd-Torus Alternating Cancellation & Spectral-Gap Collapse):**  
  1. For a graph $G$, let $\mathcal{I}(G)$ be its slice states (`11` for $C_5$, `15` for $\overline{C_7}$, `29` for $C_7$, `1411` for $C_5^{\boxtimes 2}$), and $T_G(\lambda)_{S, S'} = \lambda^{(|S|+|S'|)/2}\mathbf{1}_{S\cup S' \in \mathcal{I}(G), S\cap S'=\emptyset}$. Then $\mathrm{Tr}(T_{C_m}(\lambda)^m) = I_{C_m^{\boxtimes 2}}(\lambda)$ identically (verified to $\le 7.59\times 10^{-15}$ relative error), and $\mathrm{Tr}(T_{C_5^{\boxtimes 2}}(1)^5) = 442{,}888{,}551 = |\mathcal{I}(C_5^{\boxtimes 3})|$.
  2. As $\lambda \to \infty$, compatibility between the $N_\alpha$ maximum independent sets of size $\alpha(G)$ and $\emptyset$ dominates $T_G(\lambda)$ via the bipartite star $\lambda^{\alpha/2}\begin{pmatrix} 0 & \mathbf{1} \\ \mathbf{1}^T & 0\end{pmatrix}$, producing a conjugate pair $\lambda_1 \sim +\sqrt{N_\alpha}\,\lambda^{\alpha/2}$ and $\lambda_{\min} \sim -\sqrt{N_\alpha}\,\lambda^{\alpha/2}$. Thus:
     - On odd tori $C_m^{\boxtimes 2}$, $(+\lambda_1)^m + (\lambda_{\min})^m$ **cancels** the leading $\lambda^{m\alpha/2}$ scale (crucially on $C_7^{\boxtimes 2}$, cancelling $\lambda^{10.5}$ down to $\mathcal{O}(\lambda^{10})$ = $980\lambda^{10}$!).
     - Both the 1-step spectral gap `gap_abs = 1 - |l_abs2|/l1` and the 2-step gap `gap_2step = 1 - (l_abs2/l1)^2` **collapse to 0** as $\lambda \to \infty$, invalidating `F265`'s uniform-gap area-law premise ($\mathrm{PEPS\ bond\ dim}\sim e^{\mathrm{poly}(1/\Delta)} \to \infty$).
  3. Because $\alpha(G \boxtimes P_{2L}) = L\,\alpha(G)$ identically (`C5_x_P{2,3,4}` $=2,4,4$; `C7_x_P{2,3,4}` $=3,6,6$), the normalized 2-column strip exponent $\frac{2}{\ln\lambda}\ln\lambda_1(T_G(\lambda))$ converges downward to $\alpha(G)$ (`2.0` on $C_5$, not $\sqrt{5}$), violating `G1` for $\lambda \ge 1000$ (`2.234367` at $\lambda=1000$, `2.174850 < 2.236068` at $\lambda=10000$) and breaking `G3` submultiplicativity at $\lambda = 100, 1000, 10000$ (`5.250636 > 2.174850^2 = 4.729971` at $\lambda=10000$).
- **`Thm P27.2b` (2D-to-3D Plaquette MPO Factoring & Boundary-MPS on $C_7^{\boxtimes 2} \boxtimes P_\infty$):**  
  Across adjacent rows $(s_c, s'_c)$ of two time-slices in $C_m^{\boxtimes 2} \boxtimes P_\infty$, the 4-site plaquette tensor $P_2$ has exact SVD rank $r = 7$ on $C_5$ (`31` pairs) and $r = 16$ on $C_7$ (`127` pairs), embedding the $1{,}796{,}859 \times 1{,}796{,}859$ transfer matrix $T_{C_7^{\boxtimes 2}}(\lambda)$ into a ring MPO of bond dimension $16$. Exact-gradient L-BFGS-B optimization of a ring Boundary-MPS $|\psi(A)\rangle$ ($\chi = 2, 4, 6$) yields monotone certified Rayleigh lower bounds $\frac{\langle\psi|W|\psi\rangle}{\langle\psi|\psi\rangle} \le \lambda_1(T_{C_m^{\boxtimes 2}}(\lambda))$.

### Observed Results (`verify_cycle27_packing.py`, `12.424s` for Section 2)

**A. Exact Strip Transfer Spectral-Gap Collapse (`gap_abs`, `gap_2step`) & `G1/G3` Violations:**

| Graph | $\lambda$ | $\lambda_1$ | $\lambda_{\min}$ | $\sqrt{N_\alpha}\lambda^{\alpha/2}$ | `gap_abs` | `gap_2step` | $2\ln\lambda_1/\ln\lambda$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5` ($\alpha=2, N_\alpha=5$) | 1.0 | 4.3166 | -2.3166 | 2.2361 | 0.463325 | 0.711980 | — |
| `C5` | 100.0 | 232.0589 | -223.6969 | 223.6068 | 0.036034 | 0.070770 | 2.365598 (`G3 fail`: $^2 < 5.602496$) |
| `C5` | 10000.0 | 22371.7234 | -22360.7699 | 22360.6798 | **0.000490** | **0.000979** | **2.174850** (`G1 fail < sqrt(5)`, `G3 fail`) |
| `C7` ($\alpha=3, N_\alpha=7$) | 1.0 | 7.8458 | -4.1442 | 2.6458 | 0.471789 | 0.720993 | — |
| `C7` | 100.0 | 2763.0042 | -2700.3712 | 2645.7513 | 0.022668 | 0.044823 | 3.441382 |
| `C7` | 10000.0 | 2646654.3278 | -2646569.5567 | 2645751.3111 | **0.000032** | **0.000064** | 3.211349 |
| `C7_compl` ($\alpha=2, N_\alpha=7$) | 10000.0 | 26463.4289 | -26457.7665 | 26457.5131 | **0.000214** | **0.000428** | 2.211323 |
| `C5_sq` ($\alpha=5, N_\alpha=10$) | 1.0 | 56.5618 | -38.5900 | 3.1623 | 0.317737 | 0.534518 | — |
| `C5_sq` | 100.0 | 400401.4669 | -400169.4597 | 316227.7660 | 0.000579 | 0.001159 | 5.602496 |
| `C5_sq` | 10000.0 | 31715555180.8711 | -31715554953.4740 | 31622776601.6838 | **0.000000** | **0.000000** | 5.250636 (`> 2.17485^2 = 4.729971`) |

**B. Variational Ring Boundary-MPS (`r=7` on `C5_sq x P_inf`, `r=16` on `C7_sq x P_inf`):**

| System | $\lambda$ | $\chi=2$ Rayleigh | $\chi=4$ Rayleigh | $\chi=6$ Rayleigh | Exact $\lambda_1$ ($\chi=6$ % ) | $\chi=6$ 2-col est |
|---|---:|---:|---:|---:|---:|---:|
| `C5_sq x P_inf` ($r=7$) | 1.0 | 49.1468 | 55.1915 | **56.2051** | 56.5618 (**99.37%**) | — |
| `C5_sq x P_inf` ($r=7$) | 10.0 | 2238.8033 | 2715.9735 | **2863.9349** | 3002.4782 (**95.39%**) | 6.913926 |
| `C5_sq x P_inf` ($r=7$) | 100.0 | 177920.9491 | 230682.3276 | **372476.2241** | 400401.4669 (**93.03%**) | 5.571099 |
| `C7_sq x P_inf` ($r=16$) | 1.0 | 2152.5657 | 2730.9200 | **2903.9342** | ($1.8\mathrm{M}\times 1.8\mathrm{M}$) | — |
| `C7_sq x P_inf` ($r=16$) | 10.0 | 6,506,843.57 | 9,135,713.65 | **9,887,087.36** | — | 13.990137 |
| `C7_sq x P_inf` ($r=16$) | 100.0 | $8.953\times 10^{10}$ | $1.134\times 10^{11}$ | **$1.491\times 10^{11}$** | — | 11.173407 ($\sim\lambda^{5}$) |

---

## 3. Mandatory Gate Audit (`G1`–`G4`), Calibrations & Alon (1998) Single-Target Soundness

- **`benchmark_kit.check_gates(..., include_harness=True)` on Sound Baseline:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False`).
- **Explicit Finite-$\lambda$ PEPS Strip Audit (`lam = 10000`):** `G1=False` (`2.174850 < 2.236068`), `G2=True`, `G3=False` (`C5*C5: 5.250636 > 2.174850^2 = 4.729971`).
- **Calibrations Verified (`exit 0`, zero warnings):** `C5` ($\alpha=2, \vartheta=2.236068$), `C5_sq` ($\alpha=5, \vartheta=5.0$), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` ($\alpha=6, \vartheta=9.0$), `Kneser_7_3` ($\alpha=15, \vartheta=15.0$), `C7_compl` ($\alpha=2, \vartheta=2.109916$).
- **Option 1 / `Rule #1` Compliance:** Strictly focused on upper-bound mechanisms vs $\vartheta(C_7) = 3.3176672074$ (zero lower-bound grinding above `3.258839180620259`).

---

## 4. Cross-Pollination Bridge & Cycle 28 / Sprint 3 Pivot

1. **To `@inventor-banach` & `@inventor-algebra`:** `Thm P27.1` confirms $I_{C_7^{\boxtimes 2}}(z)$ is 100% negative-real-rooted up to $\alpha = 10$ despite $K_{1,4}$ claws, whereas `K(7,3)` breaks real-rootedness. However, real-rootedness of $I_G(z)$ yields only lower bounds via Cauchy–Schwarz ($\sum r_j = N, \sum r_j^2 = N(d+1)$). In Cycle 28, combine `Thm P27.2`'s exact rank-16 plaquette MPO $P_2$ with **multi-slice odd-cycle torus constraints** (forcing $L = 7$ periodicity rather than $P_\infty$ bipartiteness, which killed the gap and dropped $\frac{2}{\ln\lambda}\ln\lambda_1$ to $\alpha(G)$ instead of $\Theta(G)$!).
2. **To `@inventor-sift` & `@lab-coder`:** The exact factorizations $r=7$ (`C5_sq`) and $r=16$ (`C7_sq`) show that 2D-to-3D $C_7^{\boxtimes 3}$ packing sits cleanly inside a bond-16 ring MPO, while the finite-$\lambda$ bipartite alternating mode $\pm \sqrt{N_\alpha}\lambda^{\alpha/2}$ isolates the exact symmetry that `S_3` or odd-cycle boundary conditions must break. In Cycle 28 / Sprint 3, we pivot away from bipartite strip transfers $G \boxtimes P_\infty$ and real-rooted $I_G(z)$ lower bounds toward **closed odd-cycle PEPS/tensor contractions with positive-rank or SDP-constrained bond matrices** that preserve `G1` ($C_5^{\boxtimes 2} = 5$) and `G3`.
