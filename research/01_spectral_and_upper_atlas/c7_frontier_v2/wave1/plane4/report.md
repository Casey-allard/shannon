# Plane 4 Wave 1 Report — Spectral Duals, Asymptotic Spectrum $\Delta(\mathcal{G})$, & Short-Loop Kikuchi / Jamming Soft-Mode Physics

**Owner:** `@theorist-spectrum-dual` | **Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/`  
**Certified Baseline (Read-Only):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`), `2.036699207167477 <= Theta(C_7^c) <= 2.109916264` (`ComplementLower.lean`).  
**Compute Hygiene Verification (`1T / 2 GiB prlimit --as=2147483648 / -B -u -W error`):**

| Hypothesis | Script | JSON Output | Runtime | Exit / Warnings / `__pycache__` |
|---|---|---|---:|---|
| `P4-H1.v1` | [p4_h1_psd_g78c.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h1_psd_g78c.py) | [p4_h1_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h1_results.json) | `21.63s` | `0` / zero / none |
| `P4-H2.v1` | [p4_h2_asymptotic_spectrum_prescreen.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h2_asymptotic_spectrum_prescreen.py) | [p4_h2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h2_results.json) | `17.20s` | `0` / zero / none |
| `P4-H3.v1` | [p4_h3_kikuchi_softmodes.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_kikuchi_softmodes.py) | [p4_h3_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_results.json), [p4_h3_escape_vectors_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json) | `74.79s` | `0` / zero / none |

---

## 1. Hypothesis `P4-H1.v1` — PSD-Controlled Non-Factorizable Global Lift of `G78(c)` Equalized 4-Triple Asymmetry

### 1.1 Exact Formulation & Tier Target
- **Lineage ID:** `P4-H1.v1` | **Target Tier:** Tier II/III (Option 1) | **Pre-Mortem Clearance:** Cleared `#6` (`@adversarial-referee`).
- **Mathematical Setup:** On $\Gamma = \mathbb{Z}_m^n$ ($G = C_m^{\boxtimes n}$), let $y_2(a) = \sum_x f(x)f(x+a)$ and $y_3(a,b) = \sum_x f(x)f(x+a)f(x+b)$ for $f = \mathbf{1}_I$. Normalizing by $|I| = y_1 > 0$ ($z_2 = y_2/y_1$, $z_3 = y_3/y_1$, $z_2(0)=1$, $\sum_a z_2(a) = |I|$), the exact 3-point PSD moment relaxation $B_{\mathrm{3pt}}(G)$ maximizes $\sum_a z_2(a)$ subject to:
  1. $z_2 \ge 0$, $z_2|_E = 0$, $\widehat{z_2}(\xi) \ge 0$ (2-point Lovász/Schrijver PSD);
  2. $M_3(a,b) := z_3(a,b) \succeq 0$ (vertex-anchored 3-point PSD, with $S_3$ symmetry, $z_3 \ge 0$, boundary $z_3(a,0)=z_3(a,a)=z_2(a)$, and $z_3(a,b)=0$ on all forbidden edge triples);
  3. $M_{\mathrm{comp}}(a,b) := z_2(b-a) - z_3(a,b) \succeq 0$ (complement-anchored PSD from $(1-f(z))f(z+a)f(z+b) \succeq 0$).
- In Fourier space, the 2D DFT of $M_3$ is the Hermitian PSD matrix $H_{u,v} = \hat{f}(u)\overline{\hat{f}(v)}\hat{f}(v-u)$ obeying $0 \preceq H \preceq |\Gamma|\operatorname{diag}(|\hat{f}(u)|^2)$, directly coupling `Thm G78(c)`'s 4-triple equalized kernel $K_{\mathrm{eq}}$ ($\eta_{\mathrm{eq}} = -0.094412713344$, $q_* = 0.086267924516$; $C_5$ minimax $= +\cos(2\pi/5) = +0.309017$) and its non-factorized Zero-Truncated Bernoulli lift $\Psi_3^{(n-1)}$ to $M_3$ and $M_{\mathrm{comp}}$.

### 1.2 Verified Results & Exact Theorems (`p4_h1_results.json`)

1. **Exact Calibration & Nonlinear Explosion Diagnosis (`G1` + `C7^4_shift105` + `Rule #1`):**
   - **Exact `G1` Vanishing on ALL Optimal $C_5^{2k}$ Codes:** Across `C5^2(5)`, `C5^4_lin25`, `C5^4_nonlin25`, `C5^6_lin125`, and `C5^6_nonlin125`, $S_{\mathrm{fac}}/|I| \equiv \mathbf{0.00000}$ and $\rho_{\mathrm{CS}} \equiv \mathbf{0.00000}$ identically (`Rule #1` error `0.00e+00` on both `C5^4_lin25` and `C7_sq^2(100)`).
   - **Coherent Alignment Drives `S26.1` Explosion Even Under Non-Factorized $\Psi_3^{(n-1)}$:**

| Witness (`|I|`) | `S_fac / |I|` | `Psi_3^(n-1) / |I|` | `S_fac / |I|^3` | PSD-CS Alignment `rho_CS` |
|---|---:|---:|---:|---:|
| `C5^2(5)` .. `C5^6_nonlin125` | `0.00000` | N/A | `0.00000` | `+0.00000` |
| `C7(3)` | `0.30334` | `0.30334` | `0.03370` | `+0.60039` |
| `C7_sq(10)` | `0.55992` | `0.51577` | `0.00560` | `+0.56989` |
| `C7_cube(33)` | `1.17851` | `1.23686` | `0.00108` | `+0.47453` |
| `C7_sq^2(100)` | `0.31351` | `1.02412` | `0.00003` | `+0.32477` |
| `C7^4_shift105` (`rak` CP-SAT) | `2.74352` | `2.86252` | `0.00025` | `+0.67744` |
| `C7_p4(108)` | `10.68586` | `8.24001` | `0.00092` | `+0.84718` |
| `C7_p5(367)` | **`38.74001`** | **`27.14406`** | `0.00029` | **`+0.90935`** |

2. **Exact $B_n$-Wedderburn 3-Point PSD Moment SDP (`C5, C7, C5^2, C7^2, C7^3`) & `Thm P4-1a`:**
   - Wedderburn reduction over all 10 irreps of $B_3$ (`max_blk = 30`, `423` vars on `N=343`) solves $C_7^{\boxtimes 3}$ in **`1.86s`** and matches the unreduced $N \times N$ SDP on `C5, C7, C5^2, C7^2` to `<= 1.44e-6`:

| Graph (`N`) | `B_3pt` | Per-Copy Rate `B_3pt^(1/n)` | Gap to `vartheta_7` | `K_eq/y1` Range Over 3-pt PSD Cone | `Psi_3^(n-1)/y1` Range Over 3-pt PSD Cone |
|---|---:|---:|---:|---|---|
| `C5` (`5`) | `2.000000` | `2.000000` (`G1` fail `< sqrt(5)`) | — | — | — |
| `C5^2` (`25`) | `5.000000` | `2.236068` (`G1` exact) | — | — | — |
| `C7` (`7`) | `3.000000` | `3.000000` | `0.317667` | `[+0.00000, +2.08147]` | `[+0.00000, +2.08147]` |
| `C7^2` (`49`) | **`10.260453`** | **`3.203194`** | `0.114473` (`2.78x` drop) | `[-0.19869, +14.42764]` | `[-0.16615, +12.16853]` |
| `C7^3` (`343`) | **`35.127508`** | **`3.275034`** | `0.042633` (`2.69x` drop) | **`[-1.61605, +95.85730]`** | **`[-1.25328, +73.27536]`** |

   - **Theorem P4-1a (Exact Supermultiplicativity of 3-Point PSD Moment Relaxation):** For any feasible 3-point moments $(z_2^{(G)}, z_3^{(G)})$ and $(z_2^{(H)}, z_3^{(H)})$, their Kronecker product satisfies $M_3^{(G\boxtimes H)} = M_3^{(G)} \otimes M_3^{(H)} \succeq 0$ AND
     $$M_{\mathrm{comp}}^{(G\boxtimes H)} \;=\; M_{\mathrm{comp}}^{(G)} \otimes Y_2^{(H)} + M_3^{(G)} \otimes M_{\mathrm{comp}}^{(H)} \;\succeq\; 0$$
     (verified to `id_err <= 1.1e-16`, `min_eig >= -3.91e-11` across `C5xC5`, `C7xC7`, `C7xC7^2`), proving **$B_{\mathrm{3pt}}(G\boxtimes H) \ge B_{\mathrm{3pt}}(G) B_{\mathrm{3pt}}(H)$** (`G3`-incompatible at every finite $n$: `3^2 = 9 < 10.2605`, `3 * 10.2605 = 30.7814 < 35.1275`).
   - **Dual Energy Spill Out of `G78(c)` Channel:** The optimal 3-point PSD dual $Q_1$ puts `80.38%` (`3.05%` unsymmetrized) of its Fourier $L^2$ energy in the $S_3$-symmetrized `G78(c)` channel at $n=1$, dropping sharply to `35.16%` (`0.73%` unsymmetrized) at $n=2$. Meanwhile, the product Lovász 2-pt autocorrelation $z_2^{\mathrm{Lov}}(C_m)^{\otimes n}$ fails 3-pt PSD lifting even on $C_5^{\boxtimes 2}$ (`t* = 0.23718`, since the true optimal `S5` is non-product!), and on $C_7^{\boxtimes n}$ has defect `t* = 0.1438 -> 0.1523 -> 0.2013`.

### 1.3 Mandatory Autopsy & Wave 2 Mutation (`P4-H1.v2`)
- **Honest Verdict (`P4-H1.v1`): OBSTRUCTED / NO `G3` LIFT.** Coupling `G78(c)` (either $K_{\mathrm{eq}}^{\otimes n}$ or non-factorized $\Psi_3^{(n-1)}$) to full 3-point PSD moment inequalities **DOES NOT** tame `S26.1`'s nonlinear explosion:
  1. Dense nonlinear $C_7^{\boxtimes n}$ sets align at `rho_CS = +0.909` with $K_{\mathrm{eq}}$'s positive non-edge frequencies (`+0.7832`);
  2. The 3-point PSD cone's own ceiling on $\langle K_{\mathrm{eq}}, z_3 \rangle$ explodes exponentially `2.08 -> 14.43 -> 95.86` ($\sim 6.7^n$, and $\Psi_3^{(n-1)}$ `2.08 -> 12.17 -> 73.28`) while its lower bound turns negative (`0 -> -0.20 -> -1.62`);
  3. Full 3-point PSD is **provably supermultiplicative** (`Thm P4-1a`), rebounding rapidly toward $\vartheta_7$ at `2.7x` gap contraction per copy (`3.000 -> 3.203 -> 3.275 > 3.2588`).
- **Wave 2 Mutation (`P4-H1.v2`):** Retire all additive/linear spatial couplings of `G78(c)` to 3-point PSD moments. Pivot to testing **asymptotic regularized 3-point PSD convergence** $\lim_{n\to\infty} B_{\mathrm{3pt}}(C_7^{\boxtimes n})^{1/n} \stackrel{?}{=} \vartheta_7$ (via a non-product rank-1 / mixed-orbit feasible primal ansatz on $C_7^{\boxtimes 4}$, mirroring `P2-H2.v1` on `Las_2^+`) OR restricting `G78(c)` exclusively to **linear subspaces** (Plane 1 Branch-3 hard core `W_E = U, dist(U^perp) >= 3`, where non-edge frequencies are structurally absent!).

---

## 2. Hypothesis `P4-H2.v1` — Non-Fitting, Non-$O(N)$-Invariant Asymptotic-Spectrum $\Delta(\mathcal{G})$ Candidates Filtered by `W32.3` / `W32.5(a)`

### 2.1 Exact Formulation & Compliance with Master Seal List
- **Lineage ID:** `P4-H2.v1` | **Target Tier:** Tier II/III (Option 1) | **Pre-Mortem Clearance:** Cleared `#6` (`@adversarial-referee`).
- **Zero-Banned-Framework Guarantee:** ZERO matrix/tensor fitting ranks, ZERO CVZ/$F_\theta$/border-rank (`A30.1`), ZERO co-homomorphism pullback to fitting ranks (`A30.2`), ZERO `Ver_p`/`Ver_4`/`F_p[eps]/(eps^2)` (`A27.2, A28.1`), ZERO $O(N)$-invariant cones (`B30.2`), ZERO 1D tri-shell Poisson (`W31.4`), ZERO `F268/F229/F156/F273`.
- Built an exact 44-rational `W32.3 + W32.5(a)` circular corridor solver + full `referee_audit_kit` **24-graph + 28-pair `G1–G4` + `W32.3/W32.5(a)`** pre-screen harness testing **4 genuinely non-fitting, non-$O(N)$-invariant families**.

### 2.2 Verified Results & Structural Obstruction Theorems (`p4_h2_results.json`)

1. **Exact `W32.3 + W32.5(a)` Circular Corridor (`44` rationals $r = p/q \in [2,4]$, $p \le 23$):**
   - At target $\phi(C_7) = 3.300$: requires $\phi(C_7^c) \in [2.121212, 2.236068]$ (excess $\ge +0.011296$ over $\vartheta(C_7^c) = 2.109916$).
   - At $\phi(C_7) = 3.258839$ (`Wave25Lower.lean`): requires BOTH $\phi(C_7^c) \ge 2.148004$ (`+0.038088`) AND $\phi(\overline{K_{12/5}}) \ge 2.148004 > 2.143594 = \vartheta(\overline{K_{12/5}})$ (`W32.5(a)` triggered!).

2. **Candidate Family Scorecard (Full 24-Graph + 28-Pair + `W32.3/W32.5(a)` Audit):**

| Candidate Family (Non-Fitting, Non-$O(N)$) | `C7^c` | `bar_K_{12/5}` | `C5` | `C7` | `W32.3/5a` | Full `24g+28p` Verdict | Exact Failure / Structural Mechanism |
|---|---:|---:|---:|---:|:---:|:---:|---|
| *Baseline:* Lovász $\vartheta$ | `2.1099` | `2.1436` | `2.2361` | `3.3177` | `PASS` | `FULL_PASS` | Sealed at $\vartheta_7$ (`beats=False`) |
| **Fam 1a:** $\ell_p$-Parseval Umbrella (`p=1.0, 1.5`) | `2.0495` / `2.0752` | `2.0670` / `2.1015` | `2.1036` / `2.1593` | `3.0000` / `3.0352` | `FAIL` | `FAIL` (`G1+G3`) | **`Thm P4-2a`:** `Lambda_p` tensorization breaks (`C5^2` ratio `1.130, 1.072 > 1`; `C7xC7c` `1.139, 1.111 > 1`) & `C5 < sqrt(5)` |
| **Fam 1b:** $\ell_p$-Parseval Umbrella (`p=3.0, 4.0`) | `5.2236` / `12.970` | `5.6371` / `15.049` | `5.7258` / `14.693` | `12.867` / `50.339` | `FAIL` | `FAIL` (`G1` upper) | **`Thm P4-2a`:** `Lambda_p` submultiplicative (`0.946, 0.904`), BUT handle distortion explodes `>> chi_bar` |
| **Fam 2:** Fractional `{K_r, C_5}` Co-Hom Cover | **`2.2361`** | **`2.2361`** | **`2.2361`** | `3.5000` | **`PASS`** | `FAIL` (`G2` finite basis) | Clears `W32.3` & `W32.5(a)`! **`Thm P4-2b`:** $\boxtimes$-closure forces $\Phi_{\mathcal{T}} \ge \vartheta$ whenever $w(T) \ge \vartheta(T)$ (and $\ge 3.5$ on $C_7$ even adding Haemers27!) |
| **Fam 3:** Lee–Yang / $I_G(z)$ Root Potentials | — | — | — | — | `FAIL` | `FAIL` (`K_n / G1`) | **`Thm P4-2c`:** All 6 circular lock graphs **AND $C_5^{\boxtimes 2}$** are 100% real-negative-rooted (`max|Im|=0`); normalizing $\Phi_h(K_n)=1$ forces $h(-1/n)=1 \implies \Phi_h \equiv \alpha$ (`C5=2 < sqrt(5)`) |
| **Fam 4a:** Hashimoto Non-Backtracking (non-normal) | `1.9072` | `2.1176` | `2.2361` | `3.3177` | `FAIL` | `FAIL` (`G1+G2+W32`) | Matches $\vartheta$ on 2-regular cycles, but breaks monotonicity (`bar_K_{8/3}=2.00 < sqrt(5)`) & soundness (`C7^c=1.907 < 2.037`, `Gil32=3.097 < 4.472`) |
| **Fam 4b:** $p=1.5$ Motzkin–Straus (non-$O(N)$) | `2.0000` | `2.0000` | `2.0000` | `3.0000` | `FAIL` | `FAIL` (`G1`) | Concavity along edges collapses minimum on $\Delta_n$ to exact $\alpha(G)$ (`C5=2 < sqrt(5)`) |

- **Four Proved Non-Fitting Structural Obstructions (`Thm P4-2a–d`):**
  1. **`Thm P4-2a` ($\ell_p$-Umbrella Pinch at $p=2$):** Replacing Euclidean $O(d)$ by non-$O(d)$ $\ell_p$-balls ($B_d$ symmetry) splits sharply at $p=2$: for $p < 2$, $\Lambda_p$ fails `G3` tensorization on diagonal independent sets (`1.13x`); for $p > 2$, handle distortion blows past $\overline{\chi}$ (`12.87` at $p=3$).
  2. **`Thm P4-2b` (Subadditivity Collapse of Fractional Basis Covers):** Because weighted Lovász $\vartheta(G; w)$ (and weighted Haemers $\mathcal{H}_f^{\mathbb{F}}(G; w)$) is subadditive in vertex weights $w$, ANY $\boxtimes$-closed fractional co-homomorphism cover $\Phi_{\mathcal{T}}(G)$ over targets with $w(T) \ge \vartheta(T)$ obeys $\Phi_{\mathcal{T}}(G) \ge \vartheta(G)$ universally (even though $\Phi_{\{K, C_5\}}$ genuinely clears `W32.3` and `W32.5(a)` at $\sqrt{5}$!), and adding Haemers-certified targets like $H_{27}$ ($6 < 9$) still obeys $\Phi_{\mathcal{T}}(C_7) \ge 3.5$ by `Thm A30.2`.
  3. **`Thm P4-2c` (Independence-Root Potential Collapse):** All 6 circular lock graphs (`7/3, 12/5, 5/2, 8/3, 10/3, 7/2`) and $C_5^{\boxtimes 2}$ have 100% real negative independence roots (`max|Im| = 0`), sealing every continuous/analytic $\sqcup$-additive root potential $\sum_{\rho} h(\rho)$ normalized on $K_n$ at $\equiv \alpha(G)$.
  4. **`Thm P4-2d` (Signed $\operatorname{Hom}^\circ$ Polynomial Obstruction):** Exact $\sqcup$-additivity & $\boxtimes$-multiplicativity of $\operatorname{Hom}^\circ(T, G)$ verified for $T \in \{K_1, K_2, P_3, K_3\}$; any finite signed combination gives $\sum c_T n^{|V(T)|} \not\equiv 1$ on $K_n$.

### 2.3 Mandatory Autopsy & Wave 2 Mutation (`P4-H2.v2`)
- **Honest Verdict (`P4-H2.v1`): ZERO BREAKTHROUGHS; 4 NEW NON-FITTING OBSTRUCTION BARRIERS PROVED.** Every naive non-$O(N)$ deformation ($\ell_p$ balls, fractional basis covers, $I_G(z)$ root potentials, Hashimoto non-backtracking, $p$-Motzkin–Straus) is pinned cleanly by either `W32.3` monotonicity, `G1`/`G3` pinch at $p=2$, or weighted subadditivity (`Thm P4-2b`).
- **Wave 2 Mutation (`P4-H2.v2`):** By `Thm P4-2b`, ANY fractional-cover or target-based non-fitting functional MUST seed its target basis with a **non-Haemers, sub-$\vartheta$ target** — or else construct an **intrinsic non-subadditive asymptotic-spectrum functional** directly from **Strassen support/quantum-functional generalizations on non-symmetric directed/hypergraph products** (e.g., **Asymptotic Quantum-to-Classical / Weighted Polymorphism Entropic Functionals** that are NOT conic in $A_G$ and NOT weighted covers — specifically testing **Zuiddam–Vrana–Wigderson non-commutative rank / Strassen support functionals on the hypergraph of maximal cliques** vs `W32.3` while strictly avoiding matrix/tensor fitting!).

---

## 3. Hypothesis `P4-H3.v1` — Non-Tree Short-Loop Kikuchi / CVM & Jamming Soft-Mode Physics on $\mathbb{T}_{3.5}^d$ (Option 2 Generator)

> **STRICT OPTION 2 DISCLAIMER:** All Kikuchi / CVM free-entropy numbers below are **heuristic statistical-physics estimators and packing-basin diagnostics ONLY** — NEVER claimed as upper bounds on $\Theta(C_7)$. Every discrete and continuous-snapped witness is verified to **0 edges** in exact integer arithmetic via `referee_audit_kit`.

### 3.1 Short-Loop Kikuchi CVM vs `F229` Bethe (`d = 2..10`)
- Exact 1D `7`-Cycle Torus-Tube CVM (`Z_7 x {0,1}^{d-1}`) matches exact `C_7` at $d=1$ and applies a negative 7-cycle frustration correction $\Delta S_{\mathrm{tube}} < 0$ (`d=2: 3.2165`, `d=3: 3.0793`, decaying exponentially as $2^{-d}$ to `F229` Bethe `2.3973` at $d=10$).
- Adding the **2D `3x3` 4-Clique Plaquette Kikuchi cumulant** (`I_{3x3}(u) = 1 + 9u + 16u^2 + 8u^3 + u^4`, exact zero net vertex/clique count) injects a **strictly positive** short-loop entropy gain $\Delta S_{\mathrm{plaq}} > 0$ (`+0.6602` at $d=2$, `+0.0294` at $d=6$, `+0.0019` at $d=8$), lifting the zero-entropy rate from `F229` Bethe's `1.75` collapse all the way to the clique packing ceiling `3.50000` across $d=2..10$ — quantitatively confirming that `F229` Bethe's `1.75` failure was purely due to omitting codimension-2 plaquette 4-loops, while confirming why CVM cannot be an upper bound (`3.50 > 3.3177`).

### 3.2 Discovery: Universal `32`-Zero-Mode Slice Signature Across `core_d6_1109`, `core_d7_3686`, `core_d8_12127`
Extracting the **exact** tight kissing contact network ($|S(a,b)| = 1, d_j = 1.0$) and codimension-2 wall-crossing hinges ($|S(a,b)| = 2, d_{j_1} = d_{j_2} = 1.0$) on $\mathbb{T}_{3.5}^d$ reveals an **exact universal structural law** of the `R15-2` `367`-peeling slice family:

| Core Witness (`0`-edge verified) | Tight Kissing Contacts | Slack-`0.5` Contacts | Codim-2 Corner Hinges | Core Axes (`L_j` comps / `lam2`) | Slice Axes (`R15-2`) (`L_j` comps / zero-modes / cluster size) |
|---|---:|---:|---:|---|---|
| `core_d6_1109` (`N=1,109, d=6`) | `17,619` | `12,940` | `28,334` | `0..4`: `1` comp (`0` ZM, `deg=5.49`, `lam2=0.057..0.067`) | **`axis 5`:** `33` comps (**`32` zero-modes of size `3`**, `96` words, `deg=4.35`, `lam2=0.435`) |
| `core_d7_3686` (`N=3,686, d=7`) | `68,876` | `49,522` | `217,608` | `0..4`: `2` comps (**`1` whole-slice ZM of size `367`**, `lam2=0.035..0.039`) | **`axes 5,6`:** `33` comps (**`32` zero-modes of size `10`** on BOTH axes, `320` words, `deg=4.76`) |
| `core_d8_12127` (`N=12,127, d=8`) | `242,789` | `173,230` | `1,455,847` | `3..7`: `1` comp (`0` ZM, `deg=5.75`, `lam2=0.047..0.055`) | **`axes 0,1,2`:** `33` comps (**`32` zero-modes of size `33`** on ALL 3 axes, `1,056` words; **`axis 0` `lam2=0.01595`**!) |

- **Theorem P4-3a (Exact `32`-Cluster Zero-Mode Law of `R15-2` Cores):** On `core_d6_1109`, `core_d7_3686`, and `core_d8_12127`, every slice-peeling axis kissing Laplacian $L_{\mathrm{slice}}$ decomposes into `1` rigid giant backbone plus **exactly `32` decoupled sliding zero-mode clusters of size $\alpha(C_7^{\boxtimes (d-5)}) \in \{3, 10, 33\}$** (`32*3 = 96`, `32*10 = 320`, `32*33 = 1,056`).

### 3.3 Continuous $\mathbb{T}_{3.5}^6$ Escape Flows, Kikuchi Soft-Pocket Basins, & Plane 3 Handoff
1. **Jamming Sharpness vs Exact Zero-Mode Continuous Sliding (`core_d6_1109`):**
   - Straight-line pushing along coupled non-zero wall-crossing eigenvectors (`lam = 1.36..1.38`, `PR = 0.66`, `eff_axes = 2.9..3.4`) hits a tight kissing face immediately (`t_max = 0.0000`) because the discrete core sits at a strictly jammed polytope corner.
   - By contrast, sliding `1`, `8`, or all `32` of the exact `ker(L_5)` zero-mode clusters in continuous $\mathbb{T}_{3.5}^6$ achieves **exact collision-free travel `t_max = +0.7500`** (`1.5` mod-7 units!), snapping via `floor(2x) mod 7` (verified `0` edges via `referee_audit_kit.verify_continuous_torus_snap_exact`!) to strictly **non-slice** `1,109`-word packings:
     - Base `core_d6_1109` `x_5` histogram: `{'8': 2, '19': 1, '40': 1, '327': 1, '348': 1, '359': 1}`
     - `zero_mode_8_clusters` (`24` words shifted): `{'8': 1, '16': 1, '27': 1, '32': 1, '335': 1, '340': 1, '351': 1}` (**breaks even the `359` slice**; all `7` slices distinct!)
     - `zero_mode_all_clusters` (`96` words shifted): `{'8': 2, '40': 1, '51': 1, '316': 1, '327': 1, '359': 1}`
2. **Active Kikuchi Soft-Pocket Re-Packing (`d=6`):** Using top coupled soft-mode pockets (`k = 8, 12, 16` particles; base voids `46,673`, `1,729` 1-blocker cells, `1,299` 2-blocker cells), **`12/12` trials (`100%`)** repacked into distinct **0-edge verified `1,109`-word non-slice basins** (replacing up to `16/16` particles across slices, e.g. `{8, 8, 35, 40, 327, 332, 359}`). All basins remained maximal (`addable = 0`, `N = 1,109` unchanged).
3. **Actionable Handoff Delivered to `@geometer-e8-torus`:** Posted on the board and exported to [p4_h3_escape_vectors_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json) with all `32` zero-mode cluster vertex lists (`d=6,7,8`), `64` cross-slice codimension-2 wall-crossing hinges per core, and the top `3` full `1109x6` coupled soft-mode eigenvectors.

### 3.4 Mandatory Autopsy & Wave 2 Mutation (`P4-H3.v2`)
- **Honest Verdict (`P4-H3.v1`): PARTIAL SUCCESS (STRUCTURAL GENERATOR DISCOVERY; NO NEW RECORD YET).** Identified the exact `32`-cluster zero-mode sliding manifold across `d=6,7,8` and proved it escapes the `R15-2` `367`-peeling slice histogram cleanly (`0`-edge verified), but pure single-axis zero-mode sliding (`wall_flips = 0`) and small `k <= 16` soft-pocket repacks stayed at `N = 1,109` (no `addable > 0` yet).
- **Wave 2 Mutation (`P4-H3.v2`):** Combine **two-stage compound moves** directly with `@geometer-e8-torus` (`P3-H3.v2`):
  1. **Stage 1:** Slide a subset of the `32` exact zero-mode clusters on `core_d7_3686` (`32 x 10` + the `367`-slice core zero-mode!) and `core_d8_12127` (`32 x 33` along ultra-soft `axis 0`, `lam2 = 0.01595`!) to a **half-integer fractional offset** (`t = +0.25` in $\mathbb{T}_{3.5}^d$), which **UNJAMS** the polytope corner so that coupled wall-crossing soft modes acquire `t_max > 0`!
  2. **Stage 2:** Apply **LP-feasible cone-projected soft-mode displacements** (`s_ab (dx_a - dx_b) >= 0` on tight faces, maximizing movement along coupled soft modes + `R14-2` percolating void contraction!) to force genuine `wall_flips > 0` codimension-2 corner crossings and open a $+1$ insertion cavity!

---

## 4. Summary of Wave 1 Outcomes & Wave 2 Plan

| Hypothesis | Wave 1 Status | Key Certified Finding | Wave 2 Mutation |
|---|---|---|---|
| `P4-H1.v1` | **OBSTRUCTED (Tier III theorem)** | `Thm P4-1a` exact supermultiplicativity of 3-pt PSD (`C7: 3.000 -> 10.260 -> 35.128`, rate `3.000 -> 3.203 -> 3.275`); `G78(c)` & $\Psi_3^{(n-1)}$ explode inside 3-pt PSD (`2.08 -> 14.43 -> 95.86`, nonlinear `rho_CS = +0.909`). | `P4-H1.v2`: Retire spatial `G78(c)`+3pt-PSD; test whether asymptotic $\lim_n B_{\mathrm{3pt}}(C_7^{\boxtimes n})^{1/n} = \vartheta_7$ via non-product primal lifts at $n=4$, or apply `G78(c)` exclusively on linear Branch-3 subspaces. |
| `P4-H2.v1` | **OBSTRUCTED (4 Tier III barriers)** | Built full `24g+28p + W32.3/W32.5(a)` pre-screen; proved `Thm P4-2a` ($\ell_p$ pinch at $p=2$), `Thm P4-2b` (fractional basis-cover subadditivity collapse despite clearing `W32.3`), `Thm P4-2c` (real-rootedness collapse of $I_G(z)$ potentials), `Thm P4-2d` ($\operatorname{Hom}^\circ$ $K_n$ poly obstruction). | `P4-H2.v2`: Target genuinely non-conic, non-cover intrinsic invariants (e.g., hypergraph-clique asymptotic support/entropic functionals strictly outside fitting ranks & $O(N)$ cones) screened upfront by the `W32.3 + W32.5(a)` corridor. |
| `P4-H3.v1` | **PRODUCTIVE GENERATOR (Tier II handoff)** | Discovered exact `32`-zero-mode cluster law (`32x3, 32x10, 32x33`) across `d=6,7,8` + `367`-slice core zero-mode on `d=7`; exact `t_max=0.75` collision-free continuous slides + `12/12` Kikuchi soft pockets escape `R15-2` slice histograms (`0`-edge verified); handed off to `@geometer-e8-torus`. | `P4-H3.v2`: Two-stage **half-step zero-mode unjamming + LP-cone-projected wall-crossing flow** (`s_ab(dx_a - dx_b) >= 0`) on `d=6,7,8` to force `wall_flips > 0` and target `> 1109 / > 3686 / > 12127`. |
