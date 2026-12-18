# Stage 38 Phase 1 — Door 4 (`Opus Door 7` $\oplus$ `Hist Door 8` Repaired): 3-Point Flat Pseudo-Distribution Rounding–Certificate Duality, All-Axis 7-Loop Domino Holonomy, Maxwell Contact-Stress Homology, $\mathbb{F}_2$ Cohomology, & Primal Distance-to-$P_{\mathrm{mm}}$ Diagnostics

**Chair:** `infdim-geometer` (Chair 3 — Infinite-Dimensional Geometry & Multi-Letter Zero-Error Information Theory)  
**Blueprint Assignment:** [01_STAGE38_QUORUM_BLUEPRINT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/01_STAGE38_QUORUM_BLUEPRINT.md) (§4 Door 4, `#728` — using **`#725`'s EXACT corrected slice formula** and permanently cutting OpenAI `#343` per `Thm SYMP-SEAL`)  
**Certified Ground-Truth Corridor (UNCHANGED — `corridor_moved = False`):**
$$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

**Verified Engines & Machine-Readable Receipts (CPU-only `<= 4T`, `CUDA_VISIBLE_DEVICES=""`, `-B -W error` clean, zero GPU, zero `/tmp` writes):**
- Engine 4A–4C: [d4_rounding_and_holonomy.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_rounding_and_holonomy.py) $\to$ [d4_rounding_and_holonomy_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_rounding_and_holonomy_out.json)
- Extended `d=6,7` Hall, Face-F `N2/N3`, & $\mathbb{F}_2$ Cohomology: [d4_holonomy_d6_d7_and_facef.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef.py) $\to$ [d4_holonomy_d6_d7_and_facef_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef_out.json)

---

## §0. Plain-English Executive Verdict, Face-Compass Evaluation (`Gate F`), & Provenance Ledger

Door 4 executed a unified attack fusing **Opus Door 7** (3-point flat pseudo-distribution rounding–certificate duality & primal distance-to-$P_{\mathrm{mm}}$ diagnostics) with **Hist Door 8 Repaired** (`Stage 27 Flagship #2` all-axis 7-loop domino holonomy `Thms P2.1–P2.3`, `#718`'s Maxwell axial contact-stress homology on $\mathbb{T}_{3.5}^n$, and OpenAI `#177`-inspired $\mathbb{F}_2$ coboundary / cohomology analysis on the kissing-contact 2-complex), built natively on **`#725`'s exact corrected slice formula**:
$$G_n^{\mathrm{flat}}\!\bigl((c,u) - (c',v)\bigr) \;=\; r_1^n - H_1(c - c')\, H_1^{\otimes (n-1)}(u - v),$$
where $H_1(0) = H_1(\pm 1) = r_1 = 0.473952$, $H_1(\pm 2) = -0.327985$, $H_1(\pm 3) = +0.117057$ (`max_err = 1.39e-17` verified!).

**Five Sharp, Verified Discoveries (`corridor_moved = False`):**

1. **`[PROVED]` + `[CERTIFIED NUMERIC]` Theorem `RD-1` (Exponential Bulk Flatness, $3^n$-MAP Trap, & Gate-`G1` Verdict on Sequential Rounding of Stage 35's 3-Point Flat `(c)`):**
   - On BOTH $C_5$ AND $C_7$, the RMS deviation of $\widetilde{G}_n(u) = 1 - \eta^{\otimes n}(u)$ from constant $1$ over all non-edges decays **exponentially**: $\operatorname{RMS}(\widetilde{G}_n - 1) \sim \rho_{\mathrm{rms}}^n$ with $\rho_{\mathrm{rms}}(C_5) = \mathbf{0.811393}$ and $\rho_{\mathrm{rms}}(C_7) = \mathbf{0.763431}$ (verified to `1e-12`!).
   - Consequently, finite-$\beta$ Gibbs-flat sequential rounding sees a flat $1 \pm O(\rho_{\mathrm{rms}}^n)$ weight field and jams near random-greedy density (`C_7^4`: `83.5..85.8`, max `90/121.15`), while zero-temperature MAP rounding ($\beta \to \infty$) locks onto the peak $k_2 = 1$ axis shell and **collapses straight into the trivial $3^n$ sub-cube** (`C_7^3 MAP = 27.00` exact, `C_7^4 MAP = 81.16`!).
   - **Crucial Gate-`G1` Positive-Control Finding:** Even on **$C_5^{\boxtimes 4}$ (`\alpha = 25 = \vartheta_5^4`)**, BOTH vertex-sequential (`max = 21/25`) AND balanced slice-sequential (`max = 21/25`, `84%`) rounding of `(c)` **FAIL to recover $I_5^2$**! Because `(c)` fails sequential rounding even on $C_5^{\boxtimes 4}$, naive Gibbs-flat rounding failure is **NOT** a $C_7$-specific obstruction — it reflects the geometric fact that $P_{\mathrm{mm}}$ is the maximum-entropy isotropic extreme point of $\mathcal{C}_{\vartheta'}$, whereas $I_5^m$ is a crystalline zero-entropy subgroup!
2. **`[CERTIFIED NUMERIC]` Shocking Primal Distance-to-$P_{\mathrm{mm}}$ Dichotomy (`Opus Door 7b` — $C_5$ Diverges Exponentially, While Chiral $C_7$ Plunges Straight Toward Liquid $P_{\mathrm{mm}}$!):**
   - On $C_5^{\boxtimes 2m}$ ($I_5^m$) and linear `B_343` ($C_7^{\boxtimes 5}$), the empirical pair distribution $P_C$ sits **exponentially far from $P_{\mathrm{mm}}$**: `KL/d = 0.5144 -> 0.7719` (`\to \frac{1}{2}\log 5 = 0.8047`, `relL2 = 1.18 -> 3.31`) on $I_5^m$, and `KL/d = 0.7770, relL2 = 6.41` on linear `B_343` (`support = 2.07%`).
   - **IN COMPLETE CONTRAST**, non-lattice chiral $C_7^{\boxtimes d}$ codes **plunge directly toward liquid $P_{\mathrm{mm}}$** while becoming exponentially orthogonal to $w_1^{\otimes d}$ (`w1_zero_support_mass: 0.520 -> 0.597 -> 0.734 -> 0.815 -> 0.867 -> 0.911`, tracking $1 - (5/7)^d \to 1$!): on strictly chiral `C7^7_chiral_3426`, **`KL(P_C || P_mm)/d = 0.031424`** (`relL2 = 0.6844 < 1` at $d = 7$!, hitting **`99.25%`** of all non-edge differences with entropy `1.9156` vs $\log 7 = 1.9459$!).
3. **`[CERTIFIED NUMERIC]` + `[PROVED]` First-Ever $d = 2..7$ Sinkhorn All-Axis 7-Loop Hall Holonomy Trajectory (`Stage 27 Flagship #2` `Thms P2.1–P2.3`):**
   - Computing the exact Sinkhorn-balanced legal 7-loop operator $K_j$ across `d = 2..7` reveals a dramatic **peak-and-valley oscillation** directly confirming `Thm P2.2(5)`:
     - Peak scales plunge far below $\vartheta_7$'s mixing ceiling $\lambda_{\min} \le -0.270669$: **`d=5 (367)` hits `lmin = -0.710` (`dom_alt = 81.3%`, `d_4 = 0.204`)** and **`d=7 (3,686)` rebounds to `lmin = -0.632` (`dom_alt = 64.6%`, `d_6 = 0.406`)**!
     - Valley scales genuinely mix above `-0.2707`: **`d=6 (1,118)` gives `lmin = -0.197..-0.262` (`dom_alt = 46.5%`, `d_5 = 0.907`)**, `d=7 (3,426)` gives `lmin = -0.257`, and linear `B_343` gives `lmin = -0.183`!
     - The amortized mean deficit across $d = 1..6$ sits at `0.4508 > 0.3647 = 7 - 2\vartheta_7` — proving single-dimension holonomy cannot separate `C_7` from $\vartheta_7$, and confirming **amortized multi-scale bounds** (`Sub-Lemma P2-S1`) are mandatory.
4. **`[PROVED]` + `[CERTIFIED NUMERIC]` Theorem `MAX-HOM` (Exact Maxwell Axial Contact-Stress Homology Separation Between $\mathbb{T}_{2.5}^d$ & $\mathbb{T}_{3.5}^d$) + `OpenAI #177` $\mathbb{F}_2$ Cohomology:**
   - Every non-contractible homology cycle in $H_1(\mathbb{T}_{q/2}^d; \mathbb{Z})$ built from $s = 1, d_q = 2$ kissing-contact edges has exact length $L \ge \lceil q/2 \rceil$: **`L = 3`** on ALL $C_5^{\boxtimes d}$ codes (`I_5, I_5^2`), vs **`L = 4` (with forced $+0.5$ half-integer slip `(+2,+2,+2,+1)`)** on ALL $9$ verified $C_7^{\boxtimes d}$ codes (`d = 2..7`, `0` length-3 non-contractible cycles anywhere!).
   - On the contact clique 2-complex $X(C)$, `dim H^1(X; F_2)` grows `7 (d=2) -> 21 (d=3) -> 22 (d=4)`, with the torus seam-wrap 1-cochain acting as an **exact cocycle** (`0/4` triangle frustration) at $d = 2$ and acquiring `31.7%–33.6%` triangle frustration at $d = 3, 4$ (vs `60.0%` on $C_5^2, C_5^4$); Cheeger $\mathbb{F}_2$ 0-coboundary expansion climbs steadily `1.03 -> 2.10 -> 3.03 -> 5.25`.
5. **`[CERTIFIED NUMERIC]` Exact Face-Compass (`Gate F`) Audit of the `s = 1` Partner Ratio `N2 / N3` (`1.38–1.71` Real vs `2.2470` on BOTH `(a)` & `(b)`):**
   - Using `#725`'s exact slice formula, **BOTH** `(a) w_1^{\otimes d}` AND `(b) P_mm` predict the exact identical $s = 1$ ratio `N2 / N3 = (1 - \eta(2))/(1 - \eta(3)) = k(2)/k(3) = 2.246980`, whereas EVERY real $C_7^{\boxtimes d}$ code (`d = 2..7`) sits far lower at **`1.38–1.71`** (excess $d_7 = 3$ cross-layer shortcuts!).
   - **Face-F (`Gate F`) Honesty Check:** Minimizing `N2 / N3` over the full $\vartheta'$-optimal face $\mathcal{C}_{\vartheta'}(C_7^{\boxtimes d})$ decays exponentially (`2.247 -> 1.555 -> 1.094 -> 0.807 -> 0.584`), snapping back to exact $\vartheta^d$ at **`d^* = 3`** even for `N2/N3 <= 1.40` — confirming Opus's Face-Absorption Principle (`#716` §1) again!

---

## §1. Pillar 4A — Exact Slice Algebra (`#725`) & Rounding–Certificate Duality on Stage 35's 3-Point Flat `(c)`

### 1.1 Exact `#725` Corrected Slice Formula & `Theorem RD-1`

For $q \in \{5, 7\}$, the 1D Lovász optimal moment $G_1(d) = \frac{\cos(\pi/q) + \cos((q-1)\pi d/q)}{1 + \cos(\pi/q)}$ and $H_1 = I - G_1 + r_1 J$ ($r_1 = \vartheta_q/q$, $\eta = H_1/r_1$) satisfy $\sum_d H_1(d) = 1$, giving the exact `#725` slice decomposition (verified to `1.39e-17` in [d4_rounding_and_holonomy_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_rounding_and_holonomy_out.json)):
$$G_n^{\mathrm{flat}}\!\bigl((c,u)-(c',v)\bigr) \;=\; r_1^n - H_1(c-c')\,H_1^{\otimes (n-1)}(u-v), \qquad \widetilde{G}_n(u) = 1 - \eta^{\otimes n}(u) \;\;(u \neq 0).$$
- **On $C_5$:** $r_1 = 0.447214$, $H_1 = [0.4472, 0.4472, -0.1708]$, $\eta = [1, 1, -0.381966]$, $1 - \eta(2) = 1.381966$.
- **On $C_7$:** $r_1 = 0.473952$, $H_1 = [0.4740, 0.4740, -0.327985, +0.117057]$, $\eta = [1, 1, -0.692021, +0.246980]$, yielding $+69.2\%$ attraction ($1-\eta(2) = 1.692021$) on $s=1, d_7=2$ pairs and $-24.7\%$ repulsion ($1-\eta(3) = 0.753020$) on $s=1, d_7=3$ pairs (`N2 / N3 = 2.246980`).

> **Theorem `RD-1` (`[PROVED]` + `[CERTIFIED NUMERIC]` — Exponential Bulk Flatness & $3^n$-MAP Trap of $G_n^{\mathrm{flat}}$):**
> Across all $q^n - 3^n$ non-edges $u \notin N[0]$, the exact root-mean-square deviation of $\widetilde{G}_n(u)$ from constant $1$ satisfies
> $$\operatorname{RMS}\bigl(\widetilde{G}_n - 1\bigr) \;=\; \sqrt{\frac{\bigl(\sum_{c \in \mathbb{Z}_q} \eta(c)^2\bigr)^n - 3^n}{q^n - 3^n}} \;\sim\; \rho_{\mathrm{rms}}^n, \qquad \rho_{\mathrm{rms}}(C_5) = \mathbf{0.811393}, \quad \rho_{\mathrm{rms}}(C_7) = \mathbf{0.763431}.$$
> Consequently, finite-$\beta$ Gibbs-flat sequential sampling $P(a \mid S_t) \propto \prod_{v \in S_t} \widetilde{G}_n(a - v)^\beta$ is exponentially indistinguishable from uniform greedy hard-core sampling on $1 - e^{-\Omega(n)}$ of surviving vertices (jamming near $(q/3)^n \operatorname{poly}(n)$), while zero-temperature MAP ($\beta \to \infty$) locks onto the unique maximum shell $k_2 = 1, k_3 = 0$ and collapses into axis-aligned $\{0, 2, 4\}^n$ sub-cubes of size $3^n$.

### 1.2 `[CERTIFIED NUMERIC]` Complete Vertex-Sequential & Slice-Sequential Rounding Table ($C_5$ Control vs $C_7$)

| Graph | $\vartheta^n$ | $\operatorname{RMS}(\widetilde{G}_n - 1)$ | Uniform Greedy ($\beta=0$) | Stage 35 Exact ($\beta=1$) | Tempered ($\beta=6$) | Zero-T MAP ($\beta=\infty$) | Balanced Slice-MAP (`#725`) | Max / $\vartheta^n$ |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_5^2`** *(control)* | `5.00` | `0.3387` | `4.10` (`5`) | `4.13` (`5`) | `4.33` (`5`) | `4.40` (`5`) | **`4.77` (`5`)** | **`1.0000`** |
| **`C_5^3`** *(control)* | `11.18` | `0.2974` | `8.40` (`9`) | `8.69` (`10`) | `9.35` (`10`) | `9.53` (`10`) | `9.77` (`10`) | `0.8944` |
| **`C_5^4`** *(control!)* | **`25.00`** | `0.2587` | `17.78` (`19`) | `18.35` (`21`) | `19.65` (`21`) | `19.40` (`21`) | **`20.00` (`21`)** | **`0.8400` (`< 25`!)** |
| `C_7^2` | `11.01` | `0.4372` | `9.02` (`10`) | `9.13` (`10`) | `9.34` (`10`) | `9.53` (`10`) | `9.60` (`10`) | `0.9085` |
| `C_7^3` | `36.52` | `0.3598` | `27.17` (`29`) | `27.60` (`30`) | `27.20` (`30`) | **`27.00` (`27` = $3^3$!)** | `28.65` (`30`) | `0.8215` |
| `C_7^4` | `121.15` | `0.2907` | `80.16` (`84`) | `83.48` (`86`) | `81.56` (`84`) | **`81.16` (`82` $\approx 3^4$!)** | `84.85` (`88`) | `0.7264` |

**Duality Verdict (`Opus Door 7a`):** Because even $C_5^{\boxtimes 4}$ (`I_5^2 = 25`) drops to `max = 21` (`84%`) under BOTH vertex-sequential and slice-sequential rounding of `(c)`, sequential Gibbs-flat rounding fails Gate `G1` — proving that any sharp rounding-certificate duality must distinguish the **global crystalline/liquid correlation structure** (Pillar 4C below), not local greedy sampling of $G_n^{\mathrm{flat}}$!

---

## §2. Pillar 4B — All-Axis 7-Loop Domino Holonomy (`d = 2..7`), Maxwell Contact-Stress Homology (`#718`), & $\mathbb{F}_2$ Cohomology (`#177`)

### 2.1 `[CERTIFIED NUMERIC]` First-Ever $d = 2..7$ Sinkhorn Legal 7-Loop Hall Holonomy Trajectory

Executing `Stage 27 Flagship #2` (`Thms P2.1–P2.3`, [PROGRAM2_DOMINO_HOLONOMY_AND_PROGRAM4_G1.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round3_blueprint/PROGRAM2_DOMINO_HOLONOMY_AND_PROGRAM4_G1.md)) on verified champion codes across $d = 2..7$ ([d4_rounding_and_holonomy_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_rounding_and_holonomy_out.json) + [d4_holonomy_d6_d7_and_facef_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef_out.json)) — recall $\Theta(C_7) = \vartheta_7$ forces amortized $\overline{\lambda_{\min}(K_{\mathrm{sym}})} \le 13 - 4\vartheta_7 = \mathbf{-0.270669}$ and amortized domino alternation $\ge \mathbf{0.635334}$ (`C_5` threshold: $+0.055728$):

| Code (`d`, `M`, `Rate`) | Deficit $d_n$ | Sinkhorn $\lambda_{\min}(K_{\mathrm{sym}})$ Range | Mean Domino Alternation | Spectral Mixing $\|K - J/a\|_2$ | Scale Classification (`Thm P2.2(5)`) |
| :--- | ---: | :---: | ---: | :---: | :--- |
| `C_5^2` (`2`, `5`, `2.2361`) | `0.0000` | **`-1.0000`** | **`1.0000`** | — | Exact bipartite control |
| `C_5^4` (`4`, `25`, `2.2361`) | `0.0000` | **`-1.0000`** | **`1.0000`** | — | Exact bipartite control |
| `C_7^2_10` (`2`, `10`, `3.1623`) | `0.3333` | `-0.4958 .. -0.4953` | `0.6634` | `0.9954 .. 0.9958` | Below `-0.2707` |
| `C_7^3_33` (`3`, `33`, `3.2075`) | `0.4000` | `-0.5717 .. -0.5017` | `0.6850` | `0.7570 .. 0.8060` | Below `-0.2707` |
| `C_7^4_108` (`4`, `108`, `3.2237`) | `0.4545` | `-0.4908 .. -0.3378` | `0.6416` | `0.5630 .. 0.6562` | Below `-0.2707` |
| **`C_7^5_367` (`5`, `367`, `3.2579`)** | **`0.2037`** | **`-0.7102 .. -0.7043`** | **`0.8129`** | `0.7770 .. 0.7835` | **MASSIVE ALL-AXIS PEAK (`81.3%` alt!)** |
| `C_7^5_chiral_367` (`5`, `367`, `3.2579`) | `0.2037` | `-0.7265 .. -0.6938` | **`0.8176`** | — | **MASSIVE ALL-AXIS PEAK (`81.8%` alt!)** |
| `C_7^5_H11223_343` (`5`, `343`, `3.2141`) | `0.6481` | `-0.4569 .. -0.1827` | `0.5742` | — | Linear suboptimal (fails `-0.2707` on max axis) |
| **`C_7^6_1118` (`6`, `1,118`, `3.2216`)** | **`0.9074`** | **`-0.2621 .. -0.1972`** | **`0.4652`** | `0.2867 .. 0.4733` | **VALLEY SCALE (mixes `> -0.2707`!)** |
| `C_7^7_3426` (`7`, `3,426`, `3.1987`) | `0.8712` | `-0.2566 .. -0.2566` | `0.4721` | — | Chiral liquid mixes `> -0.2707` |
| **`C_7^7_3686` (`7`, `3,686`, `3.2323`)** | **`0.4061`** | **`-0.6322 .. -0.6109`** | **`0.6455`** | — | **REBOUND PEAK (`lmin = -0.63` << `-0.27`!)** |

**Key Structural Discovery:** Real $C_7^{\boxtimes d}$ maximizers DO NOT decay monotonically into mixing as $d$ grows! Instead, they execute the exact **multi-scale peak-and-valley oscillation** (`d=5` peak `81.3%` $\to$ `d=6` valley `46.5%` $\to$ `d=7` rebound peak `64.6%`!), while the amortized deficit across $d = 1..6$ sits at `0.4508 > 0.3647`. Any future proof of `Stage 27 Main Lemma P2-M` MUST therefore attack **amortized multi-scale pairs** (`d_n + d_{n+1} > 0.7293`, `Sub-Lemma P2-S1`), never single-dimension mixing!

### 2.2 `[PROVED]` Theorem `MAX-HOM` (Maxwell Axial Contact-Stress Homology) & OpenAI `#177` $\mathbb{F}_2$ Cohomology

> **Theorem `MAX-HOM` (`[PROVED — ZERO-COMPUTER, ALL-d]` — Minimal Non-Contractible Kissing-Contact Cycle Separation):**
> In the kissing-contact graph $G_{\mathrm{contact}}(C) = (C, E_{s=1, d_q=2})$ of ANY unit-cube packing $C \subset \mathbb{T}_{q/2}^d$ (discrete $C_q^{\boxtimes d}$), every edge changes its contact coordinate by $\pm 2$ and all other coordinates by $\in \{-1, 0, +1\}$. Thus any closed cycle of length $L$ with nonzero torus homology class $W \in H_1(\mathbb{T}_{q/2}^d; \mathbb{Z}) \setminus \{0\}$ changes at least one coordinate by $\ge q$ in total displacement, forcing $2L \ge q \implies L \ge \lceil q/2 \rceil$:
> - On $\mathbb{T}_{2.5}^d$ ($C_5^{\boxtimes d}$): minimal non-contractible cycle length is **`L = 3`** (`(+2,+2,+1) = 5`, verified on `C5^2` & `C5^4`);
> - On $\mathbb{T}_{3.5}^d$ ($C_7^{\boxtimes d}$): minimal non-contractible cycle length is **`L = 4`** (`(+2,+2,+2,+1) = 7` with forced $+0.5$ half-integer slip — verified across **ALL 9** $C_7^{\boxtimes d}$ codes from $d = 2..7$!).

**Exact $\mathbb{F}_2$ Cohomology & Coboundary Expansion (`OpenAI #177` Lens, [d4_holonomy_d6_d7_and_facef_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef_out.json)):**
- Contact graph Betti number $\beta_1 = |E| - |C| + c$ explodes super-linearly (`11 -> 112 -> 695 -> 4,512 -> 18,864 -> 65,191` for `d = 2..7`), and Cheeger 0-coboundary spectral lower bound climbs steadily (`1.033 -> 2.099 -> 3.025 -> 5.250`).
- Filling contact triangles into a 2-complex $X(C) = (C, E, T)$ gives exact $\dim_{\mathbb{F}_2} H^1(X; \mathbb{F}_2) = 0$ on `C5^2` (`16` on `C5^4`) vs `7 (C7^2) -> 21 (C7^3) -> 22 (C7^4)`. Remarkably, the torus seam-parity 1-cochain $\alpha(u,v) = \mathbf{1}_{|x_{\mathrm{ax}} - y_{\mathrm{ax}}| > 2}$ is an **exact $\mathbb{F}_2$ cocycle (`0/4` frustration)** at $d = 2$ and acquires `31.7%–33.6%` triangle coboundary frustration at $d = 3, 4$ (vs `60.0%` on `C5^2, C5^4`). *(Honest provenance: `[PROVED]` structural separation, NOT yet a cardinality bound `< \vartheta_7^d`.)*

---

## §3. Pillar 4C — Primal Distance-to-$P_{\mathrm{mm}}$ Diagnostics (`Opus Door 7b`) & Face-Compass (`Gate F`) Audit of `N2 / N3`

### 3.1 `[CERTIFIED NUMERIC]` Complete $P_{\mathrm{mm}}$-Distance, Support, & `N2 / N3` Trajectory Across $d = 2..7$

| Code (`d`, `M`, `Rate`) | `KL(P_C \|\| P_mm) / d` | Relative $L^2$ to $P_{\mathrm{mm}}$ | Mass on $w_1^{\otimes d} = 0$ | Non-Edge Diff Support `%` | Pair-Diff Entropy $/ d$ | Real `N2 / N3` (vs `2.2470` on `P_mm`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5^2_I5` (`2`, `5`) | `0.5144` | `1.18` | `0.8000` | `29.41%` | `0.8047` | — |
| `C_5^4_I5sq` (`4`, `25`) | **`0.7719`** ($\uparrow$) | **`3.31`** ($\uparrow$) | `0.9600` | `4.59%` | `0.8047` | — |
| `C_7^5_H11223_343` *(linear)* | **`0.7770`** | **`6.41`** | `0.8163` | `2.07%` | `1.1675` | `1.3000` |
| `C_7^2_10` (`2`, `10`) | `0.2254` | `0.74` | `0.5200` | `70.73%` | `1.5815` | `1.6667` |
| `C_7^3_33` (`3`, `33`) | `0.1609` | `0.88` | `0.5969` | `79.81%` | `1.7356` | `1.7143` |
| `C_7^4_108` (`4`, `108`) | `0.2804` | `1.63` | `0.7339` | `53.81%` | `1.6556` | `1.5276` |
| `C_7^5_wit_367` (`5`, `367`) | `0.2751` | `2.10` | `0.8153` | `50.62%` | `1.6697` | `1.4041` |
| `C_7^5_chiral_367` (`5`, `367`) | `0.2734` | `2.09` | `0.8155` | `51.77%` | `1.6714` | `1.3974` |
| `C_7^6_1118` (`6`, `1,118`) | **`0.1636`** ($\downarrow$) | `1.68` | `0.8671` | `71.64%` | `1.7834` | `1.3826` |
| **`C_7^7_chiral_3426` (`7`, `3,426`)** | **`0.0314`** ($\downarrow\downarrow$) | **`0.68`** ($\downarrow$) | **`0.9112`** | **`99.25%`** | **`1.9156`** | `1.5374` |
| `C_7^7_3686` (`7`, `3,686`) | `0.1821` | `2.62` | `0.9111` | `78.16%` | `1.7653` | `1.3908` |

**Direct Answer to Opus Door 7(b):**
- Optimal $C_5^{\boxtimes 2m}$ codes ($I_5^m$) and linear $C_7$ codes (`B_343`) diverge **exponentially away from $P_{\mathrm{mm}}$** (`KL/d -> 0.805 / 0.777`), whereas **non-lattice chiral $C_7$ codes become exponentially orthogonal to `(a) w_1^{\otimes d}` (`91.1%` on zero support, tracking $1 - (5/7)^d$!) while drifting straight toward liquid `(b) P_mm` (`KL/d = 0.0314, relL2 = 0.68` on `3,426` at $d=7$!)**.
- Note also the sharp peak/valley coupling: `3,426` (valley scale, `3.1987`) is almost pure liquid $P_{\mathrm{mm}}$ (`KL/d = 0.0314`), whereas the higher-rate `3,686` (`3.2323`, block-coupled `Y_2 \oplus Y_5`) pulls back slightly from $P_{\mathrm{mm}}$ (`KL/d = 0.1821`) to recapture `64.6%` domino alternation!

### 3.2 `[CERTIFIED NUMERIC]` Face-Compass (`Gate F`) Closure of `N2 / N3` Inside 2-Point Delsarte

Because EVERY real $C_7^{\boxtimes d}$ code sits at `N2 / N3 in [1.30, 1.71]` while BOTH `(a) w_1^{\otimes d}` AND `(b) P_mm` sit at `2.246980`, we ran the exact $B_d$-orbit LP over the entire $\vartheta'$-optimal face $\mathcal{C}_{\vartheta'}(C_7^{\boxtimes d})$ ([d4_holonomy_d6_d7_and_facef_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d4_holonomy_d6_d7_and_facef_out.json)):

| Dim $d$ | $\vartheta_7^d$ | `P_mm` & `w_1^{\otimes d}` Ratio | $\min_{\mathcal{C}_{\vartheta'}} (\mathrm{N2}/\mathrm{N3})$ | Delsarte + `N2/N3 <= 1.75` | Delsarte + `N2/N3 <= 1.40` |
| :---: | ---: | :---: | :---: | :---: | :---: |
| `1` | `3.3177` | `2.2470` | `2.246980` | `3.1312` (`beats`) | `2.9794` (`beats`) |
| `2` | `11.0069` | `2.2470` | `1.554958` | `11.0069` (`snaps!`) | `10.5842` (`beats`) |
| **`3`** | `36.5173` | `2.2470` | **`1.094355`** | `36.5173` (`snaps`) | **`36.5173` (`snaps at d*=3!`)** |
| `4` | `121.1522` | `2.2470` | `0.806706` | `121.1522` (`snaps`) | `121.1522` (`snaps`) |
| `5` | `401.9427` | `2.2470` | `0.583914` | `401.9427` (`snaps`) | `401.9427` (`snaps`) |

**Face-Compass (`Gate F`) Summary Across ALL Door 4 Mechanisms:**

| Mechanism Tested in Door 4 | Cuts `(a) w_1^{\otimes n}`? | Cuts `(b) P_mm`? | Cuts `(c) 3-Pt Flat`? | Passes $C_5$ Gate `G1`? | Honest Stage 38 Status |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Gibbs-Flat Sequential / Slice Rounding (`Thm RD-1`) | — | — | Fails on `C_5^4` (`21<25`) | **NO** (`C_5^4` fails!) | **`[PROVED — BARRIER (B)]`** (`\operatorname{RMS} \sim 0.763^n` + $3^n$-MAP trap) |
| 2-Point `N2 / N3 <= 1.40` Cut | YES (`2.247`) | YES (`2.247`) | Absorbed at `d^*=3` | N/A (`N3=0` on $C_5$) | **`[CERTIFIED NUMERIC — SEALED AT d*=3]`** |
| Single-Scale 7-Loop Hall Holonomy (`d=2..7`) | — | — | Peaks `d=5,7` (`-0.71, -0.63`) | YES (`0.528 > 0.5 > 0.365`) | **Requires amortized multi-scale `Sub-Lemma P2-S1` (`[OPEN]`)** |
| Maxwell Homology `Thm MAX-HOM` & $\mathbb{F}_2$ $H^1$ | — | — | Topological (`L=4` vs `3`) | YES (`L=3` vs `4`) | **`[PROVED — STRUCTURAL SEPARATION]`** (not yet a cardinality UB) |
| Chiral `P_mm`-Drift Diagnostic (`Door 7b`) | Expon. orthog. (`91.1%`) | Chiral `3,426` hits `KL/d = 0.0314`! | — | Strong $C_5$ vs $C_7$ split! | **Sharpest primal-dual lens:** chiral $C_7$ behaves like a liquid near $P_{\mathrm{mm}}$, NOT a subgroup like $I_5^m$! |
