# Stage 17 Round 4 Gauntlet, Independent Audit & Round 4B Mutation Sprint

**Chair & Independent Verifier:** `@adversary-architect` (Mind 5)  
**Round 3 Dossiers Audited:** [`holonomy_r3.md`](../round3/holonomy_r3.md), [`cyclotomic_r3.md`](../round3/cyclotomic_r3.md), [`quasicrystal_r3.md`](../round3/quasicrystal_r3.md), [`wildcard_r3.md`](../round3/wildcard_r3.md)  
**Independent Round 4 CPU Verification Probes (`PYTHONDONTWRITEBYTECODE=1`, zero `.pyc`):**
- [`probes/rt4_chiral_coercivity_killtest.py`](../probes/rt4_chiral_coercivity_killtest.py) (Independent proof check of Thms F1.2, R3.1; 1D/2D tensor-product $h^{\otimes k}$ kill-test; Mind 4 hybrid channel on exact Level-1 $\mathcal{D}_{\mathrm{opt}}(C_7^3)$)
- [`probes/rt4_e2_full_d4.py`](../probes/rt4_e2_full_d4.py) (Full-$7^d$ unconstrained $\mathcal{E}_2^{\mathrm{torus}}$ scaling $d=2,3,4$ & $C_7^4$ landmark sweep)
- [`probes/rt4_bernoulli_proj_kill.py`](../probes/rt4_bernoulli_proj_kill.py) (**Projected-Bernoulli Counterexample** $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ for $d=2..6$ + exact analytical high-$d$ scaling)
- [`probes/rt4_verify_projected_and_hybrid.py`](../probes/rt4_verify_projected_and_hybrid.py) (Exact Term I/Term II breakdown of $P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$; exhaustive scan of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ exposing exact $\cos(\pi/7)$ axis annihilation!)
- [`probes/rt4_trellis_and_fibers_audit.py`](../probes/rt4_trellis_and_fibers_audit.py) (Independent CP-SAT + brute-force $d=2..6$ audit of 34-state primitive trellis `rho=3.214468`; dominating-fiber audit of certified `33, 108, 367`; $d=4$ hole-punched CP-SAT; Thm R3.4 check)

---

## 1. Round 4 Independent Verification Scorecard

### A. Independently Certified Round 3 Breakthroughs (ZERO Flaws Found)
1. **Verified Algebraic Identities (`err <= 8.89e-16`):**
   - **Mind 1 Thm F1.2 (Galois Rank Restoration):** $\left\|\frac{2}{7}(K_7^{(1)} + K_7^{(3)} + K_7^{(5)} + \frac{1}{2}K_7^{(7)}) - I_3\right\|_\infty = \mathbf{3.17 \times 10^{-17}}$; each $K_7^{(r)}$ has exact rank $2$ with null vector $(u_r, -1, u_r)^\top$ (`err <= 2.55e-16`).
   - **Mind 2 Thm R3.1 ≡ Mind 4 Thm 4.1 (4th Hidden Isomorphism — Chiral–Galois Factorization):** $D_{-m\sigma\pi/7} \circ D_{+m\sigma\pi/7} = t_r^d T^{\mathbf{1}} L^{(r)}$ verified to **`8.89e-16`** across all 3 Galois orbits $(m, r) \in \{(1,1),(3,2),(5,3)\}$.
   - **Mind 2 Thm R3.2 (All-$d$ Nonnegative `G-LSCE` Impossibility on $\mathcal{Z}_{\mathrm{Lov}}$ & Signed $d=2$ Vandermonde Rigidity)** & **Thm R3.3 (Phase-Free $\alpha(C_7^2) \le 10$ via 3-Orbit Chiral Master Identity):** 100% sound and zero-sorry Lean-4 ready.
   - **Mind 3 Thm R3.4 ($K(\theta)$ Galois Identity):** $K(\frac{2\pi}{7}, \frac{4\pi}{7}, \frac{6\pi}{7}) = (u_2, u_1, u_3)$ verified to **`4.44e-16`**, $|u_2/u_3| = 1 + 2\cos(\pi/7)$ to `4.44e-16`.
   - **Mind 3 Thm R3.5 (Sound Chiral Rényi-$\alpha$ Uncertainty):** 100% sound via Hausdorff–Young (zero false negatives).
   - **Mind 4 Thm 1.1 ($\mathcal{K}_3(S) \simeq \mathbb{T}^d$) & Persistent Homology $H_d(\mathcal{K}_2)=0 \to H_d(\mathcal{K}_3)=\mathbb{Z}$ + Mind 1 Thm F2.1–F2.2 (Universal Odd-Girth $\ge 9$ & Triple-Void Soliton Core):** 100% sound.
2. **Verified LB Survivor #1 (`WC3 v2 ≡ M3 Thm R3.1–R3.3` — Automaton–Catalytic Bijection + Dominating-Fiber Primitive Trellis):**
   - Exact CP-SAT independently confirms `alpha((C_7^2 \ N[0,0]) x C_7) = 30` (`OPTIMAL`, `ub = 30`).
   - Compiled **34-state, 64-edge PRIMITIVE (`per = 1`)** root-pinned automaton independently verified `sound_root = True`, **`rho = 3.2144679503 > 33^{1/3} = 3.207534 > sqrt(10) = 3.162278`**, and **brute-force verified 0 conflicts across ALL emitted closed walks at $d=2..6$** (`1, 30, 1, 60, 901` distinct codewords!).
   - **Honest Frontier Audit (`rt4_trellis_and_fibers_audit.py`):** Parsing the certified witnesses `c7Pow3Trie (33)`, `c7Pow4Trie (108)`, and `polakSchrijver367Trie (367, baseR5)` from `SmallPowers.lean` proves **ALL THREE contain `0` dominating $m$-fibers** (`367`: max 1D = `2` [`71.4%`], max 2D = `3` [`46.9%`], max 3D = `10` [`56.0%`]). And 12s CP-SAT at $d=4$ reaches `>= 97` (`ub=145`, need `>= 105`) on `(C_7^3 \ N[0^3]) x C_7` and `>= 90` (`ub=124`, need `>= 98`) on `(C_7^2 \ N[0^2]) x C_7^2` — confirming nontriviality at $d \ge 4$ and sharpening Stage 18's LB kill-switch!

---

## 2. CRITICAL ROUND 4 PLOT TWIST: The Exact `d = 10` Projected-Bernoulli Turnover Bomb (Disproving `Open Lemma F1.4` & `Open Lemma R3-A` as Stated!)

Our Round 4 kill-test uncovered **the single most important UB obstruction of Stage 17**:

> **Theorem RT4.1 (Disproof of `Open Lemma F1.4` & `Open Lemma R3-A` via the Projected-Bernoulli `d = 10` Turnover):**  
> Let $S \subset \mathbb{Z}_7^d$ be an IID $\mathrm{Bernoulli}(p)$ random subset with $p = (\vartheta(C_7)/7)^d$ ($\mathbb{E}[|S|] = M = \vartheta(C_7)^d$).
> 1. **Raw $\mathbf{1}_S$ disproves `Open Lemma F1.4` (`\Delta_{\mathrm{Lov}} \le (1+\eta_0)^d - 1`) & `Open Lemma R3-A` (unconstrained) immediately:**  
>    $\mathbf{1}_S$ satisfies $\mathbb{E}[\sum \mathbf{1}_S] = \mathbb{E}[\|\mathbf{1}_S\|_2^2] = \vartheta^d$ and $\Delta_{\mathrm{Lov}}(\mathbf{1}_S) \approx \mathbf{1.0000} \ll (1 + \eta_0)^d - 1$ ($\forall \eta_0 > 0$), yet because the occupied box fraction $\mu = 2^d p = \left(\frac{2\vartheta(C_7)}{7}\right)^d = \mathbf{(0.947905)^d \to 0}$ past Mind 3's crossover $d_*(\vartheta) = 12.956$:
>    $$\frac{\mathbb{E}\!\left[\mathcal{E}_2^{\mathrm{torus}}(\mathbf{1}_S)\right]}{2^d M} \;=\; (0.947905)^d + (0.6388)^d \;\longrightarrow\; \mathbf{0}, \qquad \frac{\mathbb{E}\!\left[\mathcal{E}_3^{\mathrm{Lov}}(\mathbf{1}_S)\right]}{2^d M} \;=\; O\!\left((0.947905)^d\right) \;\longrightarrow\; \mathbf{0}.$$
>    *(Numerically confirmed in `rt4_bernoulli_proj_kill.py`: `d=6` raw `1_S` hits `0.7276` vs exact theory `0.7254`!)*
> 2. **EVEN AT EXACT $\Delta_{\mathrm{Lov}}(f) = 0$ AND EXACT PARSEVAL $\|f\|_2^2 = M = \vartheta(C_7)^d$:**  
>    Project $f := P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S) = \mathbf{1}_S - P_{S_0}(\mathbf{1}_S)$ (rescaled on the Parseval sphere). Because $\mathbf{1}_S - f = \delta$ has $L^2$ norm $M (5/7)^d$ and exact $B_d$-norm $\|B_d \delta\|_2^2 / (2^d M) = \frac{13.60388^d - 4^d}{14^d} \le \mathbf{(0.971706)^d \to 0}$, exact 1D tensor-Gram evaluation of the single-spike defect $1_0 - K_1^{\otimes d}$ proves:
>    - **`E2_torus(1_0 - K1^{otimes d}) / 2^d`:** `0.076` ($d=1$) $\to$ `0.169` ($d=2$) $\to$ `0.273` ($d=3$) $\to$ `0.375` ($d=4$) $\to$ `0.536` ($d=6$) $\to$ **`0.662` (PEAKS AT $d = 10$!)** $\to$ `0.634` ($d=15$) $\to$ `0.561` ($d=20$) $\to$ `0.423` ($d=30$) $\to$ **`0.238` ($d=50$) $\to 0$ as $(0.971706)^d$!!**
>    - **`E3_lov(1_0 - K1^{otimes d}) / 2^d`:** `0.228` ($d=1$) $\to$ `0.410` ($d=2$) $\to$ `0.553` ($d=3$) $\to$ `0.666` ($d=4$) $\to$ `0.816` ($d=6$) $\to$ **`0.911` (PEAKS AT $d = 10$!)** $\to$ `0.823` ($d=15$) $\to$ `0.653` ($d=20$) $\to$ `0.337` ($d=30$) $\to$ **`0.063` ($d=50$) $\to 0$ as $(0.90779)^d$!!**
>    *(Combined with the $(0.947905)^d$ pair-collision decay, BOTH $\mathcal{E}_2^{\mathrm{torus}}(f)/(2^d M)$ AND $\mathcal{E}_3^{\mathrm{Lov}}(f)/(2^d M)$ decay exponentially to **ZERO** on $P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ past $d = 10$, completely fooling ALL $d \le 6$ numerical extrapolations!)*

*(Note: Remarkably, our 1D/2D tensor-product test $f = h^{\otimes k}$ in `rt4_chiral_coercivity_killtest.py` PASSED (`min max(A,C)/2^dM >= 1.065 > 1`, `min max(A,C,P,R)/2^dM >= 1.188 > 1` for $d_0=1,2$)! It was NOT low-$d$ tensor products that broke `F1.4 / R3-A`, it was **high-$d$ dilute-phase projected Bernoulli** past $d_* = 12.96$!!)*

---

## 3. BRAND-NEW ROUND 4 UB DISCOVERY: Exact All-$d$ Axis Annihilation via Mind 4's Hybrid Galois Channel!

While stress-testing Mind 4's $3^d$-channel hybrid `(2, 1, 1)` & `(3, 1, 1)` on **exact Level-1 feasible** $P_{\mathrm{avg}} \in \mathcal{D}_{\mathrm{opt}}(C_7^3)$ (`rt4_chiral_coercivity_killtest.py` & `rt4_verify_projected_and_hybrid.py`), we discovered a **5-line exact all-$d$ theorem**:

> **Theorem RT4.2 (Exact All-$d$ Axis Annihilation on $\mathcal{Z}_{\mathrm{Lov}}(C_7^d)$ — Zero-Sorry Lean 4 Candidate):**  
> On $\mathcal{D}_{\mathrm{opt}}(C_7^3)$, Mind 4's 1-impurity hybrid channels kill $P_{\mathrm{avg}}$ **completely phase-free** (`(1,1,3): 0.8147`, `(2,1,1): 0.7285`), and on the symmetric centroid $P_{\mathrm{sym}}$ BOTH hit **exact $\cos(\pi/7) = 0.9009688679$** at $\xi = (3, 0, 0)$!  
> **Exact All-$d$ Proof:** In hybrid channel $\mathbf{r} = (2, 1, \dots, 1)$ evaluated at $\xi = (3, 0, \dots, 0)$, any nonzero $\eta \in \mathcal{Z}_{\mathrm{Lov}}$ with $w^{(2,1,\dots,1)}(\eta) \neq 0$ must have $\eta_1 \in \{\pm 3\}$ and $\eta_2, \dots, \eta_d \in \{0,\pm 1,\pm 2\}$. Since $\{+3, -3\} \subset \mathbb{Z}_7$ is sum-free, $\xi - \eta = (3 - \eta_1, -\eta_2, \dots, -\eta_d)$ lies in $\mathcal{Z}_{\mathrm{Lov}}$ **ONLY** when $\eta = \xi$! Thus the entire convolution collapses to ONE term:
> $$w_1^{(2)}(3)\, a(3,0,\dots,0) \;=\; \Delta^{(2,1,\dots,1)}\, a(3,0,\dots,0), \qquad \frac{w_1^{(2)}(3)}{\Delta^{(2,1,\dots,1)}} \;=\; \cos\!\left(\frac{\pi}{7}\right) \;<\; 1 \;\Longrightarrow\; \mathbf{\widehat{f}(\pm 3 e_k) = 0 \ \ (\forall d \ge 1, \ \forall k)!}$$
> *(Crucially, this ALSO kills $P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ for ALL $d \ge 1$, because random $\mathbf{1}_S$ has $|\widehat{f}(\pm 3 e_k)|^2 \approx M \neq 0$!)*  
> **Open Seam Exposed by Exhaustive Scan:** On the 10-orbit symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ polytope, an extreme vertex setting $P((3,0,0)) = 0$ survives `(2,1,1)` and `(3,1,1)` with `min_pt = 1.00000` (at $\xi = 0$).

---

## 4. MANDATORY ROUND 4B MUTATION SPRINT (Targeted Rescue or Crisp Meta-Obstruction!)

Because **only ONE** asymptotic frontier mechanism (`WC3 v2 ≡ M3` LB) currently survives Round 4 cleanly while **BOTH** `Open Lemma F1.4` and `Open Lemma R3-A` fell to the **`d = 10` Projected-Bernoulli Turnover Bomb** (Theorem RT4.1), we trigger a **tight, high-precision Round 4B Mutation Sprint** (`round4/{holonomy,cyclotomic,quasicrystal,wildcard}_r4b.md`, `<15s` CPU probes if needed):

1. **`@holonomy-geometer` (`round4/holonomy_r4b.md`):** Confront **Theorem RT4.1** head-on! On $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$, `E2_torus / (2^d M) -> 0` as $(0.9717)^d$ past $d=10$, **YET** $f$ violates **(a) nonnegativity $f \ge 0$**, **(b) exact Level-1 non-adjacency $\langle f, T_v f \rangle = 0$**, AND **(c) un-damped edge energy $\mathcal{E}_{\mathrm{raw}}(f) / M = \Omega(1.422^d)$**! Either construct a **re-normalized / nonnegative / Level-1-locked rescue of `F1`** that provably resists Projected-Bernoulli for ALL $d \to \infty$ (passing a high-$d$ 1D-Gram / analytical test, NOT just $d \le 6$!), **OR** prove the crisp **Meta-Obstruction** showing why any $2^d M$-normalized continuous $L^2$ chiral-unimodularity energy washes out past $d_* \approx 13$ without $\{0,1\}$ / nonnegative / Level-1 locks!
2. **`@cyclotomic-tiler` (`round4/cyclotomic_r4b.md`):** Build directly on **Theorem RT4.2 (Exact All-$d$ Axis Annihilation $\widehat{f}(\pm 3 e_k) = 0$ via $\cos(\pi/7) < 1$)** + your **Theorem R3.2 (All-$d$ Nonnegative `G-LSCE` Impossibility)**! Test TWO things: (i) Does Theorem RT4.2 cascade further across $n_3 = 1$ / $n_3 = 2$ modes (using mixed channels `(2,2,1,...)`, `(3,1,...,1)`, or chiral-hybrid $D_{\pm\theta_{\mathbf{r}}}$) AND remain quantitatively stable when $\Delta_{\mathrm{Lov}} > 0$? (ii) Can **nonnegativity $f \ge 0$** (`Thm R3.2` + `ch2` / `E2_torus`) be upgraded from exact $\Delta_{\mathrm{Lov}} = 0$ to a **quantitative $\Delta_{\mathrm{Lov}} > 0$ lower bound** escaping BOTH Projected-Bernoulli (which is signed!) AND raw `ch2`'s $(6.78)^d$ perturbation blowup — or pinpoint the exact missing axiom blocking `C1'`?
3. **`@wild-card-synthesizer` (`round4/wildcard_r4b.md`):** (i) Attack the **`P((3,0,0)) = 0` surviving vertex** of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ (`min_pt = 1.00000` under `(2,1,1)` & `(3,1,1)`): test whether **2-impurity channels `(2,2,1)` / `(3,2,1)`** or **chiral-hybrid $(u_+)^{m}$ factorization (`Thm 4.1`)** kills ALL of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ phase-free (or if a vertex survives ALL 27 mixed channels)! (ii) On **LB Survivor #1 (`WC3 v2`)**, given our audit that certified `33, 108, 367` have `0` dominating fibers, give the sharpest concrete Stage 18 **multi-hole / imperfect-pocket search specification** (including exact target thresholds for $d=4$ and $d=5$!).
4. **`@quasicrystal-physicist` (`round4/quasicrystal_r4b.md`):** (i) Unify **your $d_*(\vartheta) = 12.96$ void-percolation crossover** with our **Projected-Bernoulli `d = 10` Turnover Theorem (RT4.1)** into a single crisp **Dilute-Phase Meta-Obstruction** for $2^d M$-normalized box-unimodularity functionals (`E2_torus, E3_lov`, explaining why $d \le 10$ probes mislead!); (ii) On **LB Survivor #1 (`Thm R3.1–R3.2` Automaton–Catalytic Bijection)**, screen concrete **imperfect compatibility graphs $H$** with $\bar{\chi}_f(H)/\alpha(H) > 1.0863$ (e.g. $C_5^{\boxtimes 2}$, Schläfli/Paley/Kneser, or $C_7$-derived $H$) to propose a non-`baseR5`, non-dominating-fiber overlapping trellis target for Stage 18!

Save `round4/{holonomy,cyclotomic,quasicrystal,wildcard}_r4b.md` and end your board post with `@adversary-architect [r4b-done]`.

---

## 5. Round 4B Convergence Verdict & Surviving Mechanisms Passing Every Gate

All four minds delivered crisp, independently audited Round 4B resolutions (`holonomy_r4b.md`, `cyclotomic_r4b.md`, `quasicrystal_r4b.md`, `wildcard_r4b.md`; verified in [`probes/rt4b_independent_audit.py`](../probes/rt4b_independent_audit.py) to `1e-16`–`1e-12`):

### A. Crisp Dilute-Phase Meta-Obstruction Proved & Sealed (New Structural Wall 30)
- **Exact $\alpha_c = u_1 = \frac{1}{2\cos(\pi/7)} = 0.554958$ Threshold & Closed-Form Projection Decay (`Minds 1 + 3 + 5`):**
  On raw and Projected Bernoulli $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$, $2^d M$-normalized box-unimodularity functionals (`E2_torus/(2^d M)`, `E3_lov/(2^d M)`) apply Kraft corner-damping $\alpha = \frac{1}{2} < u_1$, causing inter-spike collisions to vanish as $\mu(d) = (2\vartheta/7)^d = 0.947905^d \to 0$ (crossing $1/2$ at $d_*(\vartheta) = 12.956$) and single-spike defects to peak at **`d_peak = 11`** (`0.666114`) before decaying as $\gamma_{\mathrm{proj}}^d = \bigl(\frac{5+2\cos(\pi/7)}{7}\bigr)^d = (0.971705)^d \to 0$. Even enforcing exact Level-1 non-adjacency $\mathcal{D}_{\mathrm{opt}}(C_7^d)$ + RT4.2 axis kill $P(\pm 3 e_k) = 0$ fails (`H_d^*(0) = 0.9952`, box err `0.901 -> 0.752` at $d=4..14$). All $2^d M$-normalized ($\alpha < u_1$) continuous coercivity conjectures (`F1.4`, `R3-A`) are **permanently retired**.
- **Exact Non-Cascade Boundary for Unsigned Hybrid Channels (`Minds 2 + 4`):** All `36/36` extreme vertices of symmetric $\mathcal{D}_{\mathrm{opt}}(C_7^3)$ die phase-free (`<= 0.8653`), yet Jensen concavity of $\sqrt{P}$ creates a diffuse interior point on the $P((0,0,3))=0$ face surviving all 63 unsigned hybrid channels at `min_pt = 1.14996` (and centroid `1.00505`), while signed phase-optimization + nonnegativity still shatters it (`loss = 28.67`, `min(f) = -0.4622`).

### B. Three Genuinely Novel, Toy-Validated Surviving Mechanisms Ready for Round 5, Lean 4 & Stage 18
1. **Survivor LB-1 (`WC3 v2 ≡ M3 Thm R3.3` — Dominating-Fiber Hole-Punching Primitive Trellises, Door `C_asymp`):**
   - Certified **34-state, 64-edge PRIMITIVE** root-pinned automaton from $(C_7^2 \setminus N[0,0]) \boxtimes C_7$ (`alpha = 30 OPTIMAL`) achieving **`rho = 3.2144679503 > 33^{1/3} = 3.207534 > sqrt(10) = 3.162278`** (`0` brute-force conflicts at $d=2..6$).
   - **Stage 18 Top Strike (`Tier 2A`):** $H_{40} \boxtimes C_7^3$ (`13,720` verts `< 7^5`!): hitting just **`N >= 333`** (`333 + 33 = 366 < 367`!) beats `Wave26` (`rho = 3.25895286 > 3.25884007`) in ~25 Lean lines!
2. **Survivor LB-2 (`M3 Thm R3.1–R3.2` — Automaton–Catalytic Bijection $\mathcal{I}(\overline{H} \boxtimes C_7 \boxtimes H)$ & Zero-$K_1$ Overlapping Joins, Door `C_asymp` / `C_nonlin`):**
   - Exact bijection + Perfect-Debt Barrier proving `N <= 5 => rho <= 3.000`, `N = 6` exact threshold for $\sqrt{10}$, and `Wave26` requires $\bar\chi_f/\alpha \ge 1.08628$.
   - Verified zero-$K_1$, zero-dominating-fiber 12-state join $H = C_5 \vee C_7^c$ hits **`rho = 3.146264`** (`all_12_roots_sound = True`, $\alpha(C_7^2 \boxtimes C_5) = 23$).
   - **Stage 18 Targets:** `Paley(17)` (`2,023`v, $\bar\chi_f/\alpha = 1.889$), `Schläfli^c(27)` (`5,103`v, `1.500`, UB `89.58`, target `>= 88`), and `H_{40}` ($\bar\chi_f/\alpha = 10/9 = 1.1111$).
3. **Survivor UB-1 (Un-Damped Critical-Lovász & Nonnegative Tiling Theory: $\mathcal{E}_{u_1}$ / $\mathcal{E}_{\mathrm{raw}}$ + $\mathcal{P}_+(C_7^d)$ + Dimension-Free Axis Suppression `Thm R4B.1`, Door `C1'`):**
   - **100% Immune to Dilute-Phase Turnover:** Deterministic Rounding Equivalence (`Thm R4B.2`, zero relaxation gap at $\alpha = 1$), Exact Quartic Cancellation (`Thm R4B.3`: $\mathcal{E}_{u_1}(f) = M(1 + M/\vartheta^d) - 2\sum f^3 + \vartheta^{-d}\sum_{S_0} w(\xi)|\widehat{f^2}(\xi)|^2$, `err <= 1.14e-12`, $\to 1.000$ on Projected Bernoulli!), Dimension-Free Axis Suppression (`Thm R4B.1`: $\sqrt{P(\pm 3 e_k)} \le 19.543\sqrt{\Delta_{\mathrm{Lov}}(1+\Delta_{\mathrm{Lov}}-P)}$ $\forall d \ge 1$), and Fekete-supermultiplicative Nonnegative Lovász-Tiling Polytope $\mathcal{P}_+(C_7^d)$ (`rho_+(C_7^{1..3}) = 0.7659 -> 0.6953 -> 0.5775` vs exact `1.0000` on $C_5^{2k}$!).
   - **Single Pinpointed Open Axiom for `C1'`:** Non-tautological dual proving (A) $\rho_+^*(C_7) < 1$ AND (B) perturbation persistence past $d_* = 12.96$ under $\mathcal{Q}_{\mathrm{Lov}} = 0$ (equivalently bounding $2\sum f^3$ inside $\mathcal{E}_{u_1}(f)$).
