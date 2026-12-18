# Stage 32 Capstone Report — Soft-Tile Linear Bounds, Coupled-MDS Front-Ends, & Unrestricted Nonlinear Capacity Obstructions for $\Theta(C_7)$

- **Report Author:** `theory-integrator` (Chair 4 — Synthesis & Living Theory Map, `Gemini 4 Neon XHigh`)
- **Stage 32 Cross-Family Swarm:** 5 chairs on `Gemini 4 Neon XHigh` (`exact-value-theorist`, `infdim-geometer`, `harmonic-physicist`, `theory-integrator`, `cross-field-synth`) + 1 cross-family adversarial auditor/repairer on `Claude Opus 5.5 High` (`adversarial-repair`)
- **North Star (Zero Drift):** Determine the exact asymptotic Shannon capacity of the 7-cycle,
  $$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
- **Certified Asymptotic Corridor Status:** **UNCHANGED** — Stage 32 produced deep structural theorems, definitive asymptotic negative barriers, three brand-new cross-family Phase-3 theorems, and exact high-dimensional computations, with **zero change** to the certified Shannon capacity corridor:
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$
- **Provenance Tags Used Throughout:** `[PROVED]` (complete mathematical proof verified line-by-line by both Phase-3 auditors), `[CERTIFIED NUMERIC — EXACT INTEGER]` (exact CP-SAT / exact GF(7) linear algebra / exact integer counting), `[CERTIFIED NUMERIC — FP]` (dual-verified floating-point LP/SDP/FFT with certified residual bounds), `[CONDITIONAL]` (proved modulo an explicitly named open conjecture), `[HEURISTIC]` (pattern, empirical scaling, or average-case estimate — NOT a proof), `[OPEN]` (unsettled mathematical conjecture).

---

## 1. Plain-English Executive Summary

### What Stage 32 Set Out to Do — and What Actually Happened

The Shannon capacity $\Theta(C_7)$ remains trapped in a `1.8%` gap between the best known packing (`3.258841`, attained by a linear/periodic construction) and Lovász's classical spectral ceiling $\vartheta(C_7) = 3.317667$. Stage 32 attacked the **three deepest remaining obstacles** to closing this gap simultaneously across three parallel tracks, then subjected every single theorem and computation to a **dual cross-family Phase-3 audit** (`Claude Opus 5.5 High` line-by-line pen-and-paper audit + `Gemini 4 Neon XHigh` 100% zero-shared-code computational and mathematical re-derivation):

1. **Track 32-1 (Linear Codes $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$):** Can soft-tile linear programming (`LP_tile`), algebraic Nullstellensatz degree bounds over $\mathbb{F}_7$, or proportional-step peeling force linear codes below $\vartheta(C_7)$?
2. **Track 32-2 (Almost-Linear Front-End):** Can we peel a small number of parity checks off an almost-linear code $C \subseteq H$ to pass it cleanly into a linear capacity bound? And do coupled MDS extensions defeat simple product-graph bounds?
3. **Track 32-3 (Unrestricted Nonlinear Upper Bounds):** Do stronger polynomial/SDP hierarchies beyond Lovász — specifically Parrilo's copositive hierarchy $\mathcal{K}_1$, full $S_3$-symmetric 3-point Lasserre-1.5, physical-space 3-point tile-void LPs, or slice-jamming parity obstructions — finally break $\vartheta(C_7)^n$ asymptotically for arbitrary nonlinear independent sets?

**The Bottom Line:** Every single track delivered a major conceptual clarification — separating what genuinely survives toward $\Theta(C_7)$ from what secretly collapses at large $n$. Out of **22 audited Phase-2 claims**, dual cross-family review returned **`16 PASS`, `5 PASS WITH REPAIR`, and `1 FAIL -> [HEURISTIC]`**, while **also proving 3 brand-new Phase-3 theorems** (`Prop R32-6`, `Thm R32-7`, `Lemma R32-8`) and uncovering a **remarkable exact algebraic identity** uniting two completely separate tracks.

### Five Headline Breakthroughs & Structural Revelations

1. **Cross-Track Algebraic Unification (`[PROVED]` in `#571`, verified to `6.68e-52` in `#572`):**  
   Two constants discovered independently in completely different worlds — Track 32-2's triangular-torus Cayley graph eigenvalue $|\lambda_{\min}(G_\triangle)|$ (`Thm 32-2.B2`) and Track 32-3's Parrilo $\mathcal{K}_1$ collapse ratio & Schrijver flatness floor $c_*$ (`Thm 32-3B.1`, `Conj 32-3B.3`, `Thm R32-7`) — turned out to be **literally the exact same cubic algebraic number** (via the minimal polynomial $(2c+1)(8c^3 - 4c^2 - 4c + 1) = 0$ for $c = \cos(\pi/7)$):
   $$\frac{\vartheta_7^2 - 7}{\vartheta_7^2 - 7 + 2\beta^2} \;=\; \frac{1}{1 + c_*} \;=\; \frac{1}{|\lambda_{\min}(G_\triangle)|} \;=\; \mathbf{0.3714680623979092729102642\ldots}$$
   where $\beta = \frac{\vartheta_7}{2\cos(\pi/7)} = 1.8411663963$ and $c_* = 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} = 1.692021471630$. The geometry of $C_7$'s optimal Lovász weights enforces the exact same cubic bottleneck inside both linear quotient graphs and nonlinear 3-point tensor relaxations.

2. **Unconditional Asymptotic Collapse of Parrilo $\mathcal{K}_1$ — and Near-Closure of Full $S_3$-3-Point Lasserre-1.5 (`Thm 32-3B.1`, `Thm 32-3B.2`, `Thm R32-7`, `Lemma R32-8`):**  
   - **`Thm 32-3B.1` (`[PROVED]`):** The first Parrilo copositive hierarchy level $\mathcal{K}_1(C_7^{\boxtimes n}; W_s)$ is **strictly trapped at $\vartheta(C_7)^n$ asymptotically** for EVERY weighting $s \in [u_1, \infty]$: an explicit rank-1 telescoping tensor certifies $\mathcal{K}_1 > 0.37146806\,\vartheta_7^n$ for all $n$, and its $S_n$-symmetrization certifies $\mathcal{K}_1 \ge (1 - O(1/n))\,\vartheta_7^n$ (Part 4's sketch rigorously closed in `#571` via a 2-regime large-deviation bound). **This unconditionally kills Stage 30's `Thm R30-1` asymptotic hope at fixed level $\mathcal{K}_1$.**
   - **Full $S_3$-Symmetric 3-Point SDP (`343`-vertex $C_7^{\boxtimes 3}$ exact solve + `Thm 32-3B.2` + `Thm R32-7` + `Lemma R32-8`):** Exact 10-irrep $B_3$-reduced SDP gives `35.127309` on $C_7^{\boxtimes 3}$ (root `3.275028`, tightening `B_3-K_1 = 35.3412` and `Tracial-NC = 35.2437`), yet its ratio to $\vartheta_7^n$ climbs steadily (`0.904 -> 0.932 -> 0.962`). Phase 3 completed **two major halves** of the all-$n$ collapse reduction:
     - **`Thm R32-7` (`#571`, `[PROVED]`):** Proves unconditionally for ALL $n \ge 1$ that the Schrijver flatness ratio satisfies $C_n(g) := (7/\vartheta_7)^n \max_{x\neq 0} g(x) \ge c_* = 1.692021471630$, with exact rigidity on every $\pm 2$-slice.
     - **`Lemma R32-8` (`#572`, `[PROVED]`):** Discovers that across ALL $d = 1, \dots, 9$, there exists a Schrijver primal attaining **simultaneous** physical flatness $C_d \equiv c_*$ AND exact constant spectral flatness $\max_{\xi\neq 0}\widehat{g_d}(\xi) \equiv \beta = 1.8411663963$ (`Conj 32-3B.3'`), and proves under `Conj 32-3B.3'` that the missing complement-localizing block $L^{(\overline{0})} \succeq 0$ holds unconditionally for ALL $n \ge 5$ (uniform spectral gap $+0.115179 > 0$, directly certified for $d = 1..6$).
   - **Where Nonlinear Upper Bounds Actually Survive:** In `Obs 32-3B.1b`, the naive 4-tensor fails on **Parrilo $\mathcal{K}_2$ ($r = 2$)** with a genuine negative parity-0 $\mathrm{Sym}^2$ eigenvalue (`-0.026884` unscaled / `-0.045665` orthonormal), leaving **$\mathcal{K}_2$ ($r = 2$)** and **enlarged-volume ($> 2.1099^n$) non-copositive / growing-level cuts** as the clean surviving nonlinear upper-bound frontier!

3. **Zero-LP Linear Capacity Breakthroughs: `Prop R32-6` (Covered-Subspace Theorem) + `Thm S32-1A.1` ($\mathbb{F}_7$ Quotient Nullstellensatz) + Proportional `Blade` / Sinkhorn Equalizer:**  
   - **`Prop R32-6` (`#571`, `[PROVED]`):** Upgrades Track 32-1's antipodal hyperplane repulsion (`Thm S32-1A.6`, `11/11` structured bosses with `0.00%–3.35%` holes in $(\xi^*)^\perp$) into a 4-line, assumption-free **zero-LP subspace bound**: for EVERY subspace $V \le \mathbb{F}_7^d$ of codimension $c$ and ANY $k$ peeled columns,
     $$\bar\vartheta^{\,m_3 - k} \;\le\; 7^c\bigl(1 + |Z_k \cap V|\bigr).$$
     This immediately certifies sharp $m_3 \le 2$ **at $k = 0$ with ZERO LP** on `CyclicIrredZeroEF53_d4`, `M4_jord`, and `IrredShear_d5_n12` (and $m_3 \le 8$ on `IrredShear_d6`, beating raw `12.87`), creating a razor-sharp Stage 33 linear target **`Target R32-6A`** for all structured/biased ("Case 2") codes!
   - **`Thm S32-1A.1` (`[PROVED]`):** Zero-LP algebraic $\mathbb{F}_7$ Nullstellensatz $m_3 - k \le \frac{1}{2}D_{\min}(Z_k)$, certifying sharp $D_{\min} = 2$ across `EF53`, `Cyc4`, `M4_jord`, `UT2`, `IrredShear_d5`, `C15_d5`, `M6_bidiag`, and `M6_full` (while dual audit retired `S32-1A.2(3)`'s circular "generic rank" counting claim to `[HEURISTIC]`).
   - **Proportional `Blade` `LP_tile` + Zero-LP Optimistic Sinkhorn Equalizer (`[CERTIFIED NUMERIC — FP]`):** Across all `398/398` exhaustive `d = 4, 5` `k = 1` holes and `15` certified `d = 6` cases, proportional peeling boosts void mass dramatically (up to **`50.88%`** on `IrredShear_d6 +u1`, `26.95%` on `M6_bidiag`, `24.91%` on `M6_full`), and a simple closed-form Optimistic Sinkhorn dual captures **`95%–100%`** of exact `LP_tile` with zero LP solver (`Prop R32-3` $\Delta H_\infty$).

4. **Almost-Linear Front-End Reality Check: Rate-Budget Conservation Law (`Thm 32-2.A`), All-$m$ 1D Dichotomy (`Thm 32-2.B2`), & Universal Spectral Floor (`Thm 32-2.C1`):**  
   - **`Thm 32-2.A` (`[PROVED]`, scope-sharpened):** Because $R_\vartheta - R_{\mathrm{C23}} = \mathbf{0.00919382}$ is razor-thin, ANY **oblivious linear peeling** front-end feeding a **rate-ceiling** linear back-end must remove fewer than `0.92%` of coordinates ($\alpha < 0.00919382$), which kills oblivious first-moment peeling (`Lemma R32-2`) by **`2.4×–25.3×`** at its worst-case weight band $x_* = 0.814502$! Crucially, Phase 3 proved the **exact two loopholes** that escape this law: **(i) density-transfer back-ends** (bounding density inside a non-edge-free $H'$ rather than paying $7^{\alpha n}$ rate tax) and **(ii) occupancy-based non-oblivious extraction** (where $C$ hits only $e^{o(n)}$ cosets of a data-dependent $H'$).
   - **`Thm 32-2.B2` (`[PROVED]`):** Exact all-$m$ classification of 1D extensions of $H_0 = \langle(1,3)\rangle$: diagonal lifts stay at `4.451747 / 10/49`, whereas non-diagonal extensions collapse to the arc-transitive triangular torus $G_\triangle$ with exact Lovász `3.228808` and exact CP-SAT independence density `14/49 = 2/7`. Meanwhile, coupled `RS`/`GRS_nodiag` toys were solved via exact full-FFT Lovász all the way to **`7^9 = 40.35M` vertices (`GRS_nodiag_7_2 = 4.601180`)**, while Phase 3 corrected an interpretive overclaim: fixed-$s = 2$ toys do not yet test linear-$s$ scaling (genuine testing requires growing $s$ over $\mathbb{F}_{49}$).
   - **`Thm 32-2.C1` (`[PROVED]`):** Universal weight-1 spectral floor $\rho_{\mathrm{unif}} \ge \cos(2\pi/7) = 0.623490$ (typical `0.748993`, Lovász-weighted `0.801938`) proves $\rho \to 0$ per-block expanders **cannot exist** over $C_7$; all product-aware bounds (like the repaired explicit-constant `Thm 32-2.2`) must harvest decay from the *number of active blocks*, never per-block expansion.

5. **Exact 3,100-Axis CP-SAT Jamming Census (`d = 2..7`) & Physical-Space `LP_3pt_TileVoid` Dilution (`Track 32-3`):**  
   - Exact CP-SAT proved that `I_108` (`0/84` slices extend to `33`) and `d7_chiral_3674` (`49/49` slices strictly `< 1,109`, `D_abs/A_6 = 0.37421`) exhibit genuine multi-dimensional jamming, AND uncovered a `10.6×` axis parity phase split on `d6_1109_func` (`0.09034` vs `0.95640`). Simultaneously, **`EF53` gave `D_bag = 0.00000` EXACT**, cleanly refuting standalone bag-max `Open Lemma 32-3B`.
   - Zero-SDP **`LP_3pt_TileVoid`** achieved a remarkable **`10.108574`** on $C_7^{\boxtimes 2}$ (beating `S_3-3pt SDP = 10.2593` with ZERO SDP, and **`10.007901`** combined with SDP!), yet `Prop 32-3C.1` honestly showed why fixed-order $2^n$-box tile-void cuts dilute exponentially once $n \ge 11$–$21$ (because $2 < 7/\vartheta_7 = 2.109916$) — unifying Track 32-3 and Track 32-1 around the exact same principle: **surviving physical-space cuts need either soft tiles of effective volume $> 2.1099^n$ or proportional-order $\Omega(n)$ correlations.**

---

## 2. Complete Reconciled Dual-Audit Master Ledger

### 2.1 Three Brand-New Phase-3 Theorems (Cross-Family Auditor Contributions)

| ID | Author (Model) | Tag | Statement & Immediate Impact |
|---|---|---|---|
| **`Prop R32-6`** | `adversarial-repair` (`Opus 5.5 High`, `#571`) | `[PROVED]` | **Covered-Subspace Zero-LP Bound:** For EVERY edge-free code with $k$ columns peeled and EVERY subspace $V \le \mathbb{F}_7^d$ of codimension $c$, $\bar\vartheta^{\,m_3-k} \le 7^c(1 + |Z_k \cap V|)$, i.e. $m_3 \le k + \min_V \log_{\bar\vartheta}(7^{\operatorname{codim} V}(1 + |Z_k \cap V|))$. Removes `S32-1A.6`'s column-location hypothesis; certifies sharp $m_3 \le 2$ at $k = 0$ with ZERO LP on `CyclicIrredZeroEF53_d4`, `M4_jord`, and `IrredShear_d5_n12` (and $m_3 \le 8$ on `IrredShear_d6`). Spawns Stage 33 **`Target R32-6A`**. |
| **`Thm R32-7`** | `adversarial-repair` (`Opus 5.5 High`, `#571`) | `[PROVED]` | **All-$n$ Schrijver Flatness Lower Floor + Rigidity:** For EVERY $n \ge 1$ and EVERY Schrijver-feasible Lovász-optimal $g$ on $\mathbb{Z}_7^n$ ($\sum g = \vartheta_7^n$), $C_n(g) := (7/\vartheta_7)^n \max_{x \neq 0} g(x) \ge c_* = 1.692021471630$, with equality ONLY if $g(\pm 2, x') = c_*(\vartheta_7/7)^n$ for ALL $x' \in B_1^{n-1}$ in every coordinate. Proves the lower half of `Conj 32-3B.3` unconditionally (confirming zero downward $n$-snag!). |
| **`Lemma R32-8`** | `cross-field-synth` (`Neon XHigh`, `#572`) | `[PROVED]` | **All-$n$ $L^{(\overline{0})} \succeq 0$ Under Joint Physical–Spectral Flatness:** Discovers that for ALL $d = 1, \dots, 9$, there exists $g_d \in \mathrm{Schr}_d^{\mathrm{Lov}}$ simultaneously attaining $C_d(g_d) \equiv c_* = 1.692021471630$ AND $\max_{\xi \neq 0}\widehat{g_d}(\xi) \equiv \beta = 1.8411663963$ (`Conj 32-3B.3'`). Proves unconditionally that under `Conj 32-3B.3'`, the complement-localizing matrix $L^{(\overline{0})}$ of `Thm 32-3B.2` is strictly PD for EVERY $n \ge 5$ at $\kappa = 1.01$ (asymptotic gap $(1-\lambda)-\lambda^2(\beta-1) = +0.1151785 > 0$; directly certified for $d = 1..6$ via Lanczos `eigsh`: `+0.3914, +0.4008, +0.4051` at $d=4,5,6$). |

> **Cross-Track Algebraic Identity (`#571` `[PROVED]`, `#572` verified to `6.68e-52`):** Letting $c = \cos(\pi/7)$ (root of $8c^3 - 4c^2 - 4c + 1 = 0$), $|\lambda_{\min}(G_\triangle)| = 2c + 4\cos(3\pi/7) = 16c^3 - 10c$ and $1 + c_* = (2c^2 + 2c - 1)/c$ satisfy $(16c^3 - 10c) - (2c^2 + 2c - 1)/c = \frac{(2c+1)(8c^3 - 4c^2 - 4c + 1)}{c} = 0$, proving $|\lambda_{\min}(G_\triangle)| = 1 + c_*$, $\frac{2\beta^2}{\vartheta_7^2 - 7} = c_*$, and $\frac{\vartheta_7^2 - 7}{\vartheta_7^2 - 7 + 2\beta^2} = \frac{1}{1+c_*} = \frac{1}{|\lambda_{\min}(G_\triangle)|} = 0.37146806239790927\ldots$.

---

### 2.2 Reconciled 22-Claim Phase-2 Audit Table (`16 PASS` · `5 PASS WITH REPAIR` · `1 FAIL -> [HEURISTIC]`)

Both Phase-3 auditors (`#571` `Opus 5.5 High` and `#572` `Neon XHigh`) converged on **every single major structural verdict**. Where `#571` also logged finer sub-part repairs or caveats (`Thm 32-3B.1(4)`, `Pillar 32-1B` linear-$d$ scaling, `Prop 32-3C.1` conditionality), both perspectives are explicitly reconciled below.

| # | Track | Phase-2 Claim / Benchmark | Reconciled Status | Final Provenance Tag | Concise Dual-Audit Reconciliation & Required Repairs |
|---:|:---:|---|---|---|---|
| 1 | 32-1 | `Thm S32-1A.1`: Zero-LP $\mathbb{F}_7$ Quotient Nullstellensatz ($m_3 - k \le \frac{1}{2}D_{\min}(Z_k)$) | **PASS** | `[PROVED]` + `[EXACT INT]` | Pure $\mathbb{F}_7$ algebra verified line-by-line (holds even for rank-deficient $N'^\top$); exact GF(7) `D_min` certified on `7/7` bosses (`EF53=2`, `SA_d3=4`, `IrredShear_d5=2`, `C15_d5=2`, `IrredShear_d6=4`, `M6_bidiag=2`, `M6_full=2`). |
| 2 | 32-1 | `Thm S32-1A.2(1)–(2)`: Fredholm $\mathbb{F}_7$-Design Duality & 7-Point Line Obstruction ($D_{\min} \ge 6$) | **PASS** | `[PROVED]` | Exact Fredholm alternative over $\mathbb{F}_7$ and $c_{tv} = -2 \pmod 7$ line cubature verified by both auditors. |
| 3 | 32-1 | **`Thm S32-1A.2(3)`**: "Generic Full-Row-Rank" & `2.896 vs 1.254` Base Table | **FAIL $\to$ `[HEURISTIC]`** | `[HEURISTIC]` | **Both `#571` & `#572` FAIL as theorem:** hypothesis $\mathbf{1} \in \mathrm{col}(E_{d,2r}(Z_k^+))$ IS tautologically $D_{\min}(Z_k) \le 2r$, and actual edge-free zonotopes $N'^\top(B_1^r\setminus 0) \subseteq Z_k$ are forced degree-$(2r-1)$ $\mathbb{F}_7$-designs violating generic rank. Keep saddle-point formula $M_7(d,2\beta d)^{1/d}$ (`[PROVED]`), withdraw table as proof, and repair table arithmetic: exact $\bar\vartheta^{(1-\theta)\rho_*} = 1.572417, 1.404189, 1.253960, 1.119804$ (not `1.404462, 1.254443, 1.120445`) and $M_7^{1/d} = 4.506714, 3.725412, 2.896299, 2.027407$. |
| 4 | 32-1 | `Thm S32-1A.3`: Degree-$6d$ Ambient Slice-Rank Wall ($R < 2/3$ on $C_7$ vs $C_5$ exactness $R \le 1/2$) | **PASS** | `[PROVED]` | Pigeonhole wall $4d + 2m_3 < 6d$ and $\Gamma_7 = 6.156205, \Gamma_3 = 2.755107$ exact. Scope note (`#571`): wall is for canonical $F = \prod(1-(Pv)_i^6)$, not all polynomial methods (`S32-1A.1` itself escapes it). |
| 5 | 32-1 | `Thm S32-1A.4`: Exact 3-AP Fourier Recursion Identity | **PASS WITH REPAIR** | `[PROVED]` (id.) / `[HEURISTIC]` (col.) | Average-over-all-$u$ identity `[PROVED]` exact; applying cubic hole collapse to adversarial code columns $u \in N^\top$ (and `C15_d6` `10/10` sampled hole pairs $\to 0$) relabeled **`[HEURISTIC]`** (`#571` & `#572`, since `S32-1A.5` forces $|Z_k| \ge 3^{\operatorname{rank}}$). |
| 6 | 32-1 | `Thm S32-1A.5`: High-Rank vs Low-Rank Hole-Count Dichotomy (full-rank tax `+0.471392`) | **PASS WITH REPAIR** | `[PROVED]` | Poisson fibre proof over $K = \ker N'^\top$ airtight (`0.47139201` exact); repair `1.3e-5` rounding typo (`#572`): exact $\ln\bar\vartheta/\ln 3 = \mathbf{0.679629}$ (not `0.679616`) and $1 - \ln\bar\vartheta/\ln 3 = \mathbf{0.320371}$ (not `0.320384`). |
| 7 | 32-1 | `Thm S32-1A.6`: Antipodal Hyperplane Repulsion + `11/11` Structured Shell Census | **PASS** (upgraded!) | `[PROVED]` + `[EXACT INT]` | All 3 residue-shell caps ($s = \pm 3, \pm 1, \pm 2$) proved exact; `6/6` census bosses independently reproduced (`IrredShear_d6`: `14,950 -> 34`, `0.68%` in hyperplane). **Upgraded by `#571` to column-free `Prop R32-6`!** |
| 8 | 32-1 | Pillar `32-1B`: Certified `d = 2..6` `Blade` `LP_tile` (`398` `d=4,5` + `15` `d=6`) + `Prop R32-3` $\Delta H_\infty$ + Sinkhorn Equalizer | **PASS** *(scaling caveat)* | `[CERTIFIED — FP]` / `[HEURISTIC]` | All `6/6` zero-shared-code exact LPs (`EF53` `11.46%`, `IrredShear_d5` `20.42%`, `C15_d5` `24.02%`, **`IrredShear_d6 +u1` `50.88%`**, `M6_bidiag` `26.95%`, `M6_full` `24.91%`, `mv <= 9.5e-11`) and zero-LP Sinkhorn bounds (`95%–100%` capture) **PASS 100%**. Caveat (`#571`): "linear-in-$d$ `0.040–0.061` nats/$d$" extrapolation tagged **`[HEURISTIC]`** (`d \le 6` mixed selection). |
| 9 | 32-2 | `Lemma R32-1` (Diagonal Closure $K = 0.535727$) & `Lemma R32-2` (First-Moment Peeling) | **PASS** | `[PROVED]` | Both proofs airtight; `4/4` `R32-1` constants (`0.669659, 0.535727, 0.573994, 0.535727`) and repaired `R32-2` rounding (`0.3032 -> 0.302616`) verified to 8 digits. |
| 10 | 32-2 | **`Thm 32-2.A`**: Rate-Budget Conservation Law ($\alpha < 0.00919382$) & Oblivious Barrier | **PASS WITH REPAIR** | `[PROVED]` + `[CERTIFIED — FP]` | All `14` constants verified in `mpmath(50)` (`0.00919382`, `x_*=0.814502`, `2.4×–25.3×` failure, valid oblivious $\beta < 0.030381$; tiny `4e-6` rounding `3.123766` vs `3.123762`). **Scope repair (`#571` & `#572`):** strictly applies to **oblivious linear peeling + rate-ceiling back-ends**; **density-transfer** back-ends and **occupancy-based non-oblivious** extraction escape it. |
| 11 | 32-2 | `Thm 32-2.B1` (Preimage Monotonicity) & `Thm 32-2.B2` (All-$m$ 1D Dichotomy $G_\triangle$) | **PASS** | `[PROVED]` | Pull-back primal, domino proof of $\alpha(G_\triangle) = 14/49 = 2/7$, arc-transitive Hoffman tightness $\bar\vartheta(G_\triangle) = \bar\vartheta(K_{12}) = 3.228808374387$, and flat $C_5$ control (`5.000000`) verified exact. |
| 12 | 32-2 | **Pillar `32-2B`**: 12-Toy Coupled `RS`/`GRS_nodiag` Atlas (`7^5..7^9` Lovász, `10` IS Witnesses, `4` Codim-1 Scans) | **PASS WITH REPAIR** | `[CERTIFIED — FP / EXACT INT]` | **100% of numerics PASS** (`10/10` IS witnesses `4/49, 30/343, 5/49`, `4/4` codim-1 scans `6, 4, 6, 4`, exact full-FFT Lovász through **`GRS_nodiag_7_2` [`7^9 = 40.35M`v] `= 4.601180`**, `diff=4.7e-7`, `min_fft=-3.5e-14`, Schrijver `+0.00%..2.07%`). **Two narrative overclaims repaired (`#571` & `#572`):** (i) fixed-$s = 2$ toys do not prove linear-$s$ adversary failure (density decays `2.5×` per dimension; genuine test requires growing $s$ over $\mathbb{F}_{49}$); (ii) codim-1 free-$H'$ is non-diagnostic on $s = 2$ toys because forced $H_0^{\oplus m}$ is already edge-free at codim `2`. |
| 13 | 32-2 | `Thm 32-2.2`: Repaired Explicit-Constant Linear Subcode Rigidity | **PASS** | `[PROVED]` | Complete line-by-line audit confirms Beat 2A `+1` repair ($\dim W_1 \le 1$), inductive invariant, and explicit constants (`376.79`, `203.52 s(s+1)+2s` on `Cyc4`; `581.15`, `314.49 s(s+1)+2s` on `EF53`) hold with $+s$ spare room. |
| 14 | 32-2 | `Thm 32-2.C1`: Universal Weight-1 Spectral Floor (`0.623490 / 0.748993 / 0.801938`) + `d = 4..6` Census | **PASS** | `[PROVED]` + `[CERTIFIED — FP]` | 3-line proof airtight; exact values (`0.623490`, `0.748993`, `0.801938`, $C_6 = 0.500000$, $\overline{C_7} = -0.561745$) verified to 10 digits. Proves $\rho \to 0$ expanders cannot exist over $C_7$. |
| 15 | 32-3 | `Prop 32-3A.1` & Census `32-3A`: 3,100-Axis Exact CP-SAT Jamming (`d = 2..7`) | **PASS** | `[PROVED]` + `[EXACT INT]` | Zero-shared-code exact CP-SAT (`OPTIMAL`) reproduced `C5_I5`, `C7_I10`, **`EF53 = 0.00000` exact** (refuting standalone `Open Lemma 32-3B`), `I_108` (`0/28` hit `33`), **`d6_1109_func` `10.6×` axis split (`0.09034` vs `0.95640`)**, and **`d7_chiral_3674` (`49/49 < 1,109`, `D_abs/A_6 = 0.37421`)**. |
| 16 | 32-3 | `Thm 32-3A.2`: `COP(u)` Section-Gram Interpolation | **PASS** | `[PROVED]` + `[CERTIFIED — FP]` | Proof exact; FFT `COP(u_1)` reproduced to 5 digits on `C5_I5` (`2.23607`), `C6_I9` (`3.00000`), `C7_I10` (`3.04289`), `EF53` (`2.83115`). |
| 17 | 32-3 | **`Thm 32-3B.1`**: Unconditional All-$n$ Parrilo $\mathcal{K}_1$ Collapse (`> 0.37146806 \vartheta_7^n` & `>= (1-O(1/n))\vartheta_7^n`) | **PASS** *(Pt 4 repaired in Ph.3)* | `[PROVED]` | Parts (1)–(3) & (5) unconditionally `[PROVED]` for all $s \in [u_1, \infty]$; `g_n^tel` slices & ratios (`n=1..4`) exact; Part (4)'s $S_n$-symmetrized $\bar g_n$ sketch **repaired rigorously in `#571`** via 2-regime large-deviation estimate (`n * excess = 2.37 -> 1.29` for `n = 5..80`) and exact ratio verified to `0.9585` at `n = 30` in `#572`. Permanently seals Stage 30 `Thm R30-1` at level $\mathcal{K}_1$. |
| 18 | 32-3 | `Obs 32-3B.1b`: Parrilo $\mathcal{K}_2$ Parity-0 $\mathrm{Sym}^2$ Obstruction (`-0.026884`) | **PASS** | `[CERTIFIED — FP]` | Independently reproduced on `28x28` $\mathrm{Sym}^2(\mathbb{R}^7)$: `min_eig = -0.02688410` (unscaled) / `-0.04566509` (orthonormal). Correctly noted (`#571`) as an observation about the naive 4-tensor ansatz, NOT a general obstruction to $\mathcal{K}_2$. |
| 19 | 32-3 | Exact `343v` $B_3$-Reduced $S_3$-3-Point SDP on $C_7^{\boxtimes 3}$ & $C_7^{\boxtimes 2}$ | **PASS** | `[CERTIFIED — FP]` | Independent 10-irrep $B_3$ reduction (`Schur err = 2.98e-13`) reproduced `C_7^2 = 10.26045452 / 10.25928286` (8 digits) and **`C_7^3 = 35.12750681 / 35.12730684`** (vs `35.12751009 / 35.12730932`, `diff <= 3.3e-6`; `root = 3.275028`; `nonneg=False` reproduces Stage 29 `Tracial-NC = 35.24383`). |
| 20 | 32-3 | **`Thm 32-3B.2`**: Flatness-to-Collapse Reduction for Full $\{0,1\}$-Idempotent $S_3$-3pt | **PASS WITH REPAIR** | `[PROVED]` (Pts 1–3) / `[CONDITIONAL]` (Pt 4 via `R32-8`) | Parts (1)–(3) `100% [PROVED]`. Part (4) (`L^{(\overline{0})} \succeq 0`) had NO all-$n$ proof in `S32_3` (`d <= 3` only). **Repaired in Phase 3 by `Lemma R32-8` (`#572`, `[PROVED]`):** holds unconditionally for ALL $n \ge 5$ under joint physical–spectral flatness (`Conj 32-3B.3'`, verified `d = 1..9`), and directly certified for `d = 1..6` via Lanczos `eigsh`. |
| 21 | 32-3 | `Conj 32-3B.3` ($C_d^{\mathrm{full}} \equiv c_*$) & `Prop 32-3B.4` (All-$n$ Integral Primal $\tilde{g}_n^\star$) | **PASS** *(half proved!)* | `[OPEN]` / `[PROVED]` | $C_d^{\mathrm{full}} = 1.692021471630$ independently re-verified to `1.78e-15` for `d = 1..7` (`d = 1..11` in `S32_3`), and **`Thm R32-7` (`#571`) proves the lower half $C_n \ge c_*$ for ALL $n$!** Upgraded to joint flatness `Conj 32-3B.3'` (`d = 1..9`). `Prop 32-3B.4` exact integral primal verified (`d = 1..4`). |
| 22 | 32-3 | Exploratory `32-3C`: Zero-SDP `LP_3pt_TileVoid` + `+SDP` + `Prop 32-3C.1` Dilution | **PASS** | `[CERTIFIED — FP]` + `[CONDITIONAL]` | All `7/7` graphs reproduced to 8 digits (`C_7^2`: **`10.10857364`** ZERO-SDP, **`10.00790082`** +SDP; exact `2,5,9,2,3` controls). `Prop 32-3C.1` thresholds (`n >= 11` / `n >= 21`, $0.947905^{21} = 0.3251 < 1/3$) exact (`[CONDITIONAL]` on `Conj 32-3B.3'` + `Lemma R32-8` + box extension). |

---

### 2.3 Compact Certified Benchmark Highlights Across All Three Tracks

#### Track 32-1 — Zero-LP Nullstellensatz (`D_min`), Repulsion (`Prop R32-6`), `Blade` `LP_tile`, & Sinkhorn Equalizer
| Boss ($d, k$) | $|Z_k|$ | Exact $\mathbb{F}_7$ `D_min` | `Prop R32-6` ($V = (\xi^*)^\perp$) | Exact `LP_tile` Void % | Zero-LP Sinkhorn Void % (`Capture`) |
|---|---:|---:|---|---:|---:|
| `EF53_d2` (`2, 0`) | `8` | `2` | $Z_0 \cap V = \emptyset \implies m_3 \le 2$ | `11.46%` | `11.46%` (`100.0%`) |
| `IrredShear_d5` (`5, 1`) | `20` | `2` | $Z_0 \cap V = \emptyset \implies m_3 \le 2$ *(sharp at $k=0$!)* | `20.42%` | `20.06%` (`98.3%`) |
| `C15_d5_SkewCirc` (`5, 1`) | `6` | `2` | *(Case 1 Fourier-uniform: `22.46%` in $V$)* | `24.02%` | `22.81%` (`95.0%`) |
| **`IrredShear_d6` (`+u1, k=1`)** | `34` | `4` | `~102` holes in $V$ $\implies m_3 \le 8$ (beats `12.87`) | **`50.88%`** | **`49.13%`** (`96.6%`) |
| **`M6_bidiag` (`+u0,u1, k=2`)** | `152` | `2` | `3.33%` in $V$ (`32,464 -> 3,776`) | **`26.95%`** | **`26.90%`** (`99.8%`) |
| **`M6_full` (`+u0,u1, k=2`)** | `160` | `2` | — | **`24.91%`** | **`24.75%`** (`99.3%`) |

#### Track 32-2 — 1D Dichotomy (`Thm 32-2.B2`) & Coupled `RS`/`GRS_nodiag` Full-FFT Atlas (`7^5..7^9`)
| Quotient Family ($|V|$) | Exact / Witness $\alpha/|V|$ | Full-FFT Lovász $\bar\vartheta(G)$ | Schrijver $\bar\vartheta'(G)$ | Key Structural Finding |
|---|---:|---:|---:|---|
| 1D Diagonal $H_0^{\oplus m}$ (`49`) | `10/49 = 0.204082` | `4.451747` (`\vartheta_7^2/\vartheta_7^0` proj.) | — | Exact all-$m$ `Lemma R32-1` closure ($K = 0.535727$). |
| 1D Non-Diagonal $G_\triangle$ (`49`) | **`14/49 = 2/7`** *(exact CP-SAT)* | **`3.228808`** (`= 1 + 6/(1+c_*)`) | — | Exact arc-transitive Hoffman tightness; $|\lambda_{\min}(G_\triangle)| \equiv 1 + c_*$. |
| `RS_5_2` / `GRS_nodiag_5_2` (`7^7 = 823,543`) | `4/49 = 0.081633` | `5.870626` (`GRS_nodiag_5_2`) | `+0.00%–2.07%` | Matches Spark S2 `#566`; `2.5×` density decay from $s=1$ to $s=2$. |
| **`GRS_nodiag_7_2` (`7^9 = 40,353,607`)** | `4/49` *(witness)* | **`4.601180`** (`min_fft = -3.5e-14`) | — | Certified 40.35M-vertex FFT; growing-$s$ test over $\mathbb{F}_{49}$ needed next. |

#### Track 32-3 — Unrestricted Nonlinear Hierarchy Separation Matrix ($C_7^{\boxtimes n}$)
| Relaxation / Method | $C_7^{\boxtimes 1}$ (`\alpha=3`) | $C_7^{\boxtimes 2}$ (`\alpha=10`) | $C_7^{\boxtimes 3}$ (`\alpha=33`) | Asymptotic Verdict ($n \to \infty$) |
|---|---:|---:|---:|---|
| Lovász $\vartheta_7^n$ | `3.317667` | `11.006916` | `36.517284` | `3.317667^n` (`[PROVED]` multiplicative) |
| Parrilo $\mathcal{K}_1(W_s)$ (`B_n`-symm.) | `3.000000` | `10.3712` | `35.3412` | **COLLAPSES to $\vartheta_7^n$** (`> 0.371468 \vartheta_7^n`, `>= (1-O(1/n))\vartheta_7^n`, **`Thm 32-3B.1` `[PROVED]`**) |
| Full $S_3$-3pt Lasserre-1.5 (`L0+L0bar+BF`) | `3.000000` | `10.259283` | **`35.127309`** (`3.275028^3`) | **COLLAPSES to $\vartheta_7^n$ modulo `Conj 32-3B.3'`** (`Thm 32-3B.2` + `Thm R32-7` + `Lemma R32-8`) |
| Zero-SDP `LP_3pt_TileVoid` (+SDP) | `3.000000` | **`10.108574`** (`10.007901`) | — | **DILUTES** for fixed-order $2^n$-box at $n \ge 11$–$21$ (`Prop 32-3C.1` `[CONDITIONAL]`) |
| **Parrilo $\mathcal{K}_2$ ($r = 2$) / Soft-Tile ($>2.1099^n$)** | `3.000000` | *(OPEN)* | *(OPEN)* | **ALIVE!** Naive 4-tensor breaks (`min_eig = -0.026884`, `Obs 32-3B.1b`); untamed! |

---

## 3. Unified Theory Map — Permanently Closed Barriers vs. What Truly Remains Alive

### 3.1 Eight Barriers Permanently Closed (or Scope-Bounded) in Stage 32

To prevent any future stage from redoing dead math, Stage 32 formally closes eight specific paths — each with the exact structural reason it failed:

1. **Fixed-Level Parrilo $\mathcal{K}_1$ Copositive Relaxation (`Thm 32-3B.1` `[PROVED]`):** Closed unconditionally for ALL weights $s \in [u_1, \infty]$ via the rank-1 telescoping tensor $g_n^{\mathrm{tel}}$ (`> 0.371468\,\vartheta_7^n`) and its $S_n$-average $\bar g_n$ (`>= (1-O(1/n))\vartheta_7^n`). Permanently seals Stage 30's `Thm R30-1` asymptotic hope at level $\mathcal{K}_1$.
2. **Oblivious Linear Peeling + Rate-Ceiling Back-End (`Thm 32-2.A` `[PROVED]`):** Closed because $R_\vartheta - R_{\mathrm{C23}} = 0.00919382$ leaves $< 0.92\%$ coordinate budget, which `Lemma R32-2` first-moment peeling violates by `2.4×–25.3×` at $x_* = 0.814502$.
3. **Zero-Peel (`k = 0`) Form B & High-Rank Raw Hole-Counting (`Thm S32-1A.5` `[PROVED]`):** Any high-rank remaining block forces $|Z_k| \ge 3^{\operatorname{rank}}$, imposing an irreducible `+0.471392(m_3-k)` raw-count tax that blocks beating $\vartheta_7$ without either soft-tile weights (`LP_tile`/Sinkhorn) or structured subspace slicing (`Prop R32-6`).
4. **Canonical Degree-$6d$ Ambient Slice-Rank Over $\mathbb{F}_7$ (`Thm S32-1A.3` `[PROVED]`):** The canonical edge-indicator polynomial $F = \prod(1-(Pv)_i^6)$ hits an exact pigeonhole ceiling $R < 2/3$, well above $R_\vartheta = 0.6164$ (unlike $C_5$ where degree $4d$ hits $R \le 1/2$ tightly).
5. **Generic Full-Row-Rank $\mathbb{F}_7$-Design Counting (`Thm S32-1A.2(3)` `[FAIL -> HEURISTIC]`):** Edge-free ternary zonotopes $N'^\top(B_1^r\setminus 0) \subseteq Z_k$ are *forced* degree-$(2r-1)$ $\mathbb{F}_7$-designs, automatically defeating any generic-rank counting argument comparing $|Z_k^+|$ to $M_7(d, 2r)$.
6. **Per-Block Spectral Expansion $\rho \to 0$ Over $C_7$ (`Thm 32-2.C1` `[PROVED]`):** Universal weight-1 spectral floor $\rho_{\mathrm{unif}} \ge \cos(2\pi/7) = 0.623490$ (weighted $\ge 0.801938$) rules out vanishing per-block spectral expansion on $C_7$ linear quotients.
7. **Standalone Bag-Max Parity Jamming (`Open Lemma 32-3B`, Refuted by `EF53` Exact CP-SAT):** `EF53` (`d = 5`, `343`v) achieves `D_bag = 0.00000` EXACT across all 5 axes, proving that parity-slice max alone cannot enforce a universal asymptotic defect.
8. **Fixed-Order Physical-Space Tile-Void Cuts on Hard $2^n$-Boxes (`Prop 32-3C.1` `[CONDITIONAL]`):** Because $2 < 7/\vartheta_7 = 2.109916$, a hard $2^n$-box's Lovász-optimal occupancy decays as $(2\vartheta_7/7)^n = 0.9479^n$, causing all 3-point Boole–Fréchet box inequalities to become vacuous by $n = 11$–$21$.

### 3.2 What Truly Remains Alive for Cracking $\Theta(C_7)$

Stage 32 leaves the entire exact-$\Theta(C_7)$ landscape cleaner and sharper than at any point in Stages 1–31. Exactly **three genuine, unsealed mathematical gates** remain open:

- **Gate A — Linear Capacity $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (Closest to an Asymptotic Breakthrough!):**  
  The dichotomy between **structured/biased (Case 2)** codes and **Fourier-uniform (Case 1)** codes is now crystal clear:
  - *Case 2 (Structured/High-Bias)* now has a rigorous, zero-LP weapon: **`Prop R32-6` (`Target R32-6A`)** — prove that every biased/structured irreducible generator $M$ admits a low-codimension subspace $V$ ($\operatorname{codim} V \le (0.23260 - c)d$) almost completely covered by $S_M = B_1^d + M^\top B_1^d$ ($|Z_0(M) \cap V| = e^{o(d)}$).
  - *Case 1 (Fourier-Uniform)* now has a solver-free analytic dual engine: **proportional-step `Blade` / Optimistic Sinkhorn Equalizer (`Prop R32-3` $\Delta H_\infty$)**, which captures `95%–100%` of exact `LP_tile` without an LP solver, paired with the algebraic **`Thm S32-1A.1`** ($\mathbb{F}_7$ Nullstellensatz $D_{\min}(Z_k)$ beyond forced zonotopes).
- **Gate B — Unrestricted Nonlinear Upper Bounds (Beyond Level-1.5 Copositive Collapse):**  
  With Parrilo $\mathcal{K}_1$ unconditionally dead (`Thm 32-3B.1`) and full $S_3$-3-point Lasserre-1.5 reduced to **`Conj 32-3B.3'`** (`Thm R32-7` + `Lemma R32-8`), the **only** surviving nonlinear upper-bound mechanisms that have NOT hit a collapse barrier are:
  1. **Parrilo $\mathcal{K}_2$ ($r = 2$) / Full Lasserre-2** (where `Obs 32-3B.1b` already broke the naive 4-tensor on parity-0 $\mathrm{Sym}^2$ with `-0.026884`!), AND
  2. **Non-copositive / enlarged soft-tile ($> 2.1099^n$ effective volume) / proportional-order ($\Omega(n)$) physical-space obstructions**, which explicitly bypass `Prop 32-3C.1`'s hard-$2^n$-box dilution and `EF53`'s `D_bag = 0` trap.
- **Gate C — Almost-Linear Front-End (Escaping `Thm 32-2.A`'s Oblivious Wall):**  
  Escaping `Thm 32-2.A` requires replacing oblivious `Lemma R32-2` peeling with **(i) density-transfer** (evaluating soft-tile / `LP_tile` density inside a non-edge-free $H'$ with no $7^{\alpha n}$ rate tax) or **(ii) occupancy-based non-oblivious extraction** (exploiting that $C$ touches only $e^{o(n)}$ cosets of a data-dependent $H'$), calibrated against a genuine **growing-$s$ coupled MDS benchmark over $\mathbb{F}_{49}$** ($d_0 = 2$) and an $O(s^2) \to O(s)$ tightening of `Thm 32-2.2`.

---

## 4. Stage 33 Strategic Options (Four Sharp, Non-Overlapping Paths)

All four options below maintain **Zero Drift** directly toward moving or cracking `3.25884075 <= Theta(C_7) <= 3.31766721`, with zero artificial kill-gates or finite-power detours.

### Option 1 (Rank #1 — Linear Capacity $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$): `Prop R32-6` Covered Subspaces + Analytic Sinkhorn Equalizer
- **Core Objective:** Close the Case 1 / Case 2 split for linear codes over $\mathbb{F}_7^d$ to achieve the first unconditional proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (which immediately locks half of any linear+nonlinear capacity theorem).
- **Concrete Attacks:**
  1. **Case 2 (`Target R32-6A`):** Prove or falsify existence of a low-codimension covered subspace $V \le \mathbb{F}_7^d$ ($\operatorname{codim} V \le (0.23260 - c)d$, $|Z_0(M) \cap V| = e^{o(d)}$) for structured/high-bias matrices $M$ via character-sum / Freiman-type dual-hyperplane intersection.
  2. **Case 1 (Analytic Sinkhorn + `S32-1A.1` Design Obstruction):** Convert the empirical Optimistic Sinkhorn Equalizer (`95%–100%` of `LP_tile`) into a closed-form all-$d$ analytic lower bound on $\Delta H_\infty$ (`Prop R32-3`) for Fourier-uniform codes, and test whether non-zonotope design collapse controls $D_{\min}(Z_k)$ at proportional peeling $k = \theta m_3$.
- **Why High-Leverage:** Zero reliance on heavy SDP hierarchies; both `Prop R32-6` and Sinkhorn are zero-LP algebraic/analytic weapons already certified through $d = 6$.

### Option 2 (Rank #2 — Unrestricted Nonlinear Upper Bounds): Settle `Conj 32-3B.3'` & Attack Parrilo $\mathcal{K}_2$ + Enlarged-Volume Soft-Tile Cuts
- **Core Objective:** Either finish sealing the entire $r = 1.5$ hierarchy AND break into the unsealed $r = 2$ ($\mathcal{K}_2$) / non-copositive regime for arbitrary nonlinear independent sets on $C_7^{\boxtimes n}$.
- **Concrete Attacks:**
  1. **Close Full $S_3$-3pt Collapse (`Conj 32-3B.3'`):** Construct an explicit all-$n$ Schrijver primal $g_n$ simultaneously attaining $C_n(g_n) = c_*$ and $\max_{\xi\neq 0}\widehat{g_n}(\xi) = \beta$ (e.g., via multi-mode deformation of `Prop 32-3B.4`'s integral primal $\tilde{g}_n^\star$). Combined with `Thm R32-7` + `Lemma R32-8`, this **unconditionally proves** all-$n$ collapse of full $S_3$-3-point Lasserre-1.5!
  2. **Parrilo $\mathcal{K}_2$ ($r = 2$) Showdown:** Test whether an alternative $\mathrm{Sym}^2$-PSD 4-tensor (escaping `Obs 32-3B.1b`'s `-0.026884` parity-0 failure!) collapses $\mathcal{K}_2(C_7^{\boxtimes n})$ — OR whether $\mathcal{K}_2$ genuinely beats $\vartheta_7^n$ exponentially on $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$ (exact $B_n$-reduced $\mathcal{K}_2$ SDP).
  3. **Enlarged-Volume ($> 2.1099^n$) Non-Copositive Soft-Tile Cuts:** Lift `LP_3pt_TileVoid` (`10.1086` zero-SDP on $C_7^2$) from hard $2^n$-boxes to soft tiles of effective volume $> 2.1099^n$ so Boole–Fréchet void cuts do not dilute as $n \to \infty$.

### Option 3 (Rank #3 — Almost-Linear Front-End): Non-Oblivious Density-Transfer Extraction & Growing-$s$ $\mathbb{F}_{49}$ Coupled MDS Scaling
- **Core Objective:** Escape `Thm 32-2.A`'s oblivious rate-budget wall and test whether coupled MDS codes truly resist linear subcode extraction as $s$ grows linearly with $n$.
- **Concrete Attacks:**
  1. **Density-Transfer & Occupancy Front-Ends:** Formulate and prove a non-oblivious extraction lemma bounding $|C|$ via density inside a *non-edge-free* $H'$ (avoiding the $7^{\alpha n}$ rate tax) or via occupied-coset counting ($e^{o(n)}$ cosets).
  2. **Growing-$s$ Coupled MDS Over $\mathbb{F}_{49}$ ($d_0 = 2$):** Run the genuine $s = 1, 2, 3, 4, \dots$ scaling study that fixed-$s = 2$ toys could not resolve, testing whether independent-set density stays sub-exponential in $s$ and whether free-$H'$ genuinely outperforms forced $H_0^{\oplus m}$.
  3. **Tighten `Thm 32-2.2`:** Improve the $s$-step peeling dependency from $O(s^2)$ (`203.52 s(s+1)`) to $O(s)$ via simultaneous multi-block peeling.

### Option 4 (**Recommended**): Parallel Cross-Family Stage 33 Quorum Sprint (Options 1 + 2 + 3 Simultaneously)
- **Structure:** Run **Options 1, 2, and 3 concurrently** under the proven Stage 32 cross-family quorum protocol:
  - 5 chairs on `Gemini 4 Neon XHigh` (`exact-value-theorist` $\to$ Option 1, `infdim-geometer` $\to$ Option 3, `harmonic-physicist` $\to$ Option 2, `theory-integrator` $\to$ History Guard + Blueprint + Capstone Synthesis, `cross-field-synth` $\to$ Zero-Shared-Code Numerical/Asymptotic Verifier)
  - 1 cross-family adversarial auditor & constructive repairer on `Claude Opus 5.5 High` (`adversarial-repair`)
- **Why Recommended:** Stage 32 proved that running all three tracks in parallel with cross-family Phase-3 audit produces **unexpected cross-track unifications** (like $0.37146806 = 1/(1+c_*) = 1/|\lambda_{\min}(G_\triangle)|$, `Prop R32-6`, `Thm R32-7`, and `Lemma R32-8`) that no single isolated track could discover alone — and guarantees rapid cross-pollination between Track 1's soft-tile Sinkhorn duals, Track 2's density-transfer front-ends, and Track 3's enlarged-volume nonlinear / $\mathcal{K}_2$ cuts.

---

## 5. Complete Stage 32 Archive Index & Hygiene Verification

All **26 files** in `/home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/` (`36,641` lines prior to this capstone report) are indexed below with clickable links:

### Root Charter, History Check, Blueprint, & Capstone Report
- [CHARTER_STAGE32.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/CHARTER_STAGE32.md) (`30` lines) — Stage 32 charter, tracks, and hygiene rules.
- [00_HISTORY_CHECK_STAGE32.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/00_HISTORY_CHECK_STAGE32.md) (`232` lines) — Phase 0 full Stages 1–31 archive audit, Weapons `W1–W12`, and `Props P0-1.1 / P0-2.1 / P0-3.1`.
- [01_STAGE32_QUORUM_BLUEPRINT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/01_STAGE32_QUORUM_BLUEPRINT.md) (`141` lines) — Phase 1 Beat 2B locked workpackages, retirements, and Sparks `S1–S3`.
- [STAGE32_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/STAGE32_REPORT.md) *(this document)* — Stage 32 Phase 4 reconciled master capstone report.

### Phase 1 Debate Memos (`beat1/` & `beat2/`)
- [BEAT1_T32_1_SOFTTILE_LPTILE.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_1_SOFTTILE_LPTILE.md) (`111` lines) — Beat 1 Track 32-1 opening proposal.
- [BEAT1_T32_2_PRODUCT_EXPANDER.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_2_PRODUCT_EXPANDER.md) (`212` lines) — Beat 1 Track 32-2 opening proposal.
- [BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md) (`161` lines) — Beat 1 Track 32-3 opening proposal.
- [BEAT2_ADVERSARIAL_REPAIR.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat2/BEAT2_ADVERSARIAL_REPAIR.md) (`284` lines) — Beat 2A cross-family adversarial critique & repairs (`R32-1..R32-5`).
- [BEAT2_DIAGNOSTIC_PROBES.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat2/BEAT2_DIAGNOSTIC_PROBES.md) (`144` lines) — Beat 2A zero-shared-code diagnostic probes.

### Phase 2 Track 32-1 (`phase2_track1_softtile/`)
- [S32_1_BLADE_ZONOTOPE_LPTILE.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track1_softtile/S32_1_BLADE_ZONOTOPE_LPTILE.md) (`320` lines) — Track 32-1 report (`Thms S32-1A.1..6`, `Blade` `LP_tile`, Sinkhorn Equalizer, `d = 2..6` atlas).
- [s32_1_receipts.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track1_softtile/s32_1_receipts.json) (`2,829` lines) — Machine-readable Track 32-1 verification receipts.

### Phase 2 Track 32-2 (`phase2_track2_expander/`)
- [S32_2_COUPLED_MDS_AND_FRONTEND.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/S32_2_COUPLED_MDS_AND_FRONTEND.md) (`290` lines) — Track 32-2 report (`Thms 32-2.A, B1, B2, 2, C1`, 12-toy coupled `RS/GRS` atlas through `7^9`).
- [s32_2_receipts.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/s32_2_receipts.json) (`1,972` lines) — Master Track 32-2 verification receipts.
- [rs_toys_export.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/rs_toys_export.json) (`26,525` lines) — Exported Spark S2 coupled `RS`/`GRS_nodiag` quotient datasets.
- [pillar_32_2a_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/pillar_32_2a_results.json) (`116` lines), [pillar_32_2b_finalize.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/pillar_32_2b_finalize.json) (`272` lines), [pillar_32_2c_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/pillar_32_2c_results.json) (`440` lines) — Per-pillar Track 32-2 numerical outputs.
- Track 32-2 reproducible Python scripts (`5` files): [build_s32_2_receipts.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/build_s32_2_receipts.py) (`543` lines), [export_rs_toys_spark_s2.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/export_rs_toys_spark_s2.py) (`98` lines), [run_32_2a_frontend_bounds.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/run_32_2a_frontend_bounds.py) (`170` lines), [run_32_2b_finalize.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/run_32_2b_finalize.py) (`360` lines), [run_32_2c_nonproduct_expanders.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/run_32_2c_nonproduct_expanders.py) (`324` lines).

### Phase 2 Track 32-3 (`phase2_track3_nonlinear/`)
- [S32_3_EXACT_JAMMING_AND_3PT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/S32_3_EXACT_JAMMING_AND_3PT.md) (`252` lines) — Track 32-3 report (3,100-axis CP-SAT jamming, `Thm 32-3B.1` $\mathcal{K}_1$ collapse, `343v` $S_3$-3pt SDP, `Thm 32-3B.2`, `Conj 32-3B.3`, `LP_3pt_TileVoid`).
- [s32_3_receipts.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/s32_3_receipts.json) (`344` lines) — Machine-readable Track 32-3 verification receipts.

### Phase 3 Dual Cross-Family Audits (`phase3_audit/`)
- [STAGE32_ADVERSARIAL_REPAIR.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase3_audit/STAGE32_ADVERSARIAL_REPAIR.md) (`243` lines) — `adversarial-repair` (`Claude Opus 5.5 High`) pen-and-paper audit + `Prop R32-6`, `Thm R32-7`, cross-track identity, `32-3B.1(4)` repair.
- [STAGE32_INDEPENDENT_AUDIT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase3_audit/STAGE32_INDEPENDENT_AUDIT.md) (`228` lines) — `cross-field-synth` (`Gemini 4 Neon XHigh`) 100% zero-shared-code audit + joint physical–spectral flatness discovery (`d = 1..9`) + `Lemma R32-8`.

### Compute & Repository Hygiene Gate
- **Zero Local GPU:** 100% CPU-only across all four phases (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/scratch`).
- **Spotless Workspace:** `scratch/` verified empty (`0` files); `0` `.pyc`, `__pycache__`, or compiled binaries anywhere inside `research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/`; **zero edits** to any read-only path (`ShannonC7/`, `papers/paper/`, `RESULTS.md`, `research/stage1..31/`, or prior Phase 0–3 artifacts).
