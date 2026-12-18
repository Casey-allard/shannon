# Master Handoff Briefing: $\Theta(C_7)$ Past, Present, & Future (Step 19 / Stage 42)

> **Historical background (2026-12-15).** This is no longer the current handoff. For the live state after the 2026-12-18 session see [`../HANDOFF.md`](../HANDOFF.md) and [`../PLAN.md`](../PLAN.md). This file remains the detailed briefing through Stage 41 / Socratic Step 18.

**Repository:** `/home/callard/shannon` (GitHub `Casey-allard/shannon`, branch `main`)  
**Prepared:** Dec 15, 2026 (immediately following Socratic Step 18, commit `a34f5e2`)  
**Purpose:** Complete, brutally honest, self-contained Past / Present / Future briefing so Claude (or any fresh frontier session) can immediately pick up the attack on $\Theta(C_7)$ at **Step 19 / Stage 42** with zero lost context and zero rediscovery of sealed dead ends.

---

## 1. The Single North Star & Exact Certified Ground Truth

Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$

### Exact Certified Corridor (100% Honest Status — UNCHANGED through Stage 41 & Socratic Step 18)
- **Pure-kernel Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, `0 native_decide`, STRICTLY READ-ONLY):**
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.3176672073940954.$$
- **Independently audited `d = 700` `C23` physical lower checkpoint (`500,650,591` pairs verified `0` conflicts):**
  $$3.2588407547461085 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.3176672073940954.$$
- **Also Lean-certified (`ShannonC7/`):** $\Theta(\overline{C_7}) \ge 2.056599295491104$, $\Theta(C_7 \boxtimes \overline{C_7}) = 7$, $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3}$, `ContinuousTorusAndCatalytic.lean` (exact equivalence to unit-cube $L_\infty$-packing on $(\mathbb{R}/3.5\mathbb{Z})^n$), and `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix can equal $\vartheta(C_7)$).
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**

### Exact Finite-Power Thresholds to Strictly Beat `C23` (`3.2588407547461085`)
Any primal breakthrough MUST beat `C23` asymptotically — NOT chase sub-`C23` finite trophies:
- $d = 5$: $\ge \mathbf{368}$ (`C23^5 = 367.55`, current best `367`)
- $d = 6$: $\ge \mathbf{1{,}198}$ (`C23^6 = 1,197.79`, current best `1,118`; new Step 18 pure-lattice record `1,092`)
- $d = 7$: $\ge \mathbf{3{,}904}$ (`C23^7 = 3,903.40`, current best `3,686`)
- $d = 8$: $\ge \mathbf{12{,}721}$ (`C23^8 = 12,720.57`)
- $d = 10$: $\ge \mathbf{135{,}093}$ (`C23^{10} = 135,092.55`, `+404` above `367^2 = 134,689`)
- Or any **all-$d$ asymptotic family** with limit $> 3.2588407547461085$.

---

## 2. Workspace Constitution, Tools, & Calibration Quartet

### Core Rules (From [`AGENTS.md`](../AGENTS.md) & [`CLAUDE.md`](../CLAUDE.md))
1. **Query the 4,300+ File SQLite FTS5 Index BEFORE Proposing Any Idea:**
   ```bash
   PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"
   ```
   Search BOTH candidate phrasing AND underlying mathematical primitives so disguised terminology surfaces prior art. Prior hits are **diagnostic** (showing *which hidden assumption failed before*), never a blanket stop sign.
2. **Calibration Quartet (`scripts/calibration_suite.py`) — Test First:**
   - **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7)<\vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264,\;\sqrt{5} \approx 2.236067978]$.
   - **Gate `G1` ($C_5^{\boxtimes 2m}$ linear AND nonlinear keyed-flat $C_5^4$):** Must NOT over-kill $C_5$ (`\Theta(C_5) = \sqrt{5}` is exact on nonlinear keyed-flat $C_5^4$ too).
   - **Ghost `G0` & Null `A38-3`:** Upper bounds must separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (`G0`); empirical code patterns must beat size-matched random-MIS nulls (`A38-3`).
   - **Positive Control (`Haemers G_27`):** $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ (known strict gap; Stage 41 `Thm CS41-G27-Inertia` proves $\alpha(G_{27}^n) \le \frac{7^n+5^n}{2}$).
3. **Zero Side-Quests, Zero Arbitrary Limits, Zero Quit Talk, Zero Defensiveness:**
   - Stay strictly on $\Theta(C_7)$ / $C_7^{\boxtimes n}$ / $(\mathbb{R}/3.5\mathbb{Z})^n$ unless the user explicitly asks for a landmark sub-problem (e.g., $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$).
   - Never introduce arbitrary time/size/compute limits or premature kill gates. Never suggest stopping, pausing, or giving up.
   - Always verify with **standalone zero-shared-code scripts** under `python -B -W error`, dual solvers (`CLARABEL == HIGHS`, `SymPy`, CP-SAT), or strict projected primal/dual matrix certificates (zero solver trust!).
4. **Hardware & Read-Only Hygiene:**
   - Default `CUDA_VISIBLE_DEVICES=""` unless the user explicitly authorizes the RTX 4090.
   - Use `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error`.
   - Delete all compiled ELF binaries and keep `scratch/` empty before committing.
   - **Strictly Read-Only:** `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (gitignored nested clone), and closed `research/stage1..41/` & `research/socratic_step12..18/`.
   - Health check anytime: `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py`.

---

## 3. THE PAST — Complete Diagnostic Map of Stages 1–41 & Socratic Steps 1–18

### A. Permanent Diagnostic Seals (Which Hidden Assumption Failed — Do NOT Rediscover)

| Family | Sealed Mechanisms (Stages 1–41 + Steps 1–18) | Exact Hidden Assumption That Failed |
| :--- | :--- | :--- |
| **1. Constant-Degree Conic / SDP / SOS / Quantum-Sound** | All $\otimes$-closed copositive/PSD cones; $\vartheta', \vartheta^+$; 3-pt `THETA+SA_3+CLQ+MET` (`Thm 35-T1.1`: $\to \vartheta_7$ all-$n$); `Las_{1.5}`; **fixed-level `Las_2^+` & `Las_2^{signed}`** (Stage 41 Opus Cor `A41-4`: $L_\infty^+(C_7) \ge 3.2721 > \mathrm{C23}$, $L_\infty^{\mathrm{signed}}(G_{27}) \ge 7.31 > 7$; Step 8 all-$k$ `Las_k` supermultiplicativity; Step 10 `Thm 10.5` Krein-projection `Cov(d,t)<0` failure); Parrilo $\mathcal{K}_1$ (`32-3B.1`) & Parity-2 $\mathcal{K}_2$ (`33-C2.2`); Whole-Cube (PSD & indefinite 4-body `D1-4`) & PSD 3-body Wilson-loop; single-party `NPA_k`; abelian & non-abelian $SU(2)$ phase erasure (`H4`, `CS41-SU2`); univariate fixed-matrix Chebyshev SOS (`CS41-Chebyshev-Barrier`: $\Omega(7^{n/2})$ deg); **fixed-degree Void-$W$ / Inverse-Box `MacroSOS` (`Step 18 Thm 2C-1`: exact degree-preserving isomorphism to vertex `Las_k`, Void-Schrijver snaps to $\vartheta_7^4$ at $n=4$)**. | Constant degree / quantum-sound convexity (a single qutrit achieves $\vartheta_7$), univariate fixed-matrix SOS, or degree-1 affine re-parameterizations (`P_x <-> W_y`). |
| **2. Linear Rank / Submodular / Partition-Rank / Tensor Cuts** | Haemers & fractional Haemers (`= 3.5` all fields); projective rank; ALL modular/submodular valuations (fields, Artinian/local rings, semifinite tracial vN algebras, normal/AW\* 2-quasitraces — `TI38-1, CS38-Submod-Wall, D2-4`); ALL rank-1 contractive $\ell_p$ (`p=2` unique — `CS40-BJ-UNSOUND`); ALL unitarily invariant oblique idempotents (`S40-2`, closing `S29-Tracial-Mult`); **ALL $\boxtimes$-sound partition-rank & OpenAI `R1` crossing sums at EVERY order $s \ge 2$ & EVERY characteristic (`CS41-All-s-PR`, `CS41-Cross-All-s`, $\ge 3.5$)**; all-$s$ disconnected slice-rank (`34-T2.1..3`); Stage 34 Class #1 `CR_{0,2}` ($\mathbb{F}_2$ & $\mathbb{C}$); entangled $k$-tensor projective norms; Moreau polar cones; all-order clique subrank; Plücker/Klein-quadric & $\mathcal{H}_f^{\mathbb{H}} \equiv \mathcal{H}_f^{\mathbb{C}}$; **Step 10 `Thm 10.2` (universal Krein-Bessel rank-1 handle collapse $\ge \vartheta$) & `Prop 10.3` (weak log-majorization $\Rightarrow \|S\|_p^p$) & `Thm 10.6` (Stanley–Reisner catalecticant collapse)**; **Step 12 `Thm A2` (border-minrank collapse $\underline{\mathcal{H}}_f^{\mathbb{C}}(\overline{C_{2k+1}}^{*n}) = 2^n$)**; **Step 18 `Thms 2A-1, 2A-2` (PSD principal-minor/Gurvits/Schatten-$\theta$ $\ge \vartheta$, diagonal-sign-invariant seminorms $\ge |V|$, $X_{I,I}=J$ OR-product trap, permanent & $S_3$-immanant non-submultiplicativity)**. | Submodularity, Grassmann/partition rank, border/projective closure, PSD fitting matrices, or diagonal-sign-invariant norms. |
| **3. Local / Fixed-$k$ / Low-Support / Entropic / Adaptive Low-Degree Polynomials** | $N_+^{o(n)}$; fixed-$r$ torus / `OA`; `C_6` radius-2 immersion (`B11`); single-marginal $\mathcal{DNN}$ (`B13`); smeared-slice `H_k`; polymatroids (`Shannon == ZY98 == Ingleton`); cube-smear `EPnI` (`D5`); Vertex-Bethe/TRW/DJPR/Guerra/`Viennot` (`D7`); `Box`-complex cohomology; **Step 6 domino holonomy (`Stage 27 Flagship #2`) killed across 1–4 scales**; **Step 8 Hubbard–Stratonovich $Q_{\mathrm{Lov}} \to \vartheta$, local $P_3^{\boxtimes n}$ shell capacity (`1.44^n > 1.36^n`), cubic Galois Mahler measure**; **Step 17 `Thm 17.1` (random-background `-1 / e^{\varepsilon n}` CPTP dilution), `Thm 17.2` (4-line Chebotarev $|\operatorname{supp}(\widehat{h})| \ge 5^n$ floor sealing ALL low-dim subspace restrictions), & `Kill 17-1` (2-pt $H_n$-clique dodging for all $n \ge 2$)**; **Step 18 `Thms 2B-1, 2B-2` (Alon–Füredi $\deg_{\mathbb{F}_7} \ge 2n$, CLP $\rho_7(1/3)=6.156$, generic Hilbert functions on $C_7^{1..4}$, trig LP `dim >> |I|`, exact Lovász isometry)**. | Local/fixed-order projections that dilute at brick volume $p_F = (2\vartheta_7/7)^n = 0.9479^n \to 0$, or $< 5^n$-support / low-degree polynomial methods. |
| **4. Phase-Blind Fourier / Inverse Theorems / Char-2 Oblique** | Universal giant-mode/Bohr/skewed-box/box-union inverse theorems (`36-T3.1`, `A36-1`, killed by keyed-flat $C_5^4$); Stage 33 `Thm 33-A2.2` (`p=6` crater) & `KM(37)` (`Step 3` kill); `"leverage explains Law M3-D1"` (`S41-3/4`); **Step 2–3 & Step 12 char-2 collapse (`\mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*6}) \le 87`, `n=8: \le 365`, proving $\Psi^{\mathbb{F}_{16}}(C_7) \ge 3.348 > \vartheta_7$)**; Step 5 leading-order $\pi$-adic quadrature (`L_7^m = 1.913^n`). | Phase-blindness, fixed-$|\widehat{f}|$ ghosts, or char-2 cancellation ($\det(B_7) = 2 \equiv 0 \pmod 2$). |
| **5. Periodic / Pure-Lattice / Single-Frame / Local-Search Primals** | `NonPerronBarrier.lean` (no finite nonnegative transfer matrix $= \vartheta_7$); `baseR5` compressed `H_6` monoid (`<= 3.259317`); standalone `(3,3,3)` SA (`S41`); **Step 9 block-triangular sheared Bragg towers (`R_cov = 1.36–1.42 << 2.00`) & global wavefield SA spin-glass traps**; **Step 16 exact closure $\alpha(\mathrm{Z4\_H150\_152\_4D}) = 26$ (`52/52` orbits, closing $B_5$ classes `150, 152` at $\le 363 < 367$)**; **Step 18 continuous-torus lattice ceiling (`~3.21 << C23`), Laurent Mahler-measure wall (`0/2,744` at $M(P) \ge \mathrm{C23}$), rigid 5/5-axis 7-wrap force-chain jamming of `I_5(367)` (`Thm 1B-1`), and single-frame cavity near-perfection ($\vartheta(H_{\mathrm{free}}) \le k + 0.009$ even on `721`v 2-layer slabs)**. | Pure lattice periodicity, single-frame local swaps inside hyper-jammed force chains, or 2-frame port scarcity. |

### B. Complete Post-Stage-41 Socratic Steps 1–18 Ledger (All Pushed to `origin/main`)

| Steps | Commits | Major Verified Results & Reports |
| :--- | :--- | :--- |
| **Steps 1–6** | `41..`–`04fa743` | Oblique-idempotent OR-power duality $\Theta(G) \le |V|/\lim \mathcal{H}_f^{\mathbb{F}}(\overline{G}^{*n})^{1/n}$; first explicit char-2 separation $\Theta(\overline{C_7}^{*6}) \le 87 < 88.22 = \vartheta(\overline{C_7}^{*6})$ (and $n=8: \le 365$, Step 12); char-$\neq 2$ Inverse-Box identity $\Sigma_q B_q = 2 I_q$; char-0 vs char-2 rigidity; $\pi$-adic quadrature theorem & `L_7` kill; 4-part kill on domino holonomy. |
| **Steps 7–11** | `04fa743..cde253b` | Spin-$b$ Hopf/Dirac & Coriolis-Hofstadter inertia duality (`Step 7`); exact $Q_{\mathrm{Lov}}$ kill, real-rootedness of $I(C_7^{\boxtimes n}, z)$, all-$k$ `Las_k` supermultiplicativity, wavefield/local-$P_3^{\boxtimes n}$/Galois audit (`Step 8`); Dual-Bohr frames $Y_2..Y_5$, covering-radius kill on sheared Bragg towers (`Step 9`); Krein-Bessel `Thm 10.2`, weak log-majorization `Prop 10.3`, Stanley–Reisner `Thm 10.6`, exact Krein-Projection Rational-SOS `Thms 10.4–10.5` explaining `Las_2(G_{27}^3)` failure via `Cov(d,t)<0` (`Step 10`); Fourier-dual $\alpha_{\mathrm{tr}}$ `Thm 11.1`, all-field tube-peeling `Thm 11.2`, exact $\mathbb{Z}[\zeta_7]$ `N(det)=2^6 7^8` char-2 vs char-0 separation on $\overline{C_7}^{*2}$ (`Step 11`). |
| **Steps 12–16** | `0b871f4..2bbf36b` | Basis-invariant Core-Sum & Two-Pole Edmonds geometry; `Thm A2` border-minrank collapse; char-2 record `365` (`Step 12`, [`STEP12_TRIAD_SYNTHESIS.md`](../research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md)); Zero-$\{\pm 3\}$ Core-Only Duality `Thms 13.1–13.4` (`Step 13`); Huber-$L^2$ `Thm 14.1` + non-commuting lift & Krein–Schur `Thm 14-3A.2` proving $\alpha(C_5 \boxtimes G_{27}) \le 14$ (`Step 14`); Scale-Free Huber-$L^2$ / Variable-$k$ / `DenseV` `Thms 15.1–15.3` (`Step 15`); **Exact `52/52` closure $\alpha(\mathrm{Z4\_H150\_152\_4D}) = 26$**, division-free **16,802-node $\mathbb{Z}[a,b]$ SLP certifying literal $2 \in I_6(M_{G_{\min}})$**, nonlinear/tracial `Thm 16-B1/B2/B3` (5-line $\alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta_7$), and Full `DualNPA_2^{tr}` beating `Primal Tracial_NC` (`Step 16`, [`STEP16_TRIAD_SYNTHESIS.md`](../research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md)). |
| **Step 17** | `0bc7d35` | Direct all-$n$ attack on $\Theta_{\mathrm{tr}}(C_7) \stackrel{?}{<} \vartheta(C_7)$ (`Thms 17.1–17.4`, `Kill 17-1`): exact operator Core-Sum, $\varepsilon=0$ duality, CPTP `-1/e^{\varepsilon n}` dilution, 4-line Chebotarev $5^n$ support floor, Grassmannian overdetermination `DOF/EQS = 2 * 0.7033^n e^{\varepsilon n} -> 0` (hard padded-classical walls on `C_7^2 (161,16)` & `(C_7^c)^2 (81,20)`), and 2-pt $H_n$-clique dodging (`n >= 2`). Report: [`STEP17_REPORT.md`](../research/06_socratic_steps/socratic_step17_theta_tr_c7/STEP17_REPORT.md). |
| **Step 18** | `a34f5e2` | **Head-to-Head Dual-Front Attack Strictly on $C_7^{\boxtimes n}$ (`8/8 PASS` zero-shared-code audited):** Track 1 proved `Thms 1A-1..3` (exact continuous-torus lattice theory & shifted-floor deletion), exposed the `~3.21` lattice ceiling & Laurent Mahler-measure wall (`0/2,744`), found new verified `0`-conflict lattice records (`d=4: 105`, **`d=6: 1,092`**), proved `Thm 1B-1` (5/5-axis 7-wrap jamming of `I_5(367)` & `721`v slab perfection), **refuted `baseR5`'s `3.259317` ceiling by certifying `368.4179 <= theta(G_710) <= 368.7035` (`theta^2 >= 135,732 > 135,093 = C23^{10}`)**, and audited the exact 16,807-vertex bridge census (`(1,1): 6`, `(2,1): 2`). Track 2 proved `Thms 2A-1..2, 2B-1..2, 2C-1` (closing fixed-degree Void-$W$ `MacroSOS` via exact affine isomorphism $\Sigma_q B_q = 2 I_q$, Void-Schrijver snapping to $\vartheta_7^4$ at $n=4$). Report: [`STEP18_HEAD_TO_HEAD_SYNTHESIS.md`](../research/06_socratic_steps/socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md). |

---

## 4. THE PRESENT — Exact Unified Diagnosis After Step 18

Both fronts have now converged onto a **single crystal-clear structural diagnosis**:

1. **Why almost every upper bound stalls at $\vartheta(C_7) = 3.3177$ (or `3.5`):**
   - Stage 29's `Mixed-Stopband Adversary` ($R = \vartheta_7$) matches real $C_7^5$ codes down to Void covariance effective rank (`3.657` vs `3.689`), generic $\mathbb{F}_7$ Hilbert functions, and 2-body void correlations (`n >= 4`), while `Thm 2C-1` proves fixed-degree Void-$W$ hierarchies add zero algebraic power over vertex `Las_k`, and `Thm 17.2` blocks any `< 5^n`-support frequency restriction.
   - Yet empirically, `alpha_tr(C_7^n)` looks rigidly locked at classical `alpha(C_7^n)` (zero quantum/tracial advantage found up to `r = 16, 20` and `n = 3`, explained by `Thm 17.4`'s `0.7033^n` Grassmannian overdetermination), AND **char-2 vs. char-0 exhibits a massive structural chasm** (`\mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*8}) \le 365 = 2.0907^8 < \bar\vartheta_7^8`, whereas char-0 $\mathbb{C}$ shows zero collapse below $\bar\vartheta_7$ and `Thm 16-3A.2` already certified literal $2 \in I_6(M_{G_{\min}})$!).
2. **Why every constructive primal so far stalls around `3.2588`:**
   - Pure continuous-torus lattices jam near `~3.21`; single-frame discrete champions (`I_5: 367`) are hyper-jammed by 5/5-axis 7-wrap force chains (`Thm 1B-1`) into cavity near-perfection ($\vartheta \le k + 0.009$); and 2-frame rotated unions (`G_710`, `G_bridge900`) genuinely break `H_6`'s `3.2593` cap up to `3.2606..3.2613` (`\vartheta^2 \ge 135,732 > 135,093 = \mathrm{C23}^{10}`), yet stay throttled on finite $m = 2$ squares by extreme 2-frame bridge scarcity (`(1,1): 6`, `(2,1): 2`).

---

## 5. THE FUTURE — Exact Razor-Thin Unsealed Frontier (Step 19+ Battle Plan)

Only **two primary unrestricted avenues** (plus one explicitly designated optional landmark sub-problem) remain unsealed after Stages 1–41 + Steps 1–18:

### Avenue 1 (Dual Front — Proving $\Theta(C_7) < \vartheta(C_7)$ Strictly)
1. **Char-$\neq 2$ Affine Pole-Excluding Obstructions on $\mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*n})$ / $\xi_f(\overline{C_7}^{*n})$ (Exploiting $\det(B_7) = 2$):**
   - `Thm A2` sealed border-rank/projective closure (`= 2^n`), and char 2 collapses $\overline{C_7}^{*8}$ to `365 = 2.0907^8 < \bar\vartheta_7^8`. What remains **completely unsealed** is an **affine char-$\neq 2$ algebraic/Nullstellensatz or compact Hermitian lower bound** placing $\lim_n \mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*n})^{1/n}$ or $\lim_n \xi_f(\overline{C_7}^{*n})^{1/n}$ inside the `W32.3` window $(2.109916264,\;\sqrt{5}]$.
   - Crucial clue: Step 16 `Thm 16-3A.2` already proved literal $2 \in I_6(M_{G_{\min}})$ via a division-free $\mathbb{Z}[a,b]$ SLP on a 15-vertex graph! Can an **all-$n$ inductive char-$\neq 2$ parity Nullstellensatz / non-submodular algebraic invariant** (or a **true non-CVZ point $\Phi \in \Delta(\mathcal{G})$** beating $C_5 \boxtimes G_{27} < 17.5$ as a first test!) separate char-0 OR-power minrank above $\bar\vartheta_7^n$?
2. **Exponential-Degree ($k \sim p_F^{-1} = 1.055^n$) / Truly Global ($\ge 5^n$-Support) Classical Non-Quantum Void Exclusion:**
   - Must explicitly bypass BOTH fixed-degree `Thm 2C-1` AND low-support `Thm 17.2` (e.g., all-$n$ non-linear global combinatorial/analytic bounds on exact `{0,1}` void indicators $W_y = 1 - \sum_{\Delta \in \{0,1\}^n} P_{y+\Delta}$ or genuinely non-univariate growing-degree $\deg = cn$ multivariate SOS — passing `G1` keyed-flat $C_5^4$ and `G_27 < 9` FIRST!).

### Avenue 2 (Primal Front — Proving $\Theta(C_7) > 3.2588407548$ or Testing $\Theta(C_7) = \vartheta(C_7)$)
1. **Multi-Frame ($K \ge 4$ Globally Rotated Dual-Bohr Frames) & Higher-Power ($m = 3, 4$) Unions Over Uncompressed `G_710` / `G_bridge900`:**
   - Step 18 proved uncompressed `G_710` ALREADY has $\vartheta(G_{710}) \in [368.4179, 368.7035]$ (`rate >= 3.260379`) and `G_bridge900` reaches `368.943` (`3.261308`), refuting `H_6`'s `3.2593` cap! Test whether:
     - higher powers $m = 3$ (`d = 15`) or multi-frame unions of $K = 4, 6, 8$ globally rotated Dual-Bohr frames in $d = 5$ sustain higher inter-frame port density and crack `C23` (`3.2588407548`), AND
     - measure how $\vartheta(\bigcup_{j=1}^K I_j)^{1/5}$ scales with $K$ (does multi-frame rotation climb smoothly toward `3.28..3.31`, or plateau?).
2. **Direct Non-Lattice 6D Discrete Search Seeded From New `Y_6 = 1,092` Record (Target `>= 1,198 > C23^6`):**
   - Step 18 jumped pure continuous-torus 6D lattices from `1,050` to **`1,092`** (`+42`, beating `33^2 = 1,089`!). Test whether discrete non-lattice in-box jitter around `Y_6` (and over-dense 6D lattices with `det ~ 1,220..1,350`) can jump `+106` (mirroring `Y_5`: `324` zero-conf lattice $\to$ `356` floored MIS $\to$ `367` discrete code!) to break `1,198` (`> C23^6`).
3. **Aperiodic / Growing-Dimension Asymptotic Families (`d -> \infty`):**
   - Constructive probabilistic-combinatorial (`Rödl nibble`, `template + absorption`, or multi-scale continuous-torus packing) families escaping `NonPerronBarrier.lean`.

### Optional Landmark Sub-Problem (ONLY If Explicitly Requested by User)
- **Unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (`Open Lemma T4-DenseV`, remaining `11.76%` $\Delta_2$ island `s < 0.0993 r`):** All-$r$ Edmonds 3-block basis-minimization + `Thm 15.1` scale-free Huber-$L^2$ / `Thm 16-A1` per-layer duals (already certified `< F_0^8` on `5.76M`v `RawDenseV_#2` in Step 16).
- **Lean 4 Promotion (ONLY when an asymptotic corridor bound moves or user explicitly approves):** Promote zero-computer theorems into isolated `0-sorry` files in `ShannonC7/`.
