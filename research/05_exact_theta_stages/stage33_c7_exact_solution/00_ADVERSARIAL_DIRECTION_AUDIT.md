# Stage 33 Phase 0: Adversarial Strategic Direction Audit

- **Author:** `adversarial-repair` (Claude Opus 5.5 High), Chief Adversarial Strategic Advisor | **Launch:** `#576`
- **Read for this audit:**
  - [CHARTER_STAGE33.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage33_c7_exact_solution/CHARTER_STAGE33.md)
  - [OPEN_PROBLEMS.md](file:///home/callard/shannon/docs/OPEN_PROBLEMS.md)
  - [CORE_THEORY_MAP.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/CORE_THEORY_MAP.md)
  - [STAGE32_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/STAGE32_REPORT.md)
  - My own Stage 29–32 audits, `git log` back to Stage 26, and targeted greps (C23 provenance, Vrana refinement).
- **Corridor (unchanged since Stage 26 Cycle 23):** $3.258840066218353\ \text{[Lean]}\ <\ 3.2588407547\ \text{[d=700]}\ \le\Theta(C_7)\le\vartheta(C_7)=3.3176672074$.
- **Tags:** `[PROVED]`, `[CONDITIONAL]`, `[HEURISTIC]`, `[OPEN]`, `[CORRECTION]`.

---

## 0. Plain-English Verdict

1. **Stages 29–32 were rigorous but did not advance the main problem.** Across four stages and 100+ audited claims, no result moved either side of the corridor. Most theorems were correct. But most effort went to three things that cannot settle unrestricted $\Theta(C_7)$ on their own:
   - **(a) Linear and almost-linear codes.** These need a linear-to-nonlinear bridge that does not exist.
   - **(b) Proving that one more relaxation collapses to $\vartheta$.** Each such proof is correct, and each is a closed door, not an opening.
   - **(c) Small toy models** (RS toys, jamming censuses on known codes). These answer questions about the toys.
2. **The meta-lesson matters more than any single theorem.** Every unrestricted dual we tried was defeated by the same object: a *Lovász ghost*. A ghost is a positive-definite "fake code" of mass about $\vartheta^n$; examples are the tensor power, the telescoped ghost, the $S_n$-average, and the flat optimum. If a constraint is local in the number of points or coordinates involved, some ghost satisfies it up to $e^{o(n)}$. This should become a mandatory pre-flight gate, the **Ghost Bank Gate** (§3), alongside `W32.3`. Had it existed, it would have saved most of Stages 29–32.
3. **The project already has an exact unrestricted framework, but has not used it as one.** Stage 30's coupling-constant identity `R30-1` (the COP($s$) homotopy from Lovász at $s=u_1$ to Motzkin–Straus at $s=1$) is the only exact, unrestricted reformulation we own. It treats both hypotheses on equal footing:
   - $\Theta=\vartheta$ means, essentially, that no **conflict-carrying phase** exists along the homotopy.
   - $\Theta<\vartheta$ means such a phase has positive width.
   - I prove a new sufficiency lemma (**Lemma A33-1**, §4): a *stability* property of near-optimal distributions at **any** single coupling $s_0$ implies $\Theta<\vartheta$.
   - This gives one precise target, a cheap decisive diagnostic (does $n\Lambda_n(u_1^+)$ grow?), and a natural primal dual for Hypothesis B.
4. **Hypothesis B ($\Theta=\vartheta$) has been under-served but also mis-framed.** The charter's claim that $\Theta=\vartheta$ "must be genuinely non-periodic / infinite-state" (citing `NonPerronBarrier.lean`) is **false**: by Fekete, $\Theta=\vartheta$ only requires periodic constructions whose rates *tend* to $\vartheta$ (§5).
5. **Recommendation.**
   - **Retire** Tracks 32-1 (linear) and 32-2 (almost-linear) as tracks. Archive their theorems.
   - **Do not** spend a track proving the 3-point collapse.
   - **Re-engineer Option 4 around one question seen from three sides:**
     - **Track A:** the conflict-phase dual (proves $<$);
     - **Track B:** face-to-code rounding (proves $=$, or quantifies exactly what blocks it);
     - **Track C:** spectral-point engineering with positive controls, the Zuiddam-dual formulation.
   - Every track must pass the Ghost Bank Gate and a positive-control gate (§6).

---

## 1. Honest Ledger: What Stages 29–32 Did for *Unrestricted* $\Theta(C_7)$

| Stage | Main products | Effect on unrestricted $\Theta$ | Honest class |
|---|---|---|---|
| 29 | Section-Gram, Mersenne–Galois $S=C\oplus\{0,1\}^n$, R29-1/2, `G_tree` ceilings | None. The 2-point statements are ghost-satisfiable (I verified this in Stage 29 audits). | Negative knowledge |
| 30 | **R30-1 coupling identity**, $\Lambda_2,\Lambda_3$ slopes, KKT-MILP, Conj D | R30-1 is an **exact unrestricted reformulation**, the one durable asset. The rest went into almost-linear Conj D. | **Asset + side-quest** |
| 31 | `LP_tile`, `C_superboss`, $B_3$-$\mathcal K_1$ SDP, AR-Shadow | All linear-quotient. The $\mathcal K_1$ SDP was later shown to collapse. | Side-quest / negative |
| 32 | R32-6, Nullstellensatz, Sinkhorn (linear); 32-2.A/B (almost-linear); $\mathcal K_1$ collapse, R32-7/8 (3-pt); jamming census | Linear and almost-linear do not touch unrestricted $\Theta$. The $\mathcal K_1$ and 3-pt results are seals. The jamming census restates per-step ratios. | Side-quest / negative |

**Plainly:** 0 corridor movement, about 4 genuinely reusable tools (R30-1, Thm R32-7's fibre-transfer trick, Thm 32-2.C1, Prop R32-6's Poisson-on-zonotope idea), and a large catalogue of correct dead ends.

### 1.1 Corrections the record needs (including my own)
- **`[CORRECTION]` Thm 32-2.A ceiling.** It uses "audited linear lower bound $\Theta_{\rm lin}\ge3.2588407547$ (C23)".
  - C23 is the `d=700` Dinic/slot-split **book** construction (`RESEARCH_DECISION.md`, Cycle 23). It is not a certified linear code.
  - `OPEN_PROBLEMS.md` gives $\Theta_{\rm lin}\in[7^{3/5},\vartheta]$.
  - So the certified necessary ceiling is $\alpha<R_\vartheta-\tfrac35=0.0163$, not $0.0092$.
  - My Phase-3 audit (`#571`) marked 32-2.A **PASS** without checking this provenance. That was an error on my part.
- **`[CORRECTION]` NonPerronBarrier scope.** It rules out a *single* finite automaton whose growth rate *equals* $\vartheta$. It says nothing about $\sup_n\alpha(C_7^{\boxtimes n})^{1/n}$, which is approached by periodic constructions by definition. See §5.
- **`[CORRECTION]` "Routing energy $53/16<\vartheta$ already crossed" (Core Map §4.2).**
  - Stage 32 showed that $\Gamma\le D/a$ (no amplification).
  - It also showed that raw bags give $\Gamma\equiv0$ and that the `92×` jump was padding.
  - Synchronized-product crossings measure a specific code, not all codes. This anomaly should be downgraded.

---

## 2. Drift Diagnosis, Item by Item

### 2.1 Linear and almost-linear (Tracks 32-1, 32-2): **retire as tracks**
- Even a complete proof of $\Theta_{\rm lin}<\vartheta$ leaves unrestricted $\Theta$ untouched.
- The only proposed bridge (GGMT / entropic PFR) transfers doubling with an absolute constant $C_7\gg1$. That constant multiplies exponents, so it destroys any exponent-level gain.
- No other bridge is in sight. The record lower bound is nonlinear, which suggests nonlinear codes are genuinely stronger.
- R32-6 is a nice theorem, but its proof is Poisson summation on the *image of a linear map* (a zonotope). Arbitrary sets have no analogue of that structure.
- Thm 32-2.A is a theorem *about* linear back-ends.
- **Verdict:** archive the results. Keep $\Theta_{\rm lin}$ only as a calibration object (Constitution Rule "Zero Safe-Retreat Drift").

### 2.2 Negative collapse seals ($\mathcal K_1$, $S_3$-3pt): **stop as a track; fold into the Ghost Bank**
- The $\mathcal K_1$ collapse and Thm R32-7 / Lemma R32-8 are correct and useful. They say *which* hierarchies cannot work. The information content of the next seal is small: the pattern is now overwhelming (§3).
- Constructing an exactly flat optimum (upper half of Conj 32-3B.3) is worth doing *only as a ghost-construction exercise*. A flat optimum enlarges the Ghost Bank and so kills a whole class of 3-point arguments at once. It needs no dedicated track.

### 2.3 Parrilo $\mathcal K_2$, Lasserre-2+, "enlarged-volume non-copositive cuts": **only behind the Ghost Bank Gate**
- Obs 32-3B.1b shows one *naive* 4-tensor fails. That is not evidence that $\mathcal K_2$ beats $\vartheta$.
- The ghost family is huge (§3), and fixed-level hierarchies have so far always admitted a ghost.
- **Rule:** before any compute on $\mathcal K_2$, exhibit a *structural* reason that every ghost in the bank fails a level-2 constraint at exponential scale.

### 2.4 Jamming, routing, Section-Gram: **retire**
- These measure per-step ratios $\alpha_n/\alpha_{n-1}$ of *given* codes.
- The routing certificate never exceeds the deficit, and Section-Gram forcing needs Lovász-tight codes, which do not exist under either hypothesis.

### 2.5 Finite records: **already retired, agree**
Per the user. The one exception is §6 Track B's cleaning experiments, which use small $n$ only as testbeds for an *asymptotic* rounding theorem.

---

## 3. The Meta-Lesson: Ghost Universality and the Ghost Bank Gate

**Observation `[HEURISTIC, overwhelming evidence]`.** For $C_7^{\boxtimes n}$, every dual mechanism we tested with constraints of bounded order collapsed to $\vartheta^{n}e^{-o(n)}$. "Bounded order" means $O(1)$ points, $O(1)$ coordinates, product test functions, or 2-point power spectra. Each collapse was certified by an explicit ghost:

| Mechanism | Ghost that defeats it |
|---|---|
| 1-vertex Schrijver, $\mathrm{Las}_{1.5}$ (Stage 23) | $c\mathbf 1_{x\notin N[0]}$ with Lovász tensor |
| R29-2, power-spectrum / 2-point statements | $g_1^{\otimes n}$ |
| Autocorrelation soft tile $(T_n*g_C)\le1$ and $S=C\oplus\{0,1\}^n$ (C1, C2) | $g_1^{\otimes n}$; $h(\pm1)=0.901\ge\frac12$ |
| Fixed-$k$ local lifts (K14-1), $N_+^{o(n)}$ | tensor and local ghosts |
| Parrilo $\mathcal K_1$ (32-3B.1) | telescoped $g^{\rm tel}$, $S_n$-average $\bar g_n$ |
| Full $S_3$-3pt (32-3B.2, conditional) | flat optimum ($C_n=c_*$) |
| Routing energy | padding / raw bags (circular) |

**Why this happens (mechanism).** Every bounded-order constraint is a linear inequality on finitely many marginals of a moment sequence. The Lovász ghosts form a rich family of *positive-definite* moment sequences of mass $\approx\vartheta^n$. Their low-order marginals can be tuned (product structure, telescoping, symmetrization, flattening) to satisfy any finite list of local inequalities while losing only $e^{o(n)}$. Genuine independent sets differ from ghosts only in *global* $\{0,1\}$ structure at scale $\Theta(n)$.

**Ghost Bank Gate (proposed mandatory pre-flight check, alongside `W32.3`):** before any compute, a proposed unrestricted dual must state which of these it violates by $e^{\Omega(n)}$, and why:
- (G1) $g_1^{\otimes n}$;
- (G2) $g_n^{\rm tel}$;
- (G3) $\bar g_n$ ($S_n$-average);
- (G4) the flat optimum ($C_n=c_*$, `#572` joint-flat family);
- (G5) uniform measure on the Lovász face $M_n$ and its marginals;
- (G6) mixtures of the above.

If it cannot name one, it is not run.

---

## 4. The One Exact Unrestricted Framework: Coupling-Constant Phase Diagram

### 4.1 Setup (Stage 30 R30-1, restated)
For $x\in\Delta(\mathbb Z_7^n)$ and $s\in[u_1,1]$, let
$$F_x(s)=x^\top W_s^{\otimes n}x=\sum_{k=0}^n a_k(x)s^k,\qquad a_k\ge0.$$
Here $a_k$ is the mass of ordered pairs at conflict weight $k$; $a_0=\sum x_i^2$ counts the diagonal. Define $m_n(s)=\min_xF_x(s)$. Then:
- $m_n(u_1)=\vartheta^{-n}$ (Lovász), and $m_n(1)=1/\alpha(C_7^{\boxtimes n})$ (Motzkin–Straus).
- $1/m_n(s)$ is supermultiplicative, so $\Theta_{\rm COP}(s):=\lim(1/m_n(s))^{1/n}$ exists and is non-increasing.
- $\Theta_{\rm COP}(u_1)=\vartheta$ and $\Theta_{\rm COP}(1)=\Theta$.
- R30-1: $\frac1n\ln\alpha=\ln\vartheta-\int_{u_1}^1\Lambda_n(s)\,ds/s$, where $n\Lambda_n(s)$ is the minimizer's mean conflict weight (Danskin).

### 4.2 New: stability at one coupling implies a gap

**Lemma A33-1 (log-convex transfer) `[PROVED]`.**
- *Log-convexity.* For every $x$, $f_x(t):=\ln F_x(e^t)$ is convex: it is log-sum-exp of $\{kt+\ln a_k\}$. Its derivative $\kappa_x(e^t)=\sum_kka_ke^{kt}/\sum_ka_ke^{kt}$ (the mean conflict weight) is nondecreasing.
- *Statement.* Fix $u_1\le s_0<s_1\le1$ and $c,\varepsilon>0$. Suppose the following holds for all $n$ and all $x$:
  $$F_x(s_0)\le e^{\varepsilon n}m_n(s_0)\ \Longrightarrow\ \kappa_x(s_0)\ge cn.\qquad(\mathrm{S}_{s_0})$$
  Then $\Theta(C_7)\le\Theta_{\rm COP}(s_1)\le\Theta_{\rm COP}(s_0)\,e^{-\min(\varepsilon,\,c\ln(s_1/s_0))}\le\vartheta\,e^{-\min(\varepsilon,c\ln(s_1/s_0))}<\vartheta$.

*Proof.*
1. **Far from optimal.** If $F_x(s_0)>e^{\varepsilon n}m_n(s_0)$, then monotonicity gives $F_x(s_1)\ge F_x(s_0)>e^{\varepsilon n}m_n(s_0)$.
2. **Near optimal.** Otherwise $\kappa_x(s_0)\ge cn$. Convexity gives $f_x(\ln s_1)\ge f_x(\ln s_0)+cn\ln(s_1/s_0)\ge\ln m_n(s_0)+cn\ln(s_1/s_0)$.
3. **Combine.** So $m_n(s_1)\ge m_n(s_0)e^{n\min(\cdot)}$. Take $n$-th roots, and use $m_n(1)\ge m_n(s_1)$ and $\Theta_{\rm COP}(s_0)\le\vartheta$. $\square$

**Near-converse `[HEURISTIC]`.** If $\Theta<\vartheta$, then $\int\Lambda_n\,ds/s\to I_\infty>0$, so minimizers carry linear conflict on a set of $s$ of positive measure. $(\mathrm S_{s_0})$ asks slightly more: *near*-minimizers too.

**Restatement of the problem.** So, essentially, **$\Theta(C_7)<\vartheta(C_7)$ if and only if the COP homotopy has a conflict-carrying phase of positive width.** In statistical-mechanics terms:
- the order parameter is $\Lambda(s)$;
- the gap is its integral $I_\infty=\ln(\vartheta/\Theta)\in(0,\,0.01789]$ (if $\Theta<\vartheta$), against $0$ (if $\Theta=\vartheta$).

### 4.3 Two exact structural facts that make $(\mathrm S_{s_0})$ attackable
1. **Marginal rigidity `[PROVED]`.**
   - The Lovász face is $M_n=\{x:\operatorname{supp}\hat x\subseteq\{0\}\cup\mathcal Z_n\}$, where $\mathcal Z_n$ is the set of frequencies with some coordinate equal to $\pm3$.
   - For any coordinate set $S$, the marginal $x_S$ has $\hat x_S(\eta)=\hat x(\eta,0)$. So $x_S\in M_{\vert S\vert}$: *every marginal of a Lovász-optimal distribution is Lovász-optimal*.
   - In particular, every 1-coordinate marginal is $\frac17+a\cos(\frac{6\pi t}{7}+\varphi)$ with $\vert\hat x_k(\pm3)\vert\le u_1$.
2. **Exact slope formula on the face `[PROVED]`.**
   - $W_s^{\otimes n}$ is a convolution operator with eigenvalues $\lambda_\xi(s)=\prod_j(1+2s\cos\frac{2\pi\xi_j}{7})$.
   - On $M_n$, only $\xi=0$ and frequencies with *exactly one* $\pm3$ coordinate contribute to $\frac{d}{ds}F_x(u_1)$. This gives
     $$\vartheta^n F_x'(u_1)=\frac{2n}{\bar\vartheta}\;-\;\frac{2\cdot2\cos(\pi/7)}{7}\,\vartheta^n\sum_{k=1}^n\big\langle y_k,\,W_{u_1}^{\otimes(n-1)}y_k\big\rangle,$$
     where $y_k(z):=\sum_t\omega^{-3t}x(z;\,x_k=t)$ is the **$\omega^3$-twisted section** along coordinate $k$.
   - To make the slope small (no conflict phase at $u_1$), $x$ must be strongly phase-locked at frequency 3 along many coordinates.
   - Phase-locking pushes each $\vert y_k\vert$ toward the full marginal $x_{-k}$. That requires $x_k$ to be nearly a function of the other coordinates, and marginal rigidity forbids $x_k$ from being concentrated.
   - **This tension between phase-locking and marginal rigidity is exactly where a stability proof must be found.** It is a concrete analytic problem, with no linear-code assumption.

### 4.4 The decisive first diagnostic (cheap, must run first)
Compute **exact** $n\Lambda_n(u_1^+)=\min_{x\in M_n}\kappa_x(u_1)$ for $n=1,2,3$, and $n=4$ if possible.
- This is a non-convex QP over the face. Use $B_n$-symmetry, primal local search for upper bounds, and $\mathcal K_1$ or branch-and-bound for lower bounds.
- Current data are lower bounds: $2\Lambda_2\ge0.278$, $3\Lambda_3\ge0.259$.

How to read the result:
- **Linear growth** ⇒ $(\mathrm S_{u_1})$ is plausible. Track A attacks it at $u_1$ via §4.3.
- **Bounded** ⇒ the Lovász face contains essentially conflict-free soft distributions. Then **every perturbative-around-Lovász dual is dead.** That covers essentially all of Stages 28–32's duals, so this would be a genuine structural conclusion. The gap, if any, must open at an intermediate $s_0$. Track A moves to $(\mathrm S_{s_0})$ and Track B gets strong encouragement (§6).

Either outcome redirects the program. That is what a decisive experiment should do.

---

## 5. Hypothesis B ($\Theta=\vartheta$): Honest Assessment

- **Not excluded by anything we own.**
  - The data (per-coordinate ratios $(\alpha_n/\vartheta^n)^{1/n}$: $0.904, 0.953, 0.967, \ge0.972, \ge0.982$ for $n=1..5$, and $0.98227$ at $d=700$) are consistent with both a strict gap near $3.26$–$3.28$ and slow convergence to $\vartheta$.
  - The $d=700$ books inherit small-$n$ rates, so they carry no information about the limit.
- **NonPerron is irrelevant to $\Theta=\vartheta$** (§1.1). The correct requirement is a *sequence* of codes with $\alpha_n\ge\vartheta^ne^{-o(n)}$.
- **What a real Hypothesis-B program needs** is a rounding theorem: distributions near the Lovász face that are *conflict-light* (the §4.4 "bounded" branch) must be convertible into hard independent sets with $e^{o(n)}$ loss. Tools: alteration, Rödl-nibble deletion, or absorption. This is the exact primal dual of Track A's stability.
  - If rounding works, $\Theta=\vartheta$.
  - If it fails, the *reason* it fails is a conflict phase, which is Track A's target.
- **What is not a Hypothesis-B program:** more finite-power records, generic "aperiodic" or quasicrystal constructions with no link to the face, or convex Meyer windows (already Class A).

---

## 6. Re-Engineered 3-Track Stage 33 Option 4 (every track attacks unrestricted $\Theta$)

### Track A: Conflict-Phase Dual (target: prove $\Theta<\vartheta$)
- **A1.** Run the §4.4 diagnostic: exact $n\Lambda_n(u_1^+)$ for $n\le3$ (4), and certified $\Lambda_n(s)$ profiles on an $s$-grid. Primal soft codes give lower bounds on $1/m_n$; $\mathcal K_1$ or B&B certificates give upper bounds.
- **A2.** Attack $(\mathrm S_{s_0})$ via §4.3: twisted-section energy against marginal rigidity, plus multi-coordinate marginals. All marginals lie on lower-dimensional faces.
- **A3.** Calibrate:
  - $C_5$: *must fail*, since $I_5^n$ is a zero-conflict face point;
  - $C_6$: *must fail*;
  - $\overline{C_7}$: must be consistent with $\Theta(\overline{C_7})\ge2.0566$.

**Success** means a theorem $\Theta<\vartheta$.

### Track B: Face-to-Code Rounding (target: prove $\Theta=\vartheta$, or quantify the obstruction)
- **B1.** Construct explicit low-conflict distributions on $M_n$ or near it. Use Track A1's minimizers, phase-locked twisted-section designs, and $S_n$-symmetric families.
- **B2.** Prove or refute an asymptotic cleaning lemma: a near-face distribution with conflict weight $\kappa$ rounds to an independent set of size $\ge\vartheta^ne^{-O(\kappa)-o(n)}$.
- **B3.** If $\kappa=o(n)$ is achievable on the face, B2 proves $\Theta=\vartheta$. If $\kappa\ge cn$ is forced, B hands A the proof of $(\mathrm S)$.

Small $n$ are used *only* as testbeds for B2.

### Track C: Spectral-Point Engineering with Positive Controls (target: $\Theta<\vartheta$ via Zuiddam duality)
- By Zuiddam, $\Theta(G)=\min_{F\in\Delta(\mathcal G)}F(G)$. So $\Theta(C_7)<\vartheta$ **iff** some point of the asymptotic spectrum lies below $\vartheta$ at $C_7$. It must then sit in the `W32.3` window $F(\overline{C_7})\in(2.1099,\sqrt5]$.
- Known points (Lovász, fractional Haemers over every field, and Vrana's probabilistic refinement, already shown to collapse on vertex-transitive graphs in `c7_new_math` cycle 23) are all $\ge\vartheta$ at $C_7$.
- **C1.** Candidate construction from COP($s$) or "conflict-aware" regularizations, with each axis tested on small graphs: monotonicity, $\boxtimes$-multiplicativity, $\sqcup$-additivity.
- **C2. Positive-control gate (new, mandatory for A and C).** A mechanism must reproduce *some* known gap $\Theta(G)<\vartheta(G)$ on a graph where it is established, such as Haemers-type graphs where the rank bound beats $\vartheta$. A mechanism that sees no known gap anywhere is not credible on $C_7$.

### Retired or folded
- Track 32-1 and Track 32-2: archived.
- Conj 32-3B.3, Parrilo $\mathcal K_2$, enlarged-volume cuts: only behind the Ghost Bank Gate.
- $\mathbb F_{49}$ MDS scaling, jamming census, routing energy: retired.

### Gates for every track
- `W32.3`;
- **Ghost Bank Gate** (§3);
- **positive-control gate** (C2);
- controls $C_5$, $C_6$, $\overline{C_7}$;
- strict provenance tags;
- zero-shared-code Phase-3 verification.

---

## 7. What I Ask the Think Tank to Challenge (Phase 1, Beat 1)
1. Find a ghost that satisfies $(\mathrm S_{s_0})$'s hypothesis with sublinear conflict for every $s_0<1$. That would make Lemma A33-1 vacuous for $C_7$. Calibrate the attempt on $C_5$, where it must succeed.
2. Track B: is there an *a priori* reason that cleaning must lose $e^{\Omega(n)}$ even at zero conflict? (Galois: the face contains no independent sets. Is that loss quantitative?)
3. Track C: name one candidate functional that is plausibly $\boxtimes$-multiplicative *and* sees $\{0,1\}$ structure, i.e. fails the Ghost Bank by construction.

*Hygiene:* pure analysis plus read-only greps. 0 compute, 0 edits outside `research/05_exact_theta_stages/stage33_c7_exact_solution/`, and `scratch/` is empty.
