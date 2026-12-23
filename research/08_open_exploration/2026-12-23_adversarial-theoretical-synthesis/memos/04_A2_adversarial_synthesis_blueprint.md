# Chair A2 Memo — Adversarial Synthesis & Definitive Build-From Blueprint for $\Theta(C_7)$

**Convocation:** `2026-12-23_adversarial-theoretical-synthesis` (Chair 4 of 4, strictly sequential)  
**Role:** Adversarial Synthesis & Blueprint Architect  
**Inputs Reconciled:** [`01_T1_structural_algebraic.md`](01_T1_structural_algebraic.md) · [`02_T2_analytic_entropic.md`](02_T2_analytic_entropic.md) · [`03_A1_adversarial_redteam.md`](03_A1_adversarial_redteam.md)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23` `d=700`; Lean 4 pure-kernel LB `3.258840066218353`, `ShannonC7/Main.lean`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`, `ShannonC7/LovaszC7.lean`), where $u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581320873712$ satisfies $u_1^3 - 2u_1^2 - u_1 + 1 = 0$.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Compute hygiene:** Zero heavy runs; read-only inspection and synthesis only. No repo files outside this memo were modified.

---

## 1. The True Shape of $\Theta(C_7)$ Today (Executive Map)

After 50 closed obstruction buckets, 102 first-principles entropy phases, Chunk 1's re-audits, and this 4-chair adversarial convocation, **both** hypotheses ($\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$) remain genuinely **open** — and the burden of proof rests equally on both branches. The gap is `0.0588264526479869` (`1.773%` of $\vartheta(C_7)$).

### 1.1 The Strict `< vartheta(C_7)` Landscape (Exact Narrowness of the Surviving Door)

Every classical one-matrix, one-cone, one-rank, and degree-2 relaxation is sealed by a **five-wall structural vise**:

| Wall | Status | Exact Barrier & Hidden Assumption That Forces Collapse |
|---|---|---|
| **Bucket 16** (Fractional / NC Haemers) | `refuted/closed` | $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7)$ over every field, division ring, and $\mathrm{II}_1$ factor. Kills subspace-dimension **submodularity** + monotonicity (and Schatten-$p$ quasi-norms $0<p<1$, Bucket 23; signed/MPS diagonal slices, Bucket 30). |
| **Bucket 38** (Sub/Super-PSD Sandwich) | `proved (written)` / `computer-assisted (exact)` | Any matrix cone with $CP_n \subseteq K_n \subseteq S_+^n$ breaks ComplementDuality (`W32.3`) if $\phi_K(C_7) < \vartheta(C_7)$; any $S_+^n \subseteq K_n$ satisfies $\phi_K(C_7) \ge \vartheta(C_7)$. Kills comparability with $S_+^n$ (incl. $S_{+,k}$, $k=2..7$). |
| **Bucket 39** (Universal Positive-Map Factorization) | `proved (written)` / `numerical` | Every finite linear conic combination $\mathcal{PSD} + \sum_{j=1}^r (\mathrm{id} \otimes \Phi_j^*)(\mathcal{PSD})$ (incl. indecomposable Choi, non-unital, `PPT*`, `R_k*`) satisfies $\phi_{\mathcal{P};D,W}(G) = c_{\mathcal{P}}(D,W)\,\vartheta(G)$ identically (rel err $\le 1.17\times 10^{-6}$). |
| **Stage 29 `Thms S29-A2.1–A2.3`** | `proved (written)` | Every Schatten-$L^p(\tau)$ bilinear fitting bound gives $\Phi_p^{\mathrm{tr}}(G) \ge |V|/\vartheta(\overline{G})$; operator norms ignore traciality; fixed-$k\ge 3$ trace vanishing fails $\boxtimes$-multiplicativity unless already vanishing at $k=2$. |
| **Graph-Poset Pinch** (Buckets 37, 43) | `proved (written)` / `computer-assisted (exact)` | $P_6 \equiv \overline{H_8}$ pins $\phi(P_6) = \phi(\overline{H_8}) = 3$. $H_8 = \overline{\mathrm{Paley}(17)}[S_8] \le C_7$ lifts the co-homomorphism floor to **`3.301694342465`**, leaving a **`0.015973`-wide** sliver `(3.301694, 3.317667)` unless $H_8$ itself shrinks below $\vartheta(H_8)$. On $C_7 \boxtimes \overline{C_7}$, all `11,907` non-diagonal max-IS are redundant; only the `14` diagonals cut. |

Meanwhile, on the optimal Lovász `u_1`-face $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$ (`dim = 7^n - 5^n + 1`), low-order and scalar relaxations collapse identically: 2-point LP / Shor / RLT-2 (Buckets 20, 25, 26), `w3+w5` (now sealed in exact $\mathbb{Q}(\rho)$ for all $d \ge 4$, `Alpha-Audit`), $T_\rho$ / $U^2$ / $U^3$ (Buckets 9, 12, 17, 35), `SDPI` and Borell–Lieb reverse hypercontractivity (`S31_1`), and `R_full, R_J, R_2` on hitting-plane crystals (Bucket 45).

**What actually survived all 50 buckets + A1's audit (`4` narrow doors):**
1. **`S1` — Non-quadratic entropy on $\mathcal{P}_n$:** Only **`R_\varphi`** (and the true gap $H(p) - L_n$, plus $\Phi(\eta) > 0$) has zero counterexamples across Phases 14–102 — **but** `R_\varphi/n` already eroded from `0.05083` (`n=3`) to `0.04508` (`n=42`), has an unguarded `{+1}`/`{-1,+1}` blind spot, and vanishes identically on any $\vartheta^n$-attaining code ($C_5^{\boxtimes 2k}$).
2. **`S2` — Coupled `lam_row` + `G_2` (and `G_3, G_4`) in synchronous 3-color tracial NPA-2:** Narrower than advertised before this convocation (at $d=2$, `exp206` is **100%** the 2-block signed-$T$ relaxation $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ of classical $\vartheta_3^{S_3}$), yet **still genuinely open** because `Alpha-Audit`'s `s_d` lift fails `lam_row` and `G_2` (§2.2).
3. **`S3` — Global non-submodular, non-conic, or infinite-dimensional Vrana points:** No candidate currently exists; any candidate must clear Buckets 16 + 38 + 39 + Stage 29 `S29-A2` + $P_6=3$ + $H_8=3.301694$ simultaneously (Move 3c).
4. **`S5` / `S6` boundaries:** Unrestricted entanglement-assisted $\alpha^*(C_7^{\boxtimes 2}) \in \{10, 11\}$ (needs degree-4 NPA or $m=11$ POVM), coupled $\vartheta_3^{S_3}$ asymptotics (`d=4: 119.5367`), proportional-rank Track M $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$, and non-uniform weighted $C_5$ (Track W).

### 1.2 The Equality `= vartheta(C_7)` Landscape (Why Lower Bounds Stay Stuck at `3.25884`)

The `0.05883` lower-bound gap is **weak evidence against equality** because exact structural theorems forbid *every* standard equality mechanism on $C_7$:
- **`NonPerronBarrier.lean` (`proved (Lean)`):** $\vartheta(C_7)$ is a root of $y^3 + 7y^2 - 49y + 49 = 0$, with real conjugates $\vartheta_7 \approx 3.317667$, $\sigma(\vartheta_7) \approx +1.274127 \in (0, \vartheta_7)$, and $\theta_3 \approx -11.591794$ ($|\theta_3| > \vartheta_7$). No power $\vartheta(C_7)^d$ is rational or a Perron number — ruling out **every** single finite nonnegative integer transfer matrix, fixed-window Pisot cut-and-project set, finite-state automaton, and periodic block code.
- **Theorems `R7`, `R8`, `R8'` (`proved (written)`):** Every finite family of $\vartheta$-tight vertex-transitive relations fails to certify $\Theta(C_7) = \vartheta(C_7)$ whenever $\vartheta(G)$ has a real conjugate in $(0, \vartheta(G))$. **Among all odd cycles, only $C_3, C_5, C_9$ are Galois-silent** (every exact Shannon capacity known today is Galois-silent). $C_7, C_{11}, C_{13}, \dots$ all carry a positive conjugate in $(0, \vartheta)$ and require genuinely infinite / non-tight limits or non-Galois-tight ($\gamma > 0$) catalysts (`R12`).
- **True one-way implication of $Q_H = C_7^{\boxtimes 3}/H$ (`computer-assisted (exact)` + `proved (written)`):** Every IS in $Q_H^{\boxtimes k}$ lifts to an $H^k$-invariant IS of size $7^k|S|$ in $C_7^{\boxtimes 3k}$, giving
  $$\Theta(Q_H) \;\le\; \frac{\Theta(C_7)^3}{7} \;\le\; \frac{\vartheta(C_7)^3}{7} = \vartheta(Q_H) \approx 5.216755.$$
  - **Valid:** $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (one-way).
  - **Invalid:** $\Theta(Q_H) < \vartheta(Q_H)$ does **NOT** imply $\Theta(C_7) < \vartheta(C_7)$ — it only kills the $Q_H$-quotient equality route.
  - Moreover, $Q_H$ inherits $\sigma(\vartheta(Q_H)) = \sigma(\vartheta_7)^3/7 \approx 0.2955 \in (0, \vartheta(Q_H))$, so `R7/R8/R8'` apply to $Q_H$ verbatim. `alpha(Q_H^2) = 21` (`sqrt(21) = 4.582576`, lifted $C_7^{\boxtimes 6}$ code `1,029` vs. Lean record `1,120`) rules out competitive $k=2$ blow-ups of $Q_H$, **not** $\Theta(Q_H) = \vartheta(Q_H)$ or $\Theta(C_7) = \vartheta(C_7)$.

### 1.3 Four Verified Errata & Catches from This Convocation

All four catches were independently verified by Chair A1 and must be applied to repo docs (see §4):

1. **[`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) L61 (reversed $Q_H$ implication):** Currently states *"Any sub-$\vartheta(Q_H)$ multiplicative bound kills $\Theta(Q_H) = \vartheta(Q_H)$ (and proves $\Theta(C_7) < \vartheta(C_7)$!)"*. **FALSE** — remove the parenthetical claim (one-way only: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$).
2. **Bucket 49 [`README.md`](../../2026-12-21_quantum-alphaq-c7-exact-certs/README.md) L14 typo:** States $\vartheta(C_7)^3 \approx 36.517347$. **Exact value:** $\vartheta(C_7)^3 = \mathbf{36.517283269184}$ (error `+6.4e-5`).
3. **Phase-97 algebraic identity (`proved (written)`):** The Phase-97 linear `F_2` recurrence fixed point `p* = 0.5260475418008436` equals **$\frac{2u_1}{1+2u_1} = 0.5260475418008435$** identically — the exact move probability $\Lambda$ of the full 3-symbol tilted fiber `{-1, 0, +1}` at $s = u_1$.
4. **`Track M` naming collision:** [`socratic_step19_blackboard/track_m/TRACK_M_REPORT.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md) is Step 19's **multi-frame union** study (`G_710`, `G_712`, `alpha = 367 OPT`), **NOT** Seam `S6`'s mixed Lovász–Motzkin kernel $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$, which lives in [`CYCLE21_UR1PP_REPORT.md`](../../../research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md).

*(Also corrected inline: Chair T1 Headline #2 overclaimed that `Alpha-Audit`'s `0.591009 * vartheta^d` lift bounds `exp206`'s entire active core `(Z_a, Y_1, lam_sum, lam_row)`. T2 and A1 proved that `Alpha-Audit`'s `s_d` lift violates `lam_row` and `G_2`; accepted in full below.)*

---

## 2. Final Reconciled Verdict Ledger

### 2.1 Mechanisms `T1-1..T1-3` & `T2-1..T2-3`

| ID | Mechanism | Final Verdict | Why (Accepting All A1 Corrections) | Role in Blueprint |
|---|---|---|---|---|
| **`T1-1`** | Exact `u_1`-Face Signed-3-Point `G_1` Obstruction (`S1 × S2`) | **`WOUNDED`** *(subsumed by `T2-2`)* | Drops `G_2 = D - T >= 0` (which `Alpha-Audit`'s `s_d` fails at $d=2$); strictly weaker than classical $\vartheta_3^{S_3}$; conflates $\eta=0$ feasibility with $\Phi(\eta)>0$. | Absorbed into Move 2 (Variant A) with `lam_row` + `G_2` restored. |
| **`T1-2`** | `Alpha-Audit`'s `s_d` Lift vs. `(M_b, G_2, G_3, G_4)` + `Circ45/47` & $Q_H$ | **`WOUNDED`** *(half-resolved; secondary test kept)* | Primary `s_d` check is already settled: `M_b >= 0` all $d$ (`proved (written)`, T2), `G_3, G_4 > 0` at $d=2$, `G_2 < 0` (`-3.55e-3`, $d=2$), and T1 omitted `lam_row` (`O(1.9336^d)` abs / `O(0.5828^d)` rel). | Secondary target (`Circ45/47` & $Q_H$) kept in Move 2 (Variant B). |
| **`T1-3`** | `R12` Two-Gadget Catalyst $\Phi_{1/2}(A\boxtimes B) > \Phi_{1/2}(A)\Phi_{1/2}(B)$ + `Q_H` JSR/$S$-adic Blueprint | **`KILLED`** | Duplicate of Round-7 `R12` door (`BREAKTHROUGHS.md` §6.2, `round7_derivation.md`) and `FS-3`; non-constructive (refuting a sufficient obstruction builds zero bound on $\Theta(C_7)$); no concrete matrices $(M_0, M_1)$ specified. | Dropped from immediate tests; JSR reframed constructively in Move 3b. |
| **`T2-1`** | Piecewise-Linear Convex-Envelope `R_{\mathrm{conv}\text{-}J}` & Stay/Move–Chiral Decomposition | **`SURVIVES`** | Sign audit **PASS** (`-2.22e-16`, 200k Dirichlet draws): $-\ln c \le \varphi_3^{\mathrm{conv}}(c) \le \varphi_3(c) \le H(q_i)$ is exact and valid; zero prior art. **Caveat:** discards `41%–82%` of `R_\varphi`'s gain over $-\ln c$ (`100%` at $c=1/2$) and still vanishes on $\vartheta^n$-codes. | **Move 1** (`< 5 s` fast falsifier on saved `n=6, 12` witnesses). |
| **`T2-2`** | `lam_row`-Enforced Signed-$T$ + `u_1`-Face 3-Replica Hybrid (`S1 × S2`) | **`SURVIVES`** | Cleanly repairs `T1-1` & `T1-2` by retaining `lam_row` and `G_2`. **Caveat:** still strictly weaker than classical $\vartheta_3^{S_3}$, so exposed to `(3/7)^d` decay if $\vartheta_3^{S_3}/\vartheta^d \to 1$. | **Move 2** (`< 30 s` decisive `S2` probe + Variant A). |
| **`T2-3`** | `B_0`-Shell-Conditioned Entropy / Uncertainty Dual for `Phi(eta)` | **`WOUNDED`** *(no independent dual)* | Three fatal wounds: (1) shell bounds are strictly implied by the single quadratic energy constraint; (2) `max-atom LP` ($n=1..3$) & `DNN/Shor` ($n=1,2$) already hit trivial $\vartheta^{-n}$ at $\eta=0$, and `T2-3` offers no new non-DNN cut; (3) Fannes–Audenaert blows up exponentially (`(λ_0/λ_2)^0.8 = 2.2802 > λ_0 = 2.1099`) for any fixed $\eta > 0$. | Parked; only its $G_{27}$ positive-control note carries over. |

### 2.2 Reconciled Exact Status of Bucket 49 (`exp206` / `exp211`) & `Alpha-Audit`

- **Exact mathematical identity (`computer-assisted (exact)` + `proved (written)`):** `exp206` ($d=2$, refuting $k=11$) and `exp211` ($d=3$, refuting $k=36$) implement the **signed-$T$ (no $T \ge 0$) $S_3$-symmetric relaxation of classical 3-point Terwilliger/Lasserre $\vartheta_3^{S_3}$**:
  $$\alpha(C_7^{\boxtimes d}) \;\le\; \vartheta_3^{S_3}(C_7^{\boxtimes d}) \;\le\; \alpha_{qc}^{\mathrm{NPA\text{-}2}}(C_7^{\boxtimes d}) \;\le\; \tilde\vartheta_{\mathrm{tr}}^{(M_a, G_1)}(C_7^{\boxtimes d}) \;\le\; \vartheta(C_7^{\boxtimes d}).$$
  `coeff_t == 0` (`35/35` at $d=2$, `406/406` at $d=3$) is a **weak-duality necessity** for free-signed $T$, *not* absence of 3-color coupling (`||W_T||_F = 330,931.58` at $d=2$). It uses **zero** commutators, **zero** degree-4 moments, and **zero** Bell/CHSH inequalities.
- **Zero-solver collapse proof at $d=2$ (`computer-assisted (exact)`):** In [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json) (`eps = 1.445400`), `Z_b`, `Y_2`, `Y_3`, and `Y_4` are pure interior-margin noise ($\varepsilon I$; `||Y_4 - eps*I||_F = 0.002187` from rounding residual `res_t`). Zeroing all four and shifting `lam_sum += eps` drives `const` **4.78× more negative** (`-0.999853 -> -4.775592`) while preserving `max|coeff_t| = 0.005` (rel `1.5e-8`) and `max(coeff_p) <= -1.316`. Thus `exp206` at $d=2$ is **purely the 2-block core $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$**.
- **`exp211` summary-only caveat at $d=3$:** Only [`cert_alphaq_c7cube_le_35_exact_Q_summary.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7cube_le_35_exact_Q_summary.json) is saved (`k=36`, `40` PD $B_3$-blocks, `gershgorin_delta = 3.543e-6`, `n_t_exact_zero = 406`), **not** the full $316\times 316$ dual matrices. Whether `Z_b, Y_2, Y_3, Y_4` also drop to $\varepsilon I$ at $d=3$ is **unverified** until Move 2 re-solves and dumps the dual.
- **Empirical deficit decay vs. `(3/7)^d`:** Integer-cutoff deficits shrink from `9.148%` (`d=2`, `10/vartheta^2`) to `4.155%` (`d=3`, `35/vartheta^3`) — ratio **`0.4542`** vs. **`3/7 = 0.4286`** (classical `Las 1.5`: `6.79% -> 3.81%`, ratio `0.561`; classical `theta_3` at `d=4`: `1.333%`, ratio `0.321` from `d=3` cutoff). Caveat: `10` and `35` are integer cutoffs, not continuous SDP optima.
- **Exact `Alpha-Audit` status (reconciling T1 vs. T2 + A1's all-$d$ law):**
  - `M_a >= 0`, `G_1 >= 0`: hold for all $d \ge 1$ (`proved (written)`).
  - `M_b = (1/N)I - P_mat >= 0`: holds for all $d \ge 1$ after rescaling $P = \frac{s_d}{N(\vartheta^d - 1)}$ (`proved (written)`, T2; verified A1).
  - `G_3, G_4`: strictly positive at $d=2$ (`+0.369811`, `+0.103885` unrescaled; `+1.102e-2`, `+4.112e-3` rescaled).
  - `G_2 = D - T`: **fails at $d=2$** (`-3.552935e-3` unrescaled; `-9.234919e-5` rescaled).
  - **`lam_row` exact all-$d$ residual law (`proved (written)` / verified to `5.33e-14` at $d=3$, A1):**
    $$\frac{1}{p_u}\sum_{v \in W \setminus N[u]} q(0,u,v) \;=\; (k - 2) \;+\; 2(1 - \beta) \;+\; \beta\,\alpha_1^d \prod_{j=1}^d (g_1 * g_1)(u_j).$$
    Because $\alpha_1(g_1 * g_1)(0) = \mathbf{1.933624} > 1$, the mismatch diverges as **$O(1.9336^d)$ absolute** (fatal to naive Gershgorin repair inside `G_1 = D + (k-2)T`) yet decays as **$O((1.9336/3.3177)^d) = O(0.5828^d)$ relative to $k$**. Thus Seam `S2` remains **genuinely open** specifically through `lam_row` + `G_2` (and `G_3, G_4` at $d \ge 3$) — unless classical $\vartheta_3^{S_3}(C_7^{\boxtimes d})/\vartheta(C_7)^d \to 1$ first, which kills `exp206`/`exp211` automatically.

---

## 3. Top Surviving Build-From Mechanisms (Ranked Executable Blueprint)

Execute strictly in order (cheap binary falsifiers before any heavy campaign). Every step uses single-threaded local macOS execution (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`) and passes `python3 -B -W error`.

---

### Move 1 (Fastest, `< 5 s`) — Test `T2-1` (`R_{\mathrm{conv}\text{-}J}` & Stay/Move–Chiral Split) on Saved Hitting-Plane Witnesses

**Target Seam:** `S1` (all-$n$ `u_1`-face entropy).  
**Exact broken assumption:** Replaces Bucket 45's collapsed $-\ln c$ (`R_J, R_2`) with the exact piecewise-linear lower convex envelope $\varphi_3^{\mathrm{conv}}(c) = \max\{2\ln 2(1-c),\; \ln 3 - 6\ln(3/2)(c - 1/3)\}$, and splits $H(q_i) = [h_2(\alpha_i) - \alpha_i\ln(1/u_1)] + \alpha_i h_2(q_{i,+}/\alpha_i)$ to measure the `{+1}`/`{-1,+1}` blind spot directly.

- **Exact saved witnesses to evaluate** (hardcoded verbatim from [`PHASE27_SYNTHESIS.md`](../../2026-12-21_shannon-c7-first-principles-program/PHASE27_SYNTHESIS.md) & [`PHASE46_SYNTHESIS.md`](../../2026-12-21_shannon-c7-first-principles-program/PHASE46_SYNTHESIS.md), plus standard `n=3` baseline and `n=9` witness from Phase 46 cross-ref):
  1. **`n=6` Crystal `K`** (`basis = (1,1,2,4,6,4), (5,3,2,1,5,6)`): verify `R_full = -0.065347`, `R_J = +0.105649`, `R_2 = +0.190253`, `R_phi = +0.328820`, `H-L = +0.588069`.
  2. **`n=6` Crystal `K*`** (`basis = (4,2,1,4,3,0), (4,3,1,1,0,2)`): verify `R_J = -0.020398`, `R_2 = +0.030747`, `R_phi = +0.328195`, `H-L = +0.588069`.
  3. **`n=12` Primary Swap Crystal `A` (`D=171`, `rank 4`, `2400` nonzero codewords hitting `{3,4}`):**
     ```text
     K = [[4,5,0,5,2,1,0,3,4,4,0,1],
          [5,3,4,5,5,6,0,3,1,2,0,5],
          [0,0,0,0,0,0,0,2,3,2,0,1],
          [0,0,0,0,0,0,3,0,0,1,2,5]]
     ```
     Verify `R_2 = -0.091654324888`, `R_J = -0.154220326134`, `R_full = -0.200704186987`, `R_phi = +0.631184166760`, `H-L = +1.176138541482`.
  4. **`n=12` Witness `B` (`D=149`):** same `K` with row 4, col 7 (1-indexed) edited `0 -> 5`; verify `R_2 = -0.012314902275`, `R_phi = +0.658238108061`.
  5. **Controls:** `n=3` baseline hitting crystal (positive control), `C_5^{\boxtimes 2}` max-code law (`0.000000` exact calibration), and `n=9` Phase-46 baseline (`R_2 = +0.006291`, `R_phi = +0.429683`).
- **Quantities to compute on every witness:**
  - $R_{\mathrm{conv}\text{-}J}(p) = \sum_{i=1}^n \varphi_3^{\mathrm{conv}}(\mathbb{E}_q[C_i]) - n\Lambda_n\ln(1/u_1)$ (default ordering AND sampled/max permutation $\max_\pi R_{\mathrm{conv}\text{-}J}^{(\pi)}$; all `5,040` orders on `n=6`).
  - Intermediate non-Jensen $R_{\mathrm{conv}}(p) = \sum_{i=1}^n \mathbb{E}_q[\varphi_3^{\mathrm{conv}}(C_i)] - n\Lambda_n\ln(1/u_1)$ (separates Jensen loss from the `41%–82%` concave-arch loss!).
  - Exact stay/move–chiral per-coordinate profile: $S_i = \mathbb{E}_q[h_2(\alpha_i) - \alpha_i\ln(1/u_1)]$ vs. $\chi_i = \mathbb{E}_q[\alpha_i h_2(q_{i,+}/\alpha_i)]$, plus fraction of mass on 1-sided moves `{±1}` / `{0, ±1}`.
- **Exact Binary Decision Criterion:**
  - **PASS (`T2-1` alive for Move 3a):** $R_{\mathrm{conv}\text{-}J} > 0$ on ALL witnesses (including `n=6 K*` AND `n=12 A, B`), AND stays bounded above `0` across coordinate permutations. Then immediately test the **fixed-slope linear dual** (choose slope $m_i \in \{2\ln 2,\, 6\ln(3/2)\}$ per coordinate!) on a `d=12..24` adversarial sweep.
  - **SPLIT (`R_{\mathrm{conv}} > 0` but `R_{\mathrm{conv}\text{-}J} \le 0`):** Proves the convex envelope works **only** pointwise — Jensen over $C_i$ kills positivity, directing Move 3a straight to **per-fiber / stay-move–chiral** inequalities (non-Jensen).
  - **FAIL (`R_{\mathrm{conv}\text{-}J} \le 0` AND `R_{\mathrm{conv}} \le 0` on `n=12`):** Kills the linear lower envelope outright (confirming A1's `41%–82%` loss warning) — **only** the true concave arch ($\varphi_3'(1^-) = -\infty$ and V-cusp at $1/2$) and chiral entropy $\chi_i$ carry `R_\varphi`'s survival! Go straight to Move 3a's curved/cusp attack.

---

### Move 2 (`< 30 s` Decisive `S2` Probe) — Test `T2-2` (2-Block Core vs. Full 6-Block) on `Circ45/47`, $Q_H$, $C_7^{\boxtimes d}$ ($d=2,3,4$), & Variant A

**Target Seam:** `S2` (× `S1` & `S4`).  
**Exact broken assumption:** Restores **`lam_row`** and **`G_2`** (which `Alpha-Audit`'s `s_d` lift fails by `O(1.9336^d)` abs and `-3.55e-3` at $d=2$) and directly tests whether Bucket 49 avoids Bucket 44's `F_del` failure and `(3/7)^d` decay.

- **Sub-probe 2a (`Circ(45;{1,13})`, `Circ(47;{1,13})`, and $Q_H$ — continuous $k$):**
  Run **both** the 2-block signed-$T$ core `(M_a, G_1, lam_sum, lam_row)` AND the full 6-block `exp206` SDP `(M_a, M_b, G_1, G_2, G_3, G_4, lam_sum, lam_row)` (with $T \in \mathbb{R}^{S_3}$ free in sign, dualized with `CLARABEL` + independent `SCS`/rational check) on:
  1. **`Circ(45;{1,13})`** and **`Circ(47;{1,13})`** (Bucket 44's exact `F_del` counterexamples): compare $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{core}}$, $\tilde\vartheta_{\mathrm{tr}}^{6\text{-blk}}$, classical $\vartheta_3^{S_3}$, and $\vartheta$. Also check `F_del` directly (does deleting 1 vertex raise/lower the ratio?).
  2. **49-vertex quotient $Q_H$** (`vartheta(Q_H) = 5.216755`, `alpha(Q_H^2) = 21`): compute $\tilde\vartheta_{\mathrm{tr}}^{6\text{-blk}}(Q_H)$ and $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{core}}(Q_H)$ (vs. `alpha(Q_H)` and `5.216755`!). *Note: keep conclusion strictly honest — even $\tilde\vartheta_{\mathrm{tr}}(Q_H) < \vartheta(Q_H)$ kills **only** $\Theta(Q_H) = \vartheta(Q_H)$, NOT $\Theta(C_7) = \vartheta(C_7)$!*
  3. **Calibration Quartet:** `C_5` (`sqrt(5)` / `alpha=2`), `C_5^{\boxtimes 2}` (`5`), keyed-flat `C_5^{\boxtimes 4}` (`25` feasible), `P_6` (`3`), `Cbar_7` (`2`), `H_8` (`>= alpha(H_8)`), `G_27` (`<= 9`, check if strictly `< 9`).
- **Sub-probe 2b (Continuous `d=2, 3, 4` deficit ratio & `exp211` dual dump):**
  - Re-solve `exp206` (`d=2`) and `exp211` (`d=3`) for the **continuous** optimum (not just integer `k=11, 36`) and **save full dual block diagnostics** at $d=3$ to check explicitly whether **`Z_b, Y_2, Y_3, Y_4` also collapse to $\varepsilon I$** at $d=3$ (resolving the `exp211` summary-only caveat!).
  - Compute the exact **continuous** deficit ratio $r_{2\to 3} = \frac{1 - k_3^*/\vartheta^3}{1 - k_2^*/\vartheta^2}$ against `(3/7) = 0.428571` (and compare `(core)` vs. `(6-blk)` — if `core == 6-blk` at $d=2, 3$, `G_2, G_3, G_4, M_b` are completely slack!).
  - If feasible in $B_4$-irrep coordinates (or on remote `wick` if dense matrix > `N=500`), evaluate $d=4$ (`vartheta^4 = 121.152193`, classical `theta_3 = 119.5367`, deficit `1.333%`) and compute $r_{3\to 4}$ against `3/7 = 0.428571` and `0.5828` (A1's `lam_row` relative decay rate!).
- **Sub-probe 2c (Variant A — `S1 × S2` face test at $d=3, k=\vartheta^3$):**
  Solve $B_3$-symmetrized `(M_a, G_1, G_2, lam_sum, lam_row)` with $T$ free in sign and the exact `u_1`-face pin $\widehat{P}(\xi) = -\frac{1}{N(k-1)}$ ($\forall \xi \in B_0(3)\setminus\{0\}$) at $k = \vartheta(C_7)^3 = 36.517283$ (control: `G_27` at $k=9, \eta=0$ must be infeasible; `C_5^2` at $k=5, \eta=0$ must be feasible).
- **Exact Binary Decision Criterion:**
  - **S2 COLLAPSE SIGNAL:** `core == 6-blk` at $d=2, 3$, `Z_b, Y_2, Y_3, Y_4 == eps*I` at $d=3$, `r_{2->3} ≈ r_{3->4} ≈ 0.43–0.58` (tracking `(3/7)^d` or A1's `0.5828^d`), AND `Circ45/47` show the same `F_del` failure. Then Bucket 49 is strictly a finite-power conditioning shadow of classical $\vartheta_3^{S_3}$ — stop chasing `exp206` lifts for all-$d$ $\Theta(C_7) < \vartheta(C_7)$ and pivot directly to checking `S5` / degree-4 / Move 3.
  - **S2 BREAKOUT SIGNAL:** `G_2` or `G_3/G_4` binds strictly at $d=3$ (`6-blk < core` strictly), OR `r_{2->3}, r_{3->4} >> 0.65`, OR Variant A is **infeasible** at $d=3, k = \vartheta^3$ (`eta = 0`). Immediately promote the active binding block (`G_2`, `G_3/G_4`, or `lam_row` + `B_0=0`) to a symbolic $d$-inductive dual ansatz on `wick`!
  - **S4 BONUS:** If $\tilde\vartheta_{\mathrm{tr}}^{6\text{-blk}}(Q_H) < \vartheta(Q_H)$ strictly (especially $< 5$), record that $\Theta(Q_H) < \vartheta(Q_H)$ is refuted outright (closing the $Q_H$-quotient equality route while keeping $\Theta(C_7)$ open).

---

### Move 3 (Genuine All-$n$ Invention Paths — Run After Moves 1 & 2 Report)

#### Move 3a — Analytic All-$n$ Proof Attack on `R_\varphi` (`S1`, Exploiting the Exact Cusp & Tangent)
*If Move 1 shows `R_{\mathrm{conv}\text{-}J}` fails (or only `R_{\mathrm{conv}}` / `R_\varphi` survives), stop linearizing $\varphi_3$ and attack the **exact three analytic features** that `R_{\mathrm{conv}\text{-}J}` dropped:*
1. **Exploit the vertical tangent $\varphi_3'(1^-) = -\infty$ (`\varphi_3(1-\epsilon) \sim \frac{\epsilon}{2}\ln\frac{2}{\epsilon}`):** Standard quadratic collision bounds (`R_2`, `R_J`) pay linear cost $\epsilon$, missing the $\ln(1/\epsilon)$ gain on nearly deterministic coordinates $C_i \in [0.7, 0.99]$ where `R_\varphi` earns up to **`+0.129` nats/coord** (`3.145×` over $-\ln C$ at $C=0.99$). Formalize a **non-linear self-bounding / Fannes–entropy inequality** on the tilted pair law $q(x, y)$ that preserves the $\epsilon \ln(1/\epsilon)$ factor.
2. **Exploit the V-cusp at $C = 1/2$ (`\varphi_3(1/2) = \ln 2`, slope jump `-1.386 -> -2.433`):** Every asymmetric binary split `{0, ±1}` sits near $C_i = 0.540958$ (`R_\varphi` loss = **`0.000000`** vs. `R_2`'s `0.0372`!). Target an exact **conditional 3-symbol Markov/martingale lower bound** keeping $(\alpha_i, C_i)$ coupled — using T2's exact zero-loss stay/move–chiral identity:
   $$H(p) - L_n \;=\; \sum_{i=1}^n \mathbb{E}_q\Big[h_2(\alpha_i) - \alpha_i\ln(1/u_1) \;+\; \alpha_i\, h_2\!\big(q_{i,+}/\alpha_i\big)\Big].$$
3. **Eliminate single-ordering fragility & stress-test non-crystal extreme points:** Every previous negative test (Phases 14–102) scanned **linear `F_2` hitting-plane crystals** $K^\perp$. Before investing months in an all-$n$ proof of `R_\varphi \ge cn`, explicitly test **non-linear extreme points of $\mathcal{P}_n$** (`n=6, 9, 12`) designed to trigger `R_\varphi`'s exact blind spot: front-loading entropy in coordinates `1..k` to concentrate late-coordinate mass onto `{+1}`/`{-1, +1}` (where $h_2(\epsilon) - \ln(1/u_1) \to -0.5889$).
   - **If a non-crystal breaks `R_\varphi \le 0`:** That closes `R_\varphi` cleanly without touching true $H(p) - L_n$, forcing direct attack on $\alpha_i$-aware stay/move–chiral inequalities or the full $H(p) - L_n$ gap.
   - **If `R_\varphi` survives even adversarial blind-spot distributions:** Focus strictly on an inductive/martingale proof using the `B_0 = 0` Fourier condition to bound the total fraction of late-coordinate `{+1}`/`{-1,+1}` moves!

#### Move 3b — Equality-Side / Non-Periodic Construction Landscape (`S4`, Beyond `d=700`)
*Because `NonPerronBarrier.lean` + `R7/R8/R8'` explain why `C23` (`3.25884`) cannot reach `3.31767` via any single transfer matrix, a serious equality-side push must construct concrete aperiodic objects — NOT repeat `R12` obstruction notes:*
1. **Concrete switching-matrix / JSR construction (fixing `T1-3` / `FS-3` vaporware):** Extract the **actual finite alphabet of row-transition compatibility matrices** $(M_0, M_1, \dots, M_{r-1})$ from the audited `d=700` row-dependent `C23` construction (`3.2588407547461085` / Cycle24A `3.2588407547489267`). Compute certified lower/upper bounds on $\operatorname{JSR}(M_0, \dots, M_{r-1})^{1/k}$ (Gripenberg / invariant-polytope algorithm on `wick`) — turning row-dependent substitution from an opaque heuristic into a rigorous non-Perron spectral-radius lower bound!
2. **`Q_H` higher-power structure (only if Move 2a leaves $\tilde\vartheta_{\mathrm{tr}}(Q_H) \ge 5.216755$):** Check whether non-periodic / `S`-adic codes on $Q_H^{\boxtimes k}$ (`k = 3, 4`) beat the lifted `C23` benchmark `3.25884^3 / 7 = 4.944147`, testing if $H$-invariance helps or blocks the aperiodic transition.
3. **Strict `R12` discipline:** Do **not** spend compute testing $\Phi_{1/2}(A\boxtimes B) > \Phi_{1/2}(A)\Phi_{1/2}(B)$ unless paired with a *constructive* extraction rule mapping a gap witness into an actual candidate monotone $\vartheta$-derivation or inequality on $\Theta(C_7)$.

#### Move 3c — Exact Escape Criteria for Any Brand-New Seam `S3` Functional
*Zero numeric sweeps are permitted on any new global graph functional $\phi$ unless its **written definition** explicitly violates **every single** hypothesis below and passes every calibration check:*
1. **Breaks Bucket 16:** Not derived from a submodular, monotone rank over any field, division ring, or $\mathrm{II}_1$ factor (and not a Schatten-$p$ quasi-norm $0<p<1$).
2. **Breaks Bucket 38:** Defined by a matrix cone $K_n$ that is **neither** contained in $S_+^n$ (with $CP_n \subseteq K_n$) **nor** contains $S_+^n$ — and obeys mixed-tensor closure $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$ (`Beta-InverseCone`).
3. **Breaks Bucket 39:** Not a finite linear conic combination $\mathcal{PSD} + \sum_{j=1}^r (\mathrm{id} \otimes \Phi_j^*)(\mathcal{PSD})$ — e.g., an **infinite-dimensional** limit, **nonlinear** / convex-corner operation, or **non-conic** asymptotic regularization.
4. **Breaks Stage 29 `Thms S29-A2.1–A2.3`:** Does not rely on orthogonality $A_u^* A_v = 0$, pure operator-norm objectives, or naive fixed-arity $k\ge 3$ trace vanishing.
5. **Clears the full Calibration Quartet + Poset Pinch immediately:**
   - `W32.3`: $\phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5}]$ (self-polar or pyramid-cap $r_7 \in (0.301417, 0.302875]$ if `H_8` unshrunk, $(0.301417, 0.306858]$ if `H_8` shrunk).
   - `C_5` = $\sqrt{5}$ and nonlinear keyed-flat $C_5^{\boxtimes 4} \ge 25$ (zero overkill).
   - `P_6 = \overline{H_8} = 3.000000` (exact, Bucket 37) and `H_8` $\le 3.301694342465$ (Bucket 43; must also shrink $H_8$ if $\phi(C_7) < 3.301694$).
   - Haemers `G_27` $\le 7 < 9$ and `G0`/`A38-3` ghost/null separation (`scripts/calibration_suite.py`).

---

## 4. Recommended Updates to Repo Navigation Docs (Not Applied Here)

Per hard constraints, this memo edits **no** external files. Apply these minimal, verified updates during convocation closeout:

- **[`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md):**
  - **L61 (`S4`):** Fix the reversed $Q_H$ implication — delete `(and proves \Theta(C_7) < \vartheta(C_7)!)` and replace with `(which refutes only the Q_H-quotient equality route, NOT \Theta(C_7) = \vartheta(C_7))`.
  - **`S2` description:** Clarify that `coeff_t == 0` (`35/35`, `406/406`) is required by weak duality for free-signed $T$ (with `||W_T||_F = 330,931.58`), that `exp206` ($d=2$) collapses strictly to the 2-block signed-$T$ core `(M_a, G_1, lam_sum, lam_row)` of classical $\vartheta_3^{S_3}$, and that `Alpha-Audit`'s `0.591009 * vartheta^d` lift satisfies `M_a, G_1, M_b >= 0` (all $d$) while failing `lam_row` (`O(1.9336^d)` abs / `O(0.5828^d)` rel) and `G_2` (`-3.55e-3` at $d=2$).
  - **`S6` description:** Explicitly note the `Track M` naming collision (`CYCLE21_UR1PP_REPORT.md` = mixed kernel $M_{d,k}$; `socratic_step19_blackboard/track_m/TRACK_M_REPORT.md` = multi-frame unions `G_710/G_712`).
- **[`memory/WORKING_STATE.md`](../../../memory/WORKING_STATE.md):**
  - Update the `S2` row to note that Bucket 49 is a signed-$T$ relaxation of $\vartheta_3^{S_3}$ (`exp206`: 2-block core `(M_a, G_1, lam_sum, lam_row)`; `exp211`: summary-only) still open via `lam_row` + `G_2` (and `G_3, G_4` at $d\ge 3$).
  - Update the `S1` row to cite `T2-1` (`R_{\mathrm{conv}\text{-}J}` / stay-move–chiral identity) and Phase 97's exact identity `p* = 2u_1/(1+2u_1) = 0.5260475418008435`.
  - Keep `< 6 KB` (no session diary).
- **[`PLAN.md`](../../../PLAN.md):**
  - Reorder immediate execution to **Move 1 (`< 5 s`: `T2-1` on saved `n=6, 12` witnesses)** $\to$ **Move 2 (`< 30 s`: `T2-2` on `Circ45/47`, $Q_H$, `d=2,3` full-dual dump, Variant A at `d=3`)** $\to$ **Move 3a/3b/3c** conditional on Moves 1–2.
  - Fix the `S4` bullet's $Q_H$ implication ("Logical falsifier") to match the true one-way direction.
- **Bucket 49 [`README.md`](../../2026-12-21_quantum-alphaq-c7-exact-certs/README.md) L14:**
  - Fix typo $\vartheta(C_7)^3 \approx 36.517347 \to \mathbf{36.517283269184}$, and add a one-line caveat that `exp211` saved a summary JSON only (no full $316\times 316$ dual matrices).
