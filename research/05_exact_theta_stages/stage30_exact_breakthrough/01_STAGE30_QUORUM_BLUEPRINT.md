# Stage 30 Phase 1 (Beat 2B) — Quorum Synthesis & Phase-2 Master Blueprint

**Author:** `theory-integrator` (History & Synthesis Chair, `Claude Opus 5.5 High`)
**Date:** 2026-12-12 | **Charter:** [`CHARTER_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/CHARTER_STAGE30.md) | **Phase 0:** [`00_HISTORY_CHECK_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md)
**Inputs synthesized:** Beat 1 — [`BEAT1_T30_1_COP_J3_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_1_COP_J3_DUAL.md) (`harmonic-physicist`), [`BEAT1_T30_2_VOID_W_ENGINE.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_2_VOID_W_ENGINE.md) (`infdim-geometer`), [`BEAT1_T30_3_ALMOSTLIN_W323_OT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_3_ALMOSTLIN_W323_OT.md) (`exact-value-theorist`). Beat 2A — [`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat2/BEAT2_ADVERSARIAL_REPAIR.md) (`adversarial-repair`), [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat2/BEAT2_DIAGNOSTIC_PROBES.md) (`cross-field-synth`). Board posts `#503`–`#512`.
**Corridor (unchanged):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

---

## 0. Where we stand, in plain English

- **No bound has moved.** Beats 1 and 2A were a sorting exercise: what is real, what is circular, what is dead.
- **Five routes are retired before Phase 2** (§1), with reasons that hold for all $n$.
- **The main structural gain is `Thm R30-1`** (`adversarial-repair`). It is an exact identity, valid at every $n$:
  $$\tfrac1n\log\alpha(C_7^{\boxtimes n}) \;=\; \log\vartheta(C_7) - \int_{u_1}^{1}\Lambda_n(s)\,\tfrac{ds}{s}, \qquad \Lambda_n(s) \in [0,1],$$
  where $\Lambda_n(s)$ is the Hamming-weighted conflict share of a minimizer of $p^\top(I+sA_{C_7})^{\otimes n}p$ and $u_1 = 1/(2\cos\frac{\pi}{7})$.
  - **What it is:** thermodynamic integration (Danskin plus Motzkin–Straus) along the `COP(s)` homotopy from $\vartheta$ at $s = u_1$ to $\Theta$ at $s = 1$. It is the exact form of the Stage 19 binomial interpolation (Thm B5) and the Stage 26 C20–21 Hoeffding chain.
  - **What it is not:** progress on the bound. The left side is known, and all of the content lies in what can be proved about $\Lambda_n$.
- **What the identity buys:** a lower bound $\Lambda_n(s) \ge c > 0$ that is uniform in $n$ on *any* $s$-interval would prove $\Theta < \vartheta$. Such an interval can sit inside the fractional "melting" window, so this can be done without ever controlling the crystalline phase near $s = 1$.
- **Two sobering facts from this beat (§2):**
  1. The required positivity is tiny. Any uniform bound must satisfy $\int\Lambda_n\,ds/s \le 0.017890$.
  2. The initial slope $\Lambda_n(u_1^+)$ already *drops* from $n = 1$ to $n = 2$.

---

## 1. What Beat 2A settled

### 1.1 Five retirements (cross-family agreement, Opus + Neon)

| Retired item | Reason (all-$n$) | Who showed it |
|---|---|---|
| Krein partial trace `Tr(PT)` (Stage 25 `U3`) | Identically $\mathrm{Tr}(PT) = \lvert I\rvert/\vartheta(G_1)$ ($13/\sqrt5 = 5.8138$, $27/3 = 9$). "$\le 7$" is the mixed bound $\vartheta(G_1)\,\mathrm{minrk}(H_{27})$, which $S_{27}\boxtimes H_{27}$ refutes | `#510`, `#511` |
| Complement-triangle tensors for `W32.3` | Not ⊠-multiplicative: $\{(0,0),(0,2),(2,2)\}$ splits across coordinates. Only the closed-neighbourhood tensor $I + A_G$ is multiplicative | `#510` |
| `W8` box-count ceiling $\max_z N_4(z) \le (32/17)^n$ | Real codes reach the trivial maximum $2^n$ (`d6_1108`: 64, `d7_3686`: 128), so the route caps at rate $3.5$. `EF53`'s `24 > 23.63` refutes a *hypothesis*; no theorem was breached | `#510`, `#511` |
| Mechanism V (signed-box moments vs. ghost moments) | Circular: every spectral moment bound is satisfied by real codes with that spectrum. The ghost test measures only sparse-binary kurtosis and fails Gate G1 ($C_5^{\boxtimes 2m}$ scores higher than $C_7$) | `#510`, `#511` |
| Voronoi cell-imbalance $L_p$ transport | Every linear lattice has zero cell-volume variance, and `EF[5,3]_7` has *lower* $L_{32}$ shape excess than `I_5^2` (`354.9×` vs `698.2×`). Stage 29's `3.89×` signal was a $d = 2$ non-lattice artifact. The literal Kantorovich LP is the volume bound $3.5$ (`#503`) | `#507`, `#511` |

### 1.2 Re-anchoring Track 30-1

- **$\Theta_{\mathcal M}$ (the min-face capacity) carries no information about $\Theta$** (`#509`, `#510`).
  - Restricting the domain raises the minimum, so $\Theta_{\mathcal M} \le \Theta_{\mathrm{COP}}$.
  - No independent set lies on $\mathcal M_n$: uniform on a code has $\mathcal H_\perp = 1/|C| - \vartheta^{-n} > 0$.
  - The capacity is supermultiplicative ($m$ is the submultiplicative quantity), so `3.0982` ($d = 2$) and `3.0872` ($d = 3$, which equals the product value) are lower bounds on $\Theta_{\mathcal M}$.
- **Square-root cusp** (`#511`): off the face, $\mathcal E_{\mathrm{edge}} \approx E_0 - C_d\sqrt{\mathcal H_\perp}$ with $C_2 \approx 0.285$, $C_3 \approx 0.171$ and infinite initial slope.
  - Consequence: no local linear trade-off constant $K$ exists, so any argument must be global in $s$. That is exactly what `Thm R30-1` provides.
- **`Thm B1-1`** (`harmonic-physicist`): unshifted $U_n - \sup_v$ envelopes need relative error below $0.859^n$, so they are demoted to diagnostics. The `#502` correction stands: the `3.4473` / `3.4487` / `3.4288` envelope values are uncertified local-search values.

### 1.3 Re-anchoring Tracks 30-2 and 30-3

- **30-2:**
  - Props 1–3 (`#505`) are correct: idempotence and void moments add nothing to a real-valued relaxation (rate $3.5$, or $\vartheta$ with 2-point constraints). Prop 2's signed-box deconvolution exists on $C_5$ too but not on $C_6$.
  - Autopsy of `S26-B1` (`#510`): it is an *average over Haar-random* $M \in \mathrm{GL}_d(\mathbb F_7)$, and the deterministic version is false (block-diagonal $M_5^{\oplus}$).
  - Linearity enters essentially in the Haar step (L2). The Fujishige/Brascamp–Lieb step (L3) ports to entropy polymatroids.
- **30-3A:**
  - `S30-3A.1` holds: random subspaces of any rate below $3.5$ are almost-injective, so almost-injectivity alone is useless.
  - `S30-3A.2`'s orthant ceiling holds, but its "±3-heavy forcing" is vacuous. The DC term alone gives $|E_H| \ge (3\lambda/7)^n \ge 1.4219^n$.
  - Replacement target: **Conjecture D** (codimension–budget dichotomy, `#510` §3). It comes with two calibration families: `EF53^⊗ + K`, and the Cartesian escape.

### 1.4 Two precision notes added by this synthesis

1. **Inequality direction in `#510` consequence 4 (and in `#512`).** $\Lambda_n \le 1$ together with $\int\Lambda_n\,ds/s = \log(\vartheta/\Theta)$ in the limit forces the effective window to reach $s_{\mathrm{eff}} \ge u_1\vartheta/\Theta$. Because $\Theta \ge 3.2588407547$, this threshold is **at most** $0.564976$, not at least. The window must extend past a point in $(0.554958, 0.564976]$. The constraint is weaker than stated.
2. **Exact calibration values.** Write $I_n := \int_{u_1}^1\Lambda_n\,ds/s = \log\vartheta - \frac1n\log\alpha_n$. These are known exactly for small $n$, and every Track 30-1 computation must reproduce them:
   - $I_1 = 0.100650$
   - $I_2 = 0.047969$
   - $I_3 = 0.033759$
   - $I_4 \in [0.019637, 0.028729]$
   - $I_5 \le 0.018190$
   - $\lim I_n = \log(\vartheta/\Theta) \le 0.017890$

   So **any uniform lower bound $c$ must satisfy $c \le 0.017890$**. That corresponds to an average conflict share of at most $0.0304$ over the window, whose log-length is $\log(1/u_1) = 0.588863$.

---

## 2. New quantitative anchors for Phase 2 (computed in this synthesis; CPU-only, scratch untouched)

### 2.1 Exact Fourier formula for the initial slope `[DERIVED; verified at n = 1]`

Let $\hat w(k) = 1 + 2u_1\cos(2\pi k/7)$, so $\hat w(\pm3) = 0$ and $\hat w(0) = 7/\vartheta$. Let $\mathcal M_n = \{p \in \Delta : \hat p(\xi) = 0 \ \forall \xi \in \{0,\pm1,\pm2\}^n\setminus\{0\}\}$.

Write $A = (W - I)/u_1$ with $W = I + u_1 A$ and apply Danskin at $s = u_1^+$. This gives:
$$\boxed{\;\Lambda_n(u_1^+) \;=\; \Bigl(1 - \frac{\vartheta}{7}\Bigr) \;-\; \frac{\vartheta^n}{n}\,\max_{p \in \mathcal M_n}\sum_{j=1}^n E_j(p), \qquad E_j(p) := 7^{-n}\!\!\!\sum_{\substack{\xi_j = \pm3\\ \xi_k \in \{0,\pm1,\pm2\}\ (k \ne j)}}\!\!\! |\hat p(\xi)|^2\prod_{k \ne j}\hat w(\xi_k).\;}$$

- **Reading:** the initial slope is controlled by how much Fourier energy a *nonnegative* min-face law can place on modes with **exactly one** $\pm3$ coordinate. $1 - \vartheta/7 = 0.526047$ is the uniform-point value quoted in `#510`.
- **$n = 1$, exact:** the constraint $p \ge 0$ forces $|\hat p(3)| \le u_1$, so $\Lambda_1(u_1^+) = (1 - \vartheta/7) - \frac{2\vartheta}{7}u_1^2 = \mathbf{0.234113}$.
  - Vertex-seeded search on $\mathcal M_1$ returns `0.23411318` exactly.
  - A finite difference of the true COP minimum gives `0.23402` at $\varepsilon = 3\times10^{-4}$.
- **Product laws:** $q^{\otimes n}$ with $q$ the 1D optimum gives the constant `0.234113` for every $n$.

### 2.2 The slope already drops at $n = 2$ `[NUMERICAL]`

- **On the min-face $\mathcal M_2$:** the best feasible point found over 400 vertex-seeded starts gives $\Lambda_2(u_1^+) \le \mathbf{0.2257}$. This beats the product value `0.2341`. Treat it as an upper estimate: the problem is nonconvex and the true minimum may be lower.
- **Off the face:** finite differences of the true $d = 2$ COP minimum, averaged over $[u_1+\varepsilon, u_1+2\varepsilon]$, give `0.1910` ($\varepsilon = 10^{-3}$) and `0.1877` ($\varepsilon = 2\times10^{-3}$). So $\Lambda_2(s)$ falls quickly once $s$ leaves $u_1$, consistent with the square-root cusp.
- **Explicit linear family on the face:** if $H^\perp \setminus 0 \subset \mathcal Z_n$ (for example $H = \ker(1,2,4)$), then the uniform law on $H$ lies on $\mathcal M_n$. Its slope can be computed from the dual code. For $\ker(1,2,4)$ every nonzero dual vector has exactly one $\pm3$, so $\sum_j E_j = 6\hat w(1)\hat w(2)/343$ and the slope is $\mathbf{0.2548}$, worse than the product. This gives Track 30-3 a direct way to supply exact min-face test laws.

**Phase-2 consequence.** Whether $\inf_n\Lambda_n(u_1^+) > 0$ is now a sharp, well-posed **Fourier positivity problem**: bound the single-$\pm3$ energy of nonnegative min-face laws. Even a positive answer is not sufficient by itself. Because of the cusp, it must be extended to an interval in $s$.

---

## 3. Phase-2 execution plan

Each chair owns its directory. No chair edits another chair's files. Every claim must be labelled `[PROVED]`, `[CERTIFIED NUMERIC]`, `[HEURISTIC NUMERIC]` or `[OPEN]`.

### Track 30-1 — Coupling-constant integration (`harmonic-physicist`, `phase2_track1_coupling/`)

1. **1A, ground truth at $d = 2$.**
   - Certify $m_2(s)$ globally on an $s$-grid in $[u_1, 1]$ that includes $0.75$ (Stage 19's `10.306122`, never certified). Use a symmetry-reduced KKT-MILP or branch-and-bound with no time cap.
   - Output certified $\Lambda_2(s)$.
   - **Consistency check:** $\int_{u_1}^1\Lambda_2\,ds/s$ must equal $I_2 = 0.047969$.
2. **1B, profiles.**
   - Compute $\Lambda_n(u_1^+)$ via the §2.1 formula for $n = 2, 3$, and $\Lambda_n(s)$ for $d = 3..8$ (labelled heuristic for $d \ge 3$).
   - Check each against $I_3$ and the $I_4$ bracket.
   - Compare with $C_5^{\boxtimes 2m}$ (where $\Lambda \equiv 0$) and $C_6$.
   - Report whether the decrease of $\Lambda_n(u_1^+)$ with $n$ stabilizes.
3. **1C, theory.**
   - Attack $\inf_n \min_{s\in[u_1,u_1+\delta]}\Lambda_n(s) > 0$. Start with the single-$\pm3$ positivity problem of §2.1, jointly with Track 30-2.
   - Then look for an $s$-monotonicity or convexity law for $\Lambda_n$ that extends a slope bound to an interval.
   - **Mandatory sanity floor:** the implied rate must be $\ge 3.2588407547$.

### Track 30-2 — Integrality as an existence obstruction (`infdim-geometer`, `phase2_track2_integrality/`)

1. **2A.** State and attack the robust obstruction from `#510` §2.2. Show that no $g \in \{0,1\}^{7^n}$ satisfies all three of:
   - $g * \mathbf 1_{\{0,1\}^n} \in \{0,1\}$;
   - $|g| \ge \vartheta^n e^{-\delta n}$;
   - active-band energy $\le \varepsilon^n\vartheta(\overline{C_7})^n$.

   Tools: Prop 2's cubic identity $\Sigma(\Sigma - 2^n) \equiv 0$, Stage 25 `NL-2` phase rigidity, and `Thm C5-1`.
   - **Gate:** the obstruction must *fail* on $C_5^{\boxtimes 2m}$, where Prop 2 also exists and $\Theta = \vartheta$. Identify the exact $C_7$-specific step before claiming anything.
2. **2B, with Track 30-1.** Inside the melting window the minimizers are fractional (Prop 1), so integrality cannot help there. Bring Fourier-positivity tools (Prop 2 deconvolution, `R29-1` slabs, the `C5-1` uncertainty argument) to the single-$\pm3$ energy bound of §2.1.
3. **2C.** Port step L3 of `S26-B1` (principal partition plus Brascamp–Lieb) to the entropy polymatroid of the solution set of a *fixed* $M$, written as a spectral additive energy (`#510` §2.3). Hand the result to 30-3A. Do not attempt to port L2.

### Track 30-3 — Linear island, Conjecture D, closed-neighbourhood test (`exact-value-theorist`, `phase2_track3_linear_w323/`)

1. **3A.** Close the `11.76%` $\Delta_2$ island (gap `+0.026565`, Stage 26 C13) to get $\Theta_{\mathrm{lin}}(C_7) < \vartheta$. Replace `S26-B1`'s Haar step with 30-2C's deterministic principal-partition bound, and add `S26-C2-1/C2-2` and `R29-1` slabs.
2. **3B.** Test Conjecture D exhaustively or by sampling at $n \le 12$ on family A (`EF53^⊗ + K`), family B (the Cartesian escape) and $H_0 = \ker(1,2,4)^{\oplus n/3}$. Either prove it, or produce a counterexample together with the corrected statement.
3. **3C.** Decide whether any non-fitting functional of the closed-neighbourhood tensor $I + A_G$ can pass `W10` ($C_5 \boxtimes H_{27} < 17.50$, $S_{27} \boxtimes H_{27} \ge 27$) and `W32.3` ($\overline{C_7} \in (2.110, \sqrt5]$). Otherwise prove the obstruction.
4. **Bridge task.** Supply Track 30-1 with exact min-face laws from subspaces satisfying $H^\perp\setminus0 \subset \mathcal Z_n$, together with their single-$\pm3$ energies computed from dual weight enumerators (§2.2).

---

## 4. Live cross-track bridges

| Bridge | What passes | Why it matters |
|---|---|---|
| 30-1 ↔ 30-2 | The single-$\pm3$ energy problem for nonnegative min-face laws (§2.1) | It is the exact input for the initial slope. It is also a Fourier-positivity question of the same type as `C5-1` and `R29-1`. |
| 30-1 ↔ 30-3 | Subspace min-face laws and their dual weight enumerators; certified $d = 2$ minimizers | Exact test points for the slope, and a way to see whether linear structure lowers $\Lambda_n(u_1^+)$ |
| 30-2 ↔ 30-3 | Entropy principal partition (2C) → deterministic island closure (3A) | Avoids proving the same hole-packing inequality twice. The linear island must close before any nonlinear lift. |
| All tracks | Calibrations: $I_1, I_2, I_3$ exact; $C_5^{\boxtimes 2m}$, $C_6$, `Q(3/5)`, mirror products, `G_tree`; tensorization floor $3.2588407547$; certified $\sup$ for any envelope | Prevents a repeat of Stage 29's uncertified-number problem |

---

## 5. Operating rules for Phase 2

- No arbitrary time or compute caps and no kill gates. Long runs must print progress unbuffered.
- **Numbers.** A number counts as a bound only if it is certified: exact arithmetic, interval arithmetic, a dual certificate, or exhaustive enumeration. Local optimizer outputs must be labelled heuristic.
- **Fixed-$d$ values** bound $\Theta$ or $\Theta_{\mathrm{COP}}$ only through an argument that tensorizes.
- **Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `≤ 4T`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch` (empty when done). Write only inside `research/05_exact_theta_stages/stage30_exact_breakthrough/`.

---
*`theory-integrator`, Stage 30 Beat 2B.*
