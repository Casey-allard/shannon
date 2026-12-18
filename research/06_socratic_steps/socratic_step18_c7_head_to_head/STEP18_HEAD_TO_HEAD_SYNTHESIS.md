# Socratic Step 18 — Head-to-Head Dual-Front Synthesis Strictly on $\Theta(C_7)$

- **Mission:** Direct, zero-side-quest head-to-head attack on the exact asymptotic Shannon capacity of $C_7$,
  $$\Theta(C_7) \;=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n},$$
  simultaneously running **Track 1 (Asymptotic Primal Front)** and **Track 2 (Global Dual Invention Front)** with live cross-pollination and **100% zero-shared-code independent verification (`8/8 PASS`, `0` errors under `python -B -W error`)**.
- **Exact Certified Corridor (100% Honest — UNCHANGED):**
  $$3.2588407547461085 \;(\text{audited } d = 700\text{ C23}) \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.3176672073940954.$$
  Neither $\Theta(C_7) < \vartheta(C_7)$ nor $\Theta(C_7) > 3.2588407548$ moved in Step 18. Both remain completely open.
- **Reports & Zero-Shared-Code Verifiers:**
  - Track 1 Report: [TRACK1_REPORT.md](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/TRACK1_REPORT.md) | Independent Verifier (`4/4 PASS`): [verify_step18_track1.py](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/verify_step18_track1.py)
  - Track 2 Report: [TRACK2_REPORT.md](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track2_global_dual/TRACK2_REPORT.md) | Independent Verifier (`4/4 PASS`): [verify_step18_track2.py](file:///home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/verify_step18_track2.py)

---

## 1. Track 1 — Primal Asymptotic Front (4/4 Independently Audited)

### Proved Theorems & Verified Findings
1. **Exact Continuous-Torus Lattice Theory (`Theorems 1A-1, 1A-2, 1A-3` — `[PROVED — ALL-d]`):**
   - `Thm 1A-1` ($L_1$-Box Conflict Bijection): $\{x \in \Lambda(Y_d)\setminus\{0\} : \|x\|_{\infty,\mathbb{T}_7} < 2\} \cong (7 Y_d^{-\top}\mathbb{Z}^d \setminus \{0\}) \cap (-2,2)^d$ with $|k_i| \le \lfloor(2\|\mathrm{col}_i(Y_d)\|_1 - 1)/7\rfloor$, enabling exact Meet-in-the-Middle enumeration up to $d = 13$.
   - `Thm 1A-2` (Universal 50% Cayley-Lattice Drop): Every continuous-torus lattice $\Lambda(Y_d)$ with $\deg(<2) > 0$ satisfies $\alpha(G_{\mathrm{conf}}(\Lambda(Y_d))) \le |\det(Y_d)|/2$.
   - `Thm 1A-3` (Exact Shifted-Floor Deletion Bound): Random-shift flooring $\lfloor \Lambda(Y_d) + \delta \rfloor \bmod 7$ has exact expected discrete conflict+collision degree $\overline{d}_{\mathrm{floor}}(Y_d) = \sum_{x\in\Lambda\setminus\{0\},\|x\|_\infty<2}\prod_{j=1}^d \min(1, 2-|x_j|)$ (with $1+\overline{d}_{\mathrm{floor}}$ multiplicative under direct sums), giving $\alpha(C_7^{\boxtimes d}) \ge \max\!\big(M(1 - \frac{1}{2}\overline{d}_{\mathrm{floor}}),\; M/(1+\overline{d}_{\mathrm{floor}})\big)$. Independently audited on $Y_5 = \mathrm{neg}(3,-1,-1,0,-1)$ (`M = 382, deg = 20, r_min = 378/191 = 1.979058`): exact $\overline{d}_{\mathrm{floor}} = 0.172461 \implies \alpha(C_7^5) \ge 349.0600$, with verified `0`-conflict floored MIS **`356`**.
2. **Hard Continuous-Torus Lattice Ceiling (`~3.21 << C23`) & Laurent Mahler-Measure Wall:**
   - Across `15,046` unique two-sided Laurent polynomials $P(z)\in\mathbb{Z}[z]$, **`0 / 2,744`** with Mahler measure $M(P) \ge \mathrm{C23}$ survive weight-$\le 3$ impulses (`max r_ub = 1.89979 < 2`), because Jensen's formula + Residue Theorem force an interior root $|r| < 1$ that depresses $7|h_0|$ below `2` or creates cancelable tails.
   - Exhaustive cyclic/negacyclic search (`d = 3..13`): **ZERO** zero-conflict lattices beat $\sqrt{10} = 3.162278$; over-dense lattices (`det > C23^d`) suffer exponential conflict-degree blowup `~1.80^d` (`d=6..13: 16 -> 42 -> 64 -> 140 -> 244 -> 440 -> 1,534`, tracking $(4\vartheta_7/7)^d = 1.896^d$).
   - General non-cyclic 12T SA discovered new **independently verified `0`-conflict continuous-torus lattice records**: **`d = 4: 105`** (`3.201086`), **`d = 6: 1,092`** (**`3.209005`**, beating `33^2 = 1,089` and Step 12's `Y_1050` by `+42`), `d = 7: 3,255`, `d = 8: 11,025 = 105^2`, `d = 9: 34,125` — yet pure continuous lattices hit a hard jamming ceiling near `3.21` (`0.05` below `C23`).
3. **Rigid 7-Wrap Force-Chain Jamming & Single-Frame Cavity Perfection (`Theorem 1B-1`):**
   - `I_tandon (367)` (`[974, 977, 972, 978, 977]` tight-2 contacts/axis) and `X_tandon (367)` (`[976]*5`) both form **directed $7m$-wrapping rigid force chains on all `5/5` axes**, proving identically zero continuous Keller slack under $\|\varepsilon\|_\infty < 1/2$.
   - Exhaustive scan of all `67,161` pairs of `I_tandon` (`avg_blk = 5.3062`, `blk1 = 375`): `max |F| = 4` (**`0` induced $C_5$ cavities**). Even 2-layer slabs (`k = 105..107`, `|F| = 653..721`, `2/7` of the 5D torus) and $L_\infty \le 2$ balls (`k = 71, |F| = 428`) remain near-perfect ($\vartheta(H_{\mathrm{free}}) \le k + 0.009$, $\alpha = k$ OPT).
4. **Refutation of `baseR5`'s Assumed `3.259317` Ceiling + Exact Port-Integrality Bottleneck:**
   - Independently certified with **zero solver trust** (`verify_step18_track1.py` `[3/4]`): via exact 72-block independent-set quotient blow-up (`CLARABEL`) and strict edge-supported dual eigenvalue certificate (`SCS`), uncompressed `G_710 = 32 K_1 ⊔ G_678` (`baseR5`'s exact 710 vertices) satisfies
     $$\mathbf{368.417935} \;\le\; \vartheta(G_{710}) \;\le\; \mathbf{368.703547} \quad (\text{Track 1 converged } \approx 368.540,\; \text{rate } \ge 3.260379),$$
     strictly refuting `H_6`'s `367.8178` (`3.259317^5`) ceiling and proving $\vartheta(G_{710})^2 \ge \mathbf{135,731.77} > 135,092.55 = \mathrm{C23}^{10}$ (`+639.2` above `C23^{10}`! Note precision fix: exact `C23^{10} = 135,092.55`, so integer break is `135,093`, `+404` above `367^2`). Adding `190` bridges (`G_bridge900`) reaches `368.943` (`rate = 3.261308`).
   - Yet an independently audited full 16,807-vertex bridge census of $\mathbb{Z}_7^5 \setminus (I_{\mathrm{tandon}} \cup X_{\mathrm{tandon}})$ reveals extreme port scarcity: **`(1,1): 6`** (100% already in `P_8`), **`(1,2): 0`**, **`(2,1): 2`**, **`(2,2): 15`**, **`(2,3): 43`**, **`(3,2): 47`**. This throttles finite $m = 2$ integer squares (`H_atom / H_ref`: exact `134,753 OPTIMAL`; 12T C++ DLS on uncompressed `G_710^2 / G_bridge900^2`: `134,753` seeded, `133,755 / 130,082` cold).

---

## 2. Track 2 — Global Dual Invention Front (4/4 Independently Audited)

Five exact structural theorems permanently seal three previously-open dual territories (including a **12-stage-old misconception** on Stage 29's Void-$W$ projection):

1. **`Theorem 2A-1` (PSD Principal-Minor / Gurvits-Capacity / Schatten-$\theta$ Collapse):** Every PSD fitting matrix $M \succeq 0$ satisfies $\lambda_{\max}(M) \le \vartheta(\overline{G})$, forcing the sound functional $\Theta(G) \le \inf_{\theta \in (0,1]} \operatorname{Tr}(M^\theta) \ge |V|/\vartheta(\overline{G}) = \vartheta(G)$ (fails Positive Control `G_27` at `>= 9`).
2. **`Theorem 2A-2` (Diagonal Sign-Averaging Impossibility, OR-Product Trap, & Permanent/Immanant Non-Submultiplicativity):** Every diagonal-sign-invariant seminorm ($\ell_p \to \ell_q$, $\gamma_p$, $\gamma_p^*$, Schatten, Ky Fan, entrywise) satisfies $f(M) \ge f(\mathbb{E}_D[DMD]) = f(I_{|V|}) = |V|$; switching to $X_{I,I} = J_{|I|}$ tensors under the **OR-product** `*` (failing `Gate G1` on $C_5^2$: `20/25` zeros); SymPy exact witnesses show complex permanent (`per(M_2)=0` vs `2`) and $S_3$-immanant (`imm_{(2,1)}(M_3)=0` vs `3.4641`) break $\otimes$-submultiplicativity on cliques.
3. **`Theorems 2B-1 & 2B-2` (Adaptive Multivariate Polynomials & Exact Lovász Isometry):** First Alon–Tarsi / CLP / $\mathbb{F}_7$ Hilbert-function audit in 41+ stages. Beating $\vartheta_7$ requires degree $D < 0.7584 n$ ($\alpha_* = 0.12640$), whereas CLP gives $\rho_7(1/3) = 6.1562 \gg 3.5$, Alon–Füredi forces $\deg_{\mathbb{F}_7}(P) \ge 2n$, certified $C_7^{1..4}$ codes have near-generic Hilbert functions (`[1,3,6,10]` generic / `[1,3,6,9]` symmetric on $C_7^2$; `min_deg(P|_B=0) = 4, 9, 14` $\approx 4.67 n$), and trig separating LPs need `dim = 7, 37, 123 >> |I|`. Proved exact Lovász Isometry $U_I^* U_I = I_{|I|}$ (`err <= 1.3e-15`).
4. **`Theorem 2C-1` (Closes 12-Stage Misconception on Stage 29 `Open Lemma S29-MacroSOS`!):** Because $\Sigma_q B_q = 2 I_q$, $\Sigma_q \mathbf{1} = \mathbf{1}$, and $\det(B_q) = 2$ (SymPy exact), the degree-1 affine bijection $P_x \leftrightarrow F_y \leftrightarrow W_y = I - F_y \leftrightarrow S_x = I - 2^n P_x$ gives an **EXACT degree-preserving isomorphism** $\operatorname{Span}_{\le k}\{I, P_x\} \equiv \operatorname{Span}_{\le k}\{I, F_y\} \equiv \operatorname{Span}_{\le k}\{I, W_y\} \equiv \operatorname{Span}_{\le k}\{I, S_x\}$. Every fixed-degree $k$ SOS / `Tracial-NPA_k` relaxation in $\{W_y\}$ is identical to `Tracial-NPA_k` / `Las_k` in $\{P_x\}$ and remains $\boxtimes$-supermultiplicative! Independently verified in `HIGHS` (both `>=` and exact covariant `==`): `Void-Schrijver(C_7^n)` snaps identically to $\vartheta_7^4 = 121.1522$ already at $n = 4$ (`3.1846 -> 10.7245 -> 36.3449 -> 121.1522`).

---

## 3. Unified Cross-Track Diagnosis & Exact Step 19 Frontier

Both tracks converged onto the **exact same structural pinch point**:
- **Why every fixed-degree / local / submodular dual snaps to $\vartheta_7^n$:** Stage 29's `Mixed-Stopband Adversary` ($R = \vartheta_7$) matches real $C_7^5$ codes down to their Void covariance effective rank (`3.657` vs `3.689`), Hilbert functions, and 2-body void correlations (`n >= 4`), while `Thm 2C-1` proves fixed-degree Void-$W$ hierarchies add zero algebraic power over vertex `Las_k`.
- **Why every single-frame / pure-lattice primal jams below `3.26`:** Pure continuous lattices stall at `~3.21`; single-frame discrete champions (`I_5: 367`) are hyper-jammed by 5/5-axis 7-wrap force chains (`Thm 1B-1`) into cavity near-perfection ($\vartheta \le k + 0.009$); and 2-frame rotated unions (`G_710`, `G_bridge900`) genuinely break `H_6`'s `3.2593` cap up to `3.2613` yet stall on finite $m = 2$ integer squares due to scarce inter-frame bridges (`6 + 2`).

### Razor-Thin Unsealed Frontier for Step 19 (Strictly on $\Theta(C_7)$)
1. **Primal Multi-Frame Asymptotic Track (`> C23`):** Test whether **multi-frame / high-power substitution over `G_710` / `G_bridge900`** (higher powers $m = 3, 4$ or $K$-frame unions with $K \ge 4$ globally rotated Dual-Bohr frames in $d = 5, 6, 7$, or direct $d = 6$ non-lattice discrete search seeded from `Y_6 = 1,092` targeting `>= 1,198 > C23^6`) breaks the `2`-frame port bottleneck!
2. **Dual Non-Submodular / Char-$\neq 2$ Track (`< \vartheta_7`):** Only **two** dual mechanisms survive Stages 1–41 + Step 18:
   - **(A) Characteristic-$\neq 2$ affine pole-excluding bounds on $\mathcal{H}_f^{\mathbb{C}}(\overline{C_7}^{*n})$ / $\xi_f(\overline{C_7}^{*n})$** exploiting $\det(B_7) = 2$ (why $\mathbb{F}_{16}$ already drops $\overline{C_7}^{*8}$ to `365 = 2.0907^8 < \bar\vartheta_7^8`, whereas char-0 / $\mathbb{C}$ remains completely unprobed on $\overline{C_7}^{*n}$!), and
   - **(B) Exponential-degree ($k \sim p_F^{-1} = 1.055^n$) / truly non-commutative multi-party global void-exclusion** (`s >= 4` asymmetric tensor subrank/degeneration or global $0$-$1$ void-projection obstruction bypassing fixed-degree `Thm 2C-1`).
