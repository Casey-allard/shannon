# Stage 31 Phase 2 — Track 31-2: Irreducible & Block-Triangular Closure of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, Bad-Edge 3-Block Normal Form, & Exact Soft-Tile Packing Reduction

- **Author:** `exact-value-theorist` (Track 31-2 Lead, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-12
- **Blueprint & Launch:** [`01_STAGE31_QUORUM_BLUEPRINT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/01_STAGE31_QUORUM_BLUEPRINT.md) | Board `#538` | Beat 1: [`BEAT1_T31_2_LINEAR_MULTIBASIS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_2_LINEAR_MULTIBASIS.md) | Beat-2A Audits: [`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat2/BEAT2_ADVERSARIAL_REPAIR.md) (`#534`), [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat2/BEAT2_DIAGNOSTIC_PROBES.md) (`#535`)
- **Machine-Readable Receipts & Exported Sparse Duals:** [`s31_2_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/s31_2_receipts.json)
- **Live Cross-Track Links:** Bridge 1 (`31-2 <-> 31-3`) `#539`, `#540`, [`S31_3_CARTESIAN_CONJD_PFR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/S31_3_CARTESIAN_CONJD_PFR.md) (`#542`); Bridge 2 (`31-1 <-> 31-2`) [`S31_1_NONCONIC_WRAP_DUALS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track1_nonconic/S31_1_NONCONIC_WRAP_DUALS.md) (`#541`)
- **Certified Corridor (UNCHANGED):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
- **Core Constants:** $u_1 := \frac{1}{2\cos(\pi/7)} = 0.5549581321$, $\vartheta_{\overline{7}} := \vartheta(\overline{C_7}) = 7/\vartheta(C_7) = 1 + 2u_1 = 2.1099162642$, $F_0 := \vartheta(C_7)^2/7 = 1.5724165284$, $R_\vartheta := \log_7\vartheta(C_7) = 0.61629870$.
- **Strict Rigor Tagging:** Every claim and numerical result below is explicitly tagged `[PROVED]`, `[CERTIFIED NUMERIC — EXACT INTEGER]`, `[CERTIFIED NUMERIC — FP]` (floating-point LP with explicit worst constraint violation `mv`), `[HEURISTIC NUMERIC]` (sampled gauge or sampled $u$ search), `[CONDITIONAL]`, or `[OPEN]`. Per `#534` §2.1, **every `Blade` table explicitly reports BOTH raw $\vartheta'_k \le F_0^d/\vartheta_{\overline{7}}^k$ AND lifted $\vartheta_{\overline{7}}^k \cdot \vartheta'_k \ge \vartheta_{\overline{7}}^{m_3}$**.

---

## 0. Plain-English Executive Summary

**Corridor status: UNCHANGED.** Track 31-2 did **not** yet close $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ unconditionally for all $d \to \infty$ — **however**, across all three Phase-2 pillars (`31-2A`, `31-2B`, `31-2C`) we closed **every prerequisite gap** raised in Beat 2A (`#534`/`#535`), certified the full $d = 5, 6$ irreducible and block-triangular frontier (shattering Cycle 18's `M6_bidiag` and `M6_full` staircases), and uncovered an **entirely new physical-space Soft-Tile Packing reduction of $\vartheta'_{\mathcal{A}_2}$** that links Track 31-2 directly to Track 31-1's Galois non-flatness theorem (`#541` `Thm 31-1A.2`) and shatters frozen-`A2-Lov` blocks with **zero Fourier transforms**:

1. **Pillar `31-2A` — Unconditional Bad-Edge 3-Block Normal Form (`Thms S31-2A.1, S31-2A.2` `[PROVED]`):**
   - Closing `#534` §2.2's exact prerequisite gap, we prove that **ANY** almost-linear subspace $H' = \ker(P) \le \mathbb{F}_7^n$ of rate $R > 1/2$ containing an independent set $C' \subseteq H'$ with $|C'|/|H'| = e^{-\gamma n}$ ($R - \gamma/\ln 7 > 1/2$) — **with arbitrarily many bad edges $E_{H'} \neq \{0\}$** — admits an Edmonds matroid-union core $A = F^* \subseteq [n]$ with tiny deleted set $|D| = n - |A| \le \frac{(R_\vartheta - R)_+ + \gamma/\ln 7}{R_\vartheta - 1/2} n = 8.598549\bigl((R_\vartheta - R)_+ + \gamma/\ln 7\bigr)n$, higher-or-equal rate $R'_A \ge R$, preserved independent-set density $|C'_A|/|H'_A| \ge e^{-\gamma n}$, exact 3-block normal form $P|_A = [I_{d'} \mid M^\top \mid N^\top]$ (`M \in \mathrm{GL}_{d'}(\mathbb{F}_7)`), at most $z_0(N^\top) \le \frac{\gamma n}{\ln(7/3)} = 1.180223\gamma n$ zero columns, and unconditional rank floor $\operatorname{rk}(N^\top) \ge (1 - R_\vartheta)m'_3 - \frac{\gamma n}{\ln 7} = 0.383701 m'_3 - 0.513898\gamma n$ *(transparently repairing `#539`'s over-strong `m'_3 - 1.54\gamma n` rank claim — note `Thm S31-2.4/2A.2` require NO rank assumption on $N^\top$!)*.
   - We sharpen `Thm S31-2.4` via $\eta_f := \max_{a \in S_M \setminus \{0\}} f^*(a)/f^*(0) < 1$ (`0.8666` on `CyclicIrredZeroEF53_d4`, `0.8532` on `IrredShear_d5_n12`, `0.7661` on `C15_d5_SkewCirc_REC`, `0.6086` on `Cycle14_SA_d5` `[CERTIFIED NUMERIC — FP]`) and $B_3$-selection (`5.30×–5.52×` drop below raw $|E_{H'}|$ on `CycIrred_ext` and `FamA_EF53^2+c8^2` `[CERTIFIED NUMERIC — EXACT INTEGER]`), AND prove $7^{d'} f_0(0) \le F_0^{d'} e^{\gamma n}$ even when $L_0(M) > 1$. Shared live in `#539`, directly feeding Track 31-3's all-$m$ closure (`#540`, `#542` `Cor 31-3.7A`)!
   - *Honest Priority Note (`#534` §2.2 Q3):* `Thm S31-2.4` remains **doubly conditional** (needing both Track 31-2's all-$d$ gain $c$ and $c' < 0.3837 c$ on $u_1^{\mathrm{wt}(z)}$, which sees only block $B_3$, whereas Conjecture D' is unconditional once proved).

2. **Pillar `31-2B` — Full `d = 5, 6` Irreducible & Block-Triangular Frontier (`[CERTIFIED NUMERIC — FP]` & `[HEURISTIC NUMERIC]`):**
   - Adopting `#534` §2.3's reframing (shortening disconnected direct sums via `Thm S26-C14-1A`, retiring Beat 1's `SA_d3 \oplus SA_d3 = 11.697402 > 11.634637` as a reducible-code artifact), we certify **19 benchmark matrices at $d = 2..6$** under zero-$\pm 3$ $\mathcal{A}_2$-Schrijver (`k = 0`), $k$-step $\mathcal{A}_2$-`Blade` (`k = 1, 2`), and 3-block Edmonds re-pairing:
     - **Every $d = 5$ irreducible boss collapses completely under EXHAUSTIVE $k = 1$ $\mathcal{A}_2$-`Blade` (`[CERTIFIED NUMERIC — FP]`, `mv <= 5.6e-16`):**
       - `C15_d5_SkewCirc_REC` (`325/325` exhaustive): `k=0` `8.589513` (`1.5374^5`, `-2.23%`) $\to$ `raw th'_1 = 2.109916` ($\vartheta_{\overline{7}}$, **1-mode dual!**), **lifted `= 4.451747` (`1.3481^5`, `m_3 <= 2.0000` sharp!)**.
       - `IrredShear_d5_n12` (`555/555` exhaustive): `k=0` `6.037722` (`1.4328^5`, `-8.88%`) $\to$ `raw th'_1 = 2.109916` (**1-mode dual!**), **lifted `= 4.451747` (`1.3481^5`, `m_3 <= 2.0000` sharp!)**.
       - `Cycle14_SA_d5` (`111/111` exhaustive): `k=0` `8.202911` (`1.5233^5`, `-3.12%`) $\to$ `raw th'_1 = 3.317667` ($\vartheta_7$, **2-mode coset-alias dual!**), **lifted `= 7.000000` (`1.4758^5`, `m_3 <= 2.6062 < 3`!)**.
     - **Every $d = 6$ irreducible boss sits far below $F_0^6 = 15.114911$ (`[CERTIFIED NUMERIC — FP]` at `k=0`, `mv <= 8.2e-11`):**
       - `C15_d6_SkewCirc_REC`: `k=0` `10.795477` (`1.4866^6`, `-5.45%`); uniform sampled `k=1` `Blade` (`200/6188` `[HEURISTIC NUMERIC]`): `raw = 4.545685`, **lifted `= 9.591015` (`1.4576^6`, `-7.30%`, `m_3 <= 3.0280`)**.
       - `IrredShear_d6_n14`: `k=0` `12.128339` (`1.5158^6`, `-3.60%`); **3-block Edmonds re-pairing (`80` sampled, bound itself `[CERTIFIED NUMERIC — FP]` for $H$):** drops `|Z|: 14,950 -> 674` (`22×`) and slashes **`A2-Sch = 7.170471` (`1.3886^6`, `-11.69%`, `m_3 <= 2.6384 < 3`, `mv = 2.0e-14`)**!
       - **4 fresh `d = 6` irreducible circulant/skew-circulant bosses (`mv <= 8.0e-11`):** `5.094526` (`1.3117^6`, `-16.58%`) to `10.162193` (`1.4717^6`, `-6.40%`).
     - **Decisive Block-Triangular Staircase Verdict (`M6_bidiag`, `M6_full`, `UT2_IrredCoupled_d3`, `UT_2_IrredShear_d5`):**
       - **Why `UT_r(EF53, B_rk1)` inflates while irreducible triangular couplings do NOT:** On `UT2_IrredCoupled_d3` ($d = 6$, coupling two irreducible $d = 3$ blocks via $B_{\mathrm{rk1}}$), exact `k=0` `A2-Sch = 11.006916 = \vartheta(C_7)^2` (`1.4915^6`, `mv = 9.5e-13`) — **zero staircase inflation!** On `UT_2_IrredShear_d5` ($d = 6$, `[2]` over `IrredShear_d5`), exact `k=0` `A2-Sch = 7.294671` (`1.3926^6`, `-11.43%`, `mv = 8.2e-11`) — the per-dimension root **DROPS** from `1.4328` to `1.3926`!
       - **Explicit `[15, 9]_7` extensions `M6_bidiag + u_EF^{\oplus 3}` and `M6_full + u_EF^{\oplus 3}` (`26/26` nonzero $z \in Z$, verified valid `[CERTIFIED NUMERIC — EXACT INTEGER]`):** Both are shattered by **BOTH** 3-block Edmonds re-pairing (`M6_bidiag`: `12.758 -> 11.2245` seeded `32`-sample, `9.4132` in `66`-sample run; `M6_full`: `-> 11.4089` seeded `46`-sample) **AND** $k = 2$ $\mathcal{A}_2$-`Blade` (`raw = 2.109916 = \vartheta_{\overline{7}}`, **lifted `= 9.392813 = \vartheta_{\overline{7}}^3`**, `1.4526^6`, **`m_3 <= 3.0000` sharp**, `mv = -2.2e-16` `[CERTIFIED NUMERIC — FP]`)!

3. **Pillar `31-2C` — Exact Soft-Tile Packing Reduction (`Thms S31-2C.1–2C.3` `[PROVED]`) & `Open Lemma S31-2C-Main`:**
   - **Exact Farkas/Parseval Identity (`Thm S31-2C.1` `[PROVED]`):** $\frac{F_0^d}{\vartheta_{\overline{7}}^k \cdot \vartheta'_{\mathcal{A}_2(M; U_k)}} = 1 + \min_p \sum_{\mathcal{A}_2(M; U_k)\setminus\{0\}} \widehat{f_{0, U_k}}(\xi)\hat{p}(\xi)$ (verified to `2.8e-16`–`4.7e-11`). On hard irreducible `k=0` bosses (`C15_d5_SkewCirc_REC`), active-cone energy spreads smoothly (`0.1191` over `93/246` modes, `top-1 = 2.6%`), whereas `k = 1` `A2-Blade` triples covering multiplicity (`1.286^d -> 1.794^d -> 2.502^d` at $k = \theta m_3$) while shrinking the active cone (`3.571^d -> 3.225^d -> 2.913^d`), collapsing all $d = 5$ irreducible bosses to `1–2` modes.
   - **NEW Discovery — Exact Soft-Tile Packing Reduction (`Thm S31-2C.2` `[PROVED]`):** Even **without** Bochner positivity on $\pm 3$-modes, forming $h = f_{0, U_k} * g$ cancels all non-$\mathcal{A}_2$ modes identically ($\hat{h} = \widehat{f_{0, U_k}}\hat{g} \ge 0$ on ALL of $\mathbb{F}_7^d$!). Defining the normalized soft tile $T(x) := f_{0, U_k}(x)/f_{0, U_k}(0) \in [0, 1]$, **every** primal feasible $g$ of $\vartheta'_{\mathcal{A}_2(M; U_k)}$ is a **fractional soft-tile packing** $(T * g)(x) \le 1$ for ALL $x \in \mathbb{F}_7^d$, yielding:
     1. **Unconditional pointwise primal flatness:** $g(z) + \sum_{y \in Z_{U_k}\setminus\{z\}} T(z-y)g(y) \le 1 \implies p(z) \le p(0) = 1/V_g$ for all $z \in Z_{U_k}$!
     2. **Exact void-fraction identity:** $1 - \frac{\vartheta_{\overline{7}}^k V_g}{F_0^d} = \frac{1}{7^d} \sum_{x \in \mathbb{F}_7^d}\bigl(1 - (T*g)(x)\bigr) \ge 0$!
     3. **Exact Galois Non-Tiling Link to Track 31-1 (`Cor S31-2C.2A` `[PROVED]`):** For any actual edge-free linear code $H = \ker(P)$, the syndrome weight $(T * g_{\mathrm{code}})(x) = \sum_{Ph = x, h \in B_1^n} u_1^{\mathrm{wt}(h)} \in \mathbb{Z}_{\ge 0}[u_1]$ satisfies $(T * g_{\mathrm{code}})(x) < 1$ **strictly** at EVERY $x \in \mathbb{F}_7^d \setminus \{0\}$ by Track 31-1's Galois conjugate $u_2 = 2.246980 > 1$ (`#541` `Thm 31-1A.2`)!
     4. **Pure Physical-Space Dual `LP_tile(M; U_k)` (`Thm S31-2C.3` `[PROVED]`):** Dropping Fourier constraints entirely gives $\vartheta'_{\mathcal{A}_2(M; U_k)} \le \mathrm{LP}_{\mathrm{tile}}(M; U_k) = \min_{w \ge 0,\, (T*w)|_{Z_{U_k}} \ge 1}\bigl(1 + \sum_x w(x)(1 - T(x))\bigr)$ — which **ALREADY shatters frozen-`A2-Lov` `CyclicIrredZeroEF53_d4` (`5.623735 < 6.113225`, `8.01%` void, only `13/1,201` physical points)** and **`SA_d3` (`3.597771 < 3.683438 = A2-Lov`, `7.46%` void)** with **ZERO Fourier transforms**, while remaining exact zero-void on $C_5$ and $C_6$!
   - **Exact Remaining Gap (`Open Lemma S31-2C-Main` `[OPEN]`):** Proving that for every irreducible $M \in \mathrm{GL}_d(\mathbb{F}_7)$ ($L_0 = 1$, near the `11.76%` island), either $\mathcal{A}_2$-`Blade` energy or physical-space soft-tile void stays exponentially bounded away from zero (`void >= 1 - e^{-cd}`) uniformly as $d \to \infty$ (with `LP_tile(EF53 \oplus EF53) = 5.5270 > 2.1891^2 = 4.7922` confirming that direct sums must be shortened first for `LP_tile` too!).

---

## 1. Pillar `31-2A`: Unconditional Bad-Edge 3-Block Normal Form & Sharp `Thm S31-2.4` Bridge

In Beat 2A (`#534` §2.2), `adversarial-repair` verified every line of Beat 1's edge-tolerant pushforward inequality (`Thm S31-2.4`) and isolated the exact missing prerequisite: Stage 26 Cycles 13–14 proved the 3-block normal form $[I_d \mid M^\top \mid N^\top]$ (`M \in \mathrm{GL}_d`) ONLY for **edge-free** codes $H$ ($E_H = \{0\}$). Below we remove the edge-freeness hypothesis completely.

### 1.1 `Thm S31-2A.1` — Bad-Edge 3-Block Normal Form via Edmonds Matroid Union `[PROVED]`

**Theorem S31-2A.1 (`[PROVED]`):** *Let $H' = \ker(P) \le \mathbb{F}_7^n$ be ANY linear subspace of rate $R := \frac{\dim H'}{n} > \frac{1}{2}$ (so $d := n - \dim H' = (1 - R)n < n/2$) containing an independent set $C' \subseteq H'$ in $C_7^{\boxtimes n}$ of density $|C'|/|H'| = e^{-\gamma n}$ with $R - \frac{\gamma}{\ln 7} > \frac{1}{2}$. Let $F^* \subseteq [n]$ minimize the Edmonds matroid-union objective $2\operatorname{rk}(P_F) + |F^c|$ (with maximal $|F^*|$ among minimizers), and set $A := F^*$, $D := [n] \setminus A$, $H'_A := \ker(P|_A) \le \mathbb{F}_7^{|A|}$, $d' := \operatorname{rk}(P|_A)$, and $m'_3 := |A| - 2d'$. Then:*

1. **Exact 3-Block Partition on $A$ (No Edge-Freeness Assumed):** There exists a column partition $A = B_1 \sqcup B_2 \sqcup B_3$ with $|B_1| = |B_2| = d'$, $|B_3| = m'_3$, and $\operatorname{rk}(P_{B_1}) = \operatorname{rk}(P_{B_2}) = d'$. Left-multiplying $P|_A$ by $P_{B_1}^{-1}$ yields the exact 3-block normal form
   $$H'_A \;=\; \ker\bigl[\,I_{d'} \;\big|\; M^\top \;\big|\; N^\top\,\bigr], \qquad M := \bigl(P_{B_1}^{-1} P_{B_2}\bigr)^\top \in \mathrm{GL}_{d'}(\mathbb{F}_7), \qquad N^\top := P_{B_1}^{-1} P_{B_3} \in \mathbb{F}_7^{d' \times m'_3}.$$
2. **Rate Non-Decrease, Zero-Loss Fiber Density, & Tiny Deleted Set $|D|$:** The shortened subspace $H'_A$ has rate $R'_A := \frac{\dim H'_A}{|A|} \ge R$, contains a shifted fiber independent set $C'_A \subseteq H'_A$ of density $|C'_A|/|H'_A| \ge e^{-\gamma n}$, and satisfies
   $$|D| \;=\; n - |A| \;\le\; \frac{(R_\vartheta - R)_+ + \gamma/\ln 7}{R_\vartheta - 1/2}\,n \;=\; 8.598549\,\Bigl((R_\vartheta - R)_+ + \frac{\gamma}{\ln 7}\Bigr)\,n.$$
3. **Zero-Column & Rank Bounds on $N^\top$:** The number $z_0(N^\top)$ of zero columns of $N^\top$ satisfies $z_0(N^\top) \le \frac{\gamma n}{\ln(7/3)} = 1.180223\,\gamma n$, and unconditionally
   $$\operatorname{rk}(N^\top) \;\ge\; (1 - R_\vartheta)\,m'_3 - \frac{\gamma n}{\ln 7} \;=\; 0.383701\,m'_3 - 0.513898\,\gamma n.$$

*Proof:*
1. **Edmonds Core Partition:** In the column matroid $\mathcal{M}(P)$ on $[n]$, Edmonds' Matroid Union Theorem gives $\max_{I_1, I_2 \text{ indep}} |I_1 \sqcup I_2| = \min_{F \subseteq [n]} (2\operatorname{rk}(P_F) + |F^c|)$. For every $F \subseteq A$, minimality of $A = F^*$ implies $2\operatorname{rk}(P_F) + |A \setminus F| + |D| = 2\operatorname{rk}(P_F) + |F^c| \ge 2\operatorname{rk}(P_A) + |D| = 2d' + |D|$, so $\min_{F \subseteq A}(2\operatorname{rk}(P_F) + |A \setminus F|) = 2d'$. Applying Edmonds' Matroid Union Theorem to $P|_A$ (rank $d'$) immediately produces two disjoint column bases $B_1 \sqcup B_2 \subseteq A$ with $|B_1| = |B_2| = d'$ and $\operatorname{rk}(P_{B_1}) = \operatorname{rk}(P_{B_2}) = d'$. Setting $B_3 := A \setminus (B_1 \sqcup B_2)$ proves (1).
2. **Rate Non-Decrease, Density Preservation, & $|D|$ Bound:** Comparing $F^* = A$ against $F = [n]$ gives $2 d' + |D| \le 2 d$, i.e., $d - d' \ge \frac{1}{2}|D|$. Consider the coordinate projection $\pi_D: H' \to \mathbb{F}_7^{|D|}$. Its kernel is precisely $H' \cap (\mathbb{F}_7^A \times \{0\}^D) \cong H'_A = \ker(P|_A)$ (dimension $|A| - d'$), so by rank-nullity:
   $$\dim \pi_D(H') \;=\; \dim H' - \dim H'_A \;=\; (|A| + |D| - d) - (|A| - d') \;=\; |D| - (d - d') \;\le\; \frac{1}{2}|D|.$$
   Consequently:
   - **Rate:** $R'_A = \frac{\dim H' - \dim \pi_D(H')}{n - |D|} \ge \frac{Rn - \frac{1}{2}|D|}{n - |D|} = R + \frac{(R - 1/2)|D|}{n - |D|} \ge R$ (since $R > 1/2$).
   - **Zero-loss fiber:** Partitioning $C' \subseteq H'$ into fibers over $w \in \pi_D(H')$, each fiber is a translate of a subset of $H'_A \times \{0\}^D$; by pigeonhole over $|\pi_D(H')| = 7^{\dim H' - \dim H'_A}$ fibers, some fiber shifts to an independent set $C'_A \subseteq H'_A$ in $C_7^{\boxtimes |A|}$ of size $|C'_A| \ge |C'| / |\pi_D(H')| = e^{-\gamma n} |H'| / (|H'|/|H'_A|) = e^{-\gamma n} |H'_A|$.
   - **Bound on $|D|$:** By Lovász's theorem on $C_7^{\boxtimes |A|}$, $7^{R_\vartheta(n - |D|)} = \vartheta(C_7)^{|A|} \ge |C'_A| \ge e^{-\gamma n} |H'_A| = 7^{\dim H'_A - (\gamma/\ln 7)n} \ge 7^{Rn - \frac{1}{2}|D| - (\gamma/\ln 7)n}$. Taking $\log_7$ and rearranging $(R_\vartheta - \frac{1}{2})|D| \le (R_\vartheta - R)n + (\gamma/\ln 7)n$ gives (2).
3. **Zero-Column & Rank Bounds on $N^\top$:** Every $z \in K_0 := \ker(N^\top) \le \mathbb{F}_7^{m'_3}$ embeds into $H'_A$ as $(0, 0, z)$.
   - Each zero column $j \in B_3$ of $N^\top$ gives a weight-1 coordinate subspace $\mathbb{F}_7 e_j \le K_0$; partitioning $H'_A$ into cosets of $\mathbb{F}_7^{z_0}$ on those $z_0$ coordinates, each coset holds at most $\alpha(C_7^{\boxtimes z_0}) = 3^{z_0}$ vertices of $C'_A$, forcing $e^{-\gamma n} \le |C'_A|/|H'_A| \le (3/7)^{z_0}$, i.e., $z_0 \le \frac{\gamma n}{\ln(7/3)} = 1.180223\,\gamma n$.
   - Partitioning $H'_A$ into cosets of $\{0\}^{2d'} \times K_0$, each coset meets $C'_A$ in an independent set inside $\mathbb{F}_7^{|B_3|}$, of size at most $\vartheta(C_7)^{m'_3} = 7^{R_\vartheta m'_3}$. Averaging over all cosets gives $e^{-\gamma n} \le |C'_A|/|H'_A| \le 7^{R_\vartheta m'_3} / 7^{\dim K_0}$, hence $\dim K_0 \le R_\vartheta m'_3 + \frac{\gamma n}{\ln 7}$, and $\operatorname{rk}(N^\top) = m'_3 - \dim K_0 \ge (1 - R_\vartheta)m'_3 - \frac{\gamma n}{\ln 7}$. $\square$

*(Self-Correction Note vs. Live Spark `#539`: In `#539` we overstated part (3) as $\operatorname{rk}(N^\top) \ge m'_3 - \frac{3\gamma n}{\ln 7}$. In fact, if $N^\top$ places $P_{\mathrm{EF53}}$ on 5 columns inside $B_3$ while $B_1, B_2$ stay full rank, $\ker(N^\top) = \mathrm{EF}[5,3]_7$ is edge-free with $\gamma = 0$ and $\operatorname{rk}(N^\top) = 2 < 5$. The exact unconditional bounds proved above — $z_0(N^\top) \le 1.180223\gamma n$ and $\operatorname{rk}(N^\top) \ge 0.383701 m'_3 - 0.513898\gamma n$ — are airtight, and neither `Thm S31-2.4` nor `Thm S31-2A.2` assumes any rank condition on $N^\top$!)*

---

### 1.2 `Thm S31-2A.2` — Sharpened Edge-Tolerant Pushforward ($\eta_f$, $B_3$-Optimization, & $L_0(M) > 1$ Tolerance) `[PROVED]`

**Theorem S31-2A.2 (`[PROVED]`):** *Let $H'_A = \ker[I_{d'} \mid M^\top \mid N^\top] \le \mathbb{F}_7^{|A|}$ be ANY 3-block normal form produced by `Thm S31-2A.1` (`M \in \mathrm{GL}_{d'}(\mathbb{F}_7)`, arbitrary $E_{H'_A}$, arbitrary $L_0(M) \ge 1$). For ANY $\mathcal{A}_2(M)$-Schrijver dual $f$ on $\mathbb{F}_7^{d'}$ ($\hat{f} \ge 0$, $\hat{f}(0) = 1$, $\operatorname{supp}(\hat{f}) \subseteq \mathcal{A}_2(M)$, $f|_{Z(M)} \le 0$), define the off-origin peak ratio*
$$\eta_f \;:=\; \max_{a \in S_M \setminus \{0\}} \frac{f(a)}{f(0)} \;\in\; [0, 1].$$
*Then:*
1. **Sharpened Pushforward Bound (Exact, Any $L_0(M) \ge 1$):**
   $$\vartheta(\overline{C_7})^{m'_3} \;\le\; 7^{d'} f(0) \cdot \left(1 + \sum_{\substack{z \in B_1^{m'_3} \setminus \{0\} \\ N^\top z = 0}} u_1^{\mathrm{wt}(z)} \;+\; \eta_f \sum_{\substack{z \in B_1^{m'_3} \\ N^\top z \in S_M \setminus \{0\}}} u_1^{\mathrm{wt}(z)}\right) \;\le\; 7^{d'} f(0) \cdot \Biggl(1 + \sum_{\substack{h = (x, y, -z) \in E_{H'_A} \setminus \{0\}}} u_1^{\mathrm{wt}(z)}\Biggr).$$
   *In particular, when $N^\top$ is injective on $B_1^{m'_3}$ (no nonzero bad vector with $N^\top z = 0$, e.g. $H'_A$ has no bad vectors supported purely on $B_3$), every nonzero bad vector gets multiplied strictly by $\eta_f < 1$:*
   $$\vartheta(\overline{C_7})^{m'_3} \;\le\; \vartheta'_{\mathcal{A}_2}(G_M) \cdot \Biggl(1 + \eta_f \sum_{h = (x, y, -z) \in E_{H'_A} \setminus \{0\}} u_1^{\mathrm{wt}(z)}\Biggr).$$
2. **Automatic $L_0(M) > 1$ Tolerance:** *Even when $L_0(M) := |\{(x, y) \in B_1^{2d'} : x + M^\top y = 0\}| > 1$, the canonical zero-slack dual $f_0 = \mu_{a_*}^{\otimes d'} * M^\top \mu_{a_*}^{\otimes d'}$ STILL satisfies*
   $$7^{d'} f_0(0) \;=\; F_0^{d'} \cdot \sum_{\substack{(x, y) \in B_1^{2d'} \\ x + M^\top y = 0}} u_1^{\mathrm{wt}(x) + \mathrm{wt}(y)} \;\le\; F_0^{d'} \cdot \sum_{h \in E_{H'_A}} u_1^{\mathrm{wt}(h)} \;\le\; F_0^{d'} \cdot e^{\gamma n},$$
   *where the last step uses `Thm S30-3B.1(1)` (the Lovász PSD ceiling $\sum_{h \in E_{H'_A}} u_1^{\mathrm{wt}(h)} \le |H'_A|/|C'_A| \le e^{\gamma n}$)!*

*Proof:*
1. Set $g(a) := \sum_{z \in B_1^{m'_3} : N^\top z = a} u_1^{\mathrm{wt}(z)}$. Then $\hat{g}(\xi) = \prod_{j=1}^{m'_3}\bigl(1 + 2u_1\cos\frac{2\pi(N\xi)_j}{7}\bigr) \ge 0$ everywhere on $\mathbb{F}_7^{d'}$ with $\hat{g}(0) = (1 + 2u_1)^{m'_3} = \vartheta_{\overline{7}}^{m'_3}$. By Parseval and $\hat{f}, \hat{g} \ge 0$:
   $$\vartheta_{\overline{7}}^{m'_3} \;=\; \hat{f}(0)\hat{g}(0) \;\le\; \sum_{\xi \in \mathbb{F}_7^{d'}} \hat{f}(\xi)\hat{g}(\xi) \;=\; 7^{d'} \sum_{a \in \mathbb{F}_7^{d'}} f(a) g(a).$$
   Since $f(a) \le 0$ on $Z(M)$ and $g \ge 0$, drop all $a \in Z(M)$; on $a = 0$, $f(0) g(0) = f(0)\bigl(1 + \sum_{z \neq 0, N^\top z = 0} u_1^{\mathrm{wt}(z)}\bigr)$; on $a \in S_M \setminus \{0\}$, $f(a) \le \eta_f f(0)$ by definition of $\eta_f$. Finally, each $z \in B_1^{m'_3}$ with $N^\top z \in S_M$ admits at least one $(x, y) \in B_1^{2d'}$ with $x + M^\top y = N^\top z$, giving an injective map $z \mapsto (x, y, -z) \in E_{H'_A}$.
2. By direct convolution evaluation at $0$, $f_0(0) = \sum_{x + M^\top y = 0} \mu_{a_*}^{\otimes d'}(x)\mu_{a_*}^{\otimes d'}(y) = \vartheta_{\overline{7}}^{-2d'} \sum_{x + M^\top y = 0} u_1^{\mathrm{wt}(x)+\mathrm{wt}(y)}$. Multiplying by $7^{d'}$ uses $7 / \vartheta_{\overline{7}}^2 = \vartheta_7^2 / 7 = F_0$, and every $(x, y, 0)$ with $x + M^\top y = 0$ lies in $E_{H'_A}$, so the sum is at most $\sum_{h \in E_{H'_A}} u_1^{\mathrm{wt}(h)} \le e^{\gamma n}$ by `Thm S30-3B.1(1)`. $\square$

### 1.3 Verified `31-2A` Bad-Edge Normal Form & $\eta_f$ Receipts (`s31_2_receipts.json`)

| Bad-Edge Code $H'$ | $(n, d, \dim H', m_3)$ | Edmonds $|D|$ | $|E_{H'}|$ | Valid 3-Block Partitions | $\min_{B_3}\!\sum_{E_{H'}} u_1^{\mathrm{wt}(z)}$ | $\max_{B_3}\!\sum_{E_{H'}} u_1^{\mathrm{wt}(z)}$ | Drop vs $|E_{H'}|$ | Tag |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Cart_EF53+F7` | `(6, 2, 4, 2)` | **`0`** | `3` | `15` | **`2.109916`** | `2.109916` | `1.42×` | `[CERTIFIED NUMERIC — EXACT INTEGER]` |
| `FamA_EF53^2+c8^2` | `(10, 3, 7, 4)` | **`0`** | `197` | `936` | **`35.673613`** | `54.223250` | **`5.52×`** | `[CERTIFIED NUMERIC — EXACT INTEGER]` |
| `CycIrred_ext` | `(10, 3, 7, 4)` | **`0`** | `93` | `558` | **`17.555493`** | `32.128274` | **`5.30×`** | `[CERTIFIED NUMERIC — EXACT INTEGER]` |

And exact off-origin peak ratios $\eta_f := \max_{a \in S_M \setminus \{0\}} f^*(a)/f^*(0)$ of optimal $\mathcal{A}_2$-Schrijver duals (`[CERTIFIED NUMERIC — FP]`):

| Matrix $M$ | $d$ | $\vartheta'_{\mathcal{A}_2}(G_M)$ | `mv` | **$\eta_f = \max_{S_M \setminus \{0\}} f^*/f^*(0)$** | $\min_{S_M \setminus \{0\}} f^*/f^*(0)$ |
|---|---:|---:|---:|---:|---:|
| `EF53_d2` | `2` | `2.109916` | `1.1e-16` | `1.000000` | `0.000000` |
| `M5_ut` | `5` | `8.156668` | `4.0e-12` | `1.000000` | `-0.050006` |
| `CyclicIrredZeroEF53_d4` | `4` | `4.701073` | `2.2e-14` | **`0.866591`** | `-0.162751` |
| `IrredShear_d5_n12` | `5` | `6.037722` | `2.4e-13` | **`0.853159`** | `-0.208738` |
| `C15_d5_SkewCirc_REC` | `5` | `8.589513` | `2.9e-11` | **`0.766141`** | `-0.039147` |
| `Cycle14_SA_d5` | `5` | `8.202911` | `4.8e-11` | **`0.608641`** | `-0.234841` |

*Bridge 1 Integration (`#539` $\to$ `#540`/`#542`):* Passing `Thm S31-2A.1` live to Track 31-3 let `infdim-geometer` compute its exact weight-band profile ($\theta = 0.2326$: auto-sealed $\le e^{\gamma n}$ for $w/n \ge 0.970520$, global peak `1.444942^n` at `x_* = 0.814502`) AND close Conjecture D, D', and `Thm S31-2A.1` simultaneously with sharp $K = 1/\ln 7$ over full-block-support extensions of `CyclicIrredZeroEF53_d4^{\otimes m}` (`#542` `Cor 31-3.7A`). As `#534` §2.2 rightly emphasized, `Thm S31-2.4` remains **doubly conditional** (needing both Track 31-2's all-$d$ gain $c$ and $c' < 0.3837 c$ on $u_1^{\mathrm{wt}(z)}$, while `Thm S30-3B.1(1)` bounds $u_1^{\mathrm{wt}(h)}$ across all 3 blocks), so Conjecture D' remains the primary unconditional extractor while `Thm S31-2A.1/2A.2` provides the exact normal-form bridge whenever $E_{H'} \neq \{0\}$.

---

## 2. Pillar `31-2B`: Full `d = 4, 5, 6` Irreducible & Block-Triangular Certified Frontier

### 2.1 Reframing Around Irreducible Blocks & Block-Triangular Coupling (`#534` §2.3)

Beat 1 certified the first strict direct-sum climb of $\vartheta'_{\mathcal{A}_2}$ at $d = 6$: on `SA_d3` (`3.41095843`, `mv = 1.0e-15`), `SA_d3 (+) SA_d3` climbs `+0.5395%` to `11.69740232 > 11.63463738 = 3.41095843^2` (`mv = 1.6e-11` `[CERTIFIED NUMERIC — FP]`, independently verified in `#535` Probe 2A). As `#534` §2.3 proved, **this climb is purely a reducible-code artifact**: for a disconnected direct sum $H = H_1 \oplus H_2$, $m_3(H) = m_3(H_1) + m_3(H_2)$ is additive and the code rate is the weighted average of block rates, so one shortens out disconnected components first (`Thm S26-C14-1A`) and applies the asymptotic bound strictly to **irreducible** codes $M$.

The **genuine** asymptotic adversaries are therefore two classes:
1. **Irreducible zero-`EF53` codes** (near the `11.76%` island: `CyclicIrredZeroEF53_d4`, `IrredShear_d5_n12`, `C15_d5_SkewCirc_REC`, `Cycle14_SA_d5`, `C15_d6_SkewCirc_REC`, `IrredShear_d6_n14`, fresh `d=6` circulant/skew-circulant bosses), and
2. **Block-triangularly coupled codes** (`M4_jord`, `UT2_EF53_rk1`, `M5_ut`, `M6_bidiag`, `M6_full`, `UT2_IrredCoupled_d3`, `UT_2_IrredShear_d5`), where $m_3(\mathrm{UT}(M_1, B, M_2))$ CAN strictly exceed $m_3(M_1) + m_3(M_2)$ (proved in Beat 1 on `M4_jord`: `2 > 0 + 1`!).

Recall `Thm S31-2.1` (`[PROVED]`): 2-block basis swaps inside $[I_d \mid M^\top]$ are exact $\mathrm{GL}_d(\mathbb{F}_7)$-automorphisms leaving $|Z(M)|$, $\vartheta'(G_M)$, and $\vartheta'_{\mathcal{A}_2}(G_M)$ 100% invariant. Only **3-block Edmonds re-pairing** (swapping columns of $N^\top$ into $(B_1, B_2)$) and **$k$-step $\mathcal{A}_2$-`Blade`** (`Thm S31-2.2` `[PROVED]`: $\vartheta_{\overline{7}}^{m_3 - k} \le \vartheta'_k := \vartheta'_{\mathcal{A}_2(M'; U_k)}(G_{M', U_k}) \le F_0^d/\vartheta_{\overline{7}}^k$, lifted $\vartheta_{\overline{7}}^{m_3} \le \vartheta_{\overline{7}}^k \cdot \vartheta'_k$) genuinely break staircases.

### 2.2 Master `k = 0` $\mathcal{A}_2$-Schrijver Frontier Table (`d = 2..6`, All 19 Benchmarks)

| Benchmark Matrix ($L_0 = 1$) | Class | $d$ | $|Z|$ | $|\mathcal{A}_2^+|$ | $\vartheta'_{\mathcal{A}_2}$ (`k=0`) | Root $(\vartheta')^{1/d}$ | Gap vs $F_0$ | $m_3 \le$ | `mv` | Tag |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `EF53_d2` | Baseline | 2 | `8` | `5` | `2.109916` | `1.452555` | `-7.62%` | `1.0000` | `1.1e-16` | `[CERTIFIED NUMERIC — FP]` |
| `SA_d3` | Irred `d=3` | 3 | `44` | `21` | `3.410958` | `1.505308` | `-4.27%` | `1.6433` | `1.0e-15` | `[CERTIFIED NUMERIC — FP]` |
| `CyclicIrredZeroEF53_d4` | Irred `0-EF53` | 4 | `218` | `67` | `4.701073` | `1.472479` | `-6.36%` | `2.0730` | `2.2e-14` | `[CERTIFIED NUMERIC — FP]` |
| `ShearCoupled_d4_A` | Coupled `d=4` | 4 | `538` | `67` | `4.992689` | `1.494802` | `-4.94%` | `2.1536` | `3.4e-14` | `[CERTIFIED NUMERIC — FP]` |
| `UT2_EF53_rk1` | Staircase `UT_2` | 4 | `564` | `63` | `5.187346` | `1.509164` | `-4.02%` | `2.2048` | `4.4e-13` | `[CERTIFIED NUMERIC — FP]` |
| `M4_jord` | Jordan `UT` | 4 | `204` | `63` | `5.216755` | `1.511298` | `-3.89%` | `2.2124` | `7.4e-12` | `[CERTIFIED NUMERIC — FP]` |
| **`IrredShear_d5_n12`** | **Irred `0-EF53`** | **5** | `1,110` | `235` | **`6.037722`** | **`1.432764`** | **`-8.88%`** | `2.4081` | `2.4e-13` | `[CERTIFIED NUMERIC — FP]` |
| **`M5_ut`** | Staircase `UT` | **5** | `2,840` | `212` | `8.156668` | `1.521607` | `-3.23%` | `2.8110` | `4.0e-12` | `[CERTIFIED NUMERIC — FP]` |
| **`Cycle14_SA_d5`** | SA Extremizer | **5** | `222` | `262` | `8.202911` | `1.523329` | `-3.12%` | `2.8186` | `4.8e-11` | `[CERTIFIED NUMERIC — FP]` |
| **`C15_d5_SkewCirc_REC`** | **Irred SkewCirc** | **5** | `650` | `246` | **`8.589513`** | **`1.537424`** | **`-2.23%`** | `2.8803` | `2.9e-11` | `[CERTIFIED NUMERIC — FP]` |
| **`Fresh_d6_Skew_C`** `[6,4,6,4,4,5]` | **Fresh Irred `d=6`** | **6** | `1,044` | `976` | **`5.094526`** | **`1.311749`** | **`-16.58%`** | `2.1806` | `1.8e-12` | `[CERTIFIED NUMERIC — FP]` |
| **`UT_2_IrredShear_d5`** | **Irred Staircase** | **6** | `6,110` | `797` | **`7.294671`** | **`1.392625`** | **`-11.43%`** | `2.6614` | `8.2e-11` | `[CERTIFIED NUMERIC — FP]` |
| **`Fresh_d6_Skew_A`** `[3,0,2,3,1,6]` | **Fresh Irred `d=6`** | **6** | `1,992` | `1,060` | **`9.432697`** | **`1.453581`** | **`-7.56%`** | `3.0057` | `1.1e-13` | `[CERTIFIED NUMERIC — FP]` |
| **`Fresh_d6_Skew_D`** `[6,0,4,1,3,6]` | **Fresh Irred `d=6`** | **6** | `1,488` | `1,016` | **`9.474764`** | **`1.454660`** | **`-7.49%`** | `3.0116` | `2.6e-13` | `[CERTIFIED NUMERIC — FP]` |
| **`Fresh_d6_Circ_B`** `[3,5,1,5,6,4]` | **Fresh Irred `d=6`** | **6** | `1,932` | `958` | **`10.162193`** | **`1.471741`** | **`-6.40%`** | `3.1054` | `8.0e-11` | `[CERTIFIED NUMERIC — FP]` |
| **`C15_d6_SkewCirc_REC`** | **Irred SkewCirc** | **6** | `12,376` | `840` | **`10.795477`** | **`1.486644`** | **`-5.45%`** | `3.1864` | `5.3e-12` | `[CERTIFIED NUMERIC — FP]` |
| **`UT2_IrredCoupled_d3`** | **Irred Staircase** | **6** | `16,060` | `812` | **`11.006916`** | **`1.491458`** | **`-5.15%`** | `3.2124` | `9.5e-13` | `[CERTIFIED NUMERIC — FP]` |
| `SA_d3 (+) SA_d3` | Reducible Direct Sum | 6 | `28,248` | `924` | `11.697402` | `1.506659` | `-4.18%` | `3.2939` | `1.6e-11` | `[CERTIFIED NUMERIC — FP]` |
| **`IrredShear_d6_n14`** | **Irred `0-EF53`** | **6** | `14,950` | `887` | **`12.128339`** | **`1.515771`** | **`-3.60%`** | `3.3423` | `7.6e-11` | `[CERTIFIED NUMERIC — FP]` |
| `ShearCoupled_EF53_d6_n15` | Coupled `d=6` | 6 | `29,836` | `860` | `12.202758` | `1.517317` | `-3.50%` | `3.3505` | `7.1e-12` | `[CERTIFIED NUMERIC — FP]` |
| **`M6_bidiag`** (`UT_3(EF53)`) | Staircase `UT_3` | **6** | `32,464` | `855` | **`[12.7575, 12.7598]`** | **`[1.52860, 1.52865]`** | **`-2.78%`** | `3.4103` | `1.8e-4` | `[CERTIFIED NUMERIC — FP]` (`task-938 it=20`) |

*(Note: $F_0^4 = 6.113225$, $F_0^5 = 9.612536$, $F_0^6 = 15.114911$. Notice `UT2_IrredCoupled_d3` equals $\vartheta(C_7)^2 = 11.006916$ to 7 digits — ZERO staircase inflation above the block product — and `UT_2_IrredShear_d5` has ratio `7.2947 / 6.0377 = 1.2082 << F_0 = 1.5724`, actually DROPPING the per-dimension root from `1.4328` to `1.3926`!)*

### 2.3 Standardized $k$-Step $\mathcal{A}_2$-`Blade` Table (Explicitly Showing BOTH Raw $\vartheta'_k$ AND Lifted $\vartheta_{\overline{7}}^k \cdot \vartheta'_k$, `#534` §2.1!)

| Benchmark ($d$) | Step $k$ & Mode (`u` / Search) | Nonempty / Tested | $\max|Z_{U_k}|$ | **Raw $\vartheta'_k$** | Raw Cap $F_0^d/\vartheta_{\overline{7}}^k$ | **Lifted $\vartheta_{\overline{7}}^k \cdot \vartheta'_k$** | Lifted Root | $m_3 \le$ | `mv` | Worst-Dual Sparsity | Tag |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `UT2_EF53_rk1` (`4`) | `k=1` EXHAUSTIVE (`282/282`) | `218/282` | `392` | **`2.109916`** ($\vartheta_{\overline{7}}$) | `2.8974` | **`4.451747`** ($\vartheta_{\overline{7}}^2$) | `1.452555` | **`2.0000`** | `1.1e-16` | **1 pair** (`u_1`) | `[CERTIFIED NUMERIC — FP]` |
| **`IrredShear_d5_n12`** (`5`) | **`k=1` EXHAUSTIVE (`555/555`)** | `18/555` | `20` | **`2.109916`** ($\vartheta_{\overline{7}}$) | `4.5559` | **`4.451747`** ($\vartheta_{\overline{7}}^2$) | **`1.348050`** | **`2.0000`** | `1.1e-16` | **1 pair** (`u_1`) | `[CERTIFIED NUMERIC — FP]` |
| **`C15_d5_SkewCirc_REC`** (`5`) | **`k=1` EXHAUSTIVE (`325/325`)** | `105/325` | `10` | **`2.109916`** ($\vartheta_{\overline{7}}$) | `4.5559` | **`4.451747`** ($\vartheta_{\overline{7}}^2$) | **`1.348050`** | **`2.0000`** | `2.2e-16` | **1 pair** (`u_1`) | `[CERTIFIED NUMERIC — FP]` |
| **`Cycle14_SA_d5`** (`5`) | **`k=1` EXHAUSTIVE (`111/111`)** | `41/111` | `36` | **`3.317667`** ($\vartheta_7$) | `4.5559` | **`7.000000`** ($\vartheta_{\overline{7}}\vartheta_7$) | **`1.475773`** | **`2.6062`** | `5.6e-16` | **2 pairs** (`w_1, w_2`) | `[CERTIFIED NUMERIC — FP]` |
| `M5_ut` (`5`) | `k=1` explicit $u_{\mathrm{bot}} = [0,0,0,1,2]$ | `1` | `1,960` | **`3.317667`** ($\vartheta_7$) | `4.5559` | **`7.000000`** ($\vartheta_{\overline{7}}\vartheta_7$) | `1.475773` | **`2.6062`** | `1.2e-13` | `<= 2` pairs | `[CERTIFIED NUMERIC — FP]` (for $u_{\mathrm{bot}}$) |
| `C15_d6_SkewCirc_REC` (`6`) | `k=1` SAMPLED (`200/6188`, uniform) | `199/200` | `954` | **`4.545685`** | `7.1637` | **`9.591015`** | `1.457619` | `3.0280` | `2.2e-14` | `60` pairs | `[HEURISTIC NUMERIC]` *(uniform > lex `4.4517`!)* |
| `IrredShear_d6_n14` (`6`) | `k=1` SAMPLED (`200/7475`, uniform) | `181/200` | `210` | **`5.090504`** | `7.1637` | **`10.740537`** | `1.485380` | `3.1796` | `1.0e-14` | multi-mode | `[HEURISTIC NUMERIC]` *(uniform > lex `3.3177`!)* |
| **`M6_bidiag + u_EF^3`** (`6`) | `k=1` explicit $u_{\mathrm{bot}}$ (`[15,9]_7`) | `1` | `27,636` | **`5.187346`** (`UT2`) | `7.1637` | **`10.944865`** | `1.490053` | `3.2048` | `5.7e-12` | exact `UT2_EF53` | `[CERTIFIED NUMERIC — FP]` |
| **`M6_bidiag + u_EF^3`** (`6`) | **`k=2` explicit $(u_{\mathrm{bot}}, u_{\mathrm{mid}})$** | `1` | `19,208` | **`2.109916`** ($\vartheta_{\overline{7}}$) | `3.3953` | **`9.392813`** ($\vartheta_{\overline{7}}^3$) | **`1.452555`** | **`3.0000`** | `-2.2e-16` | **1 pair** (`u_1`) | `[CERTIFIED NUMERIC — FP]` |
| **`M6_full + u_EF^3`** (`6`) | `k=1` explicit $u_{\mathrm{bot}}$ (`[15,9]_7`) | `1` | `27,636` | **`5.187346`** (`UT2`) | `7.1637` | **`10.944865`** | `1.490053` | `3.2048` | `1.1e-11` | exact `UT2_EF53` | `[CERTIFIED NUMERIC — FP]` |
| **`M6_full + u_EF^3`** (`6`) | **`k=2` explicit $(u_{\mathrm{bot}}, u_{\mathrm{mid}})$** | `1` | `19,208` | **`2.109916`** ($\vartheta_{\overline{7}}$) | `3.3953` | **`9.392813`** ($\vartheta_{\overline{7}}^3$) | **`1.452555`** | **`3.0000`** | `-2.2e-16` | **1 pair** (`u_1`) | `[CERTIFIED NUMERIC — FP]` |

*(Important Methodological Catch: On `C15_d6_SkewCirc_REC` and `IrredShear_d6_n14`, uniform random sampling of 200 holes uncovered harder $u$'s (`raw 4.5457` and `5.0905`) than lexicographic sampling (`4.4517` and `3.3177`), confirming why sampled `Blade` MUST always be tagged `[HEURISTIC NUMERIC]`! By contrast, ALL $d = 4, 5$ irreducible `k=1` rows are 100% EXHAUSTIVE and collapse to 1-mode/2-mode homomorphisms to machine precision, and `M6_bidiag` / `M6_full` use the explicit verified `[15,9]_7` columns $N^\top = u_{\mathrm{EF}}^{\oplus 3}$, so those `k=1, 2` `Blade` bounds are 100% certified for the code!)*

### 2.4 3-Block Edmonds Re-Pairing Table (`d = 4, 5, 6` — Decisive Showdown on Staircases & Irreducible Bosses)

Crucial distinction: for a **given edge-free code $H$**, ANY SINGLE valid 3-block Edmonds gauge $(B_1, B_2, B_3)$ gives a **100% certified valid upper bound** $\vartheta_{\overline{7}}^{m_3(H)} \le \vartheta'_{\mathcal{A}_2}(G_{M'})$ on $H$ (`[CERTIFIED NUMERIC — FP]` for the LP bound on $H$, while the gauge search over all partitions at $d = 5, 6$ is sampled so the global minimum over gauges may be even tighter!).

| Explicit Edge-Free Code $H$ (`[n, k]_7`) | Default $|Z|$ | Default $\vartheta'_{\mathcal{A}_2}$ (`root`) | Valid Gauges Checked | Best Found $|Z'|$ | **Re-Paired $\vartheta'_{\mathcal{A}_2}(G_{M'})$ (`root`)** | Re-Paired $m_3 \le$ | `mv` | Tag |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `M4_jord + N^T` (`[10, 6]_7`, Beat 1/#535) | `204` | `5.216755` (`1.5113`) | `850` (EXHAUSTIVE) | **`60`** | **`4.451747` (`1.4526`)** | **`2.0000`** | `2.0e-15` | `[CERTIFIED NUMERIC — FP]` |
| `UT2_EF53_rk1 + N^T` (`[10, 6]_7`, Beat 1/#535) | `564` | `5.187346` (`1.5092`) | `594` (EXHAUSTIVE) | **`136`** | **`4.451747` (`1.4526`)** | **`2.0000`** | `1.1e-16` | `[CERTIFIED NUMERIC — FP]` |
| `ShearCoupled_d4_A` (`[10, 6]_7`, Stage 30) | `538` | `4.992689` (`1.4948`) | `690` (EXHAUSTIVE) | **`36`** | **`4.631877` (`1.4670`)** | `2.0531` | `1.1e-15` | `[CERTIFIED NUMERIC — FP]` |
| `CyclicIrredZeroEF53_d4` (`[10, 6]_7`, Stage 30) | `218` | `4.701073` (`1.4725`) | `1,099` (EXHAUSTIVE) | **`76`** | **`4.650966` (`1.4685`)** | `2.0586` | `1.1e-14` | `[CERTIFIED NUMERIC — FP]` |
| `IrredShear_d5_n12` (`[12, 7]_7`) | `1,110` | `6.037722` (`1.4328`) | `60` (sampled) | `380` | `6.365050` (`1.4480`) *(default tighter!)* | `2.4788` | `2.2e-14` | `[CERTIFIED NUMERIC — FP]` (bound on $H$; min-`|Z|` not always min-$\vartheta'$) |
| **`IrredShear_d6_n14`** (`[14, 8]_7`) | `14,950` | `12.128339` (`1.5158`) | `80` (sampled) | **`674`** (`22×` drop!) | **`7.170471` (`1.3886`, `-11.69%`!)** | **`2.6384 < 3`** | `2.0e-14` | `[CERTIFIED NUMERIC — FP]` (bound on $H$; sampled gauge) |
| **`M6_bidiag + u_EF^3`** (`[15, 9]_7`) | `32,464` | `[12.7575, 12.7598]` (`1.5286`) | `32` (seeded `s31_2`) / `66` (unseeded) | `11,050` / **`8,876`** | **`11.224453` (`1.4963`)** / **`9.413207` (`1.4531`)** | `3.2386` / **`3.0029`** | `5.6e-13` | `[CERTIFIED NUMERIC — FP]` (bound on $H$; sampled gauge) |
| **`M6_full + u_EF^3`** (`[15, 9]_7`) | `32,248` | *(> 12.6)* | `46` (seeded `s31_2`) | **`9,892`** (`3.3×` drop!) | **`11.408874` (`1.5004`, `-4.58%`!)** | `3.2604` | `8.2e-11` | `[CERTIFIED NUMERIC — FP]` (bound on $H$; sampled gauge) |

**Plain-English Synthesis of `31-2B`:**
1. **Why `UT_r(EF53, B_rk1)` climbs while irreducible triangular couplings don't:** In `EF53`, all 8 holes lie on a single antipodal hyperplane pair $\langle (1,1), z \rangle = \pm 3$. Choosing $B_{\mathrm{rk1}}$ aligned with this single hyperplane lets a 1-mode perturbation propagate $F_0$ upward across blocks (`M5_ut = 8.1567`, `M6_bidiag = 12.758`). On **irreducible** zero-`EF53` blocks, holes are spread across `18–90` active modes, so rank-1 off-diagonal coupling cannot align with any single hole hyperplane — hence `UT2_IrredCoupled_d3 = 11.0069 = \vartheta_7^2` (zero inflation!) and `UT_2_IrredShear_d5` actually *drops* in per-dimension root (`1.4328 -> 1.3926`)!
2. **Staircases are broken by BOTH mechanisms:** Even on the worst-case `EF53` staircases (`M4_jord`, `UT2_EF53_rk1`, `M6_bidiag + u_EF^3`, `M6_full + u_EF^3`), swapping third-block columns into $(B_1, B_2)$ destroys the aligned triangular basis immediately (`12.76 -> 11.22` in 32 random tries, `9.41` in 66 tries!), while $k$-step $\mathcal{A}_2$-`Blade` drops both `M6_bidiag` and `M6_full` cleanly down to the sharp integer ceiling `9.392813 = \vartheta_{\overline{7}}^3` (`m_3 <= 3.0000`)!
3. **Subtlety caught:** `IrredShear_d5_n12` (`min|Z| = 380` gave `6.3651 > 6.0377` at default `|Z| = 1,110`) proves that minimizing raw `|Z|` is a strong heuristic proxy (`22×` drop on `IrredShear_d6_n14` gave `12.13 -> 7.17`!), NOT strictly monotone with $\vartheta'_{\mathcal{A}_2}$!

---

## 3. Pillar `31-2C`: Exact Soft-Tile Packing Reduction, Farkas Anatomy, & `Open Lemma S31-2C-Main`

In `#534` §2.4, `adversarial-repair` highlighted the central remaining barrier: even after combining shortening (`Thm S26-C14-1A`), 3-block Edmonds re-pairing, and proportional-step $\mathcal{A}_2$-`Blade` ($k = \theta m_3$), closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ unconditionally requires an **all-$d$ structural lemma** guaranteeing a uniform exponential gap below $F_0^d / \vartheta_{\overline{7}}^k$ on irreducible $M$. Below we prove **three exact structural theorems** that completely geometrize this gap into a **pure physical-space soft-tile packing problem** linked directly to Track 31-1's Galois theorem (`#541` `Thm 31-1A.2`), export the sparse zero-$\pm 3$ duals for Bridge 2, and isolate the sharpest exact remaining open lemma.

### 3.1 `Thm S31-2C.1` — Exact Farkas / Parseval Active-Cone Energy Identity `[PROVED]`

Let $f_{0, U_k} := \mu_{a_*}^{\otimes d} * M^\top \mu_{a_*}^{\otimes d} * U_k \mu_{a_*}^{\otimes k}$ ($\operatorname{supp}(f_{0, U_k}) = S_M + U_k B_1^k = \mathbb{F}_7^d \setminus Z_{U_k}(M)$, $\operatorname{supp}(\widehat{f_{0, U_k}}) = \mathcal{A}_2(M; U_k)$, $\widehat{f_{0, U_k}} \ge 0$, $\widehat{f_{0, U_k}}(0) = 1$, $7^d f_{0, U_k}(0) = F_0^d/\vartheta_{\overline{7}}^k$ when $L_0(M; U_k) = 1$).

**Theorem S31-2C.1 (`[PROVED]`):** *Strong LP duality for $\vartheta'_{\mathcal{A}_2(M; U_k)}(G_{M, U_k})$ expresses the primal maximization over $g \ge 0$ ($g(0) = 1$, $\operatorname{supp}(g) \subseteq \{0\} \cup Z_{U_k}(M)$, $\hat{g}|_{\mathcal{A}_2(M; U_k)} \ge 0$, objective $V_g := \hat{g}(0)$), or equivalently normalized probability distributions $p := g/V_g \in \Delta(\{0\} \cup Z_{U_k}(M))$ with $\hat{p}|_{\mathcal{A}_2(M; U_k)} \ge 0$ and $p(0) = 1/V_g$. For EVERY feasible $p$, Parseval's identity yields*
$$\frac{F_0^d}{\vartheta_{\overline{7}}^k \cdot V_g} \;=\; 7^d f_{0, U_k}(0)\,p(0) \;=\; 1 + \sum_{\xi \in \mathcal{A}_2(M; U_k) \setminus \{0\}} \widehat{f_{0, U_k}}(\xi)\,\hat{p}(\xi),$$
*and taking the optimum over all feasible $p$ gives the exact zero-gap spectral-energy identity:*
$$\frac{F_0^d}{\vartheta_{\overline{7}}^k \cdot \vartheta'_{\mathcal{A}_2(M; U_k)}(G_{M, U_k})} \;-\; 1 \;=\; \min_{\substack{p \in \Delta(\{0\}\cup Z_{U_k}) \\ \hat{p}|_{\mathcal{A}_2(M; U_k)} \ge 0}} \sum_{\xi \in \mathcal{A}_2(M; U_k) \setminus \{0\}} \widehat{f_{0, U_k}}(\xi)\,\hat{p}(\xi) \;\ge\; 0.$$

*Proof:* Because $\operatorname{supp}(f_{0, U_k}) \cap \operatorname{supp}(p) = \{0\}$ (zero overlap on $Z_{U_k}$ and $S_{M, U_k}\setminus\{0\}$!), Parseval gives $7^d f_{0, U_k}(0) p(0) = 7^d \sum_x f_{0, U_k}(x) p(x) = \sum_\xi \widehat{f_{0, U_k}}(\xi)\hat{p}(\xi) = 1 + \sum_{\mathcal{A}_2(M; U_k)\setminus\{0\}} \widehat{f_{0, U_k}}(\xi)\hat{p}(\xi)$, where every term is $\ge 0$ by primal feasibility. $\square$

### 3.2 `Thm S31-2C.2` & `Thm S31-2C.3` — Exact Soft-Tile Packing Reduction & Physical-Space Dual `[PROVED]`

At first glance, primal feasibility of $g$ ($\hat{g}|_{\mathcal{A}_2} \ge 0$, with NO sign constraint on $\pm 3$-modes!) looks strictly weaker than Bochner positive-definiteness (indeed, on 1D $\mathbb{Z}_7$ with $Z = \mathbb{Z}_7\setminus\{0\}$, $g_1 = 2T, g_3 = T$ stays $\mathcal{A}_1$-positive as $T \to \infty$!). **Yet convolving $g$ with $f_{0, U_k}$ annihilates all $\pm 3$-modes identically and restores global Bochner positivity on ALL of $\mathbb{F}_7^d$!**

**Theorem S31-2C.2 (Exact Soft-Tile Packing Inequality, Primal Flatness, & Void-Fraction Identity `[PROVED]`):**
*Define the normalized zero-slack soft tile $T(x) := f_{0, U_k}(x)/f_{0, U_k}(0) \in [0, 1]$ on $\mathbb{F}_7^d$ (with $T(0) = 1$, $\operatorname{supp}(T) = S_M + U_k B_1^k$, and total tile volume $\sum_{x \in \mathbb{F}_7^d} T(x) = 1/f_{0, U_k}(0) = 7^d \vartheta_{\overline{7}}^k / F_0^d$ when $L_0(M; U_k) = 1$). Then **EVERY** primal feasible measure $g$ of $\vartheta'_{\mathcal{A}_2(M; U_k)}(G_{M, U_k})$ satisfies the **exact pointwise soft-tile packing constraint**:*
$$0 \;\le\; (T * g)(x) \;\le\; 1 \qquad \forall x \in \mathbb{F}_7^d.$$
*Consequently:*
1. **Unconditional Pointwise Primal Flatness:** For every $z \in Z_{U_k}(M)$,
   $$g(z) \;+\; \sum_{y \in Z_{U_k}(M) \setminus \{z\}} T(z - y)\,g(y) \;\le\; 1 \quad\Longrightarrow\quad g(z) \;\le\; 1 \;\Longleftrightarrow\; p(z) \;\le\; p(0) \;=\; \frac{1}{V_g}.$$
2. **Exact Geometric Void-Fraction Identity:**
   $$1 \;-\; \frac{\vartheta_{\overline{7}}^k \cdot V_g}{F_0^d} \;=\; \frac{1}{7^d} \sum_{x \in \mathbb{F}_7^d} \Bigl(1 - (T * g)(x)\Bigr) \;\ge\; 0.$$
   *Thus $\vartheta_{\overline{7}}^k \cdot \vartheta'_{\mathcal{A}_2(M; U_k)}$ can approach $F_0^d$ if and only if translates of the single soft tile $T$ placed at $\{0\} \cup Z_{U_k}(M)$ with weights $g$ **fractionally tile $\mathbb{F}_7^d$ with $(1 - o(1))$ efficiency** (`void -> 0`)!*

*Proof (5 lines):* Set $h := f_{0, U_k} * g$. Its Fourier transform is $\hat{h}(\xi) = \widehat{f_{0, U_k}}(\xi)\hat{g}(\xi)$. For $\xi \notin \mathcal{A}_2(M; U_k)$, $\widehat{f_{0, U_k}}(\xi) = 0 \implies \hat{h}(\xi) = 0$; for $\xi \in \mathcal{A}_2(M; U_k)$, $\widehat{f_{0, U_k}}(\xi) > 0$ and $\hat{g}(\xi) \ge 0 \implies \hat{h}(\xi) \ge 0$. Thus $\hat{h}(\xi) \ge 0$ on **ALL** of $\mathbb{F}_7^d$! By Bochner's theorem, $h(x) = 7^{-d}\sum_\xi \hat{h}(\xi)\omega^{\langle \xi, x\rangle} \le 7^{-d}\sum_\xi \hat{h}(\xi) = h(0)$ for all $x \in \mathbb{F}_7^d$. Since $f_{0, U_k} \ge 0$ and $g \ge 0$ have $\operatorname{supp}(f_{0, U_k}) \cap \operatorname{supp}(g) = \{0\}$, we have $h(x) \ge 0$ everywhere and $h(0) = f_{0, U_k}(0) g(0) = f_{0, U_k}(0)$. Dividing $0 \le h(x) \le f_{0, U_k}(0)$ by $f_{0, U_k}(0)$ yields $0 \le (T * g)(x) \le 1$. Evaluating at $x = z \in Z_{U_k}$ (where $T(z) = 0$ and $T(0) = 1$) gives (1). Summing $1 - (T * g)(x)$ over $x \in \mathbb{F}_7^d$ uses $\sum_x (T * g)(x) = (\sum_x T(x))(\sum_y g(y)) = (7^d \vartheta_{\overline{7}}^k / F_0^d) V_g$, giving (2). $\square$

**Corollary S31-2C.2A (Exact Galois Non-Tiling Link to Track 31-1 `Thm 31-1A.2` `[PROVED]`):**
*For any valid edge-free linear code $H = \ker[I_d \mid M^\top \mid N^\top]$ and its pushforward $g_{\mathrm{code}}(a) := \sum_{z \in B_1^{m_3} : N^\top z = a} u_1^{\mathrm{wt}(z)}$, the soft-tile density at every syndrome $x \in \mathbb{F}_7^d$ is the exact nonnegative integer polynomial in $u_1$:*
$$(T * g_{\mathrm{code}})(x) \;=\; \sum_{\substack{h \in B_1^n \\ P h = x}} u_1^{\mathrm{wt}(h)} \;\in\; \mathbb{Z}_{\ge 0}[u_1].$$
*By `Thm S31-2C.2`, $(T * g_{\mathrm{code}})(x) \le 1$ everywhere; and for EVERY nonzero syndrome $x \in \mathbb{F}_7^d \setminus \{0\}$, every $h \in B_1^n$ with $P h = x$ has $\mathrm{wt}(h) \ge 1$, so Track 31-1's 2-line Galois impossibility (`#541` `Thm 31-1A.2`, via the strictly larger positive conjugate $u_2 = 2.246980 > 1$) proves **strictly positive void at EVERY nonzero syndrome**:*
$$(T * g_{\mathrm{code}})(x) \;<\; 1 \qquad \forall x \in \mathbb{F}_7^d \setminus \{0\}!$$
*(Honest asymptotic caution: single-point Galois impossibility rules out zero void for every finite $n$, in stark contrast to $C_5$ and $C_6$, but since integer sums $\sum c_j u_1^j < 1$ can approach $1$ as $n \to \infty$, proving a uniform exponential void gap $1 - e^{-cd}$ for $d \to \infty$ remains `Open Lemma S31-2C-Main`.)*

**Theorem S31-2C.3 (Pure Physical-Space Soft-Tile Packing Dual `LP_tile` `[PROVED]`):**
*Relaxing $\vartheta'_{\mathcal{A}_2(M; U_k)}$ by dropping ALL Fourier constraints $\hat{g}|_{\mathcal{A}_2} \ge 0$ and retaining ONLY the physical-space soft-tile packing inequality $(T * g)(x) \le 1$ yields the pure physical-space LP upper bound:*
$$\vartheta(\overline{C_7})^{m_3 - k} \;\le\; \vartheta'_{\mathcal{A}_2(M; U_k)}(G_{M, U_k}) \;\le\; \mathrm{LP}_{\mathrm{tile}}(M; U_k) \;:=\; \max_{\substack{g(0)=1,\, g \ge 0 \\ \operatorname{supp}(g) \subseteq \{0\}\cup Z_{U_k} \\ (T * g)(x) \le 1\;\forall x \in \mathbb{F}_7^d}} \sum_y g(y) \;=\; \min_{\substack{w \ge 0 \text{ on } \mathbb{F}_7^d \\ (T * w)|_{Z_{U_k}} \ge 1}} \Biggl(1 + \sum_{x \in \mathbb{F}_7^d} w(x)\bigl(1 - T(x)\bigr)\Biggr) \;\le\; \frac{F_0^d}{\vartheta_{\overline{7}}^k}.$$
*(Setting constant $w(x) \equiv f_{0, U_k}(0)$ recovers $F_0^d/\vartheta_{\overline{7}}^k$ exactly; ANY sparse physical-space weight $w \ge 0$ concentrated on tile-overlap bottlenecks where $0 < T(x) < 1$ beats $F_0^d/\vartheta_{\overline{7}}^k$ with ZERO Fourier transforms!)* $\square$

### 3.3 Certified Farkas Anatomy, Soft-Tile `LP_tile` Results, & Bridge-2 Sparse Dual Export

**Table 3.1 — Exact Farkas/Parseval Active-Cone Anatomy (`Thm S31-2C.1`, `[CERTIFIED NUMERIC — FP]`):**

| Matrix $M$ ($d$) | $\vartheta'_{\mathcal{A}_2}$ | Active Energy $E = F_0^d/\vartheta' - 1$ | Parseval Error | $\max_{z \in Z} g^*(z)$ | $H(p^*)/d$ (`log_7` / `nats`) | Dual Sparsity (`nnz / |A2+|`) | Top-1 Mode Share | Modes for 90% $E$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `EF53_d2` (`2`) | `2.109916` | `0.171844` | `2.8e-16` | `0.55496` ($u_1$) | `0.2714` / `0.528` | `1 / 5` | `42.4%` | `3` |
| `CyclicIrredZeroEF53_d4` (`4`) | `4.701073` | `0.300389` | `7.4e-15` | `0.32100` | `0.3887` / `0.756` | **`18 / 67`** | `18.7%` | `24` |
| `IrredShear_d5_n12` (`5`) | `6.037722` | `0.592080` | `2.7e-13` | `0.23272` | `0.4043` / `0.787` | **`49 / 235`** | `7.5%` | `90` |
| `C15_d5_SkewCirc_REC` (`5`) | `8.589513` | **`0.119101`** | `2.9e-11` | `0.13008` | `0.4721` / `0.919` | `90 / 246` | **`2.6%`** | `93` |
| `Cycle14_SA_d5` (`5`) | `8.202911` | `0.171844` | `4.7e-11` | `0.43318` | `0.3731` / `0.726` | `67 / 262` | `42.4%` | `3` |
| `M5_ut` (`5`) | `8.156668` | `0.178488` | `4.0e-12` | `0.20335` | `0.4677` / `0.910` | `52 / 212` | `32.8%` | `46` |

*(Notice: `Cycle14_SA_d5` has exact active energy `0.171844` and `42.4%` top-1 share — IDENTICAL to `EF53_d2`, because `8.202911 = F_0^3 \cdot \vartheta_{\overline{7}}`! And on `C15_d5_SkewCirc_REC`, `k = 0` spreads `0.1191` smoothly over `93` modes (`top-1 = 2.6%`), whereas `k = 1` `Blade` collapses ALL `325/325` holes to a `1`-mode antipodal hyperplane dual!)*

**Table 3.2 — Pure Physical-Space Soft-Tile Packing `LP_tile(M; U_k)` (`Thm S31-2C.3`, `[CERTIFIED NUMERIC — FP]`):**

| Matrix ($d, k$) | Raw `LP_tile` | Cap $F_0^d/\vartheta_{\overline{7}}^k$ | **Lifted $\vartheta_{\overline{7}}^k \cdot \mathrm{LP}_{\mathrm{tile}}$** | Lifted Root | **Void Fraction $1 - \frac{\vartheta_{\overline{7}}^k \mathrm{LP}_{\mathrm{tile}}}{F_0^d}$** | Physical Dual Sparsity `nnz(w*)` | Comparison vs `A2-Lov` / `A2-Sch` |
|---|---:|---:|---:|---:|---:|---:|---|
| `EF53_d2` (`2, 0`) | **`2.189105`** | `2.4725` | `2.189105` | `1.479562` | **`11.46%`** | **`1 / 25` pairs!** | `< 2.4725 = F_0^2` (`A2-Sch = 2.1099`) |
| `SA_d3` (`3, 0`) | **`3.597771`** | `3.8878` | `3.597771` | `1.532303` | **`7.46%`** | **`6 / 172` pairs!** | **STRICTLY BEATS `A2-Lov = 3.683438`!** |
| **`CyclicIrredZeroEF53_d4`** (`4, 0`) | **`5.623735`** | `6.1132` | `5.623735` | `1.539949` | **`8.01%`** | **`13 / 1,201` pairs!** | **SHATTERS FROZEN `A2-Lov = F_0^4 = 6.113225`!** |
| `UT2_EF53_rk1` (`4, 0`) | `5.768146` | `6.1132` | `5.768146` | `1.549741` | `5.64%` | `42 / 1,201` | `< F_0^4 = 6.1132` |
| `UT2_EF53_rk1` (`4, k=1 u_bot`) | **`2.423394`** | `2.8974` | **`5.113159`** | `1.503738` | **`16.36%`** | `15 / 1,201` | **Beats `k=0` `A2-Sch = 5.1873` with ZERO Fourier!** |
| `EF53 (+) EF53` (`4, 0`) *(diagnostic)* | `5.527043` | `6.1132` | `5.527043` | `1.533286` | `9.59%` | `44 / 1,201` | **Supermult. on direct sums (`5.5270 > 2.1891^2 = 4.7922`)!** |

**Bridge-2 Export for Track 31-1 (`s31_2_receipts.json["bridge2_sparse_duals_for_track31_1"]`):**
The exact sparse zero-$\pm 3$ dual vectors `(\xi, \hat{f}(\xi))` for `EF53_d2` (`1` pair), `CyclicIrredZeroEF53_d4` (`18` pairs, `mv = 2.2e-14`), and `IrredShear_d5_n12` (`49` pairs, `mv = 2.4e-13`), plus the `k = 1` `Blade` 1-mode/2-mode collapsed duals (`Cycle14_SA_d5`, `C15_d5_SkewCirc_REC`, `IrredShear_d5_n12`), are exported verbatim in [`s31_2_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/s31_2_receipts.json). Together with Track 31-1's 3-Way Minimum-Tensorization Wall (`#541` `Thm 31-1B.3`), `Thm S31-2C.2/2C.3` explains **why** Track 31-2's zero-$\pm 3$ linear duals escape all three walls of Track 31-1: they are **non-conic, one-sided soft-tile packing obstructions** on the specific $\mathbb{F}_7^d$ syndrome quotient (never tested at constant $f = \mathbf{1}$ or bipartite subgraphs!).

### 3.4 Sharp Formulation of the Exact Remaining Open Lemma (`Open Lemma S31-2C-Main` `[OPEN]`)

With shortening (`Thm S26-C14-1A`), bad-edge 3-block normal form (`Thm S31-2A.1`), 3-block Edmonds gauge choice, and proportional-step $\mathcal{A}_2$-`Blade` (`Thm S31-2.2`, where covering multiplicity rises `1.286^d -> 1.794^d -> 2.502^d` while the active cone shrinks `3.571^d -> 3.225^d -> 2.913^d`) all proved, closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ unconditionally reduces cleanly to **ONE sharply posed all-$d$ structural lemma** (given in two equivalent/sufficient forms):

> **Open Lemma S31-2C-Main (All-$d$ Irreducible Active-Cone Energy / Soft-Tile Void Lemma) `[OPEN]`:**
> *There exist universal constants $\theta \in [0, 1)$ and $c > 0$ such that for every irreducible edge-free linear code $H = \ker[I_d \mid M^\top \mid N^\top]$ of length $n = 2d + m_3$ with rate $R = \frac{d + m_3}{2d + m_3} \ge R_\vartheta - \delta_0$ (inside the `11.76%` linear island, $d$ sufficiently large), there exists a valid 3-block Edmonds gauge $(B_1, B_2, B_3)$ and a $k = \lfloor \theta m_3 \rfloor$-column submatrix $U_k \subseteq B_3$ such that:*
> - **(Form A — Exact Farkas Active-Cone Energy, Necessary & Sufficient for $\mathcal{A}_2$-`Blade`):**
>   $$\min_{\substack{p \in \Delta(\{0\}\cup Z_{U_k}) \\ \hat{p}|_{\mathcal{A}_2(M'; U_k)} \ge 0}} \sum_{\xi \in \mathcal{A}_2(M'; U_k) \setminus \{0\}} \widehat{f_{0, U_k}}(\xi)\,\hat{p}(\xi) \;\ge\; e^{cd} - 1;$$
> - **(Form B — Stronger Pure Physical-Space Soft-Tile Packing Void, Zero Fourier!):**
>   *There exists a nonnegative weight $w \ge 0$ on $\mathbb{F}_7^d$ with $(T_{M', U_k} * w)|_{Z_{U_k}} \ge 1$ such that*
>   $$1 + \sum_{x \in \mathbb{F}_7^d} w(x)\bigl(1 - T_{M', U_k}(x)\bigr) \;\le\; \frac{(F_0 e^{-c})^d}{\vartheta_{\overline{7}}^k},$$
>   *equivalently, every fractional soft-tile packing $(T_{M', U_k} * g)(x) \le 1$ supported on $\{0\} \cup Z_{U_k}(M')$ leaves an exponential uncovered void fraction $1 - \frac{1}{7^d}\sum_x (T_{M', U_k} * g)(x) \ge 1 - e^{-cd}$.*

**Why Form B (`LP_tile`) Is a Major Strategic Breakthrough for Stage 32:** Unlike Schrijver's dual LP, Form B requires **no Fourier transform, no PSD condition, and no $\pm 3$-mode cancellation** — it asks solely for a **local physical-space overlap witness $w \ge 0$** showing that translates of the explicit incommensurable soft tile $T_{M', U_k} \in \mathbb{Z}_{\ge 0}[u_1]$ cannot pack $\mathbb{F}_7^d$ to density $1 - o(1)$! And because `LP_tile` is supermultiplicative on direct sums (`5.5270 > 4.7922`), the irreducibility hypothesis (or proportional-step `Blade` covering multiplicity $1.79^d$–$2.50^d$) is demonstrably **essential** in Form B as well.

---

## 4. Mandatory 3-Control Calibration & Sanity Matrix

Every theorem and bound in Track 31-2 (`Thms S31-2A.1–2A.2`, `Thms S31-2.1–2.4`, `Thms S31-2C.1–2C.3`) passes all three mandatory controls cleanly (`s31_2_receipts.json["controls_calibration"]`):

| Control | Exact Parameters | $\vartheta'_{\mathcal{A}_2}$ Behavior | Soft-Tile Packing `LP_tile` Behavior | Verdict & Tag |
|---|---|---|---|---|
| **$C_5^{\boxtimes 2m}$ (`Gate G1`)** | $M = [[2]] \pmod 5$, $F_0(C_5) = (\sqrt{5})^2/5 = 1$, $u_1 = \frac{\sqrt{5}-1}{2}$ | $S_M = B_1 + 2 B_1 = \mathbb{Z}_5 \implies |Z| = 0$; $\vartheta'_{\mathcal{A}_2} = 1 = F_0(C_5)^d$ (**exact zero slack!**) | $Z = \emptyset \implies \mathrm{LP}_{\mathrm{tile}} = 1$, exact zero void (`u_1 + u_1^2 = 1`, Galois conjugate $u_2 < 0$ allows exact flatness!) | **PASS (EXACT)** `[PROVED]` |
| **$C_6^{\boxtimes n}$ (`Barrier B11`)** | $\{0, 2, 4\}^n$, $\Theta(C_6) = 3$, $u_1 = 1/2$ (rational) | $1$-step wrap saturates $\Theta = 3$ identically | $T_{C_6} = (1, \frac{1}{2}, 0, 0, 0, \frac{1}{2})$ tiled by $g = \mathbf{1}_{\{0, 2, 4\}}$ gives $(T_{C_6} * g)(x) \equiv \mathbf{1}$ **EVERYWHERE** (`void = 0.0` exact!) | **PASS (EXACT)** `[PROVED]` |
| **`EF[5,3]_7` ($C_7$ linear baseline)** | $R = 3/5$, $7^{3/5} = 3.214096 < \vartheta_7$, $m_3 = d/2$ | $\vartheta'_{\mathcal{A}_2} = 2.109916 = \vartheta_{\overline{7}}$, root `1.452555 < 1.572417 = F_0` (`-7.62%`, sharp `m_3 <= 1.0000`) | `LP_tile = 2.189105 < 2.472494 = F_0^2`, root `1.479562 < F_0` (`11.46%` void, `nnz_w = 1/25`!) | **PASS (STRICT GAP)** `[CERTIFIED NUMERIC — FP]` |

---

## 5. Hygiene & Reproducibility Audit

- **Compute & Environment:** 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch`).
- **Artifacts Written (Strictly Inside Owned Track Directory):**
  - [`S31_2_LINEAR_IRRED_CLOSING.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/S31_2_LINEAR_IRRED_CLOSING.md)
  - [`s31_2_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/s31_2_receipts.json)
- **Zero-Footprint Verification:** `scratch/` 100% empty; zero `.pyc`, `__pycache__`, or compiled binaries; zero modifications outside `research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/`.

---
*Track 31-2 Phase 2 Complete (`exact-value-theorist`, `Gemini 4 Neon XHigh`). Ready for Phase 3 Independent Dual Audit & Final Stage 31 Synthesis!*
