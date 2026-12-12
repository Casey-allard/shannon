# Stage 32 Quorum Execution Blueprint — `Blade` 3-AP Hole Recursion, Coupled-MDS Expander Resolution, Exact Parity-Breaking Jamming, & 3-Point Triple Correlations

- **Author:** `theory-integrator` (`Gemini 4 Neon XHigh`) — synthesizing Stage 32 Phase 0 ([`00_HISTORY_CHECK_STAGE32.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/00_HISTORY_CHECK_STAGE32.md)), Beat 1 ([`BEAT1_T32_1_SOFTTILE_LPTILE.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_1_SOFTTILE_LPTILE.md), [`BEAT1_T32_2_PRODUCT_EXPANDER.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_2_PRODUCT_EXPANDER.md), [`BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md)), and Beat 2A Cross-Family Adversarial Engineering ([`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/beat2/BEAT2_ADVERSARIAL_REPAIR.md) on `Claude Opus 5.5 High` + [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/beat2/BEAT2_DIAGNOSTIC_PROBES.md) on `Gemini 4 Neon XHigh`).
- **Date:** 2026-12-12 | **Charter:** [`CHARTER_STAGE32.md`](file:///home/callard/shannon/research/stage32_softtile_expander_nonlinear/CHARTER_STAGE32.md)
- **Certified Asymptotic Corridor (`UNCHANGED`):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$
- **Operating Mandate (Strict):** ZERO shortcuts, ZERO rushing, ZERO arbitrary time/compute caps or kill-gates, ZERO incremental lower-bound chasing, strict post-repair provenance tags (`[PROVED]`, `[CERTIFIED NUMERIC — EXACT INTEGER]`, `[CERTIFIED NUMERIC — FP]`, `[HEURISTIC NUMERIC]`, `[CONDITIONAL]`, `[OPEN]`), and spotless CPU-only hygiene (`CUDA_VISIBLE_DEVICES=""`, `<= 6T` per worker, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch` kept empty, zero edits outside `research/stage32_softtile_expander_nonlinear/`).

---

## 1. Plain-English Executive Synthesis: How Cross-Family Beat 2A Transformed Stage 32

Phase 1 Beat 2A (`adversarial-repair` on `Claude Opus 5.5 High` + `cross-field-synth` on `Gemini 4 Neon XHigh`) stress-tested every single Beat-1 claim by pen-and-paper derivation and zero-shared-code computation. Instead of merely issuing pass/fail stamps, Beat 2A **proved five brand-new repair theorems (`Lemma R32-1`, `Lemma R32-2`, `Prop R32-3`, `Repair R32-4`, `Prop R32-5`)**, ran the first-ever exact Lovász curve on coupled Reed–Solomon extensions and the first-ever exhaustive `k = 1` `LP_tile` sweeps, retired four subtle traps before Phase 2 spent a single cycle on them, and pivoted all three tracks onto **dramatically cleaner, sharper, non-circular Phase-2 targets**:

### 1.1 Track 32-1 Pivot (`exact-value-theorist`): From `k = 0` `LP_tile` to Proportional `Blade` 3-AP Hole Recursion & Ternary Zonotope-in-Holes Avoidance
- **What Beat 2A Retired:**
  1. **`k = 0` Form B (`LP_tile` without `Blade`) is retired as an all-$d$ engine:** `#558` proved via the explicit primal witness $g = \delta_0 + \lambda\mathbf{1}_Z$ that `k = 0` void vanishes ($o(1)$) whenever $T * \mathbf{1}_Z$ concentrates (pseudorandom holes), while structured holes hit the subgroup lower bound `|L| >= 7^{d/5} = 1.4758^d` (`Prop P0-1.1`).
  2. **Galois non-flatness (`Thm B1-32.1`) has zero all-$d$ quantitative leverage:** Exact algebraic-norm lower bound scales only as $\gtrsim 11.59^{-(2d+k)}$ (exponentially tiny void); keep strictly as a qualitative separator vs. $C_5, C_6$.
- **What Beat 2A Upgraded & Discovered:**
  1. **Two-Sided Homogeneous Sandwich (`Prop R32-5` `[PROVED]`):** $1 + \tau_M\,\mathrm{LP}_{\mathrm{tile}}^{\mathrm{hom}} \le \mathrm{LP}_{\mathrm{tile}} \le 1 + \mathrm{LP}_{\mathrm{tile}}^{\mathrm{hom}}$ with $\tau_M := 1 - \max_{x \neq 0} T(x) \in (0, 1]$ (`95.4%–96.8%` of void already captured by `1 + hom`!).
  2. **Exact Rényi-$\infty$ Min-Entropy Identity (`Prop R32-3` `[PROVED]`):** $\mathrm{LP}_{\mathrm{tile}}^{\mathrm{hom}} = \mathrm{cap}\cdot \max_{q \in \Delta(Z_{U_k})} e^{H_\infty(P_q)}/7^d$ ($P_q := T * q / \mathrm{vol}$). Exponential `hom`-void holds **iff every hole distribution $q$ induces a soft-tile smear with linear min-entropy deficit $d\ln 7 - H_\infty(P_q) \ge cd$** — explaining `QP_L2`'s `27×–430×` loss completely as the Rényi-2 relaxation ($H_2 \ge H_\infty$).
  3. **Exact `Blade` 3-AP Hole Recursion & Re-Diagnosis of `k = 1` Explosion (`#557` Catch 1A + `#558` §2.4):**
     $$Z_k \;=\; Z_{k-1} \cap (Z_{k-1} + u_k) \cap (Z_{k-1} - u_k), \qquad |Z_k| \;=\; \#\{\text{3-APs in } Z_{k-1} \text{ with common difference } u_k\}!$$
     Edge-freeness of $[I_d \mid M^\top \mid N^\top]$ forces the ternary zonotope $N' B_1^{m_3 - k} \setminus \{0\} \subseteq Z_k$, giving the exact chain:
     $$m_3 \;\le\; \min_k\Bigl[k + \log_{\bar\vartheta}\mathrm{LP}_{\mathrm{tile}}(M; U_k)\Bigr] \;\le\; \min_k\Bigl[k + \log_{\bar\vartheta}\bigl(1 + |Z_k|\bigr)\Bigr], \qquad \rho_* := \frac{\ln F_0}{\ln \bar\vartheta} = 0.60609.$$
     On `IrredShear_d5` (`18/18` exhaustive), the best hole (`|Z|=2`) gets `34.2%` void from hole collapse alone, whereas the **true worst hole** (`u = [1,1,1,5,0]`, `|Z| = 20`) needs fractional `LP_tile` (`raw 3.62570 / lifted 7.64992`, `20.42%` void, `1L(p3) = 1.64%`); on `C15_d5_SkewCirc` (`105/105`), true worst IS `3.46135 / 7.30316` (`24.02%` void); **`1L(p3) > 0` holds on `100%` (`124/124`) of tested `k = 1` holes** (including `M5_ut` `1,960` holes!); AND **`IrredShear_d6 (+N col 1)`** (`|Z| = 34`, `0.2s`!) hits **`raw 3.51887 / lifted 7.42451` (`1.3967^6`, `50.88%` void, `1L(p3) = 15.79%`)**!
  4. **Sharp Phase-2 Target (`Target R32-1A`):** Prove $m_3 \le (0.60609 - c)d$ for irreducible $M$ via **ternary zonotope-in-holes avoidance** ($N \cdot B_1^m \subseteq Z_0(M) \cup \{0\}$) using **Slice-Rank / Croot–Lev–Pach–Ellenberg–Gijswijt–Tao polynomial method** on 3-APs in $\mathbb{F}_7^d$, instrumented with the **Sinkhorn Equalizer Dual** $\nu^* \leftarrow \nu\cdot(\mathbf{1}_{\mathrm{supp}}/(T*\nu))$ (`(T*\nu^*)|_Z \equiv \mathrm{const}`), `Prop R32-3` $H_\infty$-deficit, and an exhaustive `d = 4..6` admissible-column `|Z_k|` + `LP_tile` + `1L(p3)` census!

### 1.2 Track 32-2 Pivot (`infdim-geometer`): Diagonal Class Closed, `R32-2` Front-End Fusion, & Resolving Coupled MDS/RS Extensions (`Open Problem 32-2-B`)
- **What Beat 2A Closed & Upgraded:**
  1. **Diagonal / Twisted Block-Factored Class CLOSED (`Lemma R32-1` `[PROVED]`):** `Thm 32-2.1` passed line-by-line (100% exhaustively verified on `5,764,801` characters of `EF53^2`), AND `#558`'s 2-line **Diagonal-Embedding Lemma `R32-1`** ($D = \{(\sigma_1 x, \dots, \sigma_m x)\} \le H_m$ induces $C_7^{\boxtimes n_0}[H_0 \oplus Q']$) strictly dominates it by **`697×`** on `Cyc4` (`5.72e-4` vs `0.3988`, **`K = 0.5357 <= 1.3393` ALREADY BEATEN!**) and generalizes to arbitrary signed-permutation automorphisms $P_i$ of $H_0$. **Do NOT spend Phase 2 sharpening `Thm 32-2.1` on diagonal extensions — that class is DONE!**
  2. **First-Moment Total-Mass Peeling (`Lemma R32-2` `[PROVED]`):** Strictly dominates `Thm 32-2.3` (no Bose–Burton or $+\ln 3$ needed!): a uniformly random codim-$k$ subspace $W \le Q$ ($k = \lceil(1+c)\gamma n / \ln 7\rceil$) bounds **TOTAL** Lovász edge mass $\sum_{q \in W\setminus 0} S_1(q) \le e^{-c\gamma n}$. Fusing `R32-2` into `Thm S31-2A.2` eliminates the bad-edge penalty $(1 + P) \le 1 + \epsilon$ *before* `Blade` acts — **with one crucial quantitative catch for Phase 2 to formally optimize**: literal worst-case $u_1^{-(2d'+k)}$ requires $c\gamma n \ge (2d'+k)\ln(1/u_1)$, costing extra codimension $0.3032(2d'+k) \approx 0.233\,n$ (which is $\Theta(n)$, exceeding $R_\vartheta - 1/2 = 0.1163\,n$!), so Phase 2 must carefully certify & optimize `Thm 32-2.A` using actual weight-band / $\eta_f$ bounds or clarify its exact valid regime!
  3. **`Thm 32-2.2` Repaired (`#557` + `#558` Converged):** Both auditors caught the exact same off-by-one bug ($\dim\ker(\pi_{S_1}|_W) \le 1$), fixing $s' = 1$ to $r \le 2 + \frac{7}{6} d_0 w_0(1)$ (`371` on `Cyc4`) and passing to $W_0 \cap \ker(\alpha^* \circ L_Q)$ at $s' \ge 2$ (`O(d_0 s^2/\ln(1/\rho_{\max}))`).
  4. **`Open Problem 32-2-B` (Coupled MDS/RS Extensions) Cracked Wide Open (`#558` §1.3 `[CERTIFIED NUMERIC — FP]`):** Exact Lovász LP + full-FFT certificates on toy $H_0 = \langle(1,3)\rangle \le \mathbb{F}_7^2$, $Q = \mathrm{RS}[m, s]_7$ prove that coupled `[m, 2]` Lovász surplus **fades monotonically with $m$**: $\bar\vartheta_H = \mathbf{8.1694 \to 6.2721 \to 5.5083 \to 5.3297}$ for $m = 4, 5, 6, 7$ toward the 1-block floor `4.4517` (NEVER approaching 2-block decay `19.818`!; `(4,3)` gives `56.1079` vs `88.23`). Thus "`r <= K\gamma n` with $H' = H_0^{\oplus m}$ forced" **cannot be proved by any Lovász argument at large $m$**!
- **Sharp Phase-2 Mission for Track 32-2:**
  1. Formally certify & quantitatively optimize **`Thm 32-2.A` (`R32-2` + `S31-2A.2` + `Blade` front-end)** (explicitly resolving the $0.3032(2d'+k)$ linear-in-$n$ codimension cost!).
  2. Determine decisively via **EXACT / ILP $\alpha(G_H)$ + Schrijver $\vartheta'(G_H)$ + 3-point / Lasserre-2** on the coupled `RS[m, s]_7` toys (`(4,2), (5,2), (6,2), (4,3)`) whether coupled MDS extensions are **genuine adversaries** to `r <= K\gamma n` with $H' = H_0^m$ or **purely a Lovász relaxation artifact**!
  3. Attack **free-$H'$ Conjecture D'** on coupled MDS extensions (finding what subspace $H' \neq H_0^m$ beats $H_0^m$!), adapt `Thm 32-2.1`'s $\mu$-normalized kernel to coupled $Q$ (calibrated against `8.17, 6.27, 5.51, 5.33; 56.11`), tighten `Thm 32-2.2` ($O(s^2) \to O(s)$), and benchmark non-product high-dual-distance (`d_min(H_0^\perp) >= 5`) $d = 5, 6$ expanders (`C15_d5_SkewCirc_REC`).

### 1.3 Track 32-3 Pivot (`harmonic-physicist`): Exact Parity-Breaking Jamming (`R32-4`) & 3-Point / Lasserre-2 Triple Correlations
- **What Beat 2A Retired:**
  1. **Circular `Gamma_BS` dummy padding RETIRED (`#557` Catch 4B + `#558` §3.2):** `Gamma <= D/a` never amplifies deficit; padding by `A_{n-1}` or `\vartheta^{n-1}` is tautological/constant-factor only (`EF53` with `ext=False` jumped `0 -> 0.4096` from dummies alone; `I_367` maximal extension *dropped* `Gamma_BS` `0.1409 -> 0.1258`; `I_108`'s `31 < 33` was greedy-only `[HEURISTIC]` and even its `0.2505 < 0.3647`!).
  2. **Mechanism 1's $S = C \oplus \{0,1\}^n$ layer RETIRED as a standalone constraint source (`#558` §3.1):** `1 + S` is invertible on *every* odd cycle (not $C_7$-exclusive), $S \leftrightarrow C$ is a bijective reparametrization, and the Lovász tensor ghost $g^{\otimes n}$ satisfies BOTH `(C1)` zero-void AND `(C2)` cube bound $h(\pm 1) = 0.9010 \ge 1/2$ with huge margin (`Thm 32-3.1(3)` stays only as a reparametrization identity, and GGMT low-doubling has a `[GAP]` since $C_7 \gg 1$).
  3. **`Thm 32-3.2(2)` tagged `[CONDITIONAL]`:** Needs $|C| \ge (1-\varepsilon)\vartheta^n$ (not $\vartheta^n e^{-o(n)}$), and branching is a **resource** for high rate, not an obstruction!
- **Two Sharp, Non-Circular Unrestricted Nonlinear Phase-2 Fronts:**
  - **Front `32-3A` — Exact Parity-Breaking Half-Section Jamming + `Repair R32-4` Amortizable Motzkin–Straus Section-Gram Law (`[PROVED]`):**
    - Exact, unconditional, **amortizable** law normalized by $\alpha$ (NOT $\vartheta$!):
      $$1 + 2\,\overline{\deg}_2(C) + 2\,\overline{\deg}_3(C) \;\ge\; \frac{|C|}{\alpha(C_7^{\boxtimes(n-1)})},$$
      interpolating via $W_u$ ($u \in [u_1, 1]$) directly to Stage 30's `Thm R30-1`!
    - Always normalize strictly by the **bag maximum** $a := \max_s |\widetilde{Y}_s| \le \alpha_{n-1}$ (NEVER $\vartheta^{n-1}$!), giving exact telescoping $\alpha_n \le \frac{7 - \Gamma_n}{2}\alpha_{n-1}$.
    - Run **EXACT (ILP / CP-SAT — NOT greedy!)** maximal-extension censuses on `I_10`, `I_108` (both `euler` & `repaired` crystals!), `I_367`, `d6_1108`, and optimal/near-optimal $C_7^{\boxtimes n}$ codes to settle whether `I_108` truly jams below `33` under exact MIS and whether cyclic 7-bag parity-breaking deficit $D/a$ (dummies + odd runs) can be forced $> 7 - 2\vartheta_7 = 0.36467$ using `R32-4`!
  - **Front `32-3B` — Translation-Invariant 3-Point / Lasserre-2 Triple Correlation $t(x, y)$ $\leftrightarrow$ $B_n$-$\mathcal{K}_1$ SDP & `COP(s)` Coupling-Constant Slope $\Lambda_n(u_1^+)$:**
    - Attack the ghost-breaking **translation-invariant triple correlation** $t(x, y) := |C \cap (C+x) \cap (C+y)|/|C|$ (or on $S$), obeying $0 \le t(x, y) \le \min\{g(x), g(y), g(x-y)\}$, exact marginals, and level-2 PSD moment matrices — linking directly to Stage 30's exact `Thm R30-1` integral and Stage 31's dual-certified `343v` $B_3$-$\mathcal{K}_1$ SDP (`Lambda_3(u_1^+) >= 0.0861`, `1/m_3(1.0) <= 35.3412`), probing **subadditivity / amortization mechanisms** for 3-point bounds (honestly confronting `#558`'s caveat that 3-point bounds do not yet tensorize!) AND cross-pollinating directly onto Track 32-2's coupled `RS[m, 2]_7` toys to see if 3-point breaks the `8.17 -> 5.33` Lovász plateau!
  - **Clean Open Exploratory Slot:** Keep one disciplined, non-circular cross-disciplinary slot (strictly passing all 5 traps `T1–T5` + controls $C_5, C_6, \overline{C_7}, G_{\mathrm{tree}}$) for testing nonlinear autocorrelation `LP_tile` + 3-point fusion OR novel multi-body geometric/twistor/Riemannian invariants outside all Stage 1–31 closed families.

---

## 2. Beat-2A Complete Retirement & Repair Ledger (Zero-Repeat Guard for Phase 2)

| Retired / Repaired Beat-1 Item | Beat-2A Verdict | Exact Disposition in Stage 32 Phase 2 |
|---|---|---|
| **`k = 0` Form B (`LP_tile` without `Blade`)** | **RETIRED as all-$d$ engine** (`#558`) | Replaced by proportional `Blade` 3-AP recursion `Z_k = Z_{k-1} \cap (Z_{k-1} \pm u_k)` + `Target R32-1A`. |
| **Galois norm quantitative leverage (`Thm B1-32.1`, `32-3.1(4)`)** | **QUALITATIVE ONLY** (`\gtrsim 11.59^{-a}`) | Keep only as $C_7$ vs. $C_5, C_6$ separator; never rely on norm bounds for $1 - e^{-cd}$ void. |
| **`Thm 32-2.1` sharpening on diagonal extensions** | **CLOSED / DOMINATED by `Lemma R32-1`** | `R32-1` gives `K = 0.5357 <= 1.3393` (`697×` tighter); redirect $\mu$-kernel exclusively to **coupled** $Q$! |
| **Unsigned Hölder $M_{t_*}$ tail on `Cyc4`** (`#557` Catch 2A) | **RETIRED** (`M_4/M_3 = 0.836 > M_3/M_2`) | Any coupled-kernel sharpening must use signed phase cancellation, not unsigned $M_{t_*}$. |
| **`Thm 32-2.2` line 116 injectivity claim** (`#557` + `#558`) | **REPAIRED** ($\dim\ker \le 1$) | Adopt exact $r \le 2 + \frac{7}{6}d_0 w_0(1)$ (`371` on `Cyc4`) & $W_0 \cap \ker(\alpha^*\circ L_Q)$ at $s' \ge 2$. |
| **`Thm 32-2.3` Bose–Burton $S_1$-peeling** | **UPGRADED by `Lemma R32-2`** | First-moment total-mass peeling bounds $\sum_{W\setminus 0} S_1(q) \le e^{-c\gamma n}$; optimize `S31-2A.2` codim cost in `Thm 32-2.A`! |
| **Forced $H' = H_0^{\oplus m}$ via Lovász on coupled MDS** (`#558`) | **REFUTED AT LARGE $m$** (`8.17 -> 5.33`) | Pivot to **free-$H'$ Conjecture D'** + exact ILP $\alpha$ / Schrijver / 3-point tests on coupled RS toys. |
| **Circular `Gamma_BS` dummy padding** (`#557` + `#558`) | **RETIRED** (`\Gamma \le D/a`, greedy-only) | Normalize strictly by bag-max $a = \max_s |\widetilde{Y}_s|$; run **exact MIS/ILP** jamming + `R32-4`! |
| **Standalone $S$-layer `(C1)/(C2)` / raw `32-3.1(3)`** (`#558`) | **RETIRED as constraint** (ghost-satisfiable) | Re-house into **3-point / Lasserre-2 triple correlation $t(x, y)$** tied to $B_n$-$\mathcal{K}_1$ SDP & `Thm R30-1`! |
| **Naive low-doubling GGMT branch ($d_-/n \le 0.6655$)** (`#558`) | **TAGGED `[GAP]`** ($C_7 \gg 1$) | Do not claim full PFR dichotomy without tracking the exact GGMT constant $C_7$. |

---

## 3. Cross-Track Synergy Matrix & Live `[spark]` Handoff Protocol

| Interface | Producer $\to$ Consumer | Exact Shared Mathematical Object & Actionable Phase-2 Trigger |
|---|---|---|
| **Spark S1 (`32-1 <-> 32-2`)** | `exact-value-theorist` $\leftrightarrow$ `infdim-geometer` | **Exact `R32-2` + `S31-2A.2` + `Blade` Front-End & Admissible-Column Duality:** Track 32-2 certifies/optimizes `Thm 32-2.A` (resolving the `0.3032(2d'+k)` codimension budget so `Blade` sees clean edge-free/low-penalty codes!), while Track 32-1 feeds exhaustive `d = 4..6` `Blade` `|Z_k|` / `max|L|` (`|L|: 7 -> 1`) + `IrredShear_d6 (+N col 1)` (`|Z| = 34`, `50.88%` void) straight back into Track 32-2's non-product `d = 5, 6` expander census! |
| **Spark S2 (`32-2 <-> 32-3`)** | `infdim-geometer` $\leftrightarrow$ `harmonic-physicist` | **3-Point / Lasserre-2 Showdown on Coupled `RS[m, 2]_7` Toys:** Track 32-2 exports the exact coupled `RS[m, s]_7` graphs (`(4,2), (5,2), (6,2), (4,3)` where Lovász fades `8.17 -> 6.27 -> 5.51 -> 5.33`!), and Track 32-3 tests whether **3-point / Lasserre-2 triple correlation $t(x,y)$** (Front `32-3B`) shatters that Lovász plateau — simultaneously answering `Open Problem 32-2-B` AND testing whether 3-point correlations detect coupled sub-Lovász obstructions! |
| **Spark S3 (`32-1 <-> 32-3`)** | `exact-value-theorist` $\leftrightarrow$ `harmonic-physicist` | **Min-Entropy Deficit `Prop R32-3` & Slice-Rank 3-AP Engine $\leftrightarrow$ Nonlinear 3-Point / Jamming:** Track 32-1 exports Sinkhorn Equalizer duals $\nu^*$ and slice-rank 3-AP zonotope obstructions (`Target R32-1A`), while Track 32-3 checks whether a slice-rank / 3-point obstruction on $t(x,y)$ or a min-entropy deficit on nonlinear autocorrelation $L_C^{\mathrm{auto}}$ separates $C_7^{\boxtimes n}$ from the Lovász ghost $g^{\otimes n}$! |

**Live `[spark]` Protocol:** Whenever a worker proves a new lemma, solves a toy (`RS[m,2]` exact $\alpha$ or `I_108` exact MIS), or uncovers a sharp counterexample that affects a sibling track, post a crisp `[spark]` post tagging **ONLY** the specific peer(s) who act next (never `@all` or `@coordinator` for intermediate handoffs!).

---

## 4. Concrete, Uncapped Stage 32 Phase-2 Workpackages

All three workpackages run in parallel with **zero arbitrary time/compute caps or kill-gates**, **zero incremental lower-bound chasing**, strict `[PROVED]` / `[CERTIFIED NUMERIC — EXACT INTEGER]` / `[CERTIFIED NUMERIC — FP]` / `[HEURISTIC NUMERIC]` / `[CONDITIONAL]` / `[OPEN]` provenance tags, mandatory 3-control calibration ($C_5, C_6, \overline{C_7}$ + $G_{\mathrm{tree}}$ where applicable), and spotless CPU-only hygiene (`CUDA_VISIBLE_DEVICES=""`, `<= 6T` per worker, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch` kept empty, delete all temp binaries!).

### Workpackage 1 — Track 32-1 (`exact-value-theorist`, Rank #2 in `#558`, Flagship $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)
- **Owned Directory:** `research/stage32_softtile_expander_nonlinear/phase2_track1_softtile/`
- **Primary Deliverables:** `S32_1_BLADE_ZONOTOPE_LPTILE.md` + `s32_1_receipts.json`
- **Core Scientific Objectives (Uncapped):**
  1. **Pillar `32-1A` (All-$d$ Theory Attack on `Target R32-1A` — Ternary Zonotope-in-Holes Avoidance & 3-AP Hole Recursion):**
     - Attack $m_3 \le (0.60609 - c)d$ for irreducible $M$ via the exact recursion $Z_k = Z_{k-1} \cap (Z_{k-1} + u_k) \cap (Z_{k-1} - u_k)$ and ternary zonotope containment $N \cdot B_1^m \subseteq Z_0(M) \cup \{0\}$ (`S_M = B_1^d + M^\top B_1^d`).
     - Deploy **Slice-Rank / Croot–Lev–Pach–Ellenberg–Gijswijt–Tao polynomial method** (and/or probabilistic/Fourier 3-AP counting in $\mathbb{F}_7^d$) to test whether the complement $Z_0(M) = \mathbb{F}_7^d \setminus (B_1^d + M^\top B_1^d)$ admits an all-$d$ upper bound on embedded ternary Hilbert cubes / zonotopes $N \cdot B_1^m$ — explicitly checking where irreducibility & $L_0(M) = 1$ enter and verifying calibration on $C_5$ (`Z_0 = \emptyset`) and $C_6$!
  2. **Pillar `32-1B` (Exhaustive `d = 4, 5, 6` Admissible-Column `|Z_k|`, `LP_tile`, `Prop R32-3` $H_\infty$-Deficit, & Sinkhorn Equalizer Census):**
     - Complete the **exhaustive** `d = 4, 5` admissible-column `|Z_k|` + `LP_tile` + `1 + hom` + `max|L|` + `1L(p3)` atlas across ALL bosses (`CyclicIrred_d4`, `UT2_EF53_rk1`, `M4_jord`, `IrredShear_d5`, `C15_d5_SkewCirc_REC`, `Cycle14_SA_d5`, `M5_ut`) AND the certified `d = 6` (`k = 1, 2` `Blade` + 3-block Edmonds) atlas (`IrredShear_d6_n14`, `C15_d6_SkewCirc_REC`, `Fresh_d6_*`, `UT2_IrredCoupled_d3`, `UT_2_IrredShear_d5`, `M6_bidiag + u_EF^3`, `M6_full + u_EF^3`).
     - Implement and benchmark `#558`'s **Sinkhorn Equalizer Dual** $\nu^* \leftarrow \nu\cdot(\mathbf{1}_{\mathrm{supp}}/(T*\nu))$ (`(T*\nu^*)|_Z \equiv \mathrm{const}`), comparing its certified void and min-entropy deficit $d\ln 7 - H_\infty(P_q)$ (`Prop R32-3` + `Prop R32-5`) against full `LP_tile` and `1L(p3)`!
  3. **Traps NOT to Repeat:** No `k = 0` Form B all-$d$ claims; no Galois-norm quantitative bounds (`\gtrsim 11.59^{-a}`); always report BOTH raw & lifted `Blade` values AND distinguish exhaustive vs. sampled holes clearly!

### Workpackage 2 — Track 32-2 (`infdim-geometer`, Rank #1 in `#558`, Flagship $\Theta_{\mathrm{almost\text{-}lin}}(C_7) < \vartheta(C_7)$)
- **Owned Directory:** `research/stage32_softtile_expander_nonlinear/phase2_track2_expander/`
- **Primary Deliverables:** `S32_2_COUPLED_MDS_AND_FRONTEND.md` + `s32_2_receipts.json`
- **Core Scientific Objectives (Uncapped):**
  1. **Pillar `32-2A` (Formal Certification & Quantitative Optimization of `Thm 32-2.A`: `Lemma R32-2` + `S31-2A.2` + `Blade` Front-End):**
     - Formally prove `Lemma R32-1` (closing diagonal & twisted block-factored extensions with $K = 0.5357$) and `Lemma R32-2` (first-moment total-mass peeling), AND **explicitly solve the codimension-budget optimization in the `R32-2 + S31-2A.2` fusion**: diagnose and improve the raw `0.3032(2d'+k)` $\Theta(n)$ cost (which exceeds $R_\vartheta - 1/2 = 0.1163\,n$ if left naive!) using actual weight-band geometry ($x_* = 0.8145$), $\eta_f$-sharpening, or `R32-2` directly on bad edges of weight $w$!
  2. **Pillar `32-2B` (Decisive Resolution of `Open Problem 32-2-B` — Coupled MDS/RS Extensions!):**
     - Compute **EXACT / ILP $\alpha(G_H)$**, **Schrijver $\vartheta'(G_H)$**, and **3-point / Lasserre-2** (via Spark S2 with Track 32-3!) on the coupled `RS[m, s]_7` toys (`H_0 = <(1,3)> \le F_7^2`, `(m, s) = (4,2), (5,2), (6,2), (4,3)` — and `EF53` `[m, 2]_{49}` where tractable!) against `#558`'s exact Lovász curve (`8.1694 -> 6.2721 -> 5.5083 -> 5.3297`; `56.1079`).
     - Settle decisively: does true $\alpha(G_H)/|H|$ stay near the Lovász plateau `~1/5.33` (making coupled MDS extensions genuine adversaries to forced $H' = H_0^m$) OR drop toward the info-set projection `108/2401 = 0.045` (making `8.17 -> 5.33` a Lovász relaxation artifact)?
     - Attack **free-$H'$ Conjecture D'** on coupled MDS extensions (finding what subspace $H' \neq H_0^m$ peels bad edges at $O(\gamma n)$ codimension!) AND test coupled $\mu$-normalized spectral kernels calibrated against `(8.17, 6.27, 5.51, 5.33; 56.11)`.
  3. **Pillar `32-2C` (Tightening `Thm 32-2.2` & High-Dual-Distance Non-Product Expanders):**
     - Incorporate the exact `#557`/`#558` repair into `Thm 32-2.2` and test whether $r = O(d_0 s^2/\ln(1/\rho_{\max}))$ sharpens to $O(s)$.
     - Measure non-product $\rho_{\max,\mathrm{all}}$ and $\rho_{\max,\mathrm{heavy}}$ on high-dual-distance (`d_min(H_0^\perp) >= 5`) irreducible $d = 5, 6$ codes (`C15_d5_SkewCirc_REC`, skew-circulant `[12,7]_7`, `[13,8]_7`, `IrredShear_d6_n14`).
  4. **Traps NOT to Repeat:** No further work sharpening `Thm 32-2.1` on diagonal extensions (`R32-1` already closed it!); no unsigned Hölder $M_{t_*}$ extrapolation; no pure-$C$ extractors (`C_superboss`); never claim forced $H' = H_0^m$ via Lovász on coupled MDS!

### Workpackage 3 — Track 32-3 (`harmonic-physicist`, Unrestricted Nonlinear Exact $\Theta(C_7)$)
- **Owned Directory:** `research/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/`
- **Primary Deliverables:** `S32_3_EXACT_JAMMING_AND_3PT.md` + `s32_3_receipts.json`
- **Core Scientific Objectives (Uncapped):**
  1. **Front `32-3A` (Exact Parity-Breaking Half-Section Jamming Census + `Repair R32-4` Amortizable Motzkin–Straus Section-Gram Law):**
     - Adopt `Repair R32-4` ($1 + 2\overline{\deg}_2(C) + 2\overline{\deg}_3(C) \ge |C|/\alpha(C_7^{\boxtimes(n-1)})$) and exact bag-maximum normalization $a := \max_s |\widetilde{Y}_s| \le \alpha_{n-1}$ (NEVER $\vartheta^{n-1}$!).
     - Replace Beat 1's greedy maximal extension with **EXACT (ILP / CP-SAT / exact MIS) maximal-extension solves** across ALL 7 bags of `I_10` ($C_7^2$), `I_33` ($C_7^3$), **BOTH `I_108` crystals** (`euler_d4_108` & `witness_REPAIRED_d4_108`, settling whether exact MIS breaks the greedy `31 < 33` jam!), `I_367` ($C_7^5$), and `d6_1108` ($C_7^6$, using exact MIS/ILP where tractable or rigorous upper/lower brackets properly tagged!).
     - Decompose exact parity-breaking deficit $D/a = (7a - 2|C|)/a$ cleanly into **jamming dummies** vs. **odd-run defects**, and attack a **non-circular parity-breaking lower bound** (`Open Lemma 32-3B` sharpened) linking `R32-4` branching + cyclic 7-bag compatibility to $D/a > 0.36467$ (strictly calibrated to `0.00000` on $C_5(I_5), \overline{C_7}$!).
  2. **Front `32-3B` (Translation-Invariant 3-Point / Lasserre-2 Triple Correlation $t(x, y)$ $\leftrightarrow$ $B_n$-$\mathcal{K}_1$ SDP & `Thm R30-1`):**
     - Formulate and solve the ghost-breaking **translation-invariant 3-point / Lasserre-2 relaxation** over $t(x, y)$ (`0 <= t(x,y) <= min{g(x), g(y), g(x-y)}`, exact marginals, level-2 PSD moment matrices) on $C_7^2, C_7^3$ (linking directly to Stage 30's `Thm R30-1` coupling-constant integral and Stage 31's `343v` $B_3$-$\mathcal{K}_1$ SDP `Lambda_3 >= 0.0861`, `1/m_3(1.0) <= 35.3412`!) AND across Track 32-2's coupled `RS[m, 2]_7` toys (Spark S2: testing whether 3-point breaks the `8.17 -> 5.33` Lovász plateau!).
     - Directly investigate the **exact asymptotic bottleneck identified in `#558` §3.1**: *what structural amortization, subadditivity, or conditional-entropy mechanism could make a 3-point / `COP(s)` bound survive tensorization as $n \to \infty$?*
  3. **Clean Open Exploratory Slot:** Reserve up to ~15% bandwidth for ONE bold, non-circular cross-disciplinary unrestricted test (e.g. fusing nonlinear autocorrelation `LP_tile` with 3-point cuts, or testing a genuinely new multi-body geometric/twistor invariant escaping Traps `T1–T5` + Stage 31's 3-Way Wall + Controls $C_5, C_6, \overline{C_7}, G_{\mathrm{tree}}$).
  4. **Traps NOT to Repeat:** NO circular `Gamma_BS` dummy padding (`\Gamma \le D/a`); NO padding by $\vartheta^{n-1}$; NO standalone $S$-layer `(C1)/(C2)` claims (ghost-satisfiable!); NO claiming greedy extension as certified jamming; NO generic minimum-tensorization or perfect-support channel scans (`Thm 31-1A.3`, `Prop P0-3.1`)!

---

## 5. Hygiene & Phase-3 Audit Readiness Checklist

- **Hardware & Environment:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (zero local RTX 4090 use), `<= 6T` CPU per active worker (`<= 24T` total), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch` (keep `scratch/` spotless when done; delete all temporary compiled binaries).
- **Read-Only Boundaries:** Strictly ZERO edits to `ShannonC7/`, `paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or `research/stage1..31/`.
- **Phase-3 Dual Audit Gate:** Every Phase-2 deliverable must export full machine-readable receipts (`s32_1_receipts.json`, `s32_2_receipts.json`, `s32_3_receipts.json`) and explicit status tags so `adversarial-repair` (`Claude Opus 5.5 High`) and `cross-field-synth` (`Gemini 4 Neon XHigh`) can verify 100% of theorems and numbers with zero shared code!

---
*Stage 32 Phase 1 Beat 2B Quorum Execution Blueprint Locked (`theory-integrator`, `Gemini 4 Neon XHigh`). Ready for Coordinator Phase-2 Launch!*
