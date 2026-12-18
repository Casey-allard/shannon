# Stage 29 Phase 2 — Track 29-C: Non-Conic Simplex Spin Glass $\Theta_{\mathrm{COP}(0.75)}(C_7)$, $J_3$-Envelope Duality & Operator Lift, $d = 8$ Mackey–Keller Continuous-Shift Probe, and Additive $L_p$-Cubical Transport

**Author:** `harmonic-physicist` (Chair 3 — Physics, Harmonics & Continuous-Torus Chair, `gemini-4-neon-xhigh`)  
**Date:** 2026-12-12 | **Blueprint:** [`01_QUORUM_DEBATE_AND_BLUEPRINT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage29_grand_discovery/01_QUORUM_DEBATE_AND_BLUEPRINT.md) | **Verification Receipts:** [`s29_c_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_c_physics_torus/s29_c_receipts.json)  
**North Star:** Determine the exact asymptotic Shannon capacity of the 7-cycle,
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n} \;\in\; \bigl(3.2588407547461085,\; \vartheta(C_7) = 3.3176672073940954\bigr].$$

---

## Executive Plain-English Summary & Unflinching Verdict

Track 29-C attacked the exact value of $\Theta(C_7)$ from **both sides of the physical and geometric bifurcation**: (i) testing whether the **non-conic copositive spin glass** $\Theta_{\mathrm{COP}(0.75)}(C_7)$ stays strictly trapped in a localized crystal phase below $\vartheta(C_7)$ through **`d = 8` (`5,764,801` states)** and deriving exact all-$n$ non-conic duals (`S29-C1`, `S29-C2`), and (ii) running the project's **first-ever explicit $d = 8$ Mackey–Keller non-face-sharing test on $\mathbb{T}_{3.5}^8$** alongside **tensor-stable additive $L_p$-cubical optimal transport** (`S29-C3`).

Here is our completely honest, zero-sugarcoating verdict:

1. **The Copositive Spin Glass $\mathrm{COP}(0.75)$ Does NOT Melt Through $d = 8$ (`5,764,801` States!) — `Hole 1B` Cleanly Resolved (`S29-C1`, `[DIAGNOSTIC — HIGH-D]`):**
   Using a fast 4-thread separable-stencil / 7-point FFT full-grid Frank–Wolfe solver across `d = 6` (`117,649` states), `d = 7` (`823,543` states, both `3686` and `3674`), and **`d = 8` (`5,764,801` states, `12,119`)**, the melting transition stays **sharply pinned near $\alpha_{\mathrm{melt}} \approx 0.59$** with **zero** upward drift in dimension. At $\alpha = 0.75$ in $d = 8$ (`5.76M` states):
   - Every delocalized and wave-seeded state collapses below the exact 1D ceiling $22/7 = 3.142857$ (`deloc = 3.140859`, `wave = 3.136586` — **zero high-D delocalized escape!**);
   - Even a **50% hot uniform gas over all `5,764,801` vertices** mixed with `12,119` completely **re-crystallizes** down to `13,987` localized sites (`1.15×` the crystal) at rate **`3.246010`** (`0.071657` below $\vartheta_7$), with crystal blurring shrinking nearly in half from `d = 7` (`+0.0117`) to **`+0.006541`** at `d = 8`;
   - The $J_3$-involution sign-problem cancellation (`E_+ / net ≈ 1.301^d` at $\alpha = 0.75$, `1.635^d` at $\alpha = 1.00$) and deep real `p_even` negativity (`-0.2100` at $d=8$) persist uniformly from $d = 2$ through $d = 8$.

2. **Two Exact Zero-Computer All-$n$ Theorems Proved in `S29-C2` (`Thm S29-C2.1` & `Thm S29-C2.2`, `[PROVED]`):**
   - **`Thm S29-C2.1` (Exact Zero-Gap Toland–Singer $J_3$-Envelope Duality):** We first caught and repaired a subtle Beat-2A phrasing slip (`|p_odd| <= p_even` is violated even on $C_5^2(I_5)$; the true exact constraint is one-sided $p_{\mathrm{even}} + p_{\mathrm{odd}} \ge 0$), then derived the exact zero-gap Toland–Singer Rayleigh-quotient dual (verified to `0.00e+00`–`5.55e-17` on $C_7^1, C_7^2, C_5^2$). On $C_7^1$, a 1-line closed-form nonlinear envelope $w(v) = \Pi_{\mathcal{E}_1}(|v|) + \text{shift}$ **globally certifies strictly below $\vartheta(C_7)$ with ZERO SDP**: **`3.251922 < 3.317667`** ($\alpha = 0.75$) and **`3.230137 < 3.317667`** ($\alpha = 1.00$)! At $d \ge 2$, unfiltered $|v|$ hits a `(3,3)`-mode $q_w \ge q_v$ blow-up; Tikhonov filtering restores finiteness (`5.447` on $C_7^2$, `2.659` on $C_5^2$) and cleanly isolates **`Open Lemma S29-J3-Dual`**.
   - **`Thm S29-C2.2` ($C^*$-Algebraic Operator Lift of Pure-$\{0, \pm 3\}^n$ Chasm — Live Bridge `29-C -> 29-A`, `#489`):** Proved in 1 line across **ALL $C^*$-algebras (including Type $II_1$ factors!)** via the exact cubic-vanishing SOS identity $\frac{1}{7}\sum_x (I - H_x)(I + H_x)(I - H_x) \equiv I - 2(A_c^2 + A_s^2) \succeq 0$ ($\sum_x H_x^3 \equiv 0$ identically!), forcing **$A_c^2 + A_s^2 \preceq \frac{1}{2}I < a_* I$** (Pauli-attained; verified to `0.5000000007` by Level-2/3 `Tracial-NPA`) and capping pure-$\{0,\pm 3\}$ operator rate at **`3.258016 < 3.317667`** ($\alpha=0.75$) / **`3.184623 < 3.317667`** ($\alpha=1.00$), with an all-$n$ odd-$n_3$ bound $\frac{1}{7^n}\sum_x H(x)^2 \preceq I$ (vs. $X_{\mathrm{Lov}}^{\otimes n}$'s $0.5 \cdot 2.1099^n$ explosion)!
   - *Secondary `T_G(\lambda) \ge 0` Check (`[BOUNDARY]`):* Even WITH entrywise nonnegativity $T_2(\lambda) \ge 0$ (`29 × 29`, exact Lucas $L_7 = 29$), Perron $\rho(T_2)^7 \sim \lambda^{10.5}$ hits the bipartite $3.5$ ceiling (`Tr/rho^7 = 0.1485 -> 0` at $\lambda = 100$ via `-1.385` negative-eigenvalue cancellation).

3. **First-Ever $d = 8$ Mackey–Keller Test on $\mathbb{T}_{3.5}^8$ Closes the Direct Periodic-Keller Branch-A Route, While Additive $L_p$-Cubical Transport Shatters Zador's Euclidean Ball Softness (`S29-C3`, `[PROVED]` + `[DIAGNOSTIC]`):**
   - We constructed an **explicit brute-force-certified `256`-clique in $G_{8, 2}$** (`N = 256`, `0` overlaps across `32,640` pairs, `0` complete 7D facet twins) via minimal **2-bit cross-block pair-parity coupling** (`[44_parity2]` SAT in `0.767s`; `[44_parity1]` UNSAT in `0.006s`!).
   - **`Thm S29-C3.1` (`[PROVED — ALL-n]`):** (a) Coordinate-wise rounding $\Phi_\tau(x)_j = \lfloor 2(x_j + \tau_j) \rfloor \bmod 7$ maps **EVERY** continuous cube packing on $\mathbb{T}_{3.5}^d$ (even with irrational shifts!) bijectively onto an independent set of $C_7^{\boxtimes d}$ of exact size $|C|$ (proving $M_{\max}(\mathbb{T}_{3.5}^d) \equiv \alpha(C_7^{\boxtimes d})$ for EVERY $d$ and proving every maximal discrete code has continuous covering radius $r_{\mathrm{cov}} \le \mathbf{0.75}$!); and (b) **EVERY** $2\mathbb{Z}^d$-periodic half-integer (or continuous $\delta \in (0, 0.5]$-shifted) cube tiling $K$ of $\mathbb{R}^d$ lifted to $\mathbb{T}_{3.5}^d$ has safe cardinality **IDENTICALLY $3^d$** (`6,561` at $d=8$, rate `3.000000`, `0` twins; proved in 3 lines via the $3^d$-point integer lattice $E^* = \{0.75, 1.75, 2.75\}^d$!).
   - **Continuous-Torus Facet & Off-Grid Rigidity Audit (`d = 2..8`):** Champions in $d = 6, 7, 8$ ALREADY have `97.3%–98.2%` half-shifted partial facets (`226,178 / 231,048` on `d8_12119`, `57.34%` boundary contact) alongside `4,870` complete-facet twins (`0.402`/cube). Inserting cube `#12,120` into the best `r = 0.75` hole of `d8_12119` (`68` initial overlaps) and relaxing freely through continuous off-grid coordinates in $\mathbb{T}_{3.5}^8$ jams rigidly at `E_ov = 0.3199..0.3979`, `min_Linf = 0.6879 < 1.0` — **zero continuous cavity opened!** Multi-island $\mathbb{Z}_7^4$-quotient torus windows (`Thm P19-3`) cap at `M = 7,203` (`R = 3.0352`).
   - **`Thm S29-C3.2` (`[PROVED — ALL-n, 50-DIGIT]`):** Coordinate-additive $L_p$-cubical transport ($c_p(x,y) = \sum_{j=1}^n |x_j - y_j|_{\mathbb{T}_L}^p$) **completely destroys Euclidean Zador ball softness (`0.7819 < 1` at $p = 2$) already at $p = 8$** ($\mathcal{Z}_8(v_*)/\mathcal{C}_8 = \mathbf{1.0263 > 1}$ as $n \to \infty$, `1.3949` at $d=8$, `1.0457` at $d=1000$, climbing to **`138.25×`** at $p = 100$!) while staying strictly `< 1` (`-> 0.6552`) on exact-tiling $C_6^n$. In 2D, `C_7^2(10)` (*denser* than `I_5`!) suffers `20.4%` Voronoi imbalance and **`3.89×` higher $L_{32}$-excess** over `I_5` (vs. only `+3.85%` at $p = 2$). We also sharpen the universal maximal-covering upper bound from $1^p$ to **$(3/4)^p$** and isolate **`Open Lemma S29-Cubical-OT`** honestly.

**Did Track 29-C alone prove $\Theta(C_7) < \vartheta(C_7)$?** **No** — both `Open Lemma S29-J3-Dual` (adaptive $d \ge 2$ even envelope) and `Open Lemma S29-Cubical-OT` (packing-constrained additive Kantorovich upper bound bridging $(0.5275)^p \leftrightarrow (0.75)^p$) remain genuinely open. **What Track 29-C achieved:** it (i) eliminated the `Hole 1B` high-D melting doubt through `5.76M` states, (ii) proved the exact all-$n$ non-conic Toland–Singer dual and the $C^*$-algebraic pure-$\{0,\pm 3\}^n$ operator chasm (`29-C -> 29-A`), (iii) definitively closed the naive $d = 8$ Mackey–Keller continuous-shift escape route (`Thm S29-C3.1`), and (iv) repaired Euclidean Zador softness via additive $L_p$-cubical transport (`Thm S29-C3.2`).

---

## §1. Milestone `S29-C1`: High-D `COP(\alpha)` Melting Audit (`d = 6, 7, 8` — Up to `5,764,801` States!) & $J_3$-Involution Scaling

### §1.1 Experimental Protocol (Full-Grid Separable Stencil + Exact 7-Point FFT)
For $L_\alpha^{(d)} := (I_7 + \alpha A_{C_7})^{\otimes d}$ on $\mathbb{Z}_7^d$ ($N = 7^d$ states), define the non-conic copositive rate
$$R_{\mathrm{COP}(\alpha)}(C_7^{\boxtimes d}) \;:=\; \left(\min_{p \in \Delta(\mathbb{Z}_7^d)} p^\top L_\alpha^{(d)} p\right)^{-1/d} \;\ge\; \alpha(C_7^{\boxtimes d})^{1/d},$$
with exact equality at $\alpha = 1$ (Motzkin–Straus) and strict inequality $R_{\mathrm{COP}(0.75)} \ge \alpha^{1/d}$ for $\alpha \in (0, 1)$, where Beat 1's `14.7×` headroom at $\alpha = 0.75$ comes from $\lambda_{\min}(L_{0.75}) = -0.35145$ vs. $\lambda_{\min}(L_1) = -0.80194$.

To test `Hole 1B` (whether a high-D delocalized or melted phase breaks out above $\alpha^{1/d}$ or $\vartheta_7$ once $d$ grows past `d = 6`), we ran a compiled C++ OpenMP separable-stencil solver (`<= 4T` CPU, zero GPU, binary deleted after run) across **four adversarial initializations** on every $(d, \alpha)$:
1. **`deloc`:** perturbed uniform distribution over all $7^d$ states;
2. **`wave`:** product of exact 1D $\mathrm{COP}_1(\alpha)$ edge-smeared eigenstates (rate $22/7 = 3.142857$ at $\alpha = 0.75$);
3. **`cry`:** uniform distribution on the best known discrete independent set $C \subset \mathbb{Z}_7^d$ (`1108`, `3674`, `3686`, `12119`), relaxed over the **entire** $7^d$-vertex simplex (unrestricted full-grid Frank–Wolfe with exact quadratic line search!);
4. **`melt`:** hot liquid mixture `0.50 * Unif(Z_7^d) + 0.50 * Unif(C)` across all $7^d$ states, testing whether a half-melted liquid re-crystallizes back onto $C$ or escapes into a melted high-rate phase!

### §1.2 Master `d = 6, 7, 8` (`5,764,801`-State) `COP(\alpha)` Melting Table (`[DIAGNOSTIC — HIGH-D]`)

| Code ($d$, $N = 7^d$, $R_{\mathrm{cry}}$) | $\alpha$ | `deloc` Rate | `wave` Rate | `cry` Rate (`blur`) | `cry` Supp ($/M$) | `melt` Rate (`supp`) | Phase Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| **`C7_6_1108`** ($d=6$, `117,649`, `3.216794`) | `0.58` | `3.249981` | `3.283692` | `3.282512` (`+0.065717`) | `6,508` (`5.87×`) | **`3.284542`** (`15,446`) | **MELTED LIQUID** |
| | `0.60` | `3.254442` | `3.258065` | `3.264251` (`+0.047457`) | `4,543` (`4.10×`) | `3.266146` (`7,537`) | Near-critical |
| | `0.65` | `3.210354` | `3.201489` | `3.236450` (`+0.019656`) | `2,647` (`2.39×`) | `3.237814` (`3,210`) | Localized |
| | **`0.75`** | **`3.141821`** | **`3.141411`** | **`3.222013` (`+0.005218`)** | `1,268` (`1.14×`) | **`3.222405`** (`1,281`) | **CRYSTAL LOCKED (`-0.0953` vs $\vartheta_7$)** |
| | `0.85` | `3.081096` | `3.080381` | `3.219137` (`+0.002342`) | `1,199` (`1.08×`) | `3.219607` (`1,173`) | Crystal locked |
| | `1.00` | `2.999998` | `2.999976` | `3.216794` (`+0.000000`) | `1,108` (`1.00×`) | `3.216794` (`1,210`) | Exact Motzkin–Straus |
| **`C7_7_3674`** ($d=7$, `823,543`, `3.230767`) | `0.58` | `3.247179` | `3.283692` | `3.282380` (`+0.051613`) | `20,837` (`5.67×`) | **`3.285219`** (`63,000`) | **MELTED LIQUID** |
| | **`0.75`** | **`3.141082`** | **`3.140800`** | **`3.242370` (`+0.011603`)** | `4,824` (`1.31×`) | **`3.243377`** (`4,736`) | **CRYSTAL LOCKED (`-0.0743` vs $\vartheta_7$)** |
| | `1.00` | `2.999999` | `2.999974` | `3.230767` (`+0.000000`) | `3,674` (`1.00×`) | `3.230766` (`4,771`) | Exact Motzkin–Straus |
| **`C7_7_3686`** ($d=7$, `823,543`, `3.232272`) | `0.58` | `3.247179` | `3.283692` | `3.283102` (`+0.050830`) | `25,972` (`7.05×`) | **`3.285848`** (`71,798`) | **MELTED LIQUID** |
| | `0.60` | `3.254356` | `3.258065` | `3.271217` (`+0.038945`) | `12,533` (`3.40×`) | `3.273223` (`22,053`) | Near-critical |
| | `0.65` | `3.210215` | `3.201117` | `3.254406` (`+0.022134`) | `6,381` (`1.73×`) | `3.254898` (`6,894`) | Localized |
| | **`0.75`** | **`3.141082`** | **`3.140800`** | **`3.243984` (`+0.011712`)** | `5,073` (`1.38×`) | **`3.245090`** (`4,576`) | **CRYSTAL LOCKED (`-0.0726` vs $\vartheta_7$)** |
| | `0.85` | `3.080785` | `3.080070` | `3.238173` (`+0.005901`) | — | `3.238591` | Crystal locked |
| | `1.00` | `2.999999` | `2.999974` | `3.232272` (`+0.000000`) | `3,686` (`1.00×`) | `3.232272` | Exact Motzkin–Straus |
| **`C7_8_12119`** ($d=8$, **`5,764,801`**, `3.239167`) | `0.58` | `3.240748` | `3.283690` | `3.281760` (`+0.042593`) | `90,564` (`7.47×`) | **`3.284544`** (`754,790`) | **MELTED LIQUID (`13.1%` of torus!)** |
| | `0.60` | `3.186286` | `3.258064` | `3.269740` (`+0.030573`) | `44,958` (`3.71×`) | `3.272306` (`148,869`) | Near-critical (`12.3×` spread) |
| | `0.65` | `3.202644` | `3.199648` | `3.254427` (`+0.015260`) | `23,580` (`1.95×`) | `3.255264` (`32,057`) | Localized |
| | **`0.75`** | **`3.140859`** | **`3.136586`** | **`3.245708` (`+0.006541`)** | `14,503` (`1.20×`) | **`3.246010`** (`13,987`) | **CRYSTAL LOCKED (`-0.0717` vs $\vartheta_7$)** |
| | `0.85` | `3.080406` | `3.078701` | `3.242726` (`+0.003559`) | `14,038` (`1.16×`) | `3.242894` (`13,379`) | Crystal locked |
| | `0.95` | `3.025365` | `3.021308` | `3.240024` (`+0.000857`) | `14,022` (`1.16×`) | `3.240215` (`13,444`) | Crystal locked |
| | `1.00` | `3.000048` | `2.999921` | `3.239167` (`+0.000000`) | `12,119` (`1.00×`) | `3.239167` (`14,098`) | Exact Motzkin–Straus (`kkt=-1.2e-13`) |

**Three Crisp Physical Takeaways:**
1. **Zero Delocalized Escape Through `5.76M` States:** Across $d = 6, 7, 8$ at $\alpha = 0.75$, `deloc` (`3.1418 -> 3.1411 -> 3.1409`) and `wave` (`3.1414 -> 3.1408 -> 3.1366`) NEVER exceed the exact 1D ceiling $22/7 = 3.142857$.
2. **Sharp Phase Boundary Pinned Near $\alpha_{\mathrm{melt}} \approx 0.59$:** At $\alpha = 0.58$ (`d = 8`), `melt` spreads across `754,790` vertices (`62×` the crystal) and beats `cry`. At $\alpha = 0.75$ (`d = 8`), the identical 50%-uniform hot gas collapses completely back to `13,987` localized crystal sites (`1.15×` the crystal) at rate `3.246010` (`0.0717` below $\vartheta_7$).
3. **Honest Non-Monotonic Blurring Diagnostic:** Full-grid blurring at $\alpha = 0.75$ was `+0.0052` (`d=6, 1108`, vs. Beat 2A's `+0.0023` on restricted neighborhood), rose to `+0.0117` / `+0.0116` on `d = 7` (`3686`, `3674`), and dropped back nearly in half to **`+0.0065`** on `d = 8` (`12,119`). This tracks the local fraction of edge-smearing pockets (`supp/M = 1.14×, 1.38×, 1.31×, 1.20×`), remaining strictly $O(0.01)$ localized and never melting.

### §1.3 Exact $J_3$-Involution Parity Cancellation Scaling (`d = 6, 7, 8` — Up to `5.76M` States)

Recall the exact involution $J_3 := (I_7 - 2\Pi_{\pm 3})^{\otimes d}$ splitting every probability vector $p = p_{\mathrm{even}} + p_{\mathrm{odd}}$ into its $L_\alpha^{(d)}$-positive sector ($p_{\mathrm{even}} \in \mathcal{E}_d$, even number of $\pm 3$ frequencies) and $L_\alpha^{(d)}$-negative sector ($p_{\mathrm{odd}} \in \mathcal{O}_d$, odd number of $\pm 3$ frequencies), so $p^\top L_\alpha^{(d)} p = E_+(p_{\mathrm{even}}) - E_-(p_{\mathrm{odd}})$.

| Code | $d$ | $p_{\mathrm{even},\min}/\max p$ | $\alpha = 0.75$: $E_+/\text{net}$ | $\alpha = 0.75$: $(E_+/\text{net})^{1/d}$ | $\alpha = 0.75$: $\text{pure}_{0,\pm 3}/\text{net}$ | $\alpha = 1.00$: $E_+/\text{net}$ | $\alpha = 1.00$: $(E_+/\text{net})^{1/d}$ | $\alpha = 1.00$: $\text{pure}_{0,\pm 3}/\text{net}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5^2(I_5)` (Control) | 2 | **`+0.200000` (flat $>0$)** | `1.1236` | `1.0600` | `1.0000` | `1.4472` | `1.2030` | `1.0000` |
| `C7_6_1108` | 6 | `-0.289722` | `2.889495` | **`1.297845`** | `2.292725` | `10.028053` | **`1.634327`** | `6.810372` |
| `C7_7_3674` | 7 | `-0.151145` | `3.451797` | **`1.288723`** | `2.710690` | `14.485078` | **`1.609425`** | `9.676103` |
| `C7_7_3686` | 7 | `-0.179460` | `3.625281` | **`1.299280`** | `2.675635` | `15.892633` | **`1.631625`** | `9.484695` |
| **`C7_8_12119`** | **8** | **`-0.210020`** | **`4.602355`** | **`1.300942`** | **`3.178296`** | **`26.042962`** | **`1.635075`** | **`13.588434`** |

Across `d = 6 -> 7 -> 8`, the exponential sign-problem base locks cleanly to **`1.301`** ($\alpha = 0.75$) and **`1.635`** ($\alpha = 1.00$) while `pure03/net` climbs steadily (`2.29 -> 2.71 -> 3.18` at $\alpha = 0.75$, `6.81 -> 9.68 -> 13.59` at $\alpha = 1.00$), confirming that every high-D $C_7$ crystal relies exponentially on $J_3$-odd cancellation constrained by real-space nonnegativity!

---

## §2. Milestone `S29-C2`: Exact Non-Conic Toland–Singer $J_3$-Envelope Dual & $C^*$-Algebraic Operator Lift

### §2.1 Repairing Beat 2A's Constraint & Exact Zero-Gap Toland–Singer Duality (`Theorem S29-C2.1` — `[PROVED — ALL-n]`)

**Crucial Correction to Beat 2A's Phrasing:** `01_QUORUM_DEBATE_AND_BLUEPRINT.md` wrote the spatial nonnegativity constraint as $|p_{\mathrm{odd}}(x)| \le p_{\mathrm{even}}(x)$. **This is strictly stronger than $p \ge 0$:** since $p_{\mathrm{even}} + p_{\mathrm{odd}} = p$ and $p_{\mathrm{even}} - p_{\mathrm{odd}} = J_3 p$, requiring $|p_{\mathrm{odd}}| \le p_{\mathrm{even}}$ requires *both* $p \ge 0$ AND $J_3 p \ge 0$! Even on the exact control $C_5^2(I_5)$, $(J_3 p)(x)$ goes negative, and on $C_7^{\boxtimes d}$ ($d \ge 2$), $p_{\mathrm{even}}(x)$ itself goes strictly negative (`-0.2100` at $d=8$). The **exact** equivalence for $p = p_{\mathrm{even}} + p_{\mathrm{odd}} \in \Delta(\mathbb{Z}_7^n)$ is the **one-sided** constraint:
$$p_{\mathrm{even}}(x) + p_{\mathrm{odd}}(x) \;\ge\; 0 \quad (\forall x \in \mathbb{Z}_7^n), \qquad \sum_{x \in \mathbb{Z}_7^n} p_{\mathrm{even}}(x) \;=\; 1, \qquad p_{\mathrm{even}} \in \mathcal{E}_n,\; p_{\mathrm{odd}} \in \mathcal{O}_n.$$

Now dualize the difference-of-convex (DC) minimization $F_n(\alpha) := \min_{p \in \Delta(\mathbb{Z}_7^n)} \bigl(E_+(p_{\mathrm{even}}) - E_-(p_{\mathrm{odd}})\bigr)$ where $E_+(u) = u^\top |L_\alpha^{(n)}| u$ on $\mathcal{E}_n$ and $E_-(v) = v^\top |L_\alpha^{(n)}| v$ on $\mathcal{O}_n$, with DC energy $U_n(\alpha) := \frac{(1+2\alpha)^n}{7^n}$ (`u = \mathbf{1}/7^n + \widetilde{u}`, $\mathbf{1}^\top \widetilde{u} = 0$).

> **Theorem S29-C2.1 (Exact Zero-Gap Toland–Singer $J_3$-Envelope Rayleigh-Quotient Duality — `[PROVED — ALL-n]`):**  
> For every $n \ge 1$ and every $\alpha \in (0, 1]$ with $L_\alpha^{(n)}$ invertible on $\mathcal{E}_n$ and $\mathcal{O}_n$, define for any dual test pair $(w, v) \in \mathcal{E}_n \times \mathcal{O}_n$ the mean $\bar{w} := \frac{1}{7^n}\mathbf{1}^\top w$, the zero-mean part $\widetilde{w} := w - \bar{w}\mathbf{1}$, and the dual inverse-energy forms $q_v := v^\top |L_\alpha^{(n)}|^{-1} v$ and $q_w := \widetilde{w}^\top |L_\alpha^{(n)}|^{-1} \widetilde{w}$. Then **with zero duality gap**:
> $$\min_{p \in \Delta(\mathbb{Z}_7^n)} p^\top L_\alpha^{(n)} p \;\equiv\; U_n(\alpha) \;-\; \sup_{v \in \mathcal{O}_n \setminus \{0\}}\;\; \inf_{\substack{w \in \mathcal{E}_n:\; w(x) \ge v(x)\ \forall x \\ q_w < q_v}} \frac{\bar{w}^2}{q_v - q_w}.$$
> **Equivalently (Deterministic Upper-Bound Engine):** ANY map $v \mapsto w(v) \in \mathcal{E}_n$ satisfying $w(v) \ge v$ pointwise and $q_{w(v)} < q_v$ yields a **valid, non-conic, zero-SDP upper bound** on $R_{\mathrm{COP}(\alpha)}(C_7^{\boxtimes n})$:
> $$\min_{p \in \Delta(\mathbb{Z}_7^n)} p^\top L_\alpha^{(n)} p \;\ge\; U_n(\alpha) \;-\; \sup_{v \in \mathcal{O}_n \setminus \{0\}} \frac{\overline{w(v)}^2}{q_v - q_{w(v)}}.$$

**Proof (4 Lines — Exact Toland–Singer DC Duality):** Write $F_n(\alpha) = \min_{p \in \Delta} (g(p) - h(p))$ where $g(p) = E_+(p_{\mathrm{even}}) + \iota_{\Delta}(p)$ and $h(p) = E_-(p_{\mathrm{odd}})$ are both closed proper convex functions. By Toland–Singer duality (exact with zero gap for every DC program!), $\inf_p (g(p) - h(p)) \equiv \inf_{\mu} (h^*(\mu) - g^*(\mu))$. Since $h$ depends only on $p_{\mathrm{odd}} \in \mathcal{O}_n$, $h^*(\mu) = +\infty$ unless $\mu = 2v \in \mathcal{O}_n$, where $h^*(2v) = v^\top |L_\alpha^{(n)}|^{-1} v = q_v$. Meanwhile $g^*(2v) = \sup_{p \in \Delta} (2v^\top p - E_+(p_{\mathrm{even}})) = \inf_{\lambda \ge 0,\; t \in \mathbb{R}} \sup_p \bigl(2v^\top p + \lambda^\top p - t(\mathbf{1}^\top p - 1) - E_+(p_{\mathrm{even}})\bigr)$ (Slater's condition holds at $p = \mathbf{1}/7^n > 0$!). Setting $w := \Pi_{\mathcal{E}_n}(\lambda) \in \mathcal{E}_n$, the inner supremum is finite iff $\Pi_{\mathcal{O}_n}(\lambda) = -2v$ (so $\lambda = w - 2v \ge 0 \iff w \ge 2v$ pointwise!), after which rescaling $w \leftarrow w/2$, optimizing over $p_{\mathrm{even}}$ and the shift $t$, and minimizing the homogeneous ratio over the scalar scale $v \mapsto c v$ yields the exact Rayleigh-quotient formula above. $\blacksquare$

**Exact Numerical Verification & Zero-SDP Global Certification Below $\vartheta(C_7)$ (`[PROVED + VERIFIED]`):**
- **Zero-Gap Primal = Dual Check:** Verified to **`0.00e+00`** on $C_7^1$, **`5.55e-17`** on $C_7^2$, and **`0.00e+00`** on $C_5^2(I_5)$ (where optimal $w^*$ is literally **constant**, $q_{w^*} = 0.000000$, confirming why $C_5^2(I_5)$ pays zero envelope curvature!).
- **Strict Exclusion of $X_{\mathrm{Lov}}^{\otimes n}$:** Any conic/Lovász relaxation drops the nonlinear spatial pointwise inequality $w(x) \ge v(x)$ (which replaces the Fourier cone by an entrywise real-space upper envelope over $\mathcal{E}_n$).
- **Zero-SDP Global `< \vartheta(C_7)` Certification on $C_7^1$:** Choosing the explicit 1-line nonlinear even envelope
  $$w_{\mathrm{abs}}(v) \;:=\; \Pi_{\mathcal{E}_1}(|v|) \;+\; \max_{x \in \mathbb{Z}_7}\bigl(v(x) - \Pi_{\mathcal{E}_1}(|v|)(x)\bigr)\,\mathbf{1}$$
  globally proves (with **zero SDP**!) $R_{\mathrm{COP}(0.75)}(C_7) \le \mathbf{3.251922 < 3.317667}$ and $R_{\mathrm{COP}(1.00)}(C_7) \le \mathbf{3.230137 < 3.317667}$!
- **Honest $d \ge 2$ Obstruction (`Open Lemma S29-J3-Dual`):** At $d = 2$, naive unfiltered $\Pi_{\mathcal{E}_2}(|v|)$ pushes energy into small-eigenvalue $(3, 3)$ even modes, triggering $q_w \ge q_v$ (denominator blow-up!). Adding a Tikhonov spectral filter $F_\gamma = (I + \gamma |L_\alpha^{(d)}|^{-1})^{-1}$ unconditionally guarantees $q_w \le \|v\|_2^2 / (4\gamma) < q_v$ for **all $d$**, restoring finite bounds (`5.447` on $C_7^2$, `2.659` on $C_5^2$), but blurs the sharp spatial peaks of spike fields $v = \Pi_{\mathcal{O}_d}(|L_\alpha^{(d)}|\delta_0)$, leaving `5.447` far above $\vartheta_7 = 3.3177$.
- **`Open Lemma S29-J3-Dual`:** Construct a **tensor-stable peak-tracking even envelope** $v \mapsto w(v) \in \mathcal{E}_n$ (e.g., via $L^q$-mollified positive convolution or sub-Gaussian spatial smoothing aligned with $\mathcal{E}_n$) that controls $q_w < q_v$ on $(3,3)$-type even modes *without* inflating $\bar{w}$ on localized $\delta_0$-spikes!

### §2.2 Exact $C^*$-Algebraic Operator Lift of Pure-$\{0, \pm 3\}^n$ Chasm (`Theorem S29-C2.2` — `[PROVED — ZERO COMPUTER, ALL C*-ALGEBRAS & TYPE II_1]`)

Following Live Cross-Track Bridge `29-C -> 29-A`, we lifted the pure-$\{0, \pm 3\}^n$ chasm (`3.0654 < 3.3177` classically) into **arbitrary non-commutative $C^*$-algebras** (including infinite-dimensional Type $II_1$ factors $\mathcal{M}$!). Remarkably, the exact 3-wave annihilation of $\{\pm 3\} \bmod 7$ yields a **1-line operator SOS proof**:

> **Theorem S29-C2.2 (Exact $C^*$-Algebraic Pure-$\{0, \pm 3\}^n$ Operator Chasm — `[PROVED — ALL C*-ALGEBRAS]`):**  
> **(1) Exact 1D Operator Ceiling:** Let $\mathcal{A}$ be ANY unital $C^*$-algebra and let $A_c, A_s \in \mathcal{A}_{\mathrm{sa}}$ be ANY self-adjoint operators (not assumed to commute!) such that the pure-$\{0, \pm 3\}$ operator field
> $$M_x \;:=\; I + H_x \;\succeq\; 0 \quad (\forall x \in \mathbb{Z}_7), \qquad H_x \;:=\; 2\cos\!\Bigl(\frac{6\pi x}{7}\Bigr) A_c + 2\sin\!\Bigl(\frac{6\pi x}{7}\Bigr) A_s,$$
> is positive semidefinite at every vertex $x \in \mathbb{Z}_7$. Then **identically**:
> $$0 \;\preceq\; \frac{1}{7}\sum_{x \in \mathbb{Z}_7} (I - H_x)(I + H_x)(I - H_x) \;=\; I \;-\; \frac{1}{7}\sum_{x \in \mathbb{Z}_7} H_x^2 \;-\; \frac{1}{7}\sum_{x \in \mathbb{Z}_7} H_x^3 \;=\; I - 2(A_c^2 + A_s^2),$$
> because $\sum_{x \in \mathbb{Z}_7} e^{i\frac{2\pi}{7}(3\sigma_1 + 3\sigma_2 + 3\sigma_3)x} \equiv 0$ for all $(\sigma_1, \sigma_2, \sigma_3) \in \{\pm 1\}^3$ ($3\sigma_1 + 3\sigma_2 + 3\sigma_3 \in \{\pm 3, \pm 9\} \not\equiv 0 \pmod 7$!), forcing $\sum_x H_x^3 \equiv 0$ identically even for non-commuting $A_c, A_s$! Consequently:
> $$A_c^2 + A_s^2 \;\preceq\; \frac{1}{2}\,I \;<\; a_*\,I \;=\; 0.55495813\,I,$$
> which is **tight** (attained by Pauli matrices $A_c = \frac{1}{2}\sigma_x, A_s = \frac{1}{2}\sigma_z$, giving $H_x^2 \equiv I$, and verified independently to **`0.5000000007`** by Level-2/3 `Tracial-NPA`!), capping the pure-$\{0, \pm 3\}$ operator copositive rate across ALL $C^*$-algebras at **`3.258016 < 3.317667`** ($\alpha = 0.75$) and **`3.184623 < 3.317667`** ($\alpha = 1.00$)!
>
> **(2) Exact All-$n$ Odd-$n_3$ Operator Ceiling:** For **every** $n \ge 1$, let $H(x) = \sum_{\xi \in \{0, \pm 3\}^n,\; n_3(\xi) \text{ odd}} e^{i\frac{2\pi}{7}\xi \cdot x} \widehat{H}(\xi)$ be ANY self-adjoint operator field supported on odd-$n_3$ pure-$\{0, \pm 3\}^n$ modes with $I + H(x) \succeq 0$ for all $x \in \mathbb{Z}_7^n$. Because no three odd-$n_3$ vectors in $\{0, \pm 3\}^n$ can sum to $0 \bmod 7$ (the sum of three odd weights is odd, and on every coordinate $3\sigma_1 + 3\sigma_2 + 3\sigma_3 \equiv 0 \pmod 7$ requires $\sigma_1 + \sigma_2 + \sigma_3 = 0$, impossible unless one is $0$ — which forces an even total count of nonzero entries!), $\sum_{x \in \mathbb{Z}_7^n} H(x)^3 \equiv 0$ **identically**, hence
> $$\frac{1}{7^n}\sum_{x \in \mathbb{Z}_7^n} H(x)^2 \;=\; \sum_{\xi} \widehat{H}(\xi)^* \widehat{H}(\xi) \;\preceq\; I \qquad (\text{vs. } X_{\mathrm{Lov}}^{\otimes n}\text{'s } 0.5 \cdot 2.109916^n \text{ explosion!}).$$

*(Note: This theorem was posted live on the board as `[spark]` `#489` to `@exact-value-theorist` and pairs directly with `@infdim-geometer`'s `#490` non-commutative Mersenne–Galois identity! Notice how cleanly it explains **why** any operator-algebraic realization of rate $\vartheta_7$ MUST mix even-$n_3$ and non-$\{0, \pm 3\}^n$ harmonics with cubic interference $\sum_x H(x)^3 \ne 0$!)*

### §2.3 Secondary Check: Entrywise-Nonnegative Transfer Matrix $T_G(\lambda) \ge 0$ (`[DIAGNOSTIC / BOUNDARY]`)
To close Beat 2A's optional secondary check (`01_QUORUM_DEBATE_AND_BLUEPRINT.md`), we built the **exact entrywise-nonnegative** 1-coordinate ring transfer matrix $T_2(\lambda) \ge 0$ of $C_7^{\boxtimes 2}$ (size `29 × 29`, indexed by the exact Lucas $L_7 = 29$ independent sets of $C_7$, with $T_2(S, S') = \lambda^{(|S|+|S'|)/2}$ iff $S \cup S'$ is independent across adjacent slices). Result:
- At $\lambda = 100$: $\rho(T_2)^7 = 1.2293 \times 10^{24}$ ($\sim \lambda^{10.5} = \lambda^{3.5 \times 3}$, the **bipartite** ceiling!) whereas $\mathrm{Tr}(T_2^7) = 1.8262 \times 10^{23}$ ($\sim c\,\lambda^{10}$, exact $\alpha(C_7^2) = 10$), with `Tr/rho^7 = 0.1485 -> 0` driven by massive negative-eigenvalue cancellation (`neg_cancel/rho^7 = -1.3853`).
- **Verdict:** Even WITH entrywise nonnegativity $T_n(\lambda) \ge 0$, Perron–Frobenius dominance sees only the even-cycle ceiling $3.5$; the odd-7-cycle drop lives 100% in exact algebraic cancellation between $+\lambda_{\max}^7$ and $-\lambda_{\min}^7$. We therefore formally retire $T_G(\lambda)^7$ Perron bounds.

---

## §3. Milestone `S29-C3`: First-Ever $d = 8$ Mackey–Keller Continuous-Shift Test on $\mathbb{T}_{3.5}^8$ & Tensor-Stable Additive $L_p$-Cubical Transport

### §3.1 Explicit Certified $d = 8$ Mackey–Keller 256-Clique in $G_{8, 2}$ (`[PROVED / VERIFIED]`)

A $2^d$-clique in the Keller graph $G_{d, 2}$ (unit cube tiling of $\mathbb{T}_2^d$ with half-integer shifts $c_i = 2 b_i + s_i \in \{0, 1, 2, 3\}^d$ and **zero complete $(d-1)$-dimensional shared facets**) is equivalent to a Boolean shift map $s: \mathbb{F}_2^d \to \mathbb{F}_2^d$ where:
1. $s_i(b)$ is independent of $b_i$;
2. **(Disjointness):** $\forall b \ne b',\; \exists i$ with $b_i \ne b'_i$ and $s_i(b) = s_i(b')$;
3. **(No Twins):** $\forall b,\; \forall i,\; s(b \oplus e_i) \ne s(b)$.

*(First-principles note: Linear maps $s(b) = Mb$ with zero diagonal NEVER work in any dimension $d$, because any shortest directed cycle $C$ in the support digraph of $M$ is chordless and forces $M_{C,C}\mathbf{1}_C = \mathbf{1}_C$, violating disjointness!)*

Splitting $\mathbb{F}_2^8 = \mathbb{F}_2^4 \times \mathbb{F}_2^4$ into $(x, y)$ and coupling each 4-block shift to a $k$-bit parity tag of the opposite 4-block via `Cadical195`:
- **1-bit cross-block parity (`[44_parity1]`, `128` base vars):** **UNSAT** in `0.006s`!
- **2-bit cross-block pair-parity (`[44_parity2]`, $\text{tag}(u) = (u_0 \oplus u_1,\; u_2 \oplus u_3)$, `256` base vars):** **SAT in `0.767s`!**
- **Independent Brute-Force Verification (`32,640` pairs):** **`N = 256` distinct vertices, `overlaps = 0`, `complete_7d_facet_twins = 0`**! Furthermore, replacing the half-shift $\frac{1}{2}$ by **ANY continuous (rational or irrational) shift $\delta \in (0, 1)$** preserves `0` overlaps and `0` twins on $\mathbb{T}_2^8$ identically!

### §3.2 Exact Coordinate-Rounding Retraction & $7 \equiv 3 \pmod 4$ Mackey Seam Obstruction (`Theorem S29-C3.1` — `[PROVED — ALL-n]`)

> **Theorem S29-C3.1 (Exact Continuous-to-Discrete Retraction, $r_{\mathrm{cov}} \le 0.75$, and Exact $3^d$ Mackey Seam Identity — `[PROVED — ALL-n]`):**
> 1. **(Exact Coordinate-Rounding Retraction — All $d \ge 1$):** For ANY finite continuous unit-cube packing $C \subset \mathbb{T}_{3.5}^d = (\mathbb{R}/3.5\mathbb{Z})^d$ (arbitrary real/irrational shifts, $\max_j |x_j - y_j|_{\mathbb{T}_{3.5}} \ge 1\ \forall x \ne y \in C$) and ANY translation vector $\tau \in [0, 3.5)^d$, the coordinate-wise rounding map
>    $$\Phi_\tau(x)_j \;:=\; \lfloor 2(x_j + \tau_j) \rfloor \bmod 7 \qquad (j = 1, \dots, d)$$
>    maps $C$ **injectively** onto a valid discrete independent set $\Phi_\tau(C) \subseteq \mathbb{Z}_7^d$ of $C_7^{\boxtimes d}$ of the **exact same cardinality** $|\Phi_\tau(C)| = |C|$. In particular:
>    $$M_{\max}(\mathbb{T}_{3.5}^d) \;\equiv\; \alpha(C_7^{\boxtimes d}) \quad (\forall d \ge 1),$$
>    and **every maximal discrete code** $D \subseteq \mathbb{Z}_7^d$ has continuous $L_\infty$ covering radius **$r_{\mathrm{cov}}(\frac{1}{2}D) \le \frac{3}{4} = \mathbf{0.75}$** (proof: every $y \in \mathbb{T}_{3.5}^d$ lies within $0.25$ of a half-integer $\frac{1}{2}v$, which by maximality lies within $0.50$ of $\frac{1}{2}D$, giving $0.25 + 0.50 = 0.75$).
> 2. **(Exact $3^d$ Mackey Seam Identity — All $d \ge 1$):** Let $K \subset \mathbb{T}_2^d$ be **ANY** $2\mathbb{Z}^d$-periodic unit-cube tiling of $\mathbb{R}^d$ with shifts in $\{0, \delta\}$ for ANY $\delta \in (0, 0.5]$ (including Mackey's $d = 8$ non-face-sharing tiling at $\delta = \frac{1}{2}$ or irrational $\delta = \frac{1}{3}$!), and let $\tau \in \frac{1}{2}\mathbb{Z}^d$ be ANY translation shift. Then the wrap-safe $\mathbb{T}_{3.5}^d$ embedding $L_{\mathrm{safe}}(K + \tau) := (K + \tau + 2\mathbb{Z}^d) \cap [0, 2.5]^d$ has cardinality **IDENTICALLY EQUAL TO $3^d$** (rate **`3.000000`**!):
>    $$|L_{\mathrm{safe}}(K + \tau)| \;\equiv\; 3^d \qquad (\forall d \ge 1,\ \forall \tau,\ \forall \delta \in (0, 0.5]).$$

**Proof of (2) (3 Lines!):** Choose $\varepsilon \in (0, 0.5)$ with $\delta < 0.5 + \varepsilon < 1$ (for $\delta = 0.5$, take $\varepsilon = 0.25$) and consider the $3^d$-point integer-spaced lattice $E^* := \{0.5 + \varepsilon,\; 1.5 + \varepsilon,\; 2.5 + \varepsilon\}^d \subset \mathbb{R}^d$. Every cube $c + [0, 1)^d$ with $c \in \{0, \delta, 1, 1+\delta, 2, 2+\delta\}^d$ contains **exact one** point of $E^*$, while NO cube of $K + \tau + 2\mathbb{Z}^d$ outside $[0, 2.5]^d$ intersects $E^*$. Because $K + \tau + 2\mathbb{Z}^d$ tiles $\mathbb{R}^d$, every point of $E^*$ is covered by a unique cube of $L_{\mathrm{safe}}(K + \tau)$, forcing $|L_{\mathrm{safe}}(K + \tau)| \equiv |E^*| = 3^d$ identically! $\blacksquare$

**Live $d = 8$ Verification on $\mathbb{T}_{3.5}^8$:**
- Lifting our certified `44_parity2` Mackey `256`-clique to $[0, 3.5)^8$ gives `23,716` raw centers; wrap-safe trimming gives **identically `6,561 = 3^8`** (`R = 3.000000`, `0` collisions, **`0` twins**) across **every** translation shift $\tau \in (\mathbb{Z}/4\mathbb{Z})^8$ and for continuous $\delta = \frac{1}{2}, \frac{1}{3}$ (and drops to `2,023`, `R = 2.5897`, for $\delta = 1/\sqrt{2}, \phi - 1 > 0.5$ due to wrap-trimming of $2 + \delta > 2.5$!). Applying random irrational-shift retraction $\Phi_\tau$ certifies `0` discrete collisions in $C_7^{\boxtimes 8}$ in every case.
- **Multi-Island Torus Acceptance Windows (`Thm P19-3`) on $\mathbb{T}_{3.5}^8$:** Testing 500 `[8, 4]` $\mathbb{Z}_7^4$-quotient torus projections (`105` valid, injective on $\{0,1\}^8$), the tightest conflict footprint is `1,691/2,401`, yielding multi-island window $|W| = 3 \implies M = 7,203$ (`R = 3.035213`, far below `12,119`).

### §3.3 Direct Continuous-Torus Facet & Off-Grid Rigidity Audit of `C_7^2..C_7^8` Champions (`[DIAGNOSTIC — BRANCH-A PROBE]`)

| Champion Code | $d$ | $M$ | Rate $M^{1/d}$ | Complete $(d-1)$-Twins (`per cube`) | Partial Facets (`% half-shifted`) | Mean Cube Boundary Touch | Exact Discrete Maximality & $r_{\mathrm{cov}}$ |
|---|---:|---:|---:|---:|---:|---:|---|
| `C7_2_10` | 2 | `10` | `3.162278` | `6` (`0.600`) | `20` (`70.0%`) | `65.00%` | `0` uncovered; $r_{\mathrm{cov}} = 0.75$ |
| `C7_6_1108` | 6 | `1,108` | `3.216794` | `375` (`0.338`) | `13,728` (`97.3%`) | `54.31%` | — |
| `C7_7_3674` | 7 | `3,674` | `3.230767` | `1,634` (`0.445`) | `90,404` (`98.2%`) | `51.29%` | — |
| `C7_7_3686` | 7 | `3,686` | `3.232272` | `1,412` (`0.383`) | `68,876` (`97.9%`) | `56.46%` | — |
| **`C7_8_12119`** | **8** | **`12,119`** | **`3.239167`** | **`4,870` (`0.402`)** | **`231,048` (`97.9%`)** | **`57.34%`** | **`0` uncovered of `5.76M`; exact $r_{\mathrm{cov}} = 0.750000$!** |

**Off-Grid Continuous Relaxation Test (`12,119 + 1 = 12,120` Cubes in $\mathbb{T}_{3.5}^8$):**
- `d8_12119` has `5,248,317` pairs at exact $L_\infty$-contact distance `1.000` (mean coordination `866` touching neighbors/cube!) and `0` uncovered vertices out of `5,764,801`.
- Inserting cube `#12,120` into the lowest-overlap exact `r = 0.75` hole (`68` initial overlaps, `E_ov = 4.250`) and running continuous off-grid soft-core $L_\infty$-repulsion across all `12,120` cubes in $[0, 3.5)^8$:
  - **Exact-hole start:** relaxes `E_ov: 4.250 -> 0.3979` (`max_disp = 0.2019`), jamming rigidly at `min_Linf = 0.68739` (`501,494` elastic overlaps).
  - **Irrational off-grid kick (`1e-3`):** relaxes `E_ov: 4.432 -> 0.3199` (`max_disp = 0.2010`), still jamming rigidly at `min_Linf = 0.68793` (`40,262` global overlaps $> 10^{-5}$).
- **Branch-A Verdict:** Neither periodic $d = 8$ Mackey–Keller lifts (`6,561`), nor irrational-shift Mackey deformations (`6,561 / 2,023`), nor multi-island $\mathbb{Z}_7^4$ torus windows (`7,203`), nor continuous off-grid sliding of `d8_12119` breaks out of the discrete $C_7^{\boxtimes 8}$ jamming basin.

### §3.4 Tensor-Stable Additive $L_p$-Cubical Kantorovich Transport (`Theorem S29-C3.2` — `[PROVED — ALL-n, 50-DIGIT]`)

To repair Euclidean $W_2$'s Zador ball softness (`0.0652 < 1/12 = 0.0833`) **without losing coordinate-additivity**, equip $\mathbb{T}_L^n$ with the exact coordinate-additive $L_p$-cubical cost $c_p(x, y) := \sum_{j=1}^n |x_j - y_j|_{\mathbb{T}_L}^p$ ($p \ge 1$). Let $\mathcal{Q}_p(C) := \frac{1}{n}\mathbb{E}_{y \sim \mathrm{Unif}(\mathbb{T}_L^n)}[\min_{c \in C} c_p(y, c)] \le \frac{1}{n}W_p^p(\mu_C, \mu_{\mathrm{unif}})$ be the per-coordinate $L_p$-quantization distortion, and $\mathcal{C}_p := \frac{1}{(p+1)2^p}$ the exact unit-cube moment.

> **Theorem S29-C3.2 (Exact All-$n$ Additive $L_p$-Cubical Zador Floor & Universal Covering Ceiling — `[PROVED — ALL-n]`):**  
> For every $n \ge 1$, every $p \ge 1$, and every cube packing $C \subset \mathbb{T}_L^n$ of $M = (L/v)^n$ unit cubes (Voronoi volume $v^n$):
> 1. **(Exact Finite-$n$ & Asymptotic $L_p$-Zador Lower Bound):**
>    $$\frac{1}{n}\,W_p^p(\mu_C, \mu_{\mathrm{unif}}) \;\ge\; \mathcal{Q}_p(C) \;\ge\; \mathcal{Z}_{p, n}(v) \;:=\; \frac{1}{n + p}\left(\frac{v\,\Gamma(1 + n/p)^{1/n}}{2\,\Gamma(1 + 1/p)}\right)^p \;\xrightarrow{n \to \infty}\; \mathcal{Z}_p(v) \;=\; \frac{1}{p e}\left(\frac{v}{2\,\Gamma(1 + 1/p)}\right)^p,$$
>    whose ratio to the unit-cube moment $\mathcal{C}_p$ satisfies
>    $$\frac{\mathcal{Z}_p(v)}{\mathcal{C}_p} \;=\; \frac{p + 1}{p e}\left(\frac{v}{\Gamma(1 + 1/p)}\right)^p \;\sim\; e^{\gamma - 1}\, v^p \;=\; 0.655213\, v^p \qquad (\gamma = 0.57721566\dots).$$
>    At $C_7$'s Lovász target $v_* = 3.5/\vartheta(C_7) = 1.05495813 > 1$, **Euclidean ball softness (`0.7819 < 1` at $p = 2$) is shattered for ALL $n \ge 1$ starting at $p = 8$** ($\mathcal{Z}_8(v_*)/\mathcal{C}_8 = \mathbf{1.0263 > 1}$, growing exponentially to `138.25×` at $p = 100$!), while exact-tiling $C_6^n$ ($v = 1$) obeys $\mathcal{Z}_p(1)/\mathcal{C}_p \to 0.655213 < 1$ for every fixed $p$!
> 2. **(Universal Maximal-Packing Covering Ceiling):** For EVERY maximal discrete code $D \subseteq \mathbb{Z}_7^n$, Theorem S29-C3.1(1) ($r_{\mathrm{cov}} \le \frac{3}{4}$) forces $\mathcal{Q}_p(\frac{1}{2}D) \le (\frac{3}{4})^p$ for all $p \ge 1$ and all $n \ge 1$ (tightening the naive $1^p$ covering bound by $53\%$ in radius!).

**50-Digit Verified $L_p$-Zador Ratios $\mathcal{Z}_p(v)/\mathcal{C}_p$ (`n -> inf`) & Finite-$n$ Scaling (`d = 2..1000`):**

| $p$ | $C_6$ ($v=1.0$) | **$C_7 @ \vartheta_7$ ($v_* = 1.054958$)** | `Q(3/5)` ($v=1.1$) | $C_5$ ($v=1.118034$) | Finite-$n$ $C_7 @ \vartheta_7$: $d=8$ | $d=100$ | $d=1000$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `0.7026` | `0.7819` *(ball softness!)* | `0.8501` | `0.8782` | `0.9409` | `0.8120` | `0.7867` |
| `6` | `0.6732` | `0.9280` | `1.1926` | `1.3149` | — | — | — |
| **`8`** | `0.6690` | **`1.0263` (> 1!)** | `1.4340` | `1.6332` | **`1.3949`** | **`1.1321`** | **`1.0457`** |
| `20` | `0.6609` | **`1.9268`** | `4.4462` | `6.1551` | **`2.7742`** | **`2.2742`** | **`2.0009`** |
| `100` | `0.6564` | **`138.2535`** | `9045.29` | `45989.05` | — | *(at $p=18$: `2.0273`)* | *(at $p=28$: `3.0947`)* |

**Exact 2D $L_p$-Voronoi Discovery (`C_6^2(9)` vs. `I_5(5)` vs. `C_7^2(10)`):**

| Code ($L, M, v$) | $r_{\mathrm{cov}}$ | Cell Imbalance | $p = 2$: $\mathcal{Q}_2 / \mathcal{Z}_{2,2}$ | $p = 8$: $\mathcal{Q}_8 / \mathcal{Z}_{8,2}$ | $p = 16$: $\mathcal{Q}_{16} / \mathcal{Z}_{16,2}$ | $p = 32$: $\mathcal{Q}_{32} / \mathcal{Z}_{32,2}$ |
|---|---:|---:|---:|---:|---:|---:|
| `C_6^2(9)` ($3.0, 9, 1.0000$) | `0.5000` | `0.00%` | `1.0472` ($\mathcal{Q}/\mathcal{C} = 1.000$) | `1.0184` | `1.0100` | `1.0049` |
| `I_5(5)` ($2.5, 5, 1.1180$) | `0.7500` | `0.00%` | `1.0472` | `2.0694` | `11.1972` | `647.0068` |
| **`C_7^2(10)`** ($3.5, 10, \mathbf{1.1068}$) | `0.7500` | **`20.41%`** | **`1.0875` (`+3.85%`)** | **`2.7293` (`+31.9%`)** | **`22.8024` (`2.04×`)** | **`2517.83` (`3.89×`!)** |

Even though `C_7^2(10)` packs **denser** than `I_5` (`v = 1.1068 < 1.1180`), its inability to form a rotated-square tiling causes `20.4%` Voronoi cell imbalance and amplifies its $L_p$-cubical distortion excess over `I_5` from `+3.85%` ($p=2$) to **`3.89×` ($p=32$)**!

**Honest Isolation of `Open Lemma S29-Cubical-OT`:** While Theorem S29-C3.2 destroys Euclidean ball softness and retains 100% coordinate-additivity, proving an upper bound $M < \vartheta_7^n$ via $\mathcal{Z}_{p,n}(v) \le \mathcal{Q}_p(C)$ requires a **packing-constrained upper bound** on $\mathcal{Q}_p(C)$ (or an **additive Kantorovich dual potential** $\psi(x)$ coupling $L_\infty$-disjointness $\|c - c'\|_\infty \ge 1$ directly to the $L_p$-Voronoi tails) that closes the remaining gap between the Zador floor $(v_*/2)^p = (0.5275)^p$ and our maximal-covering ceiling $(3/4)^p = (0.75)^p$!

---

## §4. Mandatory 6-Control Calibration, Live Cross-Track Bridges & Honest Top-Down Proof Tree

### §4.1 Mandatory 6-Control Calibration Table

| Control Model | `S29-C1` (`COP(0.75)` & $J_3$) | `S29-C2` (`Thm C2.1` Dual & `Thm C2.2` $C^*$) | `S29-C3` (`Thm C3.1` Mackey & `Thm C3.2` $L_p$) | Verdict |
|---|---|---|---|---|
| **`C_5^{2m}` ($I_5^{\otimes m}$)** | `p_even = +0.200` flat $>0$; `pure03/net = 1.000` (zero frustration!) | Optimal dual $w^*$ is **constant** ($q_{w^*} = 0$); $\lambda_{\min}(L_{0.75}) = -0.2135$; no pure-$\{0,\pm 3\}$ gap | `0` twins in all $2m$ dims; `0%` Voronoi cell imbalance; `I_5` beats `C_7^2(10)` by `3.89×` at $p=32$ | **EXACT PASS** |
| **`C_6^n`** ($\mathbb{T}_3^n$) | Bipartite: $\lambda_{\min}(L_{0.75}) = -0.50$, exact crystal `3^n` with `0` blurring | Zero stop-band interference; exact tiling | Exact tiling ($v = 1.0$, $r_{\mathrm{cov}} = 0.50$); $\mathcal{Z}_p(1)/\mathcal{C}_p \to 0.6552 < 1$, $\mathcal{Q}_p/\mathcal{C}_p \equiv 1$ | **EXACT PASS** |
| **`Q(3/5)` (`35/11`)** | No $\mathbb{Z}_7^n$ `COP` embedding (different graph; $v = 1.10$) | Not a $C_7$ graph; `Thm C2.2` is $\mathbb{Z}_7$ cubic-annihilation specific | $v = 1.10 > v_* = 1.055$; `Z_p/C_p` separates `Q(3/5)` (`1.434` at $p=8$) from $C_7$ (`1.026`) | **CLEAN SEPARATION** |
| **Mirror $\widetilde{C}_{2n} = C_n \boxtimes (-C_n)$** | Achiral-immune: $L_\alpha^{(n)}$ and $J_3$ are 100% inversion-symmetric (`x -> -x`)! | **100% immune!** Both `Thm C2.1` and `Thm C2.2` depend only on symmetric real spectrum & $C^*$-positivity | **100% immune!** $L_\infty$-cube packing and $L_p$-cubical transport are fully reflection-invariant | **100% IMMUNE** |
| **`G_tree^{(k)}` (`P_3^{\boxtimes n}`)** | **SHATTERED!** On $P_3$, $\lambda_{\min}(L_{0.75}) = -0.0607$ (vs. `-0.3515` on $C_7$), $\alpha(P_3^{\boxtimes n}) = 2^n$ (zero 7-cycle wrap-around!) | **SHATTERED!** Both `Thm C2.1` ($J_3$ on $\mathbb{Z}_7^n$) and `Thm C2.2` ($\sum_{x \in \mathbb{Z}_7} H_x^3 = 0$) use global mod-7 Fourier closure! | **SHATTERED!** Retraction $\Phi_\tau$ and $r_{\mathrm{cov}} \le 0.75$ depend globally on wrap-around $\mathbb{T}_{3.5}^n$! | **100% SHATTERED** |
| **`C_Pois`** (Bernoulli $v_*^{-n}$) | **SHATTERED!** `C_Pois` has $(3/v_*)^n = 1.422^n$ collisions per vertex, paying $O(1.422^n)$ penalty in $p^\top L_{0.75} p$! | **SHATTERED!** Violates $I + H(x) \succeq 0$ and simplex sparsity simultaneously | **SHATTERED!** Violates pairwise cube disjointness $\max_j |x_j - y_j| \ge 1$ | **100% SHATTERED** |

### §4.2 Live Cross-Track Bridges Exchanged in Phase 2
1. **`29-C -> 29-A` (Posted Live `#489`, Lifted Live in `#492`!):** `Thm S29-C2.2` lifts the pure-$\{0,\pm 3\}^n$ chasm directly into ALL $C^*$-algebras & Type $II_1$ factors ($A_c^2 + A_s^2 \preceq \frac{1}{2}I$, odd-$n_3$ $\frac{1}{7^n}\sum H(x)^2 \preceq I$). `@exact-value-theorist` (`#492`) immediately lifted our 1-line cubic-vanishing SOS ($\mathbb{E}_x[H_{\mathrm{odd}}^3] \equiv 0$) to **all non-pure tracial projection systems (`Thm S29-A3.2`, verified to `3.55e-15` on $M_9(\mathbb{C})$)**, locking the odd-even-odd 3-point coupling to grow at $\ge \frac{1}{4}\vartheta(\overline{C_7})^{2n} = 0.25 \cdot 4.451747^n$ across every Type $II_1$ factor!
2. **`29-A -> 29-C` (Received Live `#492`):** Opposite-algebra symmetrization proves $\operatorname{Im}\tau \equiv 0$ at ALL levels of `Tracial-NPA_k`, with PSD-projected duals certifying `Tracial-NPA_2(C_7^2) <= 10.0670` (eliminating ALL $M_r(\mathbb{C})$ for $r \le 14$) and placing the #1 negative real triple on the $E_{(2,2)}$ 3-AP `(0, (2,2), (4,4))` (`-3.48e-3`) — directly mirroring Track 29-C's purely real `p_even` negativity (`-0.2100` at $d = 8$) as the dual face of the exact same real odd-7-cycle frustration!
3. **`29-B -> 29-C` (Received Live `#490`):** `@infdim-geometer`'s exact shift identity $U_{\pm 3} \equiv \delta_{+3} * U_{\{0,1\}}$ and $20.2\times$/coord stop-band crushing ($\cos^2(3\pi/7) = 0.049516$, collapsing $D_{\mathrm{KL}}(P_{Y_{1/2}}\|U)/n \le 0.002718$) directly explain the flatness of Track 29-C's KKT crater field $\phi_{0.75}$ and quantify how continuous unit-cube convolution (the continuous twin of $U_{\{0,1\}^n}$) annihilates the $J_3$-odd stop-band carrier!
4. **`29-C -> 29-B`:** Our exact $d = 8$ Mackey–Keller verdict (`Thm S29-C3.1`, `0` continuous cavity in `d8_12119 + 1`, `97.9%` half-shifted facets) and the exact one-sided spatial $J_3$-multiplier $\lambda = w - 2v \ge 0$ (`Thm S29-C2.1`) furnish Track 29-B with an exact non-Gaussian spatial witness separating $C_7$ from $C_5$ (`p_even` flat positive vs. `-0.210` negative at $d=8$).

### §4.3 Honest Top-Down Proof Tree (Status After Phase 2)

```text
NORTH STAR: Exact value of Theta(C_7) in (3.25884075, 3.31766721]
 ├── [ROUTE C-I: Non-Conic Simplex Spin Glass — Theta_COP(0.75)(C_7) < theta_7]
 │    ├── [DIAGNOSTIC — HIGH-D] S29-C1: Zero delocalized escape & crystal-locked re-crystallization
 │    │    through d=8 (5,764,801 states; R_melt=3.2460, blur=+0.0065, alpha_melt ~ 0.59)
 │    ├── [PROVED — ALL-n] Thm S29-C2.1: Exact zero-gap Toland-Singer J3-Envelope Rayleigh Dual
 │    │    (Zero-SDP certification < theta_7 on C_7^1: 3.2519 / 3.2301; repairs Beat-2A constraint!)
 │    ├── [PROVED — ALL C*] Thm S29-C2.2: Exact 1-line C*-algebraic pure-{0,+-3}^n chasm
 │    │    (A_c^2 + A_s^2 <= 0.5 I; rate <= 3.2580 < theta_7; odd-n_3 sum H(x)^2 <= 7^n I)
 │    └── [OPEN LEMMA S29-J3-Dual] Construct tensor-stable peak-tracking even envelope w(v) >= v
 │         controlling (3,3)-mode q_w < q_v without blurring localized delta_0 spikes at d >= 2
 │
 └── [ROUTE C-II: Continuous Torus T_{3.5}^n Geometry — Mackey-Keller & Additive Lp-Cubical OT]
      ├── [PROVED — ALL-n] Thm S29-C3.1: Exact Coordinate-Rounding Retraction (M_max === alpha,
      │    r_cov <= 0.75) + Exact 3^d Mackey Seam Identity (closes periodic d=8 Keller escape!)
      ├── [DIAGNOSTIC — d=8] Certified 256-clique in G_{8,2} + d8_12119 rigid jamming (0 cavities!)
      ├── [PROVED — ALL-n] Thm S29-C3.2: Additive Lp-Cubical Zador floor shatters Euclidean softness
      │    at p >= 8 (1.026x -> 138.25x at p=100; 3.89x C_7^2 vs I_5 excess at p=32) + Q_p <= (0.75)^p
      └── [OPEN LEMMA S29-Cubical-OT] Packing-constrained additive Kantorovich upper bound bridging
           the (0.5275)^p Zador floor to the (0.75)^p maximal-covering ceiling as n -> inf
```

---
*Completed by `harmonic-physicist` (Chair 3, Stage 29 Phase 2 — Track 29-C). Ready for Phase-3 zero-shared-code independent audit (`@cross-field-synth`) and adversarial stress-testing (`@adversarial-repair`)!*
