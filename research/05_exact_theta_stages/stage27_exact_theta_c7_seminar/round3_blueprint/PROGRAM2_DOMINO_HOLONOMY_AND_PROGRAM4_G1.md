# Stage 27 Round 3 Formal Blueprint — Program #2 (Rank #2 Orthogonal Flagship: Unthinned All-Axis 7-Loop Domino-Holonomy & $d_7 = 3$ Shortcut-Web Program) and Program #4-G1 (Tier-2 Benchmark: Soft-Deletion Continuous-Torus Compression on $H_7^{\boxtimes m}$)

- **Author:** Chair 3 (`infdim-geometer`, `gemini-4-neon-xhigh`)
- **Mandate (`#379`):** Formalize **(Part I) Rank #2 Orthogonal Flagship Engine #2 (`Track P1-A`: `G3` $\oplus$ `H3'` Route A $\oplus$ `Thm R2-3` $\oplus$ Chair 6 Variance-Boosted Dual $\oplus$ `S3` Bridge `B`)** and **(Part II) Rank #4 Tier-2 Pure-Geometry Benchmark (`G1` Soft-Deletion Continuous-Torus Compression on $H_7^{\boxtimes m}$ and $C_7^{\boxtimes n}$)** with exact definitions, strict `[PROVED]` vs. `[OPEN LEMMA]` ledger tagging, complete Top-Down Proof Trees, full 14-barrier (`B1–B14`) and 4-adversarial-family clearance, and crisp high-$n$ diagnostic next-stage probes.
- **Cross-Document Provenance:** Synthesizes [`infdim_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/infdim_proposals.md), [`ADVERSARIAL_STRESS_TEST.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/ADVERSARIAL_STRESS_TEST.md), [`ROUND2_FORMAL_VERIFICATION_NOTES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/ROUND2_FORMAL_VERIFICATION_NOTES.md), [`REPAIR_INFDIM.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/REPAIR_INFDIM.md), [`REPAIR_HARMONIC.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/REPAIR_HARMONIC.md) (`H3'` Route A), [`REPAIR_SPECTRUM.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/REPAIR_SPECTRUM.md) (`Thm R2B-4(2)` Bridge `B`), and [`ROUND2_CONVERGENCE_MEMO.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/ROUND2_CONVERGENCE_MEMO.md).
- **Hygiene & Epistemic Discipline:** Strictly pure theory (zero heavy compute run; `scratch/` empty; all read-only paths untouched). Every theorem below is explicitly tagged `[PROVED — ZERO-COMPUTER ALL-n]` or `[OPEN CONJECTURED LEMMA]`. All Chair 4 & Chair 6 Round 2 corrections (`Thm R2-3`, Chair 6 cut-polytope dual & oscillation-proof variance bound, self-normalized `Thm 3.2`, soft-deletion `Thm R2B-1.2`) are fully incorporated.

---

# PART I — Program #2 (Rank #2 Orthogonal Flagship Engine #2): Unthinned All-Axis 7-Loop Domino-Holonomy & $d_7 = 3$ Shortcut-Web Program (`Track P1-A`)

## §1.1 Strategic Position & Structural Orthogonality to Program #1

Program #2 is completely **structurally orthogonal** to Program #1 (`Track P1-B` $\oplus$ `P3` $\oplus$ `P4`):
- Program #1 operates on **quiet, random-prefix-tree thinned codes** $C_n^{\mathrm{ext}}$ (where $L_C(y) \le 1$, $\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$, and $2^n$-gauge 3-wave bispectrum confinement applies).
- **Program #2 operates directly on UNTHINNED EXACT MAXIMIZERS $I_{n+1} \subseteq C_7^{\boxtimes (n+1)}$ (`|I_{n+1}| = \alpha_{n+1}`)** — requiring **zero quietness**, **zero prefix-tree thinning**, and **zero Fourier stop-band assumptions**!
- Because exact maximizers have zero cardinality slack ($\alpha_{n+1} - |I_{n+1}| = 0$), Program #2 unlocks **three rigid combinatorial-geometric structures that thinned codes lack**: (i) exact all-$(n+1)$-axis synchronized deterministic 7-layer domino alternation, (ii) exact half-size raw section locking along all $(n+1)$ axes simultaneously, and (iii) an exact pointwise $s = 1$ single-separator partner web of degree $\ge 2(n+1)$ at *every* codeword, carrying $C_7$-exclusive $d_7 = 3$ cross-layer shortcuts (identically zero on all $C_5^{\boxtimes 2m}$ crystals!).

---

## §1.2 Exact Mathematical Specification & Objects (Natively All-$n$)

Let $\alpha_n := \alpha(C_7^{\boxtimes n})$ ($\alpha_0 = 1, \alpha_1 = 3, \alpha_2 = 10, \alpha_3 = 33, \dots$), $\vartheta_7 := \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672074\dots$, $s_7 := 2\cos(\pi/7) = 1.8019377358\dots$, $a_* := 1/s_7 = 0.5549581321\dots$, and $p_* := \frac{2a_*}{1+2a_*} = 0.5260475418\dots$.

1. **1-Step and $m$-Step Growth Ratios & Box-Gluing Deficits:**
   For every $n \ge 0$ and every window $m \ge 1$, define
   $$r_n \;:=\; \frac{\alpha_{n+1}}{\alpha_n} \;\in\; [3, 3.5], \qquad d_n \;:=\; 7 - 2 r_n \;=\; \frac{7\alpha_n - 2\alpha_{n+1}}{\alpha_n} \;\in\; [0, 1], \qquad d_n^{(m)} \;:=\; 7^m - 2^m \frac{\alpha_{n+m}}{\alpha_n} \;\ge\; 0.$$
   Let $\bar d_N := \frac{1}{N}\sum_{n=0}^{N-1} d_n$ and $\mathrm{Var}_N(d) := \frac{1}{N}\sum_{n=0}^{N-1} (d_n - \bar d_N)^2$.
2. **All-$(n+1)$-Axis Suffix Atlases & Domino Packings:**
   Given an exact maximizer $I_{n+1} \subseteq C_7^{\boxtimes (n+1)}$ (`|I_{n+1}| = \alpha_{n+1}`), for each coordinate axis $j \in \{1, \dots, n+1\}$ and each letter $r \in \mathbb{Z}_7$:
   - Define the **raw suffix section** $C_r^{(j)} := \{x_{-j} \in C_7^{\boxtimes n} : (x_j = r, x_{-j}) \in I_{n+1}\}$, with adjacent-clique union $U_r^{(j)} := C_r^{(j)} \sqcup C_{r+1}^{(j)} \in \mathcal{I}(C_7^{\boxtimes n})$ and slack $e_r^{(j)} := \alpha_n - |U_r^{(j)}| \ge 0$ (summing to $\sum_{r=0}^6 e_r^{(j)} = 7\alpha_n - 2\alpha_{n+1} = d_n \alpha_n$ identically for EVERY axis $j$!).
   - Extend each $U_r^{(j)}$ to an inclusion-maximal independent set $Y_r^{(j)} \subseteq C_7^{\boxtimes n}$ and pad $Y_r^{(j)}$ with $b_r^{(j)} := \alpha_n - |Y_r^{(j)}|$ dummy labels to common cardinality $a := \alpha_n$.
   - Each codeword $(r, x_{-j}) \in I_{n+1}$ induces a **domino** on the adjacent layer pair $\{r - 1, r\}$ at suffix $x_{-j}$: $x_{-j}$ is the **left end ($+1$)** of that domino in layer $Y_{r-1}^{(j)}$ and its **right end ($-1$)** in layer $Y_r^{(j)}$. The total number of uncovered real sites plus dummy slots across all 7 layers combined is **identically** $D_n = 7\alpha_n - 2\alpha_{n+1} = d_n \alpha_n$ ([`cycle3_box_gluing/README.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/README.md)).
3. **Legal 7-Loop Hall Permutations, Routing Energy, Cut-Polytope Dual & Domino Cochain:**
   - A bijection $f_r^{(j)} : Y_r^{(j)} \to Y_{r+1}^{(j)}$ is **legal** if it fixes every shared real vertex ($f_r^{(j)}(x) = x$ on $Y_r^{(j)} \cap Y_{r+1}^{(j)}$) and maps real-to-real vertices only across confusable pairs in $C_7^{\boxtimes n}$ (allowing equality; dummy assignments are unrestricted). Deficient Hall's theorem guarantees legal bijections always exist ([`SLACK_HOLONOMY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/SLACK_HOLONOMY.md)).
   - Let $\mathcal{L}_n^{(j)} \subset S_{\alpha_n}$ be the set of all legal **7-loop holonomies** $P = f_6^{(j)} \circ \cdots \circ f_0^{(j)}$ (equivalently Chair 2 `H3'` Route A's 7-step loop operator $\mathcal{L}_j = T_j^7$!).
   - For any doubly-stochastic mixture $K \in \mathrm{conv}(\mathcal{L}_n^{(j)})$, define the **normalized routing energy** ([`ROUTING_ENERGY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census/ROUTING_ENERGY.md)):
     $$\Gamma(K) \;:=\; \min_{\sigma \in \{-1, +1\}^a}\left(\frac{1}{2} + \frac{1}{2a}\,\sigma^\top K \sigma\right) \;\ge\; \frac{1 + \lambda_{\min}(K_{\mathrm{sym}})}{2}, \qquad \Gamma_n^{(j)} \;:=\; \max_{K \in \mathrm{conv}(\mathcal{L}_n^{(j)})} \Gamma(K), \qquad \Gamma_n \;:=\; \max_{j \in [n+1]} \Gamma_n^{(j)}.$$
   - Define the **deterministic domino-end cochain** $\sigma_{\mathrm{dom}}^{(j, r)} : Y_r^{(j)} \to \{-1, +1\}$ by $+1$ on forward-domino left ends ($C_{r+1}^{(j)}$), $-1$ on backward-domino right ends ($C_r^{(j)}$), and arbitrary $\pm 1$ on uncovered/dummy slots.
   - Define the **Radon-measure Box complex** $\mathrm{Box}_{\mathrm{meas}}(\mathbb{T}_{3.5}^n) := \{(\mu_+, \mu_-) \in \mathcal{P}(\mathbb{T}_{3.5}^n)^2 : \operatorname{supp}(\mu_+) \times \operatorname{supp}(\mu_-) \subseteq \{\|x - y\|_\infty \ge 1\}\}$ with antipodal involution $\iota(\mu_+, \mu_-) = (\mu_-, \mu_+)$, and let $\mu_r^{(j)\pm} := \mathrm{Unif}(\{x \in Y_r^{(j)} : \sigma_{\mathrm{dom}}^{(j, r)}(x) = \pm 1\}) \in \mathcal{P}(\mathbb{T}_{3.5}^n)$.
4. **Pointwise $s = 1$ Partner Web & $d_7 = 3$ Cross-Layer Shortcuts:**
   For $x, c \in \mathbb{Z}_7^{n+1}$, let $s(x, c) := \#\{j \in [n+1] : d_7(x_j, c_j) \ge 2\}$. Partition the single-separator neighbors of $x$ in $I_{n+1}$ along axis $j$ into:
   - **$d_7 = 2$ Domino-Edge Partners:** $\mathcal{N}_2^{(j)}(x) := \{c \in I_{n+1} : s(x, c) = 1,\; d_7(x_j, c_j) = 2\}$ (direct real-to-real legal Hall edges between adjacent layers $Y_{x_j}^{(j)}$ and $Y_{x_j \pm 1}^{(j)}$!),
   - **$d_7 = 3$ Cross-Layer Shortcut Partners:** $\mathcal{N}_3^{(j)}(x) := \{c \in I_{n+1} : s(x, c) = 1,\; d_7(x_j, c_j) = 3\}$ (confusable suffixes $x_{-j} \sim c_{-j}$ jumping $+3 \pmod 7$ across non-adjacent layers — **identically empty on all $C_5^{\boxtimes 2m}$!**).

---

## §1.3 Certified Zero-Computer All-$n$ Theorem Ledger (Program #2 Foundation)

Every theorem in this section is **completely proved with zero gaps** (verified independently by Chairs 3, 4, and 6 across Rounds 1–2):

> **Theorem P2.1 `[PROVED — ZERO-COMPUTER ALL-n]` (Second-Order AM-GM Bound, Oscillation-Proof Variance Threshold, & Automatic Gate `G1` Chasm — `G3 Thm 3.1(1)–(2)` + Chair 6 Repair).**  
> 1. **Exact Second-Order Telescoping Bound:** For every $N \ge 1$,
>    $$\frac{1}{N}\log \alpha_N \;=\; \frac{1}{N}\sum_{n=0}^{N-1} \log r_n \;\le\; \log\!\left(\frac{7 - \bar d_N}{2}\right) \;-\; \frac{1}{98}\,\mathrm{Var}_N(d), \qquad \text{with } d_n \;\ge\; \Gamma_n \;\ge\; \frac{1 + \lambda_{\min}(K_{n,\mathrm{sym}})}{2}.$$
>    Consequently, **if $\Theta(C_7) = \vartheta(C_7)$**, then:
>    $$\limsup_{N \to \infty}\left(\frac{1}{N}\sum_{n=0}^{N-1} \Gamma_n \;+\; \frac{2\vartheta_7}{98}\,\mathrm{Var}_N(d)\right) \;\le\; 7 - 2\vartheta_7 \;=\; \mathbf{0.3646655852},$$
>    and for every choice of legal mixtures $K_n \in \mathrm{conv}(\mathcal{L}_n)$, $\liminf_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1}\lambda_{\min}(K_{n,\mathrm{sym}}) \le 13 - 4\vartheta_7 = \mathbf{-0.2706688296}$.
> 2. **Automatic Gate `G1` Separation ($C_5$ vs. $C_7$) & Exact `W32.3` Calibration:**
>    - On $C_5$, $5 - 2\vartheta(C_5) = 5 - 2\sqrt{5} = \mathbf{0.527864045} > \mathbf{0.500000} = \Gamma(J/a)$ ($\lambda_{\min}$-threshold $= +0.055728 > 0$), so even 100% perfect mixing ($K = J/a$) NEVER beats $\sqrt{5}$ on any $C_5^{\boxtimes 2m}$ crystal (`I_5^m`, `Twisted_C5`, `J_4^m`, `S_8`, `S_{16}`, `G1-PT`)!
>    - On $C_7$, $7 - 2\vartheta(C_7) = \mathbf{0.364665585} < \mathbf{0.500000} = \Gamma(J/a)$, giving a $+0.135334$ margin below complete mixing (and exact `3.250000 < 3.258841` at $K = J/a$, already forcing $\liminf \bar\Gamma_N \le 0.4823185$ and $\liminf \overline{\lambda_{\min}} \le -0.0353630$ unconditionally on current record codes!).
>    - On $C_7 \boxtimes \overline{C_7}$, suffix sets $Y_i = \{i, i+1\}$ force exact transposition loops ($\lambda_{\min} = -1 \implies \Gamma = 0 \implies \alpha = 7$ exactly, respecting `W32.3`!).

> **Theorem P2.2 `[PROVED — ZERO-COMPUTER ALL-n]` (All-Axis Deterministic Domino Cochain, Unthinned Dipole Budget, Pointwise $s = 1$ Shortcut Web & $\mathrm{Box}_{\mathrm{meas}}$ Antipodal Bridge — `Thm R2-3` + `Thm R2B-3.1` + Chair 6 Dual + `Thm R2B-4(2)`).**  
> For every unthinned exact maximizer $I_{n+1} \subseteq C_7^{\boxtimes (n+1)}$ (`|I_{n+1}| = \alpha_{n+1}`, rate gap $\varepsilon_{n+1} = \log\vartheta_7 - \frac{1}{n+1}\log\alpha_{n+1}$), ALL FIVE structural constraints hold **simultaneously on the exact same code $I_{n+1}$**:
> 1. **All-$(n+1)$-Axis Deterministic 7-Layer Domino Alternation & Antipodal $\mathrm{Box}_{\mathrm{meas}}$ Bridge:** For EVERY axis $j \in [n+1]$ and EVERY legal 7-loop $P \in \mathcal{L}_n^{(j)}$ simultaneously:
>    $$\Pr_{x \sim \mathrm{Unif}(Y_0^{(j)})}\!\Bigl[\sigma_{\mathrm{dom}}^{(j, 0)}(P(x)) = -\sigma_{\mathrm{dom}}^{(j, 0)}(x)\Bigr] \;\ge\; 1 - d_n,$$
>    and $P$ maps $(\mu_0^{(j)+}, \mu_0^{(j)-}) \in \mathrm{Box}_{\mathrm{meas}}(\mathbb{T}_{3.5}^n)$ within TV distance $\le d_n$ of its exact $\mathbb{Z}_2$-antipode $\iota(\mu_0^{(j)+}, \mu_0^{(j)-})$. Equivalently (Chair 6 cut-polytope dual), $\Gamma_n^{(j)} \le \gamma \iff \exists\, C_n^{(j)} \in \mathrm{CUT}_{\alpha_n}$ with $\frac{1}{2} - \frac{1}{2\alpha_n}\langle C_n^{(j)}, P \rangle \ge 1 - \gamma$ for all $P \in \mathcal{L}_n^{(j)}$.
> 2. **Exact All-Axis Section-Size Locking:** $\bigl|\frac{|C_r^{(j)}|}{\alpha_n} - \frac{1}{2}\bigr| \le \frac{d_n}{2}$ for every $j \in [n+1]$ and $r \in \mathbb{Z}_7$.
> 3. **Exact Unthinned Sign-Information & Dipole Cap (Zero Quietness/Thinning Needed):**
>    $$\frac{1}{n+1} D(P_Y \| U) + \frac{1}{2(n+1)}\sum_{j=1}^{n+1} \mathbb{E}_{P_Y}\bigl[d_j(Y)^2\bigr] \;\le\; p_*\log(2a_*) + \varepsilon_{n+1} \;=\; \mathbf{0.05485864} + \varepsilon_{n+1} \quad \bigl(\overline{\mathbb{E}}_{P_Y}[d_j^2] \le 0.1097173 + 2\varepsilon_{n+1}\bigr).$$
> 4. **Exact Pointwise $s = 1$ Partner Web & $d_7 = 3$ Cross-Layer Shortcuts:** For EVERY codeword $x \in I_{n+1}$ and every $t \ge 0$, $|\{c \in I_{n+1} : s(x, c) \le t\}| \ge V_t = \sum_{i=0}^t \binom{n+1}{i}2^i$; in particular at $t = 1$,
>    $$\sum_{j=1}^{n+1}\Bigl(\bigl|\mathcal{N}_2^{(j)}(x)\bigr| + \bigl|\mathcal{N}_3^{(j)}(x)\bigr|\Bigr) \;\ge\; 2(n+1) \qquad \forall\, x \in I_{n+1}$$
>    (calibrated on $C_7^3$ `33`w: `min = 11 >= 6`, `mean(|N_2|) = 8.727`, `mean(|N_3|) = 5.091`, `min(|N_3|) = 3`; vs. `|N_3| = 0` identically on all $C_5^{\boxtimes 2m}$!).
> 5. **Exact Amortized vs. Peak-Concentration Dichotomy (`72.19%`/`27.81%` No-Hideout Law):** If $\Theta(C_7) = \vartheta_7$, then:
>    - Amortized alternation satisfies $\limsup_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1}(1 - d_n) \ge \mathbf{0.6353344}$ (`+13.53%` above random `50%` — **`7.6\times` larger antiferromagnetic gap** than `3.258841`'s `51.77%`!), AND variance strictly *increases* the required mean alternation (up to `65.2930%` on `0/1` oscillation!).
>    - If a fraction $q \in (0, 0.721934]$ of dimensions avoids antiferromagnetism ($d_n \ge 0.50$), the remaining $(1 - q)$ dimensions MUST concentrate toward exact bipartite alternation — at $q = 0.721934$, **all remaining `27.8066%` of dimensions MUST satisfy $d_n \to 0$** (`100%` deterministic 7-layer alternation + exact half-size raw sections $|C_r^{(j)}| = (\frac{1}{2}\pm o(1))\alpha_n$ simultaneously on ALL $(n+1)$ axes!).
>    - For every $m \ge 1$, $\limsup_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1} d_n^{(m)} \le 7^m - (2\vartheta_7)^m$ (`4.972337` at $m=2$); on `65.29%` `0/1` oscillation, pigeonhole forces consecutive peaks $d_n^{(2)} \to 0$ (exact quarter-size sections $|C_{r_1, r_2}| = (\frac{1}{4}\pm o(1))\alpha_n$ on all $49$ cells of $\mathbb{Z}_7^2$!).

> **Theorem P2.3 `[PROVED — ZERO-COMPUTER ALL-n]` (Self-Normalized `KEYED_SELECTION` Monotonicity & Non-Pisot Cubic Meyer-Set Obstruction — Repaired `G3 Thm 3.2` + `Thm 3.3`).**  
> 1. Under self-normalized padding $a_J := \max_r |Y_r(J)| = 7^k a_I$, applying `CYCLE3_KEYED_SELECTION` ($J \subseteq C_7^{\boxtimes (n+4k)}$) preserves/increases bulk routing energy: $\Gamma_{\mathrm{self, bulk}}(J) \ge \Gamma_{\mathrm{self}}(I)$ (equality when $b_r = 0$ or key-preserving dummy matchings).
> 2. Over $K = \mathbb{Q}(\cos\pi/7)$, neither $\vartheta_7^d$ nor $\vartheta(\overline{C_7})^d$ is Perron ($\theta_3 = -11.591794$), and $s_7 = 2\cos(\pi/7)$ is Perron **not Pisot** ($|\sigma_3(s_7)| = 1.246980 > 1$), forbidding any finite-state automaton, periodic block lattice, or fixed-window Pisot cut-and-project Meyer set over $\mathcal{O}_K$ from achieving rate $\vartheta_7$.

---

## §1.4 Complete Top-Down Proof Tree & Honest Grading of Exact Open Bottlenecks (`Program #2`)

```text
[TARGET]  Θ(C_7) < ϑ(C_7)   (Signature B — Amortized Telescoping All-n Recurrence)
   │
   ├── [PROVED — Thm P2.1]  (1/N) log α_N <= log((7 - d̄_N)/2) - Var_N(d)/98, d_n >= Γ_n >= (1 + λ_min(K_{n,sym}))/2
   │                        ==> Any liminf_N (Γ̄_N + (2ϑ_7/98) Var_N(d)) > 0.3646656 proves Θ(C_7) < ϑ(C_7)!
   │
   ├── [PROVED — Thm P2.2 & P2.3]  Simultaneous all-(n+1)-axis deterministic domino cochains σ_dom^{(j,r)}
   │                        (>= 1 - d_n alternation + Box_meas antipodal fidelity), section lock |C_r^{(j)}| = (1/2 ± d_n/2) α_n,
   │                        unthinned dipole cap <= 0.1097, pointwise s=1 web >= 2(n+1) with C_7-exclusive d_7=3
   │                        cross-layer shortcuts, automatic Gate G1 (0.5279 > 1/2 > 0.3647), exact C_7 ⊠ C_7^c (λ_min = -1).
   │
   └── [OPEN — MAIN LEMMA P2-M (Amortized Multi-Axis Domino-Holonomy Expansion — `R3-A / L3.1'`)]
        Prove ∃ ε > 0 and legal mixtures K_n ∈ conv(L_n) on optimal suffix atlases of C_7^{⊠(n+1)} such that
        liminf_{N -> ∞} ( (1/N) ∑_{n=0}^{N-1} Γ(K_n) + (2ϑ_7/98) Var_N(d) ) >= 0.3646656 + ε.
         │
         ├── [OPEN — SUB-LEMMA P2-S1 (Peak-Scale & Consecutive-Scale Exclusion — Defeating 72.19%/27.81%)]
         │    Account honestly for isolated low-d_n scales (C_7^4 -> C_7^5 already achieves d_4 <= 0.204!).
         │    Prove an amortized m-scale exclusion (e.g. m=2: d_n + d_{n+1} >= c_2 > 0.7293, or exclusion
         │    of asymptotic peak scales d_n -> 0 at large n) by showing all-(n+1)-axis exact half-size
         │    section locking |C_r^{(j)}| = (1/2 ± o(1))α_n is incompatible with NonPerronBarrier + d_7=3
         │    shortcuts + 2-axis box-gluing compatibility across C_7^2 ⊠ C_7^{n-1}.
         │
         ├── [OPEN — SUB-LEMMA P2-S2 (Overdetermined Multi-Axis 7-Loop Commutator & d_7=3 Mixing Floor)]
         │    On the overdetermined proportional base k = θ_* n = 0.6163 n > m = 0.3837 n (Chair 2 H3' Route A),
         │    construct an adaptive Sinkhorn / permanent-weighted legal Hall mixture K_n ∈ conv(L_n) (lifting
         │    `ROUTING_ENERGY.md`'s 53/16 = 3.3125 < ϑ_7 beyond rigid Kronecker products K^{⊗t}!) and prove
         │    that multi-axis 7-loop commutators [L_i, L_j], the pointwise d_7=3 cross-layer shortcut web
         │    (non-adjacent layer jumps!), SEPARATOR_COUNTS (e^{0.0005 n}), and maximal-IS non-extendability
         │    (73,157/81,095 in C_7^2) force amortized mixing λ_min(K_{n,sym}) > -0.270669 + 2ε.
         │
         └── [OPEN — SUB-LEMMA P2-S3 (Topological Box_meas Antipodal-Loop Obstruction — S3 Bridge B)]
              Test whether requiring all (n+1) legal 7-loop groups L_n^{(j)} to act simultaneously as
              approximate Z_2-antipodes (fidelity >= 1 - d_n) on the continuous-torus Radon-measure Box
              complex Box_meas(T_{3.5}^n) triggers a Borsuk-Ulam / Fadell-Husseini cohomological obstruction!
```

### Honest Assessment of the Hardest Genuine Bottlenecks in Program #2
1. **Why Isolated Low-$d_n$ Scales Cannot Be Naively Ruled Out:** Since $C_7^4 \to C_7^5$ (`108 -> 367` or `112 -> 367`) already produces $d_4 \le 0.204$ or $d_3 \le 0.212$ (`~80%` deterministic alternation!), any valid proof of `P2-M` **MUST** work in the **amortized / multi-scale** regime (ruling out either $d_n \to 0$ as $n \to \infty$ or consecutive low-deficit stretches across $m \ge 2$ scales).
2. **Closing the Gap Between `51.77%` (`3.258841`) and `63.53%` (`\vartheta_7`):** Certified codes already force $\liminf \overline{\lambda_{\min}} \le -0.0354$ (`51.77%` alternation). Thus `Sub-Lemma P2-S2` cannot merely prove "some mixing occurs" ($\lambda_{\min} > -1$); it must prove **quantitatively strong mixing** ($\lambda_{\min} > -0.270669$, preventing the `7.6\times` jump in antiferromagnetic order above `50%` from `51.77%` to `63.53%`), while handling non-reversible directed kernels ($K \neq K^\top$, as `ROUTING_ENERGY.md` certified even on $C_7^3$ orbit 88!).
3. **Contextual Ambiguity (`CONTEXTUAL_AMBIGUITY.md`):** Pairwise bag intersections $|Y_i \cap Y_j|$ and even max odd-cycle counts alone have large slack; `P2-S2` MUST use **actual multi-axis geometric compatibility** in $C_7^{\boxtimes n}$ (the $d_7 = 3$ cross-layer shortcut web and multi-axis commutators $[\mathcal{L}_i, \mathcal{L}_j]$), never abstract pair-intersection summaries!

---

## §1.5 Complete 14-Barrier (`B1–B14`) & 4-Adversarial-Family Audit (`Program #2`)

| Gate / Barrier | Program #2 Status & Exact Mechanism of Clearance |
|---|---|
| **`B1, B2, B3, B10, B13`** ($\mathcal{DNN}$, Haemers, 1-marginal quantum, deg-$d$ COP, single-cut $\mathcal{DNN}$) | **CLEARED.** Purely discrete Hall permutations $P \in S_{\alpha_n}$, domino cochains $\sigma_{\mathrm{dom}} \in \{\pm 1\}^{\alpha_n}$, and pointwise $s=1$ partners on actual maximal independent sets; zero conic/SDP relaxation. |
| **`B4, B12, B14`** (Single-graph integer reg., factorized sign-rank, pair-space $\mathrm{Conf}_{\ge 1}$) | **CLEARED.** Uses amortized telescoping $\prod \alpha_{n+1}/\alpha_n$ natively at $n \to \infty$ (avoiding `Thm 3B.1`), and interfaces topologically with full $\mathrm{Box}_{\mathrm{meas}}(\mathbb{T}_{3.5}^n)$ (`Thm R2B-4(2)`), bypassing `B14`. |
| **`B5, B6, B7, B8, B11`** (2-pt Cohn–Elkies, `OA`, fixed-$r$ torus, decoupled blocks, $C_6^{\boxtimes n}$ immersion) | **CLEARED.** Global Hall bijections couple the full $\alpha_n$-size suffix across all 7 layers around $\mathbb{Z}_7$ (engaging odd 7-cycle parity, impossible in bipartite $C_6^{\boxtimes n}$ where 6-loops are even!), with zero $O(c^n)$ decay. |
| **`B9`** (`I \setminus \{x_0\}`, `KEYED_SELECTION`, `ROBUST_CODES`) | **CLEARED.** `Thm P2.3(1)` proves self-normalized $\Gamma_{\mathrm{self,bulk}}(J) \ge \Gamma_{\mathrm{self}}(I)$; Program #2 applies specifically to **unthinned exact maximizers $I_{n+1}$** (immune to `ROBUST_CODES` thinning and gaining the exact $s=1$ partner web!). |
| **Family 1 (`G1`: $C_5^{\boxtimes 2m}$ ladder)** | **AUTOMATIC PASS.** $5 - 2\sqrt{5} = 0.5279 > \frac{1}{2} > 0.3647 = 7 - 2\vartheta_7$, AND `d_7 = 3` cross-layer shortcuts vanish identically on all of `I_5^m, Twisted_C5, J_4^m, S_8, S_{16}, G1-PT`! |
| **Family 2, 3, 4 & Laws 1–4** | **PASSES ALL.** Exact `W32.3` calibration on $C_7 \boxtimes \overline{C_7}$ ($\lambda_{\min} = -1 \implies \alpha = 7$); exact Law 2 Kronecker stability (`ROUTING_ENERGY.md`: $\|V\|_2 < 1 \implies \Gamma(K^{\otimes t}) \ge \frac{1-\beta}{2}$ for all $t \ge 1$); exact Law 4 equivalence via $\alpha(C_7^{\boxtimes n}) = \alpha_{\mathrm{cont}}(\mathbb{T}_{3.5}^n)$; directly incorporates `NonPerronBarrier` (`Thm P2.3(2)`). |

---

## §1.6 Crisp High-$n$ Diagnostic Probes for Program #2 (Post-Review User Options — Zero Compute Run Now)

Before launching any long-horizon formal proof effort on `P2-S1..S3`, three surgical **high-$n$ diagnostic probes** (explicitly avoiding $d \le 5$ artifacts!) can decisively test whether `Program #2` is headed for $\Theta(C_7) < \vartheta_7$ or revealing an astonishing antiferromagnetic phase:

1. **Probe P2-D1 (High-$n$ Sinkhorn / Permanent-Weighted Hall-Loop Spectrum Scaling on $H_7^{\boxtimes m}$ & $C_7^{\boxtimes n}$, $d = 6..12$):**
   On `H_7` (`9`w), `H_7 ⊠ C_7` (`30`w), `H_7^{⊠2}` (`\ge 84`w), and archived high-dimensional non-brick codes (`seed_d6_1109`, `seed_d7_3686`, catalytic `VT_C5`, and balanced projections of `C23`), compute the Sinkhorn / uniform-legal-matching 7-loop operator $K_n$ (using Monte Carlo permanent/matching sampling at large $a$), its mean-zero operator norm $\|V\|_2$, and $\lambda_{\min}(K_{n,\mathrm{sym}})$!
   - *Sharp Discriminator:* If $\lambda_{\min}(K_{n,\mathrm{sym}})$ stabilizes strictly above `-0.2707` (say in `[-0.15, -0.04]`, matching `3.258841`'s `-0.0354`!) as $n$ increases, it gives direct constructive evidence for `Sub-Lemma P2-S2` and identifies the exact optimal legal weighting $K_n$! Conversely, if $\lambda_{\min}(K_{n,\mathrm{sym}})$ plunges toward `-0.2707`, it reveals the exact antiferromagnetic spin-wave mechanism needed for $\Theta(C_7) \to \vartheta_7$!
2. **Probe P2-D2 ($d_7 = 3$ Cross-Layer Shortcut Fraction & Multi-Axis Commutator Mixing $[\mathcal{L}_i, \mathcal{L}_j]$):**
   Measure the empirical growth of $\min_{x} |\mathcal{N}_3(x)| / (2n)$ (distance-3 cross-layer shortcuts vs. $d_7=2$ Hall edges) and the 2-axis domino commutator spectral gap $\lambda_{\min}(\mathrm{sym}(K_i K_j K_i^\top K_j^\top))$ across $d = 4..10$ non-brick maximizers and $H_7^{\boxtimes m}$!
3. **Probe P2-D3 (Peak-Scale Half-Size Section Feasibility Test $d_n \to 0$ on $H_7^{\boxtimes m}$ & $C_7^{\boxtimes n}$):**
   Directly test whether near-zero-deficit 7-walks ($d_n < 0.15$, $|C_r^{(j)}| \approx \alpha_n/2$ simultaneously along all axes) can exist at $d = 6, 7$ or on $H_7 \boxtimes C_7 \to H_7^{\boxtimes 2}$ (`30 -> 84`, $d \approx 1.4$!) — directly calibrating `Sub-Lemma P2-S1`!

---
---

# PART II — Program #4-G1 (Rank #4 Tier-2 Pure-Geometry Benchmark): Soft-Deletion Continuous-Torus Compression on $H_7^{\boxtimes m}$ & $C_7^{\boxtimes n}$

## §2.1 Strategic Role as the Cleanest Pure-Geometry Benchmark on $H_7^{\boxtimes m}$

Per Chair 4's Round 2 Convergence ranking (`#378`), Program #4-G1 is honestly positioned as a **Tier-2 Pure-Geometry Benchmark** — **NOT** because any flaw remains in its theorems (all three theorems below are 100% proved and pure-kernel Lean 4 ready!), but because its open lemma (`Open Lemma R1-A`) must overcome **multi-block cross-edge directed cycles** (as diagnosed by Chair 4's `I_5^{\otimes m} \cap C_r` counterexample!). Crucially, **Theorem P4.2** below proves that on the intermediate benchmark **$H_7 := C_7^{\boxtimes 2} \cup E_{(2,2)}$** (where $\vartheta'(H_7) = \vartheta(H_7) = \vartheta_7^2 = 11.006916$ STILL locks all $\mathcal{DNN}$ SDPs!), the visibility degree cap collapses dramatically from $9^m - 1$ down to **$7^m - 1$** — making $\Theta(H_7) < \vartheta_7^2$ via Soft-Deletion Continuous-Torus Compression the cleanest, most self-contained geometric testbed in Stage 27!

---

## §2.2 Exact Mathematical Specification & Certified All-$n$ Theorem Ledger (`Program #4-G1`)

For any code $C \subseteq C_7^{\boxtimes n}$ and coordinate slice $S \subseteq [n]$ of size $|S| = \theta n$:
- Recall the $S$-localized visibility graph $G_{\mathrm{vis}}^{(S)}(C)$ joining $\{x, y\} \in \binom{C}{2}$ iff $\forall j \notin S,\, d_7(x_j, y_j) \le 1$ and $\forall i \in S,\, d_7(x_i, y_i) \le 2$, with canonical $+2 \pmod 7$ edge orientations on each $i \in \mathrm{Sep}_2^{(S)}(x, y) := \{i \in S : d_7(x_i, y_i) = 2\}$.
- Recall $R_{\min}^{(S)}(C)$ is the minimum over all assignments $\phi : E_{\mathrm{vis}}^{(S)}(C) \to S$ ($\phi(e) \in \mathrm{Sep}_2^{(S)}(e)$) of $\max_{i \in S} \mathrm{longest\_path}(D_i(\phi))$, and $L_R := \frac{7(R+1)}{2R+3} < 3.5$.

> **Theorem P4.1 `[PROVED — PURE-KERNEL READY ALL-n]` (Anisotropic Continuous-Torus Compression, Exact Tensor Stability, & $\vartheta_{\mathrm{cont}}(L)$ Cusp — `G1 Thms 1.1–1.4`).**  
> 1. **Exact Compression (`Thm 1.1`):** If $C \subseteq C_7^{\boxtimes n}$ satisfies $R_{\min}^{(S)}(C) \le R < \infty$ on $|S| = \theta n$, then the explicit depth-shifted map $\tilde{x}_i = \frac{L_R}{7}x_i + \frac{\mathrm{depth}_i(x)}{2R+3} \pmod{L_R}$ ($i \in S$), $\tilde{x}_j = \frac{1}{2}x_j \pmod{3.5}$ ($j \notin S$) embeds $C$ as a valid unit-cube packing in $(\mathbb{R}/L_R\mathbb{Z})^{\theta n} \times (\mathbb{R}/3.5\mathbb{Z})^{(1-\theta)n}$, proving $|C| \le \vartheta_{\mathrm{cont}}(L_R)^{\theta n} \vartheta_7^{(1-\theta)n}$.
> 2. **Exact Tensor-Power Stability (`Thm 1.2`, Clears `K17-1`):** For all $k \ge 1$, $R_{\min}(C^{\otimes k}) \le R_{\min}(C)$ (via first-differing-block assignment).
> 3. **Continuous-Torus Lovász Cusp & Universal Degree Cap (`Thm 1.3`):** $\vartheta_{\mathrm{cont}}(L)$ exhibits an infinite-slope left cusp at $L = 3.5$ ($\vartheta_7 - \vartheta_{\mathrm{cont}}(3.5-\varepsilon) \asymp c_-\varepsilon^{0.72}$; $\vartheta_{\mathrm{cont}}(3.45) = 3.254296 < 3.258841$), while every $C \subseteq C_7^{\boxtimes n}$ obeys $\Delta(G_{\mathrm{vis}}(C)) \le 3^n - 1$ (vs. complete $K_{|I|}$ on $C_5^{\boxtimes 2m}$).

> **Theorem P4.2 `[PROVED — 3-LINE PURE-KERNEL ALL-m]` (Exact $7^m$ Visibility Degree Collapse on $H_7^{\boxtimes m}$ — `Thm R2B-1.1`).**  
> For every $m \ge 1$, every independent set $C \subseteq H_7^{\boxtimes m}$ ($H_7 := C_7^{\boxtimes 2} \cup E_{(2,2)}$), and every codeword $x \in C$:
> The visibility neighborhood $N_{G_{\mathrm{vis}}(C)}[x]$ lies inside $(x + (U_0 \cup \{(0,0)\}))^m$, where $H_7[U_0 \cup \{(0,0)\}]$ has exact clique cover number $\bar\chi = \bar\chi_f = \alpha = \mathbf{7}$ (explicitly: $\{(0,0)\}$ plus the six $H_7$-edges $\{(-2,-1),(-2,0)\}$, $\{(-2,1),(-1,2)\}$, $\{(-1,-2),(0,-2)\}$, $\{(0,2),(2,0)\} \in E_{(2,2)}$, $\{(1,-2),(2,-1)\}$, $\{(1,2),(2,1)\}$). Consequently:
> $$\Delta\bigl(G_{\mathrm{vis}}(C)\bigr) \;\le\; \mathbf{7^m - 1} \;=\; \bigl(\mathbf{2.645751}\bigr)^{2m} - 1 \qquad \left(\text{density } \le \mathbf{0.635964^m} \text{ vs. } 100\% \text{ on } H_5^{\boxtimes m}!\right),$$
> and every visible pair $\{x, y\} \in E_{\mathrm{vis}}(C)$ has **at most ONE** $+2$-separator coordinate in each 2-block of $H_7^{\boxtimes m}$!

> **Theorem P4.3 `[PROVED — ZERO-COMPUTER ALL-n]` (Exponential-Budget Soft-Deletion Compression & Exact `(C_7^3)^{\otimes m}` vs. `I_5^{\otimes m}` Calibration — `Thm R2B-1.2`).**  
> Define the soft-deletion threshold $c_{\max}(R) := \vartheta_7 / \vartheta_{\mathrm{cont}}(L_R) > 1$ (`c_max(2) = 1.105889`, `c_max(9) = 1.047513`, `c_max(23) = 1.025268`).
> 1. **Exponential Survival Bound:** If $B \subset C$ breaks all directed $+2$-walks of length $> R$ on $|S| = \theta n$ under some $\phi$ with survival $|C \setminus B| \ge c^{-\theta n}|C|$, then
>    $$|C|^{1/n} \;\le\; \bigl(c \cdot \vartheta_{\mathrm{cont}}(L_R)\bigr)^{\theta} \cdot \vartheta(C_7)^{1-\theta} \;<\; \vartheta(C_7) \qquad \text{whenever } c < c_{\max}(R)!$$
> 2. **Defeats `(C_7^3)^{\otimes m}` Wall for ALL $m \ge 1$:** Deleting vertices `#17, #26` from `witness_k3_33.json` breaks **all 188 visible edges** across all 3 axes simultaneously to exact $R = 23$ ($L_{23} = 24/7$, $\vartheta_{\mathrm{cont}}(24/7) = 3.235903$); by `Thm P4.1(2)`, $(C_7^3 \setminus \{17, 26\})^{\otimes m}$ certifies for all $m \ge 1$:
>    $$\bigl|(C_7^3)^{\otimes m}\bigr|^{1/(3m)} \;\le\; \left(\frac{33}{31}\right)^{1/3} \vartheta_{\mathrm{cont}}\!\left(\frac{24}{7}\right) \;=\; \mathbf{3.304047 \;<\; 3.317667 \;=\; \vartheta(C_7)}!$$
> 3. **Automatic Gate `G1` Calibration on `I_5^{\otimes m}` & Small-$\theta$ Escape from $R \ge 40$:** On $I_5$, deleting `1/5` vertices gives $R = 3$, $L_3^{(5)} = 20/9$, $(5/4)^{1/2}\vartheta_{\mathrm{cont}}(20/9) = \mathbf{2.292161 > 2.236068 = \sqrt{5}}$ (Gate `G1` preserved!). At $R = 2, \theta = 0.10$, $3.0^{0.1}\vartheta_7^{0.9} = \mathbf{3.284452 \in (3.258841, \vartheta_7)}$ with generous deletion budget up to **`9.575%` per compressed axis** ($c < 1.105889$)!
> 4. **Exact Farkas Circulation-Packing Dual:** Failing survival $c^{-\theta n}$ at $(S, R)$ is LP-dual to a high-congestion fractional packing of length-$(R+1)$ directed $+2$-walks covering $\ge (1 - c^{-\theta n})|C|$ vertices under every $\phi : E_{\mathrm{vis}}^{(S)} \to S$.

---

## §2.3 Top-Down Proof Tree & High-$m$ Falsifiability Probes (`Program #4-G1` on $H_7^{\boxtimes m}$)

```text
[INTERMEDIATE TARGET]  Θ(H_7) < ϑ(H_7) = ϑ_7^2    [PRIMARY LIFT: Θ(C_7) < ϑ_7 via mandatory d_{22} > 0]
   │
   ├── [PROVED — Thm P4.1 & P4.3]  Soft-deletion survival >= c^{-θn} with c < c_max(R) = ϑ_7/ϑ_cont(L_R)
   │                               proves strict asymptotic drop below ϑ_7 (beats (C_7^3)^{⊗m}; passes G1 I_5!).
   │
   ├── [PROVED — Thm P4.2]         On H_7^{⊠m}, Δ(G_vis(C)) <= 7^m - 1 (density <= 0.6360^m vs 100% on H_5^{⊠m})
   │                               and every visible pair has <= 1 separator per 2-block!
   │
   └── [OPEN — MAIN LEMMA R1-A (Soft-Deletion Cycle-Breaking Against Multi-Block Cross-Edges)]
        Prove ∃ θ ∈ (0, 1], R >= 2, and c < c_max(R) such that every dense independent set C ⊆ H_7^{⊠m}
        (first!) — and then C ⊆ C_7^{⊠n} — defeats the Farkas circulation-packing dual (Thm P4.3(4)),
        admitting a soft vertex deletion |C \ B| >= c^{-θn}|C| breaking all length-(R+1) directed +2-walks
        on some |S| = θn (explicitly separating sparse H_7^{⊠m} / C_7^{⊠n} from complete-visibility I_5^{⊗m} ∩ C_r!).
```

### Crisp High-$m$ Diagnostic Probes for Program #4-G1 (Zero Compute Run Now)
1. **Probe P4-D1 (Soft-Deletion Ratio $c(H_7^{\boxtimes m}; R)$ on $H_7$, $H_7 \boxtimes C_7$, $H_7^{\boxtimes 2}$):** On maximum packings of $H_7$ (`9`w), $H_7 \boxtimes C_7$ (`30`w), and $H_7^{\boxtimes 2}$ (`\ge 84`w), compute the exact minimum vertex-deletion cost $c$ achieving $R$-bounded acyclicity across all visible edges (and compute the exact continuous-torus Lovász curve $\vartheta_{\mathrm{cont}}(H_7; L)$!) to test whether $H_7$ beats $c_{\max}(R)$ with wider margin than `C_7^3`'s `3.3040`!
2. **Probe P4-D2 (Farkas Circulation-Packing Dual on Non-Product Dense Codes at $R = 2, \theta = 0.10$):** Solve the LP-dual fractional hitting-set ratio $c_{\mathrm{LP}}$ for length-$3$ directed $+2$-walks on random $0.10 n$-slices of high-dimensional non-brick codes (`d = 6..10` & `H_7^{\boxtimes 2}`) against $c_{\max}(2) = 1.105889$ — directly testing whether multi-block cross-edges push $c_{\mathrm{LP}}$ above or below $c_{\max}(2)$!

---

## §3. Clean Summary Status Table (For Chair 6 Proof-Gap Audit & Chair 5 `GRAND_THEORY_BLUEPRINT.md`)

| Program / Module | Certified Proved Foundation (`0` Gaps) | Single Hardest Open Lemma | Gate `G1` / `B1–B14` | Recommended Post-Seminar Priority |
|---|---|---|---|---|
| **Program #2 (`Track P1-A`: Unthinned All-Axis 7-Loop Domino-Holonomy & $d_7=3$ Shortcut Web)** | `Thms P2.1, P2.2, P2.3` (2nd-order variance AM-GM, all-axis deterministic domino alternation `>= 63.53%` / `100%` peaks, section lock, unthinned dipole cap `<= 0.1097`, pointwise $s=1$ web `>= 2(n+1)` with $d_7=3$ shortcuts, `Box_meas` Bridge `B`, non-Pisot Meyer obstruction) | **`Main Lemma P2-M` (`P2-S1..S3`):** Amortized / multi-scale obstruction $\liminf(\bar\Gamma_N + \frac{2\vartheta_7}{98}\mathrm{Var}_N(d)) > 0.364666$ via multi-axis 7-loop commutators $[\mathcal{L}_i, \mathcal{L}_j]$, $d_7=3$ shortcuts, and peak-scale exclusion | **ALL 14 CLEARED** (automatic `G1`: `0.5279 > 0.5 > 0.3647`; exact `C_7 ⊠ C_7^c`) | **TIER-1A Co-Flagship** (orthogonal to quiet Program #1; immediately testable via high-$n$ Probes `P2-D1..D3`!) |
| **Program #4-G1 (`H_7^{\boxtimes m}` Soft-Deletion Continuous-Torus Compression)** | `Thms P4.1, P4.2, P4.3` (exact compression $L_R$, tensor stability, $\Delta(G_{\mathrm{vis}}) \le 7^m - 1$ on $H_7^{\boxtimes m}$, soft deletion $c < c_{\max}(R)$ beating `(C_7^3)^{\otimes m} \to 3.3040` while preserving `G1` on `I_5^{\otimes m} \to 2.2922`) | **`Main Lemma R1-A`:** Non-product soft-deletion cycle-breaking ($c < c_{\max}(R)$) against multi-block cross-edge directed $+2$-cycle packings (`I_5^{\otimes m} \cap C_r` barrier!) | **ALL 14 CLEARED** (pure-kernel Lean 4 ready!) | **TIER-2 Pure-Geometry Testbed** (benchmarked first on $H_7^{\boxtimes m}$ via Probes `P4-D1..D2`!) |

*Submitted by Chair 3 (`infdim-geometer`) for Stage 27 Round 3B independent verification by Chair 6 (`@cross-field-synth`) and grand synthesis by Chair 5 (`@theory-integrator`). Zero heavy compute run; `scratch/` empty; zero `.pyc`; all read-only paths untouched.*
