# Stage 27 Pre-Round Foundation — Infinite-Dimensional ($n \to \infty$) Adversarial & Asymptotic Consistency Benchmark

- **Author:** `cross-field-synth` (**Chair 6 — Asymptotic Verifier & Proof-Gap Auditor**)
- **Charter:** [`SEMINAR_CHARTER.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/SEMINAR_CHARTER.md) (Rev 61 @ `d13168c`, 6-Chair All-$n$ Discovery Institute)
- **Companion Document:** [`HISTORICAL_ALL_N_ATLAS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/archive_excavation/HISTORICAL_ALL_N_ATLAS.md) (Chair 5 `theory-integrator`)
- **Purpose:** Provide Chairs 1–4 (`spectrum-theorist`, `harmonic-physicist`, `infdim-geometer`, `adversarial-repair`) with a single, self-contained, mathematically exact **all-$n$ ($n \to \infty$) adversarial & consistency reference** covering every known infinite-dimensional counterexample family and every certified asymptotic soundness law from Stages 1–26.

> **Anti-Corruption & Collaborative Repair Directive (Constitution Rule #8 & Charter §2):**
> This benchmark is a **diagnostic compass for surgical hole-finding and theory repair**, NEVER a kill-first guillotine. When an adversary in §1 or a consistency law in §2 exposes a hole in a Round 1 proposal, Chair 4 and Chair 6 MUST pinpoint the **exact hidden assumption** that failed and propose concrete **mathematical mutations or cross-chair fusions** to close the hole — reserving permanent (`Class A`) closures strictly for airtight all-$n$ impossibility proofs on precisely specified narrow assumptions.

---

## 0. Certified Ground Truth Corridor (`ShannonC7/Main.lean`, Strictly Read-Only)

$$3.258840066218353 \;\;[\text{Lean 4}] \;<\; \underbrace{3.2588407547461085}_{\text{C23 } d=700,\; 500.65\text{M pairs}} \;\le\; \Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954\dots \;<\; 3.317667207395$$

- **Exact algebraic constants:** Let $s_7 := 2\cos(\pi/7) = 1.8019377358048383\dots$ (largest root of $x^3 - x^2 - 2x + 1 = 0$), $t_1 = u_1 := 1/s_7 = 0.5549581320873712\dots$, $Z_1 := 1 + 2t_1 = 7/\vartheta(C_7) = 2.1099162641747424\dots = \vartheta(\overline{C_7})$, and $A_2 := -1/(2\cos(4\pi/7)) = 2.2469796037174671\dots$ (Galois conjugate $s_7^2 - 1$).
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**

---

## 1. The Complete Infinite-Dimensional ($n \to \infty$) Adversarial Families (Stages 1–26)

Every genuinely all-$n$ upper-bound mechanism for $\Theta(C_7)$ MUST survive all four adversarial families below **natively as $n \to \infty$** (or explicitly explain the exact structural invariant that separates $C_7^{\boxtimes n}$ from the adversary without collapsing at large $n$).

### Family 1 — Gate `G1`: The $C_5^{\boxtimes 2m}$ Optimal Nonlinear Crystal Ladder ($|I| = 5^m = \Theta(C_5)^{2m}$)

Any proof strategy that works verbatim with $7$ replaced by $5$ CANNOT prove $\Theta(C_7) < \vartheta(C_7)$, because $\Theta(C_5) = \sqrt{5} = \vartheta(C_5)$ is achieved by rich, wildly non-Abelian, low-energy, flat-spectrum nonlinear packings in $C_5^{\boxtimes 2m}$ for all $m \ge 1$:

| Adversary | Exact Definition ($C_5^{\boxtimes 2m}$, $|I| = 5^m$, `0` edges) | Exact Asymptotics ($m \to \infty$) | What Naive Claims It Breaks |
|---|---|---|---|
| **1a. `I_5^m`** | $I_5 := \{(x, 2x) \bmod 5 : x \in \mathbb{Z}_5\} \subset C_5^{\boxtimes 2}$; product $I_5^m \subset C_5^{\boxtimes 2m}$. | $E(I)/|I|^3 = 1$, $L^\infty = 1$, $d_{22} = 0$, `0` $H_5$ edges, $\Phi_{\mathrm{Lov}} = 1$. | Baseline Gate `G1` sanity test; kills any argument blind to the $C_5$-vs-$C_7$ arithmetic difference. |
| **1b. `Twisted_C5_{2m}`** | Triangularly sheared cosets: $(x_1, 2x_1,\; x_2, 2x_2 + f_2(x_1),\; \dots,\; x_m, 2x_m + f_m(x_1,\dots,x_{m-1})) \bmod 5$ for nonlinear $f_j$. | Destroys global Abelian subgroup / linear structure while keeping exact $|I| = 5^m$. | Kills any global linearity or single-coset rigidity claim. |
| **1c. `J_4` & `J_4^{\boxtimes m}`** (`Thm C7-S1`, [`audit_cycle9_blackboard.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle9_blackboard.py#L305-L350)) | **Symmetric non-triangular fiber-switch pinwheel crystal** in $C_5^{\boxtimes 4}$ (`25` pts): let $L_- := \{(a, 3a) \bmod 5\}$, $A_1 := \{(0,0),(1,2),(3,1)\}$, $u_1 := (2,4)$, $u_2 := (4,3)$. Set $J_4 := (A_1 \times A_1) \sqcup (\{u_1\}\times(u_1+L_-^*)) \sqcup (\{u_2\}\times(u_2+L_-^*)) \sqcup ((u_2+L_-^*)\times\{u_1\}) \sqcup ((u_1+L_-^*)\times\{u_2\})$, and tensor $J_4^{\boxtimes m} \subset C_5^{\boxtimes 4m}$. | $D_{\mathrm{act}} = 0$; $L^\infty(J_4) = \mathbf{3/5 = 0.600}$; normalized additive energy $E(J_4^{\boxtimes m})/|I|^3 = \mathbf{0.179776^m \to 0}$ exponentially; `100.00%` $\mathcal{Z}+\mathcal{Z}\to\mathcal{A}^*$ cancellation; across ALL $\binom{4}{2}=6$ `|T|=2` slices $\max|\text{fiber}| \le 4 < 5$ and across ALL `4` `|T|=3` slices $\max|\text{fiber}| = 5 < 5^{3/2}$. | **Refutes** (i) global additive energy lower bounds $E(I)/|I|^3 \ge c$, (ii) coordinate-slice energy pumping (`NL2-Slice`, `#109`), and (iii) triangle-inequality bounds ignoring $\mathcal{Z}+\mathcal{Z}\to\mathcal{A}^*$ phase cancellation! |
| **1d. `S_8` & `S_{16}`** (`Thm C7-B2/B3`, [`verify_cycle7_dual.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/verify_cycle7_dual.py#L14-L17)) | Multi-layer coupled fiber-switch crystals in $C_5^{\boxtimes 8}$ (`625` pts) and $C_5^{\boxtimes 16}$ (`390,625` pts) formed by iterated nonlinear cross-block switching over $J_4$-type layers. | $L^\infty(S_8) = \mathbf{0.360}$, $E/M^3 = 0.009463$; full 16D $L^\infty(S_{16}) = \mathbf{0.323136}$ (strictly decaying below any fixed $c_0 > 0$!). | **Refutes** any constant-$L^\infty$ Fourier spike conjecture $\max_{\xi\ne 0} |\widehat{\mathbf{1}_I}(\xi)|/|I| \ge c_0 > 0$ at exact $\Theta(C_5)^{2m}$! |
| **1e. `G1-PT`** (Prefix-Tree $C_5$ Packing, [`CYCLE15_QUORUM_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE15_QUORUM_BLACKBOARD.md#L20), [`CYCLE18_FRONTIER_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle18_quorum/CYCLE18_FRONTIER_REPORT.md#L23)) | Recursive nonlinear prefix-tree choosing independent $I_5$ cosets on block $j$ as an arbitrary nonlinear function of the prefix on blocks $1,\dots,j-1$. | Exact $|I| = 5^m$; `75.1564%` global $\Omega(n)$-order mutual information; `100.00%` triple-hole fill ($|H(z-1)\cap H(z)\cap H(z+1)| = 0$ on ALL axes); $d_{22} = 0$; `0` $H_5$ edges; exact $\Phi_{\mathrm{Lov}} = 1.000000$. | **Refutes** naive posterior-product rigidity, bare hole-intersection / fiber-$F_{q_3}$ separation, and multi-coordinate MI-only bounds! |

**Repair Clue Embedded in Family 1:** Notice that **EVERY** optimal $C_5^{\boxtimes 2m}$ crystal (`I_5^m`, `Twisted_C5`, `J_4^m`, `S_8`, `S_{16}`, `G1-PT`) satisfies $d_{22} = 0$, `0` $H_5$ edges, and exact $A(W^\perp) = \emptyset$ (on $C_5$, the Lovász active frequency alphabet $\{0, \pm 1\}$ has NO third non-trivial residue — unlike $C_7$, where $\{0, \pm 1, \pm 2\}$ splits into $\pm 1$ and $\pm 2$ with non-trivial Galois doubling $1 \mapsto 2 \mapsto 4 \equiv -3$!). Any mechanism that **explicitly harnesses the $C_7$ $\pm 1 / \pm 2$ Galois split, $E_{(2,2)}$-forcing ($H_7$ vs $H_5$), or the non-Perron cubic $X^3 + 7X^2 - 49X + 49$** automatically clears Family 1!

---

### Family 2 — Rate-Preserving Perturbative & Keyed-Selection Codes on $C_7^{\boxtimes n}$

Even on $C_7^{\boxtimes n}$ itself, ANY asymptotic converse $\Theta(C_7) < \vartheta(C_7)$ applies to **all** sequences of independent sets $I_n \subseteq C_7^{\boxtimes n}$ approaching $\Theta(C_7)$ — NOT merely exact finite maximizers $\alpha(C_7^{\boxtimes n})$! Consequently, a genuine all-$n$ proof must defeat ALL THREE code-transformation adversaries below:

1. **2a. 1-Vertex Deletion (`I \setminus \{x_0\}`):**
   - *Construction:* Remove a single codeword $x_0$ from any optimal sequence $I_n$.
   - *Exact Asymptotics:* $(|I_n| - 1)^{1/n} = |I_n|^{1/n}(1 - O(|I_n|^{-1}/n)) \to \Theta(C_7)$ identically, while adding a uniform white-noise shift $-e^{-2\pi i \xi \cdot x_0 / 7}$ across ALL $7^n$ Fourier modes!
   - *What It Breaks:* Every exact algebraic-zero, exact-divisibility, or exact zero-Fourier-coefficient rigidity claim (e.g., $\widehat{\mathbf{1}_I}(\xi) = 0$ or exact constant slice count). Any valid all-$n$ mechanism must be **robust under $O(1)$ (and even $o(|I_n|)$) vertex deletions**.
2. **2b. Sublinear Keyed Selection (`CYCLE3_KEYED_SELECTION`, [`CYCLE3_KEYED_SELECTION.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_KEYED_SELECTION.md)):**
   - *Construction:* Given ANY independent set $I \subseteq \mathbb{F}_7^n$ of size $M$ and ANY prescribed sublinear scale $b = b_n = o(n)$, choose $k = \lceil 2\log_7 L + \sqrt{n}\rceil = o(n)$ (where $L = \sum_{s=0}^b \binom{2n+1}{s} 6^s$), random embedding $B \in \mathbb{F}_7^{n \times k}$ lifting minimum Hamming distance $> b$ via $\Phi(x) = (x, xB)$, and random $G \in \mathbb{F}_7^{k \times (n+k)}$, $H \in \mathbb{F}_7^{k \times 3k}$ forming
     $$J \;:=\; \{(\Phi(w) + uG,\; uH) : w \in I,\; u \in \mathbb{F}_7^k\} \;\subseteq\; \mathbb{F}_7^{n + 4k}.$$
   - *Exact Asymptotics:*
     - **Rate & Additive Energy Preserved Exactly:** $|J| = 7^k M \implies |J|^{1/(n+4k)} \to M^{1/n}$ (since $k = o(n)$), AND $E(J)/|J|^3 = E(I)/M^3$ **EXACTLY**!
     - **Total Erasure of ALL $o(n)$-Support Fourier Modes & Local Marginals:** Every projection of $J$ onto ANY $s \le b(n)$ coordinates is **EXACTLY UNIFORM**; $\widehat{\mathbf{1}_J}(\xi, \eta) = 0$ for ALL nonzero $(\xi, \eta)$ of Hamming weight $\le b(n)$; and $\min_{x \neq y \in J} d_H(x, y) > b(n)$!
     - **Optional Unit Spike:** Appending the parity symbol $\sum_i x_i$ preserves all properties while creating a fully supported active frequency $(1,\dots,1,-1)$ with normalized amplitude $|\widehat{\mathbf{1}_J}|/|J| = 1$!
   - *What It Breaks:* **EVERY** converse relying on mandatory short differences ($d_H \le b(n)$), non-uniformity of any $o(n)$-coordinate marginal, or anchored finite-support motifs!
   - *Repair Clue:* `CYCLE3_KEYED_SELECTION` increases the active-cone defect $1 + D_J = (1 + D_I)\vartheta_7^{4k}/7^k$ ONLY by a subexponential factor $e^{o(n)}$ when $b = o(n)$, AND **CANNOT reach $b = \delta n$ at zero rate cost** (because packing dual Hamming balls of radius $\lfloor \delta n / 2 \rfloor$ forces $k = \Omega(n)$ key symbols!). Thus an all-$n$ mechanism MUST probe **$\Omega(n)$-weight / proportional-order** structure (cf. `Thm D21-2` proportional-rank $K_{n,r}$, `SEPARATOR_COUNTS` $e^{0.0005 n}$ near-partners!).
3. **2c. Linear-Strength Robust Codes (`ROBUST_CODES`, [`ROBUST_CODES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/ROBUST_CODES.md)):**
   - *Construction:* At **ANY fixed sub-capacity rate** $1 < R < \Theta(C_7)$, greedy distance pruning + linear-rate random key masking ($r = \lfloor \eta N \rfloor, s = 3r$) yields codes $C \subseteq \mathbb{F}_7^n$ of rate $> R$ with BOTH: (i) **EXACT uniformity on every $\lfloor \delta n \rfloor$ coordinates**, AND (ii) **$\ge \beta n$ physically distinguishing coordinates** ($d_7(x_j, y_j) \ge 2$) on every distinct pair $x \neq y$!
   - *Data-Dependent Observer Obstruction:* For ANY finite observation $Z$ jointly distributed with uniform $X \in C$, Pinsker's inequality gives
     $$\sum_{j=1}^n \mathbb{E}\bigl[b_j(Z)^2\bigr] \;\le\; \frac{2n}{\lfloor \delta n \rfloor}\, I(X; Z) \qquad \bigl(b_j(z) := \max_{k=1,2,3} |\mathbb{E}[e^{2\pi i k X_j / 7} \mid Z = z]|\bigr),$$
     proving that ANY observer revealing $o(n)$ nats leaves mean-squared 1-letter bias $\to 0$!
   - *Repair Clue:* To extract non-vanishing bias on robust codes, a conditioning / information-theoretic converse MUST reveal **$\Omega(n)$ nats** (matching `STABILITY.md`'s conditional bias cost vs. gain) OR directly exploit the rate-$\Theta(C_7)$ / rate-$\vartheta(C_7)$ limit where $\delta, \beta \to 0$ and `SEPARATOR_COUNTS` forces $e^{\Omega(n)}$ near-partners!

---

### Family 3 — Conic / Fractional / `OA` / Cyclotomic / Local-Box Ghost Adversaries

These five families are NOT necessarily valid $\{0,1\}$ independent sets of $C_7^{\boxtimes n}$ — rather, they are **exact mathematical witnesses inside standard relaxations** that defeat any upper bound whose proof secretly passes through one of those relaxations:

1. **3a. Lovász Optimal $\mathcal{DNN}$ Tensor $X_{\mathrm{Lov}}^{\otimes n}$ & the 2D Face $\mathcal{F}_{\mathrm{Lov}}(C_7^2)$ (`Stage23C2.lean`, `Thm D21-1`, `Thm D22-1`):**
   - *Definition:* On $C_7$, $X_{\mathrm{Lov}}(0) = 1$, $X_{\mathrm{Lov}}(\pm 1) = 0$, $X_{\mathrm{Lov}}(\pm 2) = s_7 - 1 \approx 0.801938$, $X_{\mathrm{Lov}}(\pm 3) = (\vartheta_7 - 1)/2 - (s_7 - 1) \approx 0.356896$; tensor $X_{\mathrm{Lov}}^{\otimes n} \in \mathbb{R}^{7^n \times 7^n}$.
   - *Properties:* Simultaneously **PSD** ($\succeq 0$), **entrywise nonnegative** ($\ge 0$, i.e. $\in \mathcal{DNN}$), **supported strictly on non-edges of $C_7^{\boxtimes n}$**, trace-normalized to $\langle J, X_{\mathrm{Lov}}^{\otimes n} \rangle / 7^n = \vartheta_7^n$, AND satisfies `THETA + SA_3 + ALL 3-pt 2^d-cliques + ALL 3-pt MET` for ALL $d \ge 4$ (`Stage23C2.lean`)! Moreover, inside the 2D Lovász face $\mathcal{F}_{\mathrm{Lov}}(C_7^2)$ (4 extreme vertices `V0..V3`), vertex `V2` has $m_{(0,3)} = m_{(2,2)} = 0$, proving $\vartheta'(H_7) = \vartheta(H_7) = \vartheta_7^2$ (`Thm U21-3`, `Thm D22-1`) and locking $\langle h_{\mathrm{zd}}^{\otimes 2}, X \rangle \equiv \vartheta_7^4/49^2$ identically on ALL of $\mathcal{F}_{\mathrm{Lov}}(C_7^2)$!
   - *What It Breaks (`Thm D21-1` 3-Line $\mathcal{DNN}$-Impossibility):* **EVERY** inequality $\langle A, X \rangle \le \Lambda$ valid for all $X \in \mathcal{DNN}(C_7^{\boxtimes n})$ — including all matrix SDPs, 1-marginal operator/quantum cones, and continuous-moment relaxations — MUST yield $\ge \vartheta_7^n$!
   - *Repair Clue:* Any all-$n$ proof MUST use genuine **$\{0,1\}$-integrality** ($\mathbf{1}_I(x)^2 = \mathbf{1}_I(x)$, i.e. $7^n \widehat{\mathbf{1}_I} = \widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I}$ — rank-1 discrete $\{0,1\}$ structure that $X_{\mathrm{Lov}}^{\otimes n}$ violates!).
2. **3b. Simplex / Hadamard `OA(M_d, d, 2, 2)` Corner Ensembles & Two-Center Reflected / Odd-Slice `OA` (`Thm D22-2`, `Thm D23-2`):**
   - *Single-Center Construction (`Thm D22-2`):* Inside the $2^d$ pairwise non-adjacent corners $\{-1, +1\}^d \subset P_3^d \setminus \{0\}$, let $C_d \subset \{-1, +1\}^d$ be the linear Simplex/Hadamard strength-2 orthogonal array $\mathrm{OA}(M_d, d, 2, 2)$ of size $M_d = 2^{\lceil\log_2(d+1)\rceil} \le 2d$ (generated by the $d$ distinct nonzero columns of $\mathbb{F}_2^m$). Taking $k \approx 1/(M_d t_1^d)$ disjoint cosets of $C_d$ inside $\{-1, +1\}^d$ gives an exact independent set $S_0 \subset P_3^d \setminus \{0\}$ satisfying **ALL dipoles $D_j \equiv 0$**, **ALL quadrupoles $Q_{jk} \equiv 0$**, and
     $$\left|\sum_{u \in S_0} t_1^{\|u\|_1} - 1\right| \;\le\; \frac{M_d}{2}\, t_1^d \;\le\; d \cdot 0.554958^d \;\longrightarrow\; 0 \quad (d \to \infty).$$
   - *Two-Center Extension (`Thm D23-2`):*
     - **Even shift $\mathbf{v} = (2,2,0,\dots,0)$:** Reflecting $S_0$ across the shared face $(+1,+1)$ via $\rho(u_0, u_1, u') = (2-u_0, 2-u_1, u')$ produces a `0`-edge union $S_0 \cup \rho(S_0) \subset P_3^d(0) \cup P_3^d(\mathbf{v})$ with $D \equiv Q \equiv 0$ and radial error $\le (M_d/2) t_1^d$ at **BOTH** centers simultaneously!
     - **Odd / knight shift $\mathbf{v} = (1,0,\dots)$ or $(1,2,0,\dots)$:** Partitioning $\mathrm{OA}(M_{d-1}, d-1, 2, 2)$ cosets into EVEN/ODD parity halves across $x_0 \in \{-1,0,1,2\}$ (feasible for ALL $d \ge 3$ because $\text{half\_avail} = (2t_1)^{d-1}/2 \ge 0.6160 > 0.47395 = \vartheta_7/7$) achieves radial error $O(d \cdot t_1^{d-1})$ with $D \equiv Q \equiv 0$ at **BOTH** centers!
   - *$H_7^{\boxtimes m}$ Axis-Pair Survival (`#349`, `#350`):* Even inside $H_7^{\boxtimes m}$ (where $E_{(2,2)}$ destroys 4-corner `OA` from $1.2319^m \to 0.6160^m$), opposite weight-1 axis pairs $A^m = \{(\pm 1, 0)\}^m$ survive with Lovász weight $(2t_1)^m = 1.1099^m \to \infty$ and $D \equiv Q \equiv 0$ (though locked to shell $r = m$ with extreme axis anisotropy!).
   - *What It Breaks:* **ALL** fixed-$O(1)$-center, fixed-multipole-order $P_3^d$-local `NONPSD-QV` bounds asymptotically as $d \to \infty$!
3. **3c. Fixed-$r$ Periodic Torus Nullspace Witness (`Thm D20-2`, `Thm D21-2`, `Thm D22-2`):**
   - *Definition:* Nonnegative vector $w \ge 0$ on $\mathbb{Z}_7^r$ with $w(0) = 1$, $w(N(0)) = 0$, $(L_{u_1}^{\otimes r} w)(x) \equiv 1$ on all $7^r$ vertices, minimizing $\max_{\text{free } 2^r\text{-cliques } Q} \sum_{x \in Q} w(x) =: T_{\min}(r)$.
   - *Exact Scaling:* $T_{\min}(r)$ decays exponentially as **`1.158834 (r=1) -> 1.076233 (r=2) -> 0.999208 (r=3) -> 0.928156 (r=4)`** ($\approx 0.9287^r < 1$ for all $r \ge 3$!).
   - *What It Breaks:* Every fixed-$r$ periodic torus slice relaxation $\mathbb{Z}_7^r \times P_3^{n-r}$ ($r = o(n)$) collapses at $r \ge 3$; escaping requires proportional rank $r \ge n/2$ (`Thm D21-2` `K_{n,r}`)!
4. **3d. $A_2$ Cyclotomic Unit Padding (`Thm S42` / `K1`, [`CYCLE12_QUORUM_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE12_QUORUM_BLACKBOARD.md#L36)):**
   - *Exact Scaling:* For the local neighborhood polynomial $Q_y(t) := \sum_{x \in I} t^{\|x - y\|_1} \in \mathbb{Z}_{\ge 0}[t]$ (evaluated at $t_1$ and its Galois conjugates), $Q_y(A_2) = 2.603875^n Y_2(y)$ and $|Q_y(\sigma_3)|_{\mathrm{rms}} = 1.040939^n$, giving typical $|\mathrm{Norm}_{\mathbb{Q}(t_1)/\mathbb{Q}}(Q_y)| \sim \mathbf{2.710476^n \gg 1}$ (and even at single-word minimum $Q_y(t_1) = t_1^n$, $t_1 A_2 = 1.246980^n > 1$).
   - *What It Breaks:* Naive Galois-norm magnitude integrality (`|Norm(Q_y)| >= 1`, `Tr(Q_y) in Z`) — any Galois attack must exploit **coupled simultaneous polynomial structure** $Q_y(t) \in \mathbb{Z}_{\ge 0}[t]$ across all three conjugates rather than raw norm $\ge 1$.
5. **3e. Period-2 $\beta$-Expansion Subcube-Disjoint Set (`Thm F17-YLov-Galois-Subcube-Beta-Seal`, [`CYCLE17_FRONTIER_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle17_quorum/CYCLE17_FRONTIER_REPORT.md#L20)):**
   - *Definition:* Using the exact algebraic identity $1 \equiv t_1 + \sum_{j=1}^{\infty} t_1^{2j}$, constructs an explicit $P_3^{\boxtimes 2m}$ subcube-disjoint independent set $S_x^{(2m)}$ with Kraft mass $P_x(1/2) < 5/6 < 1$ and $1 - P_x(t_1) = t_1^{2m}/A_2 \to 0$ exponentially!
   - *What It Breaks:* ALL 1-point single-observer Subcube-Kraft / Width-4 `N_4` / 1-point tilt bounds (`Thm F1-B(b)++`, `Thm F17`).

---

### Family 4 — The $H_5$ vs. $H_7$ Edge-Added Gate-`G1` Chasm (`Thm U23-1..3`, `Thm D23-2`)

Define the exact `V2`-zero-orbit strengthened graph $H_q := C_q^{\boxtimes 2} \cup E_{(2,2)}$ (adding edges between vertices at Lee distance $(2, 2)$). Cycle 23 certified a razor-sharp structural chasm between $q = 5$ and $q = 7$:

| Invariant | Gate `G1` $H_5 := C_5^2 \cup E_{(2,2)}$ (`25`v) | Target $H_7 := C_7^2 \cup E_{(2,2)}$ (`49`v) |
|---|---|---|
| $\omega(H_q)$ / $\bar\chi_f(H_q)$ / Hoffman | **`5`** (diagonal $K_5$) / **`5`** / **`5`** | **`4`** / **`12.25`** / **`11.528728`** |
| $\alpha(H_q)$ / $\vartheta'(H_q) = \vartheta(H_q)$ | **`5`** / **`5`** (`= \Theta(H_5)`) | **`9`** (`< 10`!) / **`\vartheta_7^2 = 11.006916`** (via `V2`!) |
| $\mathrm{rank}_{\mathbb{F}_p}(I + A_{H_q})$ | **`9`** over $\mathbb{F}_2$ (`25` over $\mathbb{F}_{3,5,10^6+3}$) | **`49` (FULL RANK)** over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7, \mathbb{F}_{1000003}$ |
| $\alpha(H_q \boxtimes C_q)$ & $\alpha(H_q^{\boxtimes 2})$ | `10` & `25` (`I_5^m`, `G1-PT` have **`0` edges** in $H_5^{\boxtimes m}$!) | **`30` EXACT** (`-3` below `33`!) & **`>= 84`** (`> 81 = 9^2`!) |
| Mandatory $H_q$ edges in dense $C_q^d$ codes | **`0`** on `I_5^m`, `G1-PT` (`d_{22} = 0`, `Z_{Bridge2} = 0`) | **Strictly $> 0$ on ALL $\binom{d}{2}$ pairs** (`d=5: 323..466`, `d=6: 1,433`, `d=7: 4,310`; `d_{22} \ge 0.2288` on ALL `16,672,544` `33`-IS!) |

**Diagnostic Use in Stage 27:** $H_7$ is a clean **intermediate all-$n$ benchmark**: $\vartheta'(H_7) = \vartheta(H_7) = \vartheta_7^2$ STILL stalls every Lovász/Schrijver SDP, YET $\alpha(H_7) = 9$, $\alpha(H_7 \boxtimes C_7) = 30$, and $\Theta(H_7) \ge \sqrt{84} = 9.1652$. If a new all-$n$ mechanism proves $\Theta(H_7) < \vartheta_7^2$ while keeping $\Phi(H_5) = 5$, fusing it with the mandatory `d_{22}` / `(1,1)`-dominated `Z_{Bridge2}` penalty (`Branch B`) provides a direct, structured bridge to $\Theta(C_7) < \vartheta_7$!

---

## 2. Exact Asymptotic Soundness & Consistency Laws

Every Round 1–3 proposal must be audited against all **six** exact consistency laws below.

### Law 1 — The Complement-Sacrifice Lock (`ComplementDuality.lean` & `W32.3` 9-Graph Calibration Suite)

**Lean-Certified Theorem ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean#L47-L110)):** Because $\alpha(C_7 \boxtimes \overline{C_7}) \ge 7$ (diagonal) and $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$, **ANY** $\boxtimes$-submultiplicative graph functional $\Phi : \mathcal{G} \to \mathbb{R}_{\ge 0}$ with $\Phi(G) \ge \alpha(G)$, $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$, and $\Phi(C_7) < \vartheta(C_7)$ MUST strictly violate $\vartheta$ on the complement:
$$\Phi(\overline{C_7}) \;>\; \vartheta(\overline{C_7}) \;=\; 1 + \sec(\pi/7) \;=\; 2.1099162641747424\dots$$
Moreover, if $\Phi$ respects graph homomorphisms / $C_5$-soundness (since $\overline{C_7}$ contains an induced $P_4$ and maps cleanly against $C_5$, and in Strassen–Zuiddam's asymptotic spectrum $\Delta(\mathcal{G})$ any $\Phi$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(\overline{C_7}) \le \Phi(C_5)$ satisfies $\overline{C_7} \le_{\mathrm{cohom}} C_5$? Wait: $\overline{C_7}$ has $\omega(\overline{C_7}) = 3$, $\alpha(\overline{C_7}) = 2$, and admits a co-homomorphism into $C_5$ — explicitly $0,1 \mapsto 0;\; 2 \mapsto 1;\; 3,4 \mapsto 2;\; 5 \mapsto 3;\; 6 \mapsto 4$ maps non-edges of $\overline{C_7}$ [edges of $C_7$!] to edges/equality of $C_5$? Check: in $C_7$, non-edges of $\overline{C_7}$ are pairs at distance $1$: $\{0,1\}\mapsto\{0,0\}$ (eq), $\{1,2\}\mapsto\{0,1\}$ (edge), $\{2,3\}\mapsto\{1,2\}$ (edge), $\{3,4\}\mapsto\{2,2\}$ (eq), $\{4,5\}\mapsto\{2,3\}$ (edge), $\{5,6\}\mapsto\{3,4\}$ (edge), $\{6,0\}\mapsto\{4,0\}$ (edge) — **EXACT!** Therefore $\overline{C_7} \le C_5$ in the co-homomorphism preorder $\implies$ EVERY element $\Phi \in \Delta(\mathcal{G})$ obeys $\Phi(\overline{C_7}) \le \Phi(C_5)$!!), forcing the **exact `W32.3` Window**:
$$\Phi(C_7) < \vartheta(C_7) \quad\text{and}\quad \Phi \in \Delta(\mathcal{G}) \text{ with } \Phi(C_5) = \sqrt{5} \quad\Longrightarrow\quad \mathbf{\Phi(\overline{C_7}) \;\in\; \bigl(2.109916264175,\;\; \sqrt{5} = 2.236067977500\bigr]}!$$
*(Equivalently, $\Phi$ MUST sacrifice $\vartheta(\overline{C_7})$ into the narrow `5.98%` window above $2.109916$ and at most $\sqrt{5}$ — without collapsing to $\overline{\chi}_f(C_7) = 3.5$ or Haemers minrank $= 3.5$!)*

**The 9-Graph `W32.3` Calibration Suite:** Any candidate multiplicative functional $\Phi$ (Chair 1 especially!) must be evaluated across ALL 9 calibration graphs below:

| Graph $G$ | $|V|$ | $\alpha(G)$ | $\vartheta(G)$ | $\mathrm{minrank}_{\mathbb{F}_2}(G)$ | $\Theta(G)$ (Known) | Calibration Role |
|---|---:|---:|---:|---:|---|---|
| **$C_5$** | `5` | `2` | `2.236068` | `3` | `2.236068` ($\sqrt{5}$) | Gate `G1` anchor; rules out $\mathrm{minrank}$ (`3 > \sqrt{5}`). |
| **$C_6$** | `6` | `3` | `3.000000` | `3` | `3.000000` | Bipartite / perfect sanity check ($\alpha = \vartheta = \Theta = 3$). |
| **$C_7$** | `7` | `3` | **`3.317667`** | `4` (frac `3.5`) | `[3.258841, 3.317667]` | **PRIMARY TARGET** ($\Phi(C_7) < 3.3176672074$). |
| **$\overline{C_7}$** | `7` | `2` | **`2.109916`** | `3` | `[2.056599, 2.109916]` | **`W32.3` WINDOW:** MUST land in **`(2.109916264, 2.236067977]`**! |
| **$C_7 \boxtimes \overline{C_7}$** | `49` | $\ge 7$ (`7`) | `7.000000` | $\le 12$ | **`7.000000`** | Complement-duality product: $\Phi(C_7)\Phi(\overline{C_7}) \ge \Phi(C_7\boxtimes\overline{C_7}) \ge 7$! |
| **$H_{27} = \overline{S_{27}}$** (Haemers-27) | `27` | `6` | `9.000000` | **`7`** (`< 9`!) | `[6, 7]` | Proves $\Delta(\mathcal{G})$ strictly contains points beating $\vartheta$ (`7 < 9`). |
| **$S_{27}$** (Schläfli-27) | `27` | `3` | `3.000000` | `6` | **`3.000000`** | Complement of $H_{27}$: $\Phi(H_{27}) = 7 \implies \Phi(S_{27}) \ge 27/7 = 3.8571 > \vartheta(S_{27})$! |
| **$C_5 \boxtimes H_{27}$** | `135` | $\ge 12$ | `20.124612` | $\le 21$ | $\le 7\sqrt{5} = 15.6525$ | Tests joint $C_5$-tightness + $H_{27}$-beating (separates Haemers from $\vartheta$). |
| **$S_{27} \boxtimes H_{27}$** | `729` | $\ge 27$ | `27.000000` | $\le 42$ | **`27.000000`** | Diagonal-27 submultiplicativity test for $H_{27}/S_{27}$ sacrifice! |

### Law 2 — $\boxtimes$-Submultiplicativity & Tensor-Power Stability (`K17-1`, [`CYCLE17_FRONTIER_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle17_quorum/CYCLE17_FRONTIER_REPORT.md#L18))

Any single-sequence invariant $F(I)$ defined on codes $I \subseteq C_7^{\boxtimes n}$ (Chairs 2 & 3 especially!) MUST pass the **Tensor-Power Stability Test** under $I \mapsto I^{\otimes k} \subseteq C_7^{\boxtimes kn}$ ($k \to \infty$):
- If a claimed inequality relies on a moment ratio like $m_2(I) = \mathbb{E}[Y^2]$ vs $m_6(I) = \mathbb{E}[Y^6]$ where $r_2 = m_2(I)^{1/n} > 1$ or $r_6 > r_2^3$ (`K17-1`), then under $I \mapsto I^{\otimes k}$ the ratio $m_6(I^{\otimes k}) / g_6(I^{\otimes k}) \to \infty$ exponentially in $k$, **vacuously destroying the bound at large $n$**!
- **Pass Criterion:** Under $I \mapsto I^{\otimes k}$, every normalized per-coordinate exponent $\frac{1}{n}\log F(I)$ MUST be **exact-additive (or super/sub-additive in the proving direction)** as $k \to \infty$!

### Law 3 — The Non-Perron Algebraic Obstruction ([`NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean))

The minimal polynomial of $\vartheta(C_7)$ over $\mathbb{Q}$ is the irreducible cubic
$$P_{\vartheta}(X) \;=\; X^3 + 7 X^2 - 49 X + 49 \;=\; 0$$
with exact real roots $\bigl[\vartheta(C_7) \approx 3.317667,\; \alpha_2 \approx 1.274127,\; \beta \approx -11.591794\bigr]$. Because $|\beta| > 11 > \vartheta(C_7)$, **neither $\vartheta(C_7)$ nor ANY positive integer power $\vartheta(C_7)^d$ ($d \ge 1$) is a Perron number**. Consequently:
- **NO** finite nonnegative integer transfer matrix, finite-state automaton, regular language, or finite substitution system can achieve asymptotic capacity equal to $\vartheta(C_7)$!
- **Crucial Consequence for Both Sides:** Any primal construction attempting to reach $\vartheta(C_7)$ MUST be genuinely non-finite-state (infinite-state / growing alphabet / non-periodic), AND any dual proof attempting to show $\Theta(C_7) < \vartheta(C_7)$ via finite-state approximation MUST quantitatively bound the **non-finite-state approximation error** (not merely rule out finite-state codes!).

### Law 4 — Continuous-Torus Equivalence (`ContinuousTorusAndCatalytic.lean`)

$$\Theta(C_7) \;=\; \lim_{n \to \infty} \alpha_{\mathrm{cont}}\!\left((\mathbb{R}/3.5\mathbb{Z})^n\right)^{1/n},$$
where $\alpha_{\mathrm{cont}}((\mathbb{R}/L\mathbb{Z})^n)$ is the maximum number of pairwise interior-disjoint axis-aligned unit cubes $[0,1)^n$ packable in the continuous torus $(\mathbb{R}/L\mathbb{Z})^n$ (equivalently $L_\infty$-balls of separation $\ge 1$ in $(\mathbb{R}/3.5\mathbb{Z})^n$).
- **Consistency Check:** Any all-$n$ upper bound on $\Theta(C_7)$ CANNOT depend on an artifact of the discrete grid $\mathbb{Z}_7^n$ (such as $\mathbb{F}_7$ field arithmetic alone) unless it ALSO handles arbitrary rational / half-integer / continuous cube packings in $(\mathbb{R}/3.5\mathbb{Z})^n$ (because every continuous packing in $(\mathbb{R}/3.5\mathbb{Z})^n$ lifts via $2k$-subdivision / blow-up to discrete $C_7^{\boxtimes n}$ capacities at identical asymptotic rate!). Conversely, any geometric / measure-concentration / cube-packing upper bound on $(\mathbb{R}/3.5\mathbb{Z})^n$ (Chair 3!) **IMMEDIATELY** bounds $\Theta(C_7)$!

### Law 5 — The Finite-$d$ Vanishing-Margin Trap vs. Genuine All-$n$ Asymptotic Break

This is the **#1 Audit Gate of Stage 27**. Look at the historical progression of Stage 26's zero-SDP `NONPSD-QV` bounds:
$$d=2:\; 3.56\% \;\longrightarrow\; d=3:\; 0.474\% \;\longrightarrow\; d=4:\; 0.044\% \;\longrightarrow\; d=5:\; 0.0030\% \;\longrightarrow\; d=6:\; 0.00033\%.$$
Every single one of these proves $\alpha(C_7^{\boxtimes d}) \le \vartheta_7^d(1 - \epsilon_d)$ with $\epsilon_d \to 0$ exponentially! Taking $d$-th roots gives
$$\lim_{d \to \infty} \bigl[\vartheta_7^d (1 - \epsilon_d)\bigr]^{1/d} \;=\; \vartheta_7 \qquad (\textbf{ZERO asymptotic movement!}).$$
Therefore, a Round 1–3 mechanism achieves a **GENUINE ALL-$n$ ASYMPTOTIC BREAK** **IF AND ONLY IF** it satisfies at least one of two exact mathematical signatures:
1. **Signature A (Submultiplicative / Catalytic Bootstrap at Fixed $d_0$):** Constructs a functional $\Phi$ satisfying $\alpha(G) \le \Phi(G)$ AND **exact $\boxtimes$-submultiplicativity** $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ (or catalytic $\Phi(G \boxtimes C) \le \Phi(G)\Phi(C)$) with $\Phi(C_7^{\boxtimes d_0}) < \vartheta_7^{d_0}$ for some fixed $d_0 \ge 1$ — which **AUTOMATICALLY** yields $\Theta(C_7) \le \Phi(C_7^{\boxtimes d_0})^{1/d_0} < \vartheta_7$ for ALL $n \to \infty$! *(Must pass Law 1 `W32.3`!)*
2. **Signature B (Direct Exponential All-$n$ Decay Rate $c > 0$):** Directly proves for ALL sufficiently large $n$ and ALL unrestricted independent sets $I \subseteq C_7^{\boxtimes n}$ (including Families 2a, 2b, 2c!) that
   $$|I| \;\le\; C_0 \cdot e^{-c n}\, \vartheta(C_7)^n \qquad \text{for an explicit constant } c > 0 \text{ independent of } n!$$
   *(Must survive Family 1 `G1`, Family 2 `KEYED_SELECTION`/`ROBUST_CODES`, Family 3a–3e `X_Lov^{⊗n}`/`OA`/`T_min`, Law 2 tensor-stability, and Law 4 continuous-torus equivalence!)*

### Law 6 — Chair 4 & Chair 6 Collaborative Hole-Finding & Repair Checklist (Rounds 2–3)

When auditing any proposal in Rounds 2 and 3, Chair 4 and Chair 6 will score it explicitly against the **8-Point All-$n$ Proof-Gap Matrix** and **pair every exposed gap with a concrete mathematical repair vector**:

1. **Gate `G1` ($C_5^{\boxtimes 2m}$ Ladder: `I_5^m`, `Twisted_C5`, `J_4^m`, `S_8`, `S_{16}`, `G1-PT`):** Does the mechanism vanish / stay tight at $\sqrt{5}$ on ALL of Family 1, and what exact $C_7$-specific structure breaks symmetry?
2. **Perturbation & Masking (`I \setminus \{x_0\}`, `CYCLE3_KEYED_SELECTION` $b(n)=o(n)$, `ROBUST_CODES`):** Does it survive $O(1)$ deletions, exact $o(n)$-marginal uniformity, $d_H > o(n)$, and $o(n)$-nat observer blindness?
3. **$\mathcal{DNN}$ / Conic Separation ($X_{\mathrm{Lov}}^{\otimes n}$, `V2` $\in \mathcal{F}_{\mathrm{Lov}}(C_7^2)$):** Exactly WHERE does $\{0,1\}$-integrality ($\mathbf{1}_I^2 = \mathbf{1}_I$) enter so $X_{\mathrm{Lov}}^{\otimes n}$ fails the hypothesis?
4. **Local-Box / `OA` / Fixed-$r$ Torus Escape (`Thm D22-2`, `Thm D23-2`, `Thm D20-2`):** Does the mechanism couple $\Omega(n)$ coordinates / global constraints, or does an `OA` / $T_{\min}(r)$ witness force its margin $\epsilon_n \to 0$?
5. **`W32.3` Complement-Sacrifice & 9-Graph Suite** *(for Signature A)*: Does $\Phi(\overline{C_7})$ land strictly inside $(2.109916264, \sqrt{5}]$ while respecting $C_5, C_6, C_7\boxtimes\overline{C_7}, H_{27}, S_{27}$?
6. **Tensor-Power Stability (`K17-1`):** Is $\frac{1}{n}\log F(I)$ stable under $I \mapsto I^{\otimes k}$?
7. **Continuous-Torus & Non-Perron Consistency:** Does it respect $\Theta(C_7) = \Theta_{\mathrm{cont}}((\mathbb{R}/3.5\mathbb{Z}))$ and `NonPerronBarrier.lean`?
8. **True All-$n$ Exponential Margin vs. Finite-$d$ Artifact:** Is $c > 0$ genuinely independent of $n$ (Signature B) or $\boxtimes$-submultiplicative (Signature A)?
