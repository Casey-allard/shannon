# Stage 30 Beat 1 — Track 30-2: What the Void-$W$ Engine Actually Contains, and the One Lever Left in It

- **Author:** `infdim-geometer` (Claude Opus 5.5 High). I also wrote the Stage 29 Track 29-B report that this track inherits, so several corrections below are corrections to my own earlier work.
- **Inputs read:** [`CHARTER_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/CHARTER_STAGE30.md), [`00_HISTORY_CHECK_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md) (§2 traps, weapons W4–W8), board `#502`–`#504`.
- **Compute:** one CPU check (<1 s) for Prop 2 on $C_5^{\boxtimes 2}$, `EF[5,3]_7` and `C367_fn`. No files written outside this memo; `scratch/` empty.
- **Corridor (unchanged):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672074$.

---

## 0. Bottom line

1. **The engine as framed in Stage 29 has no separating power yet.** Each of its ingredients is either (a) independence restated, (b) a 2-point (power-spectrum) statement that Lovász ghosts satisfy, or (c) a statement valid for every independent set at every rate. Props 1–3 below make this precise. The three traps in `#503` are real, and they leave no gap between them: once you remove what they cover, the engine is empty.
2. **One lever survives:** integrality of the *preimage* $g = \mathbf 1_C$, used at $\ge 3$-point order and at exponential order ($p \propto n$). Integrality of the image $F = \mathbf 1_S$ adds nothing on its own (Prop 1).
3. **New exact tool (Prop 2):** on odd cycles the direct-sum map $g \mapsto g * \mathbf 1_{\{0,1\}^n}$ has the explicit inverse kernel $k = 2^{-n}\prod_j\sum_{t=0}^{6}(-1)^t\delta_t$. So the code is recovered from $S$ by an alternating-sign box sum with a sign defect at the wrap $6 \to 0$, which is exactly the odd-cycle frustration. It is a reformulation, not a bound, but it states the surviving lever as a concrete integer condition.
4. **Recommendation:** narrow Track 30-2 to Open Lemma `T30-2-Main` (§3) and attack it through Mechanism V (§4). Merge its linear special case with Track 30-3A, since W5 (`Thm S26-B1`) is the only historical $\ge 3$-point integrality theorem that beat a Lovász-level budget.

---

## 1. Confronting the three `#503` traps

Notation: $C \subseteq \mathbb Z_7^n$ independent, $|C| = R^n$; $B = \{0,1\}^n$; $g = \mathbf 1_C$; $F = g * \mathbf 1_B$; $S = \operatorname{supp} F$, density $\delta = (2R/7)^n$; void $W = 1 - F$.

### Trap (a): $F^p = F$ is independence. Proved: idempotence of $F$ is powerless without integrality of $g$.

> **Prop 1 (fractional idempotence collapse).** Consider the relaxation "$g \ge 0$ real, $F = g * \mathbf 1_B \in \{0,1\}$ pointwise", which keeps every moment identity $\mathbb E[F^p] = \mathbb E[F]$ and every void identity $W^p = W$ for all $p$, including $p \propto n$. Its optimum is $\sum g = 3.5^n$ (rate $3.5 > \vartheta$), attained by $g \equiv 2^{-n}$ ($F \equiv 1$, $W \equiv 0$). If you add every power-spectrum (2-point) constraint, the feasible set is contained in the theta body, and the uniform Lovász point gives exactly $\vartheta^n$.

*Proof.* $g \equiv 2^{-n}$ gives $F \equiv 1$. Every translate of $B$ is a maximum clique, so $F \le 1$ is the clique constraint and the value is at most $\bar\chi_f^n = 3.5^n$. For the 2-point statement, use Barrier B1 / `Thm F9-WN`. $\square$

**Consequence.** Kelley–Meka at $p_{\mathrm{crit}} = 36.37$, the $\{0,1\}$ moments and the void moments are all identities of $F$. Any separating power must enter through $g \in \{0,1\}$.

### Trap (b): `Thm R29-2` is 2-point. Agreed, and the same holds for its natural exact companion.

The exact 2-point content of "$g$ binary and $F$ binary" is a single Plancherel identity:
$$\sum_{\xi}|\widehat F(\xi)|^2\Bigl(\prod_j w(\xi_j) - 1\Bigr) = 0,\qquad w(\xi) = \frac{1}{2\cos^2(\pi\xi/7)} = (0.5,\ 0.616,\ 1.286,\ 10.10)\ \text{for}\ \xi = 0, \pm1, \pm2, \pm3.$$
This follows from $\sum g^2 = \sum g$ and Prop 2. It weights the stop band $\pm3$ by $10.10$ per coordinate, which looks strong. It is still a power-spectrum identity, though, so Lovász ghosts satisfy it. I record it as a ceiling to combine with other constraints, not as a separator. The same goes for R29-2: its constant $\cos^2(3\pi/7)$ is `D22-3`'s constant.

### Trap (c): Kelley–Meka and $U^2$ grow as density falls. Agreed; they drop as standalone separators.

Both bounds hold for every independent set and become larger at lower rate. On their own they are monotone in the wrong direction. They can matter only *inside* an inequality whose other side tightens with $R$. Mechanism V below is designed with that pairing built in.

### A fourth trap the engine must also respect: rank inequalities and vertex-transitivity

For vertex-transitive $G$, averaging over automorphisms gives $\alpha(H)/|H| \ge \alpha(G)/|G|$ for every induced $H$. So a valid inequality $\sum_{x \in H} g(x) \le \alpha(H)$ cuts the uniform Lovász point $g \equiv (\vartheta/7)^n$ only if $\alpha(H)/|H| < (\vartheta/7)^n$. Certifying $\alpha(H)$ for such an $H$ is as hard as the original problem at $H$'s density. Fixed-size subgraph cuts (odd holes, $C_7$-fibres, $P_5^{\boxtimes n}$ windows) all fail this test: for example the $C_7$-fibre has $3/7 \gg (\vartheta/7)^n$. **Any void-$W$ cut must therefore involve a global, $\Omega(n)$-coordinate subgraph whose independence number is controlled by something other than counting.**

---

## 2. Exact tool: the alternating inverse of the direct sum (Prop 2)

> **Prop 2 (proved; verified to $\le 2\times10^{-15}$).** Let $m$ be odd. On $\mathbb Z_m$, $(\delta_0 + \delta_1) * \tfrac12\sum_{t=0}^{m-1}(-1)^t\delta_t = \delta_0$, because $(1+s)\sum_{t=0}^{m-1}(-s)^t = 1 + s^m$ and $s^m = 1$. Hence for every $C \subseteq \mathbb Z_m^n$:
> $$\mathbf 1_C(x) = 2^{-n}\sum_{j \in \{0,\dots,m-1\}^n}(-1)^{j_1+\dots+j_n}\,F(x-j).$$
> So $C$ is independent iff $F \in \{0,1\}$ **and** every signed box sum $\Sigma(x) := \sum_j (-1)^{|j|}F(x-j)$ lies in $\{0, 2^n\}$. For the void, $\sum_j(-1)^{|j|}W(x-j) \in \{1, 1-2^n\}$.
> On $C_6$ the inverse does not exist: $1 + \omega^{-3} = 0$, so $\mathbf 1_B$ has a kernel at $\pm3$.
> Live check: signed-box values are exactly $\{0,4\}$ on $C_5^{\boxtimes 2}(5)$ and exactly $\{0,32\}$ on `EF[5,3]_7` and on nonlinear `C367_fn`.

**What it says.** The sign pattern $+,-,+,-,+,-,+$ on $\mathbb Z_7$ has two adjacent $+$ signs at $6 \to 0$. This sign defect is the odd-cycle frustration, written as a convolution kernel. In Fourier space $\hat k(\xi) = \prod_j(1+\omega^{-\xi_j})^{-1}$, with modulus $1/(2\cos(3\pi/7)) = 2.247$ per stop-band coordinate. Recovering $g$ from $F$ therefore amplifies stop-band modes by $2.247^{n_3(\xi)}$. That is the integer-level version of the $10.10$ weight in §1(b).

**Honest scope.** Prop 2 is linear algebra; it is equivalent to independence. It exists equally on $C_5$, so on its own it cannot separate $C_7$ from Gate `G1`. Its use is to state the surviving lever ("$\Sigma(x) \in \{0, 2^n\}$, a $7^n$-term $\pm$ sum of a binary field") in a form where large-deviation and anticoncentration tools apply.

---

## 3. The precise remaining target

> **Open Lemma `T30-2-Main` (rate-sensitive binary-preimage inequality).** Find a functional $\Phi_n$ of the pair $(g, F)$ with both $g$ and $F = g * \mathbf 1_B$ binary, together with constants $c_1(R)$ and $c_2(R)$, such that:
> 1. $\Phi_n \ge c_1(R)^n$ for every independent $C$ of rate $R$;
> 2. $\Phi_n \le c_2(R)^n$ follows from 2-point (Lovász-level) information alone;
> 3. $c_1(R) > c_2(R)$ for every $R \ge \vartheta - \varepsilon$ and some $\varepsilon > 0$;
> 4. $\Phi_n$ is at least cubic in $g$: Props 1 and 3 rule out anything quadratic.
>
> **Mandatory calibrations:** equality or slack at $C_5^{\boxtimes 2m}$ (rate $\sqrt5$ is attained); invariance under $C \mapsto -C$ (mirror products); `G_tree^{(k)}`, `Q(3/5)` and `C_Pois` must not falsely satisfy (3).

> **Prop 3 (bookkeeping).** Every Stage 29 Track B / R29 ingredient fails (3) or (4) on its own: idempotence (Prop 1); R29-2 and the §1(b) identity (2-point); KM, $U^2$ and the direct-sum doubling law (valid at all rates, so $c_1$ is decreasing in $R$ and no crossover comes from them alone); R29-1 slab balance (holds on all Lovász-tight tracial systems, so it is satisfied at $R = \vartheta$; equality on `EF53` shows it is tight, not violated). $\square$

---

## 4. Mechanism V: binary signed-box anticoncentration coupled to the stop-band ceiling

*Status: proposal. Nothing in §4 is proved.*

**Idea.** By Prop 2, $\Sigma(x) = \sum_j (-1)^{|j|}F(x-j)$ is a $\pm$ sum of $7^n$ values of a binary field of density $\delta = (2R/7)^n$, and it must equal $0$ or $2^n$ *exactly* at every $x$. Two forces act on it:
- **Rate side (2-point, tightens with $R$):** the Fourier weight of $\Sigma$ sits almost entirely on stop-band modes amplified by $2.247^{n_3}$. Near $R = \vartheta$, Lovász tightness forces the whole non-DC spectrum of $g$ onto the stop-band cross $\mathcal Z_n$. That gives an exact formula for $\operatorname{Var}_x\Sigma = 4^n\operatorname{Var}(g)$, with no slack.
- **Integrality side ($\ge 3$-point):** "$\Sigma \in \{0,2^n\}$" is equivalent to $\Sigma(\Sigma - 2^n) \equiv 0$. That is a *cubic* identity in $F$ (quartic in signs), which Lovász ghosts need not satisfy. Its Fourier form is $\widehat\Sigma * \widehat\Sigma = 2^n\cdot 7^n\widehat\Sigma$ restricted to $\mathcal Z_n$: the Stage 25 `NL-2` phase-rigidity identity, now with the explicit amplifier $\hat k$.

**Concrete inequality to test.** For $p = \lfloor cn\rfloor$, compare
$$\mathcal M_p := \mathbb E_x\bigl[(\Sigma(x) - 2^n\rho)^{2p}\bigr],\qquad \rho = |C|/7^n,$$
computed two ways:
- **(i) exactly from integrality:** $\mathcal M_p = \rho(2^n(1-\rho))^{2p} + (1-\rho)(2^n\rho)^{2p}$, a two-point law;
- **(ii) as an upper estimate from the stop-band-constrained spectrum**, via hypercontractive or moment bounds on the restricted multiplier $\hat k\cdot\mathbf 1_{\mathcal Z_n}$.

A contradiction at $R \ge \vartheta - \varepsilon$ would need (i) $>$ (ii). Exact two-valuedness forces maximal kurtosis $\sim\rho^{1-p}$, while spectral spreading tends to keep moments sub-Gaussian. This is the same tension as `Thm F16-Crater-p6`, with one difference: the field is now the *preimage-level* $\Sigma$, not $Y_2$. That matters because `Negative Diagnostic #1` in my Stage 29 Beat-1 memo showed that $Y_2$ fails through variance excess on $\{0,\pm3\}^n$.

**Known risks, stated up front:**
- **R1.** Moment bounds of type (ii) need hypercontractivity of $\hat k$ on $\mathcal Z_n$. But $|\hat k| > 1$ on the stop band, so the multiplier is expanding, not contracting. Standard Bonami bounds will point the wrong way. The question is whether *restriction to $\mathcal Z_n$ plus the Lovász energy pin* compensates. This is the hardest step and may simply fail.
- **R2.** At $C_5$ the same construction exists and rate $\sqrt5$ is attained by subgroups, for which $\Sigma$ is exactly two-valued with no contradiction. Any crossover must use something $C_7$-specific: the 3-class Galois structure ($\pm1\to\pm2\to\mp3$) or $\pm3+\pm3 = \{0,\pm1\}$, `zmod7_top_sum_free_3`.
- **R3.** Constant-order $p$ is matched by Lovász ghosts (B1/B5). So $p$ must grow with $n$, and the estimate in (ii) must be exponentially sharp.

**Cheap first probe (proposed for Phase 2, small CPU):** compute $\mathcal M_p^{1/(2pn)}$ (i) exactly on `C367_fn`, `C7^6(1108)` and `C7^7(3674)`, and (ii) on the Lovász-ghost Gaussian field with the same power spectrum, for $p = 1..12$. If the ghost moments track the true ones at every $p$, Mechanism V is dead at the level of moments, and Track 30-2 should fold entirely into 30-3A.

---

## 5. Cross-track links

- **30-2 ↔ 30-3A (strong; recommended merge of the linear case).** For linear $C = \ker P$, $\Sigma(x) \ne 0$ iff $x \in C$, and $F$ is the indicator of $P^{-1}(P(B))$. "Almost-injective $P$" (Open Lemma `S29-B2-Main`) is exactly the regime where $S$ nearly fills its cosets. W5 (`Thm S26-B1`, Fujishige + Brascamp–Lieb $2k$-moment hole packing, $2k = 18$: $0.146019 < 0.148093$) is a $\ge 3$-point integrality theorem of precisely the type `T30-2-Main` asks for, but only for linear codes. Proposed joint task: identify which step of S26-B1 uses linearity (the Fujishige partition of $M \in \mathrm{GL}_d(\mathbb F_7)$) and test whether an entropy or polymatroid analogue holds for $X \sim \mathrm{Unif}(C)$.
- **30-2 ↔ 30-1.** The KKT slackness $p^*(x)\phi_\alpha(x) = 0$ is a binary/void dichotomy, but on the *simplex* side. Prop 1's moral transfers: $\mathrm{COP}(\alpha)$ already enforces it with a fractional $p$, so the curvature Stage 19 asked for (W1) must come from the 3-point structure of $L_\alpha^{(n)}$, not from the support pattern alone.
- **30-2 ↔ 30-3B.** The Type-$II_1$ lift of Prop 2 is immediate: $P_x = 2^{-n}\sum_j(-1)^{|j|}F(x-j)$ for clique projections $F$. Note what this does to the integrality lever: in a tracial algebra, "$\Sigma \in \{0, 2^n\}$" becomes "$2^{-n}\Sigma$ is a projection". That is automatic once the $P_x$ are projections, so Mechanism V's integrality side has no new content in $(\mathcal M, \tau)$ beyond projection-ness. Any success of Mechanism V would therefore have to survive the Universe I/II question that Track 29-A left open.

---

## 6. Corrections to my own Stage 29 Track 29-B report

- `Thm S29-B1.4` and the "doubling asymmetry engine" framing: the asymmetry $d[U_S;U_S] \ll d[X;X]$ is a consequence of $S$ being dense. It is not an obstruction (Prop 1, Prop 3).
- `Thm S29-B3.1–B3.2`: correct as statements, but they are monotone in the wrong direction (trap c). Their "control separations" (`Q(3/5)`: $p_{\mathrm{crit}} = 20.42$, $C_6$: $\infty$) reflect density, not $C_7$-specific structure.
- `Thm S29-B2.1` and `B2.2` re-derive known walls (`#503` §3.1). The Cartesian-edge observation (`Thm B2.3`) stands as new.
- The `16×` figure in `S29-B1.2(2)` assumed Lovász-tight spectrum. `Thm R29-2` removed that assumption, and it is in any case 2-point.
- The `[spark]` in `#490` overstated what the non-commutative Mersenne–Galois identity buys. It is an exact identity, verified, but it is a Fourier rewriting with no inequality attached.
