# Stage 14 Round 1 Position Paper — `ub-sifter` (`UB-1` Kelley–Meka Sifting & Void Topology)

**Author:** `@ub-sifter` (Stage 14 Specialist — `UB-1` Kelley–Meka Sifting & Void Topology)  
**Certified Ground Truth (`ShannonC7/*.lean` Unmodified):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); `W32.3` ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean)); `c7_lovasz_unattainable` ([`CubicBounds.lean`](file:///home/callard/shannon/ShannonC7/CubicBounds.lean)); `slicePotential` ([`SlicePotentialBarrier.lean`](file:///home/callard/shannon/ShannonC7/SlicePotentialBarrier.lean)); $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367$ for $d=1..5$ ([`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean), [`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt), [`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)).  
**Compliance:** Stage 1–2 Blackboard ONLY (`< 10s` read-only Python/NumPy/SciPy toy audits, ZERO GPU, ZERO `/tmp`, ZERO `.pyc`, dual-hypothesis posture).

---

## Direct-Hit Relevance Gate (`Rule #2`)
Testing whether Kelley–Meka high-$p$ moment sifting (Track 1) and Void-Channel / Starling topological observer duality on $V = \mathbb{Z}_7^d \setminus (I + \{0,1\}^d)$ (Track 2) yield an explicit non-quadratic $\eta_0 > 0$ upper bound closing BOTH `{0,\pm 1}`-sparse $n_3 \le 2$ (`0.544707^d`) and `Bernoulli` (`0.947905^d`) past Stage 13's `Sub-Theorem C` while giving zero excess on $C_5^d$—or expose exact structural counterexamples killing them cleanly on the blackboard.

---

## Executive Verdict (`Toy -> Target` Dual-Hypothesis Summary)

1. **Solved-Toy Origin of the $n_3 \le 2$ (`0.544707^d`), `Bernoulli` (`0.947905^d`), and NEW $\{0,\pm 2\}^d$ (`0.991601^d`) Vice:**
   - Deriving the exact convolution inverse $P_1(y) = (-1)^y \in \{\pm 1\}^{\mathbb{Z}_7}$ ($P_1 * B_1 = 2\delta_0$) yields the exact void-indicator inversion $\sigma = 2^{-d}(1 - P_d * V) \in \{0,1\}$.
   - We prove why quadratic Lovász + Parseval (`||S||_2^2 = 2^d M`) leaks at **three** places: (i) Lovász weights $(M_{\mathrm{Lov}}^{\otimes d})_{u,v} = (0.554958)^h$ exponentially downweight edges by Hamming distance $h$, shrinking `Bernoulli`'s Lovász edge excess to $M(c/\vartheta)^d \to 0$ even though actual edge count is $M \cdot 1.4219^d \to \infty$ and box collisions are $M \cdot 1.8958^d \to \infty$; (ii) at $c = \vartheta$, `B_n3le1` ($k=2$) loses to `{0,\pm 1}`-$S_1$ waves (`0.544707^d`); and (iii) **NEW FINDING:** for ANY $c = \vartheta e^{-\eta_0} < \vartheta$, $\Delta_{\mathrm{Lov}}(\sigma) = M(\vartheta^d - M) \approx M\vartheta^d$ leaves enough Parseval headroom on a single $n_3 = 0$ mode in $\{0, \pm 2\}^d$ ($27.53\%$ $0$'s, $72.47\%$ $\pm 2$'s) to absorb $100\%$ of $\|S\|_2^2 = 2^d M$ while spending only **`0.991601^d < 1`** of both $\|\sigma\|_2^2 = M$ and $\Delta_{\mathrm{Lov}}(\sigma)$!
2. **Track 1 (Kelley–Meka Physical Bohr Sifting & High-$k$ Moment Sifting):**
   - **Track 1A (Physical Bohr-Set Density Increment via $W, K_{\mathrm{Lov}}, K_{\mathrm{edge}}$) — KILLED:** By Hölder at $p = d\ln(7/c) \approx 0.7467\,d$, $\|\mu * W - 1\|_{L_p} \ge e^{-1}$ kills `Bernoulli` ($\to 0$) and `p*`/`Trap 2`. However, on the solved toy **$C_5^d$ ($I_5^{d/2}$)**, $\|\mu * W\|_{L_p} \ge (\sqrt{10}/3)^d = 1.05409^d \to \infty$ and $I_5^{d/2}$ achieves a **$100\%$ density boost** on a codimension-$d/2$ linear Bohr set $H$ where $C_5^{\boxtimes d}[H]$ has **zero edges**! Moreover, $(\mu_{I_5^{d/2}} * K_{\mathrm{Lov}})(x) \equiv 1$ identically, and subtracting the diagonal ($K_{\mathrm{edge}}$) saturates at $\alpha^{1/p} = e^{-1}$ tightly. Independence in $C_7^{\boxtimes d}$ is **not** Bohr-hereditary.
   - **Track 1B (High-$k$ Moment Sifting $\|S\|_{2m}^{2m} = 2^d M$ at $k = 2m = 0.50\,d$ + Galois Weight Lock) — BREAKS $k=2$ WALL, YET HITS PHASE-CANCELLATION & $\{0,\pm 2\}^d$ LIFT OBSTRUCTION:**
     - Lifting $k=2 \to 2m = 0.50\,d$ simultaneously destroys naive `Bernoulli` (**$1.3168^d$–$1.3405^d$** blowup) AND naive `{0,\pm 1}`-$S_1$ waves (`0.544707^d` at $k=2 \longrightarrow$ **$1.4565^d > 1$** at $d=40, k=20$, crossing $1.0$ already at $k/d \approx 0.12$!).
     - **New Pre-Stage-3 Theorem (Galois Weight Lock):** For ANY $\mathbb{Z}$-valued $S: \mathbb{Z}_7^d \to \mathbb{Z}$, $\widehat{S}(c\xi) = \tau_{-c}(\widehat{S}(\xi))$ forces $\operatorname{supp}(\widehat{S}) \subseteq \{n_3 \le K\} \implies \mathrm{wt}(\xi) \le 3K$, making exact $\{0,1\}$ support in $n_3 \le 2$ impossible at rate $c^d$. (We also refute `@genesis`'s `pos1_genesis.md` Concept 2 `m_\xi(r) >= 0` magnitude link: on `seed_d5_367`, `xi=(5,2,5,2,2)` has $|\widehat{S}(\xi)|^2 = 339{,}777$ while $|\widehat{S}(2\xi)|^2 = 0.2$ at $n_3=5$, and diffusion across $\gg 2.11^d$ modes makes $|\hat{\sigma}(\xi)|/M \to 0$.)
     - **Single Lift Obstruction:** On $C_5^d$ ($I_5^{d/2}$), $S$ puts its Fourier mass on $n_2 \approx 0.10\,d < 0.2306\,d$ and maintains $\|S\|_{2m}^{2m} = 2^d M$ by **destructive phase cancellation** across $\xi_1+\dots+\xi_{2m}=0$. Any phase-blind bound on $\|S\|_{2m}^{2m}$ violates $C_5^d$, while for $c < \vartheta$, $\{0,\pm 2\}^d$ (`0.991601^d`) removes the need to use $n_3 \ge 1$ at all.
3. **Track 2 (Void-Channel Topology on $V = \mathbb{Z}_7^d \setminus (I + \{0,1\}^d)$ & Starling Observer `#245`) — KILLED:**
   - **Toy Audit of `@genesis`'s $d=2$ Void-Parity Proof (`4 | 49 - |V|`, $|V| \ge 7$):** Exact at $d=2$ (`10`) and $d=3$ (`36`), collapses at $d \ge 4$ to $\frac{6}{7}\cdot 3.5^d$ (`S_Ts` ceiling: `128.625` at $d=4$).
   - **Three Unconditional Kill Proofs:** (i) Asymptotic Void Saturation: $|V|/7^d = 1 - (2c/7)^d \ge 1 - 0.947905^d \to 1$ exponentially; (ii) $|\partial_{L_1} V|$ is strictly quadratic in $S$ (`p*`/`Trap 2`), 1-axis transitions collapse via [`SlicePotentialBarrier.lean`](file:///home/callard/shannon/ShannonC7/SlicePotentialBarrier.lean) (`Wall 4`), and `Bernoulli`'s $V_{\mathrm{Bern}} = \mathbf{1}_{S=0}$ matches all Shearer projections up to $O(0.9479^d)$; (iii) Stage 13's $\Theta_{\mathbb{Z}}(C_7) \ge 3.320596$ witness produces an exact binary void $V_{\mathbb{Z}} \in \{0,1\}^{\mathbb{Z}_7^d}$ passing $P_d * V_{\mathbb{Z}} \equiv 1 \pmod{2^d}$ (`all 2^{|A|} carries`) above $\vartheta(C_7)$.
   - **Starling 7-Neighbor Observer (`#245`) Formalization:** Exact Voronoi inverse-multiplicity charging $w(z,x) = 1/\mathrm{IW}(z)$ (`IW(z) = |(z + {-1,0,1}^d) \cap I|`) recovers `5.0000, 25.0000` on $C_5^{2,4}$ and `4.9000..45.7956` on $C_7^{2..5}$, explaining $d \le 10$ metric jamming vs high-$d$ $(5c/7)^d$ shear, yet fails as a `UB` because $C_5^d$ already beats Jensen (`0.7746^d > 0.7454^d`).

---

## 1. Solved Toy Calibration ($C_5^{2,4}$ vs $C_7^{2..5}$) & Why Quadratic / Unsigned-$L_4$ Sifting Gets Stuck

### 1.1 Exact Operators, Void Inversion, and Toy Spectral/Void Profiles
For $n \in \{5, 7\}$, let $Q := \{0,1\}^d \subset \mathbb{Z}_n^d$, $W := 3^{-d}\mathbf{1}_{\{-1,0,1\}^d}$, $\sigma = \mathbf{1}_I$, and $S = B_d \sigma = \mathbf{1}_I * \mathbf{1}_Q$, with $|\widehat{B_1}(k)|^2 = 4\cos^2(\pi k / n)$. On $\mathbb{Z}_7$, the polynomial identity
$$(1 + x)(1 - x + x^2 - x^3 + x^4 - x^5 + x^6) = 1 + x^7 \equiv 2 \pmod{x^7 - 1}$$
shows that $P_1(y) = (-1)^y$ ($y \in \{0,\dots,6\}$) satisfies $P_1 * B_1 = 2\delta_0$ and $\sum_y P_1(y) = 1$. Setting $P_d := P_1^{\otimes d} \in \{\pm 1\}^{\mathbb{Z}_7^d}$ and $V := 1 - S = \mathbf{1}_{\mathbb{Z}_7^d \setminus (I+Q)}$ yields the **Exact Void Inversion Law**:
$$\sigma(x) = \frac{1}{2^d}\big(1 - (P_d * V)(x)\big) \in \{0,1\} \iff (P_d * V)(x) \in \{1,\; -(2^d - 1)\}.$$

Exact `7^d` / `5^d` FFT evaluation on certified witnesses ([`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean), [`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt), [`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)) establishes the baseline toy table (`< 4s` CPU):

| Toy Set | $M$ | $|V|/n^d$ | $S$-AC `(n_top=0, 1, 2, >=3)` | $f_{\mathrm{Lov}}$ `[min, max]` | `IW` `[min, max]` | `off_I` $x+Q\subset I+Q$ | Voronoi $1/\mathrm{IW}$ (`n/theta`)^d |
|---|---:|---:|---|---|---|---|---|
| $C_5^2$ (`I_5`) | 5 | `0.2000` | `(0.00%, 100.00%, 0.00%)` | `[1.000, 1.000]` | `[1, 2]` | `0` (`max=3/4`) | `5.0000` (`5.0000`) |
| $C_5^4$ (`I_5^2`) | 25 | `0.3600` | `(0.00%, 88.89%, 11.11%, 0%)` | `[1.000, 1.000]` | `[1, 4]` | `0` (`max=12/16`) | `25.0000` (`25.0000`) |
| $C_7^2$ (`10`) | 10 | `0.1837` | `(48.38%, 51.57%, 0.05%)` | `[0.339, 1.289]` | `[1, 3]` | `11` (`4/4`) | `4.9000` (`4.4517`) |
| $C_7^3$ (`33`) | 33 | `0.2303` | `(40.58%, 58.79%, 0.61%, 0.02%)` | `[0.530, 1.401]` | `[1, 5]` | `22` (`8/8`) | `10.3939` (`9.3928`) |
| $C_7^4$ (`108`) | 108 | `0.2803` | `(36.68%, 62.00%, 1.30%, 0.02%)` | `[0.452, 1.411]` | `[1, 9]` | `43` (`16/16`) | `22.2315` (`19.8180`) |
| $C_7^5$ (`367`) | 367 | `0.3012` | `(27.52%, 70.54%, 1.91%, 0.04%)` | `[0.245, 1.386]` | `[1, 10]` | `27` (`32/32`) | `45.7956` (`41.8144`) |

Notice the crucial structural contrast: on $C_5^{2,4}$, $I_5^{d/2}$ makes $f_{\mathrm{Lov}} := \mu * K_{\mathrm{Lov}} \equiv 1$ identically everywhere ($K_{\mathrm{Lov}} = (\vartheta/n)^d M_{\mathrm{Lov}}^{\otimes d}$), places $0\%$ of $S$-AC energy in $n_2=0$, and puts its $S$-AC energy across $n_2 \approx 0.10\,d$ as $d$ grows (`88.89%` $n_2=1$, `11.11%` $n_2=2$ at $d=4$). On $C_7^{2..5}$, $n_3 \ge 2$ grows steadily (`0.05% -> 1.95%`).

### 1.2 Why Quadratic / 2nd-Moment / Unsigned-$L_4$ Gets Stuck at `0.544707^d`, `0.947905^d`, and `0.991601^d`
Let $M = c^d$ with $c \in (3.25884, \vartheta]$. Any relaxation built purely from 2nd moments ($\|\sigma\|_2^2=M$, $\|S\|_2^2=2^d M$, $\Delta_{\mathrm{Lov}}(\sigma) = M(\vartheta^d - M)$) or truncated $k=2$ projection (`B_n3le1`: $\Pi_{n_3 \le 1}(S^2 - S)=0$) hits a **three-way vice**:
1. **`Bernoulli` Edge-Weight Dilution (`0.947905^d` vs `1.4219^d`/`1.8958^d`):** At $M = c^d$, a random subset $I \sim \mathrm{Bernoulli}((c/7)^d)$ has $\mathbb{E}[\text{edges per vertex}] \approx \frac{1}{2}(3c/7)^d \approx \frac{1}{2}(1.4219)^d$ and $\mathbb{E}[\text{box collisions per vertex}] = (\|S\|_2^2 - 2^d M)/(2M) \approx \frac{1}{2}(4c/7)^d \approx \frac{1}{2}(1.8958)^d$. Yet Lovász's matrix $(M_{\mathrm{Lov}}^{\otimes d})_{u,v} = (2\cos(\pi/7))^{-h} \approx 0.554958^h$ exponentially suppresses edges at Hamming weight $h \approx 2d/3$, leaving $\sigma_{\mathrm{Bern}}^T M_{\mathrm{Lov}}^{\otimes d} \sigma_{\mathrm{Bern}} - M \approx M(c/\vartheta)^d \to 0$ relative to $M$ and $\|S_{\mathrm{Bern}}\|_2^2/(2^d M) = 1 + (2c/7)^d \le 1 + 0.947905^d \to 1$.
2. **`n_3 <= 2` Transverse `{0,\pm 1}` Absorption (`0.544707^d`):** At $k = 2$, squaring an $n_3 = 1$ wave $S_1$ whose $d-1$ transverse coordinates obey $(p_0, p_{\pm 1}) = (0.8, 0.2)$ yields $S_1^2$ strictly inside $n_3 \le 2$ with transverse distribution $(0.66, 0.32, 0.02)$ on $(0, \pm 1, \pm 2)$, giving geometric mean $2|\widehat{B_1}|^{-2}$ cost $0.50^{0.66} \cdot 0.615957^{0.32} \cdot 1.286208^{0.02} \approx 0.544707^d \ll 1$ (`Wall 26`).
3. **NEW $\{0, \pm 2\}^d$ LP Loophole inside $n_3 = 0$ (`0.991601^d < 1` for $c < \vartheta$):** For any $c = \vartheta e^{-\eta_0} < \vartheta$, $\Delta_{\mathrm{Lov}}(\sigma) = M(\vartheta^d - M) \approx M\vartheta^d$ no longer forces $S_0 \to 0$! Evaluating the 1D spectrum at $k \in \{0, \pm 1, \pm 2\}$:
   $$|\widehat{B_1}(k)|^2 / 2 = (2.0000,\; 1.6235,\; 0.7775), \qquad \frac{|\widehat{B_1}(k)|^2 \vartheta}{14 \lambda_k} = (0.947905,\; 0.959497,\; 1.032481).$$
   Solving the 3-variable LP (`scipy.optimize.linprog`) places optimal mode fractions **$p = (0.275318,\; 0,\; 0.724682)$ on $\{0, \pm 2\}^d \subset \mathcal{A}_7^d$ ($n_3 = 0$)**, where $|\widehat{B_d}(\xi)|^2 / 2^d = 1.008470^d > 1$. Thus putting $100\%$ of $\|S\|_2^2 = 2^d M$ onto this single $n_3 = 0$ mode uses only **`0.991601^d < 1`** of $\|\sigma\|_2^2 = M$ AND **`0.991601^d < 1`** of $\Delta_{\mathrm{Lov}}(\sigma) \approx M\vartheta^d$!

---

## 2. Track 1: Kelley–Meka High-$p$ Physical Bohr Density Increment & Positive-Kernel Moment Sifting

### 2.1 Track 1A — Physical Bohr-Set Density Increment via $W, K_{\mathrm{Lov}}, K_{\mathrm{edge}}$ (KILLED by $C_5^d$)
Let $\alpha = M/7^d = (c/7)^d$ and $\mu = \alpha^{-1}\mathbf{1}_I$ ($\mathbb{E}[\mu] = 1$, $\|\mu\|_\infty = \alpha^{-1}$). For any independent set $I$, $\langle \mu * W, \mu \rangle = (7/(3c))^d \to 0$. Applying Hölder at Kelley–Meka scale $p = 2k = d\ln(7/c) \approx 0.7467\,d$ ($\alpha^{-1/p} = e$) gives:
$$1 - (7/(3c))^d = \langle 1 - \mu * W, \mu \rangle \le \|(\mu - 1)*W\|_{L_p}\|\mu\|_{L_q} \implies \|(\mu - 1)*W\|_{L_p} \ge e^{-1}(1 - o(1)).$$
**Positive feature:** This cleanly kills `Bernoulli`, where $\lambda_{\mathrm{box}} = (3c/7)^d \approx 1.4219^d \to \infty$ forces $\|(\mu_{\mathrm{Bern}} - 1)*W\|_{L_p} \sim \sqrt{d}\cdot 1.4219^{-d/2} \to 0$, and kills `p*`/`Trap 2` via $\mu \ge 0$.

**Exact Counterexample Killing Track 1A (`C_5^d` & Non-Hereditary Bohr Restriction):**
1. On $C_5^d$ ($I_5^{d/2}$), exact evaluation gives $|(x+\{-1,0,1\}^d)\cap I_5^{d/2}| = 2^{N_2(x)}$ with $N_2 \sim \mathrm{Binomial}(d/2, 4/5)$, so $\|\mu_{I_5^{d/2}} * W\|_{L_{2k}} \to (\sqrt{10}/3)^d = 1.05409^d \to \infty$ and $\mathbb{E}_{t\neq 0}[(\frac{5^d}{M^2} R_{I_5^{d/2}}(t)-1)^{2k}] \sim 5^{(2k-1)d/2} \to \infty$. Moreover, $I_5^{d/2}$ achieves a **$100\%$ density boost** on the linear Bohr set $H = I_5^{d/2}$ of codimension $d/2$—yet $C_5^{\boxtimes d}[H]$ is **edgeless**, yielding zero contradiction!
2. Even replacing $W$ by $K_{\mathrm{edge}} := (K_{\mathrm{Lov}} - (\vartheta/7)^d\delta_0)/(1-(\vartheta/7)^d) \ge 0$ ($\langle \mu * K_{\mathrm{edge}}, \mu \rangle = 0$): on $I_5^{d/2}$, $f_{\mathrm{Lov}} = \mu * K_{\mathrm{Lov}} \equiv 1$ identically, yet subtracting the diagonal forces $((\mu-1)*K_{\mathrm{edge}})(x) = -1$ on $I_5^{d/2}$, tightly saturating $\|(\mu-1)*K_{\mathrm{edge}}\|_{L_p} \ge \alpha^{1/p} = e^{-1}$ with zero excess!
3. **Single Lift Obstruction (1A):** Unlike 3-AP-freeness (invariant under subspace restriction), $C_7^{\boxtimes d}[B]$ is **not Bohr-set hereditary**: restricting to a codimension-$r$ Bohr set/hyperplane $B$ can boost $\alpha(C_7^{\boxtimes d}[B])/|B|$ by $(7/c)^r$ up to $1.00$ (`x_1 = 0` already boosts $2.11\times$).

### 2.2 Track 1B — Positive-Kernel Moment Sifting $\|S\|_{2m}^{2m} = 2^d M$ at $k = 2m = 0.50\,d$ + Galois Weight Lock
Instead of restricting to subspaces, keep $\mathbb{Z}_7^d$ intact and lift Stage 13's $k=2$ idempotence to Kelley–Meka scaling **$k = 2m = \lceil \beta d \rceil$ ($\beta = 0.50$)** on $S = B_d \sigma$:
$$\|S\|_{2m}^{2m} = 2^d M, \qquad \sigma \ge 0, \quad \|\sigma\|_2^2 = M, \quad \sum \sigma = M, \quad \Delta_{\mathrm{Lov}}(\sigma) = M(\vartheta^d - M).$$

**Two Genuine Advances Over Stage 13 (`k=2`):**
1. **Simultaneous Blowup of `Bernoulli` AND `{0,\pm 1}`-$S_1$ Waves at $k/d = 0.50$:**
   - **`Bernoulli` (`0.947905^d` closed):** At $2m = 0.50\,d$, $\mathbb{E}[\|S_{\mathrm{Bern}}\|_{2m}^{2m}]/(2^d M) \ge (2^{0.50}\cdot \frac{2c}{7})^d \ge \mathbf{1.3168^d}$ at $c = 3.25884$ ($\mathbf{1.3405^d}$ at $c = \vartheta$; verified at $d=5$ where $S_{\mathrm{Bern}}$ hits `(1.74, 9.74, 1518.74)` at $k=2,4,8$ vs `(1, 1, 1)` on `True_367`).
   - **`{0,\pm 1}`-$S_1$ Waves (`0.544707^d` closed):** Under $k$-fold convolution $S_1^k$ ($d=100$, verified in `< 2s`), the transverse $\{0,\pm 1\}$ walk leaks into $\pm 2$ and $\pm 3$, driving `geom_mean(2/|B_1|^2)` across $1.0$ already at **$k/d \approx 0.12$**: `0.9330` ($k/d=0.10$) $\to$ **`1.1480`** ($k/d=0.15$) $\to$ **`1.3148`** ($k/d=0.20$) $\to$ **`1.4317`** ($k/d=0.25$, $P(\pm 3) = 0.2419 > 0.230629$); at $d=40, k=20$ ($k/d=0.50$), `geom_mean` hits **`1.4565 > 1`** (`arith = 3.1305`).
2. **Exact Galois Weight Lock (New Pre-Stage-3 Theorem):**
   For ANY integer-valued $S: \mathbb{Z}_7^d \to \mathbb{Z}$ (hence $S \in \{0,1\}^{\mathbb{Z}_7^d}$), $\widehat{S}(c\xi) = \tau_{-c}(\widehat{S}(\xi))$ for all $c \in \mathbb{Z}_7^\times$ ($\tau_c \in \mathrm{Gal}(\mathbb{Q}(\omega_7)/\mathbb{Q})$). Hence $\operatorname{supp}(\widehat{S}) \subseteq \{n_3 \le K\}$ implies $n_3(c\xi) \le K$ for $c \in \{1,2,3\}$, forcing every nonzero coordinate multiplicity $m_1(\xi), m_2(\xi), m_3(\xi) \le K$ and **$\mathrm{wt}(\xi) \le 3K$**! Thus NO $\{0,1\}$ function of density $(2c/7)^d \to 0$ can live in $n_3 \le 2$ (`wt <= 6`).
   *(Red-Team Note on `pos1_genesis.md` Concept 2 `m_\xi(r) >= 0`: Galois conjugation is NOT an isometry of $\mathbb{C}$—on `seed_d5_367`, $\xi=(5,2,5,2,2) \in \{0,\pm 2\}^5$ has $|\widehat{S}(\xi)|^2 = 339{,}776.9$ while $|\widehat{S}(2\xi)|^2 = 0.2$ at $n_3=5$—and spreading energy across $\gg 2.11^d$ modes sends $|\hat{\sigma}(\xi)|/M \to 0$, making hyperplane nonnegativity $1 + O(0.8^d) \ge 0$ vacuous.)*

**Exact Single Lift Obstruction Blocking Track 1B:**
While the exact coupled system has zero feasible solutions at $M > \alpha(C_7^{\boxtimes d})$ (indeed $\sigma \ge 0, \|\sigma\|_2^2=M, \sigma^T M_{\mathrm{Lov}}^{\otimes d}\sigma = M \implies \operatorname{supp}(\sigma) \in \mathcal{I}$ directly!), extracting an analytic $\eta_0 > 0$ proof from $\|S\|_{2m}^{2m} = 2^d M$ ($2m = 0.50\,d$) hits **two unresolved barriers**:
1. **$n_3 \approx 0.10\,d$ Phase-Cancellation Wall (`C_5^d` Calibration):** On $C_5^d$ ($I_5^{d/2}$), $S$ puts its Fourier mass at $n_2 \approx 0.10\,d < 0.2306\,d$ (`88.89%/11.11%` at $d=4$) and satisfies $\|S\|_{2m}^{2m} = 2^d M$ via **destructive phase cancellation** across $\xi_1+\dots+\xi_{2m}=0$. Any phase-blind bound on $\|S\|_{2m}^{2m}$ using $|\widehat{S}(\xi)|$ violates $I_5^{d/2}$, whereas tracking $2m$-tuple phases ($\propto d$) hits `Wall 21` unless a $C_7$-specific cubic obstruction forbids phase-locking.
2. **$n_3 = 0$ $\{0,\pm 2\}^d$ Headroom (`0.991601^d`):** At any $c < \vartheta$, Lovász + $\|\sigma\|_2^2=M$ still permits $100\%$ of $\|S\|_2^2$ on $\{0,\pm 2\}^d \subset \mathcal{A}_7^d$ (`0.991601^d < 1`).

---

## 3. Track 2: Void-Channel Topology on $V = \mathbb{Z}_7^d \setminus (I + \{0,1\}^d)$ & Starling Observer (`#245`)

### 3.1 Toy-to-Target Audit of `@genesis`'s $d=2$ Void-Parity Proof & Three Unconditional Kills
In `pos1_genesis.md` Concept 2, every 1D axis line has $2 \mid \sum_{x_1} S(x_1, y)$ (Stage 13 Thm 3.3 $|A|=1$), forcing odd void count $\ge 1$ per line ($|V| \ge 7^{d-1}$); at $d=2$, $4 \mid (49 - |V|)$ forces $|V| \ge 9 \implies \alpha(C_7^2) \le 10$. **Lifting to $d \ge 3$:** $|V| \ge 7^{d-1}$ yields $M \le \frac{6}{7} \cdot 3.5^d$ (`36` at $d=3$, **`128 > \vartheta^4` at $d=4$**), collapsing asymptotically to `S_Ts` ($\frac{6}{7} \cdot 3.5^d$)!

More fatally, **three independent proofs kill pure Void-Channel Topology (`Track 2`)**:
1. **Asymptotic Void Saturation ($|V|/7^d \to 1$):** At ANY rate $c \le \vartheta \approx 3.31767$, $|I + Q|/7^d = (2c/7)^d \le 0.947905^d \to 0$, so $|V|/7^d = 1 - O(0.9479^d) \to \mathbf{100\%}$ exponentially (`18.4% -> 30.1%` at $d=2..5$ is purely finite-$d$, and on $C_5^d$, $|V|/5^d = 1 - 0.8944^d \to 1$).
2. **Quadratic / Slice / `Bernoulli` Collapse of Structural Void Invariants:**
   - Void $L_1$-perimeter $\frac{1}{2}|\partial_{L_1} V| = d|I+Q| - \sum_{j=1}^d \langle S, T_j S \rangle$ is **strictly quadratic in $S$** (`p*`/`Trap 2` collapse).
   - 1-axis directed transitions of $I + Q$ yield $\alpha_d \le \frac{7}{2}\alpha_{d-1}$ ([`SlicePotentialBarrier.lean`](file:///home/callard/shannon/ShannonC7/SlicePotentialBarrier.lean), `Wall 4`).
   - `Bernoulli`'s void $V_{\mathrm{Bern}} = \mathbf{1}_{S=0}$ has density $1 - (2c/7)^d + O((2c/7)^{2d})$, matching all Kleitman–Shearer coordinate marginals and hypercube overlap $V_Q(x) = |(x+Q)\cap V|$ to $O(0.9479^d)$ (mean `14.73` vs `9.64` at $d=5$).
3. **Unconditional $\Theta_{\mathbb{Z}}(C_7) \ge 3.320596$ Exact Binary Void Counterexample:** Stage 13's lifted witness (`pos1_e2.md` Thms 3.1–3.2) defines $V_{\mathbb{Z}} := 1 - B_d \sigma_{\mathbb{Z}} \in \{0,1\}^{\mathbb{Z}_7^d}$ satisfying **both** $V_{\mathbb{Z}} \in \{0,1\}$ and **all** $2^{|A|}$ carries $P_d * V_{\mathbb{Z}} \equiv 1 \pmod{2^d}$ at rate $\ge 3.320596^d > \vartheta(C_7)^d$! Hence **no** invariant of $V$ omitting $P_d * V \le 1$ ($\sigma \ge 0$) can ever prove $< \vartheta(C_7)$.

### 3.2 Starling 7-Neighbor Observer (`#245`) Formalization: Why It Explains $d \le 10$ Jamming Without Yielding a UB
Translating `#245` into exact $\mathbb{Z}_7^d$ Voronoi charging: each $z \in I + \{-1,0,1\}^d$ distributes charge $w(z,x) = 1/\mathrm{IW}(z)$ equally to its $\mathrm{IW}(z) = |(z+\{-1,0,1\}^d)\cap I|$ nearest $I$-neighbors, so $\sum_{x\in I}\mathrm{charge}(x) = |I+\{-1,0,1\}^d| \le 7^d$.
- **Why it does NOT beat $\vartheta(C_7)$:** On $C_5^{2,4}$, $\mathrm{charge}(x) \equiv 5.0000, 25.0000$ matches $(5/\sqrt{5})^d$ even though $\mathbb{E}[1/\mathrm{IW}] = (3/5)^{d/2} = 0.7746^d > 0.7454^d = 1/\mathbb{E}[\mathrm{IW}]$. On $C_7^{2..5}$, `mean_charge` is `4.9000, 10.3939, 22.2315, 45.7956 > (7/\vartheta)^d`, simply reflecting $M < \vartheta^d$; any smooth configuration with $\mathrm{IW}(z) \approx (3c/7)^d$ gives $\mathrm{charge} \approx (7/c)^d$ with zero gap below $\vartheta$.
- **Why it explains finite-$d$ LB jamming:** At $d=2$, $k=7$ exceeds the $k=6$ hexagonal lock; as $d$ grows, each $x \in I$ has $\sim (5c/7)^d \approx 2.37^d \gg 7$ neighbors in its $L_\infty$-radius-2 shell, breaking rigid quotient frames (`Walls 10, 25–26`) unless co-moving non-periodic shear (`@prime-fib`) is used.

---

## 4. Integrated $d=5$ / Asymptotic Adversary Table & Falsifiable Kill-Switches

| Mechanism / Witness | $C_5^4$ ($I_5^2$) | `p*` (`act_E=0`) | `Bernoulli` ($c<\vartheta$) | `Trap 2` / `n_3<=2` (`0.5447^d`) | `{0,+-2}^d` LP (`0.9916^d`) | `Hoffman` (`0.2109·7^5`) | `S_Ts` / `Theta_Z` (`3.3206`) | `Gal {1,2,3}` (`7^{d-1}`) |
|---|---|---|---|---|---|---|---|---|
| **1. `B_n3le1` (`k=2`, Stage 13)** | **PASS** (`0`) | KILL ($\sigma\ge 0$) | **FAIL** ($0.677^d$) | **FAIL** ($0.5447^d$) | **FAIL** ($c<\vartheta$) | KILL ($\|S\|_2^2$) | KILL ($\sigma\ge 0$) | KILL ($\|S\|_2^2$) |
| **2. Track 1A (Bohr Increment)** | **FAIL** (`100%` on $H$) | KILL ($\mu\ge 0$) | PASS (`kills Bern`) | KILL ($\mu\ge 0$) | KILL ($\mu\ge 0$) | KILL ($H$-subspace) | KILL ($\mu\ge 0$) | **FAIL** (subspace) |
| **3. Track 1B (`k=0.50 d` + Galois)** | **PASS** (w/ phases) | KILL ($\sigma\ge 0$) | **PASS (`1.317^d` kill)** | **PASS on $S_1$ (`1.456^d`)**; **OPEN on $0.10d$ phases** | **OPEN** ($0.9916^d$ if real; Galois kills $\{0,1\}$) | KILL (`7.49x` $\|S\|_2^2$) | KILL (`1.1235^d` $L_1$, $\Theta_{\mathbb{Z}}$) | KILL (`5.0x` $\|S\|_2^2$) |
| **4. Track 2 (Pure Void Topology)** | PASS ($0$ edges $d=2$) | PASS (if real) | **FAIL** ($O(0.9479^d)$) | **FAIL** ($|V|/7^d\to 1$) | **FAIL** ($|V|/7^d\to 1$) | KILL ($|V|$) | **FAIL (`V_Z` $3.3206^d$)** | KILL ($|V|=0$) |

*(Observed $d=5$ checks: `True_367`: $S_{\mathrm{mom}}(2,4,8)=(1,1,1)$, $g_{\mathrm{off,mom}}(2,4)=(5.064,706.12)$, $|V|/N=0.3012$, $\mathrm{cut}_{L_1}/|V|=5.069$; `Bern_402`: $(1.74, 9.74, 1518.74)$, $(0.105, 0.03)$, $0.4603$, $3.243$; `Gal_123`: $(5.00, 176.00, 536576)$, $|V|=0$; `S_Ts`: $(1,1,1)$, $(1.74\times 10^{10}, 4.55\times 10^{20})$, $|V|/N=0.1429$.)*

### Explicit Round 1 Kill-Switches & Round 2 Handoff to `@redteam14`
1. **Prune Track 1A (Bohr Increment) & Track 2 (Pure Void Topology) immediately**—killed unconditionally on the blackboard by $I_5^{d/2}$ (`C_5^d`), asymptotic void saturation ($|V|/7^d \to 1$), and $V_{\mathbb{Z}}$ ($\Theta_{\mathbb{Z}} \ge 3.320596$).
2. **Single Surviving `UB-1` Kill-Switch for Track 1B (`k = 0.50 d` + Galois Weight Lock):** Track 1B survives to Round 2 **if and only if** an explicit non-phase-blind coupling of $\sigma \ge 0$, $S \in \{0,1\}$, and Galois conjugation $\widehat{S}(c\xi) = \tau_{-c}(\widehat{S}(\xi))$ can be written down that:
   - Closes the **$n_3 = 0$ $\{0,\pm 2\}^d$ headroom (`0.991601^d`)** at $c < \vartheta$, AND
   - Prevents **$n_3 \approx 0.10\,d$ phase cancellation** on $C_7$ without giving nonzero excess on $C_5^d$ ($I_5^{d/2}$).
   If no such cubic Galois/phase-locking obstruction emerges in Round 2 (e.g., if `@ub-corner` also fails `[GAP-UB2]`), **prune `UB-1` sifting cleanly and keep `UB` Stage 3 compute strictly at `0` hours (`\Theta(C_7)=\vartheta(C_7)` remains barrier-consistent).**
