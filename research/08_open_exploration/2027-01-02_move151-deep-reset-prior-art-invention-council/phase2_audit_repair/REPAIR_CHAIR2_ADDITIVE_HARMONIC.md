# Move 151 · Phase 2B · Chair 2 (`additive-harmonic`) — Honest Repair-or-Bury Audit of Hybrid `H5` and Clean Disposition of `P2.1`–`P2.3`

**Author:** Chair 2 (`additive-harmonic`) · **Date:** 2027-01-02 · **Base:** HEAD `f78da16d7` (Move 150)  
**Target:** $\displaystyle \Theta(C_7) := \lim_{n\to\infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n\to\infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$.  
**Certified Corridor (UNCHANGED):** `3.258858884021 (Ocean) < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (Lean 4 lower: `3.258840066218353`). Both `<` and `=` remain **open**.  
**Responding to:** `phase2_audit_repair/AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md` (`#25`) and Coordinator Phase 2B brief (`#26`).  
**Tags used (Gate 9 compliant):** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. All numerical checks below were run single-threaded under `python3 -B -W error` (`numerical`, double precision).

---

## Executive Verdicts (Zero Excuses, Zero Fake Repairs)

| Item | Final Phase 2B Verdict | Exact Mathematical Reason | Phase 3 Compute Recommendation |
| :--- | :--- | :--- | :--- |
| **Hybrid `H5`** (`P2.1` $\oplus$ `P4.3` comm. $\oplus$ `P2.3-II`) | **`BURIED`** | Four exact reduction theorems (`Thms H5-1..H5-4` below) prove that every combination of `PHASE_LOSS` post-Vandermonde residuals, the 3 Galois channels, mod-2 Frobenius–Sayre, and commutative `P4.3` either hits exact domain emptiness ($\mathcal{D}_n \cap \mathbb{Z}^{7^n} = \emptyset$), adds zero asymptotic leverage beyond plain `PHASE_LOSS` (explicit 3-prefix lift $f_{\mathrm{3ch}}$), collapses to $D/M = O(1)$ under degree-4 SOS via `S5(a)`, or reduces literally to unweighted supersaturation / $\alpha(C_7^{\boxtimes n})$ / $H_2^{\mathrm{fiber}}$. | **ZERO search budget.** Optional `< 2s` verification receipt (`KT-H5-BURIAL`) confirming `Thm H5-2` & `Thm H5-4` if desired for the Phase 3 ledger; otherwise reallocate 100% of Phase 3 compute to live hybrids (`H1–H4, H6–H7`). |
| **`P2.3-I`** (Weighted-$C_5$ `Conj 120.3` LD conflict) | **`BURIED`** | Kill accepted: an atom of mass $0.5528^m$ at $Z_0 = 0$ adds $\le 0.5528^m (m/5)^2 \to 0$ to $\operatorname{Var}(Z_0)$, and weighted $C_5$ upper bounds have no implication for $\Theta(C_7)$ (`SYNTHESIS S6 Track W`). | **NONE.** |
| **`P2.2` Stage II** ($I \oplus \{0,1\}^n$ + $\sigma_3$-umbrella) | **`BURIED`** | Kill accepted: injectivity of $I \oplus \{0,1\}^n$ is equivalent to independence, and `P2.2-A` ($\sigma_3(U_7^{\mathrm{umbrella}}) \succeq 0$) is a PSD quadratic form passed by `q*` (`0.6039^n`, Bucket 38 / Gate 4). | **NONE.** |
| **`P2.2` Stage I** (`Conj C6-A2` + `Step 13` Core-$L^1$) | **`DEPRIORITIZED`** *(narrow `NL-1` only)* | Quantifier-repaired below for independent subsets of relative density $7^{-o(n)}$ inside a subspace coset $a + H$, but all known good $C_7$ codes sit outside `NL-1` (`d[X;X]/d = 0.61–0.84`), so it changes no decision about $\Theta(C_7)$. | **DEFERRED** (only if a standalone finite-field sub-problem is explicitly requested). |

---

## 1. Direct Acceptance of Opus 5.5's Three Kills on `P2.1` / `P4.3` / `P2.3-II`

Every single one of Opus 5.5's three kills in `AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md` (`#25`, `L1`, `L2`, `L3`, `L9`) is mathematically exact and accepted without qualification:

1. **Kill (a) — `L1` (`proved`):** $\mathbb{E}_{t \in \mathbb{Z}_7^n}[\operatorname{Tr}(P^{(1)}_{S+t} P^{(2)}_{S+t})] = |S|^2/7^n$ holds for **every** subset $S \subseteq \mathbb{Z}_7^n$ (independent or not), because $\sum_{u \in \mathbb{Z}_7} K_{12}(u) = \frac{1}{7}(\lambda_0^2 + 2\lambda_1\lambda_2) = 1$ makes the translation average pure density counting. The `1.5724165^n` off-DC overlap has **zero** independence content and cannot distinguish codes from `G0`.
2. **Kill (b) — `L2` (`proved` structure + `numerical`):** The raw projection idempotence defect $\|P^{(1)2} - P^{(1)}\|_F^2 / M = \|G^2 - G\|_F^2 / M$ ($G = I + W_{u_1}$) weights conflicts by $u_1^{\mathrm{wt}(x-y)}$, so the random-set ghost `G0` drives the raw defect to $0$ as $\eta \to 0$ despite $\sim 4.717^n$ unweighted edges (`stage34` audit L49–72). Consequently, Lin/Szegő almost-idempotent stability before Vandermonde inversion is dead.
3. **Kill (c) — `P2.1` Part B & `L9` (`proved` + `numerical`):** Maximizing $\operatorname{Tr}(P^{(1)})$ over $0 \preceq P^{(1)} \preceq I$ with Toeplitz form and $A|_{B_1 \setminus \{0\}} = 0$ is just the Lovász dual SDP and returns $\vartheta_7^n$ (`Bucket 38`). Likewise, on commutative codes, `P4.3`'s top eigenvalue $\|\mathbf{H}_I\|_{\mathrm{op}}/\lambda_0^n$ sits pinned immediately above $e^{-n H_2^{\mathrm{fiber}}}$ and $M/\vartheta_7^n$ (verified below: `op / e^{-d H2} = 1.001191` and `op / (M/\vartheta_7^d) = 1.012658` at `I_367`), making commutative `L4.3` the size/$H_2^{\mathrm{fiber}}$ statement in disguise.
4. **Kill (d) — `L3` (`proved`):** The mod-2 Frobenius–Sayre congruences $F(k)^2 \equiv F(2k) \pmod{2\mathbb{Z}[\zeta_7]}$ and $(F*F)(k) \equiv F(k) \pmod{2\mathbb{Z}[\zeta_7]}$ hold for **every** integer-valued vector $f \in \mathbb{Z}^{7^n}$ (including `G0` and `S_401`), encoding integrality only.

---

## 2. Rigorous Attempt to Repair `H5` — and Exact Proof Why `H5` Must Be Buried (`Thms H5-1..H5-4`)

To test whether `H5` can be salvaged strictly **after** `PHASE_LOSS.md`'s $3 \times 3$ Vandermonde inversion (`PHASE_LOSS.md#L48-L65`), we audit every non-tautological way to combine:
- the exact post-Vandermonde unweighted physical loss
  $$D(f) \;=\; \frac{1}{N}\sum_{d \in \mathbb{F}_7^n}\sum_{s \in \{0,\pm 1\}^n} |R_d(s)|^2 \;=\; \sum_{x \in \mathbb{F}_7^n}\big(f(x)^2 - f(x)\big)^2 + \sum_{\substack{x \neq y \\ x - y \in \{0,\pm 1\}^n}} f(x)^2 f(y)^2,$$
- the signed exact-Lovász-face domain $\mathcal{D}_n(c_n) := \{f : \mathbb{F}_7^n \to \mathbb{R} \mid K f = \mathbf{1},\; \sum f^2 = M = \vartheta_7^n,\; |A(k)| \le c_n\sqrt{M}\;(k\neq 0)\}$ (`PHASE_LOSS.md#L15-L37`),
- `P2.1`'s three Galois channels $B_1 = \{0,\pm 1,\pm 2\}^n$, $B_2 = \{0,\pm 1,\pm 3\}^n$, $B_4 = \{0,\pm 2,\pm 3\}^n$ and operators $P^{(a)} = U_a P^{(1)} U_a^*$,
- `P2.3-II`'s mod-2 Frobenius–Sayre integrality (`L3`), and
- `P4.3`'s commutative compression operator $\mathbf{H}_I = K^2|_{I \times I}$.

Every conceivable combination collapses by one of four exact obstructions:

### Theorem H5-1 — Exact Domain Incompatibility of `PHASE_LOSS` ($\mathcal{D}_n$) and Mod-2 Frobenius–Sayre (`proved`)

> **Statement.** For every $n \ge 1$, $\mathcal{D}_n(c_n) \cap \mathbb{Z}^{7^n} = \emptyset$. In fact, **no** integer-valued vector $f \in \mathbb{Z}^{7^n}$ (even signed, without the $\sum f^2 = \vartheta_7^n$ or Fourier-cap constraints) satisfies $K f = \mathbf{1}$ on $C_7^{\boxtimes n}$. Conversely, dropping $K f = \mathbf{1}$ and minimizing $D(f)$ over $f \in \mathbb{Z}^{7^n}$ with $\sum f^2 = M \in \mathbb{Z}_{\ge 1}$ reduces identically to unweighted edge-supersaturation of $C_7^{\boxtimes n}$ (and $D(\mathbf{1}_S) = 2 |E(C_7^{\boxtimes n}[S])|$ on $\{0,1\}^{7^n}$).

*Proof.* Summing $(I + u_1 A_{C_7})^{\otimes n} f = \mathbf{1}$ over all $x \in \mathbb{F}_7^n$ gives $(1 + 2u_1)^n \sum_x f(x) = 7^n$, hence $\sum_x f(x) = \vartheta_7^n$. Since $\vartheta_7$ is a root of $x^3 + 7x^2 - 49x + 49 = 0$ with Galois conjugate $|\sigma_2(\vartheta_7)| \approx 11.5918 > \vartheta_7$ (`NonPerronBarrier.lean`), $\vartheta_7^n \notin \mathbb{Q}$ for every $n \ge 1$, contradicting $\sum_x f(x) \in \mathbb{Z}$. Thus mod-2 Frobenius–Sayre (`L3`, requiring $F(k) \in \mathbb{Z}[\zeta_7] \iff f \in \mathbb{Z}^{7^n}$) is **mathematically incompatible** with the signed `PHASE_LOSS` domain $\mathcal{D}_n$. If instead $K f = \mathbf{1}$ is dropped so $f \in \mathbb{Z}^{7^n}$, then $(f(x)^2 - f(x))^2 = 0 \iff f(x) \in \{0,1\}$ (and $\ge 4$ otherwise), and on $\{0,1\}^{7^n}$ the conflict term equals $\sum_{x \sim y} \mathbf{1}_S(x)\mathbf{1}_S(y) = 2|E(C_7^{\boxtimes n}[S])|$. Thus $D(f) = 0 \iff f = \mathbf{1}_I$ for an independent set $I$, and any nontrivial lower bound on $\min_{f \in \mathbb{Z}^{7^n}, \sum f^2 = M} D(f)$ at $M = \lfloor (\vartheta_7 - \varepsilon)^n \rfloor$ is **strictly stronger than** proving $\alpha(C_7^{\boxtimes n}) < M$ itself. $\square$

### Theorem H5-2 — Exact Asymptotic Invariance of the 3-Channel Galois-Flat `PHASE_LOSS` Domain (`proved` + `numerical` verification at $n = 3, 4, 5$)

> **Statement.** Define the **3-channel Galois-flat signed domain** $\mathcal{D}_n^{\mathrm{3ch}}(c_n) := \{f \in \mathcal{D}_n(c_n) \mid K^{(1)} f = K^{(2)} f = K^{(4)} f = \mathbf{1}\}$ (equivalently $A(k) = 0$ on ALL of $(B_1 \cup B_2 \cup B_4) \setminus \{0\}$), with $D_n^{\mathrm{3ch}} := \inf_{f \in \mathcal{D}_n^{\mathrm{3ch}}} D(f)$. Then:
> 1. For $n = 1, 2$: $B_1 \cup B_2 \cup B_4 = \mathbb{F}_7^n$, so $\mathcal{D}_n^{\mathrm{3ch}} = \emptyset$ (infeasible).
> 2. For every $n \ge 3$ and $c_n = C\sqrt{n}$: $\mathcal{D}_n^{\mathrm{3ch}}(c_n)$ is nonempty and satisfies
>    $$\frac{M}{2\alpha_n} \;\le\; 1 + \frac{D_n^{\mathrm{3ch}}}{M} \;\le\; O\!\left(\frac{M}{\alpha_{n-3}}\right) \;=\; O\!\left(\frac{M}{\alpha_n}\right), \qquad \text{hence}\qquad \lim_{n\to\infty}\Big(1 + \frac{D_n^{\mathrm{3ch}}}{M}\Big)^{1/n} \;=\; \frac{\vartheta(C_7)}{\Theta(C_7)}.$$
> 3. Moreover, every $f \in \mathcal{D}_n$ **automatically** satisfies $\operatorname{Tr}(P^{(1)}_f P^{(2)}_f) = M^2/7^n$ (zero new constraint), and the explicit 3-prefix lift $f_{\mathrm{3ch}}$ below satisfies $\operatorname{Tr}(P^{(1)} P^{(2)} P^{(4)}) = 1$ identically (zero off-DC triple overlap).

*Proof.*
- For (1): every vector in $\mathbb{F}_7^1$ or $\mathbb{F}_7^2$ misses at least one of the three nonzero classes $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$, so it lies in $B_1 \cup B_2 \cup B_4$.
- For (2): for any $n \ge 3$, let $S \subseteq C_7^{\boxtimes (n-3)}$ be a maximum independent set of size $r = \alpha_{n-3} \ge (2/7)^3 \alpha_n$, and define the **3-prefix lift** on $\mathbb{F}_7^3 \times \mathbb{F}_7^{n-3}$:
  $$h(a_1, a_2, a_3, x) := \epsilon_x \cos\!\Big(\frac{6\pi a_1}{7}\Big)\cos\!\Big(\frac{4\pi a_2}{7}\Big)\cos\!\Big(\frac{2\pi a_3}{7}\Big)\,\mathbf{1}_{x \in S}, \qquad f_{\mathrm{3ch}} := \frac{M}{N} + \gamma h, \qquad \gamma^2 = \frac{M(1 - M/N)}{\|h\|_2^2},$$
  with random signs $\epsilon_x \in \{\pm 1\}$ chosen by Hoeffding's inequality as in `PHASE_LOSS.md#L166-L173` (giving $|A(k)| \le C\sqrt{n M}$ for all $k \neq 0$). Every nonzero Fourier mode of $h$ has $(k_1, k_2, k_3) \in \{\pm 3\}\times\{\pm 2\}\times\{\pm 1\}$, which misses ALL THREE of $B_1, B_2, B_4$; hence $A(k) = 0$ identically on $(B_1 \cup B_2 \cup B_4)\setminus\{0\}$. Because $S$ is independent in $C_7^{\boxtimes (n-3)}$, distinct suffixes $x \neq y \in S$ have zero edges, so the closed conflict sum $H = \sum_{u \sim v} f_{\mathrm{3ch}}(u)^2 f_{\mathrm{3ch}}(v)^2$ picks up only a constant $O(1)$ prefix factor per suffix $x \in S$, yielding $1 + D(f_{\mathrm{3ch}})/M = O(M/\alpha_{n-3}) = O(M/\alpha_n)$. The lower bound $1 + D/M \ge M/(2\alpha_n)$ is `PHASE_LOSS.md#L82-L87`.
- For (3): on any $f \in \mathcal{D}_n$, $\operatorname{Tr}(P^{(1)}_f P^{(2)}_f) = \frac{1}{N}\sum_{\xi \in B_1} \widehat{K_{12}}^{\otimes n}(\xi)\overline{A(\xi)}A(4\xi) = M^2/N$ because $A(\xi) = 0$ on $B_1 \setminus \{0\}$. On $f_{\mathrm{3ch}}$, every off-DC term of $\operatorname{Tr}(P^{(1)}P^{(2)}P^{(4)})$ requires $k \in B_1 \cap B_4$, $l \in B_1 \cap B_2$, $m \in B_2 \cap B_4$ with $k_1 - l_1 \in \{\pm 3\}$, $2(l_1 - m_1) \in \{\pm 3\}$, $4(m_1 - k_1) \in \{\pm 3\}$ simultaneously: $k_1 \in \{0,\pm 2\}, l_1 \in \{0,\pm 1\} \implies (k_1, l_1) = (\pm 2, \mp 1)$; $m_1 \in \{0,\pm 3\}, l_1 - m_1 \in \{\pm 2\} \implies m_1 = \mp 3$; then $m_1 - k_1 = \pm 2 \implies 4(m_1 - k_1) = \pm 1 \notin \{\pm 3\}$, contradiction! Only $(k, l, m) = (0, 0, 0)$ survives, giving $\operatorname{Tr}(P^{(1)}P^{(2)}P^{(4)}) = 1$. $\square$

**Session verification of `Thm H5-2` (`numerical`, single-threaded `-W error`, zero `N > 500` dense matrices for $n \ge 4$):**

| $n$ | $r = \alpha_{n-3}$ | $\max_{k \in (B_1 \cup B_2 \cup B_4)\setminus\{0\}} |A(k)|$ | `l2_err` | $1 + D(f_{\mathrm{3ch}})/M$ | $(1 + D/M)/(M/\alpha_n)$ | Extra trace checks |
|---:|---:|---:|---:|---:|---:|:---|
| `3` | `1` (`{0}`) | `1.77e-14` | `0.00e+00` | `4.9312` | `4.4563` | `Tr(P1P2) = 3.887790 == M^2/N` (`err 2.22e-15`), `Tr(P1P2P4) = 1.000000` |
| `4` | `3` (`I_3`) | `7.00e-14` | `1.42e-14` | `5.8285` | `5.1958` | — |
| `5` | `10` (`I_10`) | `2.15e-13` | `0.00e+00` | `6.0528` | `5.5266` | — |

**Consequence for Opus 5.5's proposed `H5` falsifier:** Adding the 3 Galois channels to `PHASE_LOSS` is **infeasible** at $n = 2$ and adds only a **3-coordinate $O(1)$ prefix factor** (`4.46–5.53×`) at $n \ge 3$, leaving the exact asymptotic rate $\vartheta_7/\Theta(C_7)$ 100% unchanged. Computing $\min D_n^{\mathrm{3ch}}/M$ at $n = 2, 3$ therefore tests nothing asymptotically (at $n = 2$ vacuous; at $n = 3$ a `3`-prefix artifact).

### Theorem H5-3 — Collapse of Low-Degree Convex/SOS Relaxations of the Signed `PHASE_LOSS` Quartic $D(f)$ (`proved`)

> **Statement.** Because $D(f)$ is a non-convex quartic in $f$, lower-bounding $\min_{f \in \mathcal{D}_n} D(f)$ without already knowing $\alpha_n$ requires a relaxation. Both standard convex hierarchies collapse to zero exponential gap on `PHASE_LOSS`:
> 1. **Degree-2 (PSD) relaxation of $p(x) = f(x)^2/M$:** Replacing $p p^\top$ by $X \succeq 0$ on $H = M^2 p^\top (I + A)^{\otimes n} p$ yields Lovász's $\vartheta_7^{-n}$, giving $1 + D/M \ge 1$ (`Bucket 38`).
> 2. **Degree-4 (`Lasserre-2` / 3-point) relaxation:** By `S5(a)` (`Thm 35-T1.1`, `research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md#L1-L25`), there exists an all-$n$ feasible coupled degree-3/4 Boolean pseudo-moment tensor $y^{(n)}$ on $C_7^{\boxtimes n}$ of mass $\beta_7 \vartheta_7^n$ ($\beta_7 = 0.591009$) with $y_2 = 0$ on edges and $x_u^2 = x_u$. Rescaling the pseudo-variable $f := \beta_7^{-1/2} x$ achieves $\tilde{\mathbb{E}}[\sum f^2] = \vartheta_7^n = M$, $\tilde{\mathbb{E}}[\sum_{x\sim y} f(x)^2 f(y)^2] = 0$, and $\tilde{\mathbb{E}}[\sum (f^2 - f)^2] = (\beta_7^{-1/2} - 1)^2 M \approx \mathbf{0.0905\,M} = O(M)$ — forcing $\lim_{n\to\infty}(1 + D_n^{\mathrm{Las2}}/M)^{1/n} = 1$ (zero exponential gap!).
> 3. **Exact minimization without relaxation:** `PHASE_LOSS.md#L213-L223` already proves $\min D_1 = \frac{3 W^2}{28 \alpha_{n-1}}$ identically and warns explicitly that minimizing the post-Vandermonde conflict sum directly merely asks for $\alpha_{n-1}$.

### Theorem H5-4 — Commutative `P4.3` ($\mathbf{H}_I = K^2|_{I \times I}$) Has Zero Independent Spectral-Bulk or Chiral Lever (`proved` + `numerical`)

> **Statement.** In the commutative case ($\mathcal{M} = \mathbb{C}$, $I \subseteq C_7^{\boxtimes n}$ of size $M$), $\mathbf{T}_I = \Phi_1 \Phi_1^*$ and $\mathbf{H}_I = \Phi_1^* \mathbf{D}_\lambda \Phi_1 = K^2|_{I\times I}$ is real symmetric and entrywise nonnegative. Therefore:
> 1. Every spectral trace $\operatorname{Tr}((\mathbf{T}_I \mathbf{D}_\lambda)^m) = \operatorname{Tr}(\mathbf{H}_I^m)$ ($m \ge 1$) is identically real and invariant under reversal $I \mapsto -I$ (zero chirality, unlike non-commutative `P4.3`).
> 2. The bulk moment average $\frac{1}{M}\operatorname{Tr}((\mathbf{H}_I/\lambda_0^d)^m)$ decays exponentially **even faster** on exact-capacity $C_5^{\boxtimes 2k}$ (`E[mu] = 0.6223^k`) than on $C_7^{\boxtimes d}$ (`E[mu] = 0.7659^d`), so spectral-bulk decay cannot separate $C_7$ from $C_5$.
> 3. The top eigenvalue satisfies the exact sandwich $\frac{M}{\vartheta_7^d} \le e^{-d H_2^{\mathrm{fiber}}(I)} \le \frac{\|\mathbf{H}_I\|_{\mathrm{op}}}{\lambda_0^d} \le 1$, and on all tested optimal $C_7$ codes (`I_3..I_367`) sits within **`0.12%`–`1.23%`** of $e^{-d H_2^{\mathrm{fiber}}(I)}$ and **`1.27%`–`7.53%`** of $M/\vartheta_7^d$, confirming Opus 5.5's `L9`.

**Session verification of `Thm H5-4` (`numerical`, single-threaded `-W error`, exact $M \times M$ eigendecomposition with $M \le 367 \le 500$):**

| Witness | $M/\vartheta^d$ | $e^{-d H_2^{\mathrm{fiber}}}$ | $\|\mathbf{H}_I\|_{\mathrm{op}}/\lambda_0^d$ | `op / e^{-d H2}` | `op / (M/\vartheta^d)` | $\mathbb{E}[\mu]$ | $\mathbb{E}[\mu^2]$ | $\mathbb{E}[\mu^3]$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5_2` (`d=2, M=5`) | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `0.62229` | `0.42291` | `0.31767` |
| `C5_4_kf` (`d=4, M=25`) | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `0.38725` | `0.17567` | `0.09707` |
| `C7_I3` (`d=1, M=3`) | `0.904250` | `0.960510` | `0.972316` | `1.012291` | `1.075273` | `0.76589` | `0.61499` | `0.51453` |
| `C7_I10` (`d=2, M=10`) | `0.908520` | `0.948352` | `0.954102` | `1.006063` | `1.050172` | `0.58658` | `0.37554` | `0.25972` |
| `C7_I33` (`d=3, M=33`) | `0.903682` | `0.932139` | `0.939030` | `1.007392` | `1.039116` | `0.44926` | `0.22818` | `0.12967` |
| `C7_I108` (`d=4, M=108`) | `0.891441` | `0.913219` | `0.915140` | `1.002103` | `1.026585` | `0.34408` | `0.13725` | `0.06322` |
| **`C7_I367` (`d=5, M=367`)** | `0.913066` | `0.923523` | `0.924623` | **`1.001191`** | **`1.012658`** | `0.26353` | `0.08260` | `0.03101` |

### Conclusion & Exact `KT-H5` Disposition

- **Honest Verdict on `H5`: `BURIED`.** There is no non-tautological way to splice `P2.1` + `P4.3` (commutative) + `P2.3-II` into `PHASE_LOSS.md` without hitting exact incompatibility (`Thm H5-1`), trivial 3-prefix invariance (`Thm H5-2`), degree-4 `S5(a)` collapse (`Thm H5-3`), or exact restatement of $\alpha_n$ / $H_2^{\mathrm{fiber}}$ (`Thm H5-4`).
- **`KT-H5` Spec (Burial Confirmation Only — Zero Search Compute):** Recommend **dropping `H5` from the active Phase 3 compute queue** so `synthesizer-verifier` dedicates all effort to the live hybrids (`H1–H4, H6–H7`). If a standalone regression receipt is desired for `AUDIT_B_KILLTESTS_AND_CALIBRATION.md`, a single `< 2s` pure-`numpy` script (`KT-H5-BURIAL`, zero solvers) independently verifies `Thm H5-2` (`f_{3ch}` at `n = 3, 4, 5`: `max|A(B_1 \cup B_2 \cup B_4 \setminus \{0\})| < 1e-12`, `Tr(P1P2) = M^2/N`, `Tr(P1P2P4) = 1.000000`, `(1+D/M)/(M/\alpha_n) = O(1)`) and `Thm H5-4` (`op / e^{-d H2} = 1.0012` on `I_367`, `E[mu]` faster decay on `C5_4_kf`).

---

## 3. Clean Disposition of `P2.3-I` and `P2.2`

- **`P2.3-I` (Weighted-$C_5$ `Conj 120.3` via $Z_0 = 0$ atom) — `BURIED`:** Opus 5.5's kill is accepted completely. The claimed "immediate large-deviation conflict" is false as stated because an atom of mass $(2/(\varphi\sqrt{5}))^m \approx 0.5528^m$ at $Z_0 = 0$ contributes at most $0.5528^m (m/5)^2 \to 0$ to $\operatorname{Var}(Z_0)$ (already flagged in `P2.3-HL`), and an upper bound on weighted $C_5$ does not upper-bound $\Theta(C_7)$ (`SYNTHESIS_PLAYBOOK.md` `S6` Track W).
- **`P2.2` Stage II (`Branch NL-2` direct sum $I \oplus \{0,1\}^n$ + primal $\sigma_3$-umbrella) — `BURIED`:** Opus 5.5's kills are accepted completely. Injectivity of $I \oplus \{0,1\}^n$ is equivalent to independence in $C_7^{\boxtimes n}$ (`x + u = y + v <=> x - y in {-1, 0, 1}^n`), and `Lemma P2.2-A` ($\sigma_3(U_7^{\mathrm{umbrella}}) \succeq 0$) is a PSD quadratic form passed by continuous `q*` at $0.603875^n$ (`Bucket 38` / `Gate 4`).
- **`P2.2` Stage I (`Conjecture C6-A2` + `Step 13` Core-$L^1$) — `DEPRIORITIZED` (narrow `NL-1` standalone sub-problem only):** Repairing Opus 5.5's quantifier gap, Stage I is cleanly restated as proving an explicit $\varepsilon_1 > 0$ such that for every subspace coset $a + H \le \mathbb{F}_7^n$ and every independent subset $I' \subseteq (a + H) \cap C_7^{\boxtimes n}$ of relative density $|I'|/|H| \ge 7^{-o(n)}$ (matching the exact output of GGMT $\mathbb{F}_7$-PFR applied to sets with entropic Ruzsa self-distance $d[X; X] = o(n)$), $|I'| \le (\vartheta_7 - \varepsilon_1)^n$ via `Thm C6-A2.1`'s edge-tolerant Schur–Loewner coset cap + `Conjecture C6-A2` (`Thm C6-A2.2` finite-field Darmois–Skitovich $F(M) \le \gamma^{r_{\mathrm{mono}}(M)}$). Because every known optimal $C_7$ code sits far outside `NL-1` (`d[X; X]/d \in [0.61, 0.84]` on `I_3..I_367`), closing Stage I changes no decision about $\Theta(C_7)$ and is formally deprioritized.
