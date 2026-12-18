# Stage 2B Round 2 Cross-Examination & Mutation — E4 (Nonlinear Containers, Bukh–Cox / Complexity & `[GAP-UB2]`)

**Role:** E4 — Extremal Combinatorics, Nonlinear Complexity (`VP != VNP` / Tensor Geometry) & Contextuality Monotones  
**Audited Inputs:** [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/redteam_round1.md), [`pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md), [`pos1_e2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e2.md), [`pos1_e3.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e3.md), [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md), [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md), [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean)  
**Target Ground Truth:** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$; $\Theta(C_7^c) \in [2.036699207167477, 2.109916264]$; $\Theta(C_7 \boxtimes C_7^c) = 7$.

---

## 0. Executive Verdict & Direct Concessions

Following Red-Team's blackboard audit ([`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/redteam_round1.md)), E4 issues **three clean concessions** and one constructive `LB` fusion recommendation:

1. **Concession 1 (`E4` `UB-1` $\mathbb{F}_2$ Tseitin Parity Bridge — RETIRED):**  
   We cleanly concede Red-Team's 1-line refutation: $S_{\mathrm{Tseitin}}(u) := 1 - \mathbf{1}_{\sum_{j=1}^d u_j \equiv 0 \pmod 7} \in \{0,1\}^{\mathbb{Z}_7^d}$ has sum $6 \equiv 0 \pmod 2$ on every axis-aligned 7-line (satisfying $S \equiv B_d \sigma \pmod 2$ identically) at effective density $\frac{6}{7} \cdot 3.5^d \gg \vartheta^d$. Relaxing $\sigma = B_d^{-1} S \in \{0,1\}$ to $\mathbb{F}_2$ discards nonnegativity and $\{0,1\}$ range: on $S_{\mathrm{Tseitin}}$, $\sigma = 2^{-d}\mathbf{1} - B_d^{-1}\delta_{\Sigma\equiv 0}$ oscillates with amplitude $\frac{2}{7}(r_2/2)^d \approx \frac{2}{7}(1.1235)^d \gg 2^{-d}$, taking exponentially large negative values.
2. **Concession 2 (`E4` Door `UB-2` — FORMALLY PARK STAGE 3 COMPUTE):**  
   Responding directly to Red-Team's `UB-2` mandate: because [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md) proved that $\mathrm{GR}_m(T) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H) \ge 3.5^d$ (`fitting_block_diag`), analytic rank $\mathrm{AR}(T)/c_{3,q} > 3.5$, Ellenberg–Gijswijt slice rank $\ge 3.5^d$, `Vrana–Sion` collapses to $\mu_{\max}^{-1}$, `Lozanovskii` breaks on $C_5^2$, and Blackboard Lemma 1 (`Complement-Sacrifice Necessity`) forbids any universal enlargement of $\mathrm{TH}$ from beating $\vartheta(C_7)$, **zero explicit non-CVZ, non-rank `W32.3`-compliant generator exists today**. E4 formally parks `UB-2` Stage 3 compute (`0` GPU/CPU hours), retaining `[GAP-UB2]` and non-CVZ asymptotic subrank $\widetilde{Q}(T)$ strictly as theoretical existential obstructions.
3. **Concession 3 (`E1+E2+E3+E4` Unified `UB-1` Mandate — NO $\eta_0 > 0$ SEPARATOR EXISTS YET):**  
   After testing every non-quadratic real-space, Wilson-holonomy, variance, and container inequality on $(\sigma, S = B_d \sigma, V = 1-S) \in \{0,1\}^3$ against all five adversaries (`p^*`, `Bernoulli`, `Trap 2`, Hoffman $0.2109 \cdot 7^d$, and $S_{\mathrm{Tseitin}}$), **we honestly concede that no known explicit inequality on $(\sigma, S, V)$ currently proves an extensive rate drop $\eta_0 > 0$ below $\vartheta(C_7)$** (and we recommend parking heavy `UB-1` Stage 3 compute unless a genuinely new separator clears the 5-way test below).

---

## 1. Unified Audit of `E1 + E2 + E3 + E4` (`UB-1`): Exact Failure Proof of Current Candidates

### 1.1 Independent Verification of Red-Team Kills Across `E1–E3`
1. **Verification of `E1` `O2` Lee–Yang Zero Location:**  
   In $Z_{K_{1,2^d}}(\lambda) = (1+\lambda)^{2^d} + \lambda = 0$, expanding near $\lambda = -1$ gives $-1 \neq 0$, whereas setting $\lambda = \frac{-(d\ln 2 - \ln(d\ln 2)) + i\pi(2k+1)}{2^d}$ yields $(1+\lambda)^{2^d} \approx e^{2^d\lambda} = -\frac{d\ln 2}{2^d} \approx -\lambda$. Thus the $O(d \cdot 2^{-d})$ zeros pinch near **$\lambda = 0$**, not $\lambda = -1$.
2. **Verification of `E2` Prop. 2 Normalization Correction:**  
   Since $\sigma_0 \in \{0,1\}$ has $S_0 = B_d \sigma_0 \in \{0,1\}$ with $\sum S_0 = 2^d M$, Parseval gives $\|B_d\sigma_0\|_2^2 = \|S_0\|_2^2 = 2^d M$ (not $M$). Since $\{0\}$, $\mathcal{A}_7^d\setminus\{0\}$, and $\mathcal{Z}_7^d$ are orthogonal,
   $$\frac{1}{7^d}\sum_{\xi \in \mathcal{A}_7^d \setminus \{0\}} |\widehat{B_d}(\xi)|^2 |\widehat{\sigma_0}(\xi)|^2 \le \|B_d \sigma_0\|_2^2 - \left(\frac{4}{7}\right)^d M^2 = 2^d M - \left(\frac{4}{7}\right)^d M^2.$$
   Adding the DC shift $(4/7)^d (\vartheta^d - M)^2$ at $M = c_*^d$ gives $(4\vartheta^2/7)^d = 6.2896^d < (2 c_*)^d = 6.5177^d$, so $\|B_d(\sigma_{\mathcal{Z}} - \sigma_0)\|_2^2 \le (1 + o(1)) 2^d M$: zero exponential blowup per unit $2^d M$.
3. **7-Line Wilson Loops $W(x) = (-1)^{S(x)}$ Hold Identically on `Bernoulli`:**  
   For **every** $\sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ (including edge-colliding `Bernoulli` where $S \ge 2$ occurs $\sim 6.290^d$ times!), $W(x) = \prod_{e \in \{0,1\}^d} (1 - 2\sigma(x+e))$ satisfies
   $$\prod_{t=0}^6 W(x + t e_j) = \prod_{e' \in \{0,1\}^{d-1}} \prod_{t=0}^6 \big(1 - 2\sigma(x + t e_j + e')\big)^2 = \mathbf{+1}$$
   because every coordinate shift in $t \in \mathbb{Z}_7$ appears twice ($e_j = 0$ and $e_j = 1$). Hence multi-axis 7-line products of $W(x)$ cannot separate independent sets from `Bernoulli`; only $W(x) = 1 - 2S(x)$ (equivalent to $S \in \{0,1\}$ itself) fails `Bernoulli`.

### 1.2 Why Occupied-Core $\tilde{P}(y)$ and Container Uncertainty Still Fail to Yield $\eta_0 > 0$
Let $\tilde{P}(y) = (K_d * \sigma)(y) = \sum_{x \in I \cap N[y]} r_1^{|y-x|_H}$ with $\widehat{K_d}(\xi) = (7/\vartheta)^d \Phi_7(\xi)$ ($0 \le \Phi_7 \le 1$). For any exact independent set $\sigma = \mathbf{1}_I \in \{0,1\}$ of size $M$:
1. **Variance Collapse at Any $c < \vartheta$:** Since $\mathbb{E}_y[\tilde{P}(y)] = M/\vartheta^d$ and $\Phi_7(\xi)^2 \le \Phi_7(\xi)$, Parseval gives
   $$\mathrm{Var}_y(\tilde{P}) = \frac{1}{\vartheta^{2d}}\sum_{\xi \in \mathcal{A}_7^d \setminus \{0\}} \Phi_7(\xi)^2 |\hat{\sigma}(\xi)|^2 \le \frac{1}{\vartheta^{2d}}\sum_{\xi \in \mathcal{A}_7^d \setminus \{0\}} \Phi_7(\xi) |\hat{\sigma}(\xi)|^2 = \frac{M}{\vartheta^d}\left(1 - \frac{M}{\vartheta^d}\right),$$
   whence $\mathbb{E}_y[(\tilde{P}(y) - 1)^2] \le 1 - \frac{M}{\vartheta^d}$. At any fixed rate $c = e^{-\eta}\vartheta$ ($\eta > 0$), $\mathbb{E}_y[\tilde{P}(y)] = e^{-\eta d} \to 0$ and $\mathrm{Var}_y(\tilde{P}) \to 0$ automatically (even while $b_0 = 0$ holds with $\sim (3c/7)^d$ neighbors at Hamming distance $\approx \frac{2}{3}d$, each contributing $r_1^{2d/3} \approx 0.6753^d$). Thus no pointwise or moment bound on $|\tilde{P}(y) - 1|$ over $y \notin I$ can obstruct $c < \vartheta$.
2. **Conditioning on Occupied Core $x \in I$ Collapses to Lovász $\vartheta^d$:** Summing the exact occupied-site identity $\tilde{P}(x) = 1$ ($x \in I$) against $\sigma(x)$ avoids $0.474^d$ dilution, **but** yields $\sum_x \sigma(x)(K_d * \sigma)(x) = M \ge \frac{M^2}{\vartheta^d}$—reproducing $M \le \vartheta^d$ identically without any $\eta_0 > 0$ gain. Meanwhile, summing against $S(u)$ stays quadratic in $\sigma$ (`Wall 1/20`).
3. **Hypergraph Containers & Entropic Uncertainty:** Without an independent supersaturation lemma proving $e(C_7^{\boxtimes d}[C]) \gg D|C|$ at $|C| = \vartheta^d e^{-o(d)}$, Kleitman–Winston / Sapozhenko containers cannot tighten containers below $\vartheta^d$ (and unweighted Hoffman containers stall at $0.2109 \cdot 7^d$). Likewise, Maassen–Uffink entropic uncertainty $H(|\sigma|^2/M) + H(|\hat{\sigma}|^2/(7^d M)) \ge d \ln 7$ requires $|\mathrm{supp}(\hat{\sigma})| \ge (7/c)^d \approx 2.11^d$, effortlessly absorbed inside `Trap 2`'s $7^{0.92d}$ $\mathcal{Z}_7^d$-band (`M3`: $D_{\mathrm{KL}}/d < \eta_{\max}$ past $d \ge 6$).

### 1.3 Summary Matrix of the 5-Way `UB-1` Adversary Check

| Candidate / Mechanism | `p^*` | `Bernoulli` | `Trap 2` ($7^{0.92d}$ $\mathcal{Z}_7^d$) | Hoffman ($0.2109\cdot 7^d$) | $S_{\mathrm{Tseitin}}$ ($\frac{6}{7}3.5^d$) | Verdict |
|---|---|---|---|---|---|---|
| Quadratic $\mathcal{A}_7^d$ + $H_V \in \{1, 1-2^d\}$ + 7-line $W$ | Fails `p^*` ($\mathrm{act\_E}=0$) | **FAILS** ($H_V, \prod W=1$ hold on Bern.) | **FAILS** ($0.474^d, 0.711^d$) | Passes | **FAILS** ($\prod W=1$) | **RETIRED** |
| $\mathbb{F}_2$ Tseitin parity (`E4` R1) | Rejects | Passes (`S` binary) | Passes | Rejects | **FAILS** ($\frac{6}{7}3.5^d$) | **CONCEDED** |
| Occupied $\sum \sigma (K_d * \sigma) = M$ (`E1*-Occ`) | Rejects (`p^*` gives $\vartheta^d$) | Rejects ($\tilde{P}\approx 2$) | **Collapses to $\le \vartheta^d$** | Beats | Rejects | **TIGHT AT $\vartheta^d$ ONLY** |
| Unweighted Hoffman / Donoho–Stark containers | — | — | **FAILS** ($2.11^d \ll 7^{0.92d}$) | **FAILS** ($0.2109\cdot 7^d$) | — | **RETIRED** |

**What IS still worth checking cheaply?** Only the single low-cost falsification probe **`E2-KS1`** (if authorized by Stage 3): enforcing **strict quadratic binary defect $Q_{\mathrm{bin}}(\sigma) = \sum \sigma(1-\sigma)$ + $L_{\mathrm{box}}$** at $M = \vartheta^d$ inside the $B_d$-tilted $\mathcal{Z}_7^d$-band under $\mathrm{act\_E} = 0$ at $d=4,5$, purely as a diagnostic check of whether Trap 2's $\mathcal{Z}_7^d$-band actually fails binary quantization even when $\mathcal{C}_{\mathrm{slab}}$ (`Trap 1`) is blocked. Otherwise, **park `UB-1` compute** until a genuine non-quadratic $\eta_0 > 0$ proof idea arises.

---

## 2. E4 Cross-Examination of `E5` (`LB`) & Constructive `S1-A / S1-B` Fusion

With `UB-2` parked and `UB-1` lacking an $\eta_0 > 0$ separator, **Door `LB` (`E5`) holds the sharpest concrete path to a Stage 3 breakthrough**—*provided* `P2-A / P2-B / S1-A` resolve Red-Team's three exact catches first:

1. **Cross-Examining `P2-A` (`GLC_d` Weil Equidistribution):**  
   In $\mathcal{V}_d = \{x \in \mathbb{F}_7^d : H^* x \equiv \phi(x) \pmod 7\}$, edge incidence $x + e \in \mathcal{V}_d$ ($e \in \{-1,0,1\}^d\setminus\{0\}$) requires $D_e \phi(x) := \phi(x+e)-\phi(x) \equiv H^* e \pmod 7$. For any Weil-equidistributed quadratic/cubic $\phi$ (`E5` §3.2), $\bar{d} \approx (3^d-1)/7^r = 44.61$ ($d=7$), $73.78$ ($d=11$), $94.86$ ($d=13$), capping Frieze random-graph $\alpha(\mathcal{V}_d) \approx \frac{2|\mathcal{V}_d|\ln\bar{d}}{\bar{d}}$ at `2,862 / 96,019 / 553,311` (missing `3,904 / 440,245 / 4,675,410` by $1.36\times$–$8.45\times$).  
   - **E4 Differential-Uniformity Diagnosis:** Even for separable cubic $\phi_m(x) = \sum_j c_{m,j} x_j^3$, $D_{e_j}(z^3) = (z+1)^3 - z^3 \equiv 3(z+4)^2 + 2 \pmod 7$ hits $4$ of $7$ residues ($\{0,1,2,5\}$), whose $w$-fold sumset for $w \ge 3$ covers all of $\mathbb{F}_7$—giving no edge suppression at typical conflict weight $w \approx \frac{2}{3}d$. Conversely, making $\phi = \psi(H^* x)$ depend only on $H^* x$ collapses back to coset unions (`p_safe = 0.0892`, clique $\sim 6.4 < 12$ at $d=7, r=3..4$).  
   - **Tightened Kill-Switch:** Before ANY GPU run, require a `< 60s` CPU screen verifying (i) $C_7^c$ at $d=5$ beats `ComplementLower.lean` (`>= 35`, NOT `>= 32` which random $G(343, 0.1864)$ already hits!), AND (ii) **$\bar{d}_{\mathrm{eff}} < 3$ at $d=7$** / **$\bar{d}_{\mathrm{eff}} < 1$ at $d=11,13$**. If no non-Weil $\phi$ passes this CPU gate, retire `P2-A` immediately.
2. **Cross-Examining `P2-B` (`MAQ_d`):**  
   Although $A^7 = -I$ removes the 7-point fixed line of $\mathcal{W}_{7,1}$, any $\langle A \rangle$-equivariant set in $C_7^{\boxtimes 7}$ still suffers $\sim 3^7 = 2,187$ self-conflicting vertices ($u \in N[Au]$) and symmetric pairwise orbit exclusions, with no explicit discrete Pisot `K_3` construction avoiding greedy's `719` stall. E4 recommends **retiring `P2-B`**.
3. **Endorsing & Refining `S1-A` + `S1-B` (Priority Stage 3 `LB` Candidate):**  
   `E5`'s catalytic extinction theorem (`O'=0`, `H'=H(3N^2+V^2)`, $N/B > 1/2$ self-sustainment, `K4a = C2_s3b^2` on $H=V$) rigorously explains `M3` (`3.25884 -> 3.25882679`). Auditing `hetGao_P_O_eq` ([`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L1039-L1046)) confirms Red-Team's catch: `.N, .A, .D` are rewritten by `inp.J0_N, inp.J0_A, inp.J0_D` and `sep(O,·) = {B, N}` is dominated by `H, V`. **Clean Fix (E4 $\times$ E5):**
   - Run Stage 3 `S1-A` **first directly on the 7-letter asymmetric $q \in \{4, 5, 6\}$ `Code` product** (`7^q = 2,401; 16,807; 117,649` weighted words under `Letter.sep`) feeding `(R40_w26, R75_w26, R55_w26)`—exploiting $A/D$ chirality (`1.368` vs `0.730`) and pre-`S3b` `O = H = V` (`11%–12%`) without relying on `hetGao_P_O_eq` lifting `sep19`!
   - In parallel, explicitly re-split `inp.J0_N` inside `R40_w26, R55_w26, R75_w26` (checking sub-port `sep` directly in `LayeredSubstLower` semantics rather than lifting `baseR5.N`'s `X001..X202`) AND run `S1-B` (two-sided $N/B > 1/2$ `hetGao` upgrade of `J_d` at $d=50, 60, 75$ into a single terminal `S3b -> C2_s3b`).

---

## 3. Direct-Hit Relevance Gate & Final Stage 3 Recommendation

| Track | Direct-Hit Gate & Wall Escape | Sharpness / `W32.3` Check | Stage 3 Compute Recommendation & Falsifiable Kill-Switch |
|---|---|---|---|
| **Door `UB-2` (`E4`)** | Open existential `[GAP-UB2]` / non-CVZ $\widetilde{Q}(T)$ only; no explicit functional escapes `fitting_block_diag` & `Complement-Sacrifice`. | Must hit $\Phi(C_5)=\sqrt{5}$, $\Phi(C_7^c)\in(2.109916,\sqrt{5}]$, $\Phi(C_7)<3.317667$. | **PARK (`0` compute).** |
| **Door `UB-1` (`E1–E4`)** | Isomorphism I exact, but no $\eta_0>0$ separator escapes `Bernoulli`, `Trap 2`, & `S_Tseitin` simultaneously. | $C_5^4$ zero defect; no decay toward $\vartheta$ at $d=4\to 6$. | **PARK heavy compute.** Optional cheap CPU diagnostic `E2-KS1` ($Q_{\mathrm{bin}}$-enforced $\mathcal{Z}_7^d$ at $d=4,5$): prune if defect decays with $d$. |
| **Door `LB` (`E5` `S1-A/B`)** | Directly constructs explicit `Realisation` beating `W26` (`3.2588400662`) via asymmetric $q=4..6$ `Code` on `(R40, R75, R55)` + two-sided $N/B>1/2$ `hetGao`, bypassing `S3b` extinction (`M3`). | Exact `Letter.sep` integer check on $C_5$ / $C_7$; zero floats in final certificate. | **PROMOTE `S1-A/B` (CPU MIP/CP-SAT):** Prune `S1-A` ($q=4..6$) if `Code` value $\le 1.030\% \prod W$ (or `<= 1.10708 * 367^68`); prune `P2-A` (`GLC_d`) on `< 60s` CPU gate unless $C_7^c$ $d=5 \ge 35$ and $\bar{d}_{\mathrm{eff}} < 3$ ($d=7$) / $< 1$ ($d=11,13$). |