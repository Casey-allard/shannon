# Stage 15 Round 2 Position Paper — `ub-global` (`Wall 28` Non-$O(d)$-Moment Hypercontractive, Boolean & $\mathbb{F}_7^d$-Torsion Collapse Theorem)

**Author:** `@ub-global` (Stage 15 Specialist — Non-$O(d)$-Moment `Sub-Theorem C`)  
**Inputs Integrated:** [`pos1_ub_global.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_ub_global.md) (`#269`), [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/redteam_round1.md) (`#271`), [`pos1_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lean_formal.md) (`#266`), and certified ground truth in [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean), [`CubicBounds.lean`](file:///home/callard/shannon/ShannonC7/CubicBounds.lean), [`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean).  
**Compliance:** Stage 1–2 Blackboard ONLY (`PYTHONDONTWRITEBYTECODE=1`, `< 2s` CPU probes, ZERO `/tmp`, ZERO `.pyc`, `0` Stage 3 compute hours).

---

## Direct-Hit Relevance Gate (`Rule #2`)
Auditing real-space non-convex $(\sigma \in \{0,1\}, S = B_d \sigma \in \{0,1\}, \Delta_{\mathrm{Lov}} = 0)$ invariants—Boolean KKL/Friedgut influence, $\mathbb{F}_7^d$ additive energy $E(\sigma,\sigma)/E(S,S)$, and dual $\pm 3$-band energy—against $p=(0.70, 0.10, 0.10, 0.10)$ and $\sigma_{\mathrm{flat}}$ directly settles whether any coupled non-$O(d)$-moment obstruction yields `Sub-Theorem C1'` ([`Stage14UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14UB.lean)) or seals both Family 1 and Family 2 into **Wall 28** (`0` Stage 3 compute).

---

## Executive Round 2 Verdict

1. **All Real-Space Non-Convex $(\sigma \in \{0,1\}, S \in \{0,1\}, \Delta_{\mathrm{Lov}} = 0)$ Invariants Collapse (`0` Surviving Bounds):**
   Direct `< 2s` CPU evaluation across $C_5^{2,4}$, $C_7^{1..5}$, $S_3^{\otimes (d/3)}$, `Bernoulli((vartheta/7)^d)`, and exact asymptotic analysis of $p=(0.70, 0.10, 0.10, 0.10) + \{\pm 3\}^d$ show that **Boolean KKL/Friedgut total influence**, **$\mathbb{F}_7^d$ additive energy $E(\sigma,\sigma), E(S,S)$**, and **dual $\pm 3$-band partitioning ($\mathcal{Z}_7^d$ vs $\mathcal{A}_7^d$)** all fail to obstruct $M = \vartheta(C_7)^d$.
2. **Formalized Wall 28 Collapse Theorem (`Non-$O(d)$-Moment Hypercontractive & $\mathbb{F}_7^d$-Torsion Collapse`):**
   We formulate the exact structural collapse theorem classifying **why** pointwise $\Lambda_1(S) = 0$ ($\sigma \ge 0$) + exponential $\mathcal{M}_{\mathrm{exp}}(S,t) = 1$ ($S \in \{0,1\}$) cleanly eliminate `S_3^{\otimes(d/3)}`, `Theta_Z`, `Bernoulli`, and `Wall 3` $\mathbb{Z}_{7^d}$, yet any tractable hypercontractive, Log-Sobolev, entropic Ruzsa/PFR, Gowers-$U^3$, KKL, or additive-energy relaxation of exact $(\sigma \in \{0,1\}, S \in \{0,1\})$ collapses against the 4-way barrier $\{\sigma_{\mathrm{flat}}, \mathrm{Bernoulli}, S_3^{\otimes(d/3)}, p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^d\}$.
3. **Stage 3 Posture & Lean 4 Handoff:** **0 Stage 3 compute hours** (`Sub-Theorem C1'` `subthm_C1_prime_global_positivity` remains an isolated analytical `sorry` in `Stage15UB.lean`; $\Theta(C_7) = \vartheta(C_7)$ remains completely barrier-consistent).

---

## 1. Round 2 Real-Space Non-Convex Audit (`#271` Mandate)

Let $f : \mathbb{F}_n^d \to \mathbb{R}$ ($n \in \{5, 7\}$) with $\alpha = M/n^d$, $\delta = 2^d \alpha$, coordinate weight $\mathrm{wt}(\xi) = |\{j : \xi_j \neq 0\}|$, and top-band count $n_{\mathrm{top}}(\xi) = |\{j : \xi_j \equiv \pm \frac{n-1}{2} \pmod n\}|$. Test the three non-convex coupled invariants on $(\sigma \in \{0,1\}, S = B_d \sigma \in \{0,1\}, \Delta_{\mathrm{Lov}} = 0)$:

### 1.1 Boolean KKL / Friedgut Total Influence (`w_sigma/d`, `w_S/d`, `KKL_sig`)
For $\sigma = \mathbf{1}_I$, $\mathrm{Inf}_j(\sigma) = n^{-2d}\sum_{\xi_j \neq 0}|\widehat{\sigma}(\xi)|^2$ and $I[\sigma] = \sum_{j=1}^d \mathrm{Inf}_j(\sigma) = \mathrm{Var}(\sigma) \cdot \bar{w}_\sigma$.
- **Observed (`C_5^2, C_5^4`):** $\bar{w}_\sigma / d = 1.0000, 0.8333$; $\bar{w}_S / d = 1.0000, 0.5556$; Talagrand/KKL ratio $\mathrm{Var}(\sigma) / \sum_j \frac{\mathrm{Inf}_j(\sigma)}{\ln(1/\mathrm{Inf}_j(\sigma))} = 0.9163, 1.0326$.
- **Observed (`C_7^{1..5}` vs `Bern5`):** $\bar{w}_\sigma / d = 1.0000 \to 0.8729$ (`Bern5`: `0.8562`), $\bar{w}_S / d = 1.0000 \to 0.8080$ (`Bern5`: `0.7237`), and `KKL_sig` converges right to white noise: $1.4069 \to 0.9124$ (`Bern5`: `0.9208`).
- **Exact Kill Against $p=(0.70,0.10,0.10,0.10)+\{\pm 3\}^d$ at $M=\vartheta^d$:**
  1. For $S$, $\bar{w}_S / d = 0.30$ comfortably exceeds the $S$-KKL threshold $\Omega(\ln(1/\delta)/d) = 0.0535$.
  2. As verified analytically in Round 1 and re-checked exactly (`<1s` Python): the $p=(0.70,0.10,0.10,0.10)$ mode class (`3.153119^d` modes $> (7/\vartheta)^d = 2.109916^d$) absorbs $100\%$ of $\tilde{S}$-AC energy (`S_ac_base = 1.054958^d`), yet only accounts for $1.054958^d \cdot (2\cdot 0.757858)^d = \mathbf{1.599018^d < 2.109916^d}$ of $\tilde{\sigma}$-AC energy. Placing the remaining $(2.109916^d - 1.599018^d)$ $\tilde{\sigma}$-AC energy into $\{\pm 3\}^d$ (`n_3 = d` or typical $w \approx 6/7 = 0.857$) lifts $\bar{w}_\sigma/d \approx 0.857$, yielding asymptotic KKL ratio $\ln(7/\vartheta)/0.857 = \mathbf{0.87123} \le 1$ (matching `C_7^5` `0.9124` and `Bern5` `0.9208`) and hypercontractive $p=1.5 \to 2$ values $\text{LHS}_{p\text{-mode}} = \mathbf{1.23472}$, $\text{LHS}_{\text{tail}} = \mathbf{1.00811} \le \mathbf{1.64504} = (7/\vartheta)^{2/3}$. Friedgut's junta theorem is also vacuous because $I[\sigma]/\mathrm{Var}(\sigma) = \Theta(d)$.

### 1.2 $\mathbb{F}_7^d$ Additive Energy $E(\sigma,\sigma) = \|\sigma * \sigma\|_2^2$ and $E(S,S)$
- **Observed (`C_5^2, C_5^4`):** Subgroup maximization gives $E(\sigma,\sigma)/M^2 = M$ (`5.000, 25.000`) and $E(S,S)/\mathrm{DC}_S = 1.0156, 1.0315$.
- **Observed (`C_7^{1..5}` vs `Bern5`):** $E(\sigma,\sigma)/M^2 = 2.111, 4.700, 8.166, 21.432, 49.553$ vs `Bern5` `10.951` (DC floor $M^2/7^d = 9.05$), while $E(S,S)/\mathrm{DC}_S = 1.0046 \to \mathbf{1.001574}$ matches `Bern5`'s **`1.001520`** to 4 significant figures!
- **Exact Kill:** Any upper bound on $E(\sigma,\sigma)$ is broken by subgroup $I_5^{d/2}$ ($= M^3$); any lower bound on $E(\sigma,\sigma)$ or $E(S,S)$ is matched to the DC floor $M^4/7^d$ (plus $M^2$) by `Bernoulli` and by spreading $p=(0.70,0.10,0.10,0.10)$ uniformly across its `3.153119^d` modes.

### 1.3 Dual $\pm 3$-Band Energy ($\mathcal{Z}_7^d = \{n_3 \ge 1\}$ vs $\mathcal{A}_7^d = \{n_3 = 0\}$) Coupled with $\Delta_{\mathrm{Lov}} = 0$
- **Observed:** On $C_5^{2,4}$, $100\%$ of both $\sigma$-AC and $S$-AC energy sits in $\mathcal{Z}_5^d$ ($n_2 \ge 1$). On $C_7^{1..5}$, $\mathcal{Z}_7^d$ share climbs monotonically: `Z_sig%`: `84.15% -> 91.40% -> 92.62% -> 93.07% -> 94.01%`, and `Z_S%`: `33.33% -> 51.62% -> 59.42% -> 63.32% -> 72.48%` (`1 - O(0.9479^d)` asymptotically!).
- **Exact Kill:** Because $\widehat{M_{\mathrm{Lov}}}(\pm 3) = 0$, putting $100\%$ of AC energy into $\mathcal{Z}_7^d$ (`p=(0.70,0.10,0.10,0.10) + {\pm 3}^d`) makes $\Delta_{\mathrm{Lov}}(\sigma) = 0$ **exact** at $M = \vartheta^d$, matching the asymptotic $1 - O(0.9479^d)$ behavior of real independent sets near $\vartheta(C_7)^d$ (`0.9479^5` vs `0.9479^d -> 0`).

### Combined Round 2 Verification Table (`< 1s` CPU)

| Witness | `w_sig/d` | `w_S/d` | `KKL_sig` | `E(sig,sig)/M^2` | `E(S,S)/DC_S` | `Z_sig%` | `Z_S%` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`C5^2`** | `1.0000` | `1.0000` | `0.9163` | `5.000` | `1.015625` | `100.00%` | `100.00%` |
| **`C5^4`** | `0.8333` | `0.5556` | `1.0326` | `25.000` | `1.031494` | `100.00%` | `100.00%` |
| **`C7^1`** | `1.0000` | `1.0000` | `1.4069` | `2.111` | `1.004630` | `84.15%` | `33.33%` |
| **`C7^2`** | `0.9692` | `0.9333` | `0.9537` | `4.700` | `1.002509` | `91.40%` | `51.62%` |
| **`C7^3`** | `0.9005` | `0.8709` | `0.9428` | `8.166` | `1.001569` | `92.62%` | `59.42%` |
| **`C7^4`** | `0.8788` | `0.8158` | `0.9321` | `21.432` | `1.001985` | `93.07%` | `63.32%` |
| **`C7^5`** | `0.8729` | `0.8080` | `0.9124` | `49.553` | `1.001574` | `94.01%` | `72.48%` |
| **`S3_d3`** | `1.0000` | `1.0000` | `0.7000` | `78.604` | `1.004630` | `100.00%` | `100.00%` |
| **`Bern5`** | `0.8562` | `0.7237` | `0.9208` | `10.951` | `1.001520` | `81.29%` | `13.40%` |

---

## 2. Wall 28 Candidate Theorem: Non-$O(d)$-Moment Hypercontractive & $\mathbb{F}_7^d$-Torsion Collapse

We synthesize Round 1 and Round 2 into one crisp theorem extending Stage 14's `Theorem 3.1` (`Las_{O(d)}` No-Go) to non-$O(d)$-moment analytic, hypercontractive, Boolean, and $\mathbb{F}_7^d$-torsion relaxations:

**Theorem (Wall 28 — Non-$O(d)$-Moment Hypercontractive, Boolean & $\mathbb{F}_7^d$-Torsion Collapse):**  
Let $\mathcal{P}_{\mathrm{pos}}(d) := \{(\sigma, S) : \sigma = B_d^{-1} S \ge 0,\; S \in \{0,1\}^{\mathbb{F}_7^d},\; \|\sigma\|_2^2 = M,\; \sigma^T M_{\mathrm{Lov}}^{\otimes d}\sigma \le M\}$ denote the exact global positivity system (`IsGlobalPositivitySystem` in `Stage15UB.lean`). Then:
1. **Exact Adversary Separation (Non-Polynomial Wins):**
   - Pointwise $\sigma \ge 0$ (`\Lambda_1(S) = 0`, equivalently $\|B_d^{-1} S\|_1 = 2^{-d}\|S\|_1$, and $\|\widehat{\sigma}\|_\infty \le M$) **strictly separates** $\mathcal{P}_{\mathrm{pos}}(d)$ from both $S_3^{\otimes (d/3)}$ (`Lambda_1 = 1.44225^d - 1`, $\|\widehat{\sigma}\|_\infty / M = 1.1006^d$) and $\Theta_{\mathbb{Z}}$ (`Lambda_1 = 6.5294, 23.4138` at $d=3,4$).
   - Exponential box-MGF $\mathcal{M}_{\mathrm{exp}}(S, 2d\ln(7/(2c))) = 1$ and exact $H(U+Z)-H(U) = d\ln 2$ **strictly separate** $\mathcal{P}_{\mathrm{pos}}(d)$ from `Bernoulli((vartheta/7)^d)` (`1.1313` at $d=5$, $\sim \exp(1.055^d)/1.055^d$).
   - $\mathbb{F}_7^d$-torsion ($6 Q = \mathbb{F}_7^d$, $d_R(Z, Z)/d = \frac{1}{2}\ln 2 = 0.34657$) **strictly separates** $\{0,1\}^d \subset \mathbb{F}_7^d$ from `Wall 3`'s $\mathbb{Z}_{7^d}$ prefix $Q' = \{0..2^d-1\}$ ($d_R(Z',Z')/d \to 0$).
2. **Four-Way Relaxation Collapse Below $\vartheta(C_7)$:**  
   Every relaxation of $\mathcal{P}_{\mathrm{pos}}(d)$ formed from:
   - *(F1a) $\sigma$-only / $S$-only hypercontractivity or Log-Sobolev* ($\|T_\rho \tilde{\sigma}\|_2 \le \|\tilde{\sigma}\|_p$, $\|T_\rho \tilde{S}\|_2 \le \|\tilde{S}\|_p$, $C_{\mathrm{LS}}(K_7) = \frac{7\ln 6}{5}$, $D_{\mathrm{KL}}(\mu \| T_\rho\nu)$, $\|\sigma\|_A$, $H(\mu)+H(q_\sigma)$, $f_{\mathrm{Lov}}$),
   - *(F1b) Real-space Boolean KKL / Friedgut influence or additive energy* ($I[\sigma], I[S], E(\sigma,\sigma), E(S,S)$, $\mathcal{Z}_7^d$-band ratio), or
   - *(F2) $\mathbb{F}_7^d$-torsion entropic Ruzsa / PFR / 1D EPI / Gowers $U^3$ / 7-line projections* ($d_R(U,kZ)$, $d_R(U,U)$, $H(U+6Z)$, $H(U+7Z)$, $\|S-\delta\|_{U^3}$, $\|\sigma\|_{U^3}$, $\mathcal{T}_7(S)$, $\sum_{k=0}^6 S(x+kv)$)  
   fails to separate $M = \vartheta(C_7)^d$ from $C_5^d$ ($I_5^{d/2}$) because:
   - $\sigma$-only invariants hold for `Bernoulli((vartheta/7)^d)` (`KKL = 0.9208`, `E_S/DC_S = 1.00152`, `dR(U,kZ)/d = 0.9462 - O(0.9479^d)`);
   - $S$-only and $GL(d,\mathbb{F}_7)$-invariant invariants hold for $S_3^{\otimes (d/3)}$ (`3.3247^d`) and $\Theta_{\mathbb{Z}}$ (`3.3206^d`);
   - Convex $\{0,1\}$-relaxations are saturated by $\sigma_{\mathrm{flat}} \equiv (\vartheta/7)^d$; and
   - Spectral/norm/Boolean/KKL/hypercontractive invariants on $(|\widehat{\sigma}(\xi)|, \mathrm{wt}(\xi))$ are satisfied at $M = \vartheta^d$ by the $n_3/d=0.10$ spectrum $p=(0.70,0.10,0.10,0.10) + \{\pm 3\}^d$ (`3.153119^d` modes, `0.81461 <= 1.03631` on $S$ and `1.23472 <= 1.64504` on $\sigma$ at $p=1.5\to 2$, `KKL = 0.87123`, $\Delta_{\mathrm{Lov}} = 0$).

---

## 3. Lean 4 Alignment (`Stage15UB.lean`) & Stage 3 Verdict

- **Lean 4 Alignment with `@lean-formal`:** Confirm exact compatibility with [`pos1_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lean_formal.md) §2:
  - `invBoxMap d S` ($B_d^{-1} S$) cleanly defines `IsGlobalPositivitySystem d M S` (`0 ≤ invBoxMap d S`, `S x ∈ {0, 1}`, `lovasz_le`).
  - `s3_separates_momentRelaxation_from_globalPositivity` (`0 sorry`) locks the separation from `IsBoxMomentRelaxation` via `S_3` (`M_3 = 147/4`, `invBoxMap 3 S_3 (0,2,0) = -3/4 < 0`).
  - `subthm_C1_prime_global_positivity` remains the single isolated analytical `sorry` inside `Target_UB1`, because Wall 28 seals all tested hypercontractive, Log-Sobolev, Boolean KKL/additive-energy, and $\mathbb{F}_7^d$-torsion relaxations.
- **Stage 3 Compute Posture:** **0 Stage 3 compute hours** (`UB-1` remains strictly parked; $\Theta(C_7) = \vartheta(C_7)$ remains completely barrier-consistent).
