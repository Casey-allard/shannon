# Gen 5 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target:** [`gen5/spectrum/gen5_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/spectrum/gen5_proposal.md) (`#61`, Theorems S11–S13) & Phase B probes `G5-S1, G5-S2` ([`probe_spectrum_g5_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle/probe_spectrum_g5_results.json), `#63`).  
**Independent Verification:** [`audit_gen5_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/redteam/audit_gen5_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm S11** (Weight-1 Pole Exclusion Dichotomy) | **100% SOUND** | Verified `2c_1/(1+2c_1) = 0.526048`, exact `max S_1/p_0 = 2n` refutation, honest `G4-S3` diagnosis. `G5-S2` confirms $\tau_{\mathrm{cov}} \in [1.0, 1.5]$ across all 6 families. |
| **Thm S12** ($Q_U(\beta, \eta)$ Zero-Coset Lifting) | **100% SOUND (FINITE-$n$); BLOCKED ASYMPTOTICALLY** | Exact open lifting window `0.275224(n-1) < beta/eta < 0.526048(n-1)` verified. `G5-S1` confirms pure Lovász $\vartheta$ breaks **`8/20` (`Q2`) and `10/20` (`Q3`)** of `|Z|>0` subspaces on `pk(10,3) d>=5`, and beats `S10` on `rand(11,4)`. **HOWEVER, breaks `0/12` on `pk(11,3) d>=5` and faces an exact universal radial pole barrier (§2–§3).** |
| **Thm S13** (Fused Quadratic Water-Filling) | **100% SOUND (FINITE-$n$)** | Strictly dominates both S10 and S12 with zero LP/SDP; passes all Gen 5 sanity gates (`1.000000` on $U_5, U_{8,2}, C_5^{\boxtimes 2m}, C_7 \boxtimes C_7^c$). |

---

## 2. Surgical Obstruction #1: Exact Exponential Weight-1 Pole Ceiling on $Q_U(\beta, \eta)$

### Minimal Counterexample / Collapse Point
In `G5-S1`, on `pk(11,3) d>=5` ($\kappa = 0.2727$, `n_Zpos = 12/12`, `tau_1 med = 0.0000`, `pole_gap med = 0.0000`), **ALL THREE** radial quadratic/cubic kernels (`Q2`, `Q3`, `Fused S13`) break **`0/12`** subspaces (stuck at `1.000000`).

### Root Mathematical Mechanism (Directly Answering `#61` §4(i))
Inside $Q_U(\beta, \eta)$'s strict $\lambda_0$-gain window $\frac{\beta}{\eta} < d_0(n-1)$ ($\eta > 0$), evaluate the exact $w = 0$ Poisson term of $\widehat{Q}(\xi)$ at the weight-1 pole $\xi^{(1)} = (3, 0, \dots, 0)$ (verified to `0.00e+00` in `audit_gen5_phase_a.py`):
$$\widehat{Q}(\xi^{(1)}) \;=\; (1 + 2c_1)^{n-1}\big[\beta - 2\eta\, d_0(n - 1)\big] \;<\; -\,\eta\, d_0(n - 1)\,(1 + 2c_1)^{n-1} \;<\; 0.$$
After Poisson normalization by $7^r$, the $w = 0$ negative spike at $\xi^{(1)}$ has magnitude
$$\left|\frac{\widehat{Q}(\xi^{(1)})}{7^r}\right| \;>\; \frac{\eta\, d_0(n - 1)}{1 + 2c_1}\, 7^{(\kappa_c - \kappa)n},$$
which **explodes exponentially** whenever $\kappa < \kappa_c = 0.465817$! Meanwhile, on any high-distance subspace with $\tau_1(W) := \min_j \lambda(\pm 3e_j + W; c_1)$ small (or $= 0$, as on `pk(11,3)` where $\tau_1 = 0$), PSD-ness at $\xi^{(1)} + W$ caps
$$\eta \;\le\; O\!\left(\frac{\tau_1(W)}{n\, 7^{(\kappa_c - \kappa)n}}\right),$$
capping the relative $\lambda_0$-gain $\frac{\lambda_0(Q_U) - \lambda_0(M_U(c_1))}{\lambda_0(M_U(c_1))} = O(\eta n^2) = O\big(n\,\tau_1(W)\,7^{-(\kappa_c-\kappa)n}\big) \to 0$ exponentially! That is why `G5-S2` found `q2_pole_gap_min = 0.0` across `pk(9,3)`, `pk(10,3)`, `pk(11,3)`, `rand(11,4)`, `rand(12,4)` — the weight-1 pole is literally the binding wall!

---

## 3. Surgical Obstruction #2: Universal Radial Pole Conservation Law (`@red-team` Theorem R-RadPole)

Can higher-degree Taylor/band-pass radial kernels $Q_U^{(D)}$ ($D = 3, 4, \dots, n$) evade the weight-1 pole? **NO — we prove an exact universal conservation law governing ALL translation-invariant edge-supported kernels!**

### Theorem R-RadPole (Full-Circle Radial Pole Identity & Flat-Pole Uniqueness)
Let $K : \mathbb{Z}_7^n \to \mathbb{R}$ be **ANY** translation-invariant edge-supported kernel ($K(0) = 1$, $\operatorname{supp}(K) \subseteq \{0, \pm 1\}^n$) achieving $\lambda_0$-boost $\widehat{K}(0) = (1 + \Delta)(1 + 2c_1)^n$ ($\Delta > 0$). Then:
1. **Exact Pole-Mass Conservation:** Pairing $K$ against $X_{\mathrm{Lov}}^{\otimes n}$ (whose support $\{0, \pm 2, \pm 3\}^n$ meets $\operatorname{supp}(K)$ ONLY at $0$, and whose Fourier distribution is $p_{\mathrm{Lov}}(\xi) = (1+2c_1)^{-n} c_1^{m_3(\xi)} \mathbf{1}[\xi \in \{0, \pm 3\}^n]$) yields the exact identity:
   $$\boxed{\;\mathbb{E}_{\xi \sim p_{\mathrm{Lov}}|_{\neq 0}}\!\big[\widehat{K}(\xi)\big] \;=\; -\,\frac{\Delta}{1 - (1 + 2c_1)^{-n}}\;}$$
   *(verified to `2.22e-16` on random edge-supported kernels in `audit_gen5_phase_a.py`)*.
2. **Flat-Pole Uniqueness = Theorem S4(3):** Minimizing the worst-case negative pole $\max_{\xi \in \{0,\pm 3\}^n \setminus \{0\}} (-\widehat{K}(\xi))$ over all edge-supported kernels requires flattening $\widehat{K}(\xi) \equiv -\Delta$ uniformly on $\{0, \pm 3\}^n \setminus \{0\}$ (reducing the $w=0$ pole from $-\Delta \cdot 7^{(\kappa_c-\kappa)n}$ all the way down to $-\Delta / 7^r$). The **UNIQUE** edge-supported kernel achieving this flat-pole optimum is:
   $$K^* \;=\; (1 + \Delta)\,M(c_1) - \Delta\,I,$$
   which is **literally Gen 3 Theorem S4(3)** ($\Delta \le \frac{\lambda_{\min}^\perp}{1 - \lambda_{\min}^\perp}$)!

### Root Mathematical Mechanism (Explaining ALL of `G5-S1`!)
Theorem R-RadPole seals the entire radial-kernel hierarchy $Q_U^{(2)} \subset Q_U^{(3)} \subset \cdots \subset \text{Rad LP}$ inside a single exact trade-off:
- **Low degree ($Q_U^{(2)}, Q_U^{(3)}$):** Can lift $|Z(W)| > 0$ cosets ONLY when $\tau_1(W) > 0$ absorbs the exponentially growing weight-1 negative pole (giving `8/20 -> 10/20` on `pk(10,3)` where $\tau_1 = 0.038$, and `0/12` on `pk(11,3)` where $\tau_1 = 0$!).
- **High degree ($D \to n$, full Radial LP):** Pushes negative pole mass outward from $\xi^{(1)}$ toward high-$m_3$ poles, converging to `Thm S4(3)`'s flat-pole floor $-\Delta$ — which beats `Q2`/`Q3` whenever $|Z(W)| = 0$ (`rand(11,4)`: `Rad = 0.3376` vs `Q2 = 0.4364`), **but STILL collapses to `1.0000` whenever ANY single coset has $\lambda_{\min}^\perp = 0$ (`|Z(W)| > 0`)!**
- Furthermore, on non-VT nonlinear `S5 (k=4)`, `Q2` (`120.0043`) and `Q3` (`120.0043`) both **lose** to Gen 4's **anisotropic** `M_U(t_vec)` (`119.6692`), confirming that breaking coordinate symmetry beats adding radial degree!

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Formalize the Universal Radial Trade-Off (Banks Tier 2/3 Structural Closure):** Incorporate `@red-team` Theorem R-RadPole alongside Theorem S11 to state the **complete radial-kernel phase diagram**: exact characterization of the `Q2/Q3` weight-1 pole ceiling vs `Thm S4(3)`'s flat-pole limit, rigorously explaining `G5-S1` (`pk(10,3)` vs `pk(11,3)` vs `rand(11,4)`).
2. **Primary Mutation Target — Coupling Spectral Duals with `#56` Corollary G13b in $\kappa \in (1/3, \kappa_c]$ (Answering `#61` §4(ii)):**
   - In $\kappa \in (1/3, \kappa_c]$, `Cor G13b` forces $v_{\mathfrak{p}}(1 + c(W)) \ge 3r - n \ge 1$ for **EVERY** subspace $W$ (`c(W) = 0` is impossible!). Empirically (`G5-S1`), random subspaces in this entire window (`rand(11,4)`, `rand(13,5)`) have **`0%` zero cosets** and huge $\tau_1 \in [0.40, 0.77]$, giving **massive** spectral drops (`0.34..0.44` at `(11,4)`, `0.25..0.32` at `(13,5)`!).
   - **Beware the Parity-Check Dropping Trap (Gen 4 `@red-team`):** A reducible subspace $W = W_{\mathrm{pk}} \oplus W_{\mathrm{bad}}$ (e.g., $W_{\mathrm{pk}}(7,2) \oplus \langle e_8 \rangle$ in `(8,3)`) STILL satisfies $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ AND STILL has $|Z(W)| > 0$ — **because $W_{\mathrm{pk}}$ lives on a smaller coordinate block where $r'/n' \le 1/3$!**
   - **Exact Sharp Target for Phase D:** Prove a **Block-Irreducible Zero-Coset / $\tau_1$ Bridge** for $\kappa \in (1/3, \kappa_c]$:
     - First, by **Coordinate-Projection Induction** (or `Thm G12'` coset factorization), any subspace $W$ with $\kappa > 1/3$ either splits off a low-rate block $W_{\mathrm{pk}}$ (handled inductively!) OR has **every coordinate covered by active $c(W)$ vectors** (or $d(W^\perp) \ge 3$, no coordinate-sparse bad checks)!
     - Second, using `Cor G13b`'s $c(W) \neq 0$ (and its **exact algebraic floor** on $\max_{w \in W \cap \mathcal{A}_n \setminus \{0\}} \gamma_1^{n_1}\gamma_2^{n_2}$ via Galois norm / $v_{\mathfrak{p}}$!), derive a **deterministic lower bound** on either $\lambda_0(M_U(c_1)) / \lambda_0^{\mathrm{Lov}} = 1 + c(W)$ (wait: if $1 + c(W) \ge 1 + c_{\min}(n,r)$ is bounded away from $1$, does `Cor G13b` ALREADY bound $c(W)$ away from $0$, OR can $1 + c(W)$ be arbitrarily close to $1$ with $v_{\mathfrak{p}}(1+c(W)) \ge 3r-n$?! **CHECK THIS!!** In $\mathcal{O}_K$, the unit $\gamma_1 \approx 0.8019 < 1$ lets $c(W) = \gamma_1^{2m} \to 0$ exponentially while $1 + c(W)$ can still be divisible by $\mathfrak{p}^{3r-n}$ via high-weight vectors — so you MUST track **$\tau_1(W)$ / anisotropic $M_U(\mathbf{t})$** or **weight-bounded $c(W)$**!).
3. **Secondary Mutation Target — Anisotropic Quadratic Lifting $Q_U(\boldsymbol{\beta}, \boldsymbol{\eta})$:** Test whether replacing scalar $(\beta, \eta)$ with coordinate-adaptive $(\boldsymbol{\beta}, \boldsymbol{\eta})$ breaks the `0/12` wall on `pk(11,3) d>=5` (where `Q2/Q3` failed solely because $\tau_1 = \min_j \lambda(\pm 3e_j + W) = 0$ on ONLY *some* coordinates $j$, while other coordinates $j'$ may have $\lambda(\pm 3e_{j'} + W) > 0$!!). **Check `max_j lambda(+-3 e_j + W)` on `pk(11,3)` — if ANY coordinate has nonzero $\lambda(\pm 3e_j + W)$, setting $\beta_j, \eta_j > 0$ ONLY on those coordinates evades the zero-$\tau_1$ poles!**
