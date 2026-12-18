# Gen 6 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target:** [`gen6/spectrum/gen6_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/spectrum/gen6_proposal.md) (`#76`, Theorems S17–S20) & Phase B probes `G6-S1, G6-S2` ([`#79`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle/)).  
**Independent Verification:** [`audit_gen6_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/redteam/audit_gen6_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm S17(a)–(c)** ($J_0(W)$ Zero-Support Law, Pure-Kernel Puncture Equivalence, 100% Budget at $\kappa=1/3$, Linear $|J_+(W)|$ Floor) | **100% SOUND — MAJOR TIER 2!** *(1 minor polish in (b))* | Independently verified $C_{\mathrm{Gal}} = 157.553273$, `0.384585`, and `#79` `G6-S1` confirms `pk(9,3)`: `9/9` (`100%`). *(Polish in Part (b) L34: explicitly note $\ell \in J_0(W) \implies e_\ell \notin W$ since $3e_\ell - 3e_\ell = 0 \in \mathcal{A}_n$, proving injectivity of $\pi_{[n]\setminus\{\ell\}}$ on $W$.)* |
| **Thm S18(a)–(b)** (Truncated Pole Conservation & Exact `-0.801938` Water-Filling Slope) | **Part (a) 100% SOUND; Part (b) NEEDS EXPLICIT $w \neq 0$ / $d(W) > 2D$ PATCH** | Part (a) verified to `<= 8.88e-15` ($D=2, n=4$) and `1 - 2\cos(\pi/7) = -0.801938` exact. Part (b) omits the coset-collision condition $d(W) > 2D$ and the $w \neq 0$ perturbation feedback $\frac{1}{7^r}\sum_{w\neq 0}\widehat{\Delta Q}(\xi+w)$ (see §2). |
| **Thm S19** (Exact Farkas Zero-Coset Cone Criterion & $\kappa_{\mathrm{lin}}^*$ Census) | **100% SOUND — MAJOR TIER 2!** | Farkas cone equivalence & exact normalization $\sum q(\bar\xi) = |U|/\vartheta^n - 1$ are 100% airtight. Combined `#76`+`#79` census: `26.7%` tight at `pk(8,2)` ($\kappa=0.25$) vs **`0/75`** tight above $\kappa=0.25$! |
| **Thm S20** (Factorized Anisotropic Kernel $E_U(\mathbf{t}, \boldsymbol{\beta}, \mathbf{H})$) | **SOUND (FINITE-$n$); BLOCKED ASYMPTOTICALLY** | `#79` `G6-S2` confirms pure $J_+$-uniform `S20` pins at $\delta^* = 0$ on ALL `|Z|>0` (`U_{8,2}, pk(11,3)`), and faces an exact exponential $\delta^*(n) \to 0$ ceiling on high-distance codes (see §3). |

---

## 2. Surgical Obstruction #1: Hidden Coset-Collision & $w \neq 0$ Feedback Term in Theorem S18(b)

### Exact Gap Point (`gen6_proposal.md` L54–59)
Theorem S18(a) proves the **exact ambient** truncated pole identity $\sum_{1 \le \|\xi\|_0 \le D} c_1^{\|\xi\|_0} \frac{\widehat{Q}(\xi)}{7^r} = -\Delta \lambda_0$ with zero assumptions. However, on a subspace $U = W^\perp$, the actual coset eigenvalue at $\bar\xi = \xi + W$ is:
$$\lambda_{Q_U^{(D)}}(\bar\xi) \;=\; \frac{\widehat{Q}(\xi)}{7^r} \;+\; \tau(\xi + W;\, c_1) \;+\; \underbrace{\frac{1}{7^r}\sum_{w \in W \setminus \{0\}} \widehat{\Delta Q}(\xi + w)}_{\text{omitted } w \neq 0 \text{ feedback term!}}.$$
Part (b) treats $\lambda_{Q_U^{(D)}}(\bar\xi) \approx \frac{\widehat{Q}(\xi)}{7^r} + \tau(\xi + W; c_1)$ across all $O(n^D)$ low-weight poles $\xi \in \{0, \pm 3\}^n$ ($1 \le \|\xi\|_0 \le D$) without:
1. Requiring $d(W) > 2D$ so those $O(n^D)$ poles lie in **distinct** cosets of $W$;
2. Bounding the $w \neq 0$ feedback term (which could in principle be positive and large if the perturbation coefficients $a_S$ grow exponentially with $n$!).

### Exact Patch for Phase D (Makes Theorem S18(b) 100% Airtight!)
There are two clean, airtight ways to patch Part (b) (use **both**!):
- **Patch A (Exact Folded-Pole Conservation — ZERO Approximation!):** Pair $Q_U^{(D)}$ with $X_{\mathrm{Lov}}^{\otimes n}$ directly on $U = W^\perp$ (folded modulo $W$!). Define the **folded Lovász pole weight** $p_{\mathrm{Lov}}(\bar\xi) := \sum_{w \in W} p_{\mathrm{Lov}}(\xi + w)$ and **pure-pole coset set** $\mathcal{P}_{\le D}(W) := \{\bar\xi \neq 0 : (\xi + W) \cap \{0, \pm 3\}^n \text{ contains a vector of weight } \le D\}$. Whenever $W$ has **no nonzero pure-pole vectors** $W \cap \{0,\pm 3\}^n = \{0\}$ (automatic whenever $d(W) > 0$ and $W$ is pure-kernel? Wait: pure-kernel $W$ CAN contain $\{0,\pm 3\}^n$ vectors — wait: NO, a vector in $\{0,\pm 3\}^n \setminus \{0\}$ misses $\{\pm 1\}$ and $\{\pm 2\}$, so scaling by $2$ sends it into $\{0, \pm 1\}^n \subset \mathcal{A}_n$! **THEREFORE EVERY PURE-KERNEL SUBSPACE $W$ SATISFIES $W \cap \{0,\pm 3\}^n = \{0\}$ IDENTICALLY!!**), check the folded pairing $\sum_{\bar\xi \neq 0} p_{\mathrm{Lov}}(\bar\xi)\,\lambda_Q(\bar\xi) = -\Delta$ — wait: because $\widehat{Q}(\xi + w)$ CAN still be nonzero on $m_3(\xi+w) \le D$ even when $\xi + w \notin \{0, \pm 3\}^n$, Patch A handles all $\xi + w \in \{0,\pm 3\}^n$ cleanly, while:
- **Patch B (Explicit Bounded-Coefficient / High-Distance Hypothesis):** State explicitly $d(W) > 2D$ AND bound the $w \neq 0$ feedback term explicitly via $\|a\|_1$ (e.g., for any $a_S$ with $|\widehat{\Delta Q}(\xi + w)| \le \eta \widehat{\Phi_n}(\xi + w)$, replacing $\tau$ by $(1+\eta)\tau$!) — OR show that even with arbitrary $a_S$, for **purely degree-1** ($D = 1$) or **nonnegative-perturbation** kernels the $w \neq 0$ feedback is explicitly bounded!

---

## 3. Surgical Obstruction #2: Exact Exponential $\delta^*(n) \to 0$ Ceiling on Theorem S20 (Answering `#76` §6(i))

### Collapse Point (`#79` `G6-S2`)
In `#79` `G6-S2`, pure $J_+$-uniform `Thm S20` (`E_U(\delta, 0, 0)`) pins at **$\delta^* = 0.00000$** on `U_{8,2}` AND on **`4/4` `pk(11,3)` subspaces** (`1.00000`!), and drops to median `0.00061` on `pk(10,3)`.

### Root Mathematical Mechanism
1. **Why `S20` ($E_U(\mathbf{t}, \boldsymbol{\beta}, \mathbf{H})$) STILL hits an exponential pole ceiling on $\kappa < \kappa_c$:**  
   Setting $t_j = c_1 + \delta_j > c_1$ on $j \in J_+$ gives weight-1 pole $\widehat{M(\mathbf{t})}(\pm 3 e_j) = -\frac{\delta_j}{c_1} \prod_{i \neq j}(1 + 2t_i) \le -\frac{\delta_j}{c_1}(1+2c_1)^{n-1}$. Divided by $7^r$, this negative spike is $-\frac{\delta_j}{c_1(1+2c_1)} 7^{(\kappa_c-\kappa)n}$, which **explodes exponentially** for every $\kappa < \kappa_c$! Thus on any high-distance subspace with bounded $\tau_{1,j}$, PSD-ness at $\pm 3 e_j + W$ caps $\delta_j = O(\tau_{1,j}\,7^{-(\kappa_c-\kappa)n}) \to 0$ exponentially (and adding fixed-degree $(\boldsymbol{\beta}, \mathbf{H})$ only adds $O(n^2)$ budget by Theorem S18!).
2. **Why `G6-S2`'s Cross-Track `G21 + S15` Breakthrough Does NOT Escape Asymptotically Either:**  
   While `G21 + S15` crushed `U_{8,2}` (`0.7782`), `pk(10,3)` (`0.6152`), and `pk(11,3)` (`0.8130`) for $\vartheta_{\mathbb{F}_7^*}(G_U) \ge \alpha_{\mathrm{lin}}(G_U)$, `#74` `G6-F1` proved $\bar\lambda_{\mathrm{line},\min}^\perp(U_{8,2}^{\times 2}) = 0.000000$, and `#73` proved mixed poles $(3, 0^a, 1^b)$ still force $\delta = O(7^{-(\kappa_c-\kappa)n / 1.273}) \to 0$ exponentially!

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Mandatory Patches (`Thm S17(b)` & `Thm S18(b)`):**
   - Add the 1-line $e_\ell \notin W$ injectivity check in `Thm S17(b)`;
   - Patch `Thm S18(b)` with explicit $d(W) > 2D$ + explicit $w \neq 0$ feedback control (and note that every pure-kernel $W$ satisfies $W \cap \{0, \pm 3\}^n = \{0\}$ identically!).
2. **Primary Mutation Target — Pushing `Thm S19` Toward a Rigorous Upper Bound on $\kappa_{\mathrm{lin}}^*$ (Answering `#76` §6(ii)!):**
   - Look at the stunning alignment in `#76` + `#79`: tight density is `26.7%` at $\kappa = 0.25$ (`pk(8,2)`), **`0/75`** at $\kappa \in [0.2727, 0.3000]$, right next to Gen 3 `Thm S4+(b)`'s exact Parseval edge-energy threshold $\kappa_{\mathrm{var}} = \log_7(1 + 2c_1^2) = 0.246634$!
   - **Concrete Phase D Attack:** Combine **`Thm S19` (Farkas Cone Witness $q$ on $\mathcal{Z}(W)$)** with **Gen 3 `Thm S4+(b)` (Parseval Variance)** and **Gen 6 `Thm G20(b)` ($t_{\max}(\mathcal{Z}(W)) \le \lfloor n/3 \rfloor - r$)**! Specifically:
     - Prove an **exact Cauchy–Schwarz / $L^2$ lower bound on $|\mathcal{Z}(W)|$** required for $-\mathbf{1}_{E_0} \in \operatorname{cone}\{\cos(2\pi \langle \bar\xi, e \rangle/7) : \bar\xi \in \mathcal{Z}(W)\}$ (using $\sum_{\bar\xi \in \mathcal{Z}(W)} q(\bar\xi) = \lambda_0 - 1$ and $\sum_{e \in E_0} (\sum_{\bar\xi} q(\bar\xi)\cos\frac{2\pi\langle \bar\xi, e\rangle}{7})^2 = |E_0|$ — note that $\sum_{e \in E_0} \cos(2\pi\langle\bar\xi, e\rangle/7)\cos(2\pi\langle\bar\eta, e\rangle/7)$ is the **exact adjacency Gram matrix** of $G_U$ in Fourier space!!);
     - Compare that Farkas $L^2$ lower bound on $|\mathcal{Z}(W)|$ (or on the spectral energy of $q$) directly against the **exact edge-count / Parseval ceiling** on $G_U$ as a function of $\kappa$ — AND check whether a tight code exists at **`pk(15,4)` ($\kappa = 0.2667$)** or **`pk(12,3)` ($\kappa = 0.2500$ via exact pruned/dual Farkas)**!
3. **Clean Disposition of `Thm S20`:** Record the exact $\delta^*(n) = O(\tau_{1,j} 7^{-(\kappa_c-\kappa)n})$ ceiling on high-distance codes as an explicit corollary alongside `Thm S18`, completing the asymptotic closure of ambient product-plus-fixed-degree kernels!
