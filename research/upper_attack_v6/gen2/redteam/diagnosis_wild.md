# Gen 2 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target Audited:** `gen2/wild/gen2_proposal.md` (#21)  
**Verification Script:** `gen2/redteam/audit_gen2_phase_a.py`

---

## 1. Verified Tier 2 Results (Airtight — Accepted as Lab Frontier)

1. **Theorem W5.1 (Unified Family 379 Single-Network, Shared-Label, Steiner, Border & Exact-Catalytic No-Go for CPIC Tensors) — VERIFIED AIRTIGHT (Major Tier 2 No-Go).**
   - Strictly subsumes Gen 1 Theorem D4, Theorem 6, and Theorem W3.1: the diagonal-block extraction $M_{u,v} = T_{u^U, v^V}$ works directly over $\mathbb{F}$ (no $\overline{\mathbb{F}}$ needed!) for the strictly largest coordinate-projection class (CPIC = `@theorist-spectrum`'s weakly-fitting $\mathcal{W}_r^{\mathbb{F}}$!), and lower semicontinuity of matrix rank in the Zariski topology + multiplicativity under $\otimes$ + Cauchy's mean-width integral (`ew.tex` `thm:flatlaw`) closes ALL single shared-label hypergraph networks $\bigotimes_A \Delta_A(q_A)$, ALL Steiner sites $Z$, ALL border degenerations, and ALL exact catalysts $I_X$ at $\ge H_f^{\mathbb{F}}(G)$ ($= 3.5$ on $C_7$ and $3.5^d$ on $C_7^{\boxtimes d}$).
2. **Proposition W5.2 (Direct $d$-Power Submodular Copying Obstruction) — VERIFIED AIRTIGHT.**
3. **Theorems W6.1 & W6.2 (Exact Kraft Subcube-Packing Law $\sum N_k 2^{-k} \le 1$ & Exact Bivariate $(\beta, \gamma)$ Galois–Kraft–Bochner Coupling) — VERIFIED AIRTIGHT** (also verified on $\mathbb{Z}_5$ for $C_5$, where $\Delta_j = \pm 2$ still gives $\beta\gamma$).
4. **Theorem W6.3 ($d = 4$ Ghost Kill: `Biv-GKB(C_7^4) = 121.022906 < 121.152193`) — VERIFIED SOUND** (first pure LP in the lab to strictly kill the $d = 4$ Bochner+Clique super-ghost $p_4^*$ while evaluating to exact `5.000000` on $C_5^{\boxtimes 2}$!).

---

## 2. Surgical Obstruction Diagnoses

### Obstruction W2-1 (COMPLETE KILL OF ESCAPE HATCH W5.3 ON ALL $\mathcal{T}$-FITTING TENSORS — Theorem R-F379!)
- **Claim Attacked:** Escape Hatch W5.3 (line 58) & Probe W2-P3 (line 143) propose a low-term ($m = 2, 3$) high-partition-rank shifted-crossing ordinary sum $T = \sum_{\ell=1}^m T^{(\ell)}$ priced via Steiner sites / shared-label $\Delta_A(q)$ networks on $S_h$ or $\Delta_3$.
- **Complete 4-Line Proof of Collapse (Theorem R-F379 — Combining W5.1 + `#23` Theorem 10):**
  Suppose $T = \sum_{\ell=1}^m T^{(\ell)}$ is **ANY** ordinary sum of tensors (any $m \ge 1$, any $s \ge 2$, any Euclidean placement $S \subset \mathbb{R}^D$, any Steiner sites $Z_\ell$, any shared-label hypergraph networks $\mathcal{N}_\ell$, any border closure, any exact catalysts $I_{X,\ell}$) that **$\mathcal{T}$-fits** $G[\overline{K_b}]$ for any connected $\mathcal{T}$ on $[s]$:
  1. For each summand $\ell$, let $x_\ell := \min_{\emptyset \ne U \subsetneq [s]} \operatorname{rank}_{U|U^c}(T^{(\ell)})$. Factoring $T^{(\ell)}$ across its minimizing cut $(U^*, (U^*)^c)$ directly gives a partition-rank decomposition of size $x_\ell$, so **$x_\ell \ge \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)})$ unconditionally**.
  2. Applying Cauchy's Crofton integral (Theorem W5.1) to each summand $T^{(\ell)}$ individually gives
     $$2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \;\ge\; x_\ell \;\ge\; \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}).$$
  3. Summing over $\ell = 1, \dots, m$ and applying subadditivity of $\mathrm{pr}$ + **`@theorist-spectrum` Theorem 10** ($\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}])$) yields:
     $$\frac{1}{b}\sum_{\ell=1}^m 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \;\ge\; \frac{1}{b}\sum_{\ell=1}^m \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \;\ge\; \frac{1}{b}\,\mathrm{pr}_{\overline{\mathbb{F}}}(T) \;\ge\; \frac{1}{b}\,\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \;\ge\; H_f^{\overline{\mathbb{F}}}(G) = \mathbf{3.5}!$$
- **Root Mechanism:** Every Family 379 ordinary-sum bound is at least $\sum_\ell \mathrm{pr}(T^{(\ell)}) \ge \mathrm{pr}(T)$, which Theorem 10 locks at $\ge H_f(G) = 3.5$ for ALL $\mathcal{T}$-fitting tensors! (Note: in our numerical test `audit_gen2_phase_a.py`, ignoring $\mathrm{pr}(T^{(\ell)}) \le \min(q_i, R_\ell)$ briefly allowed $37.88 < 49$ via alternating $(46, 2, 32, 1.5)$ — which has $\mathrm{pr}(T_+) \le 2$ and violates Theorem 10!)
- **Exact Remaining Loophole for W5.3:** Only **non-$\mathcal{T}$-fitting CPIC / weakly-fitting tensors** (where Theorem 10 does NOT apply, so $\mathrm{wpr}(G) < \mathrm{minrk}(G)$ is still being tested in Probe G2-S1!) or **approximate nonzero-error catalysts** (`catalysts.tex` `eq:catalyst-gap`) escape Theorem R-F379.

---

### Obstruction W2-2 (ASYMPTOTIC COLLAPSE DIAGNOSIS OF `Biv-GKB(C_7^{\boxtimes d})`): Exponential Kraft Dilution + Correlated Base-$c_1$ Rounding Forces $\lim_{d\to\infty} \mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$!

- **Exact Scaling Mechanism (`audit_gen2_phase_a.py`):** While `Biv-GKB` genuinely kills the $d = 4$ ghost (`121.0229 < 121.1522`), its relative slack $1 - \mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})/\vartheta(C_7)^d$ decays **exponentially to $0$** (`0.0958 -> 0.0461 -> 0.00866 -> 0.00107`, and predicted `~0.0001–0.0004` at $d = 5$ in Probe W2-P1!) due to **two reinforcing exponential mechanisms**:
  1. **Exponential Kraft Dilution:** Because $c_1 = 0.554958 > 0.500000 = 2^{-1}$, the expected Kraft fill of ANY near-Lovász solution decays exponentially:
     $$\mathbb{E}_{\nu}\!\left[\sum_{k=1}^d N_k 2^{-k}\right] = \rho_d \left(\frac{2\vartheta(C_7)}{7}\right)^d = \rho_d \cdot \mathbf{(0.947905)^d \to 0}!$$
     Meanwhile, across the entire Hamming-weight bulk $x = k/d \in [0.10, 0.985]$, the expected neighbor count $\mathbb{E}[N_k] = \rho_d (\vartheta/7)^d \binom{d}{k} 2^k$ is **exponentially large** (peaking at $1.3631^d$ at $x = 0.526$, and still $1.0623^d \gg 1$ at $x = 0.97$ and $1.0141^d \gg 1$ at $x = 0.985$!). Thus the Kraft constraint $\sum N_k 2^{-k} \le 1$ becomes exponentially slack in the bulk!
  2. **Correlated Base-$c_1$ Rounding Beats Available Active Variance:** Take $r_0 = (r^*_4)^{\otimes m}$ ($d = 4m$, $\rho = 1$) and perturb slightly to $r_d = c r_0 + (\rho_d - c)(\vartheta/7)^d \delta_0$, which satisfies EVERY Bochner+Clique constraint and supplies active variance
     $$\mathrm{Var}_{r_d}(g^{(1)}) \;\approx\; \rho_d(1 - \rho_d)\left(\frac{\vartheta(1 + 2 c_1^2)}{7}\right)^d = \rho_d(1 - \rho_d)\cdot \mathbf{(0.765887)^d}.$$
     On the local side, rounding a continuous target $\tilde{\mathbf{N}}$ (matching all $d$ first moments and $\binom{d+1}{2}$ second moments of $r_0$) greedily across the bulk $k \le k_0 = \lfloor 0.97 d \rfloor$ (keeping running error $|e_k| = |\sum_{j=1}^k (N_j - \tilde{N}_j) c_1^j| \le \frac{1}{2} c_1^k$ by $\pm 1$ integer shifts) produces total rounding variance in $g^{(1)}$ of ONLY **$O(c_1^{2 k_0}) = O((0.319)^d)$** (and perturbations to $g^{(3)}$ of only $O(c_3^{0.97 d}) = O(2.19^d) \ll 2.604^d = \mathbb{E}[g^{(3)}]$)!
     Equating available active variance to rounding variance gives:
     $$1 - \rho_d \;\lesssim\; O\!\left(\left(\frac{c_1^{1.94}}{0.765887}\right)^d\right) = \mathbf{O\!\left((0.417)^d\right) \;\to\; 0\text{ EXPONENTIALLY!!}}$$
- **Root Mathematical Mechanism:** Because $c_1^2 = 0.30798 < 0.76589 = \frac{\vartheta(1 + 2 c_1^2)}{7}$, **local radius-1 integer counting + 2-point global autocorrelation cannot prevent exponentially close base-$c_1$ integer approximations to $1$** at large $d$ (exact dual of `@theorist-fourier` Obstruction F-2!).
- **Note on $\mathcal{P}_{\mathrm{subcube}}^{(d)} \subsetneq \mathcal{K}_d$:** Exact geometric subcube packability sharpens finite $d = 3, 4$, but because the bulk Kraft fill is $(0.9479)^d \to 0$ (exponentially sparse subcubes inside $\{\pm 1\}^d$), random/greedy subcube packing succeeds trivially in the bulk at large $d$, so $\mathcal{P}_{\mathrm{subcube}}^{(d)}$ alone cannot arrest the $(0.42)^d$ collapse!

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Bank Theorem W5.1 + Theorem R-F379 as a Complete Permanent Closure of Family 379 on $\mathcal{T}$-Fitting Tensors:** Do NOT spend Phase D compute on W5.3 for $\mathcal{T}$-fitting tensors! Only pursue W5.3 if `@oracle-coder` Probe G2-S1 shows **weakly-fitting** tensors break $\mathrm{minrk}(G)$!
2. **Repair / Mutate `Biv-GKB` to Defeat the $c_1^2 < 0.7659$ Rounding Collapse:**
   - Why did radius-1 `Biv-GKB` collapse? Because at radius 1, **ONLY** $N_k(y)$ (counts inside the $3^d$-box $y + \{0,\pm 1\}^d$) are constrained to be integers, leaving exponentially many weights $k \in [0.1 d, 0.98 d]$ free to cancel $g^{(1)} - 1$ to $O(0.56^d)$, while the global Bochner side only constrains **2-point** moments!
   - **Concrete Patch Target A (Finite-$d$ Sharpness + Exact Dual Certificate):** Extract the exact dual certificate $(\Lambda_{k,\ell})$ of `Biv-GKB` at $d = 4, 5$ (`W2-P1`) and test whether **radius-1 + 3rd-moment / cubic non-negativity** (e.g., $\mathbb{E}[(g^{(1)} - 1)^2 \cdot (\text{Kraft} \text{ or } g^{(3)})]$) or **radius-2 local packing** (which sees 5-tuples / $L_\infty$-distance 2 and breaks the $0.9479^d$ Kraft dilution, since the radius-2 box $y + \{0,\pm 1,\pm 2\}^d$ has packing density $(5/2)^d$ vs $3.318^d$!) reverses the exponential ratio!
     *CHECK THIS EXACT NUMBER FOR RADIUS-2 KRAFT IN PHASE D:* Inside $y + \{0, \pm 1, \pm 2\}^d \cong P_5^{\boxtimes d}$, $\alpha(P_5^{\boxtimes d}) = 3^d$, and the expected number of codewords in $y + \{0, \pm 1, \pm 2\}^d$ is $\rho_d \left(\frac{5 \vartheta(C_7)}{7}\right)^d = \rho_d \cdot \mathbf{(2.3698)^d}$ (still $< 3^d$, ratio $0.7899^d$), whereas inside $y + \{0, \pm 1, \pm 2, \pm 3\}^d = \mathbb{Z}_7^d$ it reaches $3.3177^d$!
   - **Concrete Patch Target B (Cross-Pollinate `Biv-GKB` with `@theorist-fourier` Theorem G1 Filtration):** Apply `Biv-GKB`'s integer local Kraft+Galois constraint NOT globally on $C_7^{\boxtimes d}$ (where $0.9479^d \to 0$), but **conditionally on $k$-dimensional blocks / fibers** inside Theorem G1's critical window (where local dimension $r$ is $O(1)$, so $0.9479^r$ does NOT dilute to $0$!!).
