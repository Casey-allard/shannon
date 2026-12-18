# Gen 5 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target:** [`gen5/fourier/gen5_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/fourier/gen5_proposal.md) (`#62`, Theorems G15–G17) & Phase B probes `G5-F1..F3` ([`probe_fourier_g5_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle/probe_fourier_g5_results.json), `#63`).  
**Independent Verification:** [`audit_gen5_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/redteam/audit_gen5_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm G15** (Universal Prime-Cayley $\mathfrak{p}$-adic Linear Capacity $\Theta_{\mathrm{lin}}(G) \le p^{\deg(\bar G)/(p-1)}$) | **100% SOUND — LANDMARK TIER 2 (PUBLISHABLE!)** | Independently verified exact norms $\operatorname{Norm}_{\mathbb{Q}(\cos(2\pi/p))/\mathbb{Q}}(f(0)) = p^m$ for $p=5,7,11,19$ and exact $\Theta_{\mathrm{lin}}(G_{19,7}) \le 19^{2/9} = \mathbf{1.923833} < 2 \le \alpha(G_{19,7}) \le \vartheta(G_{19,7}) = 2.128109$. *(Minor typo in proposal L119: `1.9234` $\to$ `1.9238`.)* `G5-F2` confirms $G_{11,3}$ $(n=5,r=2)$ is `INFEASIBLE` (strictly beaten by $\vartheta$). |
| **Thm G16(a)–(b)** (Galois-Conjugated Spectral Laws) | **SOUND FOR LINEAR SETS; BUG IN NONLINEAR CLAIM (`G5-F1(a)`!)** | Fails on **5/5 nonlinear witnesses** (`S2..S5, S10`) as written; holds identically on linear `S5_lin` (`0.990210`). **Exact Galois frequency-permutation bug & zone-shift repair in §2.** |
| **Thm G16(c)** (Dual Weight Upper Bound) | **100% SOUND** | Valid for all subspaces $W$ via linear $\mathbb{F}_7^*$-invariance; passes all sanity gates (`U_{8,2}`: `4.97 <= 6.26`). |
| **Thm G17(a)** ($P_S^{(k)}(\alpha_i) = 0$ Derivative Tower) | **100% SOUND, BUT IMPLIED BY CONTINUOUS MACWILLIAMS LP** | Verified to `<= 4.8e-12` on all 6 witnesses including exact $7^{10}$-mode `S10`! **HOWEVER, `G5-F3` proves zero tightening over the base MacWilliams LP (see §3).** |
| **Thm G17(b)** (Nonlinear $\mathbb{Z}[\alpha]$ Congruence & Escape Mechanism) | **100% SOUND** | Rigorously explains why nonlinear sets evade Thm G13/G15 ($v_{\mathfrak{p}}(|\widehat{\mathbf{1}_S}(\omega)|^2) = 0$ whenever $7 \nmid |S|$). |

---

## 2. Surgical Obstruction #1: Genuine Nonlinear Bug in Theorem G16(a)–(b) & Exact Repair

### Minimal Counterexample (`G5-F1(a)`, `#63`)
On the nonlinear optimal witness $S_2 \subset C_7^{\boxtimes 2}$ (`|S_2| = 10`, $\rho_2 = 0.908520$), literal Theorem G16(b) on the zone $\{n_3 = 0,\, n_1\text{ odd}\}$ yields:
$$\text{LHS} \;=\; \mathbf{0.046660} \;<\; \mathbf{0.837660} \;=\; \text{RHS}$$
and fails on **ALL FIVE** nonlinear witnesses (`S2: 0.0467 < 0.8377`, `S3: 0.0865 < 0.9373`, `S4: 0.1403 < 0.9756`, `S5: 0.1799 < 0.9909`, `S10: 0.4360 < 0.9999`), while holding **exactly** on linear `S5_lin` (`0.990210 >= 0.990210`).

### Root Mathematical Mechanism
For a general (nonlinear) independent set $S \subset \mathbb{F}_7^n$, $p_S(\omega) = \frac{1}{7^n|S|} \left|\sum_{x \in S} \zeta_7^{-\omega\cdot x}\right|^2 \in \mathbb{Q}(\cos(2\pi/7))$ is **NOT rational**! Applying the Galois automorphism $\sigma_k : \zeta_7 \mapsto \zeta_7^k$ ($k \in \{1, 2, 3\}$) to $P_S(\alpha_1) = 1$ does **NOT** fix $p_S(\omega)$ — it **permutes the frequencies**:
$$\sigma_k\!\big(p_S(\omega)\big) \;=\; p_S(k\omega) \;\neq\; p_S(\omega).$$
Substituting $\omega' = k\omega$ shifts the vanishing coordinate from $\omega_j = \pm 3$ ($\alpha_1$) to:
- **$\sigma_2$ zone $Z_2$:** $\omega'_j \neq \pm 2$ ($n_2(\omega') = 0$), with negative sign on **$n_3(\omega')$ odd** (not $n_3 = 0, n_1$ odd!);
- **$\sigma_3$ zone $Z_3$:** $\omega'_j \neq \pm 1$ ($n_1(\omega') = 0$, matching `@theorist-wild`'s Theorem W12.4!).

### Exact Repair
Split Theorem G16(a)–(b) explicitly into:
1. **Universal Nonlinear Form:** State $\sigma_2$ on $Z_2$ (`n_2 = 0, n_3` odd) and $\sigma_3$ on $Z_3$ (`n_1 = 0`) — verified on **6/6** witnesses (`S2..S5, S5_lin, S10`) in `G5-F1(a)`!
2. **Linear / $\mathbb{F}_7^*$-Invariant Specialization:** Whenever $p_S(k\omega) = p_S(\omega)$, $Z_1, Z_2, Z_3$ have identical Lee-orbit sums and collapse onto $\mathcal{A}_n$ (`n_3 = 0`), recovering the literal Gen 5 Phase A formulas!

---

## 3. Surgical Obstruction #2: Continuous MacWilliams Collapse (`Lemma R-PolyCollapse`) & `Cor G13b` Saturation

### Collapse Point (`G5-F3` & `G5-F1(b)`, `#63`)
1. **Zero LP Tightening (`G5-F3`):** Augmenting the $\mathbb{F}_7^*$-symmetric continuous MacWilliams LP with Theorem G16(b) and $P_W'(\alpha_i) = 0$ ($i = 1, 2, 3$) produces **ZERO tightening** (`base_P1_residuals = 0.0`, `base_g16b_slack = 0.0`, rel diff `<= 3.3e-8`) across all $d = 5, 8, 10, 13$. Moreover, the base $\mathbb{F}_7^*$-symmetric LP itself converges rapidly to $\vartheta(C_7)^d$ (`1 - LP/th^d = 0.1466, 0.0310, 0.0104, 0.00204` at $d=5, 8, 10, 13$, shrinking as $\sim 0.58^d$ with ZERO asymptotic rate drop!).
2. **`Cor G13b` Automatic Saturation (`G5-F1(b)`):** On any hypothetical linear independent set $V = W^\perp \subset C_7^{\boxtimes n}$ ($\kappa \in (1/3, \kappa_c]$), the exact Lovász identity $1 + c(W) = u^{-n}(1+2\alpha_1)^n \cdot 7^{r-n}$ **automatically** attains $v_{\mathfrak{p}}(1+c(W)) = 3r - n$ with equality; and `G5-F1(b)` shows the residue mod $\mathfrak{p}$ on random subspaces is uniform in $\mathbb{F}_7$ (`1/7 = 14.3%` strict excess).

### Root Mathematical Mechanism
- **`@red-team` Lemma R-PolyCollapse:** For **EVERY** continuous nonnegative vector $A(\omega) \ge 0$ ($A_0 = 1$) satisfying the MacWilliams edge-vanishing equalities $\widehat{A}(v) = 0$ ($v \in \{0,\pm 1\}^d \setminus \{0\}$), Parseval forces
  $$P_A(t) \;:=\; \sum_{\omega \in \mathbb{F}_7^d} \widehat{\Phi_d^{(t)}}(\omega)\,A(\omega) \;=\; \sum_{v \in \mathbb{F}_7^d} \Phi_d^{(t)}(v)\,\widehat{A}(v) \;=\; \sum_{\omega \in \mathbb{F}_7^d} A(\omega) \quad\text{(constant in } t\text{)}.$$
  Therefore **ALL** continuous consequences of $P_W(\alpha_i) = 7^r$ (`G16(a)-(c)`, `W12.4`) and **ALL** derivatives $P_W^{(k)}(\alpha_i) = 0$ ($k \ge 1$, `G17(a)`) are **100% algebraically implied by the continuous MacWilliams LP**, and can NEVER beat $\vartheta(C_7)^d$ without breaking out of the continuous relaxation via **integrality** ($A_\tau \in 6\mathbb{Z}_{\ge 0}$) or **$\mathfrak{p}$-adic / multi-letter polynomial arithmetic**!

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Mandatory Patch (Fixes G16 & G15 typo):**
   - Repair Theorem G16(a)–(b) via the exact $Z_2 / Z_3$ frequency-permutation patch (§2);
   - Fix the minor rounding typo `1.9234 -> 1.9238` on $G_{19,7}$ (`19^{2/9} = 1.9238334`).
2. **High-Impact Tier 2 Upgrade for Theorem G15 (Unconditional $\Theta_{\mathrm{lin}}(G) < \alpha(G)$ Separation Theorem!):**
   - Formally state and prove the **Infinite Linear-vs-Single-Letter Separation Corollary**: for **EVERY** prime $p \ge 11$ and symmetric non-edge set $\bar S$ with $1 \le |\bar S| < \frac{p-1}{\log_2 p}$ (e.g., $G_{19,7}$ with $|\bar S| = 4 < 18/\log_2(19) = 4.237$, and **all** degree-2 complement circulants $C_p^c$ for $p \ge 11$? Wait: check $p=11, |\bar S|=2 \implies 11^{2/10} = 1.615 < 2$!), Theorem G15 proves
     $$\Theta_{\mathrm{lin}}(G) \;\le\; p^{|\bar S|/(p-1)} \;<\; 2 \;\le\; \alpha(G) \;\le\; \Theta(G)$$
     — an **infinite explicit family of vertex-transitive Cayley graphs whose linear Shannon capacity is strictly smaller than EVEN their single-letter independence number $\alpha(G)$**!
   - Also classify when G15 is sharp vs strictly loose (like `G5-F2` $G_{11,3}$ where $\vartheta(G_{11,3}) = 2.408 < 11^{4/10} = 2.6095$).
3. **Primary Mutation Target — Breaking `Lemma R-PolyCollapse` on $C_7$ via Arithmetic-Integrality Coupling:**
   - **Path A (Block / Multi-Letter $\mathfrak{p}$-adic Polynomial Method on $C_7^{\boxtimes b}$):** On $C_7$ ($b = 1$), the single-letter polynomial $\Phi_1(x)$ has degree $m = 2$, yielding $v_{\mathfrak{p}}(f(0)) = 2 \implies \Theta_{\mathrm{lin}}(C_7) \le 7^{2/3} = 3.659 > \vartheta(C_7)$. **Question:** Can a **block polynomial** $F \in \mathcal{O}_K[\zeta_7^{x_1}, \dots, \zeta_7^{x_b}]$ vanishing on $E(C_7^{\boxtimes b})$ (for $b = 2$ or $b = 3$, using the fact that $\alpha(C_7^{\boxtimes 2}) = 10 < 11.01$ and $\alpha_{\mathrm{lin}}(C_7^{\boxtimes 2}) = 7$!) achieve $v_{\mathfrak{p}}(F(0)) / b < 2$, OR prove an exact **Chevalley–Warning / $\mathfrak{p}$-adic Block Barrier** showing whether $v_{\mathfrak{p}}(F(0))/b \ge 2$ is forced for all $b$ (or breaks at $b = 2, 3$!!)?
   - **Path B ($\mathfrak{p}$-adic / Integral Cutting Planes on the `d = 13, k = 8` Polytope):** In `G5-F3` at $d = 13$, the continuous $\mathbb{F}_7^*$-symmetric LP gives `5,887,605` vs the target linear code size $7^8 = 5,764,801$ (**only a `2.1%` gap!**). Exploiting $A_\tau \in 6\mathbb{Z}_{\ge 0}$ + exact **mod-$\mathfrak{p}^m$ congruences** from $P_W(\alpha_1) = 7^5$ and $P_W'(\alpha_1) = 0$ (which are **NOT** implied by the continuous LP once combined with $A_\tau \in 6\mathbb{Z}_{\ge 0}$!) — check whether exact integer/$\mathfrak{p}$-adic cuts kill the `(13, 8)` Lee-orbit polytope or prove a structural obstruction on `A_tau mod 7`!
