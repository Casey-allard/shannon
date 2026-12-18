# Gen 4 Phase C Surgical Obstruction Diagnosis — `@theorist-fourier`

**Target:** [`gen4/fourier/gen4_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/gen4_proposal.md) (`#50`) + Phase B Probes `G4-F1`, `G4-F2`, `G4-F3` (`#47`, `#51`)  
**Verification Script:** [`audit_gen4_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/audit_gen4_phase_a.py) (exit 0)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Strict Gen 4 Extensive-Decay Gate |
|---|---|---|
| **Theorem G10(a)–(d)** (Boosted Dual $\Phi_U^{(\beta)}$ & Weight-1 Pole Boundary) | **100% AIRTIGHT (Tier 2)** | Exact tensor-multiplicativity; Part (d)'s weight-1 pole $\xi_0 = (3,0,\dots,0)$ rigorously kills $t^*(U) - c_1 = O(7^{-(\kappa_c-\kappa)n})$ on high-$d(W)$ subspaces (confirmed by `#51` `G4-S2(a)`). |
| **Theorem G11(a)–(c)** (Schrijver Water-Filling Collapse & Higher-Moment Cycle Law) | **100% AIRTIGHT (Tier 2 — Major!)** | Upgrades `S4+` from constant drop $1-c_0$ to **extensive exponential decay** $O(7^{-cn})$ whenever $|B_{1-7^{-cn}}| \le \frac{1}{2}\lambda(0)$; passes all soundness gates identically. **CRITICAL OBSTRUCTION ON `Conjecture G11-Conj` BELOW!** |
| **Theorem G12(a)–(b)** (Universal Splitting & Greedy Packing–Shortening) | **100% AIRTIGHT as stated** *(1 minor support phrasing note)* | **CRITICAL FACTOR-OF-$L$ OVERSHOOT GAP IN BRANCH 2b** (Obstruction 2 below). |

---

## 2. Surgical Obstruction 1: Exact Adversarial Counterexample to `Conjecture G11-Conj` (Parity-Check Dropping)

### Minimal Counterexample & Exact Mathematical Mechanism
In `#51` (`G4-F1`), `Conjecture G11-Conj` ($C_{\text{eff}}(t) < 0.500$) held on **155/155** random & pure-kernel subspaces. **HOWEVER, `Conjecture G11-Conj` CANNOT hold deterministically from $(d_{\mathrm{edge}}(U), d(W), \operatorname{Var}_{\bar\xi\neq 0}(\lambda))$ alone unless $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ is ALREADY proved!**

**Exact Adversarial Construction (Parity-Check Dropping):**  
Suppose a near-Lovász linear independent set $V_n = W_0^\perp \le \mathbb{F}_7^n$ exists ($|V_n| = 7^{(1 - \kappa_c - o(1))n}$, codimension $r_0 = (\kappa_c + o(1))n$, dual distance $d(W_0) \ge \delta_0 n$). Instead of padding $V_n \times \mathbb{F}_7^m$ (which creates weight-1 edges), **drop $\varepsilon n$ random parity checks** from $W_0$ to form a codimension-$r = (\kappa_c - \varepsilon)n$ subspace $W \subset W_0$ and $U := W^\perp \supsetneq V_n$. Then:
1. **High dual distance:** $W \subset W_0 \implies d(W) \ge d(W_0) \ge \delta_0 n$ (dropping parity checks can only *increase* $d(W)$!).
2. **High edge distance:** Counting $\{0, \pm 1\}^n$ vectors of weight $\le \delta n$, a random choice of the $\varepsilon n$ dropped parity checks satisfies **$d_{\mathrm{edge}}(U) \ge \delta_{\mathrm{GV}}(\kappa) n \approx 0.15\,n$** with probability $1 - e^{-\Omega(n)}$!
3. **Exponentially tiny variance:** By Theorem G8(d), $\operatorname{Var}_{\bar\xi \neq 0}(\lambda) \le \alpha^{0.15\,n}\,7^{\varepsilon n} = e^{-\Omega(n)}$ (for $\varepsilon < 0.045$)!
4. **YET `Conjecture G11-Conj` FAILS CATASTROPHICALLY:** Consider the $\varepsilon n$-dimensional quotient subspace $L := W_0 / W \le \mathbb{F}_7^n / W$. Since $V_n = W_0^\perp$ is an independent set, averaging $\lambda(\bar\xi)$ over $L$ gives:
   $$\frac{1}{|L|}\sum_{\bar\xi \in L} \lambda(\bar\xi) \;=\; \lambda_{V_n}(0) \;=\; 1 \quad \Longrightarrow \quad \sum_{\bar\xi \in L \setminus \{0\}} \lambda(\bar\xi) \;=\; |L| - \lambda(0) \;=\; 7^{\varepsilon n} - 7^{\varepsilon n} \;=\; \mathbf{0}!!$$
   Since $\lambda(\bar\xi) \ge 0$, **EVERY SINGLE ONE of the $7^{\varepsilon n} - 1 = \lambda(0) - 1$ nonzero cosets in $L = W_0/W$ satisfies $\lambda(\bar\xi) = 0$ identically ($L \subseteq \mathcal{Z}(W) \cup \{0\}$)!**
   Hence:
   - $|\mathcal{Z}(W)| \ge \lambda(0) - 1 > \frac{1}{2}\lambda(0)$, blocking Theorem G11(a2)!
   - $\mathbb{E}_{\bar\xi \neq 0}[e^{-t\lambda(\bar\xi)}] \ge \frac{|\mathcal{Z}(W)|}{|U|} = 7^{(\varepsilon - (1-\kappa))n}$ (constant floor in $t$), **violating `Conjecture G11-Conj`** at $t = O(n)$ despite $d_{\mathrm{edge}} \ge 0.15\,n$, $d(W) \ge \delta_0 n$, and $\operatorname{Var} = e^{-\Omega(n)}$!

### Structural Insight (Pinpointing the Exact Remaining Gap to $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!)
Notice how tightly this fuses Theorem G8(c) and Theorem G11(a):
- Every near-Lovász linear code $V_n \subset U$ manifests inside $\mathbb{F}_7^n / W$ as a **$t$-dimensional zero-coset subspace $L = W_0/W \subseteq \mathcal{Z}(W) \cup \{0\}$** with $t = (\kappa_c - \kappa) n$ (so $|L| = 7^t = \lambda(0)$).
- Theorem G8(c) ALREADY forbids any zero-coset subspace of dimension $t > \frac{\kappa_c - \kappa}{1 - \kappa_c} n = \mathbf{1.6226}\,(\kappa_c - \kappa)n$!
- **Equivalence:** Ruling out an embedded subspace $L \subseteq \mathcal{Z}(W)\cup\{0\}$ of dimension $t = (\kappa_c - \kappa)n$ inside $\mathbb{F}_7^n/W$ IS equivalent to proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!

---

## 3. Surgical Obstruction 2: Factor-of-$L$ Overshoot Gap in Theorem G12(b) Branch 2b

### Exact Collapse Point
In Theorem G12(b) (`gen4_proposal.md` L116–121), suppose we pack support-disjoint weight-$\le L$ edges ($L \ge 2$) with threshold $t = (1 - \kappa/\kappa_c)n = \frac{\kappa_c - \kappa}{\kappa_c} n$.
- When Branch 2b fires ($s < t$, say $s = t - 1$), we shorten on $A = \bigcup_{j=1}^s \operatorname{supp}(T_j)$ of size $|A| \le s L \approx L \frac{\kappa_c - \kappa}{\kappa_c} n$.
- When $\Delta r = 0$ (e.g., high dual distance $d(W) > |A|$), the shortened subspace $U_B \le \mathbb{F}_7^{n - |A|}$ has codimension $r_B = r$ and:
  $$\lambda_{U_B}(0) \;=\; \frac{|U_B|}{\vartheta(C_7)^{|B|}} \;=\; \lambda_U(0) \cdot 7^{-\kappa_c |A|} \;=\; 7^{(\kappa_c - \kappa)n - \kappa_c |A|} \;\approx\; 7^{(1 - L)(\kappa_c - \kappa)n} \;<\; \mathbf{1} \qquad (\forall\, L \ge 2)!!$$
- **Consequence:** Whenever $s \in \left[\frac{\kappa_c - \kappa}{L \kappa_c} n,\; \frac{\kappa_c - \kappa}{\kappa_c} n\right)$ and $\Delta r = 0$, Branch 2a fails to beat $\vartheta^n$ AND Branch 2b overshoots $\kappa_B > \kappa_c$ ($\lambda_{U_B}(0) < 1$), rendering Theorem G11(a) completely vacuous on $U_B$ (since $7^{|A|}|U_B| = |U|$ is tautological)!
- *(Minor phrasing note on L116/L120: for weight-$\le L$ $\mathrm{Hex}_7$ triangles, $|A| \le s L$ requires "$L$ = total triangle support $|\operatorname{supp}(T_j)|$"; if $L$ is per-edge weight, $|\operatorname{supp}(T_j)| \le \lfloor 3L/2 \rfloor$ since every coordinate in $\operatorname{supp}(g_1)\cup\operatorname{supp}(g_2)$ appears in at least two of $g_1, g_2, g_1+g_2$.)*

### Concrete Phase D Patch / Mutation Targets
1. **Repair Theorem G12(b) Branch 2b — Eliminate or Shrink the Factor-$L$ Overshoot Gap:**
   - Why did shortening on ALL of $A$ lose $7^{\kappa_c |A|}$? Because we threw away the $s$ packed $C_7$ / $\mathrm{Hex}_7$ blocks inside $A$ instead of **retaining their $\vartheta$-compression**!
   - Specifically: in $A = \bigsqcup_{j=1}^s S_j$, $G_{\pi_A(U)}$ contains a spanning copy of $C_7^{\boxtimes s}$ (or $\mathrm{Hex}_7^{\boxtimes s}$), AND $U$ partitions into cosets of $U_B$ indexed by $\pi_A(U)$ — can we bound $\vartheta(G_U)$ by the **product over the $s$ disjoint blocks inside $A$ PLUS $U_B$** (using `Thm G10` / `Thm S7` on $A$ or **nested splitting** where we only pay $7^{\kappa_c |A| - \kappa_c s}$ = $7^{\kappa_c(|A| - s)}$ for edges or $7^{\kappa_c |A| - 0.6023 s}$ for $\mathrm{Hex}_7$ — shrinking the penalty for $L=2$ edges from $2\kappa_c s$ down to $\kappa_c s$ and for $L=3$ $\mathrm{Hex}_7$ triangles from $3\kappa_c s = 1.151 s$ down to $0.549 s$!)?
2. **Tighten `Conjecture G11-Conj` & Target the Real Linear Frontier (`G4-F2`, `G4-F3`, `Radial LP`):**
   - Explicitly add the **no-embedded-zero-coset-subspace** hypothesis (or reframe `G11-Conj` honestly as a **Conditional / Equivalence Theorem**: proving Maurer one-sided concentration on high-$(d_{\mathrm{edge}}, d(W))$ subspaces is *equivalent* to ruling out embedded $\varepsilon n$-dim zero-coset subspaces $W_0/W \subseteq \mathcal{Z}(W)\cup\{0\}$!).
   - Follow up on `#51` `G4-F2`'s **Radial LP breakthrough** (`pk(10,3)` `5/5 < 1.0`, `pk(11,3)` `< 1.0`!) and `#51` `G4-F3` (`(8, 3)` 3-color pure-kernel existence — can a simple MacWilliams / Theorem G8(a)+(b) counting cut close `(8, 3)` cleanly in Phase D without 35s brute CP-SAT?).
