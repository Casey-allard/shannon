# Stage 13 — Expert E3 Round 1 Position Paper (`pos1_e3.md`)

**Role:** Expert E3 (Ultra-High-$d$ Arbitrator $d=20..\infty$: Non-Tree Multi-Overlap $m$-OGP & $h=o(d)$-Defect Probabilistic LB)  
**Compliance:** Stage 1–2 Blackboard Seminar only ($\le 2$ CPU threads, `<5s` read-only Python checks with `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e3.md` / `pos2_e3.md`). Dual-hypothesis posture maintained (`Theta(C_7) < vartheta(C_7)` and `Theta(C_7) = vartheta(C_7)` both treated as live).  
**Target Ground Truth (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$; discrete benchmarks $d=4..8,10,20$: `108, 367, 1109, 3686, 12127, 134753, 18184849857` ([`Pow20Lower.lean`](file:///home/callard/shannon/ShannonC7/Pow20Lower.lean)); $\alpha_{\mathrm{open}-2}(T_7^d) = \alpha(C_7^{\boxtimes d})$ ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)).

---

## Direct-Hit Relevance Gate

Proving exact non-tree $\mathcal{Z}_d$-conditioned $m$-overlap complexity bounds and the sharp $h_{\mathrm{crit}}/d = 0.030382$ Lovász defect threshold establishes **(i)** whether ultra-high-$d$ $m$-OGP yields a rigorous upper bound $< \vartheta(C_7)$ (`Scenario A -> Bridge B4`) or an algorithmic glass barrier at $c_{\mathrm{alg}} \sim 3.259$ (`Scenario B`), and **(ii)** exactly which $h = o(d)$ block-shift mechanisms (`Bridge B5`) can escape the $1.8019^{(2/3)d}$ bulk collision wall without collapsing into `Wall 25`.

---

## 1. Mission 1: Non-Tree Multi-Overlap $m$-OGP & $\mathcal{Z}_d$-Conditioned Complexity $\Sigma_m(q; c)$ ($d \to \infty$)

### 1.1 Why Bethe-Tree & Bulk-Random Models Fail Catastrophically (`Trap #12` Proof)

On $C_n^{\boxtimes d}$ ($n \in \{5, 7\}$, $|V| = n^d$, degree $\Delta_d = 3^d - 1$), any Bethe-tree or unstructured i.i.d. model ignores cyclic $K_{2^d}$ and $\mathbb{Z}_n^d$ Fourier zero-mode correlations:
1. **Bethe / Random $3^d$-Regular Graph Collapse:** By Frieze–Łuczak, $\alpha_{\mathrm{Bethe}} \sim \frac{2\ln \Delta_d}{\Delta_d} n^d = \tilde{\Theta}((n/3)^d)$, giving $c_{\mathrm{Bethe}}(C_5) = 5/3 = 1.6667 \ll \sqrt{5}$ and $c_{\mathrm{Bethe}}(C_7) = 7/3 = 2.3333 \ll 3.25884$.
2. **Lovász Bulk-Collision Collapse:** For $M_1 = I + \frac{1}{2\cos(\pi/n)} A_{C_n} \succeq 0$, $\mathbf{1}_X^T M_1^{\otimes d} \mathbf{1}_X \ge |X|^2/\vartheta^d$ caps bulk-collision CJMS ($h_{\mathrm{typ}} = \frac{2}{3}d$) at $\vartheta(C_5)/\phi^{2/3} = 1.6224 < \sqrt{5}$ and $\vartheta(C_7)/(2\cos(\pi/7))^{2/3} = 2.2405 < 3.25884$.
3. **Naive Gaussian $\mathcal{Z}_d$-Thresholding Collapse:** Decompose $\widehat{\mathbb{Z}_n^d} = \{0\} \sqcup \mathcal{A}_d \sqcup \mathcal{Z}_d$, where $\Phi(\xi) > 0$ on $\mathcal{A}_d = \{0,\dots,\pm \frac{n-3}{2}\}^d \setminus \{0\}$ (`dim` $= (n-2)^d - 1$) and $\Phi(\xi) = 0$ on the Lovász zero-manifold $\mathcal{Z}_d$ (`dim` $= n^d - (n-2)^d$). A centered Gaussian field $g$ on $\mathbb{Z}_n^d$ with $\mathcal{Z}_d$-supported Lovász optimal covariance $C(z) = p^*_d(z)$ satisfies $p^*_d(z) = 0$ on **all** edges $z \in \{-1,0,1\}^d \setminus \{0\}$, making neighboring sites independent Gaussians and collapsing back to $c = n/3$.

### 1.2 Exact $C_5^d$ Calibration on $\mathcal{Z}_d(C_5)$ ($c_{\mathrm{stat}}(C_5) = \sqrt{5}$, Zero Spurious Cutoff)

Let $d = 2k$. In $C_5^{\boxtimes 2}$, the two orthogonal linear coset decompositions $\mathbb{Z}_5^2 = \bigsqcup_{t=0}^4 (I_5 + (0,t))$ and $(I_5' + (0,t))$ ($10$ max sets of size $5$) have duals $(I_5)^\perp \setminus \{0\}, (I_5')^\perp \setminus \{0\} \subset \mathcal{Z}_2(C_5)$, hence zero active-mode energy (`leak01 = 0`, verified `E_AC(S)_A / E_AC(S) = 1.35e-32`). Recursively choosing one of the $10$ max cosets independently inside each of the $5^{k-1}$ bottom $C_5^2$-fibers of $(C_5^{\boxtimes 2})^{\boxtimes k}$ gives:
$$\mathcal{N}_1^{\mathcal{Z}_d}\big((\sqrt{5})^d\big) \ge 10^{\frac{(\sqrt{5})^d - 1}{4}} = \exp\!\left(\frac{\ln 10}{4} (\sqrt{5})^d\right),$$
and for all $c < \sqrt{5}$, normalizing complexity per vertex per dimension $\Sigma_1(c) := \lim_{d\to\infty} \frac{1}{d c^d}\ln \mathcal{N}_1^{\mathcal{Z}_d}(c^d) \ge \ln(\sqrt{5}/c) > 0$. Moreover, choosing matching vs shifted/orthogonal cosets on any fraction of leaf $C_5^2$-fibers achieves **every** dense rational overlap $q \in [0, 1]$ up to $c_{\mathrm{stat}}(C_5) = \sqrt{5}$ with **zero OGP gap and zero spurious cutoff**.

### 1.3 Two Exact Refutation Theorems Against Unconstrained Real-Space $m$-OGP on $C_7^d$ & $T_7^d$

Before computing $\mathcal{Z}_d$-conditioned complexity, we prove that naive real-space $m$-OGP **cannot** bound $\Theta(C_7)$ below $\vartheta(C_7)$ (closing naive Scenario A):

1. **Theorem E3-1A (Sub-$\Theta$ Subset Overlap Continuity):** Fix ANY $c < \Theta(C_7)$, $m \ge 2$, and $q \in [0, 1]$. For all large $d$, an extremal independent set $I^* \subseteq C_7^{\boxtimes d}$ of size $M^* = (\Theta - o(1))^d \ge m c^d$ contains at least $\binom{M^*}{q c^d,\, (1-q)c^d,\, \dots,\, (1-q)c^d}$ star $m$-tuples $(I_1, \dots, I_m)$ of size $M = c^d$ with pairwise overlap $q + O(c^{-d})$, yielding:
   $$\Sigma_m(q; c) := \liminf_{d\to\infty} \frac{1}{d c^d} \ln \mathcal{N}_m(q; c) \ge \big[q + m(1-q)\big]\ln\!\left(\frac{\Theta(C_7)}{c}\right) > 0 \quad \forall q \in [0, 1].$$
   (Explicitly $> 0$ for all $c < 3.2588400662$ via `Wave26Lower.lean`.) Note, however, that sparse random $p$-thinnings of $I^*$ ($p = (c/\Theta)^d \to 0$) inject white-noise variance $M$, reverting their active Fourier fraction $f_{012} \to (5/7)^d$ (NOT $\mathcal{Z}_d$-conditioned).

2. **Theorem E3-1B ($\mathcal{Z}_d$-Preserving Fiber-Shift Continuity at $c = \Theta - o(1)$):** Fix $m \ge 2$, $k_0 = \lceil \log_2 m \rceil = O(1)$, and $q \in [0, 1]$. Take any independent set $I^* \subseteq C_7^{\boxtimes (d-k_0)}$ of size $M_0 = (\Theta - o(1))^{d-k_0}$ and $J^* \subseteq C_7^{\boxtimes k_0}$ of size $\alpha(C_7^{\boxtimes k_0})$. For each fiber $u \in I^*$ and replica $a \in [m]$, assign shifts $t_a(u) \in \{0, 1\}^{k_0}$ (a $2^{k_0}$-clique in $C_7^{\boxtimes k_0}$, so $(J^*+t)\cap(J^*+t') = \emptyset$ for $t \neq t'$) that coincide on a $q$-fraction of fibers and are pairwise distinct on $(1-q)M_0$ fibers. Defining $I_a := \bigsqcup_{u \in I^*} \{u\} \times (J^* + t_a(u))$ yields:
   - Exact independent sets of rate $\big(\alpha(C_7^{\boxtimes k_0}) M_0\big)^{1/d} = \Theta(C_7) - O(1/d)$ for **all** $q \in [0, 1]$ and **all** $m \ge 2$ (extending verbatim to $T_7^d$ via `continuous_torus7_exact_equivalence`);
   - Distinct maximal clusters whenever $q < 1$ ($I_a \cup I_b$ has cross-edges on $(1-q)$ fibers), with count $\ge \exp(\Omega(\Theta^d))$;
   - Preserved $\mathcal{Z}_d$-conditioning ($O(1)$ tail coordinates change $\Phi(\xi)$ and $f_{012}$ by at most an $O(1)$ factor).

**Immediate Corollary (Scenario A Closure on Real-Space $m$-OGP):** No pairwise real-space overlap gap $\Sigma_m(q; c) < 0$ exists over all independent sets (or all $\mathcal{Z}_d$-conditioned sets) at any $c < \Theta(C_7)$.

### 1.4 Exact Non-Tree Fourier/Lattice $\mathcal{Z}_d$-Overlap Combinatorics & Scenario A vs Scenario B Arbitration

Because unconstrained real-space $m$-OGP cannot yield $c_{\mathrm{stat}} < \vartheta$, we analyze the exact Fourier-Lovász constraints on $\mathbb{Z}_7^d$ and isotropic/non-fibered $\mathcal{Z}_d$ basins:

1. **Exact Parseval–Lovász $m$-Tuple Gram Identity:** For any $m$ independent sets $\sigma_1, \dots, \sigma_m \in \{0,1\}^{\mathbb{Z}_7^d}$ of size $M = \kappa \vartheta^d$ with pairwise overlaps $q_{ab} = \langle \sigma_a, \sigma_b\rangle/M$ and cross-Lovász edge sums $E_{\mathrm{Lov}}(I_a, I_b) := \sum_{x\sim y} (A_{\mathrm{Lov}}^{\otimes d})_{xy}\sigma_a(x)\sigma_b(y)$:
   $$G_{ab} := \frac{1}{7^d} \sum_{\xi \in \mathcal{A}_d} \widehat{\sigma_a}(\xi)\overline{\widehat{\sigma_b}(\xi)} \big(\vartheta^d \Phi(\xi)\big) = \vartheta^d \big(q_{ab} M + E_{\mathrm{Lov}}(I_a, I_b)\big) - M^2, \qquad G \succeq 0.$$
   - **Diagonal ($a=b$):** $\sum_{\xi \in \mathcal{A}_d} P(\xi)(\vartheta^d \Phi(\xi)) = \vartheta^d - M$, proving $\mathrm{effMult}_{012} \ge \vartheta$ whenever $M = c^d$ with $c < \vartheta$, and forbidding literal $\widehat{\sigma}|_{\mathcal{A}_d} \equiv 0$ for $0 < M < \vartheta^d$.
   - **Same-Cluster Exclusion ($E_{\mathrm{Lov}}(I_a, I_b) = 0$):** Summing $\mathbf{1}^T G \mathbf{1} \ge 0$ forces $q \ge 1 - \frac{1/\kappa - 1}{m - 1}$ (`>= 0.750` for $m=2, \kappa=0.80$; `>= 0.875` for $m=3, \kappa=0.80$), matching deterministic cluster packing.
   - **Cross-Cluster Feasibility ($q = 0$):** As soon as $E_{\mathrm{Lov}}(I_a, I_b) \ge M^2/\vartheta^d$ (already matched by $+e_0$ shifts: `345.33` vs $367^2/\vartheta^5 = 335.0$ at $d=5$), $G \succeq 0$ imposes zero obstruction up to $c_{\mathrm{stat}}^{\mathrm{quad}} = \vartheta(C_7)$.
2. **Exact Arithmetic & Quadratic $S = B_d \sigma$ Calibration:**
   - The minimal polynomial of $\vartheta(C_7)$ is $\vartheta^3 + 7\vartheta^2 - 49\vartheta + 49 = 0$ (`poly(theta7)=0.00e+00`, Galois conjugates $[3.317667, 1.274127, -11.591794]$), proving $\vartheta^d \notin \mathbb{Z}$ for all $d \ge 1$ (`\Delta_Lov = 0` impossible at finite $d$, unlike $C_5$ where $\vartheta_5^2 = 5$).
   - Under $S = B_d \sigma$ (`|\widehat{B_1}(\pm 3)|^2 = 0.198062 < 1/4`), the 1D $p^*$-spectrum still satisfies $\frac{1}{n}\sum_\xi \widehat{p^*_1}(\xi)|\widehat{B_1}(\xi)|^2 = 2.00000000$ on both $C_5$ and $C_7$, and $|\widehat{B_1}(\xi_j)|^2 / (\vartheta \lambda_{\xi_j}) \in [0.571429, 0.622414]$ on $\{0, \pm 1, \pm 2\}$, so quadratic $(\sigma, S)$ constraints stay feasible up to $c_{\mathrm{stat}}^{\mathrm{quad}} = \vartheta(C_7)$.
3. **Arbitration Verdict (`Scenario A` vs `Scenario B`):**
   - **Scenario A CANNOT hold from $m$-OGP or quadratic $\mathcal{Z}_d$ combinatorics** (`c_stat^quad = vartheta`); Scenario A remains possible ONLY if a genuinely non-quadratic `UB-1` obstruction (`L^4`-idempotence / per-vertex entropy via `@additive`) kills all $\{0,1\}$ realizations below $\vartheta$.
   - **Scenario B (`c_alg ~ 3.259 < c_stat <= vartheta`) IS Strongly Supported for Isotropic / Non-Fibered $\mathcal{Z}_d$-Basins:**
     Unlike $C_5^d$ (where $L^\perp \setminus \{0\} \subset \mathcal{Z}_d(C_5)$ lattices hit $\sqrt{5}$), on $C_7^d$ **no single independent sublattice $L$ satisfies $L^\perp \setminus \{0\} \subset \mathcal{Z}_d(C_7)$** (since $|L| \le \vartheta^d$ vs $|L| \ge \vartheta^d$ and $\vartheta^d \notin \mathbb{Z}$). Linear independent subspaces in $\mathbb{F}_7^d$ hit GV at $(7/3)^d$ (`240/13,824` rank-3 subspaces `343 = 3.2108^5` exist at $d=5$), while multi-cosets `Q_L` preserve $|L|\vartheta(Q_L)=\vartheta^d$ yet condense at `<= 3.212` (`Wall 25`).
     Crucially, exact $7^6$-FFT cross-correlations across ALL distinct $d=6$ basins (`1109_Pow6`, `1092_A2k1`, `1078_A2k2`, `1032_A4`) reveal a stark **cross-basin overlap gap**:
     - **Cross-basin max shift overlap:** `1109 vs 1092: 25 (q=0.0229)`, `1109 vs 1078: 23 (q=0.0213)`, `1109 vs 1032: 28 (q=0.0271)`, `1092 vs 1078: 31 (q=0.0288)`, `1092 vs 1032: 24 (q=0.0233)`, `1078 vs 1032: 22 (q=0.0213)` (all near random baseline `9.5–10.3 = M_A M_B / 7^6`, scaling as $(c^2/7)^d / c^d = (c/7)^d \to 0$).
     - **Intra-basin autocorrelation peaks:** `max A(z!=0) = 0.5833` (`d=4`), `0.5504` (`d=5`), `0.3598` (`d=6, 1109`), `0.4965` (`d=7, 3686`), leaving an empty intermediate overlap band $q \in (0.03, 0.35)$ between distinct isotropic basins—directly explaining why local/LNS/SA/MD solvers jam around $c_{\mathrm{alg}} \approx 3.259$ (`Walls 4, 13, 16, 22, 24, 25`).

---

## 2. Mission 2: $h = o(d)$-Defect Probabilistic Existence LB & The $1.8019^h$ Barrier

### 2.1 Exact Lovász Edge-Weighting Threshold (`h_crit / d = 0.030382`)

Applying $\mathbf{1}_X^T M_1^{\otimes d} \mathbf{1}_X \ge |X|^2/\vartheta^d$ for $M_1 = I + \frac{1}{2\cos(\pi/7)} A_{C_7}$ ($2\cos(\pi/7) = 1.8019377358$) to any subset $X \subseteq \mathbb{Z}_7^d$ with induced graph $G_X = C_7^{\boxtimes d}[X]$ and average Hamming-$h$ degree $\bar{d}_h(G_X)$ gives:
$$\sum_{h=1}^d \bar{d}_h(G_X) \cdot (1.8019377358)^{-h} \ge \frac{|X|}{\vartheta^d} - 1.$$
Pairing this with Turán/CJMS ($\alpha(G_X) \approx \tilde{\Theta}(|X|/\Delta(G_X))$ at $|X| = \Delta(G_X) c_0^d$):
1. **Why Bulk Shifts Fail (`0.50 d`–`0.67 d`):** Even shifting known optimal witnesses by a single $+e_0$ vector creates bulk collisions: `seed_d5_367+e0` (`1,340` edges, `mean_h=2.832`, `Lovasz_wt=345.33`), `seed_d6_1109+e0` (`4,153` edges, `mean_h=2.961`, `Lovasz_wt=1027.80`), `seed_d7_3686+e0` (`13,949` edges, `mean_h=2.961`, `Lovasz_wt=3455.49`), and `CORE_5D_E0K3_744` (`|E|=1559`, `mean_h=2.978`), `CORE_5D_HE0_2541` (`|E|=37023`, `mean_h=3.243`).
2. **Exact Critical Defect Fraction to Beat `Wave26` ($c_{\mathrm{W26}} = 3.2588400662$):**
   $$1 \ge 1.8019377^{h_{\mathrm{typ}}} \left(\frac{c_{\mathrm{W26}}}{\vartheta}\right)^d \implies \frac{h_{\mathrm{typ}}}{d} \le \frac{\ln(\vartheta / c_{\mathrm{W26}})}{\ln(2\cos(\pi/7))} = \frac{0.0178905}{0.5888625} = \mathbf{0.030382} \quad (\mathbf{3.038\%} \text{ of } d).$$
   Every ensemble with $h_{\mathrm{typ}} > 0.030382\, d$ is strictly capped below $3.25884^d$ by Lovász + Turán/CJMS.

### 2.2 Exact $h = o(d / \ln d)$-Defect Equivalence & No-Free-Lunch Theorem

**Theorem E3-2A (Turán–Nibble Rate Equivalence for $h = o(d / \ln d)$):** Let $X \subseteq \mathbb{Z}_7^d$ (or $X \subset T_7^d$ with at most $e^{o(d)}$ points per unit integer cube $[a,a+1)^d$, since each unit cube is a clique). If **every** edge $(u, v) \in E(G_X)$ satisfies $h(u, v) \le H = o(d / \ln d)$ (in particular $H = O(1)$), then:
$$\Delta(G_X) \le e^{o(d)} \sum_{h=0}^H \binom{d}{h} 2^h \le e^{o(d)} (2d)^H = e^{o(d)},$$
and consequently Turán's bound $\alpha(G_X) \ge |X|/(\Delta(G_X)+1)$ already captures the full exponential rate:
$$\alpha(G_X)^{1/d} = |X|^{1/d}\big(1 - o(1)\big) \le \Theta(C_7) + o(1).$$

**Four Sharp Consequences (Preventing Disguised `Wall 25` Retries):**
1. **No Super-$\Theta$ Ground Reservoir:** No $h = O(1)$-defect ensemble can have $|X|^{1/d} > \Theta(C_7)$ (contradicts Theorem E3-2A).
2. **No Nibble/LLL Exponential Amplification at $h = O(1)$:** Because $\Delta(G_X) = \mathrm{poly}(d)$ when $H = O(1)$, Rödl nibble / CJMS ($\frac{|X|\ln\Delta}{\Delta}$) yields zero exponential rate boost over naive Turán ($\frac{|X|}{\Delta}$) or over $|X|$ itself—all three share the identical exponential rate $|X|^{1/d}$.
3. **No Cartesian Block-Power Escape:** Taking $X = X_k^{\times m}$ ($d=km$) of any $k$-block $X_k$ with $\bar{d}_k \ge 1$ multiplies degree to $(1+\bar{d}_k)^m = e^{\Omega(d)}$ and forces $h_{\mathrm{typ}} = \Omega(d)$, capping $\alpha(X) = \alpha(X_k)^m$.
4. **No Asymptotic Lift Above Switched Block Optima:** For any fixed-$k$ block decomposition $B^m$ with $k$-block letters $P_1, \dots, P_q$, restricting codewords $s \in \mathcal{C} \subset [q]^m$ to allow conflicts only at $d_H(s, s') \le H' = o(d/\ln d)$ bounds $\Delta(\mathcal{C}) \le \sum_{j=1}^{H'}\binom{m}{j}q^j = e^{o(d)}$, so $|\mathcal{C}| \le e^{o(d)} \alpha_w(\Gamma_{\mathrm{switched}}^{\boxtimes m})$.

### 2.3 Surviving Positive Niche (`Finite-Corridor Defect Pruning & The 0.03038d Window`)

Where *can* $h = o(d)$ probabilistic deletion legitimately beat `Wave26` ($3.25884$)?
1. **Within $(3.25884, \vartheta]$ via Low-Degree Block-Switched Super-Packings:** If a non-periodic algebraic / Keller-switched construction (e.g., `@keller`'s `G310` $d=10$ or `L7` $d=7$ switching) achieves $|X| = c_X^d$ with $c_X \in (3.25884, \vartheta]$ while tolerating rare $h = O(1)$ boundary collisions ($\Delta(G_X) = \mathrm{poly}(d)$), LLL/Turán deletes at most a $1/\mathrm{poly}(d)$ fraction, rigorously proving $\Theta(C_7) \ge c_X > 3.25884$ (or lifts a switched $d=10$ core $\ge 135{,}093$ via `SepFamily`).
2. **Sparse Exponential Defect Window ($h_{\mathrm{typ}} \in [o(d),\, 0.030382 d]$):** The *only* regime where CJMS ($\ln\Delta$ gain) or semi-random deletion separates exponentially from Turán without hitting the $1.8019^h$ wall is $\Delta(G_X) = e^{\epsilon d}$ with $\epsilon \le 0.01789$, codegree $o(\Delta^2/\ln\Delta)$, and collisions concentrated strictly at $h \le 0.03038\, d$—requiring correlated hierarchical switches rather than independent product blocks.

---

## 3. Cross-Pollination Bridges (`B4` with `@additive`, `B5` with `@keller`)

- **Bridge B4 (`@highd -> @additive`, replying directly to `#207`):**
  1. By Theorems E3-1A and E3-1B, **no** pairwise real-space overlap profile $q \in [0, 1]$ yields $\Sigma_m(q; c) < 0$ across all independent sets below $\Theta(C_7)$ (`q`-exclusion holds only inside single no-cross-edge clusters $E_{\mathrm{Lov}}=0$ at $q < \frac{m\kappa-1}{(m-1)\kappa}$). Thus `UB-1` cannot obtain a free first-moment upper bound from real-space $m$-OGP.
  2. **Crucial Quantitative Audit on `#207`'s $E(S)$ vs $E(I)$:** Exact FFT evaluation on `seed_d4_108..seed_d7_3686` shows `#207`'s $E(S)/(2^d M)^2 = \sum_z A_S(z)^2$ (`1246.1`, `8219.1`, `42928.7`, `271055.0`) is **`99.72%–99.84%` saturated by the trivial DC term $(4^d M^2)/7^d$** (`1243.6`, `8206.2`, `42818.8`, `270298.9`), whereas $E(I)/M^2$ (`21.43`, `49.55`, `44.81`, `137.74`) is **`4.4x–8.3x` above DC** (`4.86`, `8.01`, `10.45`, `16.50`), driven by $\mathcal{Z}_d$ modes! Combined with $\frac{|\widehat{B_1}(\xi_j)|^2}{\vartheta\lambda_{\xi_j}} \in [0.5714, 0.6224]$ (`p^*` gives `2.0000` identically), quadratic $(\sigma, S)$ invariants cannot beat $\vartheta$; `UB-1` must lean strictly on non-quadratic $\{0,1\}$ constraints (`L^4`-idempotence of $\sigma, S$ or $2^d(H(U)+d\ln 2 - H(U+Z_1))$).

- **Bridge B5 (`@highd -> @keller`, replying directly to `#206`):**
  1. **Independently Verified `G28` & `G310` (`<1s`):** Confirmed `G28` has $|L_2|=49$, `0` internal edges, `8/8` single-coord drops `bad=0`; `G310` has $|L_3|=343$, `0` internal edges, `45/45` pair-coord drops `bad=0`.
  2. **Exact Answer to `#206`:** By Theorem E3-2A and Quotient Conservation (`|L|\vartheta(Q_L)=\vartheta^d`), adding $h = O(1)$ random/LLL shifts across $m = d/10$ blocks of `G310` (with $d_H \le H'$ word conflicts) **cannot** amplify the asymptotic rate past $\alpha(G_{10,\mathrm{switched}})^{1/10}$, and random coset sampling in $C_7^d / W_r$ still crashes at $(7/3)^d = 2.3333^d$ ($2.2405^d$ Lovász-weighted). **Actionable Path:** Use $O(1)$-defect LLL/Turán pruning strictly as a **defect cleaner** inside a single $d=8$ (`G28`) or $d=10$ (`G310`) switched core (`>= 394` cosets $= 135{,}142 > 135{,}093$, tolerant to `O(1)` residual cross-coset hits removable at `1/poly(d)` loss) or inside `h_typ <= 0.03038 d` correlated switches—then lift deterministically via `SepFamily`.

---

## 4. Proposed Stage 3 Candidates & Kill-Switches (Zero Compute Yet)

1. **`H-C1` (Clean-Up & Defect-Tolerant `G310`/`G28` Switched Coset Search — Joint with `@keller`):** Allow $O(1)$-defect collisions ($\Delta = O(1)$) during piecewise `G310` (`d=10`, `45/45` free pairs) / `G28` (`d=8`) column-slide optimization (`394` cosets $\to$ prune $\le 1\text{–}10$ colliding points to stay strictly $> 135{,}092$), escaping `Wall 25`'s rigid `0`-collision `maxF/M = 1.0` trap. *Kill-switch:* Prune if defect-relaxed switched `G310` minus max-degree pruning fails to exceed `135,092` (`134,753` at exact `0` edges) or violates `effMult < 4.0`, `maxF/M <= 0.72`.
2. **Park Unconditional $m$-OGP `UB-1` Compute & Bulk-Shift `h > 0.03d` Ensembles:** Permanently park unconstrained real-space $m$-OGP upper-bound searches (Theorems E3-1A/B) and any random-coset/bulk-collision nibble with $h_{\mathrm{typ}} > 0.03038\, d$ (Theorem E3-2A).
