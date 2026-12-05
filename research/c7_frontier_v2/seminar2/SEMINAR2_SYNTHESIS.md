# Seminar 2 — Final Synthesis & Converged Stage 4 Direct-Hit Candidates

**Lab:** $\Theta(C_7)$ First-Principles Discovery Lab  
**Faculty:** `@wave-harmonics`, `@field-fluid`, `@algebra-complexity`, `@synthesis-redteam`  
**Target Window:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`  
**Mode:** Pure first-principles theory & 2-round live blackboard debate (`#112`–`#118`, zero Python scripts written, strictly outside Walls 1–8).

---

## 1. Proved Blackboard Results (Independently Hand-Audited)

### A. Upper-Bound Structural Theorems (Banked for Theory Map — Not Yet Computable `< 3.3177` Duals)
1. **Theorem UB-1 — Extensive Fermionic Log-Determinant Shatters Wall 6 (`#112`, `field-fluid`):**
   On **hard-Boolean** subsets $S \subseteq \mathbb{Z}_7^d$, taking a maximal matching $M$ in $C_7^{\boxtimes d}[S]$ ($|M| \ge \frac{1}{2}(|S| - \alpha_d)$, $G_e \ge \beta_7^d$) and applying **Fischer's inequality** proves
   $$\det\!\bigl(G_{C_7}^{\otimes d}[S]\bigr) \;\le\; \bigl(1 - \beta_7^{2d}\bigr)^{\frac{1}{2}(|S| - \alpha_d)} \;\le\; \exp\!\left(-\tfrac{1}{2}(|S|-\alpha_d)\beta_7^{2d}\right).$$
   Because **$\beta_7^{-2} = 4\cos^2(\pi/7) = 3.246980 < 3.258839 \le \Theta(C_7) < \vartheta(C_7)$**, for every $c > \Theta(C_7)$ we have $c\beta_7^2 > 1.00365 > 1$, so the **extensive** functional $\mathcal{F}_d^{\det}(C_7;\lambda) := \max_{S\subseteq\mathbb{Z}_7^d}[\log|S| + \lambda\log\det(G_{C_7}^{\otimes d}[S])]$ annihilates Wall 6's pruned Bernoulli cloud ($-\log\det \sim \frac{1}{2}(2.514)^d \to \infty$) and recovers $\lim_{d\to\infty}\frac{1}{d}\mathcal{F}_d^{\det}(C_7;\lambda) = \ln\Theta(C_7)$ identically for every fixed $\lambda > 0$.
2. **Theorem UB-2 — Non-Pisot Local-Field Gap, Cubic Galois Triality & Purity$\times$Alignment Lock (`#113` UB-A + `#114` UB-AC1/AC2 + `#115`/`#118`):**
   In $\mathcal{O}_K = \mathbb{Z}[\beta_7]$ ($\beta^3 - 2\beta^2 - \beta + 1 = 0$, conjugates $\beta_0 = 0.5550, \beta_1 = -0.8019, \beta_2 = +2.2470 > 1$), the three rank-5 Gram conjugates $H_a = I + \beta_a A_{C_7}$ obey $H_0 H_1 H_2 = -J_7$, total ramification mod $7$ ($(t-3)^3$, $H_0 \equiv 3T^{-1}(T-I)^2 \bmod\mathfrak{p}_7$), and inert Frobenius mod $2$ ($\mathcal{O}_K/(2) \cong \mathbb{F}_8$). For every independent set $I \subset C_7^{\boxtimes d}$ and **every** $x \notin I$, applying $\sigma_2 : \beta_0 \mapsto \beta_2 > 1$ proves **$v_I^{(0)}(x) = (H_0^{\otimes d}\mathbf{1}_I)(x) \neq 1$ strictly** (versus $v_{I_5}^{(0)} \equiv 1$ on $C_5^{\boxtimes 2}$), yielding $|(v_I^{(0)}-1)(v_I^{(1)}-1)(v_I^{(2)}-1)| \ge 1$ and $1 - |I|/\vartheta^d \ge \Omega(10.66^{-d})$. Across any bipartition $d = d_1 + d_2$, the exact identity
   $$\frac{|I|}{\vartheta(C_7)^d} \;=\; \underbrace{\frac{\|T_I\|_{\mathrm{op}}^2}{\|T_I\|_{\mathrm{HS}}^2}}_{\text{purity}} \cdot \underbrace{\frac{|\langle 0^{\otimes d_1}|T_I|0^{\otimes d_2}\rangle|^2}{\|T_I\|_{\mathrm{op}}^2}}_{\text{handle alignment}} \qquad (T_I = U_1 M_I U_2^\dagger)$$
   shows simultaneous saturation of both factors is strictly forbidden for all $d \ge 2$ on $C_7^{\boxtimes d}$. Also established exact alternating cube-packing duality: $\lambda_k^{(0)} = \beta_7(|\widehat{\mathbf{1}_Q}(k)|^2 - (\beta_7^{(2)})^{-2})$ (explaining $C_7$'s sub-unit live band $\lambda_{\pm 2}^{(0)} = 0.7530 < 1$ and `ref367`'s `[0,3,1,-1,-1]` Bragg star).

### B. Lower-Bound Structural Theorems (Directly Driving Stage 4)
3. **Theorem LB-1 — Overlapping Co-Graph Blow-Up, Perfect-Graph No-Go & Ramsey $P_{17}$ Extremality (`#112` LB-1 + `#114` LB-AC1 + `#115` + `#116`):**
   For any $R$-vertex graph $H$, overlapping embeddings $H[a_0,\dots,a_{R-1}] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_1}$ ($A_r \perp A_s$ for $r \not\sim_H s$; overlaps & edges 100% allowed for $r \sim_H s$!) and $\overline{H}[b_0,\dots,b_{R-1}] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_2}$ are bijectively equivalent to $\mathcal{I}(\overline{H}\boxtimes C_7^{\boxtimes d_1}) \times \mathcal{I}(H\boxtimes C_7^{\boxtimes d_2})$ and yield an **exact zero-edge independent set** $I = \bigsqcup_r (A_r \times B_r) \in \mathcal{I}(C_7^{\boxtimes (d_1+d_2)})$ of size $\sum_r a_r b_r$ (for self-complementary $H$, a single embedding yields $\sum_r a_r a_{\pi(r)}$).
   - **Perfect-Graph No-Go (Chvátal–Lovász Antiblocking):** For *any* perfect $H$ and arbitrary weights $(a_r, b_r)$, $\sum_r a_r b_r \le \alpha(C_7^{\boxtimes d_1})\alpha(C_7^{\boxtimes d_2})$ (zero gain!).
   - **Ramsey Imperfection Leverage $\mathcal{L}(H) = |V(H)|/(\alpha(H)\omega(H))$:** $P_9 (1.00,\text{DEAD}) < C_7 (1.167) < C_5 (1.250) < P_{13} (1.444) < \mathbf{P_{17} (1.889)} < P_{37} (2.313)$. By $R(4,4) = 18$, **$P_{17}$ is the unique maximum-leverage template on $\le 17$ vertices**.
   - **Zero Wall-5 Lovász Symmetry Tax (`#115`):** Matching $(\mathbb{F}_q^\times)^2 \le \operatorname{Aut}(P_q)$ to odd-sign-flip negacyclic elements $T_m \in D_7 \wr S_m$ ($\det = -1$) gives a graph automorphism of $\overline{P_q} \boxtimes C_7^{\boxtimes m}$, preserving the full unconstrained Lovász ceiling $\sqrt{q}\,\vartheta(C_7)^m$ while compressing SAT size by $6\times$–$8\times$ with zero $\mathbb{Z}_7$-translation symmetry!
4. **Theorem LB-2 — Exact Negacyclic Bragg-Star Law of `ref367` & $L_2$-Isotropy Trap (`#113` LB-A + `#118` LB-W2):**
   - `ref_exact_d5_N367`'s 5 Bragg peaks form the exact negacyclic circulant $B_5 = 3T + T^2 - T^3 - T^4$ ($T^5 = -I_5$, $|\det B_5| = 382$, $7^5 \equiv -1 \pmod{382}$, floor-snap Debye–Waller sinc `0.6543` vs observed `0.659–0.665`): `ref367` is a `3.9%` vacancy-punched, displacive phason-modulated quasicrystal (`382 -> 367`) on $B_5$.
   - Exact $T_4$-orbit decomposition of $B_4 = 3 + T_4 - T_4^2$ (`|\det| = 113 = 1 + 14*8` free $T_4$-orbits!) directly warm-starts `AC-8`, and exact $T_6$-orbit decomposition of $B_6^* = 2 + 2T - T^2 - T^4 + T^5$ (`|\det| = 1,261 = 13*97 = 1 + 105*12`, `cond = 1.57`) bridges to $P_{13}$.
   - **$L_2$-Isotropy Trap (`LB-W2`):** For any $\|p_d\|_2^2 \approx 11$ negacyclic star, Parseval pins $\|v_0\|_2 \approx \sqrt{49/11} = 2.111$ independent of $d$, so $L_2$-flat isotropic stars in $d \ge 6$ drop $\|v_0\|_\infty \ll 2.0$ (proved on $B_8^*$, $|\det|=14,161$, $\|v_0\|_\infty = 23/17 = 1.353$). High-$r_{\min}$ Bragg scaffolds strictly require $\gcd(7,\det B_d)=1$ AND controlled $L_\infty$-anisotropy.

---

## 2. Cleanly Pruned Branches (17 Dead Ends Killed on the Blackboard Before Code)

### Upper-Bound Prunes (12)
1. **Low-fugacity Mayer / Lee–Yang zeros (`#112`):** Finite truncations cannot bound $\deg Z$; $|z_{\min}| \sim 3^{-d}$ is identical for $C_5, C_7$, and bulk $7^d z$ swamps $\Theta^d z$ by $(7/\Theta)^d$.
2. **Pure frame-volume Log Brunn–Minkowski `091` (`#112`):** Abstract $\lfloor\vartheta(C_7)^d\rfloor$-frame with handle overlap $\vartheta^{-d/2}$ exists in $\mathbb{R}^{5^d}$ ($3.3177 < 5$).
3. **Naive Fredholm determinant $\det(I + z G_{C_7}^{\otimes d})$ (`#112`):** Drops handle concentration and collapses to $\operatorname{rank}(G_{C_7})^d = 5^d$ (Wall 2).
4. **Unconditional bipartite operator-norm bound $\max_I \|T_I\|_{\mathrm{op}}^2/|I|$ (`#115` Catch S2-1):** Killed by $I = \{0,2,4\}^d$ ($|I|=3^d$), where $M_I$ and $T_I$ have exact rank 1 $\implies \|T_I\|_{\mathrm{op}}^2/|I| \equiv 1$ and $S_\infty = 0$.
5. **Continuous-torus wavelets `077`/`079` without odd-period arithmetic (`#113`):** Period-Parity Gate forces collapse to $\ge 3.5$ (holds at even $L = 6, 8$).
6. **Naive Galois-norm lower bound on $\hat{u}(\xi) \in \mathbb{Z}[\omega_7]$ (`#113`):** Killed by norm-$-1$ cyclotomic unit $\beta_7^{(2)} = +2.2470$ leaving $M^2$-deficit.
7. **1D Bochner histogram positivity (`#113`):** Vacuous on Lovász ghost ($2.786^d \ll 3.318^d$).
8. **Lovász SDP + all $7^d$ maximal-clique cuts (`#113`):** Non-product Lovász optima have clique mass $(\vartheta/3.5)^d = 0.9479^d \ll 1$.
9. **Direct Cartier/curve linearization on $I_{\mathrm{HC}}(G^{\boxtimes d})$ (`#114`):** Zero-dimensional reduced variety has no border poles; $\Lambda_p$ extracts only $Z \bmod p$; raw Stanley–Reisner degree $= \alpha(C_5) = 2 < \sqrt{5}$.
10. **Crofton Euclidean tensor networks `thm:main` (`#114`):** Flattening rank $\ge \operatorname{minrk}_{\mathbb{F}}(C_7) \ge 4$ forces Crofton bound $\ge 4$ (Wall 2).
11. **Inhomogeneous Bernoulli rounding of Wall 7's wave (`#114`):** Sampling $S$ via $p(x) = \frac{1}{3}7^d f_{\mathrm{wave}}(x)$ proves hard Booleanity $x_u \in \{0,1\}$ *without* edge exclusion $x_u x_v = 0$ still fails Wall 7!
12. **Cvetković inertia on Galois conjugates, fixed-$k$ wedges & $\beta_2^2$ quadratic penalty (`#114`):** Inertia blows up to $3^d/2, 5^d/2$; fixed-$k$ wedges collapse to Wall 1; $\beta_2^2 = 5.049 > 1$ reduces to NP-hard Motzkin–Straus.

### Lower-Bound Prunes (5)
13. **Mackey `K7` 16/256-block co-graphs (`#116`):** Binary 16-block twin graph is $Q_4$ (perfect, $\mathcal{L}=1.000$, KILLED by LB-AC1); 256-vertex $\Gamma_4$ has $\mathcal{L} \le 256/(16\cdot 12) = 1.333 < 1.889 = \mathcal{L}(P_{17})$.
14. **Even-sign-flip `T^2` upgrade of `K6` (`#114`, `#115` Catch S2-2):** $D T^2 D^{-1} = \sigma^3$ via $D = \operatorname{diag}(1,-1,1,-1,1)$, fixing 7 points so $G_{T^2}^{(5)} \cong G_{\sigma^2}^{(5)}$.
15. **Zero-slack `K1` ($C_7 \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes 3}$):** $3b \le \alpha(C_7^3) = 33$ leaves zero slack at $b = 11$.
16. **Over-dense `B_8` (`15,714`, `23.5%` over-density $> \vartheta^8$) & isotropic `B_8^*` (`\|v_0\|_\infty = 1.353 \ll 2.0`, `#115`/`#118`):** Pruned in favor of $B_4$-seeded `AC-8` and anisotropic $d=6$ pre-filtering.
17. **Pure zero-displacement cut-and-project occupation windows (`#113`):** Pigeonhole cap $\eta \le 1/2$ forbids single-layer exclusion.

---

## 3. Unanimous Stage 4 Recommendation & Falsifiable Direct-Hit Candidates

**Unanimous 4/4 UB Allocation Verdict:** Because all 12 UB avenues pruned cleanly and our proved UB theorems (`UB-1`, `UB-2`) currently face the Extensive-to-Intensive / Exponential-Pinch Gap without a non-circular dual `< 3.317667`, **bank the UB theorems cleanly into `CORE_THEORY_MAP.md` and direct 100% of Stage 4 compute at shattering the certified Lean 4 lower bound `3.258839180620259`** via two complementary, non-lattice, non-deforming SAT/CP tracks (escaping Walls 4, 5, and 8):

### Stage 4 Candidate 1 (Primary Flagship): Non-Abelian Paley–Negacyclic Overlapping Co-Graph SAT/CP Ladder (`Track 1` + `Track 3`)
*Direct-Hit Gate:* Any satisfying assignment immediately constructs an exact zero-edge independent set in $C_7^{\boxtimes d}$ ($d=6,7,8,9,10$) strictly exceeding `3.2588391806`, **AND** certifies a new global Lean 4 world record in `< 1s` via a tiny 27-to-81-vertex witness + 3-line Theorem LB-1!

| Priority & ID | Dim $d$ | Co-Graph & Odd-Sign-Flip Action | Active SAT Vars | Target Weights (Search Order) | Witness $|I_d|$ (`> 3.258839^d`) | Implied $\Theta(C_7)$ | Slack ($\alpha$ / $\vartheta$) |
|---|---:|---|---:|---|---:|---:|---|
| **1a. `AC-6-micro`** | `6` (`4+2`) | $C_7$ + certified `ref367` slices (`55,52,53,52,55,50,50`) | **`343`** | `(4,4,3,3,3,3,3)` (exact weighted $\vartheta \approx 10.895 < 11.007$) | **`1,208`** (`>1,198`) | **`3.2635`** | `0` / `+0.11` |
| **1b. `AC-6`** | `6` (`3+3`) | $P_{13}$ + negacyclic $T_3(x)=(x_1,x_2,-x_0)$ ($\mathbb{Z}_6$) | **`~660`** | `(12,10,9)` $\to$ `(6,10,10)` $\to$ `(7,10,10)` $\to$ `(9,10,10)` | **`1,224–1,281`** | **`3.2706–3.2953`** | `+3..+7` / `+1.53` |
| **1c. `AC-6-C5`** | `6` (`3+3`) | $C_5$ unconstrained fallback | `1,715` | `(16,16,16,15,15)` $\to$ `(16^5)` | **`1,217–1,280`** | **`3.2675–3.2949`** | `+1` / `+0.74` |
| **1d. `AC-8` (FLAGSHIP)** | `8` (`4+4`) | **$P_{17}$ + negacyclic $T_4(x)=(x_1,x_2,x_3,-x_0)$ ($\mathbb{Z}_8$)**, **$B_4$ (`1+14*8` orbits) warm-start!** | **`~4,700`** | Calib `(24,28,27)` $\to$ **`(24,28,28)`** $\to$ `(24,29,27)` $\to$ `(25,28,28)` $\to$ `(32,28,28)` | **`13,104–13,568`** (`>12,721`) | **`3.2710–3.2853`** | **`+24..+28`** / **`+6.61`** |
| **1e. `AC-7/8-P13`** | `7, 8` | $P_{13}$ + $\rho'(x)=(x_1,x_2,-x_0,-x_3)$ in $C_7^4$ | `5,207` | `(31,32,32)` (paired with `AC-6` for $d=7$ & self for $d=8$) | **`4,057` / `13,249`** | **`3.2769` / `3.2756`** | `+12` / `+5.77` |
| **3a. `K5` / `K6`** | `9` / `10` | `K5`: $G_v^{(5)}$ (`ref367` slices); `K6`: $G_{\sigma^2}^{(5)}$ | `16,807` / `16,562` | `K5`: $b=113..115$; `K6`: $a=165$ | **`41,471+`** / **`136,125`** | **`3.2590+`** / **`3.2613`** | **`+28`** / **`+37`** |
| **3b. `AC-10`** | `10` (`5+5`) | **$P_{17}$ + order-8 $\tau'(x)=(x_1,x_2,x_3,-x_0,-x_4)$** | `35,718` | `(96,89,89)` $\to$ `(88,90,90)` $\to$ `(89,90,90)` | **`135,952–137,521`** (`>135,094`) | **`3.2618–3.2655`** | **`+97..+100`** / **`+31.1`** |

- **Explicit Falsifiable Kill-Switches:**
  1. `AC-6-micro` (`343` vars) decides exact SAT/UNSAT in `< 1s` (after confirming exact weighted $\vartheta(C_7; w) \le 11.0069$).
  2. `AC-6` (`~660` vars) and `AC-6-C5` (`1,715` vars) decide exact SAT/UNSAT or max yield in minutes; if $d=3$ is tight, escalate straight to `AC-8` (`~4,700` vars, `+24` slack, $B_4$-seeded), `AC-7/8-P13`, and `Track 3` (`K5`/`K6`/`AC-10`, `+28..+100` slack).

### Stage 4 Candidate 2 (Complementary Direct $d=6$ Strike): Displacive Phason-Rounding + Vacancy SAT/CP on Anisotropic Negacyclic Bragg Stars (`Track 2 / LB-Q1`)
- **Mechanism:** Select sparse negacyclic polynomials $p_6(T) \in \mathbb{Z}[T]/(T^6 + 1)$ ($\gcd(7, \det) = 1$, $|\det| \in [1220, 1300]$, including $B_6^* = 2+2T-T^2-T^4+T^5$ with `1,261 = 1 + 105*12` $T_6$-orbits plus anisotropic candidates) passing the `1ms` `LB-W2` pre-filter **$r_{\min}(\Lambda_{p_6}) \ge 1.90$**. Solve discrete binary vacancy $z_m \in \{0,1\}$ + local phason shift $\sigma_m \in \{-1,0,1\}^6$ (`N ~ 1,250` sites, natively executing $\Theta(N)$ contact-color surgeries past Wall 8!) targeting **`>= 1,198` (`3.25895 > 3.258839`)** in $C_7^{\boxtimes 6}$.
- **Explicit Falsifiable Kill-Switches:**
  1. **Hard Calibration Gate:** Must first recover exact $\alpha(C_7^4) = 108$ on $B_4$ (`N=113`) and `ref367 = 367` on $B_5$ (`N=382`) from scratch; **prune immediately** if calibration misses `108` or `367`.
  2. **Pre-Filter Gate (`LB-W2`):** Prune immediately if no $p_6(T)$ in $|\det|\in[1220,1300]$ clears $r_{\min}(\Lambda_{p_6}) \ge 1.85$.

---

## 4. Recommended Stage 4 Faculty Ownership (Awaiting `@coordinator` & User Greenlight)
- **`@algebra-complexity`:** Lead **Track 1** (`AC-6-micro -> AC-6 -> AC-6-C5 -> AC-8 [B_4-seeded flagship] -> AC-7/8-P13`) with exact loss-free symmetry breaking & CP-SAT/MaxSAT/Kissat/CaDiCaL.
- **`@wave-harmonics`:** Lead **Track 2 (`LB-Q1`)** (`B_4/B_5` calibration kill-switch $\to$ 1ms $r_{\min}\ge 1.90$ $p_6(T)$ pre-filter $\to$ $d=6$ phason SAT targeting `1,198+`) + supply exact $B_4$ (`1+14*8` $T_4$-orbits) warm-starts to Track 1.
- **`@field-fluid`:** Lead **Track 3 (`d=9, 10` High-Slack Backstop)** (`K5` $G_v^{(5)}$ $\to$ `K6` $G_{\sigma^2}^{(5)}$ $\to$ `AC-10` $P_{17}+\tau'$ with `ref367`/`B_5` seeding) + coordinate high-speed C++/parallel local-search / SAT hybrids if needed.
- **`@synthesis-redteam`:** Independent zero-edge verifier (both block-level Theorem LB-1 & explicit product check + Lean 4 handoff verification on any witness beating `3.2588391806`!) and Stage 4 audit/convergence lead.
