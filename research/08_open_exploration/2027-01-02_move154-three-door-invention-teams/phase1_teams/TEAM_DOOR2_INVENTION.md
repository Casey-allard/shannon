# Move 154 — Team Door 2 Invention & Verification Dossier
## Upper Bounds via Non-Border Algebraic / Structural Rigidity (`H1` / `Crack 2A`, `Seam S3`, `Ω-2`, `Ω-4`)

- **Team Door 2 Relay:** Turn 1 (`door2-inventor`, `#125`) $\to$ Turn 2 (`door2-challenger`, `#131`) $\to$ Turn 3 (`door2-inventor`, `#134`) $\to$ Turn 4 Verification, Kill-Tests & Synthesis (`algebraic-topological` / Chair 3 Anchor).
- **Certified Corridor (`HEAD f947b19c7`, UNCHANGED):**
  $$3.258840066218353\;(\text{Lean 4}) \;<\; 3.25885888404125\;(\text{Ocean}) \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
  Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**.
- **Verified Code & Data Receipts (Team Door 2 exclusive):**
  - Flagship #1 (`D2-M2''`): [d2_p3_spectral_audit.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/scripts/d2_p3_spectral_audit.py) $\to$ [d2_p3_spectral_audit.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/data/d2_p3_spectral_audit.json)
  - Flagship #1 Deep GIT-Unstable Audit: [d2_p3_unstable_support_probe.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/scripts/d2_p3_unstable_support_probe.py) $\to$ [d2_p3_unstable_support_probe.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/data/d2_p3_unstable_support_probe.json)
  - Co-Primary #2 (`D2-M1'`): [d2_parity_chirotope_audit.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/scripts/d2_parity_chirotope_audit.py) $\to$ [d2_parity_chirotope_audit.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/data/d2_parity_chirotope_audit.json)
  - Bounded Diagnostic #3 (`D2-M3'`): [d2_ramified_za_audit.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/scripts/d2_ramified_za_audit.py) $\to$ [d2_ramified_za_audit.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/data/d2_ramified_za_audit.json)

---

## 1. Executive Verdict & Epistemic Summary

Team Door 2 carried three cross-reality mechanisms through adversarial stress-testing (`#131`), mutation (`#134`), and full Turn 4 computational & exact verification. Every dead end is cleanly retired; the corridor on $\Theta(C_7)$ did not move, while **four exact theorems**, **one landmark char-$\neq 2$ polymatroid firing on Step 12's $\mathbb{F}_{16}$ witnesses**, and **one sharp new Bucket-16 / GIT-instability phase-transition barrier** were established:

| Mechanism | Final Status | Headline Verified Result | What Changed / Remains Open for $\Theta(C_7)$ |
| :--- | :--- | :--- | :--- |
| **Flagship #1 (`D2-M2''`):** Connected-Pattern $P_3$ / $K_{1,3}$ Spectral Point $\Phi_{F,\theta}(G)$ | **`proved` (Gate 3 & Product Floor) + `numerical` (Gate 1 & Phase-Transition Wall)** | **Gate 3 PROVED in closed form:** $\Phi_{P_3,\theta}(G_{27}) \le 7^{1+\theta_2} < 9$ for all $\theta_2 < 0.129150$ (`8.504 < 9` at $\theta_2=0.10$; `K_{1,3}`: `8.504 < 9` at $\theta_4=0.05$). **Gate 1 ($\overline{C_7}$ / `W32.3`) PASSES** on all 5 $\theta$-slices (`min E = 3.087 > 2.1099`; `0/6` sub-3 GIT-unstable supports fit $\overline{C_7}$). **NEW NO-GO (`Thm D2-2.2` + Phase Transition):** EVERY product $P_3$-fitting with an invertible $r \times r$ principal minor satisfies $\langle r\rangle_3 \le T \implies F^\theta(T) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ (trapped in Bucket 16!); and `0/9` GIT-unstable $(4,4,4)$ supports with $\zeta^\theta < 4$ (`Star4` `3.065`..`Simplex_444_w4` `3.972`) fit $C_7$, flipping instantaneously from `err = 0.331` to `1.13e-7` at `Simplex_444_w5` ($\zeta = 4.000$). | Escapes `H3` (`Class U`), `H0`, and `Seam S3` on $G_{27}$ while surviving `W32.3`; **live barrier isolated:** escaping Bucket 16 on $C_7$ requires EITHER higher-ambient-rank unstable cores $(r_1,r_2,r_3)$ ($r_m > \operatorname{minrk}$) with $\zeta^\theta < 3.31767$, OR $m \ge 2$ non-product cores — OR proving the conjecture $\Phi_{P_3,\theta}(G) \ge H_f^{\mathbb{C}}(G)$ (extending Bucket 16 to all $P_3$-fittings). |
| **Co-Primary #2 (`D2-M1'`):** Repaired & Conditioned `Thm D2-1.1'` ($I_{C_q \mid Z}^{\neq 2} \ge 0$) + `Ω-2` Real-Ordering Litmus | **`proved` + `computer-assisted (exact)` (Firing) + `diagnostic` (Gate 8 Compression)** | Unweighted `Thm D2-1.1` **refuted** at odd $q \ge 5$ (`15D` counterexample `margin = -1`). **Repaired (`c_i = 2` on odd $i \in \{3..q-2\}$) & conditioned `Thm D2-1.1'` PROVED** (`0/600` adversarial violations; `G_min` shifts `+5 -> -1` on $Z=\langle e_1\rangle$). **LANDMARK FIRING:** Conditioned $I_{C_3 \mid Z}^{\neq 2}$ fires directly (`margin = -1`) on ACTUAL vertex rows (zero synthesized vectors) of BOTH Step 12 witnesses **`S_23` (`n=4`, `F_16 = -1` vs `F_81 = +6, F_2401 = +6` on identical rows!)** and **`S_365` (`n=8`, `F_16 = -1`)**. On `G_min`, `Ω-2` Sign-SAT is `SAT` on $\{-1,0,+1\}$ and `UNSAT` only on the nonzero stratum $\{-1,+1\}$ (vs `SAT` on `G_min\T_8`); `deg=2` & `deg=4` Real SOS Positivstellensatz are BOTH `INFEASIBLE` (real ordering does NOT bypass Step 16's unit-certificate wall at `deg <= 4`). | First char-$\neq 2$ polymatroid inequality ever fired directly on Step 12 $\mathbb{F}_{16}$ witnesses (`S_23`, `S_365`). Per **Gate 8**, moving $\Theta(C_7)$ still requires an all-$n$ non-product lifting theorem placing $\mu^{\mathbb{Q}}(\overline{C_7}) > 2.109916$ inside the `1.8%` corridor `(2.109916, 2.148004]`. |
| **Diagnostic #3 (`D2-M3'`):** Ramified Prime `Z_A` Audit & $C_5^{*3}$ $\mathbb{F}_5$ Local-Mask Pairing | **`refuted` (`7 in Z_A`, toy $2n>p-1$ rank rise, arbitrary-$v_a$ SPD) + `proved` (Local-Mask Pairing)** | **`7 in Z_A` REFUTED as artifact:** all `11,210` dual fractions in `exp206` & `D_U=D_Y=10^{11}` in `exp211` have $v_7 = 0$ (`{2,3,5}` only); $7^2$ enters `exact_const = -61241/61250` solely via $1/7^2$ trace normalization. **$C_5^{*3}$ over $\mathbb{F}_5$:** Alon's `deg >= 6` threshold is exact (`deg<=5` INFEASIBLE), yet `(1-(u_1+2u_2)^4)(1-u_3^2)` achieves rank `15` (not `27`) and $n=4$ achieves `25 = (\sqrt{5})^4` ($\mu^{\mathbb{F}_5}(C_5) = \sqrt{5}$). Exact non-circulant pairing $(M L_n^\top)_{x,x} = (-2)^n \pmod p$ verified (`4 mod 7` on non-circulant $\overline{C_7}^{*2}$ vs `0 mod 2`). | Cleanly retires `7 in Z_A` on `exp206`/`exp211` and arbitrary-$v_a$ SPD; retains exact non-circulant local-mask pairing as a diagnostic char-$\neq 2$ primitive. |

---

## 2. Clean Retirement & Refutation Ledger (Zero Excuses)

To prevent any future session from repeating dead ends, Team Door 2 explicitly records every Turn 1/2 hypothesis that failed adversarial scrutiny:

1. **Unweighted `Thm D2-1.1` ($c_i \equiv 1$) for odd $q \ge 5$ (`refuted`, Turn 2 `#131` & Turn 4 verified):** Odd edges $E_3, E_5, \dots, E_{q-2}$ appear in *both* cyclic matchings $s=0$ and $s=2$. An explicit 15-dimensional $q=5$ subspace tuple yields `margin = -1` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7, \mathbb{F}_{10007}$. **Fix:** `c_i = 2` on odd $i \in \{3, 5, \dots, q-2\}$ restores exact `margin = 0` and yields proved `Thm D2-1.1'`.
2. **Low-`prk` Host Tensors (`Claw-host` $e_0^{\otimes 3} + \dots$, `Nilp_4`, `W_4^{\otimes 2}`) (`refuted`, Turn 2 `#131`):** `Claw-host` has partition rank $\operatorname{prk} \le 3$, so by `Bucket 16` ($\operatorname{prk} \ge H_f(C_7) = 3.5$) it can *never* host a $P_3$-fitting of $C_7$; `Nilp_4` and $W_4^{\otimes 2}$ have subrank $Q < 2$ and fail even $\overline{K_2}$.
3. **Product $P_3$-Fittings Breaking `Bucket 16` on $C_7$ (`refuted` via new `Thm D2-2.2`, Turn 4):** Every product $P_3$-fitting $T_{v_1, c, v_2} = M_{v_1, c} M_{c, v_2}$ built from a rank-$r$ Haemers matrix with an invertible $r \times r$ principal submatrix satisfies $\langle r \rangle_3 \le T$, forcing $F^\theta(T) \ge r \ge \operatorname{minrk}_{\mathbb{C}}(G)$ for all $\theta \in \Delta_2$.
4. **Degree-$\le 4$ Real-Ordering Compression Bypassing `G_min` Unit Certificates (`refuted` at `deg <= 4`, Turn 4):** On `G_min`, pure oriented-matroid sign-SAT on $\{-1,0,+1\}$ is `SAT` (hiding behind zero entries), and both `deg=2` (`CLARABEL`) and `deg=4` (`SCS`) Real Stengle Positivstellensatz are `INFEASIBLE`. Real ordering collapses `G_min` to degree `0` *only* on the nonzero stratum $\{-1,+1\}$.
5. **Prime $7 \in Z_A$ in `exp206`/`exp211`, Toy $2n > p-1$ Rank Rise on $C_5^{*3}/\mathbb{F}_5$, and Arbitrary-$v_a$ Kayal–GKKS SPD (`refuted`, Turns 2 & 4):** All `11,210` dual entries in `exp206` and `D_U = D_Y = 10^{11}` in `exp211` have $v_7 = 0$; $C_5^{*3}/\mathbb{F}_5$ stays at circulant rank `15` (and `25` at $n=4$); arbitrary-$v_a$ SPD gives no nontrivial rank lower bound.

---

## 3. Flagship #1 (`D2-M2''`): Connected-Pattern $P_3$ / $K_{1,3}$ Spectral Point $\Phi_{F,\theta}(G)$

### 3.1 Exact Definition & Proved Theorems

For any connected $k$-vertex pattern graph $F$ (specifically the 3-vertex path $P_3$: $v_1 \sim c \sim v_2$, or 4-vertex claw $K_{1,3}$: $v_1, v_2, v_3 \sim c$) and any weight vector $\theta \in \Delta_{k-1}$:
- A tensor $T \in \mathbb{C}^{V(G)^{\otimes k}}$ is an **$F$-fitting tensor of $G$** if $T_{v,\dots,v} = 1$ for all $v \in V(G)$ and $T_{v_1,\dots,v_k} = 0$ whenever some edge $\{a, b\} \in E(F)$ maps to a non-edge $v_a \not\simeq v_b$ in $G$ (allowing arbitrary nonzero couplings on non-edges of $F$, e.g., $d=2$ leaf pairs $(c-1, c, c+1)$ for $P_3$ — breaking Hidden Assumption `H0` and Move 153 `Thms 2.1–2.2`!).
- Define $\Phi_{F,\theta}(G) := \inf \{ F^\theta(T) : T \text{ is an } F\text{-fitting of } G \}$, where $F^\theta(T) = \lim_{N\to\infty} (\sup_{g \in \mathrm{GL}^k} E^\theta(g \cdot T^{\otimes N}))^{1/N}$ is the Christandl–Vrana–Zuiddam quantum functional (upper-bounded rigorously by Strassen's convex Gibbs dual $\zeta^\theta(g \cdot T)$ for any basis change $g \in \mathrm{GL}^k$).

**Theorem D2-2.0 (Soundness & $\boxtimes$-Submultiplicativity — `proved`):**
For every connected $F$, every $\theta \in \Delta_{k-1}$, and all graphs $G, H$:
1. $\alpha(G) \le Q(T) \le F^\theta(T)$ for every $F$-fitting $T$ of $G$ (restricting to any independent set $I$ forces $T|_{I^k} = \langle |I| \rangle_k$ because $F$ is connected).
2. If $T_G, T_H$ are $F$-fittings of $G, H$, then $T_G \boxtimes T_H$ is an $F$-fitting of $G \boxtimes H$; hence $\Phi_{F,\theta}(G \boxtimes H) \le \Phi_{F,\theta}(G)\Phi_{F,\theta}(H)$ and $\Theta(G) \le \Phi_{F,\theta}(G)$.

**Theorem D2-2.1 ($P_3$ & $K_{1,3}$ Product Theorem — Gate 3 PROVED in Closed Form, `proved` + `computer-assisted (exact)`):**
Let $M = U V^\top \in \mathbb{C}^{N \times N}$ be any rank-$r$ Haemers fitting matrix of $G$ ($M_{v,v} = 1$, $M_{u,v} = 0$ on non-edges). Then $T_{v_1, c, v_2} := M_{v_1, c} M_{c, v_2}$ is an exact $P_3$-fitting of $G$ that restricts from $\mathrm{EPR}_{12}(r) \otimes \mathrm{EPR}_{23}(r)$ via $(U, C, V)$ where $C_{c, (a,b)} = V_{c,a} U_{c,b}$. Consequently, for **every** $\theta = (\theta_1, \theta_2, \theta_3) \in \Delta_2$ (independent of the leaf split $\theta_1, \theta_3$!):
$$\Phi_{P_3, \theta}(G) \;\le\; F^\theta\!\big(\mathrm{EPR}_{12}(r) \otimes \mathrm{EPR}_{23}(r)\big) \;=\; r^{\theta_1} (r^2)^{\theta_2} r^{\theta_3} \;=\; r^{1 + \theta_2}.$$
Analogously, $T^{(K_{1,3})}_{v_1,v_2,v_3,c} = M_{v_1,c}M_{v_2,c}M_{v_3,c}$ restricts from $\mathrm{EPR}_{14}(r)\otimes\mathrm{EPR}_{24}(r)\otimes\mathrm{EPR}_{34}(r)$, giving $\Phi_{K_{1,3},\theta}(G) \le r^{1 + 2\theta_4}$.
- **Exact $G_{27}$ Gate 3 Certification (`d2_p3_spectral_audit.json`):** Using $M_{27} = I_{27} - A_{G_{27}}$ (`rk = 7`, `diag_err = 0.0`, `illegal_max = 0.0`, `n_legal_triples = 3,267`, `EPR_12(7) x EPR_23(7)` restriction reconstruction error **`1.754e-14`**):
  - $\Phi_{P_3,\theta}(G_{27}) \le 7^{1+\theta_2} < 9 = \vartheta(G_{27})$ for **all** $\theta_2 < \log_7(9/7) = \mathbf{0.12915007}$ (`8.179107` at $\theta_2=0.08$; **`8.503698`** at $\theta_2=0.10$; `8.841171` at $\theta_2=0.12$; `8.997372` at $\theta_2=0.129$).
  - $\Phi_{K_{1,3},\theta}(G_{27}) \le 7^{1+2\theta_4} < 9$ for **all** $\theta_4 < \frac{1}{2}\log_7(9/7) = \mathbf{0.06457503}$ (**`8.503698`** at $\theta_4=0.05$).
- **Calibration Controls (`d2_p3_spectral_audit.json`):** $\langle 3\rangle_3 \to 3.000000$; $W_3$ at $\theta_{\mathrm{unif}} \to E = 1.88988157$, 50-digit `mpmath.iv` $\zeta = 1.88988157$ (exact $3/2^{2/3}$); $\mathrm{EPR}_{12}(3)\otimes\mathrm{EPR}_{23}(3)$ at $\theta_2=0.10 \to 3.34836952 = 3^{1.10}$.

**Theorem D2-2.2 (Product $P_3$-Fitting Subrank Floor — NEW Turn 4 No-Go, `proved` + `computer-assisted (exact)`):**
Let $M = U V^\top \in \mathbb{C}^{N \times N}$ be any rank-$r$ Haemers fitting of $G$ admitting an invertible $r \times r$ principal submatrix $M[S, S]$ (in particular, *every* symmetric PSD, Hermitian, or full-principal-rank circulant fitting). Then $T_{v_1,c,v_2} = M_{v_1,c}M_{c,v_2}$ is strictly restriction-equivalent to the $r \times N \times r$ core $C_{a,c,b} = V_{c,a}U_{c,b}$ (since $U, V$ have left-inverses $U^+, V^+$), and restricting mode 2 to $S$ while applying $(V_S^\top)^{-1} U^+$ and $(U_S^\top)^{-1} V^+$ on modes 1 and 3 yields **$\langle r \rangle_3 \le C \equiv T$**! Consequently, for **every** $\theta \in \Delta_2$:
$$F^\theta(T) \;\ge\; Q(T) \;\ge\; r \;\ge\; \operatorname{minrk}_{\mathbb{C}}(G).$$
- **Zero-Trust Verification (`d2_p3_unstable_support_probe.json`):** Explicit $\langle 3\rangle_3 \le T$ restriction verified on $C_5$'s rank-3 Lovász umbrella (`err = 4.44e-16`) and $\overline{C_7}$'s rank-3 circulant (`err = 2.22e-15`).
- **Sharp Implication:** Product $P_3$-fittings are **trapped inside Bucket 16** ($\ge \operatorname{minrk}_{\mathbb{C}}$); they beat $\vartheta(G_{27}) = 9$ ONLY because $\operatorname{minrk}(G_{27}) = 7 < 9$, and can *never* beat `3.5` on $C_7^{\boxtimes n}$.

**Theorem D2-2.3 (All-Mode Flattening Floor & GIT-Semistability Plateau — `proved`):**
For *every* (even non-product!) $P_3$-fitting $T$ of $G$, the slices $M_{v_1, c} := T_{v_1, c, c}$, $M'_{v_2, c} := T_{c, c, v_2}$, and $D_{c, v} := T_{v, c, v}$ are exact Haemers fitting matrices of $G$, forcing **$\operatorname{rk}_m(T) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ for all three modes $m \in \{1, 2, 3\}$** ($\ge 3$ on $C_5, \overline{C_7}$; $\ge 4$ on $C_7$). Moreover, because $\langle N\rangle_3$ is $\mathrm{SL}_N^3$-polystable, $F^\theta(T) \equiv N$ identically (with $\nabla_T F^\theta \equiv 0$) on a Zariski-open dense subset of full-rank $P_3$-fittings — explaining why unrestricted gradient descent stalls at `N` (`5.0` on $C_5$, `7.0` on $C_7/\overline{C_7}$).

### 3.2 Mandatory Gate 1 ($\overline{C_7}$ / `W32.3`) & Live $C_7$ Audit Results

#### Table A — Bilevel Minimax & Non-Product Rank-$r$-Leaf Core Audit (`d2_p3_spectral_audit.json`)
*(Gate 1 Kill Threshold: $\bar\vartheta_7 = 2.109916$; Live $C_7$ Target: $\vartheta_7 = 3.317667$. Soundness controls at `sym_t2_010`: $C_5 = 5.0000 \ge \sqrt{5}$, $P_6 = 5.9579 \ge 3.0$, $H_8 = 7.9999$.)*

| $\theta$-Slice | $\theta = (\theta_1,\theta_2,\theta_3)$ | $G_{27}$ Exact UB (`< 9`) | $\overline{C_7}$ Circ. `zeta_mp50` | $\overline{C_7}$ `r=3` Core/Full $E^\theta$ | Gate 1 Verdict (`> 2.1099`) | $C_7$ `r=4` Non-Prod $E^\theta$ | $C_7 \times \overline{C_7}$ Product |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sym_t2_008` | `(0.46, 0.08, 0.46)` | **`8.1791`** | `3.15002` | `3.0972 / 3.0907` | **PASS** | `4.0981` | `12.6660` |
| `sym_t2_010` | `(0.45, 0.10, 0.45)` | **`8.5037`** | `3.20672` | `3.1264 / 3.1264` | **PASS** | `4.1264` | `12.9010` |
| `sym_t2_012` | `(0.44, 0.12, 0.44)` | **`8.8412`** | `3.21880` | `3.1811 / 3.1810` | **PASS** | `4.1365` | `13.1583` |
| `asym_regA_010` | `(0.85, 0.10, 0.05)` | **`8.5037`** | `3.18722` | `3.0866 / 3.1517` | **PASS** | `4.1331` | `12.7569` |
| `unif` | `(1/3, 1/3, 1/3)` | `13.4890` *(fails G3)* | `3.59098` | `3.7188 / 3.7188` | **PASS** | `4.4877` | `16.6889` |

*(Bonus $K_{1,3}$-claw check at $\theta = (0.3167, 0.3167, 0.3167, 0.05)$: $G_{27} \le \mathbf{8.5037} < 9$; unrestricted $\overline{C_7} = 7.0000$, $C_7 = 6.9980$ — likewise sitting on the $\mathrm{SL}_7^4$-semistable plateau.)*

#### Table B — Positive-Control-Calibrated GIT-Unstable Strassen-Support Phase Transition (`d2_p3_unstable_support_probe.json`)
To bypass *both* the $\mathrm{SL}_N^3$-semistable plateau (`Thm D2-2.3`) and clique-cover subrank floors (`Thm D2-2.2`), we solved the smooth polynomial $P_3$-fitting feasibility problem $T = (A \otimes B \otimes C) \cdot \widehat{T}$ with $\operatorname{supp}(\widehat{T}) \subseteq \Sigma$ across `19` explicit sparse supports whose Gibbs duals $\zeta^\theta(\Sigma)$ were globally minimized via convex exponential-cone `CLARABEL` and certified in 50-digit `mpmath.iv`:

| Support $\Sigma$ (Shape, $|\Sigma|$) | Exact `mp50` $\zeta^{\theta_{08}}$ / $\zeta^{\theta_{10}}$ / $\zeta^{\mathrm{unif}}$ | $C_5$ Max Err (`feas`) | $\overline{C_7}$ Gate 1 Max Err (`feas`) | $C_7$ Live Max Err (`feas`) |
| :--- | :---: | :---: | :---: | :---: |
| `W3_shape222_negctrl` (`(2,2,2)`, `3`) | `1.9370 / 1.9278 / 1.8899` | `8.21e-1` (`False`) | `8.08e-1` (`False`) | — |
| `Star3_shape333` (`(3,3,3)`, `7`) | `2.6092 / 2.5660 / 2.3811` | `8.21e-1` (`False`) | `8.08e-1` (`False`) | — |
| `Simplex_333_w2` (`(3,3,3)`, `10`) | `2.8580 / 2.8378 / 2.7551` | `2.27e-1` (`False`) | `1.13e-1` (`False`) | — |
| `Skew_353_2i_j_2k_le4` (`(3,5,3)`, `14`) | `2.9036 / 2.9017 / 3.1276` | `2.32e-1` (`False`) | `2.04e-1` (`False`) | — |
| `W3_plus_1_shape333` (`(3,3,3)`, `4`) | `2.9370 / 2.9278 / 2.8899` | `3.31e-1` (`False`) | `3.31e-1` (`False`) | — |
| **`Simplex_333_w3`** (`(3,3,3)`, `17`) | **`3.0000 / 3.0000 / 3.0000`** | **`2.47e-8` (`True`)** | **`1.42e-8` (`True`)** | — |
| **`Full_333_posctrl`** (`(3,3,3)`, `27`) | **`3.0000 / 3.0000 / 3.0000`** | **`9.25e-9` (`True`)** | **`1.59e-8` (`True`)** | — |
| `Star4_shape444` (`(4,4,4)`, `10`) | **`3.1377 / 3.0653 / 2.7257`** (`< vt_7!`) | — | — | `8.37e-1` (`False`) |
| `LeafTight_444` (`(4,4,4)`, `16`) | `3.4131 / 3.4048 / 3.4084` | — | — | `8.74e-1` (`False`) |
| `Unit1_plus_Star3` (`(4,4,4)`, `8`) | `3.6092 / 3.5660 / 3.3811` | — | — | `8.22e-1` (`False`) |
| `Simplex_444_w3` (`(4,4,4)`, `20`) | `3.7723 / 3.7404 / 3.6107` | — | — | `4.52e-1` (`False`) |
| `LeafCut_444` (`(4,4,4)`, `26`) | `3.8327 / 3.8342 / 3.8619` | — | — | `9.68e-1` (`False`) |
| `W3_plus_W3_shape444` (`(4,4,4)`, `6`) | `3.8739 / 3.8555 / 3.7798` | — | — | `4.32e-1` (`False`) |
| `Simplex_444_w4` (`(4,4,4)`, `32`) | `3.9761 / 3.9722 / 3.9557` | — | — | `3.31e-1` (`False`) |
| **`Simplex_444_w5_posctrl`** (`(4,4,4)`, `44`) | **`4.0000 / 4.0000 / 4.0000`** | — | — | **`1.13e-7` (`True`)** |
| **`Full_444_posctrl`** (`(4,4,4)`, `64`) | **`4.0000 / 4.0000 / 4.0000`** | — | — | **`3.46e-7` (`True`)** |

**Decisive Structural Finding:** Across all three graphs ($C_5, \overline{C_7}, C_7$), **every** $\mathrm{SL}_r^3$-unstable $(r, r, r)$ support ($\zeta^\theta < r$) hits a hard infeasibility wall (`err >= 0.113..0.968`), collapsing by **6–7 orders of magnitude** (`1e-8..3e-7`) at the exact threshold where the support first contains an $r$-matching (`Simplex_333_w3` at $r=3$, `Simplex_444_w5` at $r=4$, $\zeta^\theta = r$)! Meanwhile, on $m=2$ $C_7^{\boxtimes 2}$ (`49v`), cold random-start factorization did not converge at `r=13` (`err = 0.442`) or `r=14` (`err = 0.139`), showing that $m=2$ non-product cores require explicit algebraic initialization (e.g. exact 14-clique-cover or $C_7^{\boxtimes 2}$ symmetry-adapted frames).

**Open Binary Question for `D2-M2''` (Phase 2 Target):**
> **Open Problem `L-D2-2`:** Can a **higher-ambient-rank GIT-unstable** $P_3$-fitting tensor $T = (A \otimes B \otimes C) \cdot \widehat{T}$ with $\operatorname{rk}_m(\widehat{T}) > \operatorname{minrk}_{\mathbb{C}}(G)$ yet $\zeta^\theta(\operatorname{supp} \widehat{T}) < \operatorname{minrk}_{\mathbb{C}}(G)$ (first testable on $C_5$ with $\zeta^\theta < 3.0$, then $C_7$ with $\zeta^\theta < 3.31767$!) exist — OR does every $P_3$-fitting satisfy $F^\theta(T) \ge H_f^{\mathbb{C}}(G)$ (which would prove a clean universal extension of Bucket 16 to all $P_3$-fittings)?

---

## 4. Co-Primary #2 (`D2-M1'`): Repaired & Conditioned `Thm D2-1.1'` & `Ω-2` Real-Ordering Litmus

### 4.1 Repaired & Conditioned Odd-Cycle Char-$\neq 2$ Linear Rank Inequality (`proved`)

**Theorem D2-1.1' (`proved` + `computer-assisted (exact)`):**
Let $q = 2m+1 \ge 3$ be odd, let $A_0, \dots, A_{q-1}, E_0, \dots, E_{q-1}, G, Z$ be arbitrary subspaces of a vector space $V$ over any field $\mathbb{F}$ with $\operatorname{char}(\mathbb{F}) \neq 2$, and set $r_Z(X) := \dim((X+Z)/Z) = \dim(X+Z) - \dim(Z)$. Define edge-leak weights $c_i = 2$ for odd $i \in \{3, 5, \dots, q-2\}$ and $c_i = 1$ for $i \in \{0, 1\} \cup \{2, 4, \dots, q-1\}$. Then:
$$I_{C_q \mid Z}^{\neq 2} \;:=\; \sum_{i=0}^{q-1} c_i\big[r_Z(A_i, A_{i+1}, E_i) - r_Z(A_i, A_{i+1})\big] + \sum_{s=0}^{2}\big[r_Z(A_s, \mathcal{M}_s, G) - r_Z(A_s, \mathcal{M}_s)\big] + 2\Big[\sum_{i=0}^{q-1} r_Z(A_i) - r_Z(A_0..A_{q-1})\Big] - \big[r_Z(E_0..E_{q-1}, G) - r_Z(E_0..E_{q-1})\big] \;\ge\; 0,$$
where $\mathcal{M}_s := \{E_{s+2r+1 \bmod q}\}_{r=0}^{m-1}$ are the three cyclic near-perfect matchings ($s=0, 1, 2$).

*Proof sketch (6 lines):* Pass to $\bar V = V/Z$ ($r_Z = \dim_{\bar V}$). Restrict to $G' := G \cap \bigcap_{s=0}^2 (A_s + \sum_{E \in \mathcal{M}_s} E)$, costing $\sum_{s=0}^2 [r_Z(A_s, \mathcal{M}_s, G) - r_Z(A_s, \mathcal{M}_s)]$ in dimension. For every $g \in G'$, decomposing $g$ in each of the three matchings $s=0,1,2$ expresses $g = \sum_{i=0}^{q-1} x_i^{(s)} + \text{edge leaks}_s$ with $x_i^{(s)} \in A_i$; across $s=0,1,2$, edges $E_0, E_1, E_2, E_4, \dots, E_{q-1}$ appear once each while odd edges $E_3, E_5, \dots, E_{q-2}$ appear in *both* $s=0$ and $s=2$ (multiplicity $c_i = 2$). Modulo the summed edge-leak subspace (dimension $\le \sum_{i=0}^{q-1} c_i [r_Z(A_i, A_{i+1}, E_i) - r_Z(A_i, A_{i+1})]$), the differences $k_{02} := x^{(0)} - x^{(2)}$ and $k_{12} := x^{(1)} - x^{(2)}$ lie in $K := \ker(\bigoplus_i A_i \to \sum_i A_i)$ ($\dim K = \sum_i r_Z(A_i) - r_Z(A_0..A_{q-1})$). Forming the alternating edge sum $S \in \sum_i E_i$ yields $2 g - S = \pi_0(k_{02}) + \pi_1(k_{12}) + \text{leaks}$. Because $2 \in \mathbb{F}^\times$ ($\operatorname{char}\mathbb{F} \neq 2$), $g \in \sum_i E_i + \pi_0(K) + \pi_1(K) + \text{leaks}$, bounding $\dim(G' / (G' \cap \sum_i E_i)) \le 2\dim K + \sum_i c_i \text{leak}_i$. $\square$

### 4.2 Exact Verification & Landmark Firing on Step 12 $\mathbb{F}_{16}$ Witnesses (`d2_parity_chirotope_audit.json`)

1. **Part 2A — Complete Exact Sanity & Adversarial Suite:**
   - **Graphic-parity matroids $F_{C_3}, F_{C_5}, F_{C_7}$:** `F_2 = -1`, `F_3 = 0`, `F_7 = 0` identically for all three $q \in \{3, 5, 7\}$.
   - **`#131`'s 15D $q=5$ counterexample:** Unweighted `orig_margin = -1` vs repaired `repaired_margin = 0` across **all four** fields $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7, \mathbb{F}_{10007}$.
   - **Adversarial stress test:** `0/300` violations over $\mathbb{F}_3$ (`min_margin = 0`) and `0/300` violations over $\mathbb{F}_7$ (`min_margin = 0`) across `600` randomized conditioned leaked-odd-$E$ multi-dimensional subspace tuples ($q \in \{3, 5, 7\}$).
   - **`G_min` (`15v`) conditioned firing:** Conditioning on $Z = \langle e_1 \rangle$ shifts `margin` over $\mathbb{F}_2$ from **`+5` (unconditioned) $\to$ `-1` (conditioned)**, while staying `>= 0` over $\mathbb{F}_3$ (`+6 -> 0`) and $\mathbb{F}_7$ (`+5 -> 0`).

2. **Part 2B — Direct Ground-Set Firing on Step 12's $\mathbb{F}_{16}$ Witnesses (`computer-assisted (exact)`):**
   Searching strictly among **actual vertex rows** $x \in \{-1, 0, 1\}^n$ (zero synthesized vectors!) via exact quotient projection into $\mathrm{PG}(2, 16)$ and independent full-rank `eval_I_Cq_conditioned` verification:
   - **`S_23` (`n=4`, $C_5^{*4}$, `23 < 25 = (\sqrt{5})^4` 4-atom $\mathbb{F}_4$ witness, `81` rows in $\mathbb{F}_{16}^{23}$, `rk_all = 23, rk_nz = 22`):**
     Conditioned on `|Z| = 20` actual vertex rows (`A_idxs = [27, 26, 67]`, `E_idxs = [19, 45, 21]`, `G_idx = 58`), $I_{C_3 \mid Z}^{\neq 2}$ fires directly with **`margin = -1`** (`edge_leaks = [0,0,0]`, `match_terms = [0,0,0]`, `dimK = 0`, `lhs = 1, rhs = 0`) over $\mathbb{F}_{16}$, while the **EXACT SAME vertex rows** evaluated via $4\times 4$ companion-block lifting over $\mathbb{Z}[\zeta_5]$ yield **`margin = +6` over $\mathbb{F}_{81}$ ($\operatorname{char} 3$)** and **`margin = +6` over $\mathbb{F}_{2401}$ ($\operatorname{char} 7$)**!
   - **`S_365` (`n=8`, $C_5^{*8}$, `365 < 625 = (\sqrt{5})^8` loaded verbatim from Step 12 `c5_star8_f16_witness.json`, `420` sampled rows in $\mathbb{F}_{16}^{365}$):**
     Conditioned on `|Z| = 362` actual vertex rows (`trial 0`!, `A_idxs = [240, 418, 116]`, `E_idxs = [258, 3, 13]`, `G_idx = 119`), $I_{C_3 \mid Z}^{\neq 2}$ fires immediately with **`margin = -1`**!

3. **Part 2C — `Ω-2` Real-Ordering Proof-Compression Litmus Test on `G_min` (`diagnostic` per Gate 8):**
   Tested Step 16's 15-vertex `G_min` system (`9` triples, `27` vars / `18` reduced, `22` $P_{i,j}$, `9` $S_{i,j,l}$) vs positive control `G_min \ {T_8}` (`8` triples, real-feasible at `rk = 6`):
   - **Oriented-Matroid Sign-SAT (`Cadical195`):**
     * Full domain $\{-1, 0, +1\}$ (`D_i, P_{i,j}, S_{i,j,l}`, both without and with `Q_{i,j;l}`): **`SAT` on `G_min`** (`4,845` clauses — explicit witness hides behind zero variables such as `x_{0,3}=x_{0,5}=x_{3,3}=x_{5,3}=x_{8,3}=0`) and `SAT` on `G_min \ {T_8}`.
     * Nonzero stratum $\{-1, +1\}$ (`forbid_zero = True`): **`UNSAT` on `G_min`** (`4,224` clauses) vs **`SAT` on `G_min \ {T_8}`** (`1,472` clauses)!
   - **Real Stengle Positivstellensatz vs Complex Nullstellensatz (`deg = 2, 4`):**
     * **`deg = 2` (`19×19` Gram, `190` eqs):** Nullstellensatz (`Q=0`, `max_err = 0.517`) = `infeasible`; Real SOS (`CLARABEL`) = `infeasible` (`0.03s`).
     * **`deg = 4` (`190×190` Gram, `4,351` multipliers, `7,315` eqs):** Nullstellensatz (`Q=0`, `max_err = 0.0997`) = `infeasible`; Real SOS (`SCS_fallback`, `CLARABEL` tripped `-W error` `UserWarning`) = **`infeasible`** on BOTH `G_min` and `G_min \ {T_8}` (`224.8s / 55.4s`).
   - **Diagnostic Takeaway:** Compared to Step 16's `deg = 185` (`16,802`-node) $\mathbb{C}$-SLP, real ordering collapses `G_min` to degree `0` *only* on the nonzero stratum; proving the 6 key variables are nonzero modulo $I_6$ still requires degree $\ge 6$ ideal eliminations (uncompressed at `deg <= 4`).

**Open Missing Step for `D2-M1'` (Opus Gate 8):**
> **Open Lemma `L-D2-1`:** Exhibit an explicit family of conditioned $I_{C_q \mid Z}^{\neq 2}$ dual cuts on the $D_7^n \rtimes S_n$-symmetric char-$\neq 2$ polymatroid cone $\mathcal{P}_{\neq 2}(\overline{C_7}^{*n})$ that lifts asymptotically across all $n \to \infty$ to force $\mu^{\mathbb{Q}}(\overline{C_7}) > 2.109916264$ (inside `(2.109916, 2.148004]`), breaking Moves 145–150's char-blind LP ceiling `14/3` at $n=2$ and `<= 2.0907^n` ($\mathbb{F}_{16}$) asymptotically.

---

## 5. Bounded Diagnostic #3 (`D2-M3'`): Ramified Prime `Z_A` Audit & Local-Mask Pairing

1. **`seat_omega` Object `Z_A` Audit (`7 \in Z_A`? — `computer-assisted (exact)`, `d2_ramified_za_audit.json`):**
   - **`exp206` (`cert_alphaq_c7sq_eq_10_exact_Q.json`):** Across all `11,210` rational dual entries (`Y1..Y4` [`1,600` each], `Z_a, Z_b` [`2,401` each], `lam_row` [`7`], `lam_sum` [`1`], `exact_max_coeff_p` [`1`]), **`max v_7 = 0` IDENTICALLY** (denominators contain primes `{2, 3, 5}` only, e.g. `10000 = 2^4 \cdot 5^4`, `240000 = 2^7 \cdot 3 \cdot 5^4`). Prime `7` appears *only* in `exact_const = -61241/61250` where `61250 = 1250 \cdot 7^2`, purely from $1/N = 1/7^2$ trace normalization!
   - **`exp211` (`cert_alphaq_c7cube_le_35_exact_Q_summary.json`):** Rounding denominators are `D_U = D_Y = 10^{11} = 2^{11}\cdot 5^{11}` (`v_7 = 0`).
   - **Verdict:** `7 \in Z_A` is **REFUTED as a structural invariant** on `exp206`/`exp211` (pure normalization artifact).
2. **$C_5^{*3}$ (`125×125`) Ramified $\mathbb{F}_5$ vs $\mathbb{F}_3$ & Exact Non-Circulant Local-Mask Pairing (`d2_ramified_za_audit.json`):**
   - Over $\mathbb{F}_5$ ($p-1 = 4 < 2n = 6$): exact polynomial fitting is **INFEASIBLE** at `deg <= 4` (`35` monoms, `rk 23 vs 24`) and `deg <= 5` (`53` monoms, `rk 26 vs 27`), and first **FEASIBLE** at `deg = 6` (`72` monoms, `rk 27 == 27`), where `(1-(u_1+2u_2)^4)(1-u_3^2)` achieves exact circulant rank **`15`** (refuting a degree-induced jump to `27`). Over $\mathbb{F}_3$, the `32` conjugacy orbits on $\mathbb{Z}_5^3$ have sizes `{1: 1, 4: 31}`, forcing every $\mathbb{F}_3$-circulant rank $\equiv 0, 1 \pmod 4$.
   - **Surviving Exact Non-Circulant Pairing (`proved` + verified):** For *every* (non-circulant) fitting $M$ of $\overline{C_p}^{*n}$ over $\mathbb{F}_p$ and the $n$-fold central Laplacian $L_n = \bigotimes_{i=1}^n (T_i - 2I + T_i^{-1})$, $(M L_n^\top)_{x,x} = (-2)^n \pmod p$ holds identically for every $x \in \mathbb{Z}_p^n$ (`4 mod 7` on all `49/49` vertices of a non-circulant rank-6 $\mathbb{F}_7$ fitting of $\overline{C_7}^{*2}$ and `2 mod 5` on all `125/125` vertices of `rk=15` $C_5^{*3}$, vs literal `0` in characteristic 2).

---

## 6. Full Opus 10-Gate Calibration Matrix (`G0–G10`)

| Gate | Requirement | Flagship #1 (`D2-M2''`: $\Phi_{P_3,\theta}$) | Co-Primary #2 (`D2-M1'`: $I_{C_q \mid Z}^{\neq 2}$ + `Ω-2`) | Diagnostic #3 (`D2-M3'`) |
| :--- | :--- | :--- | :--- | :--- |
| **G0** | Non-trivial all-$n$ implication for $\Theta(C_7)$ | **PASS (conditional on `L-D2-2`):** Any single exact $\zeta^\theta(g\cdot T) < \vartheta_7^m$ on $C_7^{\boxtimes m}$ proves $\Theta(C_7) < \vartheta(C_7)$ for ALL $n$. | **PASS (conditional on `L-D2-1`):** All-$n$ $\mu^{\mathbb{Q}}(\overline{C_7}) > 2.109916$ implies $\Theta(C_7) < \vartheta_7$. | **DIAGNOSTIC ONLY** (`7 in Z_A` & toy rank rise refuted). |
| **G1** | `W32.3` Window ($\Phi(\overline{C_7}) > 2.109916$) | **PASS:** All 5 $\theta$-slices pass (`3.087..3.719`; `0/6` sub-3 GIT-unstable supports fit $\overline{C_7}$). | **PASS:** Char-$\neq 2$ blocks Step 12's `<= 2.0907` char-2 collapse (`S_23, S_365` killed with `-1`). | **PASS:** Local-mask `(-2)^n != 0 mod 7` separates from char-2 `0`. |
| **G2** | Soundness (`C_5 >= sqrt(5)`, `C_5^4_kf`, `P_6 >= 3`, `H_8`) | **PASS:** Proved $\ge \alpha(G)$ (`Thm D2-2.0`); verified $C_5, P_6, H_8$; `0/6` sub-3 supports fit $C_5$. | **PASS:** $I_{C_q\mid Z}^{\neq 2} \ge 0$ holds over all $\operatorname{char} \neq 2$ (`0/600` violations). | **PASS:** $\mu^{\mathbb{F}_5}(C_5) = \sqrt{5}$ exact. |
| **G3** | Positive Control `G_27` (`< 9 = vartheta(G_27)`) | **PASS (PROVED CLOSED FORM):** $\Phi_{P_3,\theta}(G_{27}) \le 7^{1+\theta_2} < 9$ for $\theta_2 < 0.12915$ (`8.504 < 9` at `0.10`, `rec_err = 1.75e-14`). | **PASS:** $\operatorname{minrk}_{\mathbb{Q}}(G_{27}) = 7 < 9$. | **PASS:** $\operatorname{minrk}_{\mathbb{F}_7}(G_{27}) = 7 < 9$. |
| **G4** | Escapes `Bucket 16` ($\ge 3.5$ on $C_7$) | **OPEN / SHARPLY ISOLATED:** Product $P_3$ trapped (`Thm D2-2.2`); $(4,4,4)$ unstable supports blocked (`0/9`); must test higher-ambient-rank cores (`L-D2-2`). | **ESCAPES (OR-side):** Targets asymptotic char-0 OR-minrank $\mu^{\mathbb{Q}}(\overline{C_7}) \in (2.109916, 2.148004]$, which is NOT blocked by `Bucket 16` (strong-side $C_7 \ge 3.5$). | **N/A** (OR-side diagnostic). |
| **G5** | Escapes `H0` & Move 153 `Thms 2.1–2.2` | **PASS:** Non-zero $d=2$ leaf couplings $(c-1,c,c+1)$ explicitly break `H0` and `d_6=+1` tridiagonal wall. | **PASS (OR-side):** Exact non-border char-$\neq 2$ linear rank cuts break `Thm A2` (`O(\varepsilon)` border rank). | **PASS:** Exact mod-7 congruence has no $\varepsilon\to 0$ border limit. |
| **G6** | Exactness / Zero-Trust Verification | **PASS:** 50-digit `mpmath.iv` Gibbs duals + exact `rec_err = 1.75e-14` + positive-control calibrated support scans. | **PASS:** Exact integer/finite-field arithmetic (`F_2, F_3, F_7, F_16, F_81, F_2401, F_10007`) + `Cadical195` + `CLARABEL`/`SCS`. | **PASS:** Exact `Fraction` prime factorization + exact GF($p$) GE. |
| **G7** | Clean Retirement of Dead Ends | **PASS:** `Claw-host`/`Nilp_4`, product $P_3$ subrank floor (`Thm D2-2.2`), and $\mathrm{SL}_N^3$ semistable plateau documented. | **PASS:** Unweighted $q \ge 5$ counterexample and `deg<=4` SOS negative result reported transparently. | **PASS:** `7 in Z_A`, toy `C_5^{*3}` rank rise, and arbitrary-$v_a$ SPD retired cleanly. |
| **G8** | No Finite-$n$ Trophy Overclaim | **PASS:** All $m=1$ results tagged clearly; no premature $\Theta(C_7)$ claim. | **PASS:** `G_min` compression and `S_23`/`S_365` firings explicitly tagged `diagnostic` / finite-$n$. | **PASS:** Tagged `diagnostic`. |
| **G9** | Zero Contamination / Clean Hygiene | **PASS:** Exclusive `d2_*` files only; `CUDA_VISIBLE_DEVICES=""`; remote `wick` scratch deleted; zero `.pyc`/binaries. *(Note: `deg=4` SOS in `d2_parity_chirotope_audit.py` transiently peaked at `18.3 GiB` RSS in `SCS` before exiting cleanly — logged honestly and not re-run.)* | **PASS.** | **PASS** (`2.07s` local, single-threaded). |
| **G10** | Phase 2 Cross-Pollination Hooks | Ready for Door 4 neural falsifiers (searching higher-ambient-rank unstable $P_3$ supports on $C_5$ & $C_7$!) and Door 1 Branch A catalytic comparisons. | Conditioned $I_{C_q \mid Z}^{\neq 2}$ cuts ready for Door 4 SAT/LP search over $D_7^n$-symmetric char-$\neq 2$ polymatroid relaxations on $\overline{C_7}^{*n}$. | Local-mask bilinear identity `(M L_n^T)_xx = (-2)^n` available as lightweight algebraic filter. |

---

## 7. Recommended Phase 2 Priority Order for Door 2

1. **Priority 1 — Settle Open Problem `L-D2-2` (`D2-M2''` Higher-Ambient-Rank GIT-Unstable $P_3$-Fittings vs. Bucket-16 Extension):**
   First test on **$C_5$** (`5v`) whether *any* $(4,4,4)$ or $(4,5,4)$ GIT-unstable support with $\zeta^\theta(\Sigma) < 3.0$ (specifically $2.24 < \zeta^\theta < 2.95$) admits a $P_3$-fitting of $C_5$ (using Door 4 neural/differentiable support search + `CLARABEL` convex $\zeta^\theta$!).
   - If **YES** on $C_5$, immediately escalate to **$C_7$** with higher-ambient-rank $(5,5,5)$ / $(5,6,5)$ supports targeting $\zeta^\theta < 3.31767$ (and symmetry-seeded $m=2$ $C_7^{\boxtimes 2}$ cores targeting `< 11.0069`) — one certified witness breaks $\Theta(C_7) < \vartheta(C_7)$ for ALL $n$!
   - If **NO** even on $C_5$, pivot directly to proving the exact universal theorem $\Phi_{P_3, \theta}(G) \ge H_f^{\mathbb{C}}(G)$ (permanently settling the $P_3$ spectral-point lane and closing `Seam S3` for $P_3$!).
2. **Priority 2 — Lift Conditioned `Thm D2-1.1'` ($I_{C_q \mid Z}^{\neq 2}$) into Symmetric Polymatroid LPs on $\overline{C_7}^{*n}$ (`L-D2-1`):**
   Now that conditioned $I_{C_3 \mid Z}^{\neq 2}$ is proved to fire directly on Step 12's `S_23` (`-1` vs `+6`) and `S_365` (`-1`), deploy `I_{C_3 \mid Z}^{\neq 2}` and `I_{C_7 \mid Z}^{\neq 2}` cuts inside Moves 145–150's $D_7^n$-equivariant fractional-Haemers LP on $\overline{C_7}^{*2}$ and $\overline{C_7}^{*3}$ to test whether they push the char-$\neq 2$ polymatroid lower bound above the char-blind ceiling (`14/3` at $n=2$, and targeting $> 2.109916^n$ scaling).
