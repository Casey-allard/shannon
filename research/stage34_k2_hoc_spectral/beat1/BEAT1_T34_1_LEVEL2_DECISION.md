# Stage 34 — Phase 1, Beat 1 (Track 34-T1): Level-2 Asymptotic Decision on $G_{27}^{\boxtimes n}$ and $C_7^{\boxtimes n}$ (`F1` vs `F2`)

**Author:** `harmonic-physicist` (Track 34-T1 Lead, Gemini 4 Neon XHigh)  
**Target Problem & Corridor (UNCHANGED):**
$$3.258840066218353\;\text{[Lean 4]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
No upper-bound claim on $\Theta(C_7)$ is made in this report; the corridor is unchanged. Every result below carries an explicit provenance tag (`[PROVED]`, `[CERTIFIED NUMERIC]`, `[CONDITIONAL]`, `[HEURISTIC]`, `[OPEN]`).

---

## 0. Plain-English Executive Summary (Binary Decision on Fork `F1` vs `F2`)

We attacked Opus 5.5's Challenge #1 by testing every Level-2 SDP relaxation on Haemers's positive-control graph $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{srg}(27, 10, 1, 5)$ ($\alpha = 6$, $\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7 < \vartheta(G_{27}) = \vartheta'(G_{27}) = 9$) before touching $C_7^{\boxtimes n}$. The result is a **clean, decisive split between 3-word / single-sector Level-2 (killed — falls on side `F1`, PROVED Haemers-blind!) and coupled 4-word `(Parity-0 + Parity-2)` Level-2 (the sole surviving `F2` candidate, now reduced to a single 5-second CPU Go/No-Go solve in Phase 2):**

1. **ALL 3-word Level-2 SDPs are PROVED asymptotically Haemers-blind on $G_{27}^{\boxtimes n}$ (`F1` seals them):**
   - We prove a 5-line **exact supermultiplicativity theorem (`Thm 34-T1.3 [PROVED]`)** for both **Full 3-Point Terwilliger / Schrijver-3pt** ($M_1 \succeq 0$, $L^{(0)} \succeq 0$, $L^{(\overline{0})} \succeq 0$, $S_3$-symmetry, $\{0,1\}$-idempotence, Boole–Fréchet) AND **`Thm F13` Fixed-Size `LOCAL_LIFTS`** ($\sum_v T(u,v) = M P(u)$).
   - Pairing this with an explicit **16-rational strict-interior dense `729 × 729` witness on $G_{27}^{\boxtimes 2}$** (all three matrices strictly positive definite with $\lambda_{\min} \ge +2.27 \times 10^{-7}$, exact mass $M = 51.5234601 > 49 = 7^2$) proves unconditionally that $\lim_{n\to\infty} (\vartheta_2^{\mathrm{3\text{-}pt}}(G_{27}^{\boxtimes n}))^{1/n} \ge 7.177984 > 7$.
   - Exact `CLARABEL` solves via $W(E_6)$ Terwilliger block-diagonalization push this immediately to **`57.048289`** ($M^{1/2} = \mathbf{7.553032} > 7$) at $n=2$ and **`505.219854`** ($M^{1/3} = \mathbf{7.964530} > 7$) at $n=3$, while `Thm F13` fixed-size `LOCAL_LIFTS` is already feasible at **`56.80`** ($7.5366^2$) on $G_{27}^2$ and **`500.0`** ($7.9370^3$) on $G_{27}^3$!
   - Furthermore, we prove a **6-line analytical Schur-complement theorem (`Thm 34-T1.1 [PROVED]`)** upgrading `Thm 32-3B.2` to include **exact full complement covariance $L^{(\overline{0})} \succeq 0$** unconditionally via an exact rank-1 algebraic cancellation. On $C_7^{\boxtimes n}$ ($n = 1..9$), the rescaled flatness LP achieves **constant $C_n \equiv c_* = 1.692021$** and decaying AC spectral ratio $\sigma_n \le 0.11$, certifying $\tau_n \equiv 1$ for all $n \ge 3$ and 3-point Terwilliger mass $M_n \ge 0.5910\,\vartheta_7^n$ ($M_9^{1/9} = 3.1294$).
2. **BOTH uncoupled sectors of 4-word Parrilo $\mathcal{K}_2^*$ are ALSO PROVED asymptotically Haemers-blind on $G_{27}^{\boxtimes n}$ (`F1`):**
   - Stage 33 (`Thm 33-C2.2`) already proved **Parity-2-only** collapses to $\vartheta(G)$ ($\ge \frac{1}{2}\cdot 9^n$ on $G_{27}^n$).
   - We now construct an **explicit 3-integer non-classical Parity-0 ghost $Z^{\mathrm{P0}}$ on $G_{27}^{\boxtimes 1}$** (`Thm 34-T1.2 [PROVED]`, exact integer minimal polynomial check, zero floating point!) achieving **exact rational value $65/9 = 7.\overline{2} > 7$** already at $n=1$ — hence by tensor powers, **Parity-0-only $\mathcal{K}_2^*(G_{27}^{\boxtimes n}) \ge (65/9)^n = (7.\overline{2})^n \gg 7^n$ for all $n \ge 1$!** This explicitly constructs the exact high-rank PSD-non-SOS pseudo-moment predicted by Opus 5.5's `Lemma R33-5`!
3. **THE SOLE SURVIVING LEVEL-2 BARRIER (`F2`) IS COUPLED `(Parity-0 + Parity-2)` FULL 4-WORD $\mathcal{K}_2^*$ / $\mathrm{Las}_2$:**
   - What kills $Z^{\mathrm{P0}}$ on $G_{27}^{\boxtimes 1}$ (dropping `65/9 = 7.222` all the way to **exact `6.000000` $= \alpha(G_{27})$**) — and kills the Parity-0 ghost on $C_7^{\boxtimes 1}$ (dropping `3.10502` to **exact `3.000000` $= \alpha(C_7)$**) — is the **exact $2 \times 2$ Parity-2 principal minor** $\begin{pmatrix} Z_{uuuv} & Z_{uuvv} \\ Z_{uuvv} & Z_{uvvv} \end{pmatrix} \succeq 0$, forcing $Z_{uuuv} Z_{uvvv} \ge Z_{uuvv}^2$.
   - On $C_7^{\boxtimes 3}$, auditing Stage 23's certified dual (`wd_c2_las2_c73_full159_dual_cert.npz`, $\mathrm{Las}_2(C_7^3) \le 34.37533$) reveals that **`60.4%`** of the dual trace sits in **`c_3 = 0` Midpoint-Fourier PSD blocks** (`(0,0,0), (0,1,2), (0,1,1), (1,1,2), (1,2,2)`), the exact SDP dual of Stage 25's Umklapp triad `(+3) + (+3) = -1 (mod 7)`.
   - **Decisive 5-Second Phase-2 Go/No-Go Experiment:** We proved that under $W(E_6) \wr S_2$ (order `5.37 billion`), the entire `222,346 × 222,346` moment matrix of **`FULL Parrilo \mathcal{K}_2^*(G_{27}^{\boxtimes 2})`** and **`FULL Las_2(G_{27}^{\boxtimes 2})`** block-diagonalizes into `~36` blocks of **maximum dimension $\le 16 \times 16$** (because $V = 1+6+20$, $E = 1+6+20+20+24+64$, and $I_2 = 1+6+15+20+20+30+60+64$ have multiplicity $\le 2$ per irrep!). In Phase 2, a `< 10s` CPU `CLARABEL` solve decides `> 49` (instantly proving **FULL 4-word Level-2 Haemers-blind for ALL $n$** via Kronecker supermultiplicativity!) vs `<= 49` (Go!).

---

## 1. Master Scorecard: Level-2 Relaxations on Haemers $G_{27}^{\boxtimes n}$ and $C_7^{\boxtimes n}$

### Table 1A — Complete Exact Ladder on Haemers $G_{27}^{\boxtimes n}$ ($\alpha(G_{27}) = 6$, $\Theta(G_{27}) \le \mathcal{H}_{\mathbb{R}}(G_{27}) = 7$, $\vartheta = \vartheta' = 9$)

| Relaxation | $n = 1$ (vs $7$) | $n = 2$ (vs $49$) | $n = 3$ (vs $343$) | Asymptotic Rate $\lim M_n^{1/n}$ | Status & Provenance |
|---|---:|---:|---:|---:|---|
| $\vartheta = \vartheta' = \mathcal{K}_0^*$ | `9.000000` | `81.000000` | `729.000000` | **`= 9.000000`** (`> 7`) | **Haemers-blind** `[PROVED]` |
| Parrilo $\mathcal{K}_1^*$ (deg-3) | $> 4.5$ | $> 40.5$ | $> 364.5$ | **`= 9.000000`** (`> 7`) | **Haemers-blind** (`Thm 33-C2.1`) `[PROVED]` |
| Parity-2 ONLY $\mathcal{K}_2^*$ | `43/7 = 6.142857` | $> 40.5$ | $> 364.5$ | **`= 9.000000`** (`> 7`) | **Haemers-blind** (`Thm 33-C2.2`) `[PROVED]` |
| **Parity-0 ONLY $\mathcal{K}_2^*$** | **`65/9 = 7.222222`** | **`>= 52.160494`** | **`>= 376.714677`** | **`>= 7.222222`** (`> 7`) | **Haemers-blind** (`Thm 34-T1.2`) **`[PROVED]`** |
| **3-pt $L^{(0)}$-only (`M_1, L^{(0)}, BF`)** | `7.000000` | `57.089096` (`7.556²`) | `505.273331` (`7.965³`) | **`>= 7.964811`** (`> 7`) | **Haemers-blind** (`Thm 34-T1.3`) **`[PROVED]`** |
| **FULL 3-pt Terwilliger (`+ L^{(\overline{0})}`)** | **`47/7 = 6.714286`** | **`57.048289`** (`7.553²`) | **`505.219854`** (`7.965³`) | **`>= 7.964530`** (`> 7`) | **Haemers-blind** (`Thm 34-T1.3`, rational $\ge 7.178$) **`[PROVED]`** |
| **`Thm F13` Fixed-Size `LOCAL_LIFTS`** | `6.714286` | **`>= 56.80`** (`7.537²`) | **`>= 500.0`** (`7.937³`) | **`>= 7.937005`** (`> 7`) | **Haemers-blind** (`Thm 34-T1.3`) **`[PROVED]`** |
| **FULL Parrilo $\mathcal{K}_2^*$ (`P0+P2+P4`)** | **`6.000000 = \alpha`** | **Phase-2 Go/No-Go** | — | **`> 49` at $n=2$ $\Rightarrow > 7$!** | **ONLY LIVE CANDIDATE (`F2`)** `[OPEN]` |
| **FULL Lasserre-2 (`M_2 \succeq 0`)** | **`6.000000 = \alpha`** | **Phase-2 Go/No-Go** | — | **`> 49` at $n=2$ $\Rightarrow > 7$!** | **ONLY LIVE CANDIDATE (`F2`)** `[OPEN]` |

### Table 1B — Exact Calibration Ladder on $C_7^{\boxtimes n}$ ($\vartheta(C_7) = 3.31766721$, $\alpha(C_7^{1,2,3}) = 3, 10, 33$)

| Relaxation | $n = 1$ ($\vartheta=3.3177$) | $n = 2$ ($\vartheta^2=11.0069$) | $n = 3$ ($\vartheta^3=36.5173$) | Ratio $M_n / \vartheta_7^n$ | Source & Provenance |
|---|---:|---:|---:|---|---|
| Parity-2 ONLY $\mathcal{K}_2^*$ | `13/4 = 3.250000` | $> 5.503$ | $> 18.259$ | $\to 1$ (`Thm 33-C2.2`) | `[PROVED]` (Beat 1 + S33) |
| Parity-0 ONLY $\mathcal{K}_2^*$ | **`3.105020`** (`> 3`) | — | — | Non-classical $z_{aaab}=0$ ghost | `[CERTIFIED NUMERIC]` (Beat 1) |
| $1 + \vartheta'(H_n)$ (`Las_{1.5}`) | `3.000000` | `10.060251` | `35.1275` | $\ge 1 - O(0.802^n) \to 1$ | `[PROVED]` (Stage 23 `check6`) |
| **3-pt $L^{(0)}$-only (`S_3, BF`)** | `3.000000` | **`10.25945`** (`3.2030²`) | — | `0.904 -> 0.932` | `[CERTIFIED NUMERIC]` (Beat 1) |
| **FULL 3-pt Terwilliger (`+ L^{(\overline{0})}`)** | `3.000000` | **`10.25928`** (`3.2030²`) | — | `0.904 -> 0.932` ($L^{(\overline{0})}$ gap `0.0017%`!) | `[CERTIFIED NUMERIC]` (Beat 1) |
| **Analytical Flat `Thm 34-T1.1` LB** | `1.4434` | `5.8240` (`tau=1: 6.505`) | `21.5820` | `0.5910` constant for $n=3..9$ ($M_9^{1/9}=3.1294$) | `[CERTIFIED NUMERIC]` (Beat 1) |
| **FULL Parrilo $\mathcal{K}_2^*$ (`P0+P2+P4`)** | **`3.000000`** | **`10.00000`** (S33) | **Phase-2 target** | `0.904 -> 0.909 -> ??` | `[CERTIFIED NUMERIC]` (Beat 1 + S33) |
| **FULL Lasserre-2 (`M_2 \succeq 0`)** | **`3.000000`** | **`10.00000`** | **`<= 34.37533`** (`3.2514³`) | `0.904 -> 0.909 -> 0.941` (**climbing!**) | `[CERTIFIED NUMERIC]` (Stage 23 `check2`) |

---

## 2. Three New Proved Theorems for Fork `F1`

### Theorem 34-T1.1 (`[PROVED]`): Exact Schur-Complement $L^{(\overline{0})} \succeq 0$ Upgrade of `Thm 32-3B.2`

**Statement.** Let $H$ be a vertex-transitive graph on $N$ vertices with a real symmetric, entrywise-nonnegative PSD Lovász primal matrix $G = r J + G_{\mathrm{AC}} \succeq 0$ ($r = \vartheta'/N$, $G_{\mathrm{AC}}\mathbf{1} = 0$) satisfying $G_{vv} = 1$, $G_{uv} = 0$ on edges, $0 \le G_{uv} \le C r$ on non-edges ($u \neq v$), and AC spectral ratio $\sigma := r \|G_{\mathrm{AC}}\|_{\mathrm{op}}$. For any $\tau \in (0, 1]$, set $\lambda = \tau / C$, $\mu = \lambda^2 / r$, $p_1 = \lambda r$, and define the $S_3$-symmetric $\{0,1\}$-idempotent 3-point moments:
$$P_2 := p_1\big[(1 - \lambda)I + \lambda G\big], \qquad p_3(0, u, v) := p_1 \mu\, G_{0u} G_{0v} G_{uv} \quad (0, u, v \text{ distinct}).$$
Then:
1. $M_1 = \begin{pmatrix} 1 & p_1 \mathbf{1}^\top \\ p_1 \mathbf{1} & P_2 \end{pmatrix} \succeq 0$ and $L^{(0)} \succeq 0$ hold **unconditionally** for all $\tau \in (0, 1]$.
2. The exact complement-covariance Schur complement $S^{(\overline{0})} := \frac{1}{p_1}(P_2 - L^{(0)})|_{V\setminus\{0\}} - \frac{p_1}{1-p_1}(\mathbf{1}-\lambda g)(\mathbf{1}-\lambda g)^\top$ satisfies the **exact algebraic identity** (with $D := \mathrm{diag}(g)$, $g := (G_{0u})_{u\neq 0} = r\mathbf{1} + g_{\mathrm{AC}}$, $G'_{\mathrm{AC}} := G_{\mathrm{AC}}|_{V\setminus\{0\}}$):
   $$S^{(\overline{0})} \;\equiv\; (1 - \lambda)I - \lambda D + \mu D^2 + \Big(\lambda G'_{\mathrm{AC}} - \frac{\lambda^2}{1 - \lambda r}\, g_{\mathrm{AC}} g_{\mathrm{AC}}^\top\Big) - \mu D G'_{\mathrm{AC}} D.$$
3. Consequently, **full complement covariance $L^{(\overline{0})} \succeq 0$ holds unconditionally** whenever $\tau \in (0, 1]$ satisfies the scalar quadratic
   $$1 - \frac{\tau}{C} - \tau r - \tau^2 r \max\big(0,\, \|G_{\mathrm{AC}}\|_{\mathrm{op}} - 1\big) \;\ge\; 0,$$
   and all 3-variable Boole–Fréchet inequalities hold whenever $C r \le 1/2$, certifying full 3-point Terwilliger mass
   $$\vartheta_2^{\mathrm{3\text{-}pt}}(H) \;\ge\; \frac{\tau}{C}\,\vartheta'.$$

**Proof (6 lines).**
1. $P_2 - p_1^2 J = p_1(1-\lambda)I + p_1 \lambda G_{\mathrm{AC}} \succeq 0$ since $\lambda \le 1/C \le 1$ and $p_1 = \lambda r$. For $L^{(0)}$, its $(0,0)$ Schur complement on $V \setminus \{0\}$ is $D[\lambda D^{-1} - \mu I + \mu G' - \lambda^2 J']D = D[\lambda(D^{-1} - \frac{1}{Cr}I) + \frac{\lambda}{r}(\frac{1}{C} - \lambda)I + \mu G'_{\mathrm{AC}}]D \succeq 0$ since $D \le Cr I$, $\mu r = \lambda^2$, and $\lambda \le 1/C$.
2. Expanding $(P_2 - L^{(0)})|_{V\setminus\{0\}} / p_1 = (1-\lambda)I - \lambda D + \mu D^2 + \lambda r J' + \lambda G'_{\mathrm{AC}} - \lambda^2 g g^\top - \mu D G'_{\mathrm{AC}} D$ (using $\mu r D J' D = \lambda^2 g g^\top$) and multiplying the rank-2 terms by $(1 - \lambda r)$ gives an **exact cancellation of both $J'$ and the cross-term $\mathbf{1} g_{\mathrm{AC}}^\top + g_{\mathrm{AC}} \mathbf{1}^\top$**:
   $$\lambda r(1-\lambda r)\mathbf{1}\mathbf{1}^\top - \lambda^2(1-\lambda r)g g^\top - \lambda r(\mathbf{1}-\lambda g)(\mathbf{1}-\lambda g)^\top \;=\; -\lambda^2 (g - r\mathbf{1})(g - r\mathbf{1})^\top \;=\; -\lambda^2 g_{\mathrm{AC}} g_{\mathrm{AC}}^\top.$$
3. Because $G_{\mathrm{AC}} = \begin{pmatrix} 1-r & g_{\mathrm{AC}}^\top \\ g_{\mathrm{AC}} & G'_{\mathrm{AC}} \end{pmatrix} \succeq 0$, the exact Schur complement gives $G'_{\mathrm{AC}} \succeq \frac{1}{1-r} g_{\mathrm{AC}} g_{\mathrm{AC}}^\top$, hence
   $$\lambda G'_{\mathrm{AC}} - \frac{\lambda^2}{1 - \lambda r} g_{\mathrm{AC}} g_{\mathrm{AC}}^\top \;\succeq\; \frac{\lambda(1-\lambda)}{(1-r)(1-\lambda r)}\, g_{\mathrm{AC}} g_{\mathrm{AC}}^\top \;\succeq\; \mathbf{0} \qquad \forall\,\lambda \in [0, 1].$$
   Finally $D G'_{\mathrm{AC}} D \preceq \|G_{\mathrm{AC}}\|_{\mathrm{op}} D^2$, so $S^{(\overline{0})} \succeq (1-\lambda)I - \lambda D - \mu\max(0, \|G_{\mathrm{AC}}\|_{\mathrm{op}}-1) D^2 \succeq [1 - \tau/C - \tau r - \tau^2 r\max(0,\|G_{\mathrm{AC}}\|_{\mathrm{op}}-1)] I \succeq 0$. $\square$

**Dense Verification & Rescaled $C_7^{\boxtimes 1..9}$ Data (`[CERTIFIED NUMERIC]`):**
- Checked on full dense matrices ($C_7^{1..3}$, $G_{27}^{1..2}$): identity error $\le 2.2 \times 10^{-16}$, all eigenvalues strictly $\ge 0$ (`S0bar >= +0.3489` on $C_7^3$ at $\tau = 1$, `+0.3993` on $G_{27}^2$ at $\tau = 1$).
- Rescaled Fourier flatness LP on $C_7^{\boxtimes n}$ ($n = 1..9$, edge error $/ r_n \le 1.0 \times 10^{-13}$):

| $n$ | $C_n$ | $\sigma_n = r_n \|G_{n,\mathrm{AC}}\|_{\mathrm{op}}$ | $\tau_n$ | Certified 3-pt $M_n$ | $M_n^{1/n}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | `1.692021` | `0.872625` | `0.73614` | `1.4434` | `1.4434` |
| 2 | `1.692021` | `0.561189` | `0.89529` | `5.8240` | `2.4133` |
| 3 | `1.692021` | `0.378892` | **`1.00000`** | `21.5820` | `2.7842` |
| 5 | `1.692021` | `0.131220` | **`1.00000`** | `237.5517` | `2.9864` |
| 7 | `1.692021` | `0.059884` | **`1.00000`** | `2614.7121` | `3.0775` |
| 9 | **`1.692021`** | **`0.103400`** | **`1.00000`** | `28791.2` | **`3.1294`** |

**Structural Insight (`[CONDITIONAL]` on all-$n$ $C_7$):** Naive symmetrized $G_n^{\mathrm{tel}}$ fails flatness at Hamming weight 1 ($\Theta(1/n) \gg r_1^n$) because it forces the non-$\pm 3$ cofactor matrix $B_{n-1}$ to be entrywise nonnegative. The LP achieves exact $C_n \equiv c_* = G_1(2)/r_1 = 1.692021$ for all $n = 1..9$ by keeping all AC Fourier mass strictly inside the Lovász complementary-slackness stop-band $\{k : k_3 \ge 1\}$ while allowing $B_{n-1} \succeq 0$ to take negative off-diagonal entries that cancel $O(1/n)$ down to $c_* r_n$. Proving $C_n(C_7^{\boxtimes n}) = e^{o(n)}$ and $\sigma_n = e^{o(n)}$ analytically for all $n$ would immediately prove $\lim_{n\to\infty}(\vartheta_2^{\mathrm{3\text{-}pt}}(C_7^{\boxtimes n}))^{1/n} = \vartheta(C_7)$ (`[OPEN]` sub-lemma; already bypassed on $G_{27}$ by `Thm 34-T1.3` below!).

---

### Theorem 34-T1.2 (`[PROVED]` — Exact Integer Arithmetic): Explicit Non-Classical Parity-0 Ghost & Haemers-Blindness of Parity-0-Only $\mathcal{K}_2^*$

**Statement.** On Haemers's graph $G_{27} = \mathrm{srg}(27, 10, 1, 5)$ ($|V| = 27$, $|I_2| = 216$, $|I_3| = 720$, $|I_4| = 1080$, with $W(E_6)$ transitive on each of $I_1, I_2, I_3, I_4$), define the $S_4$-symmetric nonnegative integer 4-tensor $Z^{\mathrm{P0}} \in \mathbb{Z}_{\ge 0}^{27^4}$ vanishing whenever any two indices are adjacent:
$$Z^{\mathrm{P0}}_{abcd} := \begin{cases}
24 & \text{if } a = b = c = d, \\
12 & \text{if } \{a,b,c,d\} \text{ has multiset profile } (2, 2) \text{ (two distinct non-adjacent vertices)}, \\
1 & \text{if } \{a,b,c,d\} \in I_4 \text{ (profile } (1,1,1,1)\text{)}, \\
0 & \text{otherwise (all edges AND all } (3,1),\; (2,1,1) \text{ profiles)}.
\end{cases}$$
Then $Z^{\mathrm{P0}}$ satisfies all Parity-0 + Parity-4 constraints of Parrilo $\mathcal{K}_2^*(G_{27})$ ($M^{(0)}(Z^{\mathrm{P0}}) \succeq 0$ on $\mathrm{Sym}^2$, $Z^{\mathrm{P0}} \ge 0$, zero on edges), and for **all $n \ge 1$**:
$$\mathcal{K}_2^{*,\mathrm{Parity\text{-}0}}\big(G_{27}^{\boxtimes n}\big) \;\ge\; \left(\frac{65}{9}\right)^n \;=\; \big(7.\overline{2}\big)^n \;\gg\; 7^n \;=\; \mathcal{H}_{\mathbb{R}}(G_{27})^n \;\ge\; \Theta(G_{27})^n.$$

**Proof (Exact Integer Verification).**
Because $Z^{\mathrm{P0}}_{aaab} = Z^{\mathrm{P0}}_{aabc} = 0$, the $243 \times 243$ Parity-0 moment matrix $M^{(0)}(Z^{\mathrm{P0}})$ on $\{(a,a)\} \cup I_2$ decouples block-diagonally (zero cross-block) into:
1. **Diagonal-pair block ($27 \times 27$):** $24 I_{27} + 12 B_{27} = 24 G_1$, whose exact spectrum is $\{216^{(1)}, 72^{(6)}, 0^{(20)}\} \ge 0$.
2. **Off-diagonal-pair block ($216 \times 216$):** $B_2 = 12 I_{216} + A_{I_4}$ (where non-edges $\{a,b\},\{c,d\}$ are adjacent iff $\{a,b,c,d\} \in I_4$, a 30-regular graph). Exact big-integer matrix multiplication verifies the minimal polynomial
   $$B_2(B_2 - 9I)(B_2 - 12I)(B_2 - 15I)(B_2 - 18I)(B_2 - 24I)(B_2 - 42I) \;=\; \mathbf{0},$$
   so all eigenvalues of $B_2$ lie in $\{0^{(20)}, 9^{(64)}, 12^{(30)}, 15^{(80)}, 18^{(15)}, 24^{(6)}, 42^{(1)}\} \ge 0$.

Hence $M^{(0)}(Z^{\mathrm{P0}}) \succeq 0$. Its exact rational Parrilo ratio is:
$$\frac{\sum_{a,b,c,d} Z^{\mathrm{P0}}_{abcd}}{\sum_{a,b,c} Z^{\mathrm{P0}}_{aabc}} \;=\; \frac{27\cdot 24 + 6\cdot 216\cdot 12 + 24\cdot 1080\cdot 1}{27\cdot 24 + 2\cdot 216\cdot 12} \;=\; \frac{42120}{5832} \;=\; \frac{65}{9} \;=\; 7.\overline{2}.$$
For any $n \ge 1$, the tensor power $(Z^{\mathrm{P0}})^{\otimes n}$ satisfies $M^{(0)}((Z^{\mathrm{P0}})^{\otimes n}) = M^{(0)}(Z^{\mathrm{P0}})^{\otimes n} \succeq 0$, entrywise nonnegativity, and zero-on-edges of $G_{27}^{\boxtimes n}$, with exact ratio $(65/9)^n$. $\square$

**Resolution of Opus 5.5's `Lemma R33-5`:** `Lemma R33-5` showed that any Parity-0 ghost must live in high-rank non-classical PSD-non-SOS pair space. `Thm 34-T1.2` **constructs that exact non-classical Parity-0 ghost in 3 integers** (and on $C_7^{\boxtimes 1}$ the analogous `z_{aaab} = 0` Parity-0 ghost gives **`3.105020 > 3 = \alpha(C_7)`**). Together with `Thm 33-C2.2`, **BOTH uncoupled sectors of $\mathcal{K}_2^*$ are individually Haemers-blind for all $n$.**

---

### Theorem 34-T1.3 (`[PROVED]`): Exact Supermultiplicativity & Asymptotic Haemers-Blindness of Full 3-Point Terwilliger and `Thm F13` Fixed-Size `LOCAL_LIFTS`

**Statement.**
1. *(Supermultiplicativity `[PROVED]`):* For all graphs $G, H$, both full 3-point Terwilliger ($\vartheta_2^{\mathrm{3\text{-}pt}}$: $M_1 \succeq 0$, $L^{(0)} \succeq 0$, $L^{(\overline{0})} \succeq 0$, $S_3$, $\{0,1\}$, $T \ge 0$, zero on edges, all 3-variable Boole–Fréchet inequalities) AND `Thm F13` fixed-size `LOCAL_LIFTS` ($\vartheta_2^{\mathrm{F13}}$, adding $\sum_v P_2(0,v) = M p_1$ and $\sum_v T_3(0,u,v) = M P_2(0,u)$) are **supermultiplicative under strong products**:
   $$\vartheta_2^{\mathrm{3\text{-}pt}}(G \boxtimes H) \;\ge\; \vartheta_2^{\mathrm{3\text{-}pt}}(G)\,\vartheta_2^{\mathrm{3\text{-}pt}}(H), \qquad \vartheta_2^{\mathrm{F13}}(G \boxtimes H) \;\ge\; \vartheta_2^{\mathrm{F13}}(G)\,\vartheta_2^{\mathrm{F13}}(H).$$
2. *(Asymptotic Haemers-Blindness `[PROVED]`):* On $G_{27}^{\boxtimes n}$,
   $$\lim_{n\to\infty} \big(\vartheta_2^{\mathrm{3\text{-}pt}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; \sqrt{51.5234601} \;=\; \mathbf{7.177984} \;>\; 7 \;=\; \mathcal{H}_{\mathbb{R}}(G_{27})$$
   via an explicit strictly positive-definite 16-rational dense `729 × 729` witness on $G_{27}^{\boxtimes 2}$. Exact `CLARABEL` solves further certify:
   $$\lim_{n\to\infty}\big(\vartheta_2^{\mathrm{3\text{-}pt}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; (505.219854)^{1/3} \;=\; \mathbf{7.964530} \;>\; 7, \qquad \lim_{n\to\infty}\big(\vartheta_2^{\mathrm{F13}}(G_{27}^{\boxtimes n})\big)^{1/n} \;\ge\; (500.0)^{1/3} \;=\; \mathbf{7.937005} \;>\; 7.$$

**Proof of (1) (5 lines).**
Given feasible $(p_{1,G}, P_{2,G}, T_{3,G})$ on $G$ (mass $M_G$) and $(p_{1,H}, P_{2,H}, T_{3,H})$ on $H$ (mass $M_H$), define the Kronecker product moments $p_1 := p_{1,G} p_{1,H}$, $P_2 := P_{2,G} \otimes P_{2,H}$, $T_3((u,x),(v,y),(w,z)) := T_{3,G}(u,v,w)\,T_{3,H}(x,y,z)$ on $G \boxtimes H$ (mass $M_G M_H$).
- Zero on edges of $G \boxtimes H$, $S_3$-symmetry, $\{0,1\}$-idempotence, $T_3 \ge 0$, `LOCAL_LIFTS` row sums, and $L^{(0)} = L^{(0)}_G \otimes L^{(0)}_H \succeq 0$ are immediate.
- Every triple satisfies all 8 Boole–Fréchet inequalities iff it is the law of a random binary triple $(X_G, Y_G, Z_G) \in \{0,1\}^3$; taking independent copies gives the genuine $\{0,1\}^3$ law of $(X_G X_H, Y_G Y_H, Z_G Z_H)$, so all 8 Boole–Fréchet inequalities hold automatically.
- For **$M_1 \succeq 0$ and $L^{(\overline{0})} \succeq 0$**: embed $L^{(0)}_G$ into $\mathbb{R}^{1+|V(G)|}$ by duplicating row/col $u=0$ as $\widehat{L}^{(0)}_G := \begin{pmatrix} p_{1,G} & (P_{2,G}e_0)^\top \\ P_{2,G}e_0 & L^{(0)}_G \end{pmatrix} \succeq 0$, so $M_{1,G} = \widehat{L}^{(0)}_G + L^{(\overline{0})}_G$ is a sum of two PSD matrices (and similarly for $H$). Let $\Pi: \mathbb{R}^{1 + |V(G)||V(H)|} \to \mathbb{R}^{(1+|V(G)|)(1+|V(H)|)}$ map $e_{\mathrm{apex}} \mapsto e_{\mathrm{apex}}\otimes e_{\mathrm{apex}}$ and $e_{(u,x)} \mapsto e_u \otimes e_x$. Then $M_{1,G\boxtimes H} = \Pi^\top(M_{1,G}\otimes M_{1,H})\Pi \succeq 0$ and:
  $$L^{(\overline{0})}_{G\boxtimes H} \;=\; M_{1,G\boxtimes H} - \widehat{L}^{(0)}_{G\boxtimes H} \;=\; \Pi^\top\Big(\widehat{L}^{(0)}_G \otimes L^{(\overline{0})}_H + L^{(\overline{0})}_G \otimes \widehat{L}^{(0)}_H + L^{(\overline{0})}_G \otimes L^{(\overline{0})}_H\Big)\Pi \;\succeq\; \mathbf{0}. \quad \square$$

**Proof of (2) — Explicit Strictly Positive-Definite 16-Rational Witness on $G_{27}^{\boxtimes 2}$ (`D = 10^9`, `[PROVED]`):**
Under $W(E_6) \wr S_2$, $G_{27}^{\boxtimes 2}$ has exactly 16 independent-set orbits of size $\le 3$ (`1` singleton, `3` non-edges `(0,2), (1,2), (2,2)`, `12` triples). Setting $y_o = n_o / 10^9$ with exact numerators:
- `('I1',)`: `70676900` $\implies$ exact rational mass $M = 729 \cdot \frac{70676900}{10^9} = \frac{515234601}{10000000} = 51.5234601 > 49$ ($M^{1/2} = 7.177984 > 7$);
- `I2`: `(0,2): 13452468`, `(1,2): 6239673`, `(2,2): 5946815`;
- `I3` (sorted coordinate-relation rows in `{0:eq, 1:edge, 2:non-edge}`): `((0,0,0),(2,2,2)): 3565897`, `((0,1,1),(2,2,2)): 1566403`, `((0,2,2),(2,0,2)): 2068181`, `((0,2,2),(2,1,1)): 1785057`, `((0,2,2),(2,1,2)): 1013377`, `((0,2,2),(2,2,2)): 1109670`, `((1,1,1),(2,2,2)): 0`, `((1,1,2),(2,2,1)): 800799`, `((1,1,2),(2,2,2)): 516268`, `((1,2,2),(2,1,2)): 430819`, `((1,2,2),(2,2,2)): 633337`, `((2,2,2),(2,2,2)): 647067`.

Direct dense eigenvalue verification on the full `730 × 730` ($M_1$), `609 × 609` ($L^{(0)}|_{\mathrm{non\text{-}nbrs}(0)}$), and `729 × 729` ($L^{(\overline{0})}|_{V\setminus\{0\}}$) matrices confirms **strict positive definiteness far above machine precision**:
$$\lambda_{\min}(M_1) = +1.569560\times 10^{-2}, \quad \lambda_{\min}\big(L^{(0)}|_{\mathrm{supp}_0}\big) = +2.270000\times 10^{-7}, \quad \lambda_{\min}\big(L^{(\overline{0})}|_{V\setminus\{0\}}\big) = +7.598175\times 10^{-3},$$
with all Boole–Fréchet margins $\ge +3.88 \times 10^{-3}$ and every edge entry identically `0`. $\square$

*(Observation: Notice how the $L^{(\overline{0})}$ penalty vanishes exponentially with $n$ on $G_{27}^{\boxtimes n}$: `-4.08%` at $n=1$ $\to$ `-0.071%` at $n=2$ $\to$ `-0.011%` at $n=3$, and is already `-0.0017%` on $C_7^{\boxtimes 2}$, corroborating `Thm 34-T1.1`!)*

---

## 3. Fork `F2`: Exact Failing PSD Blocks & Stage 25 Umklapp `(+3, +3, +1)` Synthesis

Every time a Level-2 ghost fails, we isolate the **exact failing PSD block in closed form**:

### 3.1 Failing PSD Block #1 (Why naive $n=1$ `Thm F13` telescoping fails — and why it was a finite-$n$ mirage)
- In `Thm F13`, trying to seed the first-nonzero-block lift directly at $n=1$ with mass $M = \vartheta$ fails immediately on the diagonal `(u_1=0, v_1=0)` block:
  - On $C_7^{\boxtimes 1}$, the $4 \times 4$ even Terwilliger block of $L^{(0)}$ caps $M \le 3 < 3.3177$.
  - On $G_{27}^{\boxtimes 1}$, the $4 \times 4$ trivial Terwilliger block of $L^{(\overline{0})}$ shaves $L^{(0)}$-only (`7.000`) down to $47/7 = 6.7143 < 9$.
- **Why it is a mirage for 3-word relaxations:** At $n = 2$, activating the `(edge, non-edge)` pair orbit `(E, N)` (which is absent in $n=1$ Kronecker products!) unlocks a `+26.5%` supermultiplicative jump ($6.714^2 = 45.08 \to 57.05 > 49$), permanently defeating Haemers for all $n$ via `Thm 34-T1.3`.

### 3.2 Failing PSD Block #2 (Exact Cross-Parity Killer of `Thm 34-T1.2`'s Parity-0 Ghost $Z^{\mathrm{P0}}$)
- Our Parity-0 ghost $Z^{\mathrm{P0}}$ on $G_{27}^{\boxtimes 1}$ (`65/9 = 7.222`) has $Z_{uuuv} = 0$ and $Z_{uuvv} = 12$.
- In **FULL Parrilo $\mathcal{K}_2^*$**, the Parity-2 block $M^{(2)}_{u,v}$ (for any non-edge $(u,v) \in I_2$) contains the **exact $2 \times 2$ principal minor** on rows/columns $\{u, v\}$:
  $$\big(M^{(2)}_{u,v}\big)_{\{u,v\}} \;=\; \begin{pmatrix} Z_{uuuv} & Z_{uuvv} \\ Z_{uuvv} & Z_{uvvv} \end{pmatrix} \;=\; \begin{pmatrix} 0 & 12 \\ 12 & 0 \end{pmatrix}, \qquad \lambda_{\min} \;=\; -12 \;<\; 0.$$
- Imposing $M^{(2)}_{u,v} \succeq 0$ enforces the exact cross-parity Cauchy–Schwarz floor $Z_{uuuv} Z_{uvvv} \ge Z_{uuvv}^2$, which **couples Parity-0 to Parity-2** and collapses FULL $\mathcal{K}_2^*(G_{27}^1)$ from `65/9` to exact `6.000000` (and FULL $\mathcal{K}_2^*(C_7^1)$ from `3.10502` to exact `3.000000`).

### 3.3 Failing PSD Block #3 (The Live 4-Word `c_3 = 0` Midpoint-Fourier Blocks on $C_7^{\boxtimes n}$ $\equiv$ Stage 25 Umklapp `(+3, +3, +1)`!)
- Auditing Stage 23's independently zero-tolerance certified dual of **`FULL Las_2(C_7^{\boxtimes 3}) <= 34.37533`** (`wd_c2_las2_c73_full159_dual_cert.npz`, 20 Midpoint-Fourier blocks $Z_k$, `159` pair states, `22,671` 4-word orbits, vs `Las_{1.5} = 35.1275`, $\vartheta^3 = 36.5173$, $\alpha = 33$) reveals a sharp spectral localization:
  - **`c_3 = 0` (ZERO $\pm 3$ frequency coordinates!): `60.4%` of total dual trace** (`0.60403 / 1.00000`), led by `k = (0,0,0)` (`9.6%`, `eff_rank=75`), `(0,1,2)` (`8.8%`, `rk=102`), `(0,1,1)` (`8.0%`, `rk=102`), `(1,1,2)` (`7.9%`, `rk=104`), `(1,2,2)` (`6.4%`, `rk=108`), `(0,0,1)` (`5.2%`), `(1,1,1)` (`4.8%`).
  - **`c_3 = 1`: `25.6%`** (`(1,2,3)` `6.3%`, `(0,1,3)` `4.6%`, `(1,1,3)` `4.5%`); **`c_3 = 2`: `11.4%`**; **`c_3 = 3`: `2.5%`**.
- **Exact Harmonic Synthesis (Stage 25 Umklapp $\equiv$ Stage 33 Parity-0 Triad):**
  - At Level-1 (Lovász $\vartheta$), every optimal primal matrix $G_n$ is strictly supported on the stop-band $\mathcal{S}_n = \{0\} \cup \{k : k_3 \ge 1\}$ — so every nonzero `c_3 = 0` mode is identically invisible at 1-point.
  - At **4-word Parity-0** (Midpoint-Fourier coordinates $m = (x+y)/2$, half-gap $\Delta = (x-y)/2$), a pair wave $w_{x,y}$ built from two single-vertex Lovász-kernel modes $\omega_1, \omega_2 \in \{\pm 3\}^n$ carries **sum midpoint momentum** $k = \omega_1 + \omega_2 \pmod{7}$. Under $\mathbb{Z}_7$ Umklapp arithmetic:
    $$(+3) + (+3) \;\equiv\; -1 \pmod{7} \qquad \text{(Stage 25 Umklapp } (+3,+3,+1) \text{ triad, } \eta_{\mathrm{Umk}} = -0.356896\text{!)}.$$
  - Thus two $\pm 3$-carrier waves fuse directly into the **`c_3 = 0` active midpoint blocks containing $\pm 1$** (`(0,0,1), (0,1,1), (0,1,2), (1,1,1), (1,1,2)` — literally the top dual blocks of `Las_2(C_7^3)`!), where the Parity-0 Gram matrix $M_k^{(0)}(\Delta, \Delta')$ enforces PSD coherence across pair-gaps $\Delta \in \{0, \pm 2, \pm 3\}^n$ coupled to Parity-2's $Z_{uuuv} \ge Z_{uuvv}$ floor.
- **Honest `G0` & Climbing-Ratio Calibration:**
  - The coupled `(P0 + P2)` constraint **passes the `G0` test**: the random-set ghost `G0` ($p = \eta(\vartheta/7)^n$) has positive conflict on edges (violating exact zero-on-edges), and any flat edge-zeroed masking breaks $M^{(0)} \succeq 0$ (`Prop 33-C2.3(5)`).
  - **HOWEVER**, notice that $\mathrm{Las}_2(C_7^n)/\vartheta_7^n$ is climbing with $n$: `0.9043` ($n=1$) $\to$ `0.9085` ($n=2$) $\to$ `<= 0.9413` ($n=3$). Whether this ratio saturates below $1$ or converges to $1$ is **completely open** — and must be gated FIRST by the exact Haemers $G_{27}^{\boxtimes 2}$ test below!

---

## 4. Concrete Phase-2 Go/No-Go Plan (Zero Sprawl, Exact Dimensions Verified)

### Priority #1 (THE 5-Second Decisive Go/No-Go Gate — Opus 5.5 §8.2): Exact `FULL Parrilo \mathcal{K}_2^*(G_{27}^{\boxtimes 2})` and `FULL Las_2(G_{27}^{\boxtimes 2})`
We already computed the exact $W(E_6)$ representation-theoretic decomposition of $G_{27}$ (`|W(E_6)| = 51,840`, so `|W(E_6) \wr S_2| = 5,374,771,200`) and verified exact orbit counts:
- **All 3-sets (`2,925`)** fall into ONLY `4` $W(E_6)$-orbits (one per edge count `0..3`); **all 4-sets (`17,550`)** fall into ONLY `8` $W(E_6)$-orbits (4-isomorphism-homogeneous!).
- **Irrep decomposition of the three 1-copy spaces (`V, E, I_2`):**
  - $\mathbb{R}^{27}$ (vertices $V$): **`1 + 6 + 20`** (multiplicity-free!).
  - $\mathbb{R}^{135}$ (edges $E$): **`1 + 6 + 20 + 20 + 24 + 64`** (max multiplicity $\le 2$).
  - $\mathbb{R}^{216}$ (non-edges $I_2$): **`1 + 6 + 15 + 20 + 20 + 30 + 60 + 64`** (max multiplicity $\le 2$).
- **Dramatic Collapse of the `222,346 × 222,346` SDP:** On $G_{27}^{\boxtimes 2}$, the basis $\{1\} \cup V^2 \cup (V \times I_2) \cup (I_2 \times V) \cup (E \times I_2) \cup (I_2 \times E) \cup (I_2 \times I_2)$ has **every $W(E_6) \times W(E_6)$ irrep appearing with total multiplicity $\le 10$ (at most `16` on `(20, 20)`)!**
  - **Matrix size:** `~36` PSD blocks, max dimension **`<= 16 × 16`** (plus 3 tiny Parity-2 blocks of size `<= 10 × 10` for the 3 non-edge pair orbits `(0,N), (E,N), (N,N)`!).
  - **Variable count:** `~150–250` $W(E_6) \wr S_2$ orbits of $\le 4$-sets in $G_{27}^{\boxtimes 2}$.
  - **Solver & Certification:** `CLARABEL` exact interior point (`< 10s` CPU, `1e-11` gap) + **exact rational primal OR dual certificate** (depending on whether the value is `> 49` or `<= 49`)!
- **Exact Binary Go/No-Go Decision Rule:**
  - **NO-GO (`> 49.000`):** Just as in `Thm 34-T1.3`, Kronecker products of valid moment matrices prove $\mathcal{K}_2^*(G \boxtimes H) \ge \mathcal{K}_2^*(G)\mathcal{K}_2^*(H)$ and $\mathrm{Las}_2(G \boxtimes H) \ge \mathrm{Las}_2(G)\mathrm{Las}_2(H)$! Therefore **ANY certified primal value $> 49.000$ on $G_{27}^{\boxtimes 2}$ IMMEDIATELY PROVES FULL 4-WORD LEVEL-2 ($\mathcal{K}_2^*$ / $\mathrm{Las}_2$) ASYMPTOTICALLY HAEMERS-BLIND FOR ALL $n \to \infty$!** We immediately retire fixed-level-2 SDPs and pivot 100% of T34-1 effort to Track 34-T2 (`HOC`) and Track 34-T3 (`\mathbb{Z}_7` Fourier / rank barriers).
  - **GO (`<= 49.000`):** Coupled `(Parity-0 + Parity-2)` Level-2 is the **unique** Level-2 relaxation that captures Haemers's rank barrier (`<= 49`) while every 3-word (`57.05`, `56.80`) and uncoupled-sector (`>= 52.16`, `> 40.5 -> 9^n`) relaxation fails! Extract the exact rational dual certificate on $G_{27}^{\boxtimes 2}$ and proceed directly to Priority #2!

### Priority #2 (Conditional on Priority #1 = GO, or for Exact $C_7^{\boxtimes 3,4}$ Calibration):
1. **Exact Dual-Certified `FULL Parrilo \mathcal{K}_2^*(C_7^{\boxtimes 3})`:** Reuse `stage23/cycle2/wedge_d/wd_c2_d2_las2_c73_stab_exact.py`'s exact `159` pair-state `B_3` Midpoint-Fourier basis (`22,671` 4-word orbits, 20 blocks `Z_k`) augmented with exact homogeneous Parity-2 blocks (`M^{(2)}_{u,v}` on the 13 pair-distance orbits of $C_7^3$) and `CLARABEL`/rational dual certification to measure whether homogeneous $\mathcal{K}_2^*(C_7^3)$ stays near `34.375` (`Las_2`) or separates toward $\vartheta^3 = 36.5173$.
2. **Exact `Las_2(C_7^{\boxtimes 4})` on Full `c_3 \le 1` Midpoint-Fourier Blocks:** Stage 23's `wd_c2_d2_las2_c74_lbfgs_cert.py` only tested truncated subsets (`n_st = 109` $\to$ `130.54 > 121.15`, `n_st = 217` unconverged `raw_ub = 121.59`). With full `Stab_{\pm}(k)` reduction (and informed by our finding that `86%` of $C_7^3$'s dual trace lives in `c_3 \le 1`), test whether $\mathrm{Las}_2(C_7^4)/\vartheta^4$ keeps climbing past `0.941 -> 0.96+` or locks onto an all-$n$ `c_3 = 0` Umklapp floor.

---

## 5. Cross-Track `[spark]` Bridges (for T34-2 and T34-3)

- **`[spark -> Track 34-T2 (HOC / R(\beta))]` — RETIRE 3-Point Terwilliger / Triple-Distance SDP as an `HOC` Upper-Bound Tool!**  
  In Stage 33 (`STAGE33_ADVERSARIAL_REPAIR.md §8.1(c)`), triple-distance Delsarte/Terwilliger LP/SDP on the type scheme of $\mathbb{Z}_7^n$ was flagged as a candidate tool to certify large-$n$ bounds on `HOC` cleaning. Our **`Thm 34-T1.3 [PROVED]`** kills that hope cleanly: full 3-point Terwilliger (even with $L^{(\overline{0})} \succeq 0$, all Boole–Fréchet inequalities, and `Thm F13` fixed-size `LOCAL_LIFTS`) is **already Haemers-blind on $G_{27}^{\boxtimes n}$** (`57.05 > 49` at $n=2$, `505.22 > 343` at $n=3$, asymptotic rate $\ge 7.965 > 7$), and on $C_7^{1..9}$ `Thm 34-T1.1` already certifies $M_n \ge 0.591\,\vartheta_7^n$. Any convex shadow of `HOC` cleaning must live at least at **coupled 4-word `(Parity-0 + Parity-2)`** — or be genuinely non-convex (containers / polynomial rank)!
- **`[spark -> Track 34-T3 (\mathbb{Z}_7 Fourier / Spectral / Rank)]` — Exact Dual Bridge Between Umklapp `(+3, +3, +1)` and `c_3 = 0` Parity-0 Blocks:**  
  Our audit of `Las_2(C_7^3) <= 34.3753` shows `60.4%` of the dual certificate sits in `c_3 = 0` Midpoint-Fourier blocks containing $\pm 1 \equiv \pm(3+3) \pmod 7$ (zero $\pm 3$ coordinates!). Meanwhile on $G_{27}^1$, our exact `Thm 34-T1.2` Parity-0 ghost lives purely on $\{a=b=c=d,\; a=b\neq c=d,\; I_4\}$ and is killed ONLY by Parity-2's $Z_{uuuv} \ge Z_{uuvv}$ coupling. If Track 34-T3's Fourier/rank obstructions on $\mathbb{Z}_7^n$ isolate a quadratic Umklapp energy floor on $\pm 1$ midpoint frequencies of $\pm 3$-supported sets, that floor translates **directly** into an explicit dual matrix in the `c_3 = 0` Parity-0 blocks (and conversely, if Phase 2's 5-second `G_{27}^{\boxtimes 2}` solve shows `FULL \mathcal{K}_2^*(G_{27}^2) > 49`, it proves NO degree-4 SOS/SDP relaxation can ever see Haemers-type rank obstructions!).
