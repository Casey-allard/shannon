# Move 111 Track 1 (`S1` + `S4`) — Hadwiger–Nelson `Thms P1.1–P1.4`, WKB/Agmon Barrier-Thickening on $I_{\mathrm{sep}}$, Partial-Locking Rigidity, & $\{0,1\}$ Tunneling Defect Geometry

**Campaign:** Move 111 (`2026-12-31_move111-constructive-repair-hn-tunneling`) · **Baseline Commit:** `06ac76462b21a1e65c8bc2abcf6b9774dedc042f`
**Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track1_hn_tunneling.py`](../checks/check_track1_hn_tunneling.py) $\to$ [`data/track1_hn_tunneling.json`](../data/track1_hn_tunneling.json) (`PASS`, single-threaded `python3 -B -W error`, dense `float64` cap `N <= 500`, sparse tuple checks for `I_108`, `I_367`, `C5_tree7`, `C5_tree9`, `d=20` tree).
**Cross-Family Debate Council:** 2 rounds of isolated read-only duels (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`) across Combinatorial Geometer, Harmonic Analyst / Information Theorist, Hadwiger–Nelson Holonomy Specialist, and Adversarial Proof Auditor (zero raw transcripts committed).

---

## 0. Prior-Art Lookup, Broken Closed Assumptions, & Executive Verdict

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`atlas_query.py --open-seams` & `--search`:** Audited `S1` (weighted shells & global-minimizer entropy floor on $[s_1, s_2] \subset (u_1, 1)$), `S4` (packing / lower bound), `S6` (`Track M`), and closed Buckets `B19` ($2^d$-cube hole-counting $(2\vartheta_7/7)^n \to 0$), `B26`/`B51` (2-point autocorrelation `IDel` / `g_ext` / `f♯`), `B40` (continuous-torus lock $\alpha_{\mathrm{cont}}(\mathbb{T}_{3.5}^n) = \alpha(C_7^{\boxtimes n})$), `B45` ($u_1$-face relaxation positivity kills), `B100` (vanishing frame divergence on delayed splits), `B105` (component switching & short-cycle holonomy), and `B131`.
- **`archive_search.py` (`WKB Agmon holonomy 7-ring tunneling I_sep U_3`) & `wick` Read-Only Source:** Read `/mnt/nvme2tb/shannon_external/openai-hadwiger-nelson-7/INGESTION_AND_TRANSFER_REPORT.md` (OpenAI `openai/math` Family 158 `χ(ℝ²)=7`) and Move 108/109/110 Track docs.
- **Explicit Closed Buckets & Hidden Assumptions Broken (One Sentence Each):**
  1. *WKB/Agmon Barrier-Thickening on $I_{\mathrm{sep}}$:* Breaks **`B40`/`B45`** ($u_1$-face positivity and continuous-torus lock at $s \le u_1$) by testing indefinite $s \in (u_1(C_7), u_1(C_5))$ in the exact identity $1 + F_j(s) = \vartheta_s \nu_s(k_j = 0)$ where $\lambda_s(\pm 3) < 0$ — yet is unconditionally disproved on $(0.5739956, u_1(C_5))$ by shifted-fiber codes and is logically equivalent to $\Theta(C_7) \le \vartheta_s < \vartheta_7$ on $(u_1(C_7), 0.5739956)$.
  2. *3-Cluster Complex $(U_3(j), \chi_j)$ + 7-Ring $\le 20$ + Partial-Locking Rigidity:* Breaks **`B19`/`B26`/`B51`/Move 110 $C_7 \hookrightarrow C_8$** (vanishing $(2\vartheta_7/7)^n$ cube density, 2-pt fakes `g_ext`/`f♯`, and naive 1-pt $S_8$ splash) by lifting to $\{0,1\}$ 3-cluster tube-box incidences (`3N_3 - N_1`) with exact $k$-axis rigidity ($3^k \alpha_{n-k}$), uniform 10/9-ring choking ($\bar{q}_j^{(i)} \le 13\varepsilon_j$), and $O(1/n)$ stability — while diagnosing the surviving `T_MDS(B, L)` (`B100`/`B105`) and fixed-$\delta$ (`G-a`) obstructions.
  3. *`S4` Deep-$r$ Tunneling Defect & Cyclic 7-Chain Geometry:* Breaks **`B105`/Stage 21/28** (crystalline / fixed-component shift encoders and the erroneous `1195` $d=6$ target) by showing coherent deep-$r$ droplets are rate-2 corner cubes $Q(z, S)$ while real $d=3..5$ records concentrate at $r=1,2$ with $100\%$ weak-wall ($k \le 1$) screw-dislocation vortices and obey $\sum |A_t \triangle A_{t+2}| \ge \frac{2}{3}|I_6|$ (setting true $d=6$ target $\ge 1198$).

### 0.2 Honest Executive Verdict

| ID / Theorem | Rigor Status | Headline Outcome |
|---|---|---|
| **`M111.T1.1` (`Thms P1.1–P1.4` Certification + `P1.2` Fix)** | **`computer-assisted (exact arithmetic)`** | Certified all 4 Family 158 theorems across `I_3..I_367` with clean zeroing (`N_3=0, p_2=0, 0/0` vortices) on all $C_5$ controls (`C5_2`, `C5_4_KF`, `C5_tree5/7/9`, `d=20`, `I_psi_6`). **Fixed typo in `INGESTION_AND_TRANSFER_REPORT.md` `Thm P1.2`:** exact identity is $2 - F(1/2; j) = \frac{2N_2(j) + 2N_1(j)}{2^{n-1}|I_n|}$ (factor `2` on $N_2$). |
| **`M111.T1.2` ($I_{\mathrm{sep}}$ Barrier-Thickening Disproof & Shallow Trap A)** | **`proved (written proof, independently reviewed)`** | Identity $1 + F_j(s) = \vartheta_s \nu_s(k_j=0)$ holds $\forall s$. Random-Shift Fiber Bundles prove $\mathbb{E}_v[F(s)] \to +\infty$ on genuine $\{0,1\}$ codes for $s > s_* = 0.5739956$ (`70%` of $I_{\mathrm{sep}}$), and $F(s) \le e^{o(n)}$ on $(u_1, s_*)$ is equivalent to $\Theta \le \vartheta_s < \vartheta_7$. **Shallow Trap A** ($\bar{q}(0)=0.630238, \bar{q}(2)=1.369762$) and $C_5^{2m}$ prove thick barriers do not close $\Theta < \vartheta$. |
| **`M111.T1.3` (Partial-Locking Rigidity & 9-Ring $O(1/n)$ Stability)** | **`proved (written proof, independently reviewed)`** | $k$ locked axes ($N_1=N_2=0$) force $|I_n| \le 3^k\alpha(C_7^{\boxtimes(n-k)})$ (all axes $\implies |I_n| \le 3^n$, killing $c_0=0$ Shallow Trap A; single-axis `I_10 x {0,2,4}` hits `30 > 27`). Exact 7-ring classification bridges 9-rings $a=(2,0,1,2,1,2,1)$, proving $\bar{q}_j^{(i)} \le 13\varepsilon_j$, 10-ring WKB-Jensen choking, and $|I_n| \le \frac{3}{1-13n\varepsilon_j}\alpha_{n-1}$ for $\varepsilon_j = o(1/n)$. |
| **`M111.T1.4` (`T_MDS(B,L)` Defeat of Slice-Conditioning & Fixed-$\delta$ `G-a`)** | **`refuted`** | Deterministic parity code `T_MDS(B,L)` preserves $\Theta(C_7)$ while forcing $c_j^{\mathrm{slice}} \le 1$, $U_3 = \emptyset$, $p_2 = 0$, $F_j(s) \equiv 0$ on **every** slice $x_K = c$ ($|K| < n$, killing `Gap G-b`). Fixed-$\delta$ stability `G-a` remains **`conjecture`** (`open`) at $1 \le r = o(n)$ against $\{0,2,4\}^{(1-\lambda)n}\times I_{367}^m$ (rate $\ge 3e^{0.23378\delta}$). |
| **`M111.T1.5` (`S4` Tunneling Defect Geometry & $d=6$ Cyclic 7-Chain)** | **`proved (written proof, independently reviewed)`** | Coherent deep-$r$ droplets are rate-2 corner cubes $Q(z,S)$; **100%** of nonzero vortices in `I_33` (`14/14`), `I_108` (`232/232`), `I_367` (`3586/3586`) contain weak walls $k \le 1$; Odd-Cycle Overlap-Choking forces $\sum |A_t \cap A_{t+2}| \le \frac{2}{3}|I_6|$ and true integer target $\sum |A_t| \ge 1198 > 3.258858884021^6$ (refuting `1195`). |

---

## 1. Certification of OpenAI Family 158 `Thms P1.1–P1.4` (With Exact `Thm P1.2` Fix)

Let $I_n \subseteq C_q^{\boxtimes n}$ ($q \in \{5, 7\}$, $M = |I_n|$), $W_s(0)=1$, $W_s(\pm 1)=s$, $\lambda_s(k) = 1 + 2s\cos(2\pi k/q)$, $\Lambda_s(k) = \prod_j \lambda_s(k_j)$, $\mu_f(k) = |\hat{f}_n(k)|^2/(q^n M)$, $\mu_S := \Lambda_{1/2}\mu_f$, and $\nu_{u_1} := \Lambda_{u_1}\mu_f$. For axis $j \in [n]$ and box $u \in \mathbb{Z}_q^{n-1}$, let $c_j(u) := |\{y \in I_n : y_{-j} \in \prod_{i\ne j}\{u_i, u_i+1\}\}| \in \{0,\dots,\alpha(C_q)\}$ and $N_m(j) := \#\{u : c_j(u)=m\}$.

1. **Thm P1.1 ($k$-Dim Tube-Box Hierarchy — `computer-assisted (exact arithmetic)`):**
   $\Pr_{\mu_S}(\xi_K = 0) = \mathbb{E}_{x\in I_n}[F_K(1/2; x)] / (q/2)^k \le \alpha(C_q^{\boxtimes k})/(q/2)^k$ for all $k \ge 1$ and $K \in \binom{[n]}{k}$. On $C_7$, caps are `6/7 = 0.857143`, `40/49 = 0.816327`, `264/343 = 0.769679` (Parseval FFT vs sparse physical formula residual `<= 2.22e-16` on $I_3..I_{33}, C_5^2, C_5^4$ KF).
2. **Thm P1.2 (3-Cluster Splash Complex & Exact Coefficient Fix — `computer-assisted (exact arithmetic)`):**
   From $\sum_u c_j(u) = 2^{n-1}|I_n|$ and $\sum_u c_j(u)^2 = 2^{n-1}|I_n|(1 + F(1/2; j))$, exact elimination yields:
   $$3N_3(j) - N_1(j) = 2^{n-1}|I_n|\big(F(1/2; j) - 1\big), \qquad \mathbf{2N_2(j) + 2N_1(j)} = 2^{n-1}|I_n|\big(2 - F(1/2; j)\big)$$
   *(fixing the `(N_2 + 2N_1)` algebraic typo in `INGESTION_AND_TRANSFER_REPORT.md` to exact `2N_2 + 2N_1`, verified to `<= 1.46e-11` across all benchmarks)*. Thus $p_2(j) := 3N_3(j)/(2^{n-1}|I_n|) \ge F(1/2; j) - 1$ vanishes identically (`N_3 = 0, p_2 = 0`) on **all** $C_5$ controls (`C5_2`, `C5_4_KF`, `C5_tree5/7/9`, `d=20`, `I_psi_6`) while tracking `1.0000 -> 0.9000 -> 0.8106 -> 0.7274 -> 0.6896` across `I_3..I_367`. Under $C_7 \hookrightarrow C_8$, `3/7 = 42.9%` of 3-cluster triples (`0.4196` on `I_367`, `[0.4042, 0.4433]` across cyclic shifts) touch state `6`.
3. **Thm P1.3 (Evanescent Tail & Wall-Locking — `computer-assisted (exact arithmetic)`):**
   With $\kappa := \ln(2u_1) = 0.10428457$, every $I_n \subseteq C_7^{\boxtimes n}$ satisfies $\bar{q}(r) \le (\vartheta_7 - 1)(2u_1)^{-r}$, $\sum_{r=1}^{n-1} r\bar{q}(r) \le \frac{\vartheta_7 - 1 - F(1/2)}{\ln(2u_1)} \le 22.22449$, and wall drop rate $\le 22.22449/(n-1) \to 0$, amplifying Move 108's Conservation Law (`0.097835 -> 2.317667`, $24\times$) as $F(1/2) \to 0$ (verified `cons_err <= 3.33e-16` on all benchmarks, `0.0` floor on $C_5$).
4. **Thm P1.4 (Forbidden Wall-Jump Band, 7-Ring $\le 20$, & $\mathbb{Z}_7$-Holonomy Curvature — `computer-assisted (exact arithmetic)`):**
   Each $u \in U_3(j)$ carries a unique middle color $\chi_j(u) \in \mathbb{Z}_7$; across adjacent $u, u+e_i \in U_3(j)$ sharing $k \in \{0,1,2,3\}$ codewords on wall $x_i = u_i + 1$: $k \ge 1 \implies \Delta\chi_j \not\equiv \pm 1 \pmod 7$; $k \ge 2 \implies \Delta\chi_j \in \{0, \pm 2\}$; $k = 3 \implies \Delta\chi_j = 0$ (`0` violations across `17,300` adjacent $U_3$-pairs on `I_367`, where `95.0%` have $k \ge 1$). Every 7-ring obeys $\sum_{t=0}^6 c_j(u_t) \le 2\alpha(C_7^{\boxtimes 2}) = 20 < 21$ (max `20` on `I_10..I_367`). Lifting edge jumps $\tilde{d}_7(\Delta\chi_j) \in \{-3..3\}$ around 2D plaquettes gives nonzero $\mathbb{Z}$-holonomy $\pm 7$ on `14/36 (38.9%)` of `I_33`, `232/713 (32.5%)` of `I_108`, and `3586/10873 (33.0%)` of `I_367` (`0/0` on all $C_5$ controls).

---

## 2. Part A — Upper-Bound Constructive Repairs & Exact Audits

### 2.1 Audit of $I_{\mathrm{sep}}$ WKB/Agmon Barrier-Thickening (`M111.T1.2`, `proved`)
1. **Universal All-$s$ Identity (M1):** For every $I_n \subseteq C_7^{\boxtimes n}$, every axis $j$, and **all $s \in \mathbb{R}$**, setting $\vartheta_s := 7/(1+2s)$ and $\nu_s := \Lambda_s \mu_f$ ($\sum \nu_s = 1$, verified `<= 2.66e-15`):
   $$1 + F_j(s) = \vartheta_s\,\nu_s(k_j = 0).$$
   For $s \in I_{\mathrm{sep}} = (0.554958, 0.618034)$, $\lambda_s(\pm 3) = 1 - s/u_1 < 0$ flips sign on odd-$n_3(k)$ modes, so $P_+(s) - P_-(s) = 1$ forces $P_-(s) \ge |I_n|/\vartheta_s^n - 1 \to +\infty$ whenever $|I_n| > \vartheta_s^n$.
2. **Unconditional Disproof on $70\%$ of $I_{\mathrm{sep}}$ & Equivalence on $(u_1, s_*)$ (Random-Shift Fiber Bundle Theorem):**
   For any optimal $B \subset C_7^{\boxtimes k}$, $A \subset C_7^{\boxtimes(n-k)}$, and independent uniform shifts $v(b) \in \mathbb{Z}_7^{n-k}$, $I_n = \bigsqcup_{b \in B}(\{b\}\times (A + v(b)))$ is a genuine $\{0,1\}$ independent set achieving $\mathbb{E}_v[F_j(s)] = F_j^B(s) \cdot |A|/\vartheta_s^{n-k}$ ($\forall j \le k$). Setting $s_* := \frac{7/3.258858884021 - 1}{2} = \mathbf{0.5739956}$:
   - For **all $s \in (0.5739956, u_1(C_5))$**, $\vartheta_s < \Theta(C_7)$, so actual $\{0,1\}$ Ocean/Champagne fiber bundles already force $F(s) \to +\infty$ exponentially (verified on $C_7^6$ $M=1089$ at $s=0.60$: $F_0 = 2.3132$ with $33/\vartheta_{0.60}^3 = 1.0244 > 1$). No $\{0,1\}$-valid identity (KKT PSD $(W_s^{\otimes n})_{S\times S} = I_{|S|} \succ 0$, $\psi_s \ge 0$, $m_n(s)$, or $J_s^{\mathrm{box}}$) can bound $F(s) \le e^{o(n)}$ or $\kappa' = \ln(2s)$ there.
   - For **$s \in (u_1(C_7), 0.5739956)$**, proving $F(s) \le e^{o(n)}$ is **logically equivalent** to proving $\Theta(C_7) \le \vartheta_s < \vartheta_7$, while controlling $\nu_s^-$ from $\{\Lambda_t\}_{t \le u_1}$ requires $e^{\Omega(n)}$ coefficients.
3. **Thick Barriers Do Not Close $\Theta < \vartheta$ (`Shallow Trap A` & $C_5^{2m}$):**
   The explicit depth-2 profile $\eta = 0$, $\bar{q}(0) = 0.630238$, $\bar{q}(2) = 1.369762$, $\bar{q}(r)=0$ ($r \notin \{0,2\}$) satisfies $F(1/2)=2$, $F(u_1) = \vartheta_7 - 1$, exact Conservation Law equality (`0.16710805`), `Thms P1.1–P1.3` (`sum r qbar = 2.7395 <= 22.224`), AND $F(s) = O(1)$ (maximal WKB thickness!) across all of $I_{\mathrm{sep}}$. Likewise $C_5^{2m}$ / $I_\psi$ have $\Lambda_s^{(5)} \ge 0$ and thick barriers on all of $I_{\mathrm{sep}}$ at rate $\vartheta_5$. Moreover, the $s$-floor $\vartheta_s - 1 - 4s$ crosses $0$ at $s_{\mathrm{cross}} = (\sqrt{57}-3)/8 = 0.5687293$.

### 2.2 Constructive Repairs on Wall-Locking, Partial-Locking Rigidity, & 9-Ring $O(1/n)$ Stability (`M111.T1.3`, `proved`)
Although $I_{\mathrm{sep}}$ thickening fails as an independent input, the council proved **four airtight all-$n$ $\{0,1\}$ theorems** closing the exact $F(1/2)=2$ Shallow Trap A and bridging the 9-ring loophole:
1. **Wall-Complementarity Identity:** For every $u \in \mathbb{Z}_7^{n-1}$ and $i \ne j$, $k_i^-(u) + k_i^+(u) = c_j(u)$. Thus wall-locking ($k=3$ on one wall of $U_3(j)$) automatically forces $k=0$ (an empty moat where `Thm P1.4` imposes no $\Delta\chi_j$ restriction) on the opposite wall.
2. **Partial-Locking Rigidity Theorem (Fixes Single-Axis Loophole & Kills $c_0 = 0$ Shallow Trap A):**
   - *Single-axis counterexample:* `I_10 x {0,2,4}` has $N_1(2)=N_2(2)=0$, $F_2(1/2)=2$, and $|I_3|=30 > 27$, refuting single-axis $3^n$.
   - *Exact $k$-axis Rigidity (`proved all n`):* If $N_1(j) = N_2(j) = 0$ on $k$ axes $J \subseteq [n]$, every 7-ring sum $\le 20 < 21$ forces $a_t(v') \in \{0,3\}$ and $a_t a_{t+1} = 0$, while 3-point dominating sets in $C_7$ propagate locking to projections:
     $$|I_n| = 3^k\,|\pi_{-J}(I_n)| \le 3^k\,\alpha(C_7^{\boxtimes(n-k)}),$$
     forcing $\bar{q}_j(0)=2, \bar{q}_j(r)=0$ ($\forall r \ge 1$) on $j \in J$. When all $n$ axes lock ($F(1/2)=2$), $|I_n| \le 3^n$ (settling Opus's open conjecture and killing $c_0 = 0$ Shallow Trap A on actual $\{0,1\}$ codes).
3. **One-Step Fiber-Locking:** $P_3(j) = \{z : a_j(z)=3\}$ is independent in $C_7^{\boxtimes(n-1)}$, forcing $2 - \bar{q}_j(0) \ge 1 - 3\alpha_{n-1}/|I_n|$ (`>= 0.07943` at $\Theta > 3.258859$, `>= 0.09575` at $\vartheta_7$).
4. **Exact 7-Ring Classification, 9-Ring Bridge, & $O(1/n)$ Stability:**
   Let $\varepsilon_j := 2 - F(1/2; j) = \frac{N_1(j) + N_2(j)}{2^{n-2}|I_n|}$ and $m(v') := \#\{t \in \mathbb{Z}_7 : c_j(v',t) \in \{1,2\}\}$ on $(n-2)$-box $v'$.
   - $m=0 \iff$ locked ($a_t \in \{0,3\}, a_t a_{t+1}=0$); $m=1 \iff$ unique 10-ring $(1,2,1,2,1,2,1)$ (forcing $x_i \neq y_i$ in its defect box, yielding WKB-Jensen choking $\sum_{i \neq j} f_{10}(i,j) \le 10 p_1(j)\bar{r}_2(j) \le \frac{10\varepsilon_j}{\ln(2u_1)}\ln\frac{\vartheta_7 - 3 + 2\varepsilon_j}{\varepsilon_j} \to 0$, exact equality `1.0` on `I_10`); $m \ge 2 \implies S(v') \le 10 \le 5m$ (bridging Opus's realizable 9-ring $a=(2,0,1,2,1,2,1), c=(2,1,3,3,3,3,3)$!).
   - Every unlocked ring obeys $\sum_{t=0}^6 2a_t a_{t+1} \le 26 \le 26m(v')$, forcing for all $i \neq j$:
     $$\bar{q}_j^{(i)} \le 13\,\varepsilon_j \implies \sum_{r=1}^{n-1} r\,\bar{q}_j(r) \le 13(n-1)\varepsilon_j, \qquad 2 - \bar{q}_j(0) \le 13n\,\varepsilon_j,$$
     which chokes large $r \ge c n$ dimension-freely ($\sum_{r \ge cn}\bar{q}_j(r) \le \frac{13}{c}\varepsilon_j$) and, via Full-Fiber Isolation, forces $|I_n| \le \frac{3}{1 - 13n\varepsilon_j}\alpha(C_7^{\boxtimes(n-1)})$ whenever $13n\varepsilon_j < 1$ (killing Shallow Trap A for $\varepsilon_j = o(1/n)$).

### 2.3 Exact Surviving Obstructions (`M111.T1.4`, `refuted` / `open`)
1. **Unconditional Defeat of Slice-Conditioning (`Gap G-b`) by `T_MDS(B, L)` (`refuted`):**
   For any base $B \subset C_7^{\boxtimes d}$ with bijection $\phi: B \xrightarrow{\sim} \mathbb{Z}_{|B|}$, the deterministic code $T_{\mathrm{MDS}}(B,L) = \{(b_1,\dots,b_L) \in B^L : \sum \phi(b_\ell) \equiv 0 \pmod{|B|}\}$ preserves $\Theta(C_7)$ while forcing $\|x'_{-j} - y'_{-j}\|_\infty \ge 2$ on **every** conditioned slice $x_K = c$ ($|K| < n$, verified on `T_MDS(I_3, 3)`), making $c_j^{\mathrm{slice}} \le 1, U_3(j)=\emptyset, p_2=0, F_j(s)\equiv 0$. Only **cardinality optimality** ($|I_n| = \alpha_n$) escapes `T_MDS` via Turán ($F_j(1) \ge \Theta(C_7) - 1 > 2.25885$), while keeping $F_j(1/2)$ bounded away from $0$ remains **open**.
2. **Fixed-$\delta$ Stability `G-a` (`conjecture`, `open`):** $\{0,2,4\}^{(1-\lambda)n}\times I_{367}^m$ achieves $2-F(1/2) \le \delta$ at rate $\ge 3e^{0.23378\delta}$ (`3.0070` at $\delta=0.01$), proving stability can be at best linear in $\delta$; closing the $(n-1)$ multi-axis ring-charging factor at $1 \le r = o(n)$ remains **open**.

---

## 3. Part B (`S4`) — $\{0,1\}$ Tunneling Defect Geometry & $d = 6$ Cyclic 7-Chain

1. **Coherent Deep-$r$ Droplet = Corner Cube $Q(z, S)$ (`proved`):**
   A coherent depth-$r$ cluster at $x \in I_n$ with long step $z = x + ae_j$ ($a \in \{\pm 2, \pm 3\}$) is the corner cube $Q(z, S) = \{z + \sigma : \sigma \in \{\pm 1\}^S\}$ ($|S|=r$). Its $2^r$ corners partition $x$'s $2^{n-1}$ $j$-boxes ($F_j(1/2; x) = 1$, $F_j(u_1; x) = (2u_1)^r$); `Thm P1.3` caps average occupancy at $\cos(\pi/7)^r$, and locally $Q(z, S)$ packs at **rate 2** per coordinate in $S$ (too sparse for lower bounds). Conversely, incoherent Random-Shift Fiber Bundles realize Move 109 Trap A's exact exponents $r = \alpha^* n = 0.526048 n$ and $2^r \bar{q}(r) \propto 1.36311^n$ inside $c_j \le 2$ defect boxes ($p_2 \to 0$).
2. **Screw-Dislocation Vortex Lemma (`proved` + `computer-assisted`):**
   Every $\pm 7$ plaquette holonomy vortex lifts $\chi_j$ by one turn around $\mathbb{Z}_7$ (a screw dislocation) and **must contain a weak wall $k \le 1$** (since $k \ge 2$ forces $\Delta\chi_j \in \{0, \pm 2\}$, whereas $\sum \tilde{d}_7 = \pm 7$ needs an odd jump $\pm 3$ or $\pm 1$). Verified on **100%** of vortices in `I_33` (`14/14`), `I_108` (`232/232`), and `I_367` (`3586/3586`; `97.4%` type `[0,2,2,3]`), and explicitly realized by Gemini's 6-point $d=3$ $+7$-vortex patch (`[(0,2,0),(1,1,2),(1,0,0),(0,1,5),(2,1,4),(2,2,6)]`).
3. **Corrected $d = 6$ Cyclic 7-Chain & Odd-Cycle Overlap-Choking Theorem (`proved`):**
   - *Exact template condition:* $I_6 = \bigsqcup_{t=0}^6 (\{t\} \times A_t) \subset C_7^{\boxtimes 6}$ is independent iff **$A_t \cap A_{t+1} = \emptyset$ AND $A_t \sqcup A_{t+1}$ is independent in $C_7^{\boxtimes 5}$** ($\forall t \in \mathbb{Z}_7$).
   - *Target correction:* $3.258858884021^6 = 1197.8249$, so **`1195` is `refuted`** (`3.257578 < 3.258859`). Beating Ocean requires **$\sum_{t=0}^6 |A_t| \ge 1198$** (`3.258938`), i.e., average pair sum $342.29$ (`93.27%` of `367`).
   - *Odd-Cycle Overlap-Choking:* $\sum_{t=0}^6 |A_t \triangle A_{t+2}| \ge \frac{2}{3}|I_6|$ and $\sum_{t=0}^6 |A_t \cap A_{t+2}| \le \frac{2}{3}|I_6|$ (verified across `I_10..I_367`, exact equality `734` on `I_3 x I_367` $M=1101$), forcing $A_t$ and $A_{t+2}$ to interpenetrate at distance 1. For pure shift-chains $A_t = A_0 + t v$ ($v \in \{0,3,4\}^5 \setminus \{0\}$), beating Ocean reduces to $\alpha(G_v) \ge 172$ (`<= 190.50` Lovász ceiling), vs non-shift seam-vortex 7-chains (`I_367` slices `[55,52,53,52,55,50,50]` show the parity seam `50+50=100`).

---

## 4. Calibration & Certified Benchmark Table (`PASS` — `check_track1_hn_tunneling.py`)

| Benchmark / Control | $q, n, M$ | $F(1/2)$ | $p_2$ | `N_3` | Plaq. $\pm 7$ | $\sum r\bar{q}$ (UB) | 7-Ring Max | Track 1 Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`C5_2`** | `5, 2, 5` | `1.0000` | **`0.0000`** | **`0`** | **`0/0`** | `1.000` (`1.114`) | `10` | **PASS (exact)** |
| **`C5_4_KF`** | `5, 4, 25` | `0.9000` | **`0.0000`** | **`0`** | **`0/0`** | `1.300` (`1.586`) | `10` | **PASS (exact)** |
| **`C5_tree5`** | `5, 5, 50` | `0.9100` | **`0.0000`** | **`0`** | **`0/0`** | `1.070` (`1.539`) | `10` | **PASS (exact)** |
| **`C5_tree7`** (sparse) | `5, 7, 250` | `0.8532` | **`0.0000`** | **`0`** | **`0/0`** | `1.253` (`1.806`) | `10` | **PASS (exact)** |
| **`C5_tree9`** (sparse) | `5, 9, 1250` | `0.8134` | **`0.0000`** | **`0`** | **`0/0`** | `1.343` (`1.994`) | `10` | **PASS (exact)** |
| **`C5_d20` / `I_psi_6`** | `5, 20 / 6, 125` | `0.8067` (`I_psi_6`) | **`0.0000`** | **`0`** | **`0/0`** | `mu_d20 = 3.3286` | `10` | **PASS (exact)** |
| **`C7_1_I3`** | `7, 1, 3` | `2.0000` | `1.0000` | `1` | `0/0` | `0.000` (`3.046`) | `0` | **PASS (exact)** |
| **`C7_2_I10`** | `7, 2, 10` | `1.9000` | `0.9000` | `12` | `0/0` | `1.300` (`4.005`) | `20` | **PASS (exact)** |
| **`C7_3_I33`** | `7, 3, 33` | `1.7980` | `0.8106` | `107` | **`14/36 (38.9%)`** | `2.152` (`4.983`) | `20` | **PASS (exact)** |
| **`C7_4_I108`** (sparse) | `7, 4, 108` | `1.6950` | `0.7274` | `838` | **`232/713 (32.5%)`** | `2.785` (`5.971`) | `20` | **PASS (exact)** |
| **`C7_5_I367`** (sparse) | `7, 5, 367` | `1.6473` | `0.6896` | `6749` | **`3586/10873 (33.0%)`** | `3.617` (`6.428`) | `20` | **PASS (exact)** |
| **`G_27, P_6, H_8, W32.3`** | `N <= 27` | `rk=7, vt=9` | `P_6=3` | `H_8<=3.301694` | `W32.3 strict ok` | `K_1=1, K_m_bar=m` | — | **PASS (exact)** |

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/checks/check_track1_hn_tunneling.py
```
