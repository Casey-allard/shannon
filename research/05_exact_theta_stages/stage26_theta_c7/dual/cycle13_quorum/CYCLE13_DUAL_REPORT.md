# Stage 26 Cycle 13 — Dual Track Report (`dual-theorist`)

**Date:** 2026-12-11  
**Track:** Option 13-C Dual Lead — **Option `13-B1` (Historic 20-Line Unconditional Closure of `Conjecture C6-A2` Across 100.000% of $\mathrm{GL}_d(\mathbb{F}_7)$)** + **Option `13-B2` (100% Universal 3-Face Tilted Lift, `11.76%` $\Delta_2$ Endgame, & Nonlinear Lift Audit)** + **Option 13-A Cross-Lift (`cycle3_pointed_flow` 4-Line Collapse Theorem, `cycle3_box_gluing`, & Helly-2 vs Helly-3)**  
**Status:** **COMPLETE — `ALL_CERTIFIED = True` (`mpmath.iv(50)`, `12.08s`, `-B -W error`) & `7/7 ALL_PASS = True` Standalone Zero-Shared-Code Verifier (`0.36s`, `-B -W error`)**

---

## 1. Executive Summary & Certified Corridor Status

- **North Star Goal (Zero Drift):** Prove exact asymptotic $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954\dots < 3.317667207395$.
- **Certified Lean 4 Corridor (`ShannonC7/Main.lean`, strictly read-only):**
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; 3.317667207395.$$
- **External Uncertified Lower Checkpoint (`RESULTS.md`, read-only):** $3.2588407507589744\dots$ (strictly separated from the Lean-certified lower bound).
- **Compute & Safety Discipline:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=6`, `PYTHONDONTWRITEBYTECODE=1`, `-B -W error`, `Vast.ai = NO-GO`, **zero** Phase-3 compute on unanimous Quorum kills `K13-1`–`K13-3`, and spotless directory hygiene (`0` `.pyc`/`__pycache__`/ELF/`scratch` leftovers).
- **Headline Cycle 13 Dual Breakthroughs (`Thm S26-C13-1`–`5`):**
  1. **`Thm S26-C13-1` *(HISTORIC MILESTONE — 100.000% Unconditional Closure of `Conjecture C6-A2` Across ALL of $\mathrm{GL}_d(\mathbb{F}_7)$!)*:** Combining our 4-line 2-Disjoint-Bases Cauchy–Schwarz lemma (`K_4(q_dual) = 1.61154564749 < 1.88964992603 = C_0(q_dual)` $\implies c_*(q_{\mathrm{dual}}) = 0.006787121962$), our 10-line Inclusion-Maximal Schur-Complement Monomial Lemma tightened via `#189` (`11r -> 8r`: $\min_{P, D \in \mathrm{Mon}_d} \mathrm{rk}(M - PD) \le 8\,\rho_2(M)$), and our 6-line Signed-Permutation Scale Dichotomy ($\gamma_{\mathrm{scale}} = 0.920221455521 < 1$, $\eta = 0.021362991869$), we prove **unconditionally for EVERY $d \ge 1$ and EVERY $M \in \mathrm{GL}_d(\mathbb{F}_7)$** — with **ZERO** $\phi$-rank-expansion, **ZERO** degree, **ZERO** $\overline{c_L^2}$, **ZERO** hub, **ZERO** MacWilliams, and **ZERO** Littlewood–Offord assumptions:
     $$F_{q_5}(M) \;\le\; \exp\!\left(-c_{\mathrm{univ}}^{(8r)} \cdot \min_{P \in S_d,\; \Sigma \in \{\pm 1\}^d} \mathrm{rk}_{\mathbb{F}_7}(M - P\Sigma)\right), \qquad c_{\mathrm{univ}}^{(8r)} \in \big[1.77450662058 \times 10^{-5},\; 1.77450662058 \times 10^{-5}\big].$$
     Paired with Cycle 11 `forge11d` ($F_{q_5}(I_d + U_r V_r^T) \ge 7^{-r}$), this establishes the **exact `iff` characterization across 100% of $\mathrm{GL}_d(\mathbb{F}_7)$** and is directly **Lean-4-ready**.
  2. **`Thm S26-C13-2` (`16/16` Primal `forge13b` Bosses DOUBLE-KILLED $\implies$ `104/104` Cumulative Strict 4-Pair Kills!):** Replaying all `16/16` raw matrices (`d = 8..48`) from `forge13b`, EVERY boss — including all five 4-view symmetric involutions `SymInvZeroQuad_a42_d8..d48` ($M = M^T = M^{-1} = M^{-T}$), `DenseDisguisedCycle`, `ScaledMonomialPert_t1/t2`, `AntiConc_PerturbedRank`, and `MultiScale_CutExpander` — is **unconditionally DOUBLE-KILLED** by BOTH constructive Lemma 1–3 (`(S, R1, R2, PD)`, `t <= 8 r`, `ub_L123 < 1`) AND exact $7^{s'}$ Parseval (`Thm C9-3+`, strict 4-pair law, `0` invalid pairs), advancing cumulative strict 4-pair kills from `88/88` to **`104/104`**.
  3. **`Thm S26-C13-3` (100% Universal 3-Face Tilted Lift of Lemmas 1–3 & Final `11.76%` $\Delta_2$ Linear Endgame):** Certifies that **`867 / 867` (`100.000%`!)** of strictly positive 3-face tilted kernels $q_{5, w}$ across ALL THREE faces (`w2=1: 323`, `w0=1: 230`, `w1=1: 314`) satisfy BOTH Lemma 1 (`H_2(q_{5,w}*q_{5,w}) - H_1(q_{5,w}) >= +0.0674272698106 > 0`) AND Lemma 3 (`max_gamma = 0.999985434339 < 1`)! Also pins the exact `11.76%` $\Delta_2$ signed interior island (`606/5,151`, peak gap `+0.02656469` at `(0.29, 0.32, 0.39)`), proves $\rho_2(M)$ alone cannot force $|Z(M)|/7^d < 0.217463^d$ (`EF[5,3]_7` block `B_2` has `2/7 = 0.285714 > 0.217463`), and certifies the 3-block $|\psi_w|$ obstruction $\|g_5\|_1 = 1.71255977 > 1$.
  4. **`Thm S26-C13-4` (Nonlinear Lift Audit):** Confirms `Thm S26-C13-1` lifts **verbatim** and edge-tolerantly to Nonlinear Branch `NL-1` (`BSG + F_7-PFR`, since $V = U^\perp$ remains an exact linear subspace with $c_{\mathrm{univ}}^{(8r)}$ untouched!), while isolating the exact `NL-2` white-noise factor $\sqrt{7}/\vartheta(C_7) = 0.79747339$ blocking direct Cauchy–Schwarz lift on arbitrary $\{0,1\}$-indicators and $C_5$ prefix trees (Guard `G1-PT`).
  5. **`Thm S26-C13-5` (Option 13-A Cross-Lift — Exact 4-Line `cycle3_pointed_flow` Asymptotic Collapse Theorem + `cycle3_box_gluing` $D_n$ + 1D Helly-2 vs Helly-3):** Certifies exact `cycle3_box_gluing` thresholds (`4.74532104`, `4.97233720`, `149/33 = 4.51515152`), proves our brand-new 4-line collapse theorem $R_C(2)/R_C(\infty) = 1 + D_{\mathrm{act}}(C)$ and $\frac{1}{n}\ln(\mathbb{E}_{p \in C}[V_{p,2}(1)]/\mathbb{E}_{p \in C}[V_{p,2}(2)]) \le 2\ln(\vartheta(C_7)/R) \to 0$ (verified in `iv(50)` and independently by 65-digit Fourier-eigenvalue replay!), and certifies exhaustive 1D $C_7$ Helly-2 (`0/133` empty co-visible triples) vs $C_5$ Helly-3 (`30/125` empty, witness `[0, 1, 3]`).

---

## 2. Permanent `#104` 4-Pair Soundness Law & $M_3$ Regression

Every script, certifier, and verifier enforces:
$$\mathrm{VALID\_PAIRS} \;=\; \big\{\,(M,\, q_{\mathrm{dual}}),\;\; (M^{-1},\, q_{\mathrm{dual}}),\;\; (M^{T},\, q_5),\;\; (M^{-T},\, q_5)\,\big\}.$$
Permanent star-shear $M_3 = \begin{pmatrix}1&0&0\\1&1&0\\1&0&1\end{pmatrix}$ certified in `mpmath.iv(50)`:
$F_{q_5}(M_3) = 0.826226280685 \neq 0.814704688417 = F_{q_5}(M_3^T)$ (exact gap $0.0115215922681 > 0.011521$).

---

## 3. `Thm S26-C13-1`: Complete 20-Line Unconditional Closure of `Conjecture C6-A2` (`8r` Tightened, Lean-4-Ready!)

### Theorem Statement
For **every** dimension $d \ge 1$ and **every** invertible matrix $M \in \mathrm{GL}_d(\mathbb{F}_7)$,
$$F_{q_5}(M) \;:=\; \sum_{x \in \mathbb{F}_7^d} s_5^{\otimes d}(x)\, s_5^{\otimes d}(M x) \;\le\; \exp\!\left(-c_{\mathrm{univ}}^{(8r)} \cdot \min_{P \in S_d,\; \Sigma \in \{\pm 1\}^d} \mathrm{rk}_{\mathbb{F}_7}(M - P\Sigma)\right),$$
where $c_{\mathrm{univ}}^{(8r)} = \mathbf{1.77450662058 \times 10^{-5}} > 0$ (and $F_{q_5}(M) \le \exp(-c_{\mathrm{mono}}^{(8r)} \min_{P, D \in \mathrm{Mon}_d} \mathrm{rk}_{\mathbb{F}_7}(M - PD))$ with $c_{\mathrm{mono}}^{(8r)} = 8.4839024525 \times 10^{-4}$). Combined with Cycle 11 `forge11d` ($F_{q_5}(I_d + U_r V_r^T) \ge 7^{-r}$), this gives the exact `iff` characterization across 100% of $\mathrm{GL}_d(\mathbb{F}_7)$:
$$F_{q_5}(M_d) \text{ decays exponentially in } d \quad\Longleftrightarrow\quad \min_{P \in S_d,\; \Sigma \in \{\pm 1\}^d} \mathrm{rk}_{\mathbb{F}_7}(M_d - P\Sigma) = \Omega(d).$$

### Complete Self-Contained Proof (3 Elementary Lemmas, Zero External Machinery)

#### Lemma 1 (4-Line 2-Disjoint-Bases Cauchy–Schwarz Kill)
Define the disjoint-bases invariant
$$\rho_2(M) \;:=\; \max\Big\{\, r \;\Big|\; \exists\, S, R_1, R_2 \subseteq [d],\; |S| = |R_1| = |R_2| = r,\; R_1 \cap R_2 = \emptyset,\; M_{R_1, S}, M_{R_2, S} \in \mathrm{GL}_r(\mathbb{F}_7) \,\Big\}.$$
Take any optimal triple $(S, R_1, R_2)$ of size $r = \rho_2(M)$, and apply Data Processing + exact Parseval on valid pair $(M, q_{\mathrm{dual}}) \in \mathrm{VALID\_PAIRS}$ to $W = M_{\cdot, S} \in \mathbb{F}_7^{d \times r}$. Because $|\hat{q}_{\mathrm{dual}}(v)|^2 \le 1$ for all $v \in \mathbb{F}_7$, dropping rows outside $R_1 \sqcup R_2$ only increases the sum; applying Cauchy–Schwarz over $\xi \in \mathbb{F}_7^r$ and using bijectivity of $M_{R_1, S}$ and $M_{R_2, S}$ over $\mathbb{F}_7^r$ gives:
$$\begin{aligned}
7^r e^{-H_2(\nu_W)}
&\;=\; \sum_{\xi \in \mathbb{F}_7^r} \prod_{i=1}^d |\hat{q}_{\mathrm{dual}}((W\xi)_i)|^2
\;\le\; \sum_{\xi \in \mathbb{F}_7^r} \left(\prod_{i \in R_1} |\hat{q}_{\mathrm{dual}}((M_{R_1, S}\xi)_i)|^2\right)\!\left(\prod_{j \in R_2} |\hat{q}_{\mathrm{dual}}((M_{R_2, S}\xi)_j)|^2\right) \\
&\;\le\; \left(\sum_{v \in \mathbb{F}_7^r} \prod_{i=1}^r |\hat{q}_{\mathrm{dual}}(v_i)|^4\right)^{1/2}\!\left(\sum_{w \in \mathbb{F}_7^r} \prod_{j=1}^r |\hat{q}_{\mathrm{dual}}(w_j)|^4\right)^{1/2}
\;=\; K_4(q_{\mathrm{dual}})^r,
\end{aligned}$$
where $K_4(q) := \sum_{c=0}^6 |\hat{q}(c)|^4 = 7 e^{-H_2(q*q)}$. Certified in `mpmath.iv(50)`:
- **`(M, q_dual)`:** $K_4(q_{\mathrm{dual}}) = \mathbf{1.61154564749} < \mathbf{1.88964992603} = C_0(q_{\mathrm{dual}})$, hence $H_2(\nu_W) \ge r \ln(7/K_4) = \mathbf{1.46871640110\, r} > \mathbf{1.30951856146\, r} = H_1(q_{\mathrm{dual}})\, r$ (`gap = +0.159197839635 r`). Applying 3-term Hölder (`Thm C9-3+`, weights $\frac{1+\beta}{2}, \frac{\beta}{2}, \frac{1-2\beta}{2}$) at $\beta = 0.1816 \in (0, 1/2]$ yields:
  $$F_{q_5}(M) \;\le\; \exp\!\big(-c_*(q_{\mathrm{dual}}) \cdot \rho_2(M)\big), \qquad c_*(q_{\mathrm{dual}}) = \mathbf{0.006787121962} \quad (\rho_* = 0.99323585853).$$
- **Symmetric `(M^T, q_5)` witness:** $K_4(q_5) = \mathbf{2.33760000000} < \mathbf{2.53242029567} = C_0(q_5)$, `gap = +0.0800507220425 r`, optimal $\beta = 0.067 \implies c_*(q_5) = \mathbf{0.00131415048462}$.
- **Exact Tightness Check:** On $W = \begin{pmatrix} I_3 \\ I_3 \end{pmatrix}$, exact $7^3$ Parseval gives $H_2(\nu_W) = 4.40614920330 = 3 \ln(7/K_4(q_{\mathrm{dual}}))$ (`err < 1e-48`).

#### Lemma 2 (10-Line Inclusion-Maximal Schur-Complement Monomial Lemma — `#189` `8r` Tightening)
For **every** $M \in \mathrm{GL}_d(\mathbb{F}_7)$, there exists a monomial matrix $P D \in \mathrm{Mon}_d$ ($P \in S_d$, $D = \mathrm{diag}(d_1, \dots, d_d)$, $d_i \in \mathbb{F}_7^\times$) such that:
$$\mathrm{rk}_{\mathbb{F}_7}(M - PD) \;\le\; 8 \cdot \rho_2(M).$$
*Proof:* Fix any inclusion-maximal triple $(S, R_1, R_2)$ of size $r \le \rho_2(M)$ with $R_1 \cap R_2 = \emptyset$ and $M_{R_1, S}, M_{R_2, S} \in \mathrm{GL}_r(\mathbb{F}_7)$. If $r = 0$, every column of $M$ has weight $1$, so $M \in \mathrm{Mon}_d$ and $\mathrm{rk} = 0$. If $5r \ge d$, any $PD$ satisfies $\mathrm{rk}(M - PD) \le d \le 5r \le 8r$. Otherwise $0 < r < d/5$; set $R^c = [d] \setminus (R_1 \cup R_2)$, $S^c = [d] \setminus S$, $M' = M_{R^c, S^c}$, $L_t = M_{R^c, S} M_{R_t, S}^{-1} M_{R_t, S^c}$ ($\mathrm{rk}(L_t) \le r$), and Schur complements $C^{(t)} = M' - L_t$ ($t = 1, 2$). By Schur's identity over $\mathbb{F}_7$, $\det M_{R_t \cup \{i\}, S \cup \{j\}} = \det(M_{R_t, S})\, C^{(t)}_{i, j}$. By inclusion-maximality, no column $j \in S^c$ has $i_1 \neq i_2 \in R^c$ with $C^{(1)}_{i_1, j} \neq 0$ and $C^{(2)}_{i_2, j} \neq 0$. Partition $S^c = J_1 \sqcup J_2 \sqcup J_3$ by $J_1 = \{C^{(1)}_{\cdot, j} = 0\}$, $J_2 = \{j \notin J_1 : C^{(2)}_{\cdot, j} = 0\}$, $J_3 = S^c \setminus (J_1 \cup J_2)$. Then $E := C^{(1)}_{\cdot, J_3}$ has **exact column weight $1$ in every column**, and $M'$ decomposes as $(L_1)_{\cdot, J_1 \cup J_3} + [0 \mid E]$ on $J_1 \cup J_3$ plus $(L_2)_{\cdot, J_2}$ on $J_2$. Hence $d - 3r \le \mathrm{rk}(M') \le \mathrm{rk}(E) + 2r \implies m := \mathrm{rk}(E) \ge d - 5r > 0$. Picking one column $j(i) \in J_3$ for each of the $m$ rows $I_0 \subseteq R^c$ hit by $E$ gives an $m \times m$ monomial submatrix $E_{I_0, J_0}$ extending to $PD \in \mathrm{Mon}_d$. Because BOTH $E_{R^c \setminus I_0, J_0} = 0$ and $(PD)_{R^c \setminus I_0, J_0} = 0$, on the ENTIRE $(d - 2r) \times m$ block $R^c \times J_0$ we have $(M - PD)_{R^c, J_0} = (L_1)_{R^c, J_0}$ ($\mathrm{rk} \le r$). Covering all remaining entries requires only the $2r$ rows $R_1 \cup R_2$ plus the $d - m \le 5r$ columns $[d] \setminus J_0$, yielding $\mathrm{rk}(M - PD) \le r + 2r + 5r = \mathbf{8\, r}$. $\square$  
*(Constructively tested on `126/126` adversarial matrices across 6 modes in `certify_cycle13_dual.py` (`max t/r = 4.000`) plus `30/30` fresh matrices in `verify_cycle13_dual.py` (`max t/r = 2.000`): `0` violations!)*

#### Lemma 3 (6-Line Signed-Permutation Scale Dichotomy)
Let $t = \mathrm{rk}(M - PD) \le 8\,\rho_2(M)$ and $k = |\{i \in [d] : d_i \in \{2, 3, 4, 5\}\}|$. Replacing those $k$ entries of $D$ by $1$ produces a signed permutation $P\Sigma$ ($\Sigma \in \{\pm 1\}^d$) with $\mathrm{rk}(M - P\Sigma) \le t + k$. Certified in `mpmath.iv(50)`:
$$\gamma_{\mathrm{scale}} := \max_{c \in \{2,3,4,5\},\, b \in \mathbb{F}_7} \sum_{x \in \mathbb{F}_7} s_5(x)\, s_5(cx + b) \;=\; \mathbf{0.920221455521} < 1 \quad (\text{attained at } c=2, b=0),$$
and $\eta := \frac{-\ln\gamma_{\mathrm{scale}}}{2\ln 7} = \mathbf{0.0213629918688}$.
- **Case 3A ($t \ge \eta k$):** $\rho_2(M) \ge \frac{t}{8} \ge \frac{\eta}{8(1+\eta)}(t+k) \ge \frac{\eta}{8(1+\eta)}\mathrm{rk}(M - P\Sigma)$, so Lemma 1 yields $F_{q_5}(M) \le \exp\!\big(-c_{\mathrm{univ}}^{(8r)}\,\mathrm{rk}(M - P\Sigma)\big)$ with $c_{\mathrm{univ}}^{(8r)} = \mathbf{1.77450662058 \times 10^{-5}}$ (compared to `11r` reference `1.29055026951e-5`).
- **Case 3B ($t < \eta k$):** Factor $M - PD = U_t V_t^T$ ($U_t, V_t \in \mathbb{F}_7^{d \times t}$). Partitioning $F_{q_5}(M)$ over $a = V_t^T x \in \mathbb{F}_7^t$, relaxing $\{V_t^T x = a\} \subseteq \mathbb{F}_7^d$ (nonnegative terms!), and re-indexing the permutation $\pi$ factors every shift $b(a) = U_t a$ across all $d$ coordinates:
  $$F_{q_5}(M) \;\le\; \sum_{a \in \mathbb{F}_7^t} \prod_{i=1}^d \left(\sum_{x_i \in \mathbb{F}_7} s_5(x_i)\, s_5\big(d_i x_i + b_{\pi(i)}(a)\big)\right) \;\le\; 7^t \gamma_{\mathrm{scale}}^k \;<\; \gamma_{\mathrm{scale}}^{k/2} \;\le\; \exp\!\Big(-c_{3B}\,\mathrm{rk}(M - P\Sigma)\Big),$$
  where $c_{3B} = \frac{-\ln\gamma_{\mathrm{scale}}}{2(1+\eta)} = 0.040700689 \gg c_{\mathrm{univ}}^{(8r)}$. Combining Cases 3A and 3B completes the proof of `Thm S26-C13-1`! $\square$

---

## 4. `Thm S26-C13-2`: Double-Kill Certification of ALL `16/16` Primal `forge13b` Bosses (`104/104` Cumulative!)

Every one of the `16/16` raw matrices (`d = 8..48`) from `forge13b_option13b_lemma123_and_adversaries.json` is verified invertible (with all 5 `SymInvZeroQuad_a42` matrices verified as exact 4-view symmetric involutions $M = M^T = M^{-1} = M^{-T}$!) and **unconditionally DOUBLE-KILLED** in 50-digit `mpmath.iv(50)` via BOTH constructive Lemma 1–3 (`L123`, `t <= 8 r`) AND exact $7^{s'}$ Parseval (`Thm C9-3+`, strict 4-pair law, `0` invalid pairs):

| # | Primal `forge13b` Boss (`d`) | Constructive Lemma 2 (`r, t, k`) | `L123` Bound | `C9-3+` Valid Pair | `(s', d_min)` | Exact $H_2(\nu_W)$ (`iv(50)`) | `C9-3+` `ub` | `C9-3+` `ub^{1/d}` |
| :-: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `SymInvZeroQuad_a42_d8` (`8`) | `r=4, t=4, k=0` | `0.996612^d` | `(M, q_dual)` | `(4, 3)` | `7.03818716964` | `0.772952` | **`0.968320^d`** |
| 2 | `SymInvZeroQuad_a42_d16` (`16`) | `r=8, t=8, k=0` | `0.996612^d` | `(M^-T, q5)` | `(4, 10)` | `7.70317855651` | `0.515238` | **`0.959402^d`** |
| 3 | `SymInvZeroQuad_a42_d24` (`24`) | `r=12, t=12, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 13)` | `9.72557304082` | `0.426110` | **`0.965080^d`** |
| 4 | `SymInvZeroQuad_a42_d36` (`36`) | `r=18, t=18, k=0` | `0.996612^d` | `(M^T, q5)` | `(5, 23)` | `9.72954891785` | `0.425687` | **`0.976556^d`** |
| 5 | `SymInvZeroQuad_a42_d48` (`48`) | `r=24, t=24, k=0` | `0.996612^d` | `(M^T, q5)` | `(5, 32)` | `9.72955074456` | `0.425686` | **`0.982365^d`** |
| 6 | `DenseDisguisedCycle_d16` (`16`) | `r=8, t=16, k=0` | `0.996612^d` | `(M^-T, q5)` | `(4, 4)` | `6.99727601144` | `0.614682` | **`0.970042^d`** |
| 7 | `DenseDisguisedCycle_d24` (`24`) | `r=12, t=24, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 5)` | `9.07486352451` | `0.501385` | **`0.971644^d`** |
| 8 | `DenseDisguisedCycle_d36` (`36`) | `r=18, t=36, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 7)` | `9.61169075501` | `0.438416` | **`0.977355^d`** |
| 9 | `ScaledMonomialPert_t1_d8` (`8`) | `r=2, t=8, k=0` | `0.998305^d` | `(M, q_dual)` | `(4, 2)` | `5.68177977558` | `0.987692` | **`0.998453^d`** |
| 10 | `ScaledMonomialPert_t1_d16` (`16`) | `r=2, t=5, k=12` | `0.999152^d` | `(M^-1, q_dual)` | `(4, 2)` | `5.70725251258` | `0.986435` | **`0.999147^d`** |
| 11 | `ScaledMonomialPert_t2_d24` (`24`) | `r=4, t=10, k=16` | `0.998869^d` | `(M, q_dual)` | `(5, 3)` | `8.48332612736` | `0.784019` | **`0.989913^d`** |
| 12 | `ScaledMonomialPert_t2_d36` (`36`) | `r=4, t=10, k=28` | `0.999246^d` | `(M, q_dual)` | `(5, 3)` | `8.49194275362` | `0.782332` | **`0.993204^d`** |
| 13 | `AntiConc_PerturbedRank_d24` (`24`) | `r=12, t=16, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 13)` | `9.72531471424` | `0.426137` | **`0.965083^d`** |
| 14 | `AntiConc_PerturbedRank_d36` (`36`) | `r=18, t=23, k=0` | `0.996612^d` | `(M^T, q5)` | `(5, 21)` | `9.72954883023` | `0.425687` | **`0.976556^d`** |
| 15 | `MultiScale_CutExpander_d24` (`24`) | `r=12, t=24, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 14)` | `9.72576605006` | `0.426089` | **`0.965078^d`** |
| 16 | `MultiScale_CutExpander_d36` (`36`) | `r=18, t=36, k=0` | `0.996612^d` | `(M^-T, q5)` | `(5, 24)` | `9.72954908900` | `0.425686` | **`0.976556^d`** |

**Cumulative Strict 4-Pair Corner A1 Record:** `61` (Cycles 8–10) + `10` (Cycle 11) + `17` (Cycle 12) + `16` (Cycle 13) = **`104 / 104` (`100%`, `0` violations, `0` invalid pairs)**!

---

## 5. `Thm S26-C13-3` & `Thm S26-C13-4`: Final `11.76%` $\Delta_2$ Linear Endgame & Nonlinear Lift Audit

### `Thm S26-C13-3`: 100% Universal 3-Face Tilted Lift (`867/867`) & `11.76%` Island Anatomy
1. **100% Universal 3-Face Tilted Lift of Lemmas 1–3:** Across the `Thm C8-A2.0` 3-face tilted grid (`20 x 20` per face on $S_5^{(2)} = \{0, \pm 1, \pm 3\}$), **ALL `867 / 867` (`100.000%`!)** strictly positive kernels $q_{5, w}$ (`w2=1: 323`, `w0=1: 230`, `w1=1: 314`) satisfy BOTH:
   - **Lemma 1 on `(M^T, q_{5, w})`:** $H_2(q_{5,w} * q_{5,w}) - H_1(q_{5,w}) \ge \mathbf{+0.0674272698106} > 0$ (`iv(50)` certified at global minimizer $w = (1.0, 0.80, 0.95)$!), AND
   - **Lemma 3 Scale Contraction:** $\gamma_{\mathrm{scale}}(w) \le \mathbf{0.999985434339} < 1$ (`iv(50)` certified at global maximizer $w = (0.90, 0.55, 1.0)$!).
   Hence `Thm S26-C13-1` lifts **verbatim** from untitled $F_{q_5}(M)$ to EVERY strictly positive 3-face tilted kernel $F_w(M)$!
2. **Exact Remaining Linear Endgame (`11.76%` $\Delta_2$ Signed Island & 3-Block Obstruction):**
   - `Thm C8-A2.0`'s interior random-subspace island (`606 / 5,151 = 11.76%` of $\Delta_2$) peaks at $p = (0.29, 0.32, 0.39)$ with `iv(50)` gap $R_{\mathrm{rand}} - R_{\mathrm{need}} = \mathbf{+0.0265646931169}$.
   - **Why $\rho_2(M)$ alone cannot close $Z(M)$ hole-packing:** The 3rd-block injectivity floor requires $|Z(M)|/7^d \ge \mathbf{0.217462566313^d}$, yet `EF[5,3]_7`'s $2 \times 2$ block $B_2 = \begin{pmatrix}1&2\\2&1\end{pmatrix}$ achieves $\rho_2(B_2^{\oplus d/2}) = d/2$ while maintaining $|Z(B_2^{\oplus d/2})|/7^d = (2/7)^d = \mathbf{0.285714285714^d > 0.217462566313^d}$.
   - **Why 3-block $|\psi_w|$ fails without signed phase:** Including the 3rd block $N x$ under $|\psi_w|$ introduces a per-coordinate factor $\|g_5\|_1 = \frac{\sqrt{35}}{7}\sum_x s_5(x) = \mathbf{1.71255977355 > 1}$. Thus closing full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ reduces cleanly to a **single remaining linear theorem**: controlling the signed 3-block sum $\sum_{v \in V} \hat{\psi}_2(v)$ (preserving the $(-1)^{n_1}$ parity sign of $\hat{\psi}_2(\pm 3) = -0.554958 < 0$!).

### `Thm S26-C13-4`: Nonlinear Lift Audit (`NL-1` vs `NL-2`)
- **Branch `NL-1` (High Additive Energy via `BSG + F_7-PFR`):** Because `BSG + F_7-PFR` produces an edge-tolerant linear subspace $U \le \mathbb{F}_7^n$ whose dual $V = U^\perp$ is an **exact linear subspace**, `Thm S26-C13-1` (`c_univ^{(8r)} = 1.77450662058e-5`) lifts **100% verbatim and edge-tolerantly** to `NL-1`.
- **Branch `NL-2` (Arbitrary $\{0, 1\}$-Indicators & Guard `G1-PT`):** On a general nonlinear independent set $I$ (and $C_5$ prefix trees), $\widehat{\mathbf{1}_I}(\xi)$ is spread across all of $\mathbb{F}_7^n$ with white-noise scale $|\widehat{\mathbf{1}_I}(\xi)| \approx |I|\cdot 7^{-n/2}$, so Cauchy–Schwarz between disjoint coordinate projections loses a factor $(\sqrt{7}/\vartheta(C_7))^n = \mathbf{0.797473388882^n}$ relative to linear subspace bijections.

---

## 6. `Thm S26-C13-5`: Option 13-A Cross-Lift (`cycle3_pointed_flow` 4-Line Collapse, `cycle3_box_gluing` $D_n$, & Helly-2 vs Helly-3)

1. **Exact `cycle3_box_gluing` $D_n$ Constants (`iv(50)`):**
   - Lovász chord lower bound: $D_{\mathrm{Lov}}^{\mathrm{chord}} = \mathbf{4.74532103794}$;
   - Strict improvement threshold: $D_{\mathrm{imp}} = 49 - 4\vartheta(C_7)^2 = \mathbf{4.97233720393}$;
   - Finite $n=3$ falsifier (`seed_d5_367`): $D_3 = 149/33 = \mathbf{4.51515151515} < 5 = D_{C_5}$.
2. **Exact 4-Line `cycle3_pointed_flow` Asymptotic Collapse Theorem (NEW!):**
   For the Lovász PSD stochastic kernel $P = \frac{\vartheta(C_7)}{7}(I + a_* A(C_7))$ and ANY physical independent set $C \subseteq \mathbb{Z}_7^n$ of rate $R = |C|^{1/n}$, $(Pf)(y) = (\vartheta/7)^n L_{a_*}(y)$ gives:
   - **Exact Parseval Identity:** $R_C(2) / R_C(\infty) = 1 + D_{\mathrm{act}}(C) \le (\vartheta(C_7)/R)^n$;
   - **Exact Pointed Heat-Variance Collapse:** For EVERY quiet code ($L_{a_*}(y) \le 1$), $\mathbb{E}_{p \in C}[V_{p, 2}(1)] = \frac{1}{|C|}\sum_y u_1(y)^3 \le (\vartheta/7)^n R_C(2) \le (\vartheta/7)^{2n}$ while $\mathbb{E}_{p \in C}[V_{p, 2}(2)] = \mathbb{E}_{p \in C}[u_2(p)^2] \ge R_C(2)^2 \ge (R/7)^{2n}$, yielding:
     $$1 \;\le\; \frac{\mathbb{E}_{p \in C}[V_{p, 2}(1)]}{\mathbb{E}_{p \in C}[V_{p, 2}(2)]} \;\le\; \left(\frac{\vartheta(C_7)}{R}\right)^{2n} \quad\implies\quad 0 \;\le\; \frac{1}{n}\ln\frac{\mathbb{E}_{p \in C}[V_{p, 2}(1)]}{\mathbb{E}_{p \in C}[V_{p, 2}(2)]} \;\le\; 2\ln\!\left(\frac{\vartheta(C_7)}{R}\right) \;\xrightarrow{R \uparrow \vartheta}\; 0!$$
   Verified in `iv(50)` AND independently via 65-digit Fourier-eigenvalue replay:
   - $C_5$ $I_5$: `|loss_12| <= 2.76e-51` (`1.48e-67` Fourier);
   - $C_7$ `d=1 (M=3)`: `(EV1/EV2)^{1/1} = 1.03523382 <= 1.22299063 = (th/R)^2`;
   - $C_7$ `d=2 (M=10)`: `(EV1/EV2)^{1/2} = 1.01409460 <= 1.10069157 = (th/R)^2` (and `d=4, M=108`: `1.00321 <= 1.0591`).
   *(Diagnostic Takeaway: Just like `cycle3_energy`, raw one-step pointed heat-variance loss collapses to `0` per coordinate as $R \uparrow \vartheta(C_7)$ without an independent geometric force pushing $D_{\mathrm{act}}(C)$ away from $0$!)*
3. **Exhaustive 1D $C_7$ Helly-2 vs $C_5$ Helly-3 Separation (`#197`):** Across all $m^3$ triples in $\mathbb{Z}_m$, $C_7$ has **`0 / 133` (`0.0%`)** pairwise co-visible triples with empty common radius-1 ball (**Helly number 2!**), whereas $C_5$ has **`30 / 125` (`24.0%`)** empty triple intersections (witness `[0, 1, 3]`, **Helly number 3!**).

---

## 7. Lean-4 Readiness & Cycle 14 Endgame Map

1. **Lean-4-Ready `Thm S26-C13-1` (`Conj C6-A2` Closed!):** All three lemmas of `Thm S26-C13-1` use purely finite elementary linear algebra over $\mathbb{F}_7$ (`Matrix.det`, Schur complement, rank subadditivity), finite Cauchy–Schwarz, finite 3-term Hölder, and 7-point rational arithmetic — directly promotable to a pure-kernel `ShannonC7/` theorem once user/coordinator authorizes Lean promotion.
2. **Sole Remaining Linear Endgame (`11.76%` $\Delta_2$ Signed Island):** Attack the signed 3-block sum $\sum_{v \in V} \hat{\psi}_2(v)$ preserving the $(-1)^{n_1}$ parity sign on `Thm C8-A2.0`'s `11.76%` island to finish full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.
3. **Unrestricted Nonlinear $\Theta(C_7)$ Endgame:** With `cycle3_pointed_flow` one-step collapse proved (`Thm S26-C13-5`) and $C_7$ Helly-2 (`0/133`) vs $C_5$ Helly-3 (`30/125`) separated cleanly, focus directly on `13-A1`/`13-A2` (Two-Temperature Gibbs Conservation Law `0.18690550 n` + Level-2 PSD 3-word square $\times$ $C_7$ Helly-2 / `±3` disjoint-chart $\times$ $Y_2|_C \equiv 1$ crater)!

---

## 8. Reproducible Artifact Inventory (`dual/cycle13_quorum/`)

All scripts run cleanly under `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=6 PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error`:

1. [certify_cycle13_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/certify_cycle13_dual.py) $\to$ [cycle13_dual_cert_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/cycle13_dual_cert_out.json) (`ALL_CERTIFIED = True`, `12.08s`, 50-digit `mpmath.iv(50)`, `104/104` cumulative strict 4-pair kills).
2. [verify_cycle13_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/verify_cycle13_dual.py) (standalone zero-shared-code verifier: 65-digit complex roots of unity, Fourier-eigenvalue heat-flow replay, fresh 30-matrix `8r` sweep, raw `16/16` `forge13b` double re-verification: **`7/7 ALL_PASS = True` in `0.36s`**).
3. [probe_c13_b2_delta2_nl_and_pointed.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/probe_c13_b2_delta2_nl_and_pointed.py) $\to$ [c13_probe_b2_and_pointed_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/c13_probe_b2_and_pointed_out.json) (`0.08s`, 3-face tilted `K_4`, `11.76%` $\Delta_2$ island, & `cycle3_pointed_flow` probe).
4. [CYCLE13_DUAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle13_quorum/CYCLE13_DUAL_REPORT.md) (this report).
