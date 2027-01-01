# Move 118 Track 1 — Mod-$2^q$ Error-Tolerant Haemers Rank ($H_{2,\mathrm{app}}$) & Mod-2 Clique-Supported 3-Tensor Wire-Sum

**Status:** Complete (all checks passed in `0.46s`, exit code `0`).  
**Verifier:** [`checks/check_track1.py`](../checks/check_track1.py) (local single-threaded, bitwise `F_2` / exact integer, zero raw exhaust committed).  
**Certified corridor (unchanged):** `3.258858884021` (Ocean) $< \Theta(C_7) \le 3.3176672073940954$ (`\vartheta(C_7)`).  
**Source PDF verified verbatim:** *Arithmetic tensor geometry* (OpenAI, Dec 9, 2026) — `Thm 1.1` (pp. 2–3), `Cor 1.2` (p. 3), `Thm 2.1` (p. 6), `Thm 8.1` (p. 27).

---

## 0. Prior-Art Check & Broken Assumption

Searched both `scripts/atlas_query.py` (`mod-2`, `minrk`, `wire-sum`, `3-tensor`, `Haemers`, `strassen`) and `scripts/archive_search.py` (`approximate minrk`, `H_{2,app}`, `T_1(C_7)`, `minrk`, `wire-sum`, `clique 3-tensor`, `minrk_{F_2}(C_7`, `G_27`). Key prior buckets: **Bucket 02** (clique-fitting `minrk`), **Bucket 08** (`F_2/F_3` `P_3`-fitting 3-tensor slice rank), **Bucket 14** (strong-product clique 3-tensor functor $T_G^{(3)}(c)$), **Bucket 16** (fractional/non-commutative Haemers $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$), and Stage 6 (`minrk_{F_2}(C_7^2) = 14`, `minrk_F(C_7^2) >= 12`, `minrk_{F_2}(C_7^3) >= 37`, Bukh–Cox `minrk_F(C_7^d) >= ceil(3.5^d)`).

**Broken assumption (1 sentence):** *We drop exact zero-error fitting (`G = 0, E = 0`) and exact clique-free support from **Buckets 02, 08, 14, and 16**, allowing simultaneous Frobenius-norm error $E$ and $2^q$-divisible error $G \in 2^q\mathbb{Z}$ with dyadic $Z \in 2^{-b}\mathbb{Z}$ (`Thm 2.1`, Idea A) and arbitrary mod-2 clique edits on $T_1(G)$ under Strassen's planar functional $\mathcal{P}_2$ (`Thm 8.1`, Idea B).*

---

## 1. Exact Theorem Statements Verified From Source PDF

- **Idea A — `Thm 2.1` (p. 6):** If $Y = I_r = Z + G + E$ with $Z \in 2^{-b}\mathbb{Z}$, $G \in 2^q\mathbb{Z}$, $\|E\|_F \le \epsilon\sqrt{r}$ ($b \ge 0$, $q \ge 1$, $0 \le \epsilon < 1$), then $R = \operatorname{rank}_{\mathbb{Q}}(Z)$ satisfies
  $$R \ge (1 - \epsilon^2)\, r\, \frac{q - \log_2\!\left(1 + \epsilon/\sqrt{1-\epsilon^2}\right)}{q + b}.$$
  Equivalently, whenever the denominator is positive ($\epsilon < 1/\sqrt{2}$ for $q = 1$),
  $$|I| \le \mathrm{UB}_{2.1}(R, \epsilon, q, b) := \frac{R(q+b)}{(1-\epsilon^2)\left(q - \log_2\!\left(1 + \epsilon/\sqrt{1-\epsilon^2}\right)\right)}.$$
  As $q \to \infty$ at fixed $b = 0$, this reduces to Alon's approximate rank bound $\mathrm{UB}_{2.1}(R, \epsilon, \infty, 0) = R/(1 - \epsilon^2)$.
- **Idea B — `Thm 1.1` / `Cor 1.2` / `Thm 8.1` (pp. 2–3, 27):** On the unit equilateral triangle $S = \{x, y, w\}$, $\Delta(S) = 3/2$. For a shared index $D_S(d) = \sum_{j=1}^d e_j^{\otimes 3}$, $w(D_S(d)) = \frac{3}{2}\log_2 d$, so $2^{\frac{2}{3} w(D_S(d))} = d$. For a wire term $T_s = A_s(x,y)u_s(z)$ of rank $R_s$, $H(T_s) \le \log_2 R_s$ and $\varphi_S(T_s) \le R_s^{2/3}$ (exponent **`2/3`**, NOT `1`; matches ATG p. 3 little Coppersmith–Winograd bound $\mathcal{P}_2(U) \le \log_2(d-1) + \frac{3}{2}\log_2 3 \iff \varphi_S(U) \le 3(d-1)^{2/3}$ exactly). More generally, for $T_s \le \langle a_s, b_s, c_s \rangle$, $\varphi_S(T_s) \le (a_s b_s c_s)^{2/3}$.
  By `Thm 8.1` ($F = \mathbb{R}$ or $\mathbb{C}$, $D = 2$, $L = 0$), any integer tensor $Z \in \mathbb{Z}^{V^3}$ with $Z \equiv T_1(G) \pmod 2$ on all diagonal and non-clique triples (arbitrary mod-2 clique edits permitted) satisfies $\Theta(G) \le 2^{\frac{2}{3}\mathcal{P}_2(Z)}$. In particular, any $\mathbb{F}_2$ factorization $A_s = U_s V_s^T \pmod 2$ with $U_s, V_s \in \{0,1\}^{V \times R_s}$ lifts directly to an integer matrix $\widehat{A}_s = U_s V_s^T \in \mathbb{Z}^{V\times V}$ of $\mathbb{Q}$-rank $\le R_s$, giving $\Theta(G) \le \sum_s R_s^{2/3}$.

---

## 2. Part 1 — `G_27` Calibration (`checked` / `certified`)

Constructed $G_{27} = \mathrm{SRG}(27, 10, 1, 5)$ from the 27 lines on a cubic surface (`45` triangles, `72` max ISs of size `6`, $\vartheta(G_{27}) = 9$):

| Matrix | Eigenvalues | $\operatorname{rank}_{\mathbb{Q}}$ | $\operatorname{rank}_{\mathbb{F}_2}$ | `Thm 2.1` UB |
| :--- | :--- | :---: | :---: | :--- |
| $I - A(G_{27})$ | $\{-9^1, 0^{20}, 6^6\}$ | **7** | **7** | `7.0000` at $(b, q, \epsilon) = (0, 1, 0)$ (kills $I_8$, $< 9$) |
| $I + A(G_{27})$ | $\{-4^6, 2^{20}, 11^1\}$ | **27** | **7** | $I+A \equiv I-A \pmod 2$; dyadic $(b=1, q=1, R=7, \epsilon=0)$ gives **`14.0000 >= 8`** (loses kill of $I_8$!) |

`I - A` matches $I_6$ on every max IS identically (`G = 0, E = 0, b = 0`, valid for all $q \ge 1$), whereas dividing `I + A` by $2$ introduces half-integer edge entries ($b = 1$) whose $b/(b+q)$ penalty destroys the $I_8$ exclusion.

---

## 3. Part 2 — Idea A: $H_{2,\mathrm{app}}$ & Dyadic `Thm 2.1`

### 3.1 Exact Feedback-Vertex-Set Rank Lemma (`proved (written)`, verified on all 64 `3×3` $\mathbb{F}_2$ cases)

> **Lemma 1.** Let $M = I_\alpha + E \in \mathbb{F}^{\alpha \times \alpha}$ over any field $\mathbb{F}$, where $E$ has $m$ nonzero diagonal entries and $s$ nonzero off-diagonal entries. Then
> $$\operatorname{rank}_{\mathbb{F}}(M) \ge \alpha - m - \lfloor s/2 \rfloor.$$
> In particular, if $m + s \le k$, then $\operatorname{rank}_{\mathbb{F}}(M) = \alpha - k \iff m = k$ and $s = 0$.

*Proof.* Restrict to the $\alpha - m$ indices $S$ with $M_{ii} = 1$, writing $M|_S = I_{|S|} + F$ where $F$ is strictly off-diagonal with $\le s$ nonzeros. Let $G_F$ be the directed support graph of $F$. Repeatedly pick a directed cycle (length $\ge 2$) in $G_F$ and delete one of its vertices; each step deletes at least $2$ disjoint edges (one incoming, one outgoing). After $t \le \lfloor s/2 \rfloor$ deletions, the remaining subgraph $G_F[S']$ is acyclic, so $M|_{S'}$ is unit upper-triangular (after topological reordering) with $\det = 1$. Hence $\operatorname{rank}(M) \ge |S'| = \alpha - m - t \ge \alpha - m - \lfloor s/2 \rfloor$. $\square$

### 3.2 Exact Results on $C_5$, $C_5^{\boxtimes 2}$, $C_7$, and $C_7^{\boxtimes 2}$

| Graph | $\alpha$ | `#max IS` | `vdeg` | $\vartheta$ | $k$ | $\operatorname{minrk}_{\mathbb{F}_2}(G, k)$ | $\epsilon = \sqrt{k/\alpha}$ | `UB(q=1)` | `UB(q=2)` | `UB(q=\infty)` | Rigor |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $C_5$ | 2 | 5 | 2 | `2.2361` | 0 | **3** | `0.0000` | `3.0000` | `3.0000` | `3.0000` | `certified` (1024 masks) |
| $C_5$ | 2 | 5 | 2 | `2.2361` | 1 | **2** | `0.7071` | vacuous | `8.0000` | `4.0000` | `certified` (393 valid $E$) |
| $C_5^{\boxtimes 2}$ | 5 | 10 | 2 | `5.0000` | 0 | **8** | `0.0000` | `8.0000` | `8.0000` | `8.0000` | `certified` (Stage 6) |
| $C_5^{\boxtimes 2}$ | 5 | 10 | 2 | `5.0000` | 1 | $\ge 4$ | `0.4472` | `12.0471` | `7.0670` | `5.0000` | `proved (written)` ($B=\{(0,i)\}$) |
| $C_5^{\boxtimes 2}$ | 5 | 10 | 2 | `5.0000` | 2 | $\ge 3$ | `0.6325` | `36.0123` | — | `5.0000` | `proved (written)` |
| $C_7$ | 3 | 7 | 3 | `3.3177` | 0 | **4** | `0.0000` | `4.0000` | `4.0000` | `4.0000` | `certified` (16384 masks) |
| $C_7$ | 3 | 7 | 3 | `3.3177` | 1 | **3** | `0.5774` | `19.6982` | `7.3263` | `4.5000` | `proved (written)` + witness |
| $C_7$ | 3 | 7 | 3 | `3.3177` | 2 | **2** | `0.8165` | vacuous | `16.4734` | `6.0000` | `proved (written)` + witness |
| $C_7$ | 3 | 7 | 3 | `3.3177` | 3 | **0** | `1.0000` | vacuous | vacuous | vacuous | trivial ($M=0$) |
| $C_7^{\boxtimes 2}$ | 10 | **980** | **200** | `11.0069` | 0 | **14** | `0.0000` | `14.0000` | `14.0000` | `14.0000` | `certified` (Stage 6) |
| $C_7^{\boxtimes 2}$ | 10 | **980** | **200** | `11.0069` | $1\le k\le 9$ | **$\ge 11 - k$** | $\sqrt{k/10}$ | $\ge 18.99$ | $\ge 14.02$ | **$\ge 11.1111$** | **`proved (written)`** |

**Exact Closure of $b = 0$ on $C_7^{\boxtimes 2}$ (all $1 \le k \le 9$, all $q \ge 1$ including $q = \infty$) — `proved (written)`:**  
Let $Z \in \mathbb{Z}^{49\times 49}$ satisfy $\|I_{10} - Z|_I - G_I\|_F^2 \le k$ for some $G_I \in 2^q\mathbb{Z}^{10\times 10}$ on every max IS $I$. Since $E_I$ is integral, it has $\le k$ nonzero entries. Set $B = \{v \in V : Z_{vv} \not\equiv 1 \pmod{2^q}\}$; every $v \in I \cap B$ forces a nonzero diagonal entry in $E_I$, so $|I \cap B| \le k$ for all 980 max ISs. By Lemma 1, achieving $R \le 10 - k$ requires $|I \cap B| = k$ for *every* max IS $I$. Summing over all 980 max ISs gives $200|B| = 980k$, which is impossible for all $1 \le k \le 9$ (since $200 \nmid 980k \iff 10 \nmid k$). Hence some max IS has $m \le k - 1$, forcing $R \ge 11 - k$ and
$$\mathrm{UB}_{2.1}(R, \sqrt{k/10}, q, 0) \ge \frac{11 - k}{1 - k/10} = 10 + \frac{10}{10 - k} \ge 11.1111 > 11.006916 = \vartheta(C_7)^2.$$
(Exact witnesses for $C_7$ at $k=1,2$: $M = UU^T$ with $B=\{0,1\}$, cliques $\{2,3\},\{4,5\},\{6\}$ gives rank $3$; $B=\{0,1,3,4\}$, cliques $\{2\},\{5,6\}$ gives rank $2$.)

### 3.3 `q, b, eps` Trade-Off & Dyadic Regime ($1 \le b < q$)

- **`b = 0`, `q = 1` kills itself even on a single IS:** Since $R \ge \alpha - k$ always, the $(1 - k/\alpha)$ factor cancels identically, leaving $\mathrm{UB}_{2.1}(R, \sqrt{k/\alpha}, 1, 0) \ge \alpha / (1 - \log_2(1 + \sqrt{k/(\alpha-k)}))$. On $C_7^{\boxtimes 2}$, this single-IS bound gives `17.0951` ($k=1$), `21.68` ($k=2$), `29.25` ($k=3$); using the sharper global bound $R \ge 11 - k$ from the `980/200` double-counting above lifts those to `18.99` ($k=1$), `27.11` ($k=2$), `41.79` ($k=3$).
- **Wait — asymptotic $b = 0, q_n \to \infty$ is NOT killed by Lemma 1 alone!** If $k_n = \epsilon_n^2 \alpha_n$ with $\epsilon_n \to 0$ and $q_n \to \infty$, then $\alpha_n / (1 - \frac{1}{q_n}\log_2(1 + \epsilon_n/\sqrt{1-\epsilon_n^2})) \sim \alpha_n \approx 3.2589^n < 3.3177^n$. It *would* only fail via a **global** rank lower bound across all max ISs (just as `minrk_{F_2}(C_7^2) = 14 > 10`).
- **Dyadic $b = 1$ ($Z \in \frac{1}{2}\mathbb{Z}$) on $C_7$ ($\alpha = 3$, $\vartheta = 3.3177$):**
  - At $\epsilon = 0$: $\mathrm{UB}(R=3, 0, q, 1) = 3(q+1)/q < 3.3177$ requires **$q \ge 10$** (`3.3000`). Rank $R=2$ is impossible at $\epsilon = 0$ ($\operatorname{rank}_{\mathbb{Q}} \ge 3$). All rational symmetric circulants $(1, c/2, 0, 0, 0, 0, c/2)$ for $c \in \{-4,\dots,4\}$ have $\operatorname{rank}_{\mathbb{Q}} \in \{6, 7\}$.
  - At $1$ half-unit error ($|E_{ij}| = 1/2$, $\epsilon = 1/\sqrt{12} = 0.2887$): $\operatorname{rank}_{\mathbb{Q}}(Z) \ge (1 - 1/12)\cdot 3 = 2.75 \implies R \ge 3$. First $q$ where $\mathrm{UB}_{2.1}(3, 1/\sqrt{12}, q, 1) < 3.3177$ is **$q = 101$** (`3.317619`).
  - Symmetric mod-4 test ($\widetilde{Z} = UU^T \equiv 2I_3 \pmod 4$, $b=1, q=1, R=3$ on $C_7$): **impossible** (all 3 weight-2 odd-support patterns in $\mathbb{F}_2^3$ have mutual inner product $1 \not\equiv 0 \pmod 2$). Pure-even-factor lifts $U = 2U'$ collapse back to $Z = U'V^T \equiv I_3 \pmod 2$, forcing $R \ge 4$.
- **Critical calibration warning on real approximate rank ($b = q = \infty$, $G = 0$):** On a *single* copy ($n = 1$), symmetric circulants appear to "beat" $\vartheta$: $C_5$ ($R = 2$) gives `UB = 2.1910 < 2.2361` ($\|E_I\|_F^2 = 0.1743$) and $C_7$ ($R = 2, 3$) gives `3.1027, 3.2788 < 3.3177`. **This is strictly a single-copy mirage (NOT $\boxtimes$-submultiplicative):** taking $Z^{\otimes 2}$ on $C_5^{\boxtimes 2}$ ($\alpha = 5 > 4$) blows up to $\|E_{I_5}\|_F^2 > 5$ ($\epsilon_2 \ge 1$, vacuous!), because off-diagonal pairs $(1, 2)$ in $I_5$ multiply a large *edge* entry $z_1$ by a non-edge entry $z_2$.

---

## 4. Part 3 — Idea B: Mod-2 Clique-Supported 3-Tensor Wire-Sum

### 4.1 Exact Mod-2 Clique Identities (`certified`)

| Graph | Maximal cliques | Exact identity $\pmod 2$ | Diag $=1$? | Non-edge errors | Clique edits | Naive rank-1 bound |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| $C_5$ | 5 edges | $\sum_e (e_u+e_v)^{\otimes 3} + \sum_u e_u^{\otimes 3}$ | Yes | `0` | `30` | `10` (`> 2.2361`) |
| $C_7$ | 7 edges | $\sum_e (e_u+e_v)^{\otimes 3} + \sum_u e_u^{\otimes 3}$ | Yes | `0` | `42` | `14` (`> 3.3177`) |
| $G_{27}$ | 45 triangles | $\sum_T (e_a+e_b+e_c)^{\otimes 3}$ (odd clique deg = 5) | Yes | `0` | `1080` | `45` (`> 9.0000`) |

### 4.2 Exact Flattening + Tao Slice-Rank Obstruction (`proved (written)`)

For any single-wire decomposition $Z \equiv T_1(G) \pmod 2$ of the form $\sum_{s=1}^{m_A} A_s(x,y)u_s(z) + \sum_{t=1}^{m_B} B_t(y,z)v_t(x) + \sum_{r=1}^{m_C} C_r(z,x)w_r(y)$ with total ranks $S_A, S_B, S_C$, $M = \operatorname{minrk}_{\mathbb{F}_2}(G)$ and $\alpha = \alpha(G)$:
1. **Three flattenings:** $S_A + S_C + m_B \ge M$, $S_A + S_B + m_C \ge M$, $S_B + S_C + m_A \ge M$ (since each diagonal slice $(y,y)$ of $Z_{x|yz}$ embeds an exact $\mathbb{F}_2$ Haemers matrix of $G$).
2. **Tao's slice-rank lemma:** $m = m_A + m_B + m_C \ge \operatorname{srank}_{\mathbb{F}_2}(Z) \ge \operatorname{srank}_{\mathbb{F}_2}(Z|_{I^3}) = \alpha$.
3. **Concave closed-form lower bound (all $n \ge 1$):** Summing the three flattenings gives $\sum (R_i - 1) \ge \frac{3}{2}(M - m)$, so by concavity of $(1+x)^{2/3} - 1$:
   $$\sum_i R_i^{2/3} \ge (\alpha - 1) + \left(1 + \tfrac{3}{2}(M - \alpha)\right)^{2/3}.$$

Exact integer minima vs. $\vartheta(G)$:

| Graph | $M = \operatorname{minrk}_{\mathbb{F}_2}$ | $\alpha$ | $\vartheta$ | Flat-only LB | Flat + srank LB | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| $C_5$ | 3 | 2 | `2.2361` | `3.0000` | **`3.0000`** | **CLOSED** |
| $C_7$ | 4 | 3 | `3.3177` | `4.0000` | **`4.0000`** | **CLOSED** |
| $C_5^{\boxtimes 2}$ | 8 | 5 | `5.0000` | `7.1198` | **`7.7476`** | **CLOSED** |
| $C_7^{\boxtimes 2}$ | 14 | 10 | `11.0069` | `10.6205` (`m=3`) | **`13.2403`** | **CLOSED** |
| $G_{27}$ | 7 | 6 | `9.0000` | `6.2403` | **`7.0000`** | (`< 9`, matches 2D `minrk`) |

**Key catch on $C_7^{\boxtimes 2}$:** Although a naive flat-only `(m=3, R=(7,7,7))` ansatz gives $3 \cdot 7^{2/3} = 10.9779 < 11.0069 = \vartheta_7^2$, Tao's slice rank forces $m \ge 10$, **killing `m = 3`** and lifting the exact single-wire minimum to **`13.2403 > 11.0069`**!

**Exact closure of ALL general $\langle a_s, b_s, c_s \rangle$ wire-sums on $C_7^{\boxtimes 2}$ (`proved (written)`, any $m \ge 1$, any dims):**  
Each term $T_s \le \langle a_s, b_s, c_s \rangle$ ($a_s \le b_s \le c_s$) has $\operatorname{sr}_s := a_s b_s \ge \operatorname{srank}(T_s)$, $\mathrm{score}_s = (a_s b_s c_s)^{2/3}$, $\mathrm{excess}_s = \mathrm{score}_s - \operatorname{sr}_s \ge 0$, and $\mathrm{cut\_gain}_s = (a_s b_s + a_s c_s + b_s c_s) - 3\operatorname{sr}_s$ (zero if $a_s = b_s = c_s$). To beat `11.0069`, $\sum \operatorname{sr}_s \in \{10, 11\}$ with excess budget `1.0069`. Exhaustive check over all integer triples finds only **3** nontrivial triples under budget: `(1,1,2)` (`excess=0.5874, gain=2`), `(1,2,2)` (`0.5198, gain=2`), `(2,3,3)` (`0.8683, gain=3`). Thus at most one fits if $\sum\operatorname{sr}_s = 10$ (giving $\sum \mathrm{cuts} \le 33 < 42 = 3 \cdot 14$), and zero fit if $\sum\operatorname{sr}_s = 11$ (giving $\sum \mathrm{cuts} \le 33 < 42$). **Impossible!**

### 4.3 Direct $\mathbb{F}_2$ Search on $C_5$ and $C_7$ (`certified`)

- Symmetric $A(x,y)u(z) + A(y,z)u(x) + A(z,x)u(y) \equiv T_1(G) \pmod 2$: **`0/31`** feasible $u$ on $C_5$, **`0/127`** feasible $u$ on $C_7$.
- General 3-term $A(x,y)u(z) + B(y,z)v(x) + C(z,x)w(y)$ on $C_7$: `u=v=w=1111111` infeasible; **all** disjoint partitions $(u, v, w)$ of $\mathbb{Z}_7$ infeasible; overlapping 4-cover `{0,1,2,3},{2,3,4,5},{4,5,6,0}` infeasible.

### 4.4 Asymptotic Bukh–Cox + Tao Slice-Rank Window for $C_7^{\boxtimes n}$ (`n = 1..8`)

Using exact $\alpha_n$ ($n=1..5$), Ocean$^n$ ($n \ge 6$), and Bukh–Cox $M_n \ge \lceil 3.5^n \rceil$ (`M_2 = 14`):

| $n$ | $\alpha_n$ | $M_n$ LB | Concave LB | $\vartheta_7^n$ | Status |
| :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | 3 | 4 | `3.8420` | `3.3177` | **CLOSED** |
| 2 | 10 | 14 | `12.6593` | `11.0069` | **CLOSED** |
| 3 | 33 | 43 | `38.3496` | `36.5173` | **CLOSED** (note: `M_3=37` alone gives `35.66`) |
| 4 | 108 | 151 | `123.2490` | `121.1522` | **CLOSED** |
| 5 | 367 | 526 | `404.5659` | `401.9427` | **CLOSED** |
| 6 | `1198*` | 1839 | `1294.4841` | `1333.5120` | **OPEN ROOM** ($<\vartheta^6$) |
| 7 | `3904*` | 6434 | `4146.3422` | `4424.1490` | **OPEN ROOM** ($<\vartheta^7$) |
| 8 | `12722*` | 22519 | `13320.9881` | `14677.8539` | **OPEN ROOM** ($<\vartheta^8$) |

---

## 5. Honest Verdict

1. **Idea A ($H_{2,\mathrm{app}}$ / `Thm 2.1`): CLOSED at finite $n = 1, 2$ for $b = 0$ (all $q \ge 1$, incl. $q = \infty$, all $1 \le k \le 9$); asymptotic $b = 0, q_n \to \infty$ (or dense dyadic $b_n / q_n \to 0$) remains formally unsealed but lacks a mechanism.**  
   - Our Feedback-Vertex-Set lemma + `980/200` double-counting kills *every* $b = 0, q \ge 1, 1 \le k \le 9$ bound on $C_7^{\boxtimes 2}$ at $\ge 11.1111 > 11.0069$.  
   - Single-copy real approximate rank (`2.1910 < sqrt(5)` on $C_5$) is a non-multiplicative mirage (`Z^{⊗2}` blows up to $\epsilon_2 \ge 1$ on $C_5^{\boxtimes 2}$).  
   - Dyadic $b = 1$ on $C_7$ requires $q \ge 10$ ($\epsilon = 0$) or $q \ge 101$ ($1$ half-unit error) just to dip below `3.3177`, and loses $I_8$ on `G_27` at $q=1$.  
   - *Only surviving sliver of Idea A:* dense dyadic low-rank families $Z_n \in 2^{-b_n}\mathbb{Z}^{7^n\times 7^n}$ with $b_n / q_n \to 0$ and $\epsilon_n \to 0$ at large $n$ — mathematically equivalent to proving Alon's approximate rank of $C_7^{\boxtimes n}$ beats $\vartheta_7^n$ with dyadic rounding.
2. **Idea B (Mod-2 Clique-Supported 3-Tensor Wire-Sum / `Thm 8.1`): CLOSED completely for all $n \le 5$ (single-wire) and all $n \le 2$ (general $\langle a, b, c \rangle$ wire-sums); arithmetic room first opens at $n = 6$ ($7^6 = 117{,}649$ vertices).**  
   - Exact flattening + Tao slice rank raises $C_7^{\boxtimes 2}$ to `13.2403 > 11.0069` (and kills general $\langle a_s, b_s, c_s \rangle$ wire-sums via `sum_cuts <= 33 < 42`), and Bukh–Cox closes $n = 1..5$ (`404.57 > 401.94` at $n = 5$).  
   - *Next step if pursued:* **Do NOT run $n = 1, 2$ mod-2 wire-sum searches** (provably dead). The *only* live avenue inside Idea B is an **asymptotic/algebraic construction at $n \ge 6$** (or non-wire-sum / border-rank / Strassen laser decomposition of $T_1(C_7^{\boxtimes n}) + \text{clique edits}$ over $\mathbb{F}_2$ whose $\varphi_S$ beats $\alpha_n$ by less than $(\vartheta_7/\alpha_n^{1/n})^n \approx 1.018^n$). Note: `M_3 >= 43` via Bukh–Cox beats the SAT `M_3 >= 37` bound; closing $n \ge 6$ would instead require a **stronger lower bound on $\varphi_S$ or slice rank** beyond Tao's $\alpha_n$.
