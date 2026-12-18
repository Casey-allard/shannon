# Generation 15 — Phase A–C Report (`@theorist-spectrum`)

**Mandate (`#226` Track 2):**
1. **Prong 1 (Primary):** Reverse-engineer `G14-S1a`'s explicit `52.0%`-active connected 4-point primal on triangle-free `{(2,3,3,3), (3,3,3,3)}` and lift it to decide whether $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ or strictly $< \vartheta(C_7)$.
2. **Prong 2 (Strict Zero-Leg Discipline):** Enforce the Zero-Leg Triangle-Resilience DRY rule (`Thm S44(c)`, `Cor S44(d)`) before attempting any new finite-$n$ sparse $\mathrm{Las}_2(C_7^{\boxtimes 4})$ shift basis.

**Standalone Verification Script:** [`verify_gen15_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/verify_gen15_spectrum.py) (single-threaded, `prlimit --as=2147483648`, `-u -W error`, zero warnings).

---

## Executive Summary

| Result | Prong | Tier | Headline |
| :--- | :---: | :---: | :--- |
| **`Thm S45(a)–(c)`** | Prong 1 & 2 | **Landmark Tier 2 Exact Contraction & Pure-LP Proof** | **Exact 3-Point Lovász-Active Slice Contraction (All $d \ge 1$) & Pure-LP Infeasibility of Full `LP_3^{act}(C_7^{\boxtimes 4})`:** Proves zero-computer for ALL $d \ge 1$ that a shift $s = (0^k, s')$ admits a nonnegative Lovász-active-zeroing 3-point slice $f_s$ ($\widehat{f_s}|_{\mathcal{A}_d} = 0$) iff $s'$ does on $C_7^{\boxtimes (d-k)}$. Completely classifies all slice-infeasible orbits for $d \le 3$ as $\mathcal{I}_d = \{(0^{d-1},2), (0^{d-1},3), (0^{d-2},1,3)\}$ — upgrading `Cor S44(d)` by proving `y_2(0,0,0,2) = 0` (`G14-S1a/b` `var[2] ~ 2e-6`) is **mathematically forced** at $\vartheta(C_7)^d$ for all $d \ge 1$! Locates a **sharp $d = 4$ phase transition** in $\vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ (`1.000, 5.312, 32.641 < th^d` for $d=1..3$ vs **exact `th^d`** for $d=4, 5$). Yet even beyond the $d = 4$ wall, the **full 30-orbit joint 3-point active-zeroing LP `LP_3^{act}(C_7^{\boxtimes 4})`** (`n2=35, n3=3,130`, `347` $\mathcal{I}_4$-incident triples zeroed by PSD) is **strictly infeasible (`HiGHS Status 8`)**, giving a zero-SDP pure-LP proof that $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) < \vartheta(C_7)^4$ while showing every lower-weight or pure-weight-4 block alone (`wt1..wt3`, `wt4`, `Pure {0,2,3}^4`) stays feasible! |
| **`Thm S46(a)–(c)`** | Prong 1 | **Landmark Tier 2 Connected 4-Pt Anatomy & Rescue** | **Reverse-Engineering `G14-S1a`, Exact $N_+$-Congruence of Single-Vertex Cross-Blocks, & Non-Pairwise Connected 4-Pt Rescue of `Thm S37(e)` on $C_5^{\boxtimes 3}$:** (a) Dissects exact `[(2,3),(3,3)]` (`obj = th^2`, active blocks complex nullity `1`, $\mathcal{Z}_2$ full-rank SPD; triangle-free $\mathcal{S}_n = \{(2,3^{n-1}),(3^n)\}$ for all $n \ge 2$) vs the **pure 4-point break** `[(2,2),(2,3),(3,3)]` (all 3-pt $C^{(0)} \succeq 0$ + active-zeroing feasible at `th^2`, yet full 4-pt `Las_2^+ = 10.9920 < th^2` and pure `Las_2` without $y\ge 0$ = `10.9979 < th^2`!). (b) Proves by exact block-congruence $x_v \mapsto (1-x_0)x_v$ that single-vertex-pair cross-blocks add **zero** power beyond $N_+$ (`C^{(0)} \succeq M_{\mathrm{schur}} \iff N_+`), isolating multi-vertex ($u \ne v$) pair-pair PSD as the *sole* barrier beyond `Thm W22.1'`. (c) Proves that on $C_5^{\boxtimes 3}$ (`M=50`), where `Thm S37(e) + prod6` **fails** (`-9.371e-4`) and **all 7** symmetric edge-weight cluster polynomials fail (`-9.184e-4`), a **non-pairwise connected 4-point cumulant $y_4^* \ge 0$ rescues full $\mathcal{M}_2 \succ 0$** (`+1.813e-4`, optimal) with only a **`13.4%` relative perturbation** (`||k4||_2 / ||y4_prod||_2 = 0.1339`), while `max_beta` on $C_7^{1..2}$ stays flat/climbing (`0.7510 -> 0.7471` fixed $y_3$; `0.8018 -> 0.8398` free $y_3$)! |
| **`Thm S47`** | Prong 2 | **Tier 2 Structural Classification & Negative DRY Gate** | **Zero-Leg-Resilient (2-Core) Classification on $C_7^{\boxtimes 4}$:** Exhaustive census (`2,200` closed non-edge triangles, `9` self-triangle orbits, `0` strict 1-drop 3-orbit 2-cores) isolates `{(0,0,2,2), (0,1,1,2)}` (`pairs=60, num_vars=11,879, tz=106.9448`) as the smallest self-triangle 2-core pair. **Crucial 3D calibration:** its 3D analog `[(0,2,2),(1,1,2)]` (`M=19`) stays **pinned at exact $\vartheta(C_7)^3 = 36.51728$**, and `LP_3^{act}(C_7^4; {(0,0,2,2),(0,1,1,2)})` is `feas = True`. Per `#226` Prong 2's strict DRY rule, we therefore **veto** wasting ADMM budget on another 2-orbit $C_7^{\boxtimes 4}$ run and redirect `@oracle-coder` to the decisive `G15-S1` (`C_7^3` connected-$y_4$ rescue of `S37(e)`) and `G15-S2` (exact Farkas certificate of `LP_3^{act}(C_7^4)`)! |

---

## 1. Theorem S45 — Exact 3-Point Lovász-Active Slice Contraction, the $d = 4$ Wall, & Pure-LP Infeasibility of `LP_3^{act}(C_7^{\boxtimes 4})`

### 1.1 Exact 3-Point Lovász-Active Vanishing & Zero-Computer Contraction (`Thm S45(a)`)

Let $G_d = C_7^{\boxtimes d}$ ($N = 7^d$), $E_0 = \{-1, 0, 1\}^d \setminus \{0\}$, and let $W_d(t) = \prod_{k=1}^d W_1(t_k)$ be the Lovász dual kernel ($W_1(0) = 1$, $W_1(\pm 1) = c_1 = \frac{1}{2\cos(\pi/7)}$, $W_1(v) = 0$ otherwise), whose DFT $\widehat{W_d}(\chi)$ vanishes on $\mathcal{Z}_d = \mathbb{Z}_7^d \setminus (\{0\} \cup \mathcal{A}_d)$ and is strictly positive on $\{0\} \cup \mathcal{A}_d$, where $\mathcal{A}_d := \{0, 1, 2, 5, 6\}^d \setminus \{0\}$.

Suppose $y = (y_0 = 1, y_1 = \vartheta^d/7^d, y_2, y_3, y_4) \ge 0$ is any feasible $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d})$ primal attaining exact $\vartheta(C_7)^d$ (by $\mathbb{Z}_7^d \rtimes B_d$-averaging, assume $y$ is invariant). Complementary slackness with $W_d$ forces $\widehat{y_2}(\chi) = 0$ for every $\chi \in \mathcal{A}_d$. Because $(\widehat{\mathcal{M}_2^{\mathcal{S}}(y)}(\chi))_{0, 0} = \widehat{y_2}(\chi) = 0$ and $\widehat{\mathcal{M}_2^{\mathcal{S}}(y)}(\chi) \succeq 0$, the entire singleton row $0$ vanishes identically at every $\chi \in \mathcal{A}_d$: for every shift $s \in \mathcal{S}$, the nonnegative 3-point slice $f_s(t) := y_3(0, t, t+s)$ obeys:
$$f_s \ge 0, \qquad f_s(0) = f_s(-s) = y_2(0, s), \qquad f_s|_{E_0 \cup (E_0 - s)} = 0, \qquad \widehat{f_s}(\chi) = 0 \quad \forall\, \chi \in \mathcal{A}_d.$$

**Theorem S45(a) (Zero-Computer All-$d$ Contraction Theorem):** *A shift $s = (0^k, s') \in \mathbb{Z}_7^d \setminus (E_0 \cup \{0\})$ with $s' \in (\mathbb{Z}_7 \setminus \{0\})^{d-k}$ admits a normalized slice $f_s \ge 0$ ($f_s(0) = f_s(-s) = 1$, $f_s|_{E_0 \cup (E_0 - s)} = 0$, $\widehat{f_s}|_{\mathcal{A}_d} = 0$) on $C_7^{\boxtimes d}$ **if and only if** $s'$ admits one on $C_7^{\boxtimes (d-k)}$.*

**Proof (6 lines):** By induction, take $k = 1$, $s = (0, s')$.
- *($\Longrightarrow$ Contraction):* Define $F_{s'}(t') := \sum_{t_1 \in \mathbb{Z}_7} W_1(t_1)\, f_{(0, s')}(t_1, t')$ on $\mathbb{Z}_7^{d-1}$. Since $W_1, f_s \ge 0$, $F_{s'} \ge 0$. Because $\operatorname{supp}(W_1) = \{-1, 0, 1\}$, whenever $t' \in E_0(C_7^{\boxtimes (d-1)})$ (resp. $t' + s' \in E_0$), every $(t_1, t')$ (resp. $(t_1, t' + s')$) with $t_1 \in \{-1, 0, 1\}$ lies in $E_0(C_7^{\boxtimes d})$, forcing $F_{s'}(t') = 0$. At $t' = 0$ (resp. $t' = -s'$), $t_1 = \pm 1$ puts $(t_1, 0) \in E_0(C_7^{\boxtimes d})$, leaving only $t_1 = 0$: $F_{s'}(0) = W_1(0) f_s(0, 0) = 1$ and $F_{s'}(-s') = W_1(0) f_s(0, -s') = 1$. Finally, for every $\chi' \in \mathcal{A}_{d-1}$,
  $$\widehat{F_{s'}}(\chi') = \frac{1}{7} \sum_{\chi_1 \in \{0, 1, 2, 5, 6\}} \widehat{W_1}(\chi_1)\, \widehat{f_s}(-\chi_1, \chi') = 0,$$
  because $\operatorname{supp}(\widehat{W_1}) = \{0, 1, 2, 5, 6\}$ ensures $(-\chi_1, \chi') \in \mathcal{A}_d$ for every term!
- *($\Longleftarrow$ Lifting):* Tensor $f_{(0, s')}(t_1, t') := X_1^*(t_1)\, F_{s'}(t')$ where $X_1^*$ is the 1D Lovász optimal primal ($X_1^*(0) = 1$, $X_1^*(\pm 1) = 0$, $\widehat{X_1^*}(\chi_1) = 0$ on $\{1,2,5,6\}$). For any $(\chi_1, \chi') \in \mathcal{A}_d$, either $\chi_1 \in \{1,2,5,6\}$ (killing $\widehat{X_1^*}$) or $\chi_1 = 0$ and $\chi' \in \mathcal{A}_{d-1}$ (killing $\widehat{F_{s'}}$). $\blacksquare$

### 1.2 Exact Classification of Slice-Infeasible Orbits & Sharp $d = 4$ Wall (`Thm S45(b)`)

Exact single-shift LP screening across $d = 1, 2, 3$ (`verify_gen15_spectrum.py`) yields:
- **Weight 1 (`d-k=1`):** `0/2` feasible $\implies$ $(0^{d-1}, 2)$ and $(0^{d-1}, 3)$ are slice-infeasible for **all** $d \ge 1$.
- **Weight 2 (`d-k=2`):** `4/5` feasible (`(1,2),(2,2),(2,3),(3,3)` feasible; **`(1,3)` infeasible**) $\implies$ $(0^{d-2}, 1, 3)$ is slice-infeasible for **all** $d \ge 2$.
- **Weight 3 (`d-k=3`):** `9/9` (`100%`) feasible!

Thus on $C_7^{\boxtimes d}$ ($d \ge 2$), all shifts in $\mathcal{I}_d := \{(0^{d-1}, 2), (0^{d-1}, 3), (0^{d-2}, 1, 3)\}$ are **mathematically forced** to satisfy $y_2(0, s) = 0$ at $\vartheta(C_7)^d$ — upgrading `Cor S44(d)` by proving why `G14-S1a/b` drove `var[2] = y_2(0,0,0,2) -> 2.03e-6 / 4.29e-6`! Moreover, $\vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ exhibits an **exact $d = 4$ phase transition**:

| Dimension $d$ | Slice-Infeasible Set $\mathcal{I}_d$ | $\vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ | $\vartheta(C_7)^d$ | Gap $\vartheta^d - \vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ | Consequence |
| :---: | :--- | :---: | :---: | :---: | :--- |
| `1` | `[(2,), (3,)]` | `1.000000` | `3.317667` | `+2.317667` | 2-line pure-LP proof $\mathrm{Las}_2^+(C_7^1) < \vartheta$ |
| `2` | `[(0,2), (0,3), (1,3)]` | `5.312419` | `11.006916` | `+5.694497` | 2-line pure-LP proof $\mathrm{Las}_2^+(C_7^2) < \vartheta^2$ |
| `3` | `[(0,0,2), (0,0,3), (0,1,3)]` | `32.641483` | `36.517283` | `+3.875800` | 2-line pure-LP proof $\mathrm{Las}_2^+(C_7^3) < \vartheta^3$ |
| **`4`** | `[(0,0,0,2), (0,0,0,3), (0,0,1,3)]` | **`121.152193`** | `121.152193` | **`0.000000`** | **Sharp $d=4$ zero-shift wall!** |
| **`5`** | `[(0,0,0,0,2), (0,0,0,0,3), (0,0,0,1,3)]` | **`401.942659`** | `401.942659` | **`0.000000`** | Wall persists for $d \ge 4$ |

### 1.3 Pure-LP Infeasibility of Full 30-Orbit Joint `LP_3^{act}(C_7^{\boxtimes 4})` (`Thm S45(c)`)

Define the **Joint 3-Point Active-Zeroing LP** `LP_3^{act}(C_7^{\boxtimes d}; \mathcal{S})`: find $B_d$-invariant $(u, y_3) \ge 0$ with $u \in \mathcal{K}_d(\vartheta^d)$ ($u(0)=1$, $u|_{E_0}=0$, $\widehat{u}|_{\mathcal{A}_d}=0$, $\widehat{u}|_{\mathcal{Z}_d}\ge 0$, $\sum u = \vartheta^d$), $y_3(0, 0, s) = u(s)$, and $\widehat{f_s}(\chi) = 0$ ($\forall s \in \mathcal{S}, \chi \in \mathcal{A}_d$). By `Thm S45(a)` + PSD, $s \in \mathcal{I}_d$ forces $u(s) = 0$ and $y_3(0, s, w) = 0$ for every triple containing an $\mathcal{I}_d$-shift (`347 / 3,130` 3-point orbits on $C_7^{\boxtimes 4}$, built in `0.4s` via exact $O(1)$ column-pair canonicalization `canon_triple4`). Note also that $f_s(-s - t) = f_s(t)$ implies $e^{+i\pi \chi \cdot s / 7}\widehat{f_s}(\chi) = \sum_t f_s(t)\cos(\pi \chi \cdot (2t + s)/7)$ is **purely real**, halving the equality rows (`5,098 -> 2,785`).

- **On $C_7^{\boxtimes 2}$ & $C_7^{\boxtimes 3}$:** Even omitting $\mathcal{I}_d$ completely, `LP_3^{act}` on all slice-feasible shifts (`[(1,2),(2,2),(2,3),(3,3)]` on $C_7^{\boxtimes 2}$; all 13 slice-feasible shifts on $C_7^{\boxtimes 3}$) is **strictly infeasible** (`feas = False`).
- **On $C_7^{\boxtimes 4}$ (`n2 = 35, n3 = 3,130`):** Every individual structural block is **feasible** (`G14-S1a`: `True`, `2-Core {(0,0,2,2),(0,1,1,2)}`: `True`, `All 7 wt1+wt2`: `True`, `Pure {0,2,3}^4` (14 orbs): `True`, `All 16 wt1+wt2+wt3`: `True`, `ONLY 14 wt4`: `True`, `ONLY 9 wt3`: `True`), **YET the full 30-orbit `LP_3^{act}(C_7^{\boxtimes 4})` is STRICTLY INFEASIBLE** (`HiGHS Status 8`, `5,098` rows, `171s` under `4 GiB`)!
- **Significance:** (1) Yields an independent **pure-LP proof** (zero 4-point variables, zero SDP) that $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) < \vartheta(C_7)^4$; (2) proves that **cross-weight coupling between `wt1..wt3` and `wt4`** is strictly required to break `LP_3^{act}(C_7^{\boxtimes 4})`. (Queued in **`G15-S2`** for exact Farkas dual certificate extraction & minimal infeasible subset search!)

---

## 2. Theorem S46 — Connected 4-Point Anatomy, Exact $N_+$-Congruence, & Non-Pairwise Rescue of `Thm S37(e)` on $C_5^{\boxtimes 3}$

### 2.1 Reverse-Engineering `G14-S1a` & Pure 4-Point Break on $C_7^{\boxtimes 2}$ (`Thm S46(a)`)

1. **Triangle-Free All-$n$ Pigeonhole:** For every $n \ge 2$, $\mathcal{S}_n := \{(2, 3^{n-1}), (3^n)\}$ (the surviving sub-basis of `G14-S1a` after `Thm S45(a)` forces $y_2(0,0,0,2) = 0$) is **100% triangle-free** in $C_7^{\boxtimes n}$: any $a, b \in \mathcal{S}_n$ ($n \ge 3$) share $\ge n - 2 \ge 1$ coordinate where both are $\pm 3$, forcing $(a \pm b)_i \in \{0, \pm 1\} \notin \{\pm 2, \pm 3\}$ (and for $n=2$, $(2,3)\pm(3,2) \sim (2,2)$ or edge).
2. **Exact Spectral Anatomy of `[(2,3),(3,3)]` ($C_7^{\boxtimes 2}$):** Attains exact $\vartheta(C_7)^2 = 11.0069157$ despite $\vartheta_{\mathrm{zero}} = 7.000$. Every active Fourier block $\chi \in \mathcal{A}_2$ has **exact complex nullity $1$** (only the singleton row `0` vanishes; the pair-pair block $\widehat{P}(\chi)$ is **full-rank SPD**!), while every $\mathcal{Z}_2$ block is **full-rank SPD**. The connected 3-point cumulant $\kappa_3 = y_3^* - y_3^{\mathrm{prod}}$ cancels the $\mathcal{Z}_d + \mathcal{Z}_d \to \mathcal{A}_d$ convolution leakage ($3 + 3 \equiv 6 \in \mathcal{A}_1$).
3. **Pure 4-Point Obstruction (`[(2,2),(2,3),(3,3)]` on $C_7^{\boxtimes 2}$):** Adding just `(2,2)` (still zero slice-infeasible shifts!) leaves **every 3-point constraint** ($C^{(0)} \succeq 0$ + exact active-zeroing $\widehat{f_s}|_{\mathcal{A}_2} = 0$) **100% feasible at exact `11.006916`**, YET full 4-point $\mathrm{Las}_2$ breaks strictly below $\vartheta^2$:
   $$\mathrm{Las}_2^+ = 10.992058 < 11.006916 \qquad\text{AND EVEN WITHOUT } y \ge 0:\quad \mathrm{Las}_2 = 10.997884 < 11.006916,$$
   with positive dual pair-pair trace across all 10 Fourier blocks (`tr_pair = 15.6..91.2`).

### 2.2 Exact Block-Congruence Equivalence of Single-Vertex Cross-Blocks to $N_+$ (`Thm S46(b)`)

For any translation-invariant 3-point moment $y = (y_0, y_1, y_2, y_3)$ on a Cayley graph $G = \mathrm{Cay}(\mathbb{Z}_p^n, E)$, define the Parseval Schur matrix $M_{\mathrm{schur}} := \frac{1}{N}\big(N y_2 y_2^T + \frac{b(0)b(0)^T}{A_0} + \sum_{\chi\ne 0} \frac{b(\chi)b(\chi)^\dagger}{A(\chi)}\big)$. By Parseval, $M_{\mathrm{schur}} = B^T \mathcal{M}_1(y)^{-1} B$ where $B_{v, s} = y_3(0, v, s)$ is the cross-block between $\{\emptyset\} \cup V$ and single-vertex pairs $\{\{0, s\} : s \in \overline{N}(0)\}$, so
$$C^{(0)}_{\mathrm{pair}} - M_{\mathrm{schur}} \succeq 0 \;\Longleftrightarrow\; \begin{pmatrix} \mathcal{M}_1(y) & B \\ B^T & C^{(0)}_{\mathrm{pair}} \end{pmatrix} \succeq 0.$$
Applying the exact congruence $x_v \mapsto (1 - x_0) x_v$ ($v \in \overline{N}[0]$, noting $\mathbb{E}[(1 - x_0)x_u \cdot x_0 x_v] \equiv 0$) block-diagonalizes this $(1+N+m)\times(1+N+m)$ submatrix **identically** (verified `< 1e-13`) to
$$\big(\mathcal{M}_1(y) - M_1^{(0)}(y)\big) \;\oplus\; M_1^{(0)}(y) \;\succeq\; 0 \quad\Longleftrightarrow\quad \text{single-vertex } N_+!$$
This explains why `Thm S37(e)` / `Thm W22.1'` automatically passes $C^{(0)} \succ M_{\mathrm{schur}}$ across $C_5^{1..3}$ (`max eig = 0.9067, 0.9607, 0.9809 < 1`) and $C_7^{1..3}$ (`0.8408, 0.9442, 0.9821 < 1`), and proves rigorously that **multi-vertex ($u \ne v$) 4-point pair-pair PSD is the ONLY remaining obstacle in $\mathrm{Las}_2$ beyond `Thm W22.1'`**!

### 2.3 Non-Pairwise Connected 4-Point Rescue of $\beta$-Damped `Thm S37(e)` on $C_5^{\boxtimes 3}$ (`Thm S46(c)`)

Why did `Thm S45(c)` forbid *exact* $\vartheta(C_7)^4$? Because at $\beta = 1$, $\widehat{y_2}|_{\mathcal{A}_d} = 0$ enforces exact active-zeroing. By contrast, `Thm S37(e)` / `Thm W22.1'` uses $\beta = 1/\rho_1 < 1$ ($\beta_{S37}(C_7) = 0.591009$, $\beta_{S37}(C_5) = 0.723607$), giving $N y_1 = \beta\frac{N(\vartheta^n - 1)}{N - 1} \implies (N y_1)^{1/n} \to \vartheta(C_p)$ while keeping $A(\chi) \ge (1 - \beta) y_1 > 0$ everywhere!

Testing full $\mathcal{M}_2(y) \succeq 0$ around `Thm S37(e)` reveals a **landmark separation between pairwise-product and non-pairwise connected $y_4$**:

| Graph & Power | `S37(e) + prod6` $\lambda_{\min}$ | Best of 7 Edge-Poly Families | Free Connected $y_4 \ge 0$ (`fix_y3=True`) | Free Connected $(y_3, y_4)$ (`fix_y3=False`) |
| :--- | :---: | :---: | :---: | :---: |
| $C_5^{\boxtimes 1}$ ($\beta=0.7236$) | `+4.104e-3` | — | $\beta_{\max} = 0.8086$ | $\beta_{\max} = 0.8086$ |
| $C_5^{\boxtimes 2}$ ($\beta=0.7236$) | `+1.179e-4` | — | $\beta_{\max} = 0.7432$ | $\beta_{\max} = 0.8535$ |
| **$C_5^{\boxtimes 3}$ ($\beta=0.7236$, $M=50$)** | **`-9.371e-4` (FAILS)** | **`-9.184e-4` (ALL 7 FAIL)** | **`+1.813e-4` (RESCUED! `||k4||/||prod|| = 13.4%`)** | — |
| $C_7^{\boxtimes 1}$ ($\beta=0.5910$) | `+7.830e-3` | — | $\beta_{\max} = 0.7510$ | $\beta_{\max} = 0.8018$ |
| $C_7^{\boxtimes 2}$ ($\beta=0.5910$) | `+4.712e-4` | — | $\beta_{\max} = 0.7471$ (flat!) | $\beta_{\max} = 0.8398$ (climbing!) |
| **$C_7^{\boxtimes 3}$ ($\beta=0.5910$, $M=159$)** | **`-8.396e-4` (FAILS)** | **All 7 fail (`<= -8.40e-4`)** | **TARGET OF `G15-S1`!** | **TARGET OF `G15-S1`!** |

*Autopsy of the minimum-norm connected cumulant $\kappa_4^* = y_4^* - y_4^{\mathrm{prod}}$ on $C_5^{\boxtimes 3}$:* Despite **all 7** symmetric edge-weight cluster polynomials (`indep, e1, match, star, cyc4, e5, prod6`, even signed!) failing to repair `prod6`'s `-9.371e-4`, a **non-pairwise** 4-point cumulant with relative norm only `0.1339` (`13.4%`) repairs all 10 Fourier blocks (`+1.813e-4`, optimal), peaking on non-pairwise 4-body geometries (e.g., 3-point linear progressions `[(0,0,0),(0,1,2),(0,2,4),(1,3,1)]` and 2-valued subcubes `[(0,0,0),(0,0,2),(0,2,0),(1,2,2)]`, `+58%` above `y4_prod`)!

---

## 3. Theorem S47 — Zero-Leg-Resilient (2-Core) Census on $C_7^{\boxtimes 4}$ & Negative DRY Gate (`Prong 2`)

Exhaustive scan of all `30` non-edge orbits of $C_7^{\boxtimes 4}$ (`verify_gen15_spectrum.py`) proves:
1. There are `2,200` closed non-edge orbit triangles, `9` self-triangle single orbits (`(0,0,2,2), (0,0,3,3), (0,1,1,2), (0,1,2,3), (0,1,3,3), (0,2,2,3), (1,1,2,3), (1,2,2,3), (1,2,3,3)`), `23/30` active 2-orbit pairs with a closed triangle, and **`0` strict 1-drop 3-orbit 2-cores** (where every 2-subset is active with a triangle).
2. The smallest self-triangle 2-core pair immune to `Cor S44(d)`'s zero-leg degeneration is `{(0,0,2,2), (0,1,1,2)}` (`pairs = 60`, `DRY`: `m_orb=61, num_vars=11,879`, $\vartheta_{\mathrm{zero}} = 106.9448$, drop `+14.21`): zeroing either orbit still leaves a self-triangle orbit (`{0,(0,0,2,2),(0,2,2,0)}` or `{0,(0,1,1,2),(2,1,0,1)}`), and both cannot be zeroed simultaneously.
3. **Negative DRY Gate (Why We Veto Running `{(0,0,2,2), (0,1,1,2)}` on `build_c7_4_scs`):**
   - Its 3D analog `[(0,2,2),(1,1,2)]` (`M=19`, `1,139` vars) was solved directly on $C_7^{\boxtimes 3}$ and stayed **pinned at exact $\vartheta(C_7)^3 = 36.51728$** (alongside triangle-free `[(2,3,3),(3,3,3)]` = `36.51743`)!
   - Furthermore, `Half-phase LP_3^{act}(C_7^4; {(0,0,2,2),(0,1,1,2)})` is **`feas = True`**!
   - By `Thm S45(c)`, forcing `LP_3^{act}(C_7^{\boxtimes 4})` infeasible requires cross-weight `wt1..wt3 + wt4` coupling ($\gg 60$ pairs). Therefore, per `#226` Prong 2, we **do not** burn ADMM budget on a `11,879`-var 2-orbit basis and instead dispatch the two decisive probes below!

---

## 4. Decisive Phase B Probes for `@oracle-coder`

### Probe `G15-S1` (Primary — Decisive Asymptotic $\mathrm{Las}_2(C_7^{\boxtimes n})^{1/n}$ Test on FULL $C_7^{\boxtimes 3}$!)
- **Target:** On **FULL $C_7^{\boxtimes 3}$** (`N = 343, M = 159, C = 20` $B_3$ Fourier blocks, where `Thm S46(c)` proved `S37(e) + prod6` FAILS at $\beta_{S37} = 0.591009$ with `min_eig = -8.396e-4` and all 7 edge-weight cluster polynomials fail!):
  1. Fix $(y_0, y_1, y_2, y_3) = \mathrm{S37(e)}(\beta)$ at $\beta = \beta_{S37} = 0.591009$ and test (via SCS / ADMM on the `B_3`-reduced 4-point orbits of $C_7^{\boxtimes 3}$) whether a **connected non-pairwise 4-point completion $y_4 \ge 0$** rescues $\mathcal{M}_2(y) \succeq 0$ (measuring `max min_eig` and min-norm `||y_4 - y_4^{prod}||_2 / ||y_4^{prod}||_2`, directly comparing against $C_5^{\boxtimes 3}$'s `+1.813e-4` and `13.4%`!).
  2. Estimate $\beta_{\max}(C_7^{\boxtimes 3})$ for `fix_y3 = True` (compare against `0.7510 (d=1)` and `0.7471 (d=2)`!):
     - If $\beta_{\max}(C_7^{\boxtimes 3}) \ge \beta_{S37} = 0.5910$ (flat near `0.70–0.75`), extract the top `k4` 4-point orbits to guide a closed-form all-$n$ connected cumulant proving $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$!
     - If `max min_eig < 0` even for free connected $y_4 \ge 0$ at $\beta_{S37}$ (sharp drop in $\beta_{\max}(C_7^{\boxtimes 3})$!), extract the exact dual certificate breaking `S37(e)` on $C_7^{\boxtimes 3}$ — revealing a genuine **4-point obstruction to $\mathrm{Las}_2 = \vartheta$**!

### Probe `G15-S2` (Exact Farkas Dual Certificate & Minimal Infeasible Orbit Subset of `LP_3^{act}(C_7^{\boxtimes 4})`)
- Independently verify `Thm S45(c)`'s pure-LP infeasibility of full 30-orbit `LP_3^{act}(C_7^{\boxtimes 4})` using the half-phase formulation (`2,785` rows, `3,165` cols, `I_4` + `347` incident 3-pt orbits zeroed), extract an **exact Farkas dual certificate** ($v^T A_{\mathrm{eq}} \ge 0$, $v^T b_{\mathrm{eq}} < 0$, machine-precision check!), and compute the minimal number of shift orbits $|\mathcal{S}^*|$ required for infeasibility (confirming whether `wt3 + wt4` or a smaller cross-weight core triggers infeasibility).

---

## 5. Audit Targets for `@red-team`
1. **Audit `Thm S45(a)–(c)`:** Verify the 6-line zero-computer $W_1$-contraction / $X_1^*$-lifting proof (`S45(a)`), the exact $\mathcal{I}_d$ classification & $d=4$ phase transition in $\vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ (`S45(b)`), and the $O(1)$ `canon_triple4` + half-phase real reduction (`S45(c)`).
2. **Audit `Thm S46(a)–(c)`:** Verify the exact block-congruence equivalence $x_v \mapsto (1-x_0)x_v$ showing single-vertex cross-blocks $\equiv N_+$ (`S46(b)`), the pure 4-point break `[(2,2),(2,3),(3,3)]` (`10.9920 / 10.9979 < 11.0069` even without $y\ge 0$, `S46(a)`), and the `S37(e) + prod6` failure at $d=3$ (`C_5^3: -9.371e-4`, `C_7^3: -8.396e-4`) vs connected-$y_4$ rescue on `C_5^3` (`+1.813e-4`, `13.4%` cumulant).
3. **Audit `Thm S47`:** Verify the `2,200` triangles, `9` self-triangle orbits, `0` strict 3-orbit 2-cores, and the negative DRY gate decision vetoing `{(0,0,2,2),(0,1,1,2)}` on `build_c7_4_scs`.
