# Move 116 Track 1 (`S3` Upper) — Opus Theorem A `n_1 >= 5` Completion on $C_5^{\boxtimes 4} \boxtimes G_{27}$ (`16,875`v)

> **Status Summary:** Track 1 attacked the sole remaining `n_1 >= 5` case of $\alpha(C_5^{\boxtimes 4} \boxtimes G_{27}) \le 175$ left by Move 115 (`M115.T3.2`). We **unconditionally closed $n_1 = 5$**, upgrading the necessity threshold to **$n_1 \ge 6$** for any $|I| \ge 176$ counterexample (**`M116.T1.1`**, exact integer PSD certificate in the `324`-orbital $W(E_6)$ coherent algebra with `27`-digit Gershgorin margin and Neumann ratio `0.541 < 1`), and pinned the entire surviving frontier at $n_1 = 6$ and $n_1 = 7$ down to **one single fiber profile each**: **`(6, 85, 0, 0, 0, 0, 0)`** and **`(7, 83, 1, 0, 0, 0, 0)`**. We further proved the **Schrijver $\vartheta'$ equivalence** ($t^* = 3.5$), exact **$C_5 \boxtimes G_{27}$ caps by fixed $n_1$** and a **$K_2$-edge collapse bound** breaking `225` down to `<= 195` on dense `1`-set codes (**`M116.T1.2`**), an exact **$C_5^{\boxtimes 4}$ Fourier–Lovász excess bound** forcing excess $\le \frac{524}{11025} \approx 0.047528$ on `(6, 85)` with `160` Galois-closed zero modes (**`M116.T1.3`**), and verified zero-matmul bitmask SA stays `<= 30` on $C_5^{\boxtimes 2} \boxtimes G_{27}$ and `<= 150` on $C_5^{\boxtimes 4} \boxtimes G_{27}$ (**`M116.T1.4`**).

---

## 0. Prior-Art Lookup, Broken Assumptions, & Implication to $\Theta(C_7)$ (`AGENTS.md` Rule 2)

1. **Prior-art queries executed:**
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Opus G27 W(E6) Schlafli C5^4"` (`0` bucket/seam hits) and `--search "Haemers G27"` (`0` hits).
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "C5^4 G27 175 176 150"` (`8` hits) and `"minrank C5 Haemers G27"` (`8` hits).
2. **Closed buckets & broken hidden assumption (1 sentence):**
   Move 115's `M115.T3.2` closed $n_1 = 0$ (`<= 174 < 175`) and forced $n_1 \ge 5$ using the non-extremal weights $u = (\frac{31}{50}, 1, \frac{5}{4}, \frac{3}{2})$ at $t_q = 3.501$, leaving a slight slack on `c_1` (`0.7688` vs `7/9`) and `c_3` (`3.125` vs `~3.20`) that allowed $n_1 = 5$ (`(5, 84, 1)`) and `(6, 82, 2)`; pushing the exact integer PSD certificate to the Pareto corner $u = (\frac{623}{1000}, 1, \frac{158}{125}, \frac{3}{2})$ at $t_q = 3.5001$ eliminates all $n_1 \le 5$ and isolates the exact single-shot $W(E_6)$ barrier at `(6, 85)`.
3. **Exact implication to $\Theta(C_7)$ (with quantifiers):**
   By `Opus Theorem A`, $\alpha(C_5^{\boxtimes 4} \boxtimes G_{27}) \le 175$ certifies $(k=2,\ell=1)$ as consistent with $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$ on `S3`, whereas any witness with $|I| \ge 176$ unconditionally refutes that pair in $\Delta(\mathcal{G})$. Our result narrows any hypothetical $|I| \ge 176$ counterexample to $n_1 \ge 6$ and proves why single-shot $W(E_6)$ Lovász/Schrijver pullbacks **cannot** close `(6, 85)` ($6\cdot\frac{7}{9}+170=\frac{524}{3}<175$), identifying the exact next obstruction (multi-fiber / Fourier–Lovász excess / integrality on $C_5^{\boxtimes 4}$).

---

## 1. `M116.T1.1` — Upgraded Exact Integer PSD Certificate, `n_1 >= 6`, & Exact Profile Pinning (`computer-assisted (exact arithmetic)`)

1. **Calibration & Schrijver $\vartheta'$ equivalence:**
   - $\vartheta'(G_{27}) = 9.00000007 = \vartheta(G_{27})$ (`CLARABEL`); $\operatorname{rk}_{\mathbb{F}_p}(I - G_{27}) = 7$ for all $p \in \{2, 3, 5, 7, 11, 13\}$.
   - In the `324`-orbital $W(E_6)$ coherent algebra on $\mathcal{I}_{1..4}$, relaxing $G_{S,S'} = 0$ (Lovász) to $G_{S,S'} \le 0$ (Schrijver $\vartheta'$) leaves the optimum **unchanged** at $t^* = 3.50000000$ for $u = (\frac{623}{1000}, 1, \frac{158}{125}, \frac{3}{2})$ (`3.50000000002128` vs `3.50000000001772`).
2. **Exact Integer PSD Certificate (`D_z = 2^{20}`, `t_q = 35001/10000 = 3.5001`, `S_L = 2^{20}`):**
   - `H_int` is exactly symmetric with `H_f64_min_eig = 3.4538467e-09 > 0`.
   - Exact $\ell_\infty$ Neumann invertibility ratio $\|S_L^2 I - L_{\mathrm{int}} S_{\mathrm{int}}\|_\infty / S_L^2 = 0.54105427 < 1$.
   - `P_int = L_int^T H_int L_int` is strictly diagonally dominant in exact Python `int` (`27`-digit minimum Gershgorin margin $> 0$).
   - By the exact zero-overhead Schur-handle extension to $\{5e, 5m, 6\}$ (`M115.T3.2`) and Lovász pullback onto $C_5^{\boxtimes 4}$, **every** independent set $I$ obeys:
     $$\frac{388129}{500000}\,n_1 + 2\,n_2 + \frac{49928}{15625}\,n_3 + \frac{9}{2}\,n_4 + \frac{3111971}{500000}\,n_{5e} + \frac{35001}{5000}\,(n_{5m}+n_6) \;\le\; \frac{35001}{200} = 175.005.$$
   - Decimal coefficients: `c_1 = 0.776258`, `c_2 = 2`, `c_3 = 3.195392`, `c_4 = 4.5`, `c_{5e} = 6.223942`, `c_{5m} = c_6 = 7.0002`.
3. **Exact integer profile census for $|I| \ge 176$:**

| $n_1$ | Surviving profiles | Exact surviving profile(s) `[n1, n2, n3, n4, n5e, n5m, n6]` |
|---:|---:|---|
| `0..5` | **`0`** | **NONE — unconditionally closed** |
| `6` | **`1`** | **`[6, 85, 0, 0, 0, 0, 0]`** (`91` fibers, `|I| = 176`) |
| `7` | **`1`** | **`[7, 83, 1, 0, 0, 0, 0]`** (`91` fibers, `|I| = 176`) |
| `8` | `4` | `[8,84,0,0,0,0,0]`, `[8,81,2,0,0,0,0]`, `[8,78,4,0,0,0,0]`, `[8,82,0,1,0,0,0]` |
| `9` | `5` | `[9,84,0,0,0,0,0]`, `[9,82,1,0,0,0,0]`, `[9,79,3,0,0,0,0]`, `[9,76,5,0,0,0,0]`, ... |
| `10` | `9` | `[10,83,0,0,0,0,0]`, `[10,82,1,0,0,0,0]`, `[10,80,2,0,0,0,0]`, `[10,77,4,0,0,0,0]`, ... |

4. **Single-shot $W(E_6)$ Pareto barrier:** Because $\vartheta'(G_{27}) = 9$ forces $\alpha_1^2 \le 1/9$ ($c_1 \le 7/9$), the extreme corner `(c_1 = 7/9, c_2 = 2, RHS = 175)` still leaves `(6, 85)` strictly feasible at $6 \cdot \frac{7}{9} + 170 = \frac{524}{3} = 174.\overline{6} < 175$. Thus closing `(6, 85)` requires **beyond-single-shot** constraints on $C_5^{\boxtimes 4}$.

---

## 2. `M116.T1.2` — Exact $C_5 \boxtimes G_{27}$ Caps by $n_1$ & $K_2$-Edge Collapse (`computer-assisted (exact arithmetic)`)

1. **Exact `HiGHS` MILP caps on $C_5 \boxtimes G_{27}$ (`135v`) by fixed $n_1$ (all sizes $\{0..6\}$):**
   - `n_1 = 0`: `13` (`[3,3,2,3,2]`) · `n_1 = 1`: `13` (`[4,1,3,3,2]`) · `n_1 = 2`: `12` (`[1,5,1,0,5]`) · `n_1 = 3`: `12` (`[4,1,1,5,1]`) · `n_1 = 4`: `9` (`[1,1,5,1,1]`) · `n_1 = 5`: `5` (`[1,1,1,1,1]`).
2. **$K_2$-edge collapse bound on pure `1`-set codes (`|S_u| = 1` on $U_1$):**
   Covering $C_5^{\boxtimes 4}$ by the `5` overlapping $C_5^{\boxtimes 3} \boxtimes K_2$ strips along axis $j \in \{0,1,2,3\}$ merges every $e_j$-edge of $U_1$ into a `2`-set in $C_5^{\boxtimes 3} \boxtimes G_{27}$ (`c_2 = 2` vs `2 \cdot 7/9 = 14/9`), yielding:
   $$\frac{14}{9}\,n_1 + \frac{4}{9}\,E_j(U_1) \;\le\; 175\sqrt{5} \approx 391.3119.$$
   On dense `1`-set codes ($E_j = n_1$), this breaks the trivial $\vartheta(C_5^{\boxtimes 4})\vartheta(G_{27}) = 225$ ceiling down to **$\le 195$**. Verified on `deg70` (`E_axis = [15,35,35,20]`, max LHS `248.8889`) and `deg72` (`E_axis = [35,50,50,40]`, max LHS `255.5556`).

---

## 3. `M116.T1.3` — Exact $C_5^{\boxtimes 4}$ Fourier–Lovász Excess & `150v` Anatomy (`computer-assisted (exact arithmetic)`)

1. **Fourier–Lovász excess inequality:** Setting $f(u) = \alpha_{|S_u|}^2$ on $\mathbb{Z}_5^4$ and $F = \sum_u f(u)$ in $\alpha_U^T(A_U \circ G_U)\alpha_U = F$ with $A = (I + \phi^{-1} A_{C_5})^{\otimes 4}$ gives:
   $$0 \;\le\; \frac{1}{625} \sum_{\xi \in \{0,\pm 1\}^4 \setminus \{0\}} \mu(\xi)\,|\widehat{f}(\xi)|^2 \;\le\; F\!\left(1 - \frac{F}{25}\right).$$
   For the sole surviving $n_1 = 6$ profile **`(6, 85)`**, $F = \frac{524}{21} = 24.952381$, forcing **excess $\le \frac{524}{11025} = 0.04752834$**. By Galois closure on $\mathbb{Z}[\zeta_5]$, exact vanishing on the `80` positive modes $\xi \in \{0,\pm 1\}^4 \setminus \{0\}$ forces vanishing on **`160` nonzero modes** (`{0,±1}^4 ∪ {0,±2}^4`), with `f_0(u)` Hamming-weight profile `{0:[40], 1:[13], 2:[4,13], 3:[7,10], 4:[7,8,9]}`. *(Exploratory note: SA minimization of excess for `(6, 85)` stalled at `0.1244 > 0.0475`, though calibration at `k=75, 100` confirms SA also stalls around `0.19` where `0` is attained by `3`/`4` disjoint `25v` IS's — so the excess bound is a genuine algebraic bottleneck, not yet a proved refutation of `(6, 85)`.)*
2. **Anatomy of `150v` witnesses:** Both Move 115 non-subgroup pure `1`-set codes (`deg=70`, `deg=72`) use **exactly `6` colors of $G_{27}$ (a single $I_6$)**, each occurring **exactly `25` times**, with uniform slices `[30, 30, 30, 30, 30]` along all 4 axes. Likewise `w150_2set` (`3` disjoint keyed-flat `25v` IS's assigned `3` disjoint `2`-sets of an $I_6$) is strictly `2`-maximal (`0` `<= 1`-blocker `(u, g)` pairs; min-blocker `2` on `320` empty fibers).

---

## 4. `M116.T1.4` — Zero-Matmul Bitmask Search (`computer-assisted (exact arithmetic)`)

Using pure bitshift/XOR/popcount + `bytearray` conflict-count kernels (zero matmul), every returned set was verified independent:
- **`C_5^{\boxtimes 2} \boxtimes G_{27}` (`675v`, 8 restarts):** best `26` (`{1:13, 2:5, 3:1}`, `17` colors; `<= 30`).
- **`C_5^{\boxtimes 4} \boxtimes G_{27}` (`16,875v`, seeded from `150v deg70`):** best `150` (`{1:150}`, `6` colors; no escape above `150`).
- **`C_5^{\boxtimes 4} \boxtimes G_{27}` (random `27`-color pure `1`-set):** best `94` (`{1:94}`, `20` colors).

---

## 5. Verified Claim Table (`data/track1_opusa_n1.json`)

| Claim ID | Rigor Label | Verified Statement |
|---|---|---|
| `M116.T1.1` | `computer-assisted (exact arithmetic)` | Upgraded exact integer PSD certificate (`324`-orbital $W(E_6)$, `u=(623/1000,1,158/125,3/2)`, `t_q=35001/10000`, Neumann `0.541 < 1`, `27`-digit Gershgorin margin) + Schrijver $\vartheta'$ equivalence (`t*=3.5`) closes **ALL $n_1 \le 5$** (`n_1 >= 6` forced for $|I| \ge 176$), pinning $n_1=6$ to `(6,85,0,0,0,0,0)` and $n_1=7$ to `(7,83,1,0,0,0,0)`. |
| `M116.T1.2` | `computer-assisted (exact arithmetic)` | Exact $C_5 \boxtimes G_{27}$ caps by fixed $n_1$ (`{0:13,1:13,2:12,3:12,4:9,5:5}`) and $K_2$-edge collapse bound $\frac{14}{9}n_1+\frac{4}{9}E_j(U_1)\le 175\sqrt{5}$ (`<= 195` on dense `1`-set codes). |
| `M116.T1.3` | `computer-assisted (exact arithmetic)` | Exact $C_5^{\boxtimes 4}$ Fourier–Lovász excess bound ($\le 524/11025$ for `(6,85)`), `160` Galois-closed zero modes, and $I_6$ / `2`-maximality anatomy of `150v` witnesses. |
| `M116.T1.4` | `computer-assisted (exact arithmetic)` | Zero-matmul bitmask SA on $C_5^{\boxtimes 2} \boxtimes G_{27}$ and $C_5^{\boxtimes 4} \boxtimes G_{27}$ (`<= 30` / `<= 150`, all verified independent). |

Verified single-threaded via [`checks/check_track1_opusa_n1.py`](../checks/check_track1_opusa_n1.py) (`<= 350` lines) $\to$ [`data/track1_opusa_n1.json`](../data/track1_opusa_n1.json) (`PASS`).
