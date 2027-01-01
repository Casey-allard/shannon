# Move 113 Track 1 (`S1` Upper) — Discrete $\mathbb{Z}_7$ Bianchi Vortex-Membrane Dichotomy on $(U_3(j), \chi_j)$

**Campaign:** Move 113 (`2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin`) · **Baseline Commit:** `37d5b3be8ada7072bc632b28751b10f4e14fda31`  
**Corridor (UNCHANGED):** `3.258858884021` (Move 101 Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954` (`proved (Lean)`). Lean 4 certified lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track1_bianchi_membranes.py`](../checks/check_track1_bianchi_membranes.py) $\to$ [`data/track1_bianchi_membranes.json`](../data/track1_bianchi_membranes.json) (`PASS` under strictly single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, sparse tuple checks for `I_108`, `I_367`, `d6_1109`, `C5_tree7/9`, and $C_9^{\boxtimes 3}$, `allow_nan=False`).  
**Cross-Family `agy` Council:** Two isolated `mktemp -d` adversarial review rounds (`gemini-4-neon-medium` in Round 1, `claude-opus-5-5-medium` in Round 2, zero raw transcripts committed). Gemini sharpened the Cross-Axis Weak-Wall Vortex Bound constant from $C = 26$ down to $C = 6$ ($\rho_V^{\mathrm{nom}} \le 18\varepsilon$) and derived the full-plaquette denominator repair $\rho_V^{\mathrm{full}} \le \frac{72\varepsilon}{1 - 4\varepsilon}$ ($\varepsilon < 1/4$); Opus caught a false pointwise target-box claim in our initial Type-0 ($k = 0$) lemma via a 7-point $C_7^{\boxtimes 3}$ counterexample and supplied the orientation-free column-window injection repair preserving $C = 6$ identically, while verifying that neither branch closes `G-a` on $r \in [2, r_0(\delta)]$ or $\Theta(C_7) < \vartheta_7$ unconditionally.

---

## 0. Prior-Art Lookup, Broken Closed Assumptions, & $\Theta(C_7)$ Implication

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
Ran:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Bianchi holonomy vortex membrane U_3 weak-wall G-a"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "holonomy"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "Bianchi holonomy vortex membrane U_3 weak-wall"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "U_3 holonomy d6_1109" --code`

Reviewed Move 111 `TRACK1_HN_TUNNELING_REPAIR.md` (`Thms P1.1–P1.4`, `M111.T1.3` Partial-Locking Rigidity & 9-ring $O(1/n)$ stability, `M111.T1.4` `T_MDS`, `M111.T1.5` Screw-Dislocation Vortex Lemma) and Move 112 `TRACK1_OPEN_LEMMA_T2_GA.md` (`M112.T1.4–T1.5`, `r \in [2, r_0(\delta)]`, `{0,2,4}^{(1-\lambda)n} \times I_{10}^m` slope `0.526803`) & `TRACK3_TUNNELING_7CHAIN_S4.md` (`d6_1109` `20,430/20,430` weak-wall vortices).

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks **`B100` / `B105` / `M111.T1.3`** (which analyzed single 2D plaquettes and local 7/9-rings with an $O(1/n)$ loss factor) by imposing the exact **3D cube Discrete Bianchi Identity** ($\sum_{\square \in \partial c} w(\square) = 0$) and cross-axis weak-wall charging on the $(n-1)$-dimensional box complex $(U_3(j), \chi_j)$ across all $n$ axes simultaneously.

### 0.2 Implication to $\Theta(C_7)$ (With Quantifiers)
- **Positive conditional implication:** Any sequence $I_n \subseteq C_7^{\boxtimes n}$ whose mean vortex-plaquette density per nominal 3-cluster plaquette obeys $\rho_V^{\mathrm{nom}}(I_n) := \frac{\sum_j |V(j)|}{\frac{1}{3} n(n-1)(n-2) 2^{n-2}|I_n|} \ge c_V > 0$ (or $\rho_V^{\mathrm{full}} \ge c_V > 0$) is **unconditionally** forced by `M113.T1.4` to satisfy $\varepsilon(I_n) = 2 - F(1/2) \ge c_V / 18 > 0$ (dimension-freely, with **no** $(n-1)$ loss), which would block `Shallow Trap A` and supply the missing $\delta_0 > 0$ defect floor in `G-a` (`M112.T1.4`).
- **Obstruction outcome (verified here):** Neither vortex-freeness ($w \equiv 0$, nor even global integer height lifts $\tilde{\chi}_j : U_3(j) \to \mathbb{Z}$ on all $n$ axes) nor 3D Bianchi conservation closes `G-a` on $r \in [2, r_0(\delta)]$ or $\Theta(C_7) < \vartheta_7$, because: (i) globally height-liftable codes beat $3$ (`I_{10}^{\otimes m}` at $\sqrt{10} = 3.162278$, `PTS32_GLOBAL_LIFT` at $32^{1/3} = 3.174802$), (ii) `{0,2,4}^{(1-\lambda)n} \times I_{10}^m` achieves $\varepsilon = 0.10\lambda \to 0$ with $w \equiv 0$ at slope $0.526803$, (iii) `T_MDS(B, L)` ($L \ge 2$) escapes via $U_3 = \emptyset, \varepsilon = 2.0$, and (iv) sparse Bianchi-closed membrane gases ($\rho_V = \Theta(\varepsilon)$) survive at $\varepsilon = O(\delta)$. Closing `G-a` therefore requires either an all-$n$ height-function / surface-tension bound for $w \equiv 0$ at $\varepsilon = O(\delta)$ or an energetic suppression of sparse closed vortex membranes.

### 0.3 Executive Claims Table

| Claim ID | Rigor Label | Verified | Summary |
|---|---|---|---|
| **`M113.T1.1`** | `proved (written proof, independently reviewed)` | `true` | Exact Discrete $\mathbb{Z}_7$ Gauge Field & 3D Cube Bianchi Identity: $w(\square) \in \{-7,0,+7\}$ and $\sum_{\square \in \partial c} w(\square) = 0$ in $\mathbb{Z}$ on every full 3D cube in $U_3(j)$ ($n \ge 4$), forcing even vortex-face counts $\{0,2,4,6\}$ per cube and zero interior membrane endpoints. |
| **`M113.T1.2`** | `computer-assisted (exact arithmetic)` | `true` | Exact Bianchi & Weak-Wall Certification across benchmarks: `0` Bianchi violations across `0/0` cubes on `I_3..I_33` and all $C_5$ controls (`C5_2`, `C5_4_KF`, `C5_tree5/7/9` with `N_3=0, p_2=0`), and nontrivial positive 3D cubes on `I_108` (`42`, `34` active), `I_367` (`1,428`, `1,148`), `d6_1109` (`45,008`, `16,329`), and `I_10^2` (`420`, `0`), with `100%` weak-wall ($k \le 1$) vortices on `I_33..d6_1109`. |
| **`M113.T1.3`** | `refuted` | `true` | Vortex-Free Branch Refutations: (a) $w \equiv 0 \not\Rightarrow$ global height lift (`30`-pt $C_7^3$ witness has `0` nonzero plaquettes across all 3 axes yet $\pm 7$ staircase toroidal holonomy on all 3 axes); (b) global height lifts on all $n$ axes $\not\Rightarrow$ rate $\le 3$ (`I_{10}^{\otimes m}` at $\sqrt{10} = 3.162278$ and `32`-pt $C_7^3$ global-lift witness at $32^{1/3} = 3.174802 > 3$). |
| **`M113.T1.4`** | `proved (written proof, independently reviewed)` | `true` | Sharpened Cross-Axis Weak-Wall Vortex Bound ($C = 6$): every nonzero vortex plaquette has a $k=1$ edge ($\le 2$ per 7-ring, forcing $\ge 1$ $N_1 \cup N_2$ defect on axis $j$) or a $k=0, \tilde{d}_7 \neq 0$ edge ($S_0 \cup S_1$ hits all 7 windows, injective column-window charging on axis $i$ with multiplicity $\le 1$), proving $\sum_j |V(j)| \le 6\,n(n-1)(n-2)\,2^{n-2}|I_n|\,\varepsilon$, $\rho_V^{\mathrm{nom}} \le 18\varepsilon$, and $\rho_V^{\mathrm{full}} \le \frac{72\varepsilon}{1 - 4\varepsilon}$ ($\varepsilon < 1/4$). |
| **`M113.T1.5`** | `proved (written proof, independently reviewed)` | `true` | Benchmark Tax Audit & Surviving Obstructions: `T_MDS(B, L)` ($L \ge 2$) gives $U_3 = \emptyset, \varepsilon = 2.0$; $I_{10}^{\otimes m}$ and $\{0,2,4\}^{(1-\lambda)n}\times I_{10}^m$ evade vortices identically at $w \equiv 0$; straight periodic vortex tubes are impossible ($\sum c_j \le 20 < 21$); sparse Bianchi-closed vortex gases and height-liftable families at $\varepsilon = O(\delta)$ remain open obstructions. |

---

## 1. Discrete $\mathbb{Z}_7$ Gauge Field & Exact 3D Cube Bianchi Identity (`M113.T1.1`, `M113.T1.2`)

For any independent set $I_n \subseteq C_7^{\boxtimes n}$ and axis $j \in [n]$, each $(n-1)$-box $u \in \mathbb{Z}_7^{n-1}$ represents $\mathrm{box}_j(u) := \prod_{i \neq j}\{u_i, u_i+1\}$ (modulo $7$), with occupancy $c_j(u) := |I_n \cap \mathrm{box}_j(u)| \in \{0,1,2,3\}$ and $N_m(j) := \#\{u : c_j(u) = m\}$. The defect density is $\varepsilon_j := 2 - F(1/2; j) = \frac{2N_1(j) + 2N_2(j)}{2^{n-1}|I_n|}$, with average $\varepsilon := \frac{1}{n}\sum_{j=1}^n \varepsilon_j$.

On the 3-cluster subcomplex $U_3(j) := \{u \in \mathbb{Z}_7^{n-1} : c_j(u) = 3\}$:
1. **$\mathbb{Z}_7$ Gauge Field:** Every $u \in U_3(j)$ projects on coordinate $j$ to a unique triple $\{\chi_j(u)-2, \chi_j(u), \chi_j(u)+2\} \pmod 7$ with center $\chi_j(u) \in \mathbb{Z}_7$.
2. **Minimal-Residue Connection & Wall Count:** Across any edge $e = (u, u+e_i)$ in $U_3(j)$ ($i \in [n]\setminus\{j\}$), let $k(e) := \#\{y \in I_n \cap \mathrm{box}_j(u) : y_i = u_i + 1\} \in \{0,1,2,3\}$ be the shared wall count and let $\tilde{d}_7(u \to u+e_i) := \mathrm{s7\_signed}(\chi_j(u+e_i) - \chi_j(u)) \in \{-3,-2,-1,0,1,2,3\}$. Because $7$ is odd, $\tilde{d}_7(-x) = -\tilde{d}_7(x)$ identically on $\mathbb{Z}_7$. By `Thm P1.4`: $k \ge 1 \implies \tilde{d}_7 \notin \{\pm 1\}$; $k \ge 2 \implies \tilde{d}_7 \in \{0, \pm 2\}$; $k = 3 \implies \tilde{d}_7 = 0$.
3. **Oriented 2D Plaquette Vorticity:** For every full 2D plaquette $\square = (u; a_1 < a_2)$ whose 4 vertices $\{u, u+e_{a_1}, u+e_{a_1}+e_{a_2}, u+e_{a_2}\}$ lie in $U_3(j)$,
   $$w(\square) := \tilde{d}_7(u \to u+e_{a_1}) + \tilde{d}_7(u+e_{a_1} \to u+e_{a_1}+e_{a_2}) + \tilde{d}_7(u+e_{a_1}+e_{a_2} \to u+e_{a_2}) + \tilde{d}_7(u+e_{a_2} \to u).$$
   Since $\sum \tilde{d}_7 \equiv 0 \pmod 7$ and each $|\tilde{d}_7| \le 3$ gives $|w(\square)| \le 12 < 14$, we have $w(\square) \in \{-7, 0, +7\}$ strictly.

**Theorem `M113.T1.1` (Discrete Bianchi Identity & Membrane Conservation — `proved`):**
For every elementary 3D cube $c = (u; a_1 < a_2 < a_3)$ whose 8 vertices lie in $U_3(j)$ ($n \ge 4$), orienting $\partial c$ outward yields the exact integer identity:
$$\sum_{\square \in \partial c} w(\square) = w_{12}(u+e_{a_3}) - w_{12}(u) - w_{13}(u+e_{a_2}) + w_{13}(u) + w_{23}(u+e_{a_1}) - w_{23}(u) = 0 \quad \text{in }\mathbb{Z}.$$
*Proof:* Each of the 12 edges of $c$ lies in exactly two oriented faces of $\partial c$ with opposite traversal directions. Since $\tilde{d}_7(-x) = -\tilde{d}_7(x)$ for all $x \in \mathbb{Z}_7$ (zero ambiguity because $7$ is odd), every edge cancels identically in $\mathbb{Z}$. Consequently, every full 3D cube in $U_3(j)$ has an even number ($\in \{0,2,4,6\}$) of nonzero vortex faces with equal counts of $+7$ and $-7$ fluxes, so the dual $(n-3)$-dimensional vortex-membrane $*w$ has $\partial_{\mathrm{dual}}(*w) = 0$ inside $K_3(j)$ and can only terminate on incomplete 3D cubes touching defect boxes $v \notin U_3(j)$ ($c_j(v) \le 2$). $\square$

### Empirical Certification (`M113.T1.2` — `computer-assisted (exact arithmetic)`)

| Benchmark | $q, n, M$ | Rate | $\varepsilon$ | $N_3$ | Plaq. $w \neq 0$ / Tot | Weak Wall $k \le 1$ | Cubes $w_{\partial} \neq 0$ / Tot | Cube Face Hist | Bianchi Viol. | Lift Fail |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C7_1_I3`** | `7, 1, 3` | `3.000000` | `0.000000` | `1` | `0 / 0` | `0` | `0 / 0` | `{}` | **`0`** | `0/1` |
| **`C7_2_I10`** | `7, 2, 10` | `3.162278` | `0.100000` | `12` | `0 / 0` | `0` | `0 / 0` | `{}` | **`0`** | `0/2` |
| **`C7_3_I33`** | `7, 3, 33` | `3.207534` | `0.202020` | `107` | `14 / 36` | **`14 / 14 (100%)`** | `0 / 0` | `{}` | **`0`** | `3/3` |
| **`C7_4_I108`** | `7, 4, 108` | `3.223710` | `0.304977` | `838` | `232 / 713` | **`232 / 232 (100%)`** | **`34 / 42`** | `{0:8, 2:29, 4:5}` | **`0`** | `4/4` |
| **`C7_5_I367`** | `7, 5, 367` | `3.257866` | `0.352725` | `6749` | `3586 / 10873` | **`3586 / 3586 (100%)`** | **`1148 / 1428`** | `{0:280, 2:904, 4:244}` | **`0`** | `5/5` |
| **`C7_6_1109`** | `7, 6, 1109` | `3.217278` | `0.412299` | `46837` | `20430 / 141349` | **`20430 / 20430 (100%)`** | **`16329 / 45008`** | `{0:28679, 2:15057, 4:1272}` | **`0`** | `6/6` |
| **`C5_2..tree9`** | `5, 2..9, 5..1250` | `2.187..2.236` | `0..0.187` | **`0`** | **`0 / 0`** | `0` | **`0 / 0`** | `{}` | **`0`** | `0` |

Note also on `I_{367}` and `d6_1109`, **100%** of vortex plaquettes (`3586/3586` and `20430/20430`) border at least one incomplete 3D cube (`vortices_interior_full = 0`), whereas `I_{108}` has `3` interior vortex plaquettes (`229` boundary-touching).

---

## 2. Topological Dichotomy: Vortex-Free Branch Refutations (`M113.T1.3`)

1. **$w(\square) \equiv 0$ does NOT force a global integer height lift $\tilde{\chi}_j : U_3(j) \to \mathbb{Z}$ (`refuted`):**
   - Although `Thm P1.4` ($\sum_{t=0}^6 c_j(v',t) \le 20 < 21$) forbids any straight coordinate 7-ring from lying inside $U_3(j)$, $U_3(j)$ can still contain **staircase loops** winding around the torus $\mathbb{Z}_7^{n-1}$ (stepping transversely around defect boxes) with nonzero cohomology $[\omega_j] \in H^1(U_3(j); 7\mathbb{Z}) \setminus \{0\}$.
   - *Explicit Witness (`PTS30_VFREE_H1`, $M=30$ in $C_7^{\boxtimes 3}$):* Verified independent in $C_7^{\boxtimes 3}$, with **`0 / 8` nonzero plaquettes** ($w(\square) \equiv 0$ on every full 2D plaquette across all 3 axes), yet BFS on the actual edge complex $E(U_3(j))$ exhibits staircase cycles of holonomy `+7` with toroidal winding `[7, 0]` on axis 0, `-7` with `[7, 0]` on axis 1, and `-7` with `[0, 7]` on axis 2 (`lift_fail_axes = 3/3`).
2. **Global integer height lifts $\tilde{\chi}_j : U_3(j) \to \mathbb{Z}$ on ALL $n$ axes do NOT lock the rate to $\le 3$ (`refuted`):**
   - *Witness 1 (`I_{10}^{\otimes m}`, $n = 2m$):* On $I_{10}$, $U_3(j)$ is a 6-vertex path (`span = 4`); on $I_{10}^{\otimes m}$, every $u \in U_3(j)$ splits into the active $C_7^{\boxtimes 2}$ factor and $(m-1)$ size-1 boxes, pulling back the global lift $\tilde{\chi}_j \in \mathbb{Z}$ across all $2m$ axes (`I10_sq` at $d=4$: `420` full 3D cubes, `0/1824` vortices, `lift_fail_axes = 0/4`), while achieving packing rate **$\sqrt{10} = 3.162278 > 3$** and constant $\varepsilon = 0.10$.
   - *Witness 2 (`PTS32_GLOBAL_LIFT`, $M=32$ in $C_7^{\boxtimes 3}$):* Verified independent in $C_7^{\boxtimes 3}$ with `0 / 43` nonzero plaquettes and **`lift_fail_axes = 0/3`** (`max_height_span = 5`), achieving rate **$32^{1/3} = 3.174802 > \sqrt{10} > 3$** (and tensoring `PTS32_GLOBAL_LIFT^{\otimes m}` lifts this to all $3m$ with `0` vortices and global lifts on all axes).

---

## 3. Vortex-Rich Branch: Sharpened Cross-Axis Weak-Wall Bound (`M113.T1.4`)

**Theorem `M113.T1.4` (`proved (written proof, independently reviewed)`):**
For every $n \ge 3$ and every independent set $I_n \subseteq C_7^{\boxtimes n}$, let $V(j) := \{\square \in K_3^{(2)}(j) : w(\square) \neq 0\}$ and $P_{\mathrm{full}}(j) := K_3^{(2)}(j)$. Then:
$$\sum_{j=1}^n |V(j)| \le 6\,n(n-1)(n-2)\,2^{n-2}|I_n|\,\varepsilon.$$
Normalizing against the nominal plaquette upper bound $P_{\mathrm{nom}} := \sum_j \binom{n-1}{2}\frac{2^{n-1}|I_n|}{3} = \frac{1}{3}n(n-1)(n-2)2^{n-2}|I_n|$ and against the actual full-plaquette count $P_{\mathrm{full}} := \sum_j |P_{\mathrm{full}}(j)|$:
$$\rho_V^{\mathrm{nom}} := \frac{\sum_{j=1}^n |V(j)|}{P_{\mathrm{nom}}} \le 18\,\varepsilon \quad (\forall n \ge 3),\qquad \rho_V^{\mathrm{full}} := \frac{\sum_{j=1}^n |V(j)|}{P_{\mathrm{full}}} \le \frac{72\,\varepsilon}{1 - 4\,\varepsilon} \quad \Big(\varepsilon < \frac{1}{4}\Big).$$

*Proof (Incorporating Gemini's $C = 6$ & $P_{\mathrm{full}}$ Sharpening and Opus's Type-0 Repair):*
1. **Weak-Wall Classification:** Since $w(\square) = \pm 7$ is odd, $\partial\square$ contains an edge $e = (u, u+e_i)$ with odd $\tilde{d}_7(e)$. By `Thm P1.4`, $k(e) \ge 2 \implies \tilde{d}_7(e) \in \{0, \pm 2\}$ (even), so either $k(e) = 1$ (Type 1) or $k(e) = 0$ with $\tilde{d}_7(e) \neq 0$ (Type 0).
2. **Type 1 ($k = 1$, $C_1 = 4$):** Along the $i$-7-ring through $u$, slice counts $a_t$ satisfy $a_{t+1} = 1$ and $c_t = c_{t+1} = 3$, forcing $(a_t, a_{t+1}, a_{t+2}) = (2, 1, 2)$.
   - *Defect existence:* If all 7 boxes had $c_s \in \{0, 3\}$, then $a_s \notin \{0, 3\}$ propagates $a_{s+1} = 3 - a_s \in \{1, 2\}$ around the odd cycle $\mathbb{Z}_7$, forcing all 7 boxes to have $c_s = 3$ ($\sum c_s = 21 > 20$), contradicting `Thm P1.4`. Hence the 7-ring contains $\ge 1$ defect box $v \in N_1(j) \cup N_2(j)$.
   - *Multiplicity $\le 2$:* The centers $s$ of $(2, 1, 2)$ patterns are non-adjacent in $C_7$; three centers would force $\{0, 2, 4\}$ up to rotation, giving $a_5 = a_6 = 2$ and $c_5 = 4 > 3$, impossible. Each $v \in N_1(j) \cup N_2(j)$ lies in $n-1$ 7-rings, and each edge lies in $2(n-2)$ plaquettes, charging at most $2(n-1) \cdot 2(n-2) = 4(n-1)(n-2)$ Type-1 plaquettes per defect box in $N_1(j) \cup N_2(j)$.
3. **Type 0 ($k = 0, \tilde{d}_7 \neq 0$, $C_0 = 2$ — Opus Column-Window Injection):** Fix $i \neq j$ and an $(n-2)$-box $u_{-i}$ in which $e = (u, u+e_i)$ is a Type-0 edge. Its projection to $(x_i, x_j)$ is independent in $C_7^{\boxtimes 2}$ (size $\le 10$, so $\sum_{t=0}^6 c_i(u_{-i}, t) \le 20$). Since $e$ has $k = 0$ and $\chi_j(u) \neq \chi_j(u+e_i)$, the two slices $x_i = u_i$ and $x_i = u_i+2$ carry distinct 3-element maximal independent sets $S_0 \neq S_1$ in $C_7$. Because $\{5, 6\}$ is the unique adjacent pair missed by $\{0, 2, 4\}$ and every other 3-element IS hits $\{5, 6\}$, $S_0 \cup S_1$ hits **every** adjacent window $\{t, t+1\} \subset \mathbb{Z}_7$, forcing $c_i(u_{-i}, t) \ge 1$ for all $t \in \mathbb{Z}_7$.
   - *1-edge case:* $\sum c_i \le 20 < 21$ forces $\ge 1$ defective window $v \in N_1(i) \cup N_2(i)$ in column $u_{-i}$.
   - *2-edge case:* Since $A_3 := \{s : a_s = 3\}$ is independent in $C_7$, $|A_3| \le 3$, so at most two Type-0 edges can occur in column $u_{-i}$, which forces $A_3 = \{0, 2, 4\}$ up to rotation. Because $S_0 \neq S_2$ (or $S_2 \neq S_4$) and $N[S_s] = \mathbb{Z}_7$, slices $\{1, 3, 5, 6\}$ are completely blocked, so the column has **exact** size $9$ ($\sum_{t=0}^6 c_i = 18 \implies \sum_t (3 - c_i) = 3$). With $c_i \ge 1$ ($3 - c_i \le 2$) everywhere, at least **2** windows must lie in $N_1(i) \cup N_2(i)$.
   - Hence every Type-0 edge in column $u_{-i}$ maps injectively to a distinct defect box $v \in N_1(i) \cup N_2(i)$ in that column. Summing over $n-1$ choices of $j \neq i$ and $2(n-2)$ plaquettes per edge charges at most $2(n-1)(n-2)$ Type-0 plaquettes per defect box in $N_1(i) \cup N_2(i)$.
4. **Total & $P_{\mathrm{full}}$ Denominator:** Combining $C = C_1 + C_0 = 6$ with $N_1 + N_2 = 2^{n-2}|I_n|n\varepsilon$ yields $\sum_j |V(j)| \le 6 n(n-1)(n-2)2^{n-2}|I_n|\varepsilon$ and $\rho_V^{\mathrm{nom}} \le 18\varepsilon$. For $P_{\mathrm{full}}$ when $\varepsilon < 1/4$: each $x \in I_n$ has $(n-1)$-hypercube $Q_{n-1}(x) = \prod_{i\neq j}\{x_i-1, x_i\}$ with $\binom{n-1}{2}2^{n-3}$ 2D faces, all avoiding $N_0(j)$. At most $\binom{n-1}{2}(N_1(j) + 2N_2(j))$ pairs $(x, \square)$ hit $N_1(j) \cup N_2(j)$, and each full plaquette contains $\le 3$ codewords $x$ in $\bigcap_{v \in \square}\mathrm{box}_j(v)$, giving $P_{\mathrm{full}} \ge \frac{1}{12}(1 - 4\varepsilon)n(n-1)(n-2)2^{n-2}|I_n|$ and $\rho_V^{\mathrm{full}} \le \frac{72\varepsilon}{1 - 4\varepsilon}$. $\square$

*Note on Cross-Axis Coupling (`PTS12_AX0_VORTEX`):* Our explicit 12-point witness in $C_7^{\boxtimes 3}$ has $\varepsilon_0 = 0.0$ ($N_1(0) = N_2(0) = 0$) yet carries a Type-0 $+7$ vortex on axis 0, directly forcing $\varepsilon_1 = \varepsilon_2 = 1.166667 > 1$ on axes 1 and 2 — illustrating why cross-axis charging to $N_1(i) \cup N_2(i)$ is structurally indispensable.

---

## 4. Benchmark Tax Audit & Surviving Obstructions (`M113.T1.5`)

| Family | $n, M$ | Rate | $\varepsilon$ | $N_3$ | Vortices | Cubes | Tax Mechanism / Dichotomy Outcome |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`T_MDS(I_3, 3)`** | `3, 9` | `2.080084` | **`2.000000`** | **`0`** | `0 / 0` | `0 / 0` | Evades vortices by destroying all 3-clusters ($U_3 = \emptyset$, maximal $\varepsilon = 2$). |
| **`T_MDS(I_{10}, 2)`** | `4, 10` | `1.778279` | **`2.000000`** | **`0`** | `0 / 0` | `0 / 0` | Same for any $L \ge 2$: distinct codewords differ in $\ge 2$ blocks ($\ell_\infty \ge 2$ twice). |
| **`I_{10}^{\otimes 2}`** | `4, 100` | `3.162278` | `0.100000` | `960` | **`0 / 1824`** | `0 / 420` | Vortex-free ($w \equiv 0$, global lifts `0/4` fail); rate $\sqrt{10} < \Theta$. |
| **`I_3 \times I_{10}`** | `3, 30` | `3.107233` | `0.066667` | `112` | **`0 / 71`** | `0 / 0` | $\{0,2,4\}^{(1-\lambda)n}\times I_{10}^m$ ($\lambda=2/3$): $w \equiv 0$, rate $3 e^{0.526803\varepsilon}$. |
| **`I_3^{\otimes 2} \times I_{10}`** | `4, 90` | `3.080070` | `0.050000` | `912` | **`0 / 1812`** | `0 / 460` | Same (`\lambda = 1/2`), $\rho_V = 0$, $G$-a slope `0.526803` preserved identically. |
| **`PTS30_VFREE_H1`** | `3, 30` | `3.107233` | `0.377778` | `78` | **`0 / 8`** | `0 / 0` | $w \equiv 0$ everywhere, yet staircase $H^1$ winding $\pm 7$ blocks global height lift. |
| **`PTS32_GLOBAL_LIFT`** | `3, 32` | `3.174802` | `0.213542` | `104` | **`0 / 43`** | `0 / 0` | Global integer height lift on all 3 axes (`span=5`) beats $\sqrt{10}$ and $3$. |
| **`PTS12_AX0_VORTEX`** | `3, 12` | `2.289428` | `0.777778` | `16` | `1 / 9` (`k0`) | `0 / 0` | $\varepsilon_0 = 0$ with Type-0 vortex forces $\varepsilon_1 = \varepsilon_2 = 7/6$ cross-axis. |

### Exact Surviving Obstructions to `G-a` and $\Theta(C_7) < \vartheta_7$
1. **No straight periodic vortex tubes:** `Thm P1.4` ($\sum_{t=0}^6 c_j(v',t) \le 20 < 21$) forbids any straight coordinate 7-ring inside $U_3(j)$, so no periodic vortex tube along a coordinate axis can avoid defect boxes.
2. **Why `G-a` (`r in [2, r_0(\delta)]`) & $\Theta(C_7) < \vartheta_7$ remain open:**
   - *Sparse vortex-membrane gases:* 3D Bianchi conservation ($\delta w = 0$) still permits an exact 2-cocycle edge-bubble $w = \delta(7\mathbf{1}_e)$ around a weak-wall edge $e$ (supported on $2(n-2)$ plaquettes) or minimal closed codimension-2 loops at density $\rho_V = \Theta(\varepsilon)$, saturating `M113.T1.4` at $\varepsilon = O(\delta)$ without forcing $\Omega(1)$ defects.
   - *Globally height-liftable regime:* Whenever $w \equiv 0$, both 3D Bianchi and `M113.T1.4` vanish identically ($0 \le 6\dots\varepsilon$), while `M113.T1.3` shows globally height-liftable codes already exceed $3$. Closing `G-a` requires a new **height-gradient / surface-tension inequality** forcing $\varepsilon = \Omega(1)$ (or rate $< \vartheta_7$) in the $w \equiv 0$ branch, plus an energetic suppression of sparse closed vortex membranes.

---

## 5. Full §3.2 A3 Calibration Gauntlet (`PASS`)

| Control | Reference | Track 1 Verified Result | Status |
|---|---|---|---|
| `selftest`, `K_1..K_6_bar` | `calibration_suite.py` | `selftest = PASS`; `K_m_bar = 1.0..6.0` | **PASS** |
| `W32.3`, `P_6`, `H_8` | `vt_P6 = 3`, `vt_H8 <= 3.301694` | `W32.3` strict `3.28 -> 2.134146` ok; `P_6 = 3.000000`; `H_8 = 3.30169438` | **PASS** |
| `G_27` | `rk = 7`, `vt = 9`, $\alpha = 6$ | `rk = 7` (exact `Fraction`), `vt = 9.00000009` | **PASS** |
| `C_5^2`, `C_5^4_KF`, `C5_tree5/7/9` | `M = 5, 25, 50, 250, 1250` | `N_3 = 0, p_2 = 0, 0/0` plaquettes & cubes on all $C_5$ | **PASS (exact)** |
| `d = 20` `C_5` `RADIUS` tree | $\mu > 1$ | Exact `32505856/9765625 = 3.3286 > 1` | **PASS (exact)** |
| Paley `P_13^2`, `P_17^2` | $\Theta = \sqrt{p}$ | `vt(P_13)=3.605551`, `vt(P_17)=4.123106`, exact IS `13, 17` | **PASS (exact)** |
| `C_9^{\boxtimes 3}` (`729v`) | `I_64` + 4-pt $\psi^{(9)}(0)=1$ | Sparse IS verified; `|psi(0)-1| = 6.66e-16` | **PASS (exact)** |

---

## 6. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin/checks/check_track1_bianchi_membranes.py
```
