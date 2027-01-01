# Track 3 — Multi-Step Weighted Slope $F_b = g - be$ on High-Imperfection Hosts & Coupled 7-Fiber Contact Converse

- **Campaign:** Move 119 (`research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/`)
- **Primary sources (`M100`, zero prior follow-up):**
  [`G273.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/G273.md) ·
  [`HOST_LOSS.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HOST_LOSS.md) ·
  [`INTERIOR_SLOPE.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/INTERIOR_SLOPE.md) ·
  [`SLOPE_ERASURE.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ERASURE.md) ·
  [`SLOPE_TABLES.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_TABLES.md) ·
  [`CONTACT_ODDS.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CONTACT_ODDS.md)
- **Standalone verifier:** [`checks/check_track3.py`](../checks/check_track3.py) (`PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, single-threaded, zero `wick` CPU, exit `0`, 15 s).
- **Corridor:** `3.258858884021 < Θ(C_7) <= 3.3176672073940954`. **No change to either capacity endpoint.**

## 0. Prior-Art Diagnostic, Broken Assumption, & Claim Ledger

- **Prior-art queries:** `atlas_query.py --search "HOST_LOSS imperfection ratio simultaneous 7-fiber contact"` returned `0` obstruction records. `archive_search.py "imperfection ratio simultaneous contact" --all` surfaced `M100/phase1_moves/HOST_LOSS.md` (and stage18/19 Gerke–McDiarmid imperfection probes, distinct from `F_b` weighted transition tables).
- **Broken assumption:**
  - *Part A:* `G273` / `SLOPE_ERASURE` tested only 1-step and 2-step columns on the single odd cycle $C_7$, and `HOST_LOSS` ruled out odd cycles $C_{2j+1}$ for $2j+1 \ge 11$ ($I \le 11/10$). Here we test exact imperfection ratios $\operatorname{imp}(H)$, exact 1-step column sums $\tau_1(H; b)$ via the identity $\tau_1(H; b) = \alpha_w(H \boxtimes C_7)$, and multi-step ($d = 1, 2, 3$) transition tables/spectral radii on **high-imperfection** hosts ($C_5, C_7, C_5^{\boxtimes 2}, G_{27}$), alongside the exact physical-code $b^*(d)$ curve for $I_3 \dots d_8(12{,}143)$.
  - *Part B:* `CONTACT_ODDS.md` warned against treating `G273`'s 7 cyclic fiber-contact matchings independently. Here we enforce **all 7 cyclic triple constraints** simultaneously (plus global 7-fiber distance-2 and distance-3 independence $\alpha_w(G_{\mathrm{all}}) \le B$) on real codes and construct an **explicit 7-word separated code in $C_7^{\boxtimes 5}$** whose suffix contact graph is $\overline{C_7}$ and passes every simultaneous combinatorial constraint with $F_b > +0.0535$ for all $b \le \beta$.

| Claim | Rigor Label | Result | Verification |
| :--- | :--- | :--- | :--- |
| **`M119.T3.1` (`M100` exact calibration + `HOST_LOSS` $I_{\mathrm{crit}}$)** | `certified` | Exact `Fraction` match to `M100`: $T = 3.3176672073940958$, $L = \log(7/6)$, $\beta = 0.652929971018$, $B = 41/61$; `R(0.647) > 3.259` (erasure), `R(0.650) > 3.2724` (interior), `R(0.6529) > 3.31713`; $I_{\mathrm{crit}}^{(1)} = 1.105710$, $I_{\mathrm{crit}}^{(3)} = 1.106047$ | `checks/check_track3.py` §1 |
| **`M119.T3.2` (Exact non-uniform $\operatorname{imp}(H)$ beats $n/(\alpha\omega)$)** | `certified` | $\operatorname{imp}(C_5^{\boxtimes 2}) \ge \mathbf{3/2 = 1.50}$ (`12`-vertex support, vs VT `5/4 = 1.25`); $\operatorname{imp}(G_{27}) \ge \mathbf{8/5 = 1.60}$ (induced Clebsch $\mathrm{SRG}(16,5,0,2) = G_{27} \setminus N[0]$, $\omega=2, \alpha=5$, vs VT `3/2 = 1.50`); $\operatorname{imp}(C_7^{\boxtimes 2}) = \operatorname{imp}(\overline{C_7^{\boxtimes 2}}) \ge 49/40 = 1.225$ | `checks/check_track3.py` §2 (exact `Fraction` QSTAB primal check) |
| **`M119.T3.3` (Physical-code $b^*(d)$ curve, $d = 1 \dots 8$)** | `checked` | Peaks at `I_367` (`d=5`, rate `3.257866`): **`opt_b* = 0.535715`** (`unif_b* = 0.535468`), leaving a **`+0.104285`** gap to `0.640` and **`+0.117214`** to $\beta = 0.652930$ (`max F_{0.64} = -0.080176`) | `checks/check_track3.py` §3 |
| **`M119.T3.4` (Exact 1-step column identity & $d=1..3$ high-imp host search)** | `proved (written)` + `checked` | $\tau_1(H; b) = \max_{y\text{ adm.}} \alpha_{a_y}(H \boxtimes C_7)$. Beats `STAB` on $C_5$ (`1.0571α`) & $C_7$ (`1.0142α`, `3.04263` at `0.64`, `3.03726` at `0.6529`), stays strictly below $\bar\chi_f(H)$ on all 4 hosts. No $d=1..3$ table achieves $\rho > 1$, `unw_rho > 3.258859`, or $\tau_d > \bar\chi_f(H)$ (best $\rho = 0.98397$, admissible $I_3$ ceiling) | `checks/check_track3.py` §4 |
| **`M119.T3.5` (Refutation of pure simultaneous 7-fiber contact converse)** | `proved (written)` + `refuted` | $\overline{C_7}$ embeds in $C_7^{\boxtimes k}$ iff $k \ge 4$ (exhaustive max `2` $C_7$-edges/coord; explicit `emb4`). With $r_i = 1/2, B = 1, y = \mathbf{1}/7$, it satisfies **all 7** cyclic bipartite matchings ($\nu_i = 0.5 = \mathrm{req}_i$) **and** exact integral 7-fiber independence ($\alpha_w(\overline{C_7}) = 1.0 = B$) while achieving **$Z = (7/6)^{1-b} > 1.0549$ ($F_b > +0.0535 > 0$) for all $b \le \beta$** | `checks/check_track3.py` §5 |

---

## 1. Exact `M100` Calibration (`certified`)

All `M100` rational brackets in `output_slope.py`, `interior_slope.py`, and `slope_erasure.py` were re-verified verbatim using `fractions.Fraction`:
- $u \in (0.55495813, 0.55495814)$ solves $u^3 - 2u^2 - u + 1 = 0$, $T = \vartheta(C_7) = \frac{7}{1+2u} = 3.3176672073940958$, $L = \log(7/6) = 0.154150679827$, $\beta = \log(T/3)/L = 0.652929971018 \in (0.6529, 0.653)$, $p = 61/20$, $B = 1 - 1/p = 41/61 = 0.672131147541$.
- **Conditional leaps to $\Theta(C_7)$:**
  - Any finite witness with $F_b > 0$ at $b = 0.647$ implies $\Theta(C_7) > 3.259$ (via `SLOPE_ERASURE`'s binary-hull tangent; `INTERIOR_SLOPE` gives `3.2375`).
  - Any finite witness with $F_b > 0$ at $b = 0.650$ implies $\Theta(C_7) > 3.2724$ (via `INTERIOR_SLOPE`; `SLOPE_ERASURE` gives `3.2619`).
  - At $b = 0.6529$, `INTERIOR_SLOPE` gives $R(0.6529) > 3.31713$ (`SLOPE_ERASURE` gives `3.264`).
- **Exact `HOST_LOSS` elimination thresholds at $b = 0.6529$:**
  - $d = 1$: $I_{\mathrm{crit}}^{(1)} = 3.31713 / 3 = 1.105710$ — rules out $C_{11}$ ($I = 11/10 = 1.10$) and all $C_{2j+1}$ ($j \ge 5$).
  - $d = 3$: $I_{\mathrm{crit}}^{(3)} = 3.31713^3 / 33 = 1.106047$ — $C_9$ ($I = 9/8 = 1.125$) and all hosts below survive.

---

## 2. Exact Imperfection Ratios $\operatorname{imp}(H)$ & `HOST_LOSS` Shortening (`certified`)

For $I = \operatorname{imp}(H) = \max_{u \in \mathrm{QSTAB}(H),\, v \in \mathrm{QSTAB}(\bar H)} u^\top v$, vertex-transitivity only gives the lower bound $n/(\alpha\omega)$. Correlated non-uniform $(u, v)$ strictly exceed $n/(\alpha\omega)$ on **both** $C_5^{\boxtimes 2}$ and Haemers $G_{27} = \mathrm{SRG}(27,10,1,5)$:

| Host $H$ | $n$ | $\omega$ | $\alpha$ | $\bar\chi_f(H)$ | $\chi_f(H)$ | $n/(\alpha\omega)$ | Verified $\operatorname{imp}(H)$ LB | Exact Witness Structure |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $C_5$ | 5 | 2 | 2 | 2.500 | 2.500 | `5/4` (1.2500) | **`5/4` (1.250000)** | exact (odd cycle) |
| $C_7$ | 7 | 2 | 3 | 3.500 | 2.333 | `7/6` (1.1667) | **`7/6` (1.166667)** | exact (odd cycle) |
| $C_9$ | 9 | 2 | 4 | 4.500 | 2.250 | `9/8` (1.1250) | **`9/8` (1.125000)** | exact (odd cycle) |
| $C_{11}$ | 11 | 2 | 5 | 5.500 | 2.200 | `11/10` (1.1000) | **`11/10` (1.100000)** | exact (ruled out by `HOST_LOSS`) |
| $C_5^{\boxtimes 2}$ | 25 | 4 | 5 | 6.250 | 5.000 | `5/4` (1.2500) | **`3/2` (1.500000)** | `12`-vertex support, $u \in \{0, \frac12\}, v \in \{0, \frac14\}$ |
| $G_{27}$ | 27 | 3 | 6 | 9.000 | 4.500 | `3/2` (1.5000) | **`8/5` (1.600000)** | induced **Clebsch** $\mathrm{SRG}(16,5,0,2) = G_{27} \setminus N[0]$, $\omega=2, \alpha=5$ |
| $C_7^{\boxtimes 2}$ / $\overline{C_7^{\boxtimes 2}}$ | 49 | 4 | 10 | 12.250 | 4.900 | `49/40` (1.2250) | **`49/40` (1.225000)** | VT lower bound ($\operatorname{imp}(\bar H) = \operatorname{imp}(H)$) |

**Implication for `HOST_LOSS` shortening:** $d = \lfloor \log I / \delta \rfloor + 1$ with $\delta = (b_1 - b_0) L (B - \beta)/(B - b_1)$:

| Host | $I_{\mathrm{lb}}$ | $(0.640, 0.647)$ | $(0.640, 0.650)$ | $(0.647, 0.650)$ | $(0.650, 0.652)$ | $(0.650, 0.6529)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $C_5$ | 1.2500 | 271 | 167 | 557 | 759 | 500 |
| $C_7$ | 1.1667 | 187 | 116 | 385 | 525 | 346 |
| $C_9$ | 1.1250 | 143 | 89 | 294 | 401 | 264 |
| $C_5^{\boxtimes 2}$ | 1.5000 | 492 | 304 | 1011 | 1379 | 909 |
| $G_{27}$ | 1.6000 | 571 | 352 | 1172 | 1599 | 1054 |
| $C_7^{\boxtimes 2}$ | 1.2250 | 247 | 152 | 506 | 691 | 455 |

*(Remark: because $I$ is only a lower bound on $\operatorname{imp}$ for $C_5^{\boxtimes 2}, G_{27}, C_7^{\boxtimes 2}$, these are lower bounds on the shortening horizon; note that non-uniform correlated witnesses already increased `C5^2` from `167 -> 304` and `G27` from `... -> 352` at $(0.640, 0.650)$.)*

---

## 3. Part A — Empirical $F_b(p)$ Curve & High-Imperfection Multi-Step Hosts (`proved` + `checked`)

### 3.1 Physical-Code $F_b(p)$ Curve on Optimal $C_7^{\boxtimes d}$ Sets (`d = 1..8`)

Using the Gibbs variational identity $\max_p F_b(p) = \max_y \log Z_b(S, y)$ (`SHORTEST.md`), with multi-start biased-$y$ checks for $d \le 5$:

| Code | $d$ | $M$ | Rate $M^{1/d}$ | `unif_b*` | `opt_b*` | $\max_y F_{0.64}$ | $\min y_{0.64}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `I_3` | 1 | 3 | 3.000000 | 0.000000 | 0.000000 | `+0.000000` | 0.00000 |
| `I_10` | 2 | 10 | 3.162278 | 0.361054 | 0.363954 | `-0.077880` | 0.08651 |
| `I_33` | 3 | 33 | 3.207534 | 0.442710 | 0.443766 | `-0.088330` | 0.11619 |
| `I_108` | 4 | 108 | 3.223710 | 0.466869 | 0.466937 | `-0.106586` | 0.13715 |
| **`I_367`** | **5** | **367** | **3.257866** | **0.535468** | **0.535715** | **`-0.080176`** | **0.13227** |
| `d6_1109` | 6 | 1109 | 3.217278 | 0.461301 | 0.462559 | `-0.159745` | 0.07911 |
| `d6_M1120` | 6 | 1120 | 3.222575 | 0.466560 | 0.467128 | `-0.158415` | 0.11547 |
| `d7_M3686` | 7 | 3686 | 3.232272 | 0.490356 | 0.493480 | `-0.152070` | 0.07546 |
| `d8_M12143` | 8 | 12143 | 3.239968 | 0.502052 | 0.503055 | `-0.166775` | 0.11543 |

**Key takeaway:** Optimizing letter weights $y$ gains at most `~0.003` in $b^*$ across all known finite optimal codes (`I_10`–`d8_M12143`). The peak is **`I_367` at `opt_b* = 0.535715`**, which is still **`0.104285` below `0.640`** and **`0.117214` below $\beta = 0.652930$**. Note why `SLOPE_ERASURE` (`R(0.64) = 3.25`) is non-trivial: achieving $b^* = 0.64$ with *uniform* marginals would require physical rate $3(7/6)^{0.64} = 3.31100$.

### 3.2 Exact 1-Step Column Sum Identity & Multi-Step Tables (`d = 1, 2, 3`)

**Proposition (`proved (written)`).** For any finite host $H$, any independent set $S \subseteq V(H)$, and any legal 1-step table $E \subseteq V(H) \times \mathbb{Z}_7 \times S$, the projection $\pi_{H \times C_7}(E)$ is an independent set in $H \boxtimes C_7$ (and conversely any IS in $H \boxtimes C_7$ lifts to a legal table into a single vertex $s \in S$). Hence:
$$\tau_1(H; b) = \max_{y \text{ adm.}} \max_{I \in \mathcal{I}(H \boxtimes C_7)} \sum_{(i, x) \in I} a_{y, b}(x).$$
Furthermore, because $\mathbf{1} \in \bar\chi_f(H)\,\mathrm{conv}(\text{clique indicators})$, achieving $\tau_d(H; b) > \bar\chi_f(H)$ forces $L_d(H) > 1$ (an unconditional physical code beating $R(b)$), and achieving $\rho(M_1 \cdots M_d) > 1$ likewise forces an unconditional physical code beating $R(b)$ via `SLOPE_TABLES.md`.

Verified results on $C_5, C_7, C_5^{\boxtimes 2}, G_{27}$ (every table passed exact legality checks; `admissible` enforces $\min y \ge 0.01$ and $\sum a_y \ge 2$):

| Host $H$ | $\alpha(H \boxtimes C_7)$ LB | $\tau_1(0.64)$ | $\tau_1/\alpha(H)$ | $\tau_1/\bar\chi_f(H)$ | $\tau_1(0.65)$ | $\tau_1(0.6529)$ | Note |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $C_5$ | 7 | 2.11413 | **1.0571** | 0.8457 | 2.11087 | 2.10993 | breaks `STAB` (`> 2`); `hist=[1,1,1,1,1,1,1]` |
| $C_7$ | 10 | **3.04263** | **1.0142** | **0.8693** | 3.03846 | **3.03726** | exact `Fraction` LB `> 3.0372`, UB `28/9` (`0.64`) / `3.095` (`0.65`) |
| $C_5^{\boxtimes 2}$ | 15 | 4.79170 *(prod `I_5×I_3`: **4.91986**)* | 0.9583 *(`0.9840`)* | 0.7667 *(`0.7872`)* | 4.78816 | 4.78710 | admissible $I_3$ ceiling `0.98397` ($\min y = 0.02493$) |
| $G_{27}$ | 19 | 5.78804 *(prod `I_6×I_3`: **5.90384**)* | 0.9647 *(`0.9840`)* | 0.6431 *(`0.6560`)* | 5.78038 | 5.77817 | $\alpha(G_{27}\boxtimes C_7) \ge 19 > 6 \cdot 3$ |

*(Note: in `SLOPE_ERASURE.md`'s 1-step $C_7$ bound, the exact `I_10` histogram `[1,2,1,2,1,2,1]` gives `3.04263` at `0.64` and `3.03726` at `0.6529`, matching `M100`'s exact `Fraction` lower bound `3.0372` at `0.653`.)*

**Multi-step ($d = 1, 2, 3$) spectral radius & column sum at $b = 0.64$** (win thresholds: $\rho > 1.0$, `unw_rho > 3.258859`, or $\tau_d > \bar\chi_f(H)$):

| Host $H$ | $\rho_1$ | `unw_rho1` | $\tau_2$ ($\tau_2/\bar\chi_f$) | $\rho_2^{1/2}$ | $\tau_3$ ($\tau_3/\bar\chi_f$) | $\rho_3^{1/3}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $C_5$ | 0.98397 | 3.0000 | 1.9364 (`0.775`) | 0.98397 | 1.4876 (`0.595`) | 0.90605 |
| $C_7$ | 0.98397 | 3.0000 | 2.9046 (`0.830`) | 0.98397 | 2.2314 (`0.638`) | 0.90605 |
| $C_5^{\boxtimes 2}$ | 0.98397 | 3.0000 | 4.8410 (`0.775`) | 0.98397 | 3.7191 (`0.595`) | 0.90605 |
| $G_{27}$ | 0.98397 | 3.0000 | 5.8092 (`0.645`) | 0.98397 | 4.4629 (`0.496`) | 0.90605 |

**Honest Part A verdict (`checked`):** On all 4 hosts, the randomized/clique-sink greedy search at $d = 1, 2, 3$ never beat the trivial identity table on spectral radius ($\rho = 0.98397$ for admissible $I_3$, `unw_rho = 3.0000`), and never approached $L_d > 1$ (prefix-partitioning optimal `I_367` on the larger prefix-tree host reaches only `367 / (3(7/6)^0.64)^4 = 3.05350 < 3.5 = \bar\chi_f(C_7)`). On $C_7$ itself, `SLOPE_ERASURE` already *proved* $\rho \le 1$ and $\tau_b \le 28/9$ for all $d$! A breakthrough constructive witness with $F_b > 0$ at $b \ge 0.647$ cannot come from small $d \le 3$ greedy tables on $C_5, C_7, C_5^{\boxtimes 2}, G_{27}$; it requires genuine multi-step product-code structure (and by `HOST_LOSS`, `G27`'s shortening horizon is $\ge 571$ even for $(0.640, 0.647)$).

---

## 4. Part B — Converse: `G273`'s Coupled 7-Fiber Simultaneous Contact Cut (`proved` + `refuted`)

### 4.1 Explicit Realizable Simultaneous-Matching Fake (`C7_bar` in `C7^5`)

**Theorem (`proved (written)` + `certified`).**
1. The complement cycle $\overline{C_7}$ embeds as an induced subgraph of $C_7^{\boxtimes k}$ **if and only if $k \ge 4$**. Exhaustive check over all $4 \times 7^5 = 67{,}228$ functions $\phi: \mathbb{Z}_7 \to \mathbb{Z}_7$ (up to translation and reflection) preserving all edges of $\overline{C_7}$ shows each coordinate separates at most `2` edges of $C_7$, forcing $k \ge \lceil 7/2 \rceil = 4$. An explicit verified embedding in $C_7^{\boxtimes 4}$ is:
   `emb4 = [(0,1,1,1), (2,0,1,1), (1,2,1,1), (1,0,0,1), (1,1,2,1), (1,1,0,0), (2,1,1,2)]`.
2. Let $S = \{(i, \mathrm{emb4}[i]) : i \in \mathbb{Z}_7\} \subseteq C_7^{\boxtimes 5}$ (a valid separated 7-word code). Assign fiber weights $r_i = w(\mathrm{emb4}[i]) = 1/2$, suffix cap $B = 1$, and uniform $y = \mathbf{1}/7$. Then for **every** $b \in [0, 1)$ (in particular all $b \in [0.640, \beta]$):
   - **2-fiber separation:** $r_i + r_{i+1} = 1 \le B$. **PASS.**
   - **All 7 cyclic bipartite contact matchings simultaneously:** each $G_{i, i+2}$ is the single edge $(\mathrm{emb4}[i], \mathrm{emb4}[i+2])$ of flow $\nu_i = 0.5 = r_i + r_{i+1} + r_{i+2} - B$. **PASS (exact equality on all 7 triples).**
   - **All 7-fiber integral independence bounds simultaneously:** $\alpha_w(G_{\mathrm{all}}) = \alpha_w(\overline{C_7}) = 2 \cdot \frac12 = 1.0 = B$. **PASS.**
   - **Objective $Z = \sum_{i=0}^6 a_y(i) r_i = (7/6)^{1-b}$:**
     - `b = 0.6400`: `Z = 1.057063` (`F_b = +0.05549 > 0`)
     - `b = 0.6470`: `Z = 1.055923` (`F_b = +0.05442 > 0`)
     - `b = 0.6500`: `Z = 1.055435` (`F_b = +0.05395 > 0`)
     - `b = 0.6529`: `Z = 1.054963` (`F_b = +0.05351 > 0`)

**Why this refutes the pure simultaneous-contact converse:**
- The exact LP over the 7 simultaneous cyclic triple constraints ($\nu_i \ge r_i + r_{i+1} + r_{i+2} - 1$, $\nu_i \le \min(r_i, r_{i+2})$, $r \in \mathrm{QSTAB}(C_7)$) reduces identically to $\mathrm{QSTAB}(C_7)$, giving $\max Z = (7/2) a_{\mathrm{unif}} = 1.057063$ at $b = 0.64$.
- Even adding the *stronger* global 7-fiber distance-2 + distance-3 integral cap $\alpha_w(G_{\mathrm{all}}) \le B = 1$ still admits the realizable $C_7^{\boxtimes 5}$ $\overline{C_7}$ configuration above with $F_b > +0.0535$.
- The *only* quantity that rejects $\overline{C_7}$ is either (a) the **invalid** fractional relaxation $\alpha_w^{\mathrm{frac}}(\overline{C_7}) = 1.75 > 1$ (which is already violated by real codes like `I_367`, where $\alpha_w^{\mathrm{frac}} = 1.5278 > 1$!), or (b) the **multi-site product-weight structure** of the suffix weights ($\prod_{k=1}^4 a_y(\mathbf{v}_{i,k}) = 0.00832 \ll 0.5$ at $b = 0.64$). Likewise, forcing a single-capacity 2-factor constraint $\sum_{e \ni v} x_e \le w(v)$ fails on the real code `I_367` (`sum_req = 2.1667 > 0.5 * sum_r = 1.5278`).

### 4.2 Measured 7-Fiber Contact Profiles on Actual Codes & `M100` Controls (`checked`)

| Code / Control | $b$ | $Z$ | $\sum r_i$ | $\max(r_i+r_{i+1})$ | $\sum \nu_i$ (`%` of $\sum r_i$) | $\sum \mathrm{req}_i$ | $\min(\nu_i - \mathrm{req}_i)$ | $\alpha_w^{\mathrm{frac}}$ | $\alpha_w^{\mathrm{int}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `paths31` (`M100`, scaled $/9$) | 0.6400 | 3.00257 | 3.0026 | 0.8958 | 2.8064 (`93.5%`) | 2.0077 | `+0.0879` | 1.5013 | 0.9271 |
| `H5_lin343` (`CONTACT_ODDS`) | 0.6400 | 0.86190 | 2.8538 | 0.8154 | 2.8538 (`100.0%`) | 1.5614 | `+0.1846` | 1.4269 | n/a |
| `I_10` | 0.6400 | 0.92508 | 3.0414 | 0.9432 | 2.6547 (`87.3%`) | 2.1242 | `+0.0568` | 1.5207 | 0.9432 |
| `I_33` | 0.6400 | 0.91546 | 3.0247 | 0.9125 | 2.7673 (`91.5%`) | 2.0742 | `+0.0845` | 1.5124 | 0.9155 |
| `I_108` | 0.6400 | 0.89890 | 2.9761 | 0.8551 | 2.9375 (`98.7%`) | 1.9284 | `+0.1424` | 1.4881 | n/a |
| `I_367` | 0.6400 | 0.92295 | 3.0556 | 0.8902 | 3.0063 (`98.4%`) | 2.1667 | `+0.1098` | 1.5278 | n/a |
| `I_367` | 0.6470 | 0.91800 | 3.0424 | — | 2.9934 | 2.1273 | `+0.1136` | 1.5212 | n/a |
| `I_367` | 0.6500 | 0.91589 | 3.0368 | — | 2.9879 | 2.1105 | `+0.1153` | 1.5184 | n/a |
| `I_367` | 0.6529 | 0.91385 | 3.0314 | — | 2.9826 | 2.0943 | `+0.1169` | 1.5157 | n/a |

*(Note: on `I_108` and `I_367`, the bipartite contact matchings are already `98.4–98.7%` saturated across all 7 cyclic pairs simultaneously, and `H5_lin343` achieves `100.0%` exact saturation — confirming `CONTACT_ODDS.md`'s geometric rigidity.)*

---

## 5. Decision / What Changes Next

- **Both endpoints unchanged:** `3.258858884021 < Θ(C_7) <= 3.3176672073940954`.
- **Closed / sharpened route:**
  1. Pure simultaneous 7-fiber contact coupling (even with exact integral $\alpha_w(G_{\mathrm{all}}) \le B = 1$ across all 7 fibers) is **refuted** as a standalone converse for $F_b \le 0$ at any $b < 1$ via the explicit $\overline{C_7}$ embedding in $C_7^{\boxtimes 5}$. Any winning upper bound in the `G273` contact framework must inject the **product-weight structure** of suffix weights (or multi-coordinate cut constraints from `SHORTEST.md`).
  2. Small-depth ($d \le 3$) weighted tables on $C_5, C_7, C_5^{\boxtimes 2}, G_{27}$ stay below $\rho = 0.98397$ (`I_3` admissible ceiling) and far below $\bar\chi_f(H)$.
- **Surviving open step (if revisiting `G273` / `HOST_LOSS`):**
  - *Constructive:* Search structured multi-step (`d >= 5`) transition families on $H = \overline{C_7^{\boxtimes m}}$ or high-imperfection hosts with product-code symmetries rather than unstructured greedy tables.
  - *Converse:* Couple `G273`'s 7-fiber contact graph directly to `SHORTEST.md`'s **multi-coordinate clique reweighting** / product-weight entropy bound, breaking the synthetic weight $w(\mathbf{v}_i) = 1/2 \gg \prod a_y(\mathbf{v}_{i,k})$.

## Replay

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track3.py
```
