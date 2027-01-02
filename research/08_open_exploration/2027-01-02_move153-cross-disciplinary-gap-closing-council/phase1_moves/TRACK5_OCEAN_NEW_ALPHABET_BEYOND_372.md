# Move 153 Track 5 (`repo-archaeologist`) — Exact Anatomy of the Ocean Grammar Ceiling, New Spectral Ceiling `369.519678^{1/5}`, Expanded/Wobble Alphabet Cover LPs, and Decoding/Rate Audits

**Campaign:** Move 153 (`2027-01-02_move153-cross-disciplinary-gap-closing-council`) · **Preflight Rules:** Opus 5.5 Lemmas `5.1–5.3` ([`phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md`](../phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md))  
**Corridor Status (UNCHANGED):**
$$3.25885888404125 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
(Lean 4 lower: `3.258840066218353`; both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**. Per Opus `Lemma 5.3`, zero compute was spent on `5B` 11th-decimal `hull=True` / depth polish.)

**Headline Findings (Strict 3-Step Prerequisite Order Honored):**
1. **Step 1A — New Exact-Over-$\mathbb{Q}$ Spectral Ceiling Strictly Sharpening Move 100's `372^{1/5}` (`proved` + `computer-assisted (exact)`):** Move 100's fractional box-cover cap `ocean372.txt` ($\rho^*(U_{1352}) = 372 = 3.26669500^5$) is **NOT tight** for Ocean's 1,352-word aligned-block alphabet $U_{1352}$. Using an archived rational dual edge matrix $Y_{\text{rat}}$ ([`data/t5_dual_cert_U_1352_full.json`](../data/t5_dual_cert_U_1352_full.json), `76 KB`, strictly zero on all diagonal & non-edge pairs) certified **100% over $\mathbb{Q}$ with zero floating-point trust** via exact split-base integer Gram-Gershgorin decomposition ($T_{\text{exact}} I - J - Y_{\text{rat}} = L_{\text{rat}} L_{\text{rat}}^\top + E_{\text{rat}} \succ 0$, minimum integer Gershgorin margin $+3.790 \times 10^{-5} > 0$), we prove **Theorem 5.1**: **every** separated partial-word family on aligned 5-pitch blocks from $U_{1352}$ and whole-block stars `*` (including arbitrary non-stationary schedules, arbitrary depth, arbitrary convex-hull mixtures, message-dependent rotations within $U_{1352}$, and both prefix operations) satisfies $\sum_w T_{\text{exact}}^{-b(w)} \le 1$ at
   $$T_{\text{exact}} = \frac{36{,}951{,}967{,}800}{10^8} = \mathbf{369.519678} \quad\Longrightarrow\quad \mathbf{\text{rate} \;\le\; \vartheta(U_{1352})^{1/5} \;\le\; 3.26232718}.$$
   Combined with an exact `CLARABEL` IS-partition primal lower bound $\vartheta(U_{1352}) \ge \mathbf{368.666667}$ (`3.260820^5`), this pins $\vartheta(U_{1352}) \in [368.666667, 369.519678]$ and **slashes the apparent `0.007836` headroom below `372^{1/5}` by `55.7%`** down to **`0.003468`** (`1.960` per 5-block instead of `4.440`). Even adding **all 140 remaining `(-1)`-sign words in all of $\mathbb{Z}_7^5$** leaves $\rho^* = 372.000000$ and $\vartheta \le 370.343603$ (`3.263781^5`).
2. **Step 1B — Exact Cover LPs Across 24 New Expanded, Internal-Wobble, Sliding-Bar, and Cross-Block $d=6$ Alphabets (`proved` + `computer-assisted (exact)` / `numerical`):** We prove **Theorem 5.2 (Exact Markov Gluing Reduction)** reducing $(k+4)$-pitch sliding-bar covers ($7^{k+4}$ cells) losslessly to $k$ coupled 5D measures ($16{,}807k$ vars), revealing a **sharp phase transition at $k^* = 3$**: 1-step wobble inside a 6-pitch bar (`k=2`) stays **locked at `372.000000`** (confirmed independently by full $7^6$ LP `C5`), while `k = 3, 4, 5, ∞` climb cleanly `373.992 → 375.846 → 377.054 → 380.548` (`3.281572^5`). Three genuinely non-trivial new alphabets break `372^{1/5}` decisively: (i) $d=5$ two-shift $S_2 = U_{1352} \cup \sigma(U_{1352})$ (`396.015977 = 3.307825^5`, `S_3 = 426.018169 > \vartheta_7^5`); (ii) mixed $\{4,5\}$-pitch internal-wobble `B1` (`U_{1352}` + `781` even-only exit-avoiding 1-star lines, fixed point `382.181627 = 3.284384^5`); and (iii) cross-block $d=6$ hybrid `D6_M1120 ∪ stagger2(U_{1352}, {0,2,4})` (`1,244.496603 = 3.279686^6`). Conversely, adding `(2,2)`-bridges to `G_712`/`U_{1352}`, taking 2-/3-shift `d6_M1120`, or unioning `G_712 ∪ σ(G_712)` (`1,386` words, $\rho^* = 372$, $\vartheta \le 369.979$) all fail to break `372`.
3. **Steps 2 & 3 — Exact Decoding Proofs, Rigidity Audits, and Rate Evaluations (`proved` + `computer-assisted (exact)`):** **NO new grammar beats Move 152's `3.25885888404125`**, and we pinpoint the **exact decoding-coupling obstructions** across all four escape families:
   - **Ocean 91-leaf rigidity beyond $U_{1352}$:** Across all `16,321` eligible non-exit words of $\mathbb{Z}_7^5$ (`11,515` uncovered by `ocean372.txt`), Ocean's `91` active physical leaves (`1,039` `ocean_decode.py` conflict edges, `11` parity leaves) have **`0/91` insertion slack**, **`0/77` strictly larger MIS** (exact MILP on all leaves with `|Avail| <= 600`), and **`0/14` 1-for-2 size upgrades or 1-for-1 sign upgrades outside $U_{1352}$** on the 14 high-availability leaves (which are crystalline `X_0`/`X_1` slices with `deg1 ∈ {0, 2}`).
   - **Expanded $d=5$ tight Hall-block lock (`Probe IIa` & cross-shift):** Across all `(<=3, <=3)` bridges in $\mathbb{Z}_7^5$ and all `2,566` words of $S_2$, literally only the `10` words of $J$ satisfy $E(N(v)\cap X_0, N(v)\cap X_1) = \emptyset$, locking the 5-group pentagon marker count at **`MAX_TIGHT_HALL_K = 5` (OPT)** (vs `k = 7` needed to beat Ocean), while all four cross-shift pairs `(X_0, σ(X_q))` (`q = 0..3`) yield **`valid_cands = 0` (`MAX_K = 0`)**.
   - **Mixed `{4,5}`-pitch 1-star Hall-surplus wall (`Probe IIb`):** Every single one of all `12,005` 4-pitch 1-star lines in $\mathbb{Z}_7^5$ touches **$\ge 6$ words** of $X_0$ (`min = 6`; `{6:10, 7:20, 8:190}`), and exact `mip_rel_gap = 0` MILPs prove max cluster Hall surplus even at $t = 3.5$ is **`-2.500000` (OPT)** over all `220` lines with `deg <= 8` and **`-3.500000` (OPT)** over all `781` even-only lines of `B1`.
   - **Cross-block `6`-bar & `7`-bar (`k=3`) exact box-disjoint decoding collapse (`Probe IIc` + `7-bar`):** Exact `mip_rel_gap = 0` MILPs directly on $\mathbb{Z}_7^6$ / $\mathbb{Z}_7^7$ output-box conflict graphs prove BOTH the mixed 6-bar (`367 L + 367 R + 1,120 F`, `16,789` box conflicts) AND the 7-bar (`k = 3`, `1,101` items, `20,159` box conflicts — the very first bar length breaking `372`) collapse identically to **single-frame `367` (`3.25786597`, zero single-bar mixing gain)**.

---

## 0. Executive Verdict Table

| Claim / Result | Rigor Label | Status | Exact Verified Headline |
| :--- | :--- | :---: | :--- |
| **`T5.1` (`U_1352` Exact Spectral Ceiling)** | `proved` + `computer-assisted (exact)` | **PROVED** | $\Theta(U_{1352}) \le \vartheta(U_{1352}) \le \mathbf{369.519678}$ (`3.26232718^5`), certified **100% over $\mathbb{Q}$** via exact split-base integer Gram-Gershgorin (`min_margin = +3.790e-5`, `t5_dual_cert_U_1352_full.json`). Tightens Move 100's `372^{1/5} = 3.266695` by `-0.004368` (`-55.7%` headroom). `X_{0123} \cup J`: exact UB `369.382426` (`3.262085^5`, `min_margin = +3.627e-5`). Primal `CLARABEL` IS-partition LB: `368.666667` (`3.260820^5`). |
| **`T5.2` (Exact `ocean372.txt` & 4-Sign Anatomy)** | `computer-assisted (exact)` | **VERIFIED** | `1,352/1,352` words of $U_{1352}$ are tight (`w(Q(x)) == D`) in `ocean372.txt` (`5,292/16,807` of $\mathbb{Z}_7^5$ covered). Across all `16,321` eligible non-exit words, only `338` have any `-1` sign (`198` in $U_{1352}$, `140` outside). Adding all `140` missing `-1` words keeps $\rho^* = 372.000000$ and $\vartheta \le 370.343603$ (`numerical` dual UB). |
| **`T5.3` (Markov Gluing Sliding-Bar Theorem & Curve)** | `proved` (Thm 5.2) + `numerical` (HiGHS IPM curve) | **PROVED** | Exact lossless equivalence between $(k+4)$-pitch sliding-bar covers ($7^{k+4}$ cells) and $k$-step 4D-marginal-matched 5D flows ($16{,}807k$ vars). Exact onset $k^* = 3$: `k=1: 372.000`, `k=2: 372.000` (independently confirmed on full $7^6$ LP `C5`), `k=3: 373.992`, `k=4: 375.846`, `k=5: 377.054`, `k=∞: 380.548099` (`3.281572^5`, matching Move 100 `ocean_flow.txt = 380.5481`). |
| **`T5.4` (New Alphabet Cover LP Suite)** | `computer-assisted (exact)` (primal/dual bracketed LPs) | **VERIFIED** | Clean `> 372^{1/5}` cover escapes: `S_2 = 396.015977` (`3.307825^5`), `S_3 = 426.018169` (`3.356492^5 > \vartheta_7^5`), `B1` mixed `{4,5}`-pitch fixed point `382.181627` (`3.284384^5`), `D6_M1120 ∪ stagger2(U_{1352}, {0,2,4}) = 1,244.496603` (`3.279686^6`). Dead/sub-Ocean covers: `(2,2)`-bridges (`372`), `G_712 ∪ σ(G_712)` (`372`, $\vartheta \le 369.979$), `D6_M1120` 2-/3-shift & `∪ stag2(X_0)` (`1,120`), `stagger6(X_0)` (`1,189.83 = 3.2552^6`), `stagger2(U)` (`1,194.57 = 3.2574^6`). |
| **`T5.5` (Ocean 91-Leaf Rigidity Beyond $U_{1352}$)** | `computer-assisted (exact)` (`<=600` avail) + `numerical` (5k Aut / local swaps on `14` large) | **RIGID** | Tracing all `262` active `routes[-1]` plans gives `91` active leaves, `1,039` leaf-conflict edges, `11` parity leaves. Over all `16,321` eligible words: `0/91` insertion slack, `0/77` strictly larger MIS (`|Avail|<=600`, exact `mip_rel_gap=0`), and on all `14` leaves with `|Avail|>600` (`deg1 ∈ {0, 2}`), `0` 1-for-2 size upgrades, `0` 1-for-1 sign upgrades outside $U_{1352}$, `0` improving hits in 5,000 random `Aut(C_7^5)` projections. |
| **`T5.6` (Expanded $d=5$ Hall-Block, 1-Star Wobble, & `6`/`7`-Bar Decoding Collapse)** | `proved` + `computer-assisted (exact)` (`mip_rel_gap = 0`) | **OBSTRUCTED** | (i) `Probe IIa`: `MAX_TIGHT_HALL_K = 5` (OPT) on `(X_0, X_1)` over all `(<=3, <=3)` bridges & $S_2$; `MAX_K = 0` (`valid_cands = 0`) on all 4 cross-shifts `(X_0, σ(X_q))`. (ii) `Probe IIb`: `0/12,005` 1-star lines touch `<= 5` words of $X_0$; max cluster surplus at $t = 3.5$ is `-2.50` (`220` lines `deg<=8`, OPT) / `-3.50` (`781` even-only lines, OPT). (iii) `Probe IIc` & `7-bar`: exact box-disjoint decoding MILPs on 6-bar (`367L+367R+1120F`) and 7-bar (`k=3`) both collapse to exact single-frame `367` (`3.257866`). |

---

## 1. Step 1A — Exact Anatomy of `ocean372.txt` and New Exact-Over-$\mathbb{Q}$ Spectral Ceiling on $U_{1352}$

### 1.1 Why `ocean372.txt` Gives `372`, and Why `0.007836` Headroom Was Inflated by `55.7%`

Dissecting Move 100's `data/ocean372.txt`, `checks/ocean_cover.py`, and the pinned `strongest.json` / `schedule.json` / `atoms.json` (read-only from `/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/`, verified via exact SHA-256 digests in [`scripts/t5_step1_ocean_anatomy.py`](../scripts/t5_step1_ocean_anatomy.py)) establishes three exact structural facts (`data/t5_step1_ocean_anatomy.json`):

1. **Exact tightness of `ocean372.txt`:** Every single one of the `1,352` words in the $f$-closed Ocean library $U_{1352}$ (comprising $X_0, X_1, X_2, X_3$ of size `1,282`, the `10` $f$-invariant `CORE_ACT` neutral words $J$, and `60` extra non-seed non-$J$ words) satisfies **exact equality** $\sum_{c \in Q(x)} w_c = D$ (`1,352 / 1,352` tight!). Globally, `ocean372.txt` covers `5,292 / 16,807` words of $\mathbb{Z}_7^5$ (`11,515` words escape `ocean372.txt`).
2. **Active routes use the full rotation closure:** The `262` active plans in `routes[-1]` touch `91 / 124` physical leaves (`1,017` raw words), whose closure under the order-4 isometry $f$ is already **all `1,352` words of $U_{1352}$** (`64 / 124` leaves hit $J$).
3. **Why $\rho^*(U_{1352}) = 372$ overestimates the true aligned-block ceiling:** Recall from Move 100 (`THREE.md`) that the fractional clique cover $\rho^*(U_{1352}) = 372$ is already saturated on the `712`-word core $G_{712} = X_0 \cup X_1 \cup J$ by $\frac{1}{2}\mathbf{1}_{X_0} + \frac{1}{2}\mathbf{1}_{X_1} + \frac{1}{2}\mathbf{1}_J$, whereas Move 100's 5-group quotient $G_{707} = 32 + C_5[5,5,330,330,5]$ has $\rho^* = 369.5$ yet Lovász theta only $\vartheta(G_{707}) = 367.861034$ (`3.259393^5`), and the 8-group quotient $H_8 = 32 + H_8[5,5,325,5,5,5,325,5]$ has $\rho^* = 372.0$ yet Lovász theta only $\vartheta(H_8) = 368\frac{2}{3} = 368.666667$ (`3.260820^5`). Because Lovász theta $\vartheta(G[U_{1352}])$ bounds **both** Shannon capacity $\Theta(G[U_{1352}])$ and every partial-word weight sum with whole-block stars via a single orthonormal handle, we solved the $C_4$-block-diagonalized dual Lovász SDP on all `1,352` words of $U_{1352}$ (`343` $C_4$-orbits: `334` 4-orbits, `7` 2-orbits, `2` fixed exits; `2,771` edge orbits) and certified the dual matrix in **pure integer arithmetic**.

### 1.2 Theorem 5.1 — Exact-Over-$\mathbb{Q}$ Spectral Ceiling on All Ocean Schedules Over $U_{1352}$ (`proved` + `computer-assisted (exact)`)

**Theorem 5.1 (Spectral Ceiling for Aligned Whole-Block Ocean Grammars Over $U_{1352}$).**
*Let $U_{1352} \subset \mathbb{Z}_7^5$ be Ocean's 1,352-word rotation-closed alphabet, and let $T_{\text{exact}} := 36{,}951{,}967{,}800 / 10^8 = \mathbf{369.519678}$. For every finite separated family $\mathcal{P}$ of partial words on $m$ aligned 5-pitch blocks whose occupied blocks lie in $U_{1352}$ and whose unoccupied blocks are whole-block stars `*` (permitting arbitrary schedules, arbitrary depth, arbitrary message-dependent rotations within $U_{1352}$, convex-hull mixtures, and both prefix operations),*
$$\sum_{w \in \mathcal{P}} T_{\text{exact}}^{-b(w)} \;\le\; 1,$$
*where $b(w)$ is the number of occupied 5-pitch blocks of $w$. Consequently, **no** aligned-block schedule or filling test over $U_{1352}$ can ever certify a rate at or above*
$$T_{\text{exact}}^{1/5} \;=\; \mathbf{3.2623271779}\ldots \qquad (\text{and } \Theta(G[U_{1352}]) \le \vartheta(G[U_{1352}]) \le 369.519678).$$

**Proof (100% Exact Over $\mathbb{Q}$, Zero Floating-Point Trust):**
1. **Schur-complement handle reduction (`proved`):** Suppose $Y \in \mathbb{Q}^{U \times U}$ is real symmetric with $Y_{xx} = 0$ and $Y_{xy} = 0$ whenever $x \not\sim y$ in $G[U]$ (i.e., $x$ and $y$ are box-disjoint / separated), and suppose $S := T I - J - Y \succ 0$. Then $I - T^{-1} Y - T^{-1} J = T^{-1} S \succ 0$, so by the Schur complement criterion the $(|U|+1) \times (|U|+1)$ matrix
   $$G_0 := \begin{pmatrix} 1 & T^{-1/2}\mathbf{1}^\top \\ T^{-1/2}\mathbf{1} & I - T^{-1} Y \end{pmatrix}$$
   is strictly positive definite. Factoring $G_0 = V^\top V$ yields unit vectors $h := v_*$ and $\{v_x : x \in U\}$ with $\langle h, v_x \rangle = T^{-1/2}$ for every $x \in U$, and $\langle v_x, v_y \rangle = (I - T^{-1} Y)_{xy} = 0$ whenever $x, y \in U$ are separated. For every partial word $w \in \mathcal{P}$ of block length $m$, assign $u_w := \bigotimes_{i=1}^m v_{w_i}$ (using $h = v_*$ on whole-block stars). Any two distinct words $w \neq w'$ in $\mathcal{P}$ separate on some jointly occupied block $i$, forcing $\langle u_w, u_{w'} \rangle = 0$. Hence $\{u_w : w \in \mathcal{P}\}$ is orthonormal, $|\langle h^{\otimes m}, u_w \rangle|^2 = T^{-b(w)}$, and Bessel's inequality gives $\sum_{w \in \mathcal{P}} T^{-b(w)} \le \|h^{\otimes m}\|^2 = 1$.
2. **Exact-over-$\mathbb{Q}$ positivity verification (`computer-assisted (exact)`):** The archived rational dual certificate [`data/t5_dual_cert_U_1352_full.json`](../data/t5_dual_cert_U_1352_full.json) (`76 KB`) gives exact integers $y_{\text{int}} \in \mathbb{Z}^{2771}$ at scale $S_Y = 10^8$, defining $Y_{\text{rat}} = Y_{\text{int}}/10^8$ on the `10,955` edges of $G[U_{1352}]$. Script [`scripts/t5_step3_exact_gershgorin_and_s2.py`](../scripts/t5_step3_exact_gershgorin_and_s2.py) verifies zero entries on every diagonal and non-edge pair (`max|Y_int[~adj]| == 0`), computes an integer-rounded lower-triangular factor $L_{\text{int}} = \mathrm{round}(10^9 L)$ (scale $S_L = 10^9$), evaluates $L_{\text{int}} L_{\text{int}}^\top$ **bit-exactly** using split-base $B = 2^{17}$ (`max dot < 2^{55} < 2^{62}`) + Python arbitrary-precision integers, and verifies strict diagonal dominance of the exact residual matrix $E_{\text{int}} := 10^{10} S_{\text{int}} - L_{\text{int}} L_{\text{int}}^\top$ across all `1,352` rows:
   $$\min_i E_{\text{rat}}[i,i] = +4.99677 \times 10^{-5}, \qquad \max_i \sum_{j \neq i} |E_{\text{rat}}[i,j]| = 1.20850 \times 10^{-5},$$
   $$\min_i \!\left(E_{\text{int}}[i,i] - \sum_{j \neq i} |E_{\text{int}}[i,j]|\right) = \mathbf{+37{,}896{,}681{,}602{,}353} \;>\; 0 \quad (\text{i.e., } +3.7897 \times 10^{-5} > 0).$$
   By Gershgorin's Circle Theorem, $E_{\text{rat}} \succ 0$ over $\mathbb{Q}$, while $L_{\text{rat}} L_{\text{rat}}^\top \succeq 0$ identically; therefore $S_{\text{rat}} = L_{\text{rat}} L_{\text{rat}}^\top + E_{\text{rat}} \succ 0$ with **zero floating-point trust**. $\square$

| Subgraph / Alphabet | $n$ | Edges | Exact Cover $\rho^*$ | Lovász $\vartheta$ Certified Bound | 5th Root | Rigor / Source |
| :--- | ---: | ---: | ---: | :---: | :---: | :--- |
| `CONTROL: U_1352 \ J` | `1,342` | `10,910` | `367.000000` | `= 367.000000` (L-BFGS `367.206`) | `3.25786597` | `computer-assisted (exact)` (`noJ367.txt`) |
| `G_707` ($32 + C_5[5,5,330,330,5]$) | `707` | — | `369.500000` | `= 367.861034` | `3.25939322` | `numerical` (`CLARABEL`; `G119` handle `367.86104`) |
| `H_8` ($32 + H_8[5,5,325,5,5,5,325,5]$) | `712` (quot) | — | `372.000000` | `= 368.666667` (`1106/3`) | `3.26081961` | `numerical` (`CLARABEL` exact IS-partition LB of $U_{1352}$) |
| **`X_{0123} ∪ J` (4 seeds + $J$)** | **`1,292`** | **`9,815`** | **`372.000000`** | **`[368.666667, 369.382426]`** | **`[3.260820, 3.262085]`** | **UB: `computer-assisted (exact)` over $\mathbb{Q}$ (`t5_dual_cert_X0123_u_J.json`)** |
| **`U_1352` (FULL Ocean Library)** | **`1,352`** | **`10,955`** | **`372.000000`** | **`[368.666667, 369.519678]`** | **`[3.260820, 3.262327]`** | **UB: `computer-assisted (exact)` over $\mathbb{Q}$ (`t5_dual_cert_U_1352_full.json`)** |
| `G_712 ∪ σ(G_712)` (2-shift core) | `1,386` | `11,033` | `372.000000` | `<= 369.979219` | `<= 3.263138` | `numerical` (L-BFGS full-matrix `eigvalsh`) |
| `U_1352 ∪ all 140 missing (-1)` | `1,492` | `15,642` | `372.000000` | `<= 370.343603` | `<= 3.263781` | `numerical` (L-BFGS full-matrix `eigvalsh`) |

*Note on Audit B Replay (`AGENTS.md` Rule 5):* Because $n = 1{,}352 > 500$, exact integer verification of [`data/t5_dual_cert_U_1352_full.json`](../data/t5_dual_cert_U_1352_full.json) and [`data/t5_dual_cert_X0123_u_J.json`](../data/t5_dual_cert_X0123_u_J.json) runs on `wick` in `2.87s` / `2.49s` (`341 MB` peak RSS) via `scripts/t5_step3_exact_gershgorin_and_s2.py`.

### 1.3 Complete 4-Sign Profile Census Across All `16,807` Words of $\mathbb{Z}_7^5$ (`computer-assisted (exact)`)

Checking every non-exit word of $\mathbb{Z}_7^5$ avoiding `{700, 11554}` gives `16,321` words with well-defined 4-sign vectors `signs(x) ∈ {-1, 0, +1}^4` under $f^0..f^3$ ([`data/t5_step1_ocean_anatomy.json`](../data/t5_step1_ocean_anatomy.json)):

| `# Nonzero Signs` | All Eligible $\mathbb{Z}_7^5$ | Inside $U_{1352}$ | Outside $U_{1352}$ & Uncovered by `ocean372` | With `(-1)` Sign (All) | With `(-1)` Sign (In $U_{1352}$) |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `4` | `4,049` | `384` | `2,646` | **`10`** | **`10`** (`100%`) |
| `3` | `4,060` | `452` | `2,770` | `32` | `24` |
| `2` | `3,778` | `330` | `2,540` | `120` | `84` |
| `1` | `2,448` | `184` | `1,686` | `176` | `80` |
| `0` | `1,986` | `0` | `1,483` | `0` | `0` |
| **Total** | **`16,321`** | **`1,350`** (`+2` exits) | **`11,125`** | **`338`** | **`198`** (`140` missing) |

All `10` words in $\mathbb{Z}_7^5$ with 4 nonzero signs including a `-1` are **already** inside $U_{1352}$. Even adding all `140` remaining `-1`-sign words (every word in $\bigcup_{q=0}^3 f^{-q}(R_{104})$ avoiding exits!) produces **zero lift** in the cover LP (`rho* = 372.000000`, `data/t5_step23_deep_audit.json`) and keeps $\vartheta \le 370.343603$.

---

## 2. Step 1B — Exact Cover LPs for New Expanded, Internal-Wobble, Sliding-Bar, and Cross-Block $d=6$ Alphabets

### 2.1 Theorem 5.2 — Exact Markov Gluing Reduction & Sharp `k^* = 3` Wobble Onset (`proved` + `numerical`)

Consider a $(k+4)$-pitch bar in which each message selects **one** sliding 5-pitch window $[j, j+4]$ ($j \in \{0, \dots, k-1\}$), places a word $x \in U_{1352}$ there, and leaves the other $k-1$ pitches free (`*`).

**Theorem 5.2 (Exact Markov Gluing Reduction for $k$-Window Sliding Bars — `proved`).**
*A probability distribution $P$ on $\mathbb{Z}_7^{k+4}$ satisfies $P(\mathbb{Z}_7^j \times Q(x) \times \mathbb{Z}_7^{k-1-j}) \ge 1/M$ for all $x \in U$ and all $j \in \{0, \dots, k-1\}$ **if and only if** there exist $k$ nonnegative measures $w_0, \dots, w_{k-1}$ on $\mathbb{Z}_7^5$ of common total mass $M$ satisfying $\sum_{c \in Q(x)} w_j(c) \ge 1$ ($\forall j, x \in U$) and the 4D marginal matching equations*
$$\sum_{a \in \mathbb{Z}_7} w_j(a, y_1, y_2, y_3, y_4) \;=\; \sum_{b \in \mathbb{Z}_7} w_{j+1}(y_1, y_2, y_3, y_4, b) \qquad \forall y \in \mathbb{Z}_7^4,\; j = 0, \dots, k-2.$$
*Proof:* ($\Rightarrow$) Take $w_j$ to be the $[j, j+4]$-marginal of $M \cdot P$; both sums equal the $[j+1, j+4]$-marginal. ($\Leftarrow$) Note that summing the matching equations over $y \in \mathbb{Z}_7^4$ forces $\sum w_0 = \sum w_1 = \dots = \sum w_{k-1} = M$. Define $P$ on $\mathbb{Z}_7^{k+4}$ as the order-4 Markov chain with initial 5-block law $w_0 / M$ and transitions $K_j(y_5 \mid y_1..y_4) := w_{j+1}(y_1..y_5) / m_j(y_1..y_4)$ where $m_j(y_1..y_4) := \sum_a w_j(a, y_1..y_4)$ (arbitrary on measure-zero tuples $m_j = 0$). By induction on $j$, the $[j, j+4]$-marginal of $P$ is identically $w_j / M$. $\square$

Evaluating this exact LP on `wick` ([`data/t5_markov_sliding_curve.json`](../data/t5_markov_sliding_curve.json), HiGHS IPM, `min_cov = 1.00000000`, `max_bal_err <= 1.59e-10`) exposes a **sharp phase transition at $k^* = 3$**:

| Sliding Windows $k$ | Bar Length $L = k+4$ | Exact Markov Cover $\rho_{\text{slide}}(U_{1352}, k)$ | Per-Pitch Ceiling $\rho^{1/5}$ | Cross-Check / Note |
| :---: | :---: | :---: | :---: | :--- |
| `1` | `5` (aligned) | `372.000001` | `3.26669500` | Matches `ocean372.txt` |
| **`2`** | **`6` (1-step wobble)** | **`372.000000`** | **`3.26669500`** | **ZERO GAIN! Independently confirmed on full $7^6$ LP `C5` (`[371.999999, 372.000000]`)!** |
| **`3`** | **`7` (2-step wobble)** | **`373.991940`** | **`3.27018595`** | **Sharp phase transition (`k^* = 3` first breaks `372`!)** |
| `4` | `8` (3-step wobble) | `375.845954` | `3.27342184` | `max_bal_err = 1.04e-14` |
| `5` | `9` (4-step wobble) | `377.054169` | `3.27552372` | `max_bal_err = 2.83e-14` |
| `∞` | stationary flow | `380.548099` | `3.28157180` | Matches Move 100 `ocean_flow.txt = 380.5481` to 7 digits (`3.44s`) |

### 2.2 Complete Exact Cover LP Table Across All 24 Tested Alphabets (`data/t5_step1b_cover_lps.json` & `data/t5_step23_deep_audit.json`)

Every row below reports rigorous primal upper (`w / min_row`) and dual lower (`y^T rhs / max_cell_load`) brackets (`scripts/t5_step1b_new_alphabets_cover_lp.py`, `scripts/t5_step23_deep_audit_and_6d.py`):

| Alphabet Family & ID | Dim $d$ | Words | Dual LB | Primal UB | Per-Pitch Ceiling $\rho^{*\,1/d}$ | Beats `3.266695`? |
| :--- | :---: | ---: | ---: | ---: | :---: | :---: |
| `CTRL_X0_367` (seed $X_0$) | `5` | `367` | `367.000000` | `367.000000` | `3.25786597` | Control |
| `CTRL_U1352_noJ` ($U_{1352} \setminus J$) | `5` | `1,342` | `367.000000` | `367.000000` | `3.25786597` | Control |
| `CTRL_U1352` (Ocean library) | `5` | `1,352` | `372.000000` | `372.000000` | `3.26669500` | Baseline |
| `A1_G712_plus_br22` (`G_712` + `(2,2)`-br) | `5` | `722` | `372.000000` | `372.000000` | `3.26669500` | No (`+0`) |
| `A2_U1352_plus_br22rot` ($U$ + rot `(2,2)`-br) | `5` | `1,392` | `372.000000` | `372.000000` | `3.26669500` | No (`+0`) |
| `U1352_plus_all140_neg1` (all `(-1)` in $\mathbb{Z}_7^5$) | `5` | `1,492` | `371.999999` | `372.000000` | `3.26669500` | No (`+0`) |
| `G712_u_sigG712` (2-shift `G_712` core) | `5` | `1,386` | `372.000000` | `372.000000` | `3.26669500` | No (`+0`) |
| `A3_X0_sigX0_ports` ($X_0 \cup \sigma(X_0)$ + ports) | `5` | `730` | `367.000000` | `367.000000` | `3.25786597` | No (`+0`) |
| `A4_U1352_plus_sigX0` ($U \cup \sigma(X_0)$) | `5` | `1,679` | `372.862160` | `372.862160` | `3.26820780` | **YES (`+0.00151`)** |
| `A5_U1352_plus_sigX0_sigJ` | `5` | `1,689` | `373.202097` | `373.202097` | `3.26880351` | **YES (`+0.00211`)** |
| **`A6_S2_two_shifts` ($U \cup \sigma(U)$)** | **`5`** | **`2,566`** | **`396.015977`** | **`396.015977`** | **`3.30782512`** | **YES (`+0.04113`)** |
| **`A7_S3_three_shifts`** ($U \cup \sigma U \cup \sigma^2 U$) | **`5`** | **`3,660`** | **`426.018169`** | **`426.018169`** | **`3.35649206`** | **YES (`> \vartheta_7`)** |
| **`B1_U1352_plus_even1star_ax0`** (`+781` 1-star) | **`{4,5}`** | **`2,133`** | **`382.181627`** | **`382.181627`** | **`3.28438425`** (fp) | **YES (`+0.01769`)** |
| `C0_CTRL_X0_x_024` | `6` | `1,101` | `1,101.000000` | `1,101.000000` | `3.21339825` | Control |
| `C1_CTRL_U1352_x_024` | `6` | `4,056` | `1,116.000000` | `1,116.000003` | `3.22065372` | Control |
| `C2_stagger2_X0_024` (2-pos `5+1` $X_0$) | `6` | `2,200` | `1,100.999997` | `1,101.000000` | `3.21339825` | No (`+0`) |
| `C3_stagger6_X0_024` (all 6-pos `5+1` $X_0$) | `6` | `5,746` | `1,189.831805` | `1,189.831807` | `3.25522438` | No (`< Ocean`) |
| `C4_stagger2_U1352_024` (2-pos `5+1` $U$) | `6` | `7,946` | `1,194.567610` | `1,194.567621` | `3.25738023` | No (`< Ocean`) |
| `C5_wobble2_U1352_in_6bar` (full $7^6$ 2-win) | `5/6` | `2,704` | `371.999999` | `372.000000` | `3.26669500` | No (`+0`) |
| `C5b_wobble2_X0_in_6bar` (full $7^6$ 2-win) | `5/6` | `734` | `367.000000` | `367.000001` | `3.25786597` | No (`+0`) |
| `D6_CTRL_M1120` / `2cyc` / `3cyc` / `∪ stag2X0` | `6` | `1,120..3,342` | `1,119.999995` | `1,120.000002` | `3.22257478` | No (`+0`) |
| `D6_1109_2cyc` (2-shift `d6_1109`) | `6` | `2,209` | `1,108.999993` | `1,109.000000` | `3.21727801` | No (`+0`) |
| **`D6_M1120_u_stag2U`** (`M1120 ∪ stag2(U)`) | **`6`** | **`8,998`** | **`1,244.496601`** | **`1,244.496604`** | **`3.27968615`** | **YES (`+0.01299`)** |

*Exact Mixed `{4,5}`-Pitch Cover Formulation (`B1`, `proved`):* For a fixed rate $r$, solving $\rho_{5,*}(r) := \min_{w \ge 0} \{\sum_c w_c : w(Q(x)) \ge 1\;(\forall x \in \mathcal{W}_5),\; w(Q_*(y)) \ge r\;(\forall y \in \mathcal{L}_4)\}$ yields a valid sampling law $p = w / M$ at the fixed point $M = \rho_{5,*}(r^*) = (r^*)^5$: full 5-pitch words accept with probability $\ge (r^*)^{-5}$, 4-pitch 1-star lines accept with probability $\ge r^*/M = (r^*)^{-4}$, whole stars accept with probability $1$, and separated partial words accept disjoint events, proving $\sum_w (r^*)^{-d(w)} \le 1$. On `B1` (`U_{1352}` + the `781` even-only exit-avoiding 1-star lines of `OCEAN_SLOTS.md#L120`), fixed-point iteration converges to `r^* = 3.28438425` (`\rho_{5,*}(r^*) = 382.181627`, `gap = 1.73e-9`). Notice that **pure `d6_M1120`** (even across 3 cyclic shifts or combined with `stagger2(X_0)`) stays **flat at `1,120.000000`**, whereas fusing `d6_M1120` with staggered `U_{1352}` (`D6_M1120_u_stag2U`) surges to `1,244.496603` (`3.279686^6`).

---

## 3. Steps 2 & 3 — Exact Sound Decoding Proofs, Rigidity Audits, and Rate Evaluations

Breaking the cover ceiling $\rho^* > 372^{1/5}$ is **necessary** (Opus Lemma 5.2), never sufficient. We executed **four exact decoding & rate audits** across every promising alphabet escape ([`scripts/t5_step23_decoding_and_rate_probes.py`](../scripts/t5_step23_decoding_and_rate_probes.py), [`scripts/t5_step23_deep_audit_and_6d.py`](../scripts/t5_step23_deep_audit_and_6d.py), [`scripts/t5_probe1c_leaf_upgrade_test.py`](../scripts/t5_probe1c_leaf_upgrade_test.py), [`scripts/t5_step3_exact_gershgorin_and_s2.py`](../scripts/t5_step3_exact_gershgorin_and_s2.py)):

### 3.1 Probe I — Direct Physical-Leaf Upgrade Beyond $U_{1352}$ Inside Ocean's Verified Decoding Proof

**Soundness Theorem (`proved`):** Ocean's physical verifier `ocean_decode.py` never requires physical leaves $L_i$ to lie in $U_{1352}$. Replacing any active leaf $L_i$ by a new independent set $L_i' \subset \mathbb{Z}_7^5$ avoiding exits `{700, 11554}` preserves 100% of `ocean_decode.py` and `ocean_mass.py` verbatim if and only if (a) $box(L_i')$ is disjoint from $box(L_j)$ for every leaf $L_j$ paired against $L_i$ in `apart()`, and (b) $f^3(x) \in E$ for all $x \in L_i'$ whenever `parity(i)` is invoked by a negative-part call.

**Exact Audit Result (`data/t5_step23_decoding_probes.json`, `data/t5_step23_deep_audit.json`, `data/t5_probe1c_large_leaves.json`):**
- Tracing all `262` active plans in `routes[-1]` extracts **`91` active physical leaves**, **`1,039` required pairwise leaf-disjointness edges**, and **`11` parity-constrained leaves**.
- **Insertion rigidity (`computer-assisted (exact)`):** Across ALL `16,321` eligible non-exit words of $\mathbb{Z}_7^5$, **`0 / 91` active leaves have even a single insertable word** (`38 / 91` already satisfy `|Avail(i)| == |L_i|`).
- **Small/medium-availability exchange rigidity (`computer-assisted (exact)`):** On all `77 / 91` active leaves with `|Avail(i)| <= 600`, exact HiGHS MILP (`mip_rel_gap = 0`, `kOptimal`) proves **`0 / 77` admit a strictly larger independent set** (`|L_i'| > |L_i|`).
- **High-availability crystalline rigidity (`numerical` + exact local scan):** On all `14 / 91` leaves with `|Avail(i)| > 600` (largest: `leaf 2`, `orig = 357`, `|Avail| = 13,695` with `12,489` outside $U_{1352}$), every leaf is a crystalline slice of `X_0` or `X_1` (plus at most `2` $J$-swaps): across all `14` leaves, `deg1_in_orig ∈ {0, 2}`, yielding **`0` 1-for-2 size upgrades**, **`0` 1-for-1 4-sign upgrades outside $U_{1352}$**, and **`0` improvements across `5,000` random `Aut(C_7^5)` projections per leaf** (`best_aut5000 == orig_size` on `14 / 14`). Thus Ocean's existing `routes[-1]` plan graph cannot be cracked by leaf-by-leaf replacement outside $U_{1352}$.

### 3.2 Probe IIa — Exact Hall-Block Pentagon Criterion & Expanded $d = 5$ ($S_2$) Obstruction

**Lemma 5.3 (Exact Hall-Balance Criterion for 5-Group Pentagon Codes — `proved`).**
*Let $X_0, X_1 \subset C_7^{\boxtimes d}$ be two size-$m$ independent sets with common core $S = X_0 \cap X_1$ ($s = |S|$, $M = m - s$). Let $K \subset V \setminus (X_0 \cup X_1)$ be an independent set disjoint from $S$ with neighborhoods $A := N(K) \cap (X_0 \setminus S)$ and $B := N(K) \cap (X_1 \setminus S)$ satisfying $E(A, B) = \emptyset$. In the resulting 5-group pentagon $(K, A, X_1 \setminus (S \cup B), X_0 \setminus (S \cup A), B)$ (where non-consecutive groups are pairwise separated, supporting Move 100 `THREE.md`/`G119`/`REUSE.md` decoding verbatim), the pair-code non-core count is*
$$(M - |B|)^2 + (|K| + |B|)(M - |A|) + |K||A| + |A||B| = M^2 + (|K| - |A| - |B| + \dots) \text{ — specifically for } |A|=|B|=c|K|: \; M^2 + (1-c)|K|M + (c^2-c+1)|K|^2.$$
*Any $c > 1$ incurs an $O(M)$ linear loss that destroys the gain; zero linear loss requires tight Hall balance $|A| \le |K|$ and $|B| \le |K|$ (equality whenever $X_0, X_1$ are maximum).*

**Exact Audit Result (`computer-assisted (exact)`, `mip_rel_gap = 0`, `kOptimal`):**
- On `(X_0, X_1)`, across **all** `(<=2, <=2)` and `(<=3, <=3)` bridges in all of $\mathbb{Z}_7^5$ AND across **all `2,566` words of $S_2 = U_{1352} \cup \sigma(U_{1352})$**, literally **only the `10` `(1,1)`-ports of $J$** satisfy $E(N(v)\cap (X_0\setminus S), N(v)\cap (X_1\setminus S)) = \emptyset$ (`valid_cands = 10`, `deg_pairs = {(1,1): 10}`), proving **`MAX_TIGHT_HALL_K = 5` (OPT)** (recall `checks/ocean_cover.py` L228 requires `k = 7` to beat Ocean).
- Across **all four cross-shift pairs `(X_0, σ(X_q))`** ($q \in \{0, 1, 2, 3\}$, overlaps `4, 17, 8, 18`), exact enumeration inside $S_2$ yields **`valid_cands = 0` (`MAX_TIGHT_HALL_K = 0`)** on `4 / 4` pairs ([`data/t5_step3_exact_gershgorin_s2.json`](../data/t5_step3_exact_gershgorin_s2.json)).
- **Why $S_2$'s cover LP jumps to `396.016` while 2-frame decoding stalls:** Inspecting the optimal fractional dual packing `y*` of $S_2$ (`data/t5_step23_deep_audit.json`) reveals that `y*` is completely delocalized across **`2,450 / 2,566` words** (`max_y = 0.3819`, splitting mass `182.32` on $U \setminus \sigma U$, `182.34` on $\sigma U \setminus U$, `31.35` on $U \cap \sigma U$), and even `G_712 ∪ σ(G_712)` (`1,386` words) stays flat at $\rho^* = 372.000000$ ($\vartheta \le 369.979$). Converting $S_2$'s `396.016` fractional cover into an actual decodable code therefore requires genuine **$\ge 4$-frame / 8-frame simultaneous coordination** across both cyclic shifts — not a 2-frame pentagon or 2-shift `G_712` core!

### 3.3 Probe IIb — Exact Mixed `{4-Pitch (1-Star), 5-Pitch}` Internal-Wobble Obstruction

A 4-pitch 1-star partial word fixes 4 coordinates (weight $t^{-4} = t \cdot t^{-5}$), so replacing a blocked subset $N(K) \cap X_0$ by an independent cluster $K$ of 1-star lines yields a valid mixed-length partial code beating `367` if and only if $t|K| - |N(K) \cap X_0| > 0$.

**Exact Audit Result (`computer-assisted (exact)`, `mip_rel_gap = 0`, `kOptimal`):**
- Across **all `12,005` 4-pitch 1-star lines** in $\mathbb{Z}_7^5$ (`5` axes $\times$ `2,401`), **zero lines touch `<= 5` words of $X_0$** (`min = 6`; exact histogram `{6: 10, 7: 20, 8: 190, 9: 560, 10: 1310, ...}` — `data/t5_step23_decoding_probes.json`).
- Even raising the rate parameter all the way to **$t = 3.5 > \vartheta(C_7) > t_{\text{Ocean}}$**, exact HiGHS MILPs prove strictly negative cluster Hall surplus:
  - Over all `220` 1-star lines across all 5 axes with `deg_{X_0} <= 8`: **`max_surplus(t=3.5) = -2.500000` (OPT)** (`|K|=1, |blocked|=6`);
  - Over all `781` even-only exit-avoiding 1-star lines of `B1` (`ax = 0`): **`max_surplus(t=3.5) = -3.500000` (OPT)** (`|K|=1, |blocked|=7`).
- Thus, although `B1` lifts the mixed cover ceiling to `382.181627 = 3.284384^5`, every 1-star line carries a `>= 2.5`-word local replacement deficit against $X_0$ that cannot be canceled by multi-line clustering.

### 3.4 Probe IIc & `7`-Bar (`k = 3`) — Exact Cross-Block Wobble Decoding Proof & Single-Bar Collapse

**Exact Box-Disjointness Separation Theorem (`proved`):** For any finite set of partial words on a length-$L$ bar ($L = 6$ or $7$), assign each partial word $w$ its output box $Q_L(w) \subset \mathbb{Z}_7^L$ (taking $\{a, a+1\} \bmod 7$ on fixed coordinates and all of $\mathbb{Z}_7$ on free `*` coordinates). Two partial words separate on at least one jointly fixed coordinate if and only if $Q_L(w_1) \cap Q_L(w_2) = \emptyset$. If $\sum_{w \in I} r^{-d(w)} > 1$ for a box-disjoint family $I$, filling free coordinates and the tail proves $\Theta(C_7) > r$.

**Exact Single-Bar MILP Evaluations (`computer-assisted (exact)`, `mip_rel_gap = 0`, `kOptimal`):**
1. **Mixed 6-Pitch Bar (`L = 6`: `367` Type-L `(x, *)` + `367` Type-R `(*, y)` + `1,120` genuine 6D `d6_M1120`, `1,854` items, `16,789` exact $\mathbb{Z}_7^6$ box conflicts):**
   - `LR_only` (`L ∪ R`): exact weighted optimum at $t_{\text{Ocean}} = 3.25885888404125$ is **`1,196.001210 = 367 t_{\text{Ocean}}`** (`counts = {'R': 367}`, exact decodable rate `3.25786597`, box-disjoint verified).
   - `LRF_mixed_6bar` (`L ∪ R ∪ F`): exact weighted optimum is **`1,196.001210 = 367 t_{\text{Ocean}}`** (`counts = {'L': 367}`, exact decodable rate `3.25786597`, box-disjoint verified; Ocean target is $t_{\text{Ocean}}^6 = 1{,}197.8249$).
2. **7-Pitch `k = 3` Sliding Wobble Bar (`L = 7`: `367` `(x,*,*)` + `367` `(*,y,*)` + `367` `(*,*,z)`, `1,101` items, `20,159` exact $\mathbb{Z}_7^7$ box conflicts — the VERY FIRST bar length whose Markov cover breaks `372`, at `373.992`!):**
   - Exact HiGHS MILP (`0.74s`, `kOptimal`): **`alpha_exact = 367`** (`counts = {'T0': 367, 'T1': 0, 'T2': 0}`, rate `3.25786597`, **zero single-bar mixing gain**).

---

## 4. Diagnosis of the Exact Remaining Bottleneck & Honest Constructive Outlook

1. **Why Ocean sits at `3.25885888404125` (`367.5596^{1/5}`) vs. `372^{1/5}` (`3.266695`):**
   - More than half (`55.7%`) of the apparent `0.007836` gap is **not real headroom at all** — it is the integrality/SDP gap between fractional box cover $\rho^*(U_{1352}) = 372$ and our new exact-over-$\mathbb{Q}$ Lovász spectral ceiling $\vartheta(U_{1352}) \le \mathbf{369.519678}$ (`3.26232718^5`, Theorem 5.1).
   - Inside $U_{1352}$, the remaining `0.003468` gap (`367.56` vs `[368.67, 369.52]`) is locked by the fact that `G_707` ($C_5[5,5,330,330,5]$) already caps at `367.861` (`3.259393^5`), the 8-group $H_8$ double-pentagon caps at `368.667` (`3.260820^5`) yet has `alpha_w(H_8^2) = 335^2 + 25` identical to `G_707` because the two 5-word neutral halves `K` and `J \ K` form a conflicting $K_4$ clique in pair-prefix space, and Ocean's `91` active physical leaves are locally rigid (`0/91` insertion slack, `0/77` larger MIS, `0/14` local upgrades).
2. **What a genuinely gap-closing lower construction (`> 3.2623+` or `> 3.2667+`) MUST look like:**
   - **Not** aligned $U_{1352}$ tuning (now proved capped at **`3.26232718`** by Theorem 5.1).
   - **Not** 1-step 6-bar wobble (`k = 2` still capped at `372`, single-bar collapses to `367`), **not** single-bar 7-bar wobble (`k = 3` collapses to `367`), **not** single-frame 1-star internal wobble (`min deg = 6`, Hall surplus `<= -2.50` even at $t = 3.5$), and **not** 2-frame pentagons over $S_2$ (`MAX_K = 5` on `(X_0, X_1)`, `MAX_K = 0` on all 4 cross-shifts).
   - Any constructive grammar truly escaping `3.2623` into the `3.28–3.31` cover corridors (`S_2 = 396.016`, `D6_M1120 ∪ stag2(U) = 1,244.50`, `k >= 3` sliding bar `373.99..380.55`) must **replace Ocean's 4-sign parity calculus** with a **multi-bar / multi-shift ($\ge 4$-frame across $\sigma$) joint decoding invariant** capable of coupling the delocalized `2,450`-word dual support of $S_2$ (or coordinating sliding boundaries across $\ge 2$ consecutive 7-pitch bars without collapsing to single-bar independence!).

---

## 5. Artifact Manifest & Hygiene

- **Scripts (all verified clean under `python3 -B -W error -m py_compile`):**
  - [`scripts/t5_step1_ocean_anatomy.py`](../scripts/t5_step1_ocean_anatomy.py)
  - [`scripts/t5_step1b_new_alphabets_cover_lp.py`](../scripts/t5_step1b_new_alphabets_cover_lp.py)
  - [`scripts/t5_step1c_polish_markov_and_6d.py`](../scripts/t5_step1c_polish_markov_and_6d.py)
  - [`scripts/t5_step23_decoding_and_rate_probes.py`](../scripts/t5_step23_decoding_and_rate_probes.py)
  - [`scripts/t5_step23_deep_audit_and_6d.py`](../scripts/t5_step23_deep_audit_and_6d.py)
  - [`scripts/t5_probe1c_leaf_upgrade_test.py`](../scripts/t5_probe1c_leaf_upgrade_test.py)
  - [`scripts/t5_step3_exact_gershgorin_and_s2.py`](../scripts/t5_step3_exact_gershgorin_and_s2.py)
- **Archived Compact Certificates & Data (`data/t5_*.json`, `176 KB` total):**
  - [`data/t5_dual_cert_U_1352_full.json`](../data/t5_dual_cert_U_1352_full.json) (`76 KB`, exact rational $Y_{\text{rat}}$ for Theorem 5.1)
  - [`data/t5_dual_cert_X0123_u_J.json`](../data/t5_dual_cert_X0123_u_J.json) (`68 KB`, exact rational $Y_{\text{rat}}$ for $X_{0123} \cup J$)
  - [`data/t5_step1_ocean_anatomy.json`](../data/t5_step1_ocean_anatomy.json), [`data/t5_step1b_cover_lps.json`](../data/t5_step1b_cover_lps.json), [`data/t5_markov_sliding_curve.json`](../data/t5_markov_sliding_curve.json), [`data/t5_step23_decoding_probes.json`](../data/t5_step23_decoding_probes.json), [`data/t5_step23_deep_audit.json`](../data/t5_step23_deep_audit.json), [`data/t5_probe1c_large_leaves.json`](../data/t5_probe1c_large_leaves.json), [`data/t5_step3_exact_gershgorin_s2.json`](../data/t5_step3_exact_gershgorin_s2.json)
- **`wick` hygiene:** `/home/callard/shannon/scratch/move153_t5/` completely emptied; zero running Track 5 processes; `/home/callard/shannon/scratch/phase.GYOdWJKI/` verified untouched.
