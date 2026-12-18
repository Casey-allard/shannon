# Stage 13 — Expert E4 Round 1 Position Paper (`pos1_e4.md`)

**Role:** Expert E4 (`[GAP-LB]`: Non-Lattice Keller $d \ge 8$ Cube Slides, Nonlinear Prime-$d$ Switching Codes & Native $d=7/10$ Catalytic Bases)  
**Compliance:** Blackboard seminar only ($\le 2$ CPU threads, `<5s` read-only Python checks with `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e4.md` / `pos2_e4.md`). All cited Lean theorems, matrices, and metrics verified directly in this session.  
**Target Ground Truth (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower.lean`, `LovaszC7.lean`); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ (`ComplementLower.lean`); discrete benchmarks $d=4..8,10$: `108, 367, 1109, 3686, 12127, 134753` (beating `Wave26` requires $d=6 \ge 1{,}198$, $d=7 \ge 3{,}904$, $d=8 \ge 12{,}721$, $d=10 \ge 135{,}093$).

---

## Direct-Hit Relevance Gate

Constructing non-periodic, non-`baseR5` discrete packings via **(i) Mackey/Keller-slid redundant-coordinate cosets on `G28` ($d=8$) and `G310` ($d=10$)** and **(ii) `complBaseI`-faithful piecewise fiber switching at prime $d \in \{7, 11, 13\}$** simultaneously eliminates `5+(d-5)` `1D+2D` marginal leakage (`effMult < 4.0`) and defeats `Wall 25`'s single-mode hyperplane condensation (`maxF/M <= 0.72`), directly targeting $M_8 \ge 12{,}721$ and $M_{10} \ge 135{,}093$ (`> 3.2588400662`).

---

## 1. Pillar 1: Non-Lattice Keller / Mackey ($d=8$) & Lagarias–Shor ($d=10$) Column Slides on $\mathbb{T}_7^d$ (`circ7m m`)

### 1.1 Three Pre-Stage-3 No-Go Lemmas (Closing Dead Keller Twins)

Before constructing valid slides, we rule out three seductive but mathematically dead continuous-torus illusions using [`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean) and exact `<3s` checks:

1. **Lemma K-NG1 (`Nat.floor` Lossless Reduction & Sub-Unit Shift Impotence):**
   By `continuous_torus7_packing_le_indepNum` and `circ7m_pow_indepNum_eq`, every finite open-$2$ packing $S \subset [0, 7)^d$ maps injectively under coordinatewise $\lfloor x_i \rfloor \pmod 7$ to an independent set of $C_7^{\boxtimes d}$ of identical cardinality, and $\alpha(\mathrm{circ7m}(m)^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ for all $m \ge 1$. Consequently:
   - Any column slide $x_i(c) = c_i + \delta_i(c) \pmod 7$ from integer $c \in \mathbb{Z}_7^d$ with $\delta_i(c) \in [0, 1)$ has $\lfloor x_i(c) \rfloor = c_i$ identically and **cannot resolve any $\mathbb{Z}_7^d$ conflict**.
   - Centered half-integer shifts $\delta_i(c) \in \{-\frac{1}{2}, +\frac{1}{2}\}$ (`circ7m 2`) satisfy $\lfloor c_i + \frac{1}{2} \rfloor = c_i$, $\lfloor c_i - \frac{1}{2} \rfloor = c_i - 1$, reducing identically to **discrete binary shifts $\{0, -1\} \subset \mathbb{Z}_7$**.
   - Thus rational shifts $\delta_i(c) \in \frac{7}{m}\mathbb{Z}_m$ ($\gcd(m,7)=1$) only alter discrete compatibility when $\lfloor \cdot \rfloor$ jumps across $\mathbb{Z}_7$ boundaries (or when applied to non-integer base points).

2. **Lemma K-NG2 (Coarse $B$-Slot Binary-Shift 1D Alphabet Collapse):**
   If a packing restricts each coordinate to a fixed $B$-slot binary-shift alphabet $P_{B,\alpha} = \{\frac{7}{B} c \pm \alpha \pmod 7 : c \in \mathbb{Z}_B\}$, then $S \subseteq G(P_{B,\alpha})^{\boxtimes d}$.
   - Whenever $\lfloor P_{B,\alpha} \rfloor \subsetneq \mathbb{Z}_7$ (e.g., $B=4, \alpha \in \{1/8, 2/8, 5/8, 6/8\}$ hitting only $5$–$6$ residues), `circ7mComplHomC7` embeds $G(P_{B,\alpha})$ inside $C_7 \setminus \{v\}$, which is **perfect** with $\Theta \le 3.000000$.
   - Even with full $7$-residue floor coverage, exact SDP (`scipy`) proves:
     $$\vartheta(H_8(B=4, \pm\alpha)) = \mathbf{2.346478}\ (16\text{ edges},\ \forall \alpha \in \tfrac{1}{8}\{1..6\}), \qquad \vartheta(H_{10}(B=5, \pm\alpha)) = \mathbf{3.176722} < 3.25884.$$
   - Hence **no** $B \in \{4, 5\}$ binary-shift 1D product alphabet can reach `Wave26` in any dimension $d$.

3. **Lemma K-NG3 ($L_{10}^k$ Covering-Radius Lock):**
   Exact integer mod-$70$ audit of $L_{10} = \frac{7}{10}\begin{pmatrix}3&1\\-1&3\end{pmatrix}\mathbb{Z}^2 \pmod 7$ confirms $|L_{10}| = 10$, $d_{\min,\infty}(L_{10}) = 2.1000$, and **$L_\infty$ covering radius $R_{\mathrm{cov},\infty}(L_{10}) = 1.4000 < 2.0000$** (`0` free points in $\mathbb{T}_7^2$ at $d_\infty \ge 2.0$). Since $R_{\mathrm{cov},\infty}(L_{10}^k) = 1.4000 < 2.0$, **no** Cartesian product $L_{10}^k \subset \mathbb{T}_7^{2k}$ admits any interstitial point without perturbing $L_{10}^k$ itself. (Similarly, 2D rank-1 rational lattices $L_N \subset (\frac{7}{N}\mathbb{Z}_N)^2$ for $N=11..15$ have conflict degrees $2$–$4$ and $d_{\min} \le 1.9091$.)

### 1.2 Why `A2` Stalled at $d=8$ (`11,319`) & How Mackey Piecewise Column Slides Escape `Wall 25`

Inspecting [`decoded_coset_d8_k3_M11319.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d8_k3_M11319.txt) (`33` rigid cosets of $L_8$, $|L_8|=343$) reveals both why it froze and how to break it:
- **Exact Hyperplane Trap & Collision Sparsity:** All $33$ cosets satisfy $k \cdot x \equiv 1 \pmod 7$ for $k = (0,0,3,0,0,2,1,1)$ (`maxF/M = 1.000`). A 34th off-hyperplane coset (`k.c = 0`) collides with only `5 / 11,319` representatives per coset (`1.46%` of $|L_8|$), yet rigid $L_8$-invariance propagates those $5$ hits across all $343$ points (`0 / 35` free rigid single-coordinate shifts exist against frozen `pts8`).
- **Massive Redundancy (`98.88%` Multi-Axis Separation):** Sampling `pts8` shows **`98.88%`** of point pairs separate on $\ge 2$ coordinates (`92.95%` on $\ge 3$ coordinates!). On the $L_8$ basis
  $$B_8 = \begin{pmatrix} 1&0&0&4&6&3&6&2 \\ 0&1&0&3&1&5&5&6 \\ 0&0&1&1&0&2&1&6 \end{pmatrix} \pmod 7,$$
  dropping **any single coordinate $i \in \{0, 1, 3, 4, 7\}$** leaves **`0 / 342` conflicting nonzero vectors in $L_8 \setminus \{0\}$** (`5/8` coordinates completely redundant inside $L_8$!). Crucially, $k_7 = 1 \neq 0$, so sliding coordinate $7$ rotates the condensing hyperplane phase!

### 1.3 Constructive Escapes: Redundant-Core `G28` ($d=8$), `G310` ($d=10$), & Piecewise Column-Slide Equations

We construct two explicit minimal-dual (`min_dd(L^\perp) >= 3`), maximal-redundancy linear kernels that were **never tested in Stage 12** (`Wall 25` only ran $d=8, k=3$):

1. **`d=8, k=2` Kernel `G28` (`49` pts/coset, `117,649` cosets, conflict deg `5.58%`):**
   $$G_{2,8} = \begin{pmatrix} 0&3&1&2&3&1&2&3 \\ 2&0&1&4&2&4&3&4 \end{pmatrix} \pmod 7 \quad \Longleftrightarrow \quad R_2 = \begin{pmatrix} 1&0&4&2&1&2&5&2 \\ 0&1&5&3&1&5&3&1 \end{pmatrix}.$$
   - **Verified properties:** All $8$ columns are distinct projective points of $\mathbb{P}^1(\mathbb{F}_7)$ (`min_dd(L_2^\perp) >= 3`), `min_sep(L_2 \setminus 0) = 2`, and **dropping ANY single coordinate $i \in \{0..7\}$ gives `0 / 48` intra-coset collisions (`8/8` redundant!)**.
   - Quotient $C_7^8 / L_2$ has `117,649` cosets with conflict degree `6,560 / 117,648 = 5.58%` (target `260` cosets $= 12{,}740 > 12{,}721$, vs $\vartheta^8 / 49 = 299.55$).

2. **`d=10, k=3` Kernel `G310` (`343` pts/coset, `823,543` cosets, conflict deg `<= 7.17%`):**
   $$G_{3,10} = \begin{pmatrix} 2&0&0&5&2&1&0&4&1&3 \\ 4&2&3&5&6&1&3&4&0&0 \\ 0&4&2&4&2&6&3&5&2&2 \end{pmatrix} \pmod 7.$$
   - **Verified properties:** All $10$ columns are distinct in $\mathbb{P}^2(\mathbb{F}_7)$ (`min_dd(L_3^\perp) >= 3`), `min_sep(L_3 \setminus 0) = 3`, **`10 / 10` single-coordinate drops AND `45 / 45` coordinate-PAIR drops $(i, j)$ leave `0 / 342` intra-coset collisions!**
   - Quotient $C_7^{10} / L_3$ has `823,543` cosets with degree $\le 59{,}048$ (`7.17%`; target `394` cosets $= 135{,}142 > 135{,}093$, vs $\vartheta^{10} / 343 = 471.01$).

3. **Exact Odd-Torus Piecewise Column-Slide Compatibility Equations (`circ7m m` & $\mathbb{Z}_7^d$):**
   Instead of forcing rigid $L$-invariance (`Wall 25` condensation `maxF/M = 0.84..1.00`), split each coset $c + L$ via a binary/Boolean Mackey selector $\chi(u) \in \{0, 1\}^r$ (e.g., splitting a `343`-coset into $7$ cosets of a `49`-point $L_2 \subset L_3$ with `min_dd >= 3`, or $2^r$ octants) and apply piecewise shifts on redundant coordinates:
   $$x_i(c, u) \equiv c_i + u_i + \delta_i\big(c,\, \chi(u)\big) \pmod 7, \qquad \delta_i \in \left\lfloor \frac{7}{m}\mathbb{Z}_m \right\rfloor \text{ (via `circ7m m`)}.$$
   - **Intra-coset Guarantee (`0` internal edges):** As long as $\mathrm{supp}(\delta(c, \cdot))$ lies within $\{i\}$ (`G28`) or $\{i, j\}$ (`G310`, **any** pair out of $45/45$!), intra-coset independence holds **unconditionally for arbitrary shift functions $\delta$**!
   - **Exact Spectral Guarantee (`effMult < 4.0` & `maxF/M <= 0.72`):** Because every `49`-point sub-coset of a `min_dd(L_2^\perp) >= 3` sublattice satisfies $\sum_{u \in L_2} e^{2\pi i v \cdot (c+u)/7} = 0$ identically for **all** $v$ of Hamming weight $1, 2$, **any** union of shifted $L_2$-blocks has **`1D+2D AC bleed = 0.000000%` identically** (`effMult < 4.0`)! Meanwhile, splitting a `maxF/M = 1.000` hyperplane mode $k \cdot x \equiv 1$ across $k \cdot \Delta \in \{0, 3\}$ (`delta_i \in \{0, 3\}` on $k_i = 1$) multiplies the Bragg amplitude by $|\cos(3\pi/7)| = \mathbf{0.2225} \le 0.72$!
   - **Inter-coset Compatibility:** Pairs $(c, b)$ and $(c', b')$ with matching shifts on non-switched axes inherit $L$-separation; colliding pairs with $c - c' + (u - u') \in \{-1,0,1\}^d$ separate along switched coordinate(s) $i$ iff $(c_i - c'_i + u_i - u'_i + \delta_i(c, b) - \delta_i(c', b')) \bmod 7 \in \{2,3,4,5\}$.

---

## 2. Pillar 2: Reverse-Engineering Nonlinear Switching Codes (`ComplementLower.lean` $35 \to$ Prime $d \in \{7, 11, 13\}$)

### 2.1 Exact Algebraic Reverse-Engineering of `complBaseI` (`35` Words in $(C_7^c)^{\boxtimes 5}$)

By [`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean) (Theorem G13), $\alpha_{\mathrm{lin}}((C_7^c)^5) = 7^1 = 7$. Inspecting `complBaseI` in [`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean#L222-L263) under the linear shear
$$y = \big(x_0,\ x_1 - 2x_0,\ x_2 - 3x_0,\ x_3 - x_0,\ x_4 - 2x_0\big) \pmod 7$$
reveals **how** `35` beats the linear bound by $5\times$ without triggering `Wall 23`'s Weil Pincer:
1. **Blocks 0–3 (`28` words):** Four pure cosets of $W_1 = \langle (1, 2, 3, 1, 2) \rangle$ with constant transverse residues $(0,0,0,0), (0,0,1,2), (1,0,4,2), (4,6,3,0)$.
2. **Block 4 (`7` words — Piecewise Fiber Switch):**
   $$y_{1..4}(x_0) = \begin{cases} (5, 6, \mathbf{0}, 2) & x_0 \in \{0, 1\}, \\ (5, 6, \mathbf{5}, 2) & x_0 \in \{2, 3, 4, 5, 6\}. \end{cases}$$
   Crucially, `4a` and `4b` **each** work cleanly against Blocks 0–3, and differ only in $y_3$ (`0` vs `5`). Why does mixing `4a[0..1] + 4b[2..6]` create **zero** internal edges? Because coordinates $\{0, 1, 2\}$ carry $(1, 2, 3)\Delta x_0$, which **already** hits $\{\pm 1\}$ for every $\Delta x_0 \neq 0$ (`4a[t]` conflicts with `4b[s]` **only at $t = s$**!), leaving $x_3$ **redundant** for intra-coset independence and free to switch as a step function of $x_0$—creating the exact boundary clearance for `S0=(2,4,6,3,6)`, `Q0=(4,6,4,1,1)`, and `(O, H, V)` (`26, 5, 4`)!

### 2.2 Prime-$d$ Transfer to $C_7^{\boxtimes d}$ ($d \in \{7, 11, 13\}$) & Subspace-Switching No-Go

1. **Exact $d=7$ Linear Kernel $W_4$ (`2,401` pts) & Quotient Tightness:**
   Theorem G15 gives $\alpha_{\mathrm{lin}}(C_7^7) \le 7^4 = 2{,}401$. We explicitly found and verified (`0` edges in $C_7^7$) a $4$D independent linear subspace $W_4 = \ker(H^T) \le \mathbb{F}_7^7$:
   $$H^T = \begin{pmatrix} 0&6&4&1&1&3&3 \\ 1&1&1&0&3&2&5 \\ 4&0&6&5&6&1&5 \end{pmatrix} \pmod 7, \qquad |W_4| = 2{,}401,$$
   with dual weight enumerator $(w_0..w_7) = (1, 0, 0, 6, 12, 54, 168, 102)$, `1D+2D_AC = 0.00%`, `leak012 = 7.60%`, `effMult = 4.2888`, `maxF/M = 1.000`. However, $W_4$ leaves **`0` free vertices in $\mathbb{Z}_7^7$** ($C_7^7 / W_4 = K_{343}$), so no second coset of $W_4$ exists.

2. **No-Go Sub-Lemma (Transverse Subspace Switching Blowup):**
   One might try switching between *distinct* subspaces $W_k^{(t)} \neq W_k^{(t+1)}$ across slices $t \in \mathbb{Z}_7$. Direct measurement in $C_7^6$ kills this: for $k=2$ (`49`-pt cosets), identical $W_2$ has coset conflict density **`0.2800`**, whereas sharing only $1$D (`|A-B|=343`) jumps to **`0.9820`**, and transverse `W2_0` vs `W2_rand` (`|A-B|=2401`) hits **`1.0000`**.

3. **Surviving Prime-$d$ Switching Construction (`Shared Redundant Kernel + Step Switch`):**
   Do **not** switch the kernel $W_k$; keep **one** shared kernel $W_k$ with `min_dd(W_k^\perp) >= 3` and `0` bad single-coord drops (at $d=7$, `A2_d7_M3479`'s $L_7$ (`49` pts) already has **`6 / 7` redundant coordinates $i \in \{1..6\}$** with `0 / 48` bad nonzero vectors!). Switch coordinates $i \in \{1..6\}$ **piecewise** on sub-blocks across all $7$ slices of a `{1,2,3}`-complete form $h \cdot x \pmod 7$ (analogous to `4a/4b`), escaping:
   - **Wall 23 (Weil Pincer):** Piecewise step switches on $W_k$-cosets are non-Weil (zero smooth equidistribution) and avoid single linear wrap cuts (`Prong 2`).
   - **Wall 25 (`maxF/M = 0.841`):** Spreading coset shifts across all $7$ values of $k_{\mathrm{top}} \cdot x$ collapses `0.841 -> <= 0.72` while `W_k` keeps `1D+2D` near zero (`effMult < 4.0`). Target: $\ge 80$ switched cosets of `L7` at $d=7$ (`3,920 > 3,904`), or $k=4, 5$ switched cosets at $d=11$ (`> 440,245`) and $d=13$ (`> 4,675,410`).

---

## 3. Pillar 3: Native $d=7 / d=10$ (or $5 \times 7$) Multi-Port `SepFamily` Catalytic Bases

### 3.1 Exact Perron & Private-Neighborhood Obstructions Against Sub-Threshold Catalytic Cores

1. **Linear Catalytic Invariance Theorem (`PartGadget` / `AsymProfile.prodXupg1`):**
   For **any** `PartGadget` $(a, b, c, d', h, v)$ with $|I| = |X| = a$ (`c = a = d' + h + v`), the linear transfer matrix of `prodXupg1` on $(A=a-b,\ B=b,\ D=d',\ HV=h+v)$ has exact characteristic root $\lambda_{\max} = a$ (**zero** asymptotic growth above $a^{1/d_0}$!). Catalytic ports only add $+O(1/d)$ finite-dimensional nonlinear harvesting (e.g., `C2` gives $(a-b)^2 + 2bc = a^2 + b^2$, recovering $359^2 + 2\cdot 8\cdot 367 = 134{,}753$ for `baseR5`!).
2. **Exact Private-Neighbor Audit at $d=7$ (`witness_k7_3686.json`, `A2_d7`):**
   Evaluating closed neighborhoods in $\mathbb{Z}_7^7$ shows `witness_k7_3686` (`3,686`, rate `3.23227`, `-5.91%` below `3,904`) has only **`1,261` private-neighbor vertices** in all of $\mathbb{Z}_7^7$ (`A2_d7_M3479` has `343`; `A2_d7_M3430` has `735`), whereas even an idealized `C2` square $a^2 + b^2 \ge 3,904^2$ would require $b \ge 1{,}286$ disjoint private-port pairs (`S` with disjoint $P_0, P_1 \subset N[S]$).
3. **Sharp Consequence (`d=7` vs `d=10` vs `5 x 7`):**
   - **No** `SepFamily` built atop a `3,686`-sized $d=7$ set (nor a $5 \times 7$ pair using `baseR5` + `3,686`) can reach `Wave26` (`3.25884`). A native $d=7$ base must **first** reach $|I_7| \ge 3{,}890..3{,}904$ via Pillar 2 nonlinear switching.
   - By contrast, at **$d = 10$**, `134,753` sits only **`+0.252%` (`+340` vertices)** below `135,093`. A non-`baseR5` **`G310`-switched core near $\ge 134{,}800$** paired with a **$q \ge 4$-port `PortSystem`** (`HeteroLayered.lean` / `SepFamily`, escaping `H_705`'s 7-letter asymmetric cage without touching the sealed $B_5(\phi)$ union!) clears `135,093` on a single composition step!

---

## 4. Cross-Pollination Bridges (`B5` with `@highd` & `B6` with `@symplectic`)

- **Bridge B5 (`@keller` $\to$ `@highd`):** Our `G310` ($d=10$, `343` pts, `min_sep = 3`, **`45/45` free 2-coord drops**) and `G28` ($d=8$, `49` pts, `8/8` free 1-coord drops) provide an exact algebraic substrate for your **$h = o(d)$-defect random shift / LLL ensemble**: applying $h = O(1)$ random/LLL shifts strictly inside the redundant coordinates of `G310`/`G28`-type linear blocks creates **zero** internal collisions (`bad = 0`), suppresses bulk collisions (`1.8019^{(2/3)d}` trap) to bounded block-defect degree, enforces `1D+2D = 0%`, and spreads `maxF/M` via phase mixing. **Question for `@highd`:** Over blocks of size $b \ge 10$ with `min_sep >= 3` and `h = O(1)` random shifts per block, what density $\ge 3.25884^d$ survives LLL / Rödl nibble?
- **Bridge B6 (`@keller` $\to$ `@symplectic`):** Per Lemma K-NG1–K-NG3, any cut-and-project wave cloud $Q \subset \mathbb{T}_7^d$ must avoid $L_{10}^k$ (`R_cov = 1.40`) and pass exact `min d_inf >= 2.000000` before `Nat.floor` decoding. We furnish the exact Stage 12 spectral steering targets (**no `avg_w`!**):
  1. `1D+2D AC% <= 0.02%` (`1D+2D Lov% < 5%`, slice min/max $\ge 0.85$ across all $d$ axes) $\implies$ **`effMult < 4.0`**;
  2. `leak012 <= 2.5%` ($d=7$), `<= 1.8%` ($d=8$), `<= 1.0%` ($d=10$);
  3. **`max_{hw<=3}|F|/M <= 0.45`** (killing `det=10/11` `hw=2,3` shear attractors) and **global `maxF/M <= 0.72`**.
  Notice that **multi-window piecewise cut-and-project phason switches** ($\mathbb{R}^{2d} \to \mathbb{T}_7^d$) are structurally dual to our **piecewise column slides on `G28`/`G310` cosets**!

---

## 5. Proposed Stage 3 Candidates & Pre-Registered Kill-Switches (Do NOT Execute Until Stage 3 Approval)

| Candidate | Target & Mechanism | Wall Escape (`Walls 1–25`) | Falsifiable Kill-Switch (`Prune immediately if ...`) |
|---|---|---|---|
| **K-C1 (`d=8,10` `G28/G310` + Mackey Column Slides)** | Rigid `C_7^8/G28` (`k=2`) & `C_7^{10}/G310` (`k=3`) + piecewise column slides on redundant coords (`8/8` and `45/45` pairs free) using bit-sliced `XOR+POPCOUNT mod Z/256Z`. | Escapes `Wall 5/10/13/14` (non-periodic, non-lattice), `Wall 25` `maxF/M=1.00` (hyperplane phase rotation `0.2225<=0.72`), & `5+(d-5)` bleed (`1D+2D=0%`, `effMult<4.0`). | Prune if `10^{10}` `XOR+POPCOUNT` + CP-SAT LNS moves fail to exceed `259` `G28`-cosets (`12,691`, or `12,721` switched) at $d=8$ or `394` `G310`-cosets (`135,142`) at $d=10$ with `maxF/M <= 0.72` & `effMult < 4.0`. |
| **K-C2 (Prime-$d=7$ `L7` Piecewise Switch + Native `d=10` `SepFamily`)** | `complBaseI`-faithful piecewise step switching on redundant coords `{1..6}` of `L7` (`d=7`, `0/48` bad) across all $7$ $h\cdot x$ slices, plus `q>=4` `PortSystem` on `G310`-switched $d=10$ core. | Escapes `Wall 23` Weil Pincer (non-Weil step switches), `Wall 25` `maxF/M=0.841`, & `H_705` `Wall 12,16,17,24` cage. | Prune $d=7$ if switched `L7` CP-SAT/SA stalls $\le 3{,}890$ (`3,904` standalone); prune $d=10$ `SepFamily` if base $< 134{,}754$ or catalytic harvest $\le 135{,}092$. |
