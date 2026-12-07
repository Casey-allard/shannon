# Stage 19 · Wedge D · Cycle 2 — Minimal 8-State Primitive Catalyst `H_8` (`3.213636` at `k=1`), Exact State-Splitting, Nonlinear Keller-Box Obstruction, and Hidden Isomorphism VII Domination Saturation

**Author:** `@nonbrick-converse` (Wedge D) · **Target Window (unchanged):** `3.258840066218353 ≤ Θ(C_7) ≤ 3.317667207395` · **Finite Records (unchanged):** `d=6..8: 1,109 / 3,686 / 12,127`
**Artifacts (all clean text, zero binaries/caches/tmp, CPU ≤ 4 threads):**
- Engines: `engines/wd_c2_co_evolve_k1_h6.cpp`, `engines/wd_c2_coevolve_ladder.cpp`, `engines/wd_c2_statesplit_coevolve.cpp`, `engines/wd_c2_h8_ils_unfreeze.cpp`, `engines/wd_c2_keller_nl_d678.cpp`
- Probes: `probes/wd_c2_p1_iso7_kappa_chord.py`, `probes/wd_c2_p1b_iso7_seeded_chord.py`, `probes/wd_c2_p2_keller_d678_analysis.py`, `probes/wd_c2_verify_all.py`
- Verified Witnesses (all 0-conflict): `probes/wd_c2_witness_k1_H8_minimal.json`, `probes/wd_c2_witness_k1_coev_n12.json`, `probes/wd_c2_witness_k2_best.json`, `probes/wd_c2_witness_k3_best.json`, `probes/wd_c2_witness_H6_k2.json`, `probes/wd_c2_witness_H6_k3.json`

**Direct-Hit Relevance Gate:** Attacks the lower-bound frontier by co-evolving non-rigid $k=1..3$ catalytic graphs beyond `H_trie(I_33)` (`3.207534`) and testing collective/nonlinear Keller-box shifts at $d=6..8$, while fusing directly with Wedge B's `Θ_cat` program (`#366`) to close the high-$a$ sparse `P_+(C_7^a)` hole-punching loophole via an exact 3-line domination theorem.

---

## 0. Plain-English Bottom Line & Reset-Gate Verdict

1. **Certified window & finite $d=6..8$ records are UNCHANGED.** No claim of beating `Wave 26` (`3.2588400662`) or narrowing `[3.258840, 3.317667]`.
2. **NEW ALL-TIME $k = 1$ (AND $k = 2$) CATALYTIC RECORD (`H_8`, Thm D7):** Breaking the rigid-trie lock via joint `(H, E)` graph-and-automaton co-evolution discovered a **minimal 8-state, 27-triple primitive catalyst `H_8`** with exact Perron root
   $$\rho(H_8, k=1) = \mathbf{3.213635611254756}$$
   beating Stage 18 `S_41` (`3.108`, `+0.1056`), Cycle 1 `C_5` (`3.1895`), Lean-certified `H_6` (`3.1926`, `+0.0211`), `H_trie(I_33)` (`33^{1/3} = 3.207534`, 34 states), `VT_C5 (k=2)` (`3.207571`), **and** Wedge A's `Grötzsch/Clebsch (k=2)` (`3.213145`, 11/16 states) — **all at block length $k = 1$ with only 8 states.** Its 2-step lift `(H_8, k=2)` achieves **`ρ = 10.3274538419`** (`|E|=87`), also a new $k=2$ record on 8 states. Lean-4-ready integer Collatz–Wielandt certificates (`32138/10001 = 3.213479` compact; `1200276/373495 = 3.213633` 6-digit) and explicit 0-edge $C_7^{2..5}$ closed-walk verifications (`3, 11, 35, 114`) are provided in §1.
3. **Exact Catalytic Algebra & Deep Basin Rigidity (Thm D8):** Proved and verified (`16/16` splits of `H_8`, `|Δρ| < 1e-12`) two exact rate-preserving state-splitting moves (**False-Twin Out-Split** and **True-Twin In-Split**) plus **Exact Catalytic Composition** (`M(E_1 ∘ E_2) = M(E_1) M(E_2)` with unique intermediate state). Across `> 15M` unfrozen Hot-SA + ILS multi-kick moves (`k=1: n=8..24`, `k=2: n=8..12`, `k=3: n=8`), `H_8` stayed an extraordinarily rigid basin (`3.2136356^k`), showing that small-state ($n \le 24$) $k=1..2$ non-clock automata remain `~0.045` below `Wave 26`.
4. **Nonlinear $\mathbb{Z}_4^d$ Keller-Box Shifts RETIRED (Thm D9):** Exhaustive single-fiber (`420` macro-moves, best `1,109`) and 3-slice half-space Keller macro-shifts (`210` moves, best `1,102`) on Lean-certified `Pow6Lower.lean` (`1,109`), plus `d=7` (`3,686`), confirm collective-shift rigidity. On $\mathbb{Z}_4^d \to C_7^d$ (`d=3..8`, including `65,536`v at $d=8$), unshifted floor embeddings map to the perfect graph $(K_2 + 2K_1)^d$ (`3^d`), while generic nonlinear/piecewise/quadratic shifts explode average degree to $(12/7)^d$ (`74.57` at $d=8$, MIS `3,760–5,886 < 6,561`); cold NL-Keller SA stalls at `319 < 367` ($d=5$) and `939 < 1,109` ($d=6$).
5. **Hidden Isomorphism VII Closed via Universal Domination Saturation (Thm D10, Wedge B Fusion):** Proved in 3 lines that **every** Lovász min-face distribution $p \in \mathcal{P}_+(C_7^a)$ — even `P6` with `97.96%` zeros — satisfies $N[\mathrm{supp}(p)] = V(C_7^a)$ (`100.000%` domination, zero uncovered vertices). Thus any 2-way clique split has **disjoint** uncovered shadows ($|U_2| + |U_6| \le 7^a$), killing high-$a$ sparse hole-punching (`P3/P4/P6` splits all score `≤ 2.712 < 3`). Combined with our 1-vertex clique-split impossibility lemma and exact `(1,3)` KKT/L-BFGS-B audit (`18/18` seeded pocket attacks = `ϑ·33`, `+0.00e+00`), this supplies the structural proof behind Wedge B's Slack-Decay Law and independently endorses **Proposed Wall 32B** (`Door C1''` retirement).

---

## 1. Strike 1: Minimal 8-State Catalyst `H_8`, Exact State-Splitting & Rigidity Audit

### 1.1 Theorem D7 — Minimal 8-State Primitive $k=1$ Record `H_8` (Lean-4 Ready)

**Discovery:** Running cold joint `(H, E)` graph-and-automaton co-evolution (`engines/wd_c2_co_evolve_k1_h6.cpp`) at `n=12` discovered a 12-state witness (`wd_c2_witness_k1_coev_n12.json`, `|E|=35`) whose dominant strongly connected component collapses cleanly to an **8-state minimal core `H_8`** (`wd_c2_witness_k1_H8_minimal.json`, `|E|=27`).

- **Host graph `H_8` (`n = 8`, `|E(H_8)| = 13`, `|E(\bar H_8)| = 15`):**
  - Adjacency lists of $H_8$: `0:{1,2,5}`, `1:{0,3,4,5,6}`, `2:{0,5,7}`, `3:{1,4,6,7}`, `4:{1,3,7}`, `5:{0,1,2}`, `6:{1,3}`, `7:{2,3,4}`.
  - **Self-dual imperfection anatomy:** $\omega(H_8) = 3$, $\alpha(H_8) = 3$, **$\chi(H_8) = 4 > \omega(H_8)$**, $\chi(\bar H_8) = 3$; `5` triangles in $H_8$ and `5` in $\bar H_8$; **`4` overlapping induced $C_5$'s in $H_8$ AND `4` in $\bar H_8$** (compare Cycle 1's `H_6`: `n=6`, $\omega=2, \chi=3$, `1` induced $C_5$ in each).
- **27 Sound Transitions (`0` conflicts under exact `Stage18LB.lean` axiom):**
  `u=0: (0,4),(0,6),(2,4)` · `u=1: (0,7),(2,7),(3,0),(4,4),(4,6),(5,2),(6,1)` · `u=2: (1,1)` · `u=3: (1,2),(3,0),(3,6),(4,7),(5,1),(6,2)` · `u=4: (1,2),(3,6)` · `u=5: (0,3),(2,4)` · `u=6: (3,5),(4,7),(5,1),(6,2)` · `u=7: (1,0),(2,6)`.
  Structurally, `H_8` is a **variable-length non-clock renewal automaton** driven by two high-fanout hubs (`u=1` with 7 outgoing symbols including a double-emit of `4` to non-adjacent states `{4,6}`, and `u=3` with 6 outgoing symbols) coupled to six asymmetric reset/delay registers (`u=0,2,4,5,6,7`).
- **Exact Spectral & Primitivity Data (`probes/wd_c2_verify_all.py`):**
  - Irreducible degree-8 all-negative-tail characteristic polynomial:
    $$p_{H_8}(\lambda) = \lambda^8 - \lambda^7 - 3\lambda^6 - 8\lambda^5 - 11\lambda^4 - 14\lambda^3 - 12\lambda^2 - 7\lambda - 5 = 0$$
  - Exact Perron root: **`ρ(H_8) = 3.213635611254756`** (`|p(ρ)| = 2.44e-11`).
  - **Primitivity:** `M^5 > 0` strictly (`min entry = 2`, `max entry = 126`).
  - **Explicit 0-edge $C_7^d$ closed-walk independent sets from `q0 = 1` (100% pairwise verified):** `d=2: 3`, `d=3: 11`, `d=4: 35`, `d=5: 114` — each matching `(M^d)[1,1]` identically.
  - **Lean-4-Ready Integer Collatz–Wielandt Certificates (`M w ≥ r · w`, `w > 0`):**
    - Compact (`≤ 10001`): `w = [3735, 10001, 3112, 9104, 2899, 3735, 6205, 3093]`, `Mw = [12003, 32138, 10001, 29258, 9317, 12003, 19941, 9940]` $\implies \min_i (Mw)_i/w_i = \mathbf{32138/10001 = 3.213478652}$ (already beats both `33^{1/3}` and `Grötzsch(k=2)`!).
    - High-precision (`≤ 10^6`): `w = [373495, 1000000, 311174, 910374, 289903, 373495, 620470, 309296]`, `Mw = [1200276, 3213634, 1000000, 2925609, 931644, 1200277, 1993965, 993965]` $\implies \min_i (Mw)_i/w_i = \mathbf{1200276/373495 = 3.213633382}$.

| Catalyst `(H, k)` | States `n` | Block `k` | `|E|` | Exact `ρ` | Per-symbol rate `ρ^{1/k}` | Status |
|---|---:|---:|---:|---:|---:|---|
| Stage 18 `S_41` | 41 | 1 | — | 3.1080 | 3.108000 | Baseline |
| Cycle 1 `C_5` | 5 | 1 | 16 | 3.189488 | 3.189488 | Cycle 1 |
| Cycle 1 `H_6` (Lean-certified) | 6 | 1 | 19 | `(1+√29)/2` | 3.192582 | Cycle 1 |
| Cycle 1 `H_trie(I_33)` (3-clock) | 34 | 1 | 66 | `33^{1/3}` | 3.207534 | Rigid clock |
| Stage 18 `VT_C5` | 5 | 2 | — | 10.2885 | 3.207571 | Beaten at `k=1` |
| Wedge A `Grötzsch` / `Clebsch` | 11 / 16 | 2 | — | 10.3243 | 3.213145 | **Beaten at `k=1` by `H_8`** |
| **Cycle 2 `H_8` (NEW RECORD)** | **8** | **1** | **27** | **3.213635611** | **3.213635611** | **All-time `k=1` record (primitive `M^5>0`)** |
| **Cycle 2 `H_8` lift (`k=2`)** | **8** | **2** | **87** | **10.32745384** | **3.213635611** | **New `k=2` record on 8 states** |
| Cycle 2 `H_6` lift (`k=2, 3`) | 6 | 2 / 3 | 61 / 177 | 10.0430 / 33.0000 | 3.16907 / 3.20753 | `H_6` is `k=1`-adapted |
| Cycle 2 `H_8` lift (`k=3`) | 8 | 3 | 277 | 33.18867344 | 3.213635611 | `0.0019` below Grötzsch `k=3` (`3.21554`) |
| Wedge A `VL-CAT-JOIN` (`k=6`) | — | 6 | — | 1,123 | 3.224012 | `k=6` benchmark |
| `Wave 26` certified LB | — | — | — | — | **3.258840066** | Target |

### 1.2 Theorem D8 — Exact Catalytic State-Splitting & Exact Composition Lemmas (Lean-4 Ready)

1. **False-Twin Out-Split & True-Twin In-Split (Adler–Coppersmith–Hassner lift for $\bar H \boxtimes C_7^k \boxtimes H$):** Let $(H, E)$ be any sound catalytic automaton on $n$ states with Perron root $\rho(M)$. For any state $q \in V(H)$:
   - *False-Twin Out-Split:* Replace $q$ by false twins $q_1, q_2$ ($q_1 \not\sim_{H'} q_2$, $N_{H'}(q_1) = N_{H'}(q_2) = N_H(q)$), partition $E_{\text{out}}(q) = A \sqcup B$ across $q_1, q_2$, and duplicate all incoming transitions to both $q_1$ and $q_2$.
   - *True-Twin In-Split:* Replace $q$ by true twins $q_1, q_2$ ($q_1 \sim_{H'} q_2$, same external neighbors), partition $E_{\text{in}}(q) = A' \sqcup B'$ across $q_1, q_2$, and duplicate all outgoing transitions from both $q_1$ and $q_2$.
   *Proof:* Pairwise axiom verification holds by twin equivalence (for False-Twin, duplicated incoming pairs end at $q_1 \neq q_2$ with $q_1 \not\sim_{H'} q_2$, satisfying output separation automatically; for True-Twin, duplicated outgoing pairs start at $q_1 \neq q_2$ with $q_1 \sim_{H'} q_2$, making inputs non-confusable). Setting $v'(q_1) = \lambda^{-1}(r_A \cdot v), v'(q_2) = \lambda^{-1}(r_B \cdot v)$ (and dual for True-Twin) preserves $\rho(M') = \rho(M)$ identically with strictly positive Perron weights on both split states. Exhaustively checked on all `16/16` splits of `H_8` (`0` conflicts, `|Δρ| < 1e-12`).
2. **Exact Catalytic Composition:** If $E_1$ is sound on $H$ for $C_7^{k_1}$ and $E_2$ is sound on the same $H$ for $C_7^{k_2}$, then $E_1 \circ E_2 := \{(u, (x_1, x_2), w) : \exists v,\, (u, x_1, v) \in E_1 \land (v, x_2, w) \in E_2\}$ is sound on $H$ for $C_7^{k_1+k_2}$, and every triple has a **unique** intermediate state $v$ (if $v_1 \neq v_2$ share $(u, x_1)$, then $v_1 \not\sim_H v_2$, so sharing $(x_2, w)$ forces $w \neq w$, contradiction). Hence $M(E_1 \circ E_2) = M(E_1) M(E_2)$ identically (no collisions) and $\rho(E^{(r)}) = \rho(E)^r$.
3. **Deep Rigidity Audit (`wd_c2_coevolve_ladder.cpp`, `wd_c2_statesplit_coevolve.cpp`, `wd_c2_h8_ils_unfreeze.cpp`):**
   - Partially unjoining `H_trie(I_33)` (`n=34`) stayed locked at `3.207534`.
   - Warm-starting `H_8` with State-Splitting + calibrated Hot-SA + ILS Multi-Kick (`> 12.1M` accepted moves across `k=1, n=8..24`, `> 2.48M` accepted moves across `k=2, n=8..12`, `340k` accepted moves at `k=3, n=8`) verified that `H_8` is an exceptionally deep rigid basin: `k=2` added 1 neutral transition (`|E|: 86 → 87`) without moving `ρ = 10.3274538419`, and `k=3` held `33.1886734400`.
   - **Cross-Wedge Hook for Wedge A:** `H_8` is only 8 states (vs 11 for Grötzsch, 16 for Clebsch) yet already beats both at $k=2$; pairing `H_8` with `VL-CAT-JOIN` / larger $k \ge 4$ slice-dot blocks is a clean zero-overhead drop-in replacement for `C_5` / `Grötzsch` in any future catalytic construction.

---

## 2. Strike 2: Nonlinear $\mathbb{Z}_4^d$ Keller-Box Obstruction & Collective-Shift Rigidity (`d = 5..8`)

### 2.1 Warm-Seeded Collective Fiber & Half-Space Keller Macro-Shifts (`d = 6, 7`)

- **Lean-Certified `Pow6Lower.lean` (`d = 6`, `1,109`, `probes/wd_c2_p2_keller_d678_analysis.py`):**
  - Parsed directly from `Pow6Lower.lean` (`0` conflicts, `rate = 3.21727801`). Its `coord-5` slice counts are `[19, 40, 327, 8, 359, 8, 348]` — structurally 3 perturbed copies of `I_367` on slices `{2, 4, 6}` plus `75` bridge vertices on `{0, 1, 3, 5}`.
  - Static jamming: `free (tcnt=0) = 0`, `tcnt=1 = 620`, `tcnt=2 = 1,299`.
  - **Exhaustive single-fiber collective shifts** (shifting all points with $x_j = c$ by $\pm 1 \pmod 7$ along any $j' \neq j$, dropping conflicts & refilling): all **`420/420`** macro-moves peaked at **`1,109`** (`0` beats).
  - **Exhaustive 3-slice half-space Keller macro-shifts** ($x_j \in \{s, s+1, s+2\}$ shifted by $+1$ along $j' \neq j$): all **`210/210`** macro-moves peaked at **`1,102 < 1,109`**.
- **Certified `d = 7` (`3,686`, `engines/wd_c2_keller_nl_d678.cpp`):** Warm-seeded collective column-shift + nonlinear Keller moves held at **`3,686`** (`8.56s`, `0` beats); cold nonlinear Keller-box + column-shift SA stalled at **`319 < 367`** ($d=5$, `3.1678`) and **`939 < 1,109`** ($d=6$, `3.1293`).

### 2.2 Theorem D9 — $\mathbb{Z}_4^d$ Floor-Embedding Subset-Restriction & Degree-Explosion Obstruction

Under Cycle 1 `Thm D2`, floor-rounding $[0, 7/2)^d$ with 4 boxes per period maps unshifted $\mathbb{Z}_4 \to \{0, 1, 3, 5\} \subset C_7$.
1. **Unshifted Perfect-Graph Collapse:** The induced subgraph of $C_7$ on $\{0, 1, 3, 5\}$ has only one edge (`0~1`), i.e. $K_2 + 2K_1$, which is **perfect** ($\alpha = \vartheta = 3$). Thus unshifted $\mathbb{Z}_4^d$ collapses rigidly to $\alpha = 3^d$ (`27, 81, 243, 729, 6561`) with average conflict degree $(3/2)^d - 1$ (`24.63` at $d=8$).
2. **Nonlinear Shift Degree Explosion:** Introducing any non-factoring nonlinear piecewise or quadratic shift $s_j(x_{-j}) \pmod 7$ (strictly outside linear CRT & bounded dislocations) destroys the $K_2 + 2K_1$ alignment and drives the conflict degree straight to the random-subset value $\mathbb{E}[\deg] = (4^d-1)(3^d-1)/(7^d-1) \sim (12/7)^d$:

| `d` | `4^d` | Fraction `4^d/7^d` | Required density `α_d/4^d` | `E[deg]` rand `Z_4^d` | Best NL-Keller `Z_4^d` | Certified `α(C_7^d)` |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 64 | 18.66% | 51.56% | 4.79 | 27 (`3.000`) | 33 (`3.208`) |
| 4 | 256 | 10.66% | 42.19% | 8.50 | 81 (`3.000`) | 108 (`3.224`) |
| 5 | 1,024 | 6.09% | 35.84% | 14.73 | 243 / 319* | 367 (`3.258`) |
| 6 | 4,096 | 3.48% | 27.08% | 25.34 | 729 / 939* | 1,109 (`3.217`) |
| 8 | 65,536 | **1.14%** | **18.50%** | **74.57** | **6,561** (`nl_pw: 5,539–5,886`, `quad: 3,760–3,813`) | 12,127 (`3.239`) |

*\*`319` (`d=5`) and `939` (`d=6`) are from free-shift C++ cold NL-Keller SA (`wd_c2_keller_nl_d678.cpp`); at `d=8`, `nl_piecewise` hit `avg_deg = 58.3–62.7` and `quad_stair` hit `avg_deg = 74.0–74.4` (matching theory `74.57` within 0.5%).*

**Verdict:** Because $\mathbb{Z}_4^d$ covers only $(4/7)^d$ (`1.14%` at $d=8$) of $C_7^d$, beating $\alpha(C_7^d)$ requires picking `18.5%` of all `65,536` points (~14× above random Caro–Wei density `1/75.6 = 1.32%`), which forces the shifts to coordinate-pair back into small $L_{10}^{d/2}$ blocks (`1,000` at $d=6$, `10,000` at $d=8$). **$\mathbb{Z}_4^d$ Keller-box shifts are structurally closed and retired.**

---

## 3. Strike 3: Hidden Isomorphism VII Domination Saturation & Wedge B Fusion

Fusing directly with Wedge B's Cycle 2 (`#366`, `Thm B5`, `κ_2 ≥ 3.154432`, `r(1,3..5) = α_b^{1/b}`), we resolved the two remaining open questions from `audit_c1.md` §5:

### 3.1 Theorem D10A — Universal Min-Face Domination Saturation (3-Line Exact Proof, Lean-4 Ready)

**Theorem:** *For every $a \ge 1$ and every distribution $p \in \mathcal{P}_+(C_7^a)$ (i.e. $p \in \Delta(C_7^a)$ with $p^T w_{u_1}^{\otimes a} p = \vartheta(C_7)^{-a}$), the support $\mathrm{supp}(p)$ is a **100% dominating set** of $C_7^a$: $N[\mathrm{supp}(p)] = V(C_7^a)$ (zero uncovered vertices).*

*Proof:* Since $w_{u_1}^{\otimes a} \succeq 0$ and $w_{u_1}^{\otimes a} \mathbf{1} = (7/\vartheta)^a \mathbf{1}$, attainment of the minimum $\vartheta^{-a}$ forces $p - u \in \ker(w_{u_1}^{\otimes a})$, hence $(w_{u_1}^{\otimes a} p)(x) = (w_{u_1}^{\otimes a} u)(x) = \vartheta^{-a} > 0$ for **every** $x \in C_7^a$. Since $(w_{u_1}^{\otimes a})(x, y) > 0 \iff y \in N[x]$, every vertex $x$ must have $N[x] \cap \mathrm{supp}(p) \neq \emptyset$. $\blacksquare$

**Corollary (Shadow Disjointness for Clique Splits):** For **any** 2-way clique split $S_0 \sqcup S_1 = \mathrm{supp}(p)$ onto $\{0, 1\} \subset C_7$, the uncovered shadows $U_6 = V(C_7^a) \setminus N[S_0]$ (slice 6) and $U_2 = V(C_7^a) \setminus N[S_1]$ (slice 2) satisfy $U_2 \cap U_6 = \emptyset$, hence $|U_2| + |U_6| \le 7^a$.

**Exact Verification on Stage 18 Sparse Dual Codes (`probes/wd_c2_p1b_iso7_seeded_chord.py`):**
- `P3 = (1,2,3)^⊥` (`49/343`, `85.71%` zeros, `err = 6.94e-18`): **`|N[supp]| = 343/343` (`0` uncovered)**; best clique split (`L_inf <= 1`) gives `κ_s4 = 2.712 < 3`, `κ_is = 2.616 < 3`.
- `P4 = (1,2,3,1)^⊥` (`343/2,401`, `85.71%` zeros, `err = 3.47e-18`): **`|N[supp]| = 2,401/2,401` (`0` uncovered)**; best split gives `κ_s4 = 2.677 < 3`, `κ_is = 2.568 < 3`.
- `P6 = P3 × P3` (`2,401/117,649`, `97.96%` zeros, `err = 8.67e-19`) and **Non-product `P6`** (`g1=[6,4,2,2,0,4], g2=[3,6,2,1,2,2]`, `97.96%` zeros): **BOTH satisfy `|N[supp]| = 117,649/117,649` (`0` uncovered)**; all tested coordinate/ball splits satisfy `κ_s4 ≤ 2.964 < 3`.

### 3.2 Active-Band Cancellation Necessity & `I_33` Clique-Split Impossibility (Explaining Wedge B's Slack-Decay Law)

1. **Active-Band Cancellation Necessity (`wd_c2_p1_iso7_kappa_chord.py`):** Any vector $p$ whose $C_7$-slices lie in $\mathrm{cone}(\mathcal{P}_+(C_7^a))$ has zero Fourier energy on the active band ($\eta \notin \{0, \pm 3\}$), forcing $\kappa_a \le \alpha(C_7) = 3$ (`50/50` random mixtures `≤ 2.9149`). Catalysis $> 3$ requires splitting $p \in \mathcal{P}_+(C_7^a)$ across a clique to feed $w_1$'s unique negative eigenvalue $\lambda_{\pm 3}(w_1) = 1 - 2\cos(\pi/7) = -0.801938$ (verified on `7+ϑ`: DC `+0.126851`, active `η≠±3: +0.004646`, active `η=±3: -0.034575`, sum `= 1/(7+ϑ)`).
2. **1-Clique-Split Ceilings:** Any 1-clique-split + pure-IS construction obeys $\kappa_a \le 1 + 3\alpha(C_7^a)/\vartheta^a$ (and with Slice-4 Lovász fill, $\kappa_a \le 2 + 2\alpha(C_7^a)/\vartheta^a$), decaying exponentially to `1` (resp. `2`) if $\Theta(C_7) < \vartheta(C_7)$.
3. **1-Vertex Clique-Split Impossibility at Maximum IS & `(a=1, b=3)` Audit:** Dropping 1 vertex $w$ from any maximum IS $I^*$ of $C_7^b$ and replacing it by a clique $\{x, y\}$ split across `v_hole2` (exact 2-zero min-face `[0, 0.301417, 0, 0.241717, 0.107574, 0.107574, 0.241717]`, `err = 0`) can NEVER unlock a new independent point $z$ avoiding $I^* \setminus \{w\}$ and $y$ — otherwise $(I^* \setminus \{w\}) \cup \{y, z\}$ would be an IS of size $|I^*| + 1 > \alpha(C_7^b)$. At $(a=1, b=3)$ (`I_33`, `2,401` vars), both `u ⊗ I_33` and `v_hole2 ⊗ I_33` are exact KKT stationary (`0` strict violations, `min_void_deg = 1`), and `18/18` seeded 2–5-vertex split-pocket + L-BFGS-B runs all converged to `1/μ_{1,3} ≤ 109.48301784 = ϑ·33` (`+0.00e+00` gain).

**Fusion Verdict with Wedge B (`#366`) & Wedge C (`#365`):** We independently confirm and structurally prove Wedge B's Slack-Decay Law (`#366`) and **endorse Proposed Wall 32B** (`Door C1''` retirement) alongside Wedge C's **Wall 32** (`C2'` sign-pattern retirement).

---

## 4. Stage 20 Paradigm-Reset Diagnosis (From Wedge D's Vantage)

With `Door C1''` (Wedge B + Wedge D Thm D10), sign-pattern `C2'` (Wedge C), and $\mathbb{Z}_4^d$ Keller-box shifts (Wedge D Thm D9) all structurally closed, and small-state non-clock $k=1..2$ automata hitting a rigid basin at **`H_8 = 3.2136356`** (even across `15M` unfrozen ILS moves), Stage 19 leaves a razor-sharp map for a Stage 20 Paradigm Reset:
- **On the LB / Converse Side:** Small-state ($n \le 24$) renewal automata (`H_8`) cleanly beat all named graphs at $k=1, 2$, yet remain `0.045` below `Wave 26` (`3.258840`) — whereas `Wave 26` comes from `d = 5` (`367`, `3.25787`) boosted by a `d = 20` non-product crystal (`18,184,849,857^{1/20}`). To ever break `Wave 26` via catalysis, the catalyst MUST either (i) operate directly at **$k = 5$ (`C_7^5`, coupling perturbed copies of `I_367` / `baseR5` through `H_8` or `C_5`!)** — since `I_367` already carries `99.97%` of `Wave 26` in a single block! — or (ii) move from finite-state graph catalysis to **asymptotic non-periodic/algebraic constructions** explicitly outside `NonPerronBarrier.lean` (`d → ∞` growing-degree algebraic packings beyond Korobov/Keller).
- **On the UB Side:** Agree with Wedge B (`#366`) & Wedge C (`#365`): any post-Wall-32 UB must escape **both** $\otimes$-closed cones (Wall 15) and flat/near-flat sign-pattern lifts (Wall 32) by introducing a **transverse second-order (curvature/Hessian) or algebraic-complexity obstruction** outside the degenerate Lovász min-face.
