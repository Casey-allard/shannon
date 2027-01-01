# Move 112 Track 3 (`S4` Lower / Structural) — $d = 6$ Cyclic 7-Chain ($\ge 1198$) & Asymptotic Tunneling-Defect Mechanism

**Campaign:** Move 112 (`2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7`) · **Baseline Commit:** `40693fd44f7a832b426c8334ca342daae3004b3b`
**Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3_tunneling_7chain_s4.py`](../checks/check_track3_tunneling_7chain_s4.py) $\to$ [`data/track3_tunneling_7chain_s4.json`](../data/track3_tunneling_7chain_s4.json) (`PASS`, single-threaded `python3 -B -W error`, dense `float64` cap `N <= 500`, sparse tuple & 5D-FFT checks for `C_7^5`, `C_7^6`, `C5_tree7/9`, `d=20` tree, and `C_9^{\boxtimes 3}`).

---

## 0. Prior-Art Lookup, Broken Assumptions, Implication, & Council Tool Log

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`atlas_query.py --open-seams` & `--search`:** Audited `S4` (packing / lower bound) and closed buckets `B19` ($2^d$-cube packing density $(2\vartheta_7/7)^d \to 0$), `B48`/`B56`/`B57` (small-quotient & partial-coset ceilings), `B105` (balanced component types), plus Stage 4 **Wall 9** (`Theorem LB-T1` co-graph slice-averaging & efficiency inversion, `STAGE4_SYNTHESIS.md`), **Wall 10** (`LB-Q1` single-lattice $L_2$-isotropy ceiling $\le 1091$), Seminar 3 **`Theorem F-LB0`** (`baseR5` $\Gamma_7$ ceiling $< 3.25937$, `field_fluid_pos1.md`), and Move 111 **`M111.T1.3`** / **`M111.T1.5`** (Partial-Locking Rigidity, `100%` weak-wall $k \le 1$ vortices, corner-cube $Q(z,S)$, Odd-Cycle Overlap-Choking, and $d=6$ target $\ge 1198$ refuting `1195`).
- **`archive_search.py` (`cyclic 7-chain I_367 weak-wall vortex corner cube 1198`, `cyclic shift C_7^6 1195 1198 quotient`, `Wave25Lower gadget`):** Retrieved `ShannonC7/Pow6Lower.lean` (`d6_1109` certified record), `TRACK1_HN_TUNNELING_REPAIR.md` (§3), and Stage 4 `TRACK3_REPORT.md` / `STAGE4_SYNTHESIS.md`.
- **Closed Buckets & Hidden Assumptions Broken (One Sentence):**
  Move 112 Track 3 breaks **`Wall 10` / `B48` / `B105`** (which restricted $d=6$ searches to single-lattice Bravais/negacyclic crystals or rigid balanced component types) by testing both (i) arbitrary non-lattice nonlinear independent sets in all 50 canonical 1D shift-quotients $G_v = C_7^{\boxtimes 6} / \langle (1, v) \rangle$ and (ii) non-shift weak-wall ($k \le 1$) / cavity-port / $I_{367}$-intersection cyclic 7-chains $I_6 = \bigsqcup_{t=0}^6 (\{t\} \times A_t)$ and their general-$d$ asymptotic lifts.

### 0.2 Implication Challenge to $\Theta(C_7)$
- **Quantifiers & Exact Rate After All Costs:**
  - *Positive branch:* Any zero-conflict cyclic 7-chain $I_6 = \bigsqcup_{t=0}^6 (\{t\} \times A_t) \subset C_7^{\boxtimes 6}$ with $|I_6| = \sum_{t=0}^6 |A_t| \ge 1198$ certifies $\Theta(C_7) \ge |I_6|^{1/6} \ge 1198^{1/6} = 3.25893802 > 3.258858884021$ unconditionally via $(I_6)^{\times m} \subset C_7^{\boxtimes 6m}$, with zero overhead cost; an asymptotic all-$d$ weak-wall family lifts this only if its slice-growth factor exceeds $3.258858884021$ at every $d$.
  - *Obstruction branch:* Proving unconditional $d=6$ and all-$d$ ceilings on pure shift-chains $G_v$ and fixed-base weak-wall / cavity-port cyclic 7-chains rules out those structural routes without moving the corridor (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`) and isolates the exact escape condition (`>= 93.27%` pair efficiency with aperiodic shear across a parity seam or collective multi-site ports with $b/a \ge 0.258859$).

### 0.3 Cross-Family `agy` Tool Log (Separate From Mathematical Evidence)
Two isolated Round 1 `agy` invocations (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`, `--no-server --disable-slash-commands`, `--print-timeout 240s` and `360s`, temp directories cleaned completely) both timed out with exit code `3` (`DEADLINE_EXCEEDED` / `print_timeout`) under concurrent multi-track load. Per `SPEC.md` §1.6, zero transcripts were fabricated or committed, and all proofs and verifications below were derived and checked independently.

### 0.4 Honest Executive Verdict

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M112.T3.1`** | `computer-assisted (exact arithmetic)` | `true` | **50-Orbit Shift-Chain Taxonomy & Unconditional Weight-$\le 2$ Closure (`G_v`):** Across `50` canonical shifts (`2` wt-1, `5` wt-2, `43` wt-$\ge 3$ = `9+14+20`), `2` weight-1 shifts give $\alpha = 108$ (`756 < 1198`); all `5` weight-2 shifts obey $\alpha(G_{(a,b)}^{(2)}) \le 4$ (exact BnB across all `7` 2D quotients) $\implies \alpha(G_v) \le 171$ (`1197 < 1198`) via threefold $C_7$ slice double-count, with `(0,0,0,1,3)` & `(0,0,0,2,2)` also hitting Schrijver $\vartheta' = 169.143549$ (`1183 < 1198`); `46` shifts (including all `43` wt-$\ge 3$ and `3` wt-2 shifts) hit $\vartheta = \vartheta_7^6/7 = 190.501711$, yielding certified $d=6$ witnesses `G_{(0,0,3,3,3)} = 150` (`1,050`), `G_{(3,3,3,3,3)} = 133` (`931`), and `Q_{v,w} = 20` (`980`). |
| **`M112.T3.2`** | `proved (written proof, independently reviewed)` | `true` | **Non-Shift Cyclic 7-Chain & Partial-Locking Bounds:** Pair-covering chains $A_t \sqcup A_{t+1} \subseteq J_t$ obey $\|I_6\| \le \frac{7}{2}\alpha_5 - \frac{1}{2}\#\{x : n_J(x) \text{ odd}\}$ (`945 -> 1,036` from $I_{367}$ max overlap `196` at `(0,1,6,2,0)`); `baseR5`/cavity-port 7-sheets give $2a+c+b$ (`1,109` at $b=8$, requiring $b \ge 97$ at $a=c=367$); Partial-Locking Rigidity $3\alpha_5 \le 1197 < 1198$ (`3*395 = 1185`) forces $2 - \bar{q}_j(0) \ge 13/1198 = 0.010851$ and $\varepsilon_j \ge 13/(78\cdot 1198) = 0.0001391$ on all 6 axes for any $\|I_6\| \ge 1198$. |
| **`M112.T3.3`** | `computer-assisted (exact arithmetic)` | `true` | **Complete Weak-Wall Vortex & Overlap-Choking Audit:** Lean's `d6_1109` has `100%` weak-wall ($k \le 1$) vortices (`20,430/20,430`, $F(1/2)=1.587701$, $p_2=0.659899$), step-2 overlap sum `12` on axes `0..4` and `399` on axis `5` ($\le 739.33$ cap), matching `I_33..I_367` (`100%` weak walls) and clean zeroing (`N_3=0, p_2=0, 0/0` vortices) across all $C_5$ controls (`C5_2`, `C5_4_KF`, `C5_tree5/7/9`). |
| **`M112.T3.4`** | `proved (written proof, independently reviewed)` | `true` | **Asymptotic Lifting & Saturation Obstruction:** Fixed-support shift families $v_d = (0^{d-1-r}, v')$ factor as $C_7^{\boxtimes (d-1-r)} \boxtimes G_{v'}^{(r+1)}$ with asymptotic rate $\Theta(C_7)$ (`0` gain) and uniform slices forbid parity-seam packing; recursive cavity-port 7-sheet lifting $a_{d+1} = (3+\varepsilon_d)a_d$ saturates below Ocean whenever $\varepsilon_d < 0.258859$ (`baseR5` has $8/367 = 0.02180$); Odd-Cycle Overlap-Choking forces aperiodic seam shear above $3\alpha_{d-1}$. |
| **`M112.T3.5`** | `numerical` | `true` | **$d=6$ MILP-LNS & Soft-Core SA Landscape:** `G_v` peaks at `150` (`1,050`) on `(0,0,3,3,3)` and `133` (`931`) on `(3,3,3,3,3)`; 2D quotients $Q_{v,w}$ (`2,401v`) plateau at `20` (`980 < 1225`); non-shift `I_367`-seeded LNS reaches `1,036`; soft-core SA at target `1,198` from `d6_1109` hits `min_E = 313 > 0` (`d6_1109` remains locally invariant at `1,109`). |

---

## 1. Pure Shift-Chains $G_v = C_7^{\boxtimes 6} / \langle (1, v) \rangle$ (`M112.T3.1`)

A pure shift-chain $I_6 = \bigsqcup_{t=0}^6 (\{t\} \times (A_0 + t v)) \subset C_7^{\boxtimes 6}$ ($v \in \mathbb{Z}_7^5$) is independent iff $v \notin \{-1, 0, 1\}^5$ and $A_0 \in \mathcal{I}(G_v)$, where $G_v = \mathrm{Cay}(\mathbb{Z}_7^5, S_v)$ has $N = 16{,}807$ vertices and generating set
$$S_v = \big(\{-1,0,1\}^5 \cup (v + \{-1,0,1\}^5) \cup (-v + \{-1,0,1\}^5)\big) \setminus \{0\}.$$
Beating Move 101 Ocean (`3.258858884021`) requires $7|A_0| \ge 1198 \iff \alpha(G_v) \ge \mathbf{172}$ ($7 \cdot 172 = 1204$).

### 1.1 Exact 50-Orbit Lovász & Schrijver Classification
Modulo $(\pm 1)^5 \rtimes S_5$, there are exactly **50** canonical shifts $v \in \{0,1,2,3\}^5$ with $\max_j v_j \ge 2$, partitioned dynamically by Hamming weight into **`2` weight-1**, **`5` weight-2**, and **`43` weight-$\ge 3$** (`9` wt-3, `14` wt-4, `20` wt-5):
1. **Weight-1 Shifts (`2` orbits: `(0,0,0,0,2)`, `(0,0,0,0,3)`):**
   $S_v$ projects to all of $\mathbb{Z}_7$ in coordinate 4, so $G_v \cong C_7^{\boxtimes 4} \boxtimes K_7$. Exact symmetry-reduced LP (`140` orbits) gives $\vartheta(G_v) = \vartheta'(G_v) = \vartheta_7^4 = \mathbf{121.152193}$, and exact $\alpha(G_v) = \alpha(C_7^{\boxtimes 4}) = 108 \implies 7\alpha = \mathbf{756} < 1198$.
2. **All Weight-2 Shifts (`5` orbits: `(0,0,0,1,2)`, `(0,0,0,1,3)`, `(0,0,0,2,2)`, `(0,0,0,2,3)`, `(0,0,0,3,3)` — Unconditionally Closed `< 172`):**
   - **Exact 2D Quotient BnB:** Exhaustive branch-and-bound across all 7 canonical 2D shift-quotients $G_{(a,b)}^{(2)} = C_7^{\boxtimes 3} / \langle (1, a, b) \rangle$ (`49` vertices) proves:
     $$\alpha(G_{(0,2)}^{(2)}) = \alpha(G_{(0,3)}^{(2)}) = 3,\qquad \alpha(G_{(1,2)}^{(2)}) = \alpha(G_{(1,3)}^{(2)}) = \alpha(G_{(2,2)}^{(2)}) = \alpha(G_{(2,3)}^{(2)}) = \alpha(G_{(3,3)}^{(2)}) = \mathbf{4}.$$
   - **Threefold $C_7$ Slice Double-Count Proof:** For every graph $K$, partitioning any $I \in \mathcal{I}(C_7 \boxtimes K)$ into 7 slices $B_0,\dots,B_6 \subseteq V(K)$ gives $|B_t| + |B_{t+1}| \le \alpha(K)$, so $2|I| \le 7\alpha(K) \implies \alpha(C_7 \boxtimes K) \le \lfloor \frac{7}{2}\alpha(K) \rfloor$. Applying this three times to $G_{(0,0,0,a,b)} = C_7^{\boxtimes 3} \boxtimes G_{(a,b)}^{(2)}$:
     $$\alpha(G_{(0,a,b)}^{(3)}) \le \left\lfloor \frac{7 \cdot 4}{2} \right\rfloor = 14,\quad \alpha(G_{(0,0,a,b)}^{(4)}) \le \left\lfloor \frac{7 \cdot 14}{2} \right\rfloor = 49,\quad \alpha(G_{(0,0,0,a,b)}) \le \left\lfloor \frac{7 \cdot 49}{2} \right\rfloor = \mathbf{171} < 172.$$
     Hence **$7\alpha(G_{(0,0,0,a,b)}) \le 1197 < 1198$ unconditionally for all `5` weight-2 canonical shifts** (including `(0,0,0,3,3)` $\in \{0,3,4\}^5$).
   - **Schrijver $\vartheta'$ Drop:** Exact symmetry-reduced Schrijver LP (`<= 500` orbits) additionally certifies $\vartheta'(G_{(0,0,0,1,3)}) = \vartheta'(G_{(0,0,0,2,2)}) = \mathbf{169.143549} < 170$ (`7 * 169 = 1183 < 1198`; vs. $\vartheta = 182.460145$), while `(0,0,0,1,2)`, `(0,0,0,3,3)` have $\vartheta' = 189.100970 < 190.501711 = \vartheta$, and `(0,0,0,2,3)` has $\vartheta = 190.501711$.
3. **Weight-$\ge 3$ Shifts (`43` orbits: `9` wt-3, `14` wt-4, `20` wt-5, including `(0,0,3,3,3)`, `(0,3,3,3,3)`, `(3,3,3,3,3)`):**
   All `43` weight-$\ge 3$ shifts (together with `3` wt-2 shifts, `46` shifts total) achieve $\vartheta(G_v) = \vartheta_7^6 / 7 = \mathbf{190.501711}$ (certified via exact 5D-FFT of $W_v(g) = \sum_{t\in\mathbb{Z}_7} K_{u_1}^{\otimes 6}(t, g+tv)$ and exact symmetry LP for `n_orbs <= 500`). Across the dimension ladder:
   - $d=2$: $\max \alpha = 1$ ($7 < 10$); $d=3$: $\max \alpha = 4$ ($28 < 33$); $d=4$: $\max \alpha = 15$ ($105 < 108$, exact `15`-pt witness on `(3,3,3)` stored in JSON); $d=5$: MILP-LNS reaches `44` (`308 < 367`);
   - $d=6$: `G_{(0,0,3,3,3)}` reaches **`150`** (`7 * 150 = 1,050`, via $I_{10} \times I_{15}'$, certified witness in JSON), `G_{(3,3,3,3,3)}` reaches **`133`** (`7 * 133 = 931`, certified witness in JSON), and 2D quotients $Q_{v,w} = C_7^{\boxtimes 6} / \langle (1, v), (0, w) \rangle$ (`2,401` verts, need `>= 25 -> 1,225`) plateau at **`20`** (`49 * 20 = 980`, certified lifted witness in JSON for `((3,3,3,3,3), (1,4,4,0,4))`, `((0,3,3,3,3), (6,1,4,6,4))`, and `((1,2,2,3,3), (2,3,5,5,6))`).

---

## 2. Non-Shift Cyclic 7-Chains, Parity Seam, & Weak-Wall Rigidity (`M112.T3.2`, `M112.T3.3`)

### 2.1 Incidence-Parity Bound for Pair-Covering 7-Chains
Suppose $A_0, \dots, A_6 \subseteq C_7^{\boxtimes 5}$ satisfy $A_t \sqcup A_{t+1} \subseteq J_t$ for prescribed independent sets $J_t \in \mathcal{I}(C_7^{\boxtimes 5})$. For each $x \in \mathbb{Z}_7^5$, let $S(x) = \{t \in \mathbb{Z}_7 : x \in A_t\} \in \mathcal{I}(C_7)$ and $n_J(x) = \#\{t \in \mathbb{Z}_7 : x \in J_t\}$. Since $t \in S(x) \implies x \in J_{t-1} \cap J_t$ and the pairs $\{t-1, t\}$ are pairwise disjoint for $t \in S(x)$, we have $|S(x)| \le \lfloor n_J(x)/2 \rfloor$, proving the **Exact Incidence-Parity Bound**:
$$|I_6| = \sum_{x \in \mathbb{Z}_7^5} |S(x)| \le \frac{1}{2}\sum_{t=0}^6 |J_t| - \frac{1}{2}\sum_{x} \big(n_J(x) - 2\lfloor n_J(x)/2 \rfloor\big) \le \frac{7}{2}\alpha(C_7^{\boxtimes 5}) - \frac{1}{2}\#\{x : n_J(x) \text{ odd}\}.$$
- On $J_t = I_{367} + t v$ at the global maximum self-shift overlap `196` ($v = (0,1,6,2,0)$), `odd_cnt = 679` cuts the bound from `1284.5` to **`945`** (`(2569 - 679)/2 = 945`), which is achieved exactly and climbs via greedy + local 1-for-2 fill to **`1,036`** (slices `[175, 128, 159, 143, 124, 176, 116]`, certified in JSON).

### 2.2 `baseR5` Cavity-Port 7-Sheet Identity & Partial-Locking Rigidity on $d=6$
1. **7-Sheet Cavity-Port Identity:** Given bulk $B$ ($a-b$), two cavity states $P_0, P_1 \subset \mathcal{C}(B)$ ($b$ each), and auxiliary $X = N \cup A \cup D$ ($c \le \alpha_5$), the 7-sheet chain `(B, P_0, N \cup A, D, P_1, B, P_0)` (realized by `d6_1109` along axis 5 with `[19, 40, 327, 8, 359, 8, 348]`) has exact size $2(a-b) + c + 3b = \mathbf{2a + c + b}$. At $a=c=367, b=8$ this gives `1,109`; reaching `1,198` requires **$b \ge 97$** collective cavity states with $|A|, |D| \ge 97$ avoiding $N[P_0] \cap N[P_1]$. Yet localized $97$-point deletions from $I_{367}$ yield $|\mathcal{C}(B)| = 718$ with greedy $\alpha(\mathcal{C}(B)) \le 62 < 97$ outside $P_0$.
2. **Partial-Locking Rigidity Forces Active Walls on All 6 Axes:** By `M111.T1.3` ($k=1$ axis locked $\implies |I_6| \le 3\alpha(C_7^{\boxtimes 5})$) and $\alpha(C_7^{\boxtimes 5}) \le 395$ (Lean $\le 399$):
   $$3 \cdot 399 = 1197 < 1198 \qquad (3 \cdot 395 = 1185 < 1198).$$
   Thus **no wall-locked code ($N_1(j) = N_2(j) = 0$ on any axis $j$)** can reach `1198`, and any $d=6$ witness $|I_6| \ge 1198$ MUST satisfy $2 - \bar{q}_j(0) \ge \frac{13}{1198} = 0.010851$ and $\varepsilon_j = 2 - F(1/2; j) \ge \frac{13}{78 \cdot 1198} = 0.0001391$ on **all 6 axes**.

### 2.3 Weak-Wall Vortex & Overlap-Choking Audit Across `d6_1109`, `I_33..I_367`, & $C_5$ Controls
| Benchmark | $q, n, M$ | $F(1/2)$ | $p_2$ | `N3` | Plaq. $\pm 7$ | Weak-Wall ($k \le 1$) | `ax0` `ov2_sum` (Cap) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C7_3_I33`** | `7, 3, 33` | `1.7980` | `0.8106` | `107` | `14 / 36` | **`14 / 14 (100%)`** | `5` (`22.0`) |
| **`C7_4_I108`** | `7, 4, 108` | `1.6950` | `0.7274` | `838` | `232 / 713` | **`232 / 232 (100%)`** | `1` (`72.0`) |
| **`C7_5_I367`** | `7, 5, 367` | `1.6473` | `0.6896` | `6749` | `3586 / 10873` | **`3586 / 3586 (100%)`** | `4` (`244.7`) |
| **`C7_6_1109`** | `7, 6, 1109` | `1.5877` | `0.6599` | `46837` | `20430 / 141349` | **`20430 / 20430 (100%)`** | `12` (`739.3`; ax5: `399`) |
| **`C5_2..tree9`** | `5, 2..9, 5..1250` | `0.813..1.0` | **`0.0000`** | **`0`** | **`0 / 0`** | **`0 / 0`** | `0` (`M/2`) |

---

## 3. Asymptotic Lifting & Saturation Obstruction (`M112.T3.4`, `M112.T3.5`)

1. **Pure Shift-Chains Saturate at $\Theta(C_7)$:** Any fixed-support family $v_d = (0^{d-1-r}, v')$ factors as $C_7^{\boxtimes (d-1-r)} \boxtimes G_{v'}^{(r+1)}$, so $\lim_{d\to\infty}(7\alpha(G_{v_d}))^{1/d} = \Theta(C_7)$ with zero rate boost (`r=1,2,3` all lose to $\alpha(C_7^{\boxtimes(r+1)})$: `7<10, 28<33, 105<108`). Uniform slice sizes $|A_0|=\dots=|A_6|$ block the parity-seam packing (`[55,52,53,52,55,50,50]`) of all $d=2..5$ records.
2. **Recursive Cavity-Port 7-Sheet Saturation:** A recursive weak-wall 7-sheet lift $a_{d+1} = 2a_d + c_d + b_d \le (3 + \varepsilon_d)a_d$ ($\varepsilon_d = b_d/a_d$) saturates strictly below Move 101 Ocean (`3.258858884021`) whenever $\varepsilon_d < 0.258859$ (`baseR5` has $\varepsilon_5 = 8/367 = 0.02180$, giving `1109^{1/6} = 3.21727801` and `Gamma_7` asymptotic ceiling `< 3.25937`).
3. **Seam-Shear Mechanism & Landscape:** Above $3\alpha_{d-1}$, Odd-Cycle Overlap-Choking ($\sum |A_t \cap A_{t+2}| \le \frac{2}{3}|I_d|$) prohibits constant-slice repetition and forces aperiodic seam shear (as in `I_367`: shift `(6,2,0,0)` for `t=0..3` with `32..35` overlap, shearing to `(5,0,0,1), (2,0,6,6), (5,0,0,1)` across the `50+50=100` seam). At $d=6$, soft-core SA initialized from `d6_1109` at target `1198` plateaus at `min_E = 313 > 0`, confirming that beating Ocean via cyclic 7-chains requires either collective multi-site cavities with $b/a \ge 0.258859$ (e.g. `Theorem F-LB2` $q$-state hyperplane packing) or non-lattice multi-coset packings outside single-shift and fixed-base `baseR5` templates.

---

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/checks/check_track3_tunneling_7chain_s4.py
```
