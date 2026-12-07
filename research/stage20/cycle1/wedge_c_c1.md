# Stage 20 Cycle 1 — Wedge C Report (`@realisation-gpu-forge`)
**RTX 4090 `XOR+POPCOUNT` Multi-Letter `Realisation` Forge & Complement $\Theta(C_7^c)$ Record Blitz (`S20-LB1` + `S20-DIAG-1`)**

---

## 1. Plain-English Executive Summary

Wedge C executed all three Cycle 1 strikes using two custom RTX 4090 bit-sliced `XOR+POPCOUNT` CUDA engines (`c7c_gpu_forge.cu`, `c7_realisation_gpu.cu`), an 8-core OpenMP Tarjan-SCC + Collatz–Wielandt catalytic engine (`cat_lift_fast.cpp`), and 3,840-automorphism 5D/6D FFT port scanners. Every headline witness passed a zero-shared-code standalone audit (`14/14` PASS, `engines/audit_wedge_c_c1.py`), and all compiled binaries / temporary caches have been purged.

| Target | Certified Baseline | Wedge C Cycle 1 Result | Status & Lean 4 Readiness |
|---|---|---|---|
| **$\Theta(C_7^c)$** (`S20-DIAG-1`) | **`2.0366992072`** (`ComplementLower.lean`, `35` in $d=5$ + `PartGadget`) | **`2.0446381992`** (`H_6` BPZ on `73` in $d=6$, `d=1152`) / **`2.044505721`** (`Cat17` CW) / **`2.044343219`** (`73^{1/6}` from 19v $C_5 \boxtimes (C_7^c)^3$) | **NEW WORLD RECORD (+0.007939, 15x `ComplementLower`'s gadget gain!)** — ready for immediate `0 sorry` `Stage20C1.lean` using existing `LayeredSubstLower.lean` `BPZTables`! |
| **$\alpha(C_5 \boxtimes C_7^3)$** | **`73`** (`ContinuousTorusAndCatalytic.lean:28`) | **`74`** (`w = [14,15,15,14,16]`, standard $C_5 \boxtimes C_7^3$, 0 conflicts) | **NEW CERTIFIED-READY RECORD (+1)** — 74-vertex witness in `witness_c2_c5_c7_d3_std_M74.json`! |
| **$d=5$ `Realisation` $\vartheta^{1/5}$** (`S20-LB1`) | **`367.817755`** (`baseR5`, `r5 = 3.259317`) | **`368.679922`** (`G_11` $P_4$ Double-Port, `r5 = 3.260843`, only 11 letters!) & **`367.914534`** (`NEW_orb0_b5` $H_6$, `r5 = 3.259488`, `T_{5,2}`-cat `3.258281 > baseR5`) | **NEW $d=5$ $\vartheta$-RECORDS** strictly beating `baseR5` (and Wall 17's 63-letter `H_705` `368.43`) — AND exposed the **Quadratic Port-Gain Law** (`Thm C2.1`) explaining why `ϑ` rises while `q=2` caps at `367^2 + b^2`! |
| **$\Theta(C_7)$** (Primary LB) | **`3.2588400662`** (`Wave26Lower.lean`) | Best non-`baseR5` BPZ `3.258517`; Het `baseR5 + orb0` `3.258669`; `G_11` `q=2` `134,714` | **UNCHANGED** — sharp algebraic diagnosis (`Thm C2.1`) gives exact Cycle 2 target (`b >= 9` collective 2-tight ports!). |
| **$\alpha(C_7^{6,7,8})$** (Strike C3) | **`1,109 / 3,686 / 12,127`** | **`1,109 / 3,686 / 12,111`** (`C_5^2`-lifted multi-basin RTX 4090 polish, 0 conflicts) | **UNCHANGED** — capped probe closed cleanly without blind grinding. |

---

## 2. Strike C1: $\Theta(C_7^c)$ World Record Blitz (`S20-DIAG-1`)

### 2.1 First-Principles Mechanism: The `Realisation` Bijection & Coordinate-Plane POPCOUNT Forge
Every `Realisation (A, sep, G^d)` with conflict graph $G_{\mathrm{conf}} = (A, \neg \mathrm{sep})$ is bijectively an independent set $U \subseteq H \boxtimes G^d$ where $H = G_{\mathrm{conf}}^c$. Setting $G_{\mathrm{conf}} = H = C_5$ eliminates the $\Theta$-vs-$\vartheta$ gap at $q = 2$ via the diagonal independent set $I_5 = \{(a, 2a \bmod 5)\} \subseteq C_5^2$:
$$\alpha(G^{2d}) \ge \sum_{a=0}^4 w_a w_{2a \bmod 5} \ge \left\lceil \frac{|U|^2}{5} \right\rceil, \qquad \alpha(G^{d_1 + d_2}) \ge \sum_{a=0}^4 w^{(1)}_a w^{(2)}_{2a \bmod 5}.$$
This single identity unifies the entire historical $(C_7^c)^d$ ladder:
- Exact CP-SAT (`engines/c1_prescan_c7c_and_c5.py`): $\alpha(C_5 \boxtimes (C_7^c)^1) = 4$, $\alpha(C_5 \boxtimes (C_7^c)^2) = 9$ (`[2,1,2,2,2]`), lifting to **17** in $(C_7^c)^4$ (Bohman–Holzman 2003)!
- Heterogeneous product of $U_2$ (`9`) $\times$ $U_3$ (`19`) gives **35** in $(C_7^c)^5$ (`ComplementLower.lean`'s base set!).
- Homogeneous square of our new **$U_3$ (`19`)** gives **73** in $(C_7^c)^6$!

Because $(C_7^c)^d$ has degree $5^d - 1$ (up to $390{,}624$ at $d = 8$), neighbor enumeration is fatal. In `engines/c7c_gpu_forge.cu`, we inverted the geometry: two vertices $x, y \in (\mathbb{Z}/7\mathbb{Z})^d$ conflict in $(C_7^c)^d$ iff $\forall i,\; x_i - y_i \not\equiv \pm 1 \pmod 7$. Maintaining $7d$ bit-sliced coordinate-plane masks $B[i][c]$ (`uint64_t[W]`), the exact conflict mask of any vertex $v$ collapses to
$$M(v) = \mathrm{Hclose}[a] \;\wedge\; \bigwedge_{i=0}^{d-1} \neg\bigl(B[i][(v_i+1)\bmod 7] \;\vee\; B[i][(v_i-1)\bmod 7]\bigr),$$
with `__popcll` counting conflicts in $O(d \cdot W)$ bitwise ops ($\sim 25{,}000\times$ faster than neighbor traversal; `2000/2000` GPU==CPU exact match).

### 2.2 Record #1: 19-Vertex $C_5 \boxtimes (C_7^c)^3$ $\to$ 73-Vertex $(C_7^c)^6$ (`2.044343219`)
- **Witnesses:** `engines/witness_c1_c5_c7c_d3.json` ($|U| = 19$, $w = [4,4,4,4,3]$ in standard $C_5 \boxtimes (C_7^c)^3$, 0 conflicts) and `engines/witness_c1_c7c_d6_M73_lifted.json` ($M = 73$ in $(C_7^c)^6$, 0 conflicts).
- **Exact weighted capacity of $(C_5, [4,4,4,4,3])$:** $\vartheta = 8.569504$ ($r_3 = 2.046375$), $\alpha_w(C_5^2) = 73$ (`OPTIMAL`), $\alpha_w(C_5^3) = 592$ (`OPTIMAL`).
- **Immediate Lean 4 bound (zero substitution machinery needed!):**
  $$\Theta(C_7^c) \ge 73^{1/6} = 2.044343218831229 \quad (\mathbf{+0.007644} \text{ over } \texttt{ComplementLower.lean}).$$

### 2.3 Record #2 (CHAMPION): Zero-Double-Hit $b=1$ $H_6$ `Realisation` on $(C_7^c)^6$ (`2.044638199`)
Running an exact 6D FFT over all $7^6 = 117{,}649$ translates of our 73-vertex set against 1-tight port pairs (`engines/c1_partgadget_b1_to_8.py`) found a **zero-double-hit** $b = 1$ `Realisation Letter Letter.sep (strongPowPi C7c 6)` (`engines/witness_c1_c7c_d6_H6_CHAMPION.json`):
- **Weights:** `w = (B=72, N=67, A=4, D=2, O=0, H=1, V=1)` ($N + A + D = 73/73$, zero double-hits, `9/9` `Letter.sep` pairs verified exact!).
- **Exact CLARABEL $\vartheta(H_6, w)$:** `73.106447975` ($\vartheta^{1/6} = 2.044839758$).
- **Exact Integer `LayeredSubstLower.lean` `BPZTables` Tower (`K4a(S3b(S2a^4(R)))`, $d = 1{,}152$):**
  $$\Theta(C_7^c) \ge \mathbf{2.044638199159923} \quad (\mathbf{+0.007938992} \text{ over } \texttt{ComplementLower.lean}!).$$
  Because `LayeredSubstLower.lean` already proves `BPZTables` (`S2a, S3b, K4a`) generically for **any** `Realisation Letter Letter.sep (strongPowPi G d)` over **any** `SimpleGraph V`, certifying **`2.044638199 <= Theta(C_7^c)`** in `Stage20C1.lean` requires ZERO new substitution proofs — just instantiating `Realisation` on the 6 explicit `Finset`s of `witness_c1_c7c_d6_H6_CHAMPION.json`!
- **Exact Integer 17-Triple `realisationCatLift` (`Stage19C2.lean` pattern):**
  - 17 sound triples on $H_{\mathrm{cat}} = H_6$ (`cat17_E`, `0` violations), $M^3 > 0$, spectral radius $\rho = 73.035699$ ($\rho^{1/6} = 2.044509810$), and certified integer Collatz–Wielandt vector `v_int = [100000, 39026, 4662, 4662, 36571, 28140]` proving `cw_lb = 73.034823` $\implies \mathbf{2.044505721 \le \Theta(C_7^c)}$.

### 2.4 Complete Strike C1 $(C_7^c)^d$ & Catalytic Benchmark Table

| Object | Verified Size / $\rho$ | Root LB | Witness File |
|---|---|---|---|
| $(C_7^c)^2, (C_7^c)^3, (C_7^c)^4$ | `4, 8, 17` (CP-SAT exact) | `2.0000 / 2.0000 / 2.0305` | `c1_prescan_c7c_and_c5.py` |
| $(C_7^c)^5$ | `35` | `2.036168005` | `witness_c1_c7c_d5.json` |
| **$C_5 \boxtimes (C_7^c)^3 \to (C_7^c)^6$** | **`19 -> 73`** | **`2.044343219`** | `witness_c1_c5_c7c_d3.json`, `witness_c1_c7c_d6_M73_lifted.json` |
| **$(C_7^c)^6$ $H_6$ `Realisation` (BPZ $d=1152$)** | **`w=[72,67,4,2,1,1]`** | **`2.044638199`** | `witness_c1_c7c_d6_H6_CHAMPION.json` |
| **$(C_7^c)^6$ $H_6$ `Realisation` (`Cat17` CW)** | **`17 triples, cw=73.0348`** | **`2.044505721`** | `witness_c1_c7c_d6_H6_CHAMPION.json` |
| $(C_7^c)^7$ | **`146`** (beats `2.0367` directly!) | **`2.037948782`** | `witness_c1_c7c_d7_seeded146.json` |
| $(C_7^c)^8$ | `292` | `2.033166084` | `witness_c1_c7c_d8_seeded292.json` |
| $C_5 \boxtimes (C_7^c)^{4,5}$ | `38 (-> 292)`, `76 (-> 1168)` | `2.033166 / 2.025812` | `witness_c1_c5_c7c_d4_seeded38.json`, `_d5_seeded76.json` |
| Direct $k=1,2$ catalytic on $C_7^c$ (`cat_lift_fast`) | `2.000000` across $C_5, H_6, T_{5,2}, H_8, C_7, C_7^c$ | `2.000000` (locked) | `witness_c1_cat_c7c2_*.json` |

---

## 3. Strike C2: Intrinsically Non-`baseR5` Multi-Letter `Realisation` Forge (`S20-LB1`)

### 3.1 Record #3: $\alpha(C_5 \boxtimes C_7^3) \ge 74$ (Beating `ContinuousTorusAndCatalytic.lean`'s `73`)
Using our RTX 4090 balanced-ternary `(pos, neg)` `XOR+POPCOUNT mod Z/256Z` + $E_8$ harmonic splice engine (`engines/c7_realisation_gpu.cu`, `W[v] = (cnt << 40) | sum_blocker`, `--self-check` 0 errors), we forged the complete Regime II $C_5 \boxtimes C_7^{3..7}$ ladder:

| Graph | Record Size | $C_5$-Weights (std) | $C_5^2$-Lift Size (dim) | Root LB | Witness File |
|---|---|---|---|---|---|
| **$C_5 \boxtimes C_7^3$** | **`74`** (**beats Lean 4 `73`!**) | `[14, 15, 15, 14, 16]` | `1,096` ($d=6$) | `3.210961456` | `witness_c2_c5_c7_d3_std_M74.json` |
| $C_5 \boxtimes C_7^4$ | `235` (`+4` over `231`) | `[46, 47, 48, 47, 47]` | `11,056` ($d=8$) | `3.204109652` | `witness_c2_c5_c7_d4.json` |
| $C_5 \boxtimes C_7^5$ | `759` (`= 23 × 33`) | `[151, 152, 152, 152, 152]` | `115,434` ($d=10$) | `3.207671156` | `witness_c2_c5_c7_d5.json` |
| $C_5 \boxtimes C_7^6$ | `2,577` (`+8` over `2569`, seeded from CP-SAT $C_5 \boxtimes C_7 \boxtimes H_6(\mathrm{baseR5})$) | `[515, 515, 516, 516, 515]` | `1,352,826` ($d=12$) | `3.242924` | `witness_c2_c5_c7_d6.json` |
| $C_5 \boxtimes C_7^7$ | `8,441` (`= 23 × 367`) | `[1688, 1688, 1689, 1688, 1688]` | `14,277,034` ($d=14$) | `3.243737` | `witness_c2_c5_c7_d7.json` |

### 3.2 Record #4: Two Non-`baseR5` $d=5$ `Realisation`s Strictly Beating `baseR5`'s $\vartheta$ (`367.8178`)
1. **Cold Iterated-SDP Arrest (Wall 4/16 Diagnosis):** Running saddle-point-balanced Danskin-gradient SDP weights (`∂ϑ/∂w_i = (1/√w_i)(X^* √w)_i`, `engines/c2_regime1_and_compat.py`) from cold starts across $T_{5,2}, H_8, G_{3\text{-port}}, C_7, H_6$ jammed at $\vartheta \in [298.10, 305.46]$ ($r_5 \le 3.1404$), proving cold GPU SA cannot cross the $d=5$ glass barrier to $367$. Similarly, the $d=6$ $M=1{,}109$ PortCore anatomy (`0` free, `620` 1-tight, `1,299` 2-tight) caps lopsided $H_6$ at $\le 1{,}118 \ll \mathrm{Wave26}^6 = 1{,}197.78$.
2. **Structured 3,840-Automorphism Cross-Orbit 5D FFT Discovery (`engines/c2_hiport_1tight_fft.py`, `c2_g11_doubleport_escalate.py`):**
   Auditing all 12 distinct $367$-orbits from `stage16` + `baseR5` revealed a striking asymmetry: `baseR5_I0` has only **7** 1-tight mates (achieving $b=8$ only via a collective 2-tight swap!), whereas `baseR5_X` (its distinct partner orbit!) has **10** 1-tight pairs forming **$5 \cdot K_2$**, and three non-`baseR5` orbits have **11, 13, and 14** 1-tight mates!
   Running exhaustive cross-orbit 5D FFT alignments yielded **TWO new $d=5$ `Realisation`s strictly beating `baseR5`'s $\vartheta(H_6, w) = 367.817755$ (`r5 = 3.259317`)**:
   - **Discovery A — `NEW_orb0_b5` (`engines/witness_c2_nonbaseR5_orb0_b5_r0.json`):**
     Single $b = 5$ $H_6$ `Realisation` on `baseR5_X` with `w = [362, 342, 5, 20, 5, 5]` (4 maximal ISs hit `367`, zero double-hits, 0 conflicts):
     - **Exact CLARABEL $\vartheta(H_6, w) = 367.914532$ (`r5 = 3.259488015`)** — strictly beats `baseR5` (`3.259317`)!
     - **Catalytic `cat_lift_fast`:** $T_{5,2}$-cat hits **`367.2340` (`3.258281`)** and $C_5$-cat hits **`367.2331` (`3.258280`)** — strictly beating `baseR5`'s $C_5$-cat (`367.1475 -> 3.258128`) and $T_{5,2}$-cat (`367.100 -> 3.258043`)!
   - **Discovery B — 11-Letter $P_4$ Double-Port `G_11` (`engines/witness_c2_P4_doubleport_G11.json`):**
     Splitting ALL 10 1-tight pairs of `baseR5_X` into two disjoint independent 5-ports $(S_A, Q_A)$ and $(S_B, Q_B)$ coupled by the $5 \cdot K_2$ matching $Q_A - Q_B$ (forming $P_4 = S_A - Q_A - Q_B - S_B$, with $B = 357$) and partitioning the aligned `X_cross` by exact 4-bit conflict signature produces an 11-letter `Realisation`:
     - `names = ['B', 'SA', 'QA', 'SB', 'QB', 'X_0000', 'X_0001', 'X_0010', 'X_0100', 'X_1000', 'X_1010']`
     - `w = [357, 5, 5, 5, 5, 312, 5, 18, 5, 21, 6]` (0 conflicts, exact minimal conflict graph verified)
     - **Exact CLARABEL $\vartheta(G_{11}, w) = 368.679920$ (`r5 = 3.260843056`)** (with sibling alignment `[357,5,5,5,5,327,13,13,5,5,4]` hitting `368.706234 -> 3.260890`) — **massively beating `baseR5` (`367.8178`) by `+0.86..+0.89` and Wall 17's 63-letter `H_705` (`368.43`) with ONLY 11 letters!**

### 3.3 Deep Structural Law Discovered: Theorem C2.1 (Quadratic Port-Gain & The $\vartheta$-vs-$\Theta$ Port-Coupling Trap)

Comparing exact finite powers $\alpha_w(G^2), \alpha_w(G^3)$ (OR-Tools CP-SAT) and BPZ towers across all three `Realisation`s exposes a **razor-sharp exact algebraic law**:

| Realisation | Letters | Exact $\vartheta$ ($r_5$) | Exact $\alpha_w(G^2)$ ($r_{10}$) | Exact $\alpha_w(G^3)$ ($r_{15}$) | Best `cat_lift_fast` | Best BPZ Tower |
|---|---|---|---|---|---|---|
| `baseR5` ($H_6$, $b=8$) | 6 | `367.817755` (`3.259317`) | **`134,753`** (`OPT`, `3.258021`) | **`49,496,015`** (`OPT`, `3.258152`) | `3.258128` ($C_5$) | **`3.258815`** (`Wave26`: `3.258840`) |
| `NEW_orb0_b5` ($H_6$, $b=5$) | 6 | **`367.914532`** (`3.259488`) | `134,714` (`OPT`, `3.257926`) | `49,457,513` (`OPT`, `3.257983`) | **`3.258281`** ($T_{5,2}$) | `3.258517` (Het w/ `baseR5`: `3.258669`) |
| **`G_11` ($P_4$ Double-Port, $5+5$)** | **11** | **`368.679920`** (`3.260843`) | `134,714` (`OPT`, `3.257926`) | `49,456,938` (`FEAS`, `3.257981`) | `3.257866` (`367.0`) | — |

**Theorem C2.1 (Quadratic Port-Gain Identity & Port-Coupling Trap):**
1. For *any* zero-double-hit $H_6$ `Realisation` around a 367-set ($B = 367 - b$, $H = V = b$, $N + A + D = 367$, $A, D \ge 1$), `S2a` achieves **identically**
   $$\alpha_w(H_6^2) = B' + H' = (367 - b)^2 + 2b(N + A + D) = 367^2 + b^2,$$
   independent of $N, A, D$: `baseR5` ($b=8$) gives $134{,}689 + 64 = \mathbf{134{,}753}$ (literally the famous 10D `R10A` record!), while `NEW_orb0_b5` ($b=5$) gives $134{,}689 + 25 = \mathbf{134{,}714}$.
2. **Why `G_11` has $\vartheta = 368.68$ (`3.26084`) yet $\alpha_w(G_{11}^2) = 134{,}714$:** Because $Q_A$ and $Q_B$ are linked by a conflict edge ($Q_A - Q_B$ in $P_4$), integral 2-letter codewords in $G_{11}^2$ can activate *at most one* 5-port simultaneously ($b_{\max} = \max(5,5) = 5 \implies 367^2 + 5^2 = 134{,}714$), whereas the SDP relaxation $\vartheta(G_{11}, w)$ puts fractional mass on *both* $Q_A$ and $Q_B$ simultaneously ($b_{\mathrm{frac}} = 10$)!
3. **Actionable Cycle 2 Lesson:** $\vartheta(G_{\mathrm{conf}}, w)^{1/5} > 3.2593$ is **necessary but NOT sufficient** when ports conflict pairwise. To beat `Wave 26` (`3.258840`) in $d=5$, we must target **collective (2-tight / multi-vertex) pairwise-independent port sets of size $b \ge 9$** ($367^2 + 9^2 = 134{,}770 > 134{,}753$!) on the 13-port / 14-port non-`baseR5` orbits (`orb#6`, `orb#7`) — exactly how `baseR5` itself reached $b=8$ from only 7 1-tight mates — or build a **native $d=10$ `Realisation`** on a non-`baseR5` core with $M \ge 134{,}754$!

---

## 4. Strike C3: Capped `C_5^2`-Lifted $d=6,7,8$ Probe
Lifting our new $C_5 \boxtimes C_7^{3,4}$ records (`74`, `235`) via $C_5^2$ into non-product seeds (`1,096 / 3,483 / 11,056`) and running capped RTX 4090 `XOR+POPCOUNT` polish alongside existing basins (`1,109 / 3,686 / 12,111`) confirmed exact zero-conflict matches at `d=6: 1,109` (`witness_c3_c7_d6.json`), `d=7: 3,686` (`witness_c3_c7_d7.json`), and `d=8: 12,111` (`witness_c3_c7_d8.json`). No finite $C_7^{6..8}$ record was beaten; per protocol, search was halted cleanly without blind grinding.

---

## 5. Lean 4 Formalization Menu for `@formal-verifier-20` (`Stage20C1.lean`)

Ranked by impact-to-effort ratio (all witnesses independently verified `14/14` PASS in `engines/audit_wedge_c_c1.py`):
1. **TOP PRIORITY — $\Theta(C_7^c) \ge 2.044638199$ (`+0.007939` World Record!):** Instantiate `Realisation Letter Letter.sep (strongPowPi C7c 6)` from `engines/witness_c1_c7c_d6_H6_CHAMPION.json` (`w = [72,67,4,2,0,1,1]`) and apply ALREADY-PROVED `LayeredSubstLower.lean` `BPZTables` (`K4a(S3b(S2a^4(R)))`, `d=1152`). **Zero new substitution theorems needed!** (Even lighter fallback: 19v `witness_c1_c5_c7c_d3.json` $\to$ 73v `witness_c1_c7c_d6_M73_lifted.json` proves $\Theta(C_7^c) \ge 73^{1/6} = 2.044343219$ in ~30 lines, OR `cat17_E` + `cat17_v_int` via `Stage19C2.lean`'s `realisationCatLift` proves `2.044505721`!)
2. **HIGH VALUE / TINY EFFORT — $\alpha(C_5 \boxtimes C_7^3) \ge 74$:** Drop the 74 explicit vertices of `engines/witness_c2_c5_c7_d3_std_M74.json` into `Stage20C1.lean` to beat `ContinuousTorusAndCatalytic.lean:28`'s certified `73` in ~20 lines!
3. **THEORETICAL LEMMA — Theorem C2.1 (`S2a` Quadratic Port-Gain Identity):** 5-line `ring` identity proving $(M-b)^2 + 2bM = M^2 + b^2$ for any zero-double-hit $H_6$ `Realisation` with $B+H=M$, $H=V=b$, $N+A+D=M$.

---

## 6. Independent Audit & Hygiene Checklist
- **Audit (`engines/audit_wedge_c_c1.py`):** **14/14 PASS**, zero conflicts, exact `Letter.sep` and minimal `G_conf` verification, exact arbitrary-precision integer BPZ (`d=1152`), exact 17-triple `realisationCatLift` soundness + integer CW, exact CLARABEL $\vartheta$ recomputation.
- **Hygiene:** Verified **0** compiled ELF binaries, **0** `_nvcc_tmp`, **0** `.pyc`, **0** `__pycache__`, **0** `.olean`, **0** `/tmp` usage, GPU 100% idle, and **0** edits to any read-only path.
