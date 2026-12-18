# Socratic Step 16 — Track 3 Report: Nonlinear Duals, Parity Nullstellensatz, Dual-Fourier `NPA_2^{tr}`, & Krein–Schur Escalation

**Directory:** `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/`
**Verified Receipts:** [`gmin_parity_cert_receipt.json`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/gmin_parity_cert_receipt.json), [`track3_master_summary.json`](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/track3_master_summary.json)

---

## Executive Summary

Track 3 executed three coordinated strikes targeting genuinely unsealed non-quantum / nonlinear dual mechanisms post-Stage 41, with 100% dual-solver (`CLARABEL` + `SCS`) and exact symbolic (`SymPy` / integer arithmetic / `CP-SAT` / `Cadical195`) verification:

1. **Strike 3A (Flagship — Undirected Parity Nullstellensatz & Char-0 vs. Char-2 Minrank Separation):**
   - **Theorem 16-3A.2 (`[PROVED + ZERO-TRUST SLP CERTIFIED]`):** Discovered the 15-vertex vertex-minimal **undirected** graph $G_{\min}$ (`wt1 + wt3` subgraph of $\mathbb{F}_2^6$) satisfying $\operatorname{minrk}_{\mathbb{F}_2}(G_{\min}) = 6$ while $\operatorname{minrk}_{\mathbb{F}}(G_{\min}) \ge 7$ for **every** field $\mathbb{F}$ with $\operatorname{char}(\mathbb{F}) \neq 2$ (including $\mathbb{C}, \mathbb{R}, \mathbb{Q}, \mathbb{F}_3, \mathbb{F}_5, \dots$). Compiled and zero-trust verified an **explicit, division-free 16,802-node $\mathbb{Z}[a, b]$ Straight-Line Program** certifying **literal $2 \in I_6(M_{G_{\min}}(a, b)) \subset \mathbb{Z}[a, b]$** (`deg_bound = 185`, verified against exact $7 \times 7$ symbolic minors `sp.Matrix.det()`, on 25/25 random $\mathbb{Z}^{54}$ determinant evaluations all returning `2`, and across 61-bit primes).
   - **Mergen `A11` Cyclotomic Obstruction & All-Field Schur Lower Bound (`Thm 16-3A.1`):** Proved via exact $\mathbb{Z}[\zeta_5]$ minors that $\gcd_k N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(\det V_k(A_{11})) = 2^4 \cdot 5^{18}$, proving $p = 2$ is the unique unramified prime where Mergen's 11-term $C_5^{*3}$ circulant drops rank. Proved $\operatorname{minrk}_{\mathbb{F}}(C_5^{*3}) \ge 10$ over all fields (`Cadical195` UNSAT on 20-vertex 1-tube). **Honest boundary:** over $\mathbb{F}_2$, Schur rank `<= 10` (`d = 2`) remains `OPTIMAL` on 44v, 52v, and 68v coupled subgraphs of $C_5^{*3}$, so extending the Parity Nullstellensatz to `W10` / $C_5^{*3}$ (`r = 11`) requires lifting from `d = 0` to `d >= 3` Schur rank.
2. **Strike 3B (Dual-Fourier Non-Commuting Tracial Projection SDP `DualNPA_2^{tr}` & `Anchored1.5`):**
   - Built exact affine-reduced, Slater-feasible Phase-I SDPs on Theorem 11.1's Fourier-dual projection algebra $\{Q(\xi)\}_{\xi \in \widehat{A}}$, including sparse-native full `DualNPA_2^{tr}` on $C_7^2$ / $(\overline{C_7})^{\boxtimes 2}$ and exact 10-irrep $B_3$-Wedderburn block-diagonalized `Anchored1.5` on $C_7^3$ / $(\overline{C_7})^{\boxtimes 3}$ (`343` vertices, max block `30 × 30`, `spec_err = 2.98e-13`).
   - **Theorem 16-3B.1 (`[VERIFIED DUAL-SOLVER]`):** `Anchored1.5` (length-3 dual words $\{1, Q(\xi), Q(0)Q(\xi)\}$) is numerically isomorphic via $d$-D DFT to Stage 29 `Primal Tracial_NC` (`10.3013` vs `10.301414` on $C_7^2$; exact knee at `35.243657` on $C_7^3$; `8.9815` [`root = 2.07865 < 2.10992`] on $(\overline{C_7})^{\boxtimes 3}$), whereas **Full `DualNPA_2^{tr}` (length-4 dual words) strictly improves on `Anchored1.5` / `Primal Tracial_NC`**: **`10.2106`** on $C_7^2$ (`[10.2100, 10.2120]`, `root = 3.1954`) and **`4.1032`** on $(\overline{C_7})^{\boxtimes 2}$ (`[4.1000, 4.1050]`, `root = 2.0256`).
   - **Direct Match & Step 17 Bridge with Track 1 (`Thms 16-B1, 16-B2, 16-B3`):** Independently confirmed `LINEAR_INFEASIBLE` on $\overline{C_7}$ at $\bar\vartheta_7$ (exact operator explanation: Track 1's `Thm 16-B2`) and proved that for **every** edge-free $r=2$ linear quotient $G_S \le \mathbb{F}_7^4$, $\alpha(G_S) \le 2$ and `DualNPA_{1.5}^{tr}(G_S) = 2.0` linearly. Identified a clean Step 17 pivot: restricting $\{Q(\xi)\}$ to Track 1's forced 3D core-free frequency span `span(\partial_1^+(j))` preserves exact idempotency $Q(\xi)^2 = Q(\xi)$ (unlike coordinate marginalization, which degrades projections into POVM effects).
3. **Strike 3C (`Thm 14-3A.2` Krein–Schur Escalation & Complex Hermitian Inertia):**
   - **Theorem 16-3C.1 (`[VERIFIED CLARABEL + SCS]`):** Proves $\alpha(C_5 \boxtimes G_{27}) \le \mathbf{14} < 15.65 < 17.5$ (`min LHS(15) = 13.89196 > 13.41641 = 6\sqrt{5}`; exact CP-SAT $\alpha(C_5 \boxtimes G_{27}) = 13$, $\alpha(C_7 \boxtimes G_{27}) = 19$).
   - **Honest Diagnostic Kills:** Entrywise $G_W$ bounds are inactive at optimality on $C_5 \boxtimes G_{27}$, $C_7 \boxtimes G_{27}$ (`|I|=21` stays feasible: `19.6072 <= 19.9060`), $C_5^2 \boxtimes G_{27}$ (`|I|=35` stays feasible: `29.6625 <= 30.0`), and $G_{27}^{\boxtimes 2}$ (`|I|=54` feasible: `48.6667 <= 54.0`). On $(C_5 \boxtimes G_{27})^{\boxtimes 2}$ (`p = 37, q = 12`), the general-$(p, q)$ trace law verifies to `2.17e-11` on the 169-IS (`147.499 <= 185.0`), and thin-slice channel analysis yields `|I| <= 277.15 < 306.25 = 17.5^2` (beating Haemers's `17.5^2` ceiling, though weaker than `245` / Step 1 `215` due to $q=12$ negative-channel spreading). Complex Hermitian spin-2 ($b=2$) inertia on $C_7$ hits a hard wall blocking `(p=6, q<=3)` (`min sum(ev[3..7]^2) = 0.5057`), and non-circulant $49 \times 49$ complex Hermitian inertia on $C_7^2$ stalls at `(p=15, q=34)`.

---

## 1. Strike 3A: Schur-Complement Parity Nullstellensatz & Char-0 vs. Char-2 Separation

### 1.1 Theorem 16-3A.1 (All-Field Block-Schur Bound & Mergen `A11` Cyclotomic Norm)
- **$\overline{C_7}^{*2}$ (`49v`):** Exact CP-SAT (`strike3a_schur_minrank_probe.py`) certifies $\chi(C_7^2) = 5$ (color class sizes `[10, 10, 10, 10, 9]`), $\operatorname{minrk}_{\mathbb{F}_2}(\overline{C_7}^{*2}) = 5$ (`d=0` UNSAT in `0.027s`, `d=1` OPTIMAL in `0.105s`), and $\operatorname{minrk}_{\mathbb{F}_3}(\overline{C_7}^{*2}) \ge 5$ (`d=0` UNSAT in `0.513s`). Combined with the 0/1 5-coloring, $\operatorname{minrk}_{\mathbb{F}}(\overline{C_7}^{*2}) = 5$ over every field $\mathbb{F}$.
- **$C_5^{*3}$ (`125v`, clique $K = \{0,1\}^3$ of size 8):** On the 20-vertex single axis tube $K \cup S_2 \cup S_3 \cup S_4$, exact Schur reduction proves $d = 1$ (`rk <= 9`) is impossible over every field (`Cadical195` UNSAT in `37.733s` over $\mathbb{F}_2$; `strike3a_parity_nullstellensatz.py`).
- **Mergen's `A11` $\mathbb{Z}[\zeta_5]$ Obstruction Determinant (`strike3a_parity_nullstellensatz.py`):** Over $\mathbb{F}_{16}$, Mergen's 11-term circulant $A_{11}$ drops rank (`<= 11`). Computing exact $11 \times 11$ minors of the character matrix $V(A_{11})$ over $\mathbb{Z}[\zeta_5]$ (cross-checked numerically to `1.87e-11`):
  - Single minor norm: $N(\det_1) = 2^4 \cdot 5^{21} \cdot 241$.
  - **GCD across 31 full-rank $11 \times 11$ minors:** $\mathbf{61{,}035{,}156{,}250{,}000 = 2^4 \cdot 5^{18}}$.
  - **Consequence:** $p = 2$ is the **unique** unramified prime where $A_{11}$ drops rank; in every $\operatorname{char}(\mathbb{F}) \notin \{2, 5\}$ (including $\mathbb{C}$), $V(A_{11})$ has full rank `11`.

### 1.2 Theorem 16-3A.2 (Flagship: Literal $2 \in I_6(M_{G_{\min}}(a, b)) \subset \mathbb{Z}[a, b]$)
**Construction (`strike3a_undirected_g26_cert.py`, `strike3a_certify_gmin_2_in_I6.py`):**
- Let $G_{26}$ be the 26-vertex undirected graph formed by weight-1 and weight-3 vectors of $\mathbb{F}_2^6$ with fitting matrix $M_{\mathbb{F}_2} = U U^\top \bmod 2$ (rank 6 over $\mathbb{F}_2$). CP-SAT proves $G_{15}$ (`wt1 + wt3` of $\mathbb{F}_2^5$) has `rk <= 5` SAT over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$, whereas $G_{26}$ is `INFEASIBLE` at `rk <= 6` over $\mathbb{F}_3$.
- Greedy shrinking extracts a **15-vertex vertex-minimal undirected core $G_{\min}$**: 6 basis vertices $e_0, \dots, e_5$ plus 9 weight-3 triples:
  $$T_0=(0,3,5),\; T_1=(0,4,5),\; T_2=(1,3,4),\; T_3=(1,3,5),\; T_4=(1,4,5),\; T_5=(2,3,4),\; T_6=(2,3,5),\; T_7=(2,4,5),\; T_8=(3,4,5).$$
  Dropping **any** single triple makes `rk <= 6` `OPTIMAL` over $\mathbb{F}_3$.

**Exact Variable Collapse & Algebraic Mechanism:**
For the generic $15 \times 15$ affine fitting matrix $M_{G_{\min}}(a, b)$ ($1$ on diagonal, $0$ on zero-edges, free $a_{i,k}, b_{k,j}$ on non-edges) and its $7 \times 7$ minors $m(i, j) = \det M_{G_{\min}}[\{0..5, 6+i\}, \{0..5, 6+j\}]$, setting $x_{i,k} := a_{i,k} b_{k,i}$ lifts three exact families into the $7 \times 7$-minor ideal $I_6 \subset \mathbb{Z}[a, b]$:
1. **Diagonal ($9$ gens):** $D_i = 1 - \sum_{k \in T_i} x_{i,k} = m(i, i)$.
2. **Pair ($22$ gens, $|T_i \cap T_j| = \{u, v\}$):** $P_{i,j} = x_{i,u} x_{j,u} - x_{i,v} x_{j,v} = -a_{j,u} b_{u,i} m(i, j) + a_{i,v} b_{v,j} m(j, i)$.
3. **3-Cycle Parity ($9$ gens, $|T_i \cap T_j \cap T_l| = \{u, v\}$):** $S_{i,j,l} = x_{i,u} x_{j,u} x_{l,u} + x_{i,v} x_{j,v} x_{l,v} = -A_2 A_3 m(i, j) + B_1 A_3 m(j, l) - B_1 B_2 m(l, i)$, giving $Q_{i,j;l} := x_{i,u} x_{j,u} (x_{l,u} + x_{l,v}) = S_{i,j,l} + x_{l,v} P_{i,j} \in I_6$.

**Zero-Trust Verification (`strike3a_certify_gmin_2_in_I6.py`, `strike3a_certify_2m_explicit_zx.py`):**
- **Gröbner separation:** Over $\mathbb{F}_2$, the 18-variable reduced system has a non-trivial Gröbner basis of length `17` (`3.50s`); over $\mathbb{Q}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}, \mathbb{F}_{13}$, the Gröbner basis is `[1]`.
- **Division-free Straight-Line Program (SLP) for literal `2` (`gmin_parity_cert_receipt.json`):**
  - Six branching-tree unit certificates prove $x_{2,3}, x_{5,3}, x_{3,3}, x_{6,3}, x_{4,4}, x_{7,4}$ are literal **units** modulo $I_6$ in $\mathbb{Z}[X]$ (`tree_nodes = 61, 59, 33, 33, 33, 33`, zero factors of `2`).
  - Multiplying $Q_{2,5;8}, Q_{3,6;8}, Q_{4,7;8}$ by those units yields $(x_{8,3}+x_{8,4}), (x_{8,3}+x_{8,5}), (x_{8,4}+x_{8,5}) \in I_6$, whose sum with $2 D_8$ is **identically $2 \in I_6(M_{G_{\min}}(a, b))$**!
  - **Check A:** All 40 generator lifts verified symbolically via `sp.Matrix.det()` on $15 \times 15$ $M_{\mathrm{sym}}(a, b)$.
  - **Check B:** All `16,802` SLP steps certified division-free inside $I_6$ (`final_id = 16801`, `deg_bound = 185`).
  - **Check C:** `25/25` random integer trials in $\mathbb{Z}^{54}$ evaluated directly from exact $7 \times 7$ determinants of $M_{\mathrm{int}}$ returned literal `2` (`0` errors).
  - **Check D:** Exact 61-bit multi-prime polynomial identity check passed on all unit certs and final output `2`.

### 1.3 Honest Boundary on $C_5^{*3}$ Coupled Subgraphs (`strike3_precision_and_crosspollinate.py`)
Over $\mathbb{F}_2$, exact CP-SAT Schur minrank at `r <= 10` (`d = 2`) returns:
- `3-tubes (44v)`: **`OPTIMAL`** (`0.186s`)
- `3-tubes + 8 corners (52v)`: **`OPTIMAL`** (`0.198s`)
- `3-tubes + 2D corners (68v)`: **`OPTIMAL`** (`15.688s`)
Hence any parity Nullstellensatz separating char 2 from char 0 on $C_5^{*3}$ must engage the global coupling (`> 68v`) at Schur rank `d >= 3` (`r = 11`), where the zero-Schur (`d = 0`) monomial collapse no longer applies directly.

---

## 2. Strike 3B: Dual-Fourier Non-Commuting Tracial Projection SDP (`DualNPA_2^{tr}` & `Anchored1.5`)

On any abelian Cayley graph $\mathrm{Cay}(A, E)$, Theorem 11.1 gives exact equivalence of $\alpha_{\mathrm{tr}}(G) = \lambda$ to projections $\{Q(\xi)\}_{\xi \in \widehat{A}}$ satisfying (P1) $Q(\xi)^* = Q(\xi) = Q(\xi)^2$, (P2) $\frac{1}{|A|}\sum_\xi Q(\xi) = \frac{1}{\lambda} I$, and (P3) $\sum_\xi \chi_\xi(s) Q(\xi) = 0$ ($\forall s \in E$). We implemented both **Full `DualNPA_2^{tr}`** (basis $\{1, Q(\xi), Q(\xi_1)Q(\xi_2)\}$, length-4 words, sparse block-rotated) and **Anchored `NPA_{1.5}^{tr}`** (basis $\{1, Q(\xi), Q(0)Q(\xi)\}$, length-3 words, plus exact 10-irrep $B_3$-Wedderburn block diagonalization on $\mathbb{Z}_7^3$ with `spec_err = 2.98e-13`).

### 2.1 Dual-Solver Verified Hierarchy Table (`strike3b_*.py`, `strike3_master_verify_and_calibrate.py`)

| Graph | $\alpha(G)$ | Primal `NPA_2^{tr}` | **Full `DualNPA_2^{tr}`** (NEW) | **`Anchored1.5`** (NEW) | Primal `Tracial_NC` | Lovász $\vartheta(G)$ | Solver Cross-Check |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $C_5$ (`5v`) | `2` | `2.0000` | **`2.00003`** | **`2.00003`** | `2.0000` | `2.23607` | `CLARABEL` + `SCS` (`2.00023`); `LIN_INF` at $\sqrt{5}$ |
| $C_7$ (`7v`) | `3` | `3.0000` | **`3.00004`** | **`3.00004`** | `3.0000` | `3.31767` | `CLARABEL` + `SCS` (`3.00016`) |
| $\overline{C_7}$ (`7v`) | `2` | `2.0000` | **`2.00003`** | **`2.00003`** | `2.0000` | `2.10992` | `CLARABEL` + `SCS` (`2.00021`); `LIN_INF` at $\bar\vartheta_7$ |
| $C_5^2$ (`25v`, `G1`) | `5` | `5.0000` | **`5.00000`** | **`5.00000`** | `5.0000` | `5.00000` | `CL t=2.41e-9`, `SCS t=6.21e-10` [PASS] |
| `M_H5` (`49v`, Trk 1) | `2` | — | **`2.00000`** | **`2.00000`** | — | `F_0^2=2.4725` | `t(2.0)=4.89e-10`, `t(2.005)=LIN_INF` |
| **$C_7^2$ (`49v`)** | `10` | `10.063` | **`10.2106`** (`3.1954^2`) | **`10.3013`** | `10.301414` | `11.00692` | `SCS` bracket `[10.2100, 10.2120]` (`eq <= 1.7e-9`) |
| **$(\overline{C_7})^{\boxtimes 2}$ (`49v`)** | `4` | `4.0544` | **`4.1032`** (`2.0256^2`) | **`4.1280`** | — | `4.45175` | `SCS` bracket `[4.1000, 4.1050]` (`eq <= 2.5e-10`) |
| **$C_7^3$ (`343v`)** | `33` | — | *(too large)* | **`35.2437`** (`3.2786^3`) | `35.243657` | `36.51728` | `CL` knee `35.2437->3.5e-9`, `35.25->3.2e-8`, `35.5->7.4e-6`; `SCS` confirmed |
| **$(\overline{C_7})^{\boxtimes 3}$ (`343v`)** | `8` | — | *(too large)* | **`8.9815`** (`2.0786^3`) | — | `9.39281` | `CL` `8.95->5.9e-10`, `8.99->2.47e-5`; `SCS` confirmed |

### 2.2 Key Mathematical Conclusions (Theorem 16-3B.1)
1. **Exact DFT Equivalence of `Anchored1.5` and `Primal Tracial_NC`:** Across $C_5, C_7, \overline{C_7}, C_5^2, C_7^2$ (`10.3013` vs `10.301414`), and $C_7^3$ (exact feasibility knee at `35.243657`), the anchored dual-Fourier hierarchy `{1, Q(\xi), Q(0)Q(\xi)}` reproduces Stage 29's `Primal Tracial_NC` (length-3 primal words) identically, while running with exact $B_3$-Wedderburn blocks (`max_blk = 30`) on 343 vertices in seconds.
2. **Strict Power of Full `DualNPA_2^{tr}` Over `Anchored1.5`:** Including all 4-letter dual words $Q(\xi_1)Q(\xi_2)Q(\xi_3)Q(\xi_4)$ strictly tightens $C_7^2$ from `10.3014 -> 10.2106` and $(\overline{C_7})^{\boxtimes 2}$ from `4.1280 -> 4.1032`, though it remains strictly looser than length-4 Primal `NPA_2^{tr}` (`10.063`, `4.0544`) because Fourier-dual linear edge constraints mix all frequencies simultaneously rather than setting pairwise products $P_x P_y = 0$.
3. **Honest Asymptotic Diagnosis:** Like Primal `NPA_k^{tr}`, fixed-order `DualNPA_k^{tr}` is not $\boxtimes$-submultiplicative and cannot by itself yield an all-$n$ bound without an analytical structural reduction (see Section 5 Cross-Pollination with Track 1's `Thms 16-B1, 16-B3`).

---

## 3. Strike 3C: `Thm 14-3A.2` Krein–Schur Escalation & Complex Hermitian Inertia

### 3.1 Entrywise-Bounded $q = 1$ Krein–Schur Product SDP (`strike3c_krein_schur_escalation.py`)
- **Exact CP-SAT Ground Truths:** $\alpha(C_5 \boxtimes G_{27}) = \mathbf{13}$ (`OPTIMAL`), $\alpha(C_7 \boxtimes G_{27}) = \mathbf{19}$ (`OPTIMAL`).
- **Theorem 16-3C.1 (`C_5 ⊠ G_{27} <= 14 < 15.65 < 17.5`):** Exhaustively over all edge-valid integer profiles summing to `15`, both plain and entrywise-bounded $q=1$ Krein–Schur SDPs achieve `min LHS = 13.89196 > 13.41641 = 6\sqrt{5}` at `(3,3,3,3,3)` (`CLARABEL` vs `SCS` diff `<= 1.4e-9`), refuting `|I| = 15`. At `|I| = 14`, `(2,3,3,3,3)` gives `12.95876 <= 13.41641` (`FEASIBLE`).
- **Honest Diagnostic Kill on Entrywise $G_W$ Refinement:** Across every target tested, the entrywise bounds on non-edges of $G_W$ (`-2 <= (G_W)_{uu'} <= 1 + 3/\max(a_u, a_{u'})`) are **strictly inactive** (`Plain == Bounded` to `1e-9`), leaving:
  - $C_7 \boxtimes G_{27}$ at `|I| = 21`: `19.60717 <= 19.90600` (`FEASIBLE`, fails to beat `20`).
  - $C_5^2 \boxtimes G_{27}$ at `|I| = 35`: uniform `29.6625 <= 30.0` (`FEASIBLE`, fails to beat `34` or Step 1's `32`).
  - $G_{27} \boxtimes G_{27}$ at `|I| = 54`: uniform `48.6667 <= 54.0` (`FEASIBLE`, fails to beat Haemers's `49`).

### 3.2 General-$(p, q)$ Krein–Schur Trace Law on $(C_5 \boxtimes G_{27})^{\boxtimes 2}$
- For $G_{27}^{\boxtimes 2}$ (`p = 37, q = 12`, `diag(M_2^+) = 17/9`, `diag(M_2^-) = 8/9`), verified $\operatorname{Tr}((X^\top X)(I + G_F \circ Y^\top Y)^{-1}) \le p\,\vartheta(C_5^2) = 185$ on the actual 169-vertex IS to `gram_err = 2.17e-11`, `LHS = 147.49930 <= 185.0`.
- **Exact Decomposed Channel-Rate Analysis (`min_entry = -7/8`):** Spreading slice vertices across $r \le 12$ orthogonal negative channels yields worst-case channel rate `f(1)/1 = 0.66752` (`LHS = 16.6879` at `s = 1`), proving `|I| <= 185 / 0.66752 = 277.15 < 306.25 = 17.5^2` (strictly below the Haemers-product ceiling `17.5^2`, though weaker than `7^2 \cdot 5 = 245` and Step 1's Krein `215` because multi-channel splitting dilutes the rank-1 negative-direction bottleneck as $q_n$ grows).

### 3.3 Complex Hermitian Inertia Rigidity on $C_7$ & $C_7^2$ (`strike3c_krein_schur_escalation.py`, `strike3_precision_and_crosspollinate.py`)
- **Spin-2 ($b = 2, 14 \times 14$) Complex Hermitian $C_7$:** Cold 16-start optimization stalls at `(p, q) = (6, 8)`; 24-trial warm-started spectral squeeze from $M_7 \otimes I_2$ (`(p=6, q=4, z=4)`) targeting `(p <= 6, q <= 3)` (`ev[3..7] = 0`) hits a hard wall at **`min sum(ev[3..7]^2) = 0.505689`** (`ev[3] = -0.4404`), indicating `b = 2` does not improve $q/p = 2/3$ on $C_7$.
- **Non-Circulant $49 \times 49$ Complex Hermitian $C_7^2$:** 10-start smooth-inertia optimization stalls at `(p, q) = (15, 34)` (above scalar circulant `12` and $\vartheta_7^2 = 11.0069$).

---

## 4. Full Calibration Quartet Audit

| Calibration Gate | Strike 3A (Parity Nullstellensatz) | Strike 3B (`DualNPA_2^{tr}` / `Anchored1.5`) | Strike 3C (Krein–Schur / Hermitian Inertia) |
| :--- | :--- | :--- | :--- |
| **1. `W32.3` Window** $\Phi(\overline{C_7}) \in (2.1099, \sqrt{5}]$ | `G_min` proves char-2 drops strictly below char-0 (`6 < 7`), explaining why $\Psi^{\mathbb{F}_{16}}$ fails `W32.3` while char-0 $\Psi^{\mathbb{C}}$ remains live. | Finite-$n$ `DualNPA_2^{tr}(\overline{C_7}^{\boxtimes n})^{1/n}` gives `2.000, 2.0256, 2.0786` (all `< 2.1099`); asymptotic $\Theta_{\mathrm{tr}}$ satisfies $\Theta_{\mathrm{tr}}(C_7)\Theta_{\mathrm{tr}}(\overline{C_7}) \ge 7$ so any $\Theta_{\mathrm{tr}}(C_7) < \vartheta_7$ must place $\Theta_{\mathrm{tr}}(\overline{C_7})$ inside `W32.3`. | Finite-$n$ product bound (non-multiplicative); does not claim a point in $\Delta(\mathcal{G})$. |
| **2. Gate `G1`** ($C_5^{\boxtimes 2m}$ linear + **nonlinear keyed-flat $C_5^4$**) | **PASS:** $\operatorname{minrk}_{\mathbb{F}}(C_5^{*2}) = 5$ in every field $\mathbb{F}$. | **PASS:** `C_5^2` exact `5.0` (`t=2.4e-9/6.2e-10`); **nonlinear keyed-flat $C_5^4$ (`25` words)** explicitly satisfies `(P1) 2.22e-16`, `(P2) 8.33e-17`, `(P3, 80 edges) 6.49e-14` in $M_{25}(\mathbb{C})$. | **PASS:** `C_5 ⊠ C_5` gives `4.47214 = 2\sqrt{5}`; **nonlinear keyed-flat $C_5^4 = C_5^2 \boxtimes C_5^2$** gives `gram_err = 3.11e-15`, `LHS = 25.000000 <= 25.0`. |
| **3. Ghost `G0` & Null `A38-3`** | **PASS:** Pure algebraic ideal certificate on exact zero-entry fitting matrices (cannot fire on positive-conflict ghosts). | **PASS:** Exact zero-conflict projection operator identities $Q(\xi)^2=Q(\xi)$ separate zero-conflict codes from flat positive-conflict ghosts. | **PASS:** Exact `M_{xy} = 0` Gram identity requires zero conflicts (`2.17e-11` on real IS). |
| **4. Positive Control `G_27` & `W10`** ($C_5 \boxtimes G_{27} < 17.5$) | `G_27` has `minrk = 7` across all fields; `G_min` isolates pure char-2 collapse (`6 < 7`); `A11` GCD norm `2^4 · 5^{18}` isolates Mergen's char-2 artifact on `C_5^{*3}`. | `alpha_tr(G_27) <= 7 < 9` (and Primal `NPA_2^{tr}(G_27) = 6 < 7 < 9`); `DualNPA_2^{tr}` requires abelian Cayley group (`G_27` non-Cayley). | **PASS:** Proves $\alpha(C_5 \boxtimes G_{27}) \le \mathbf{14} < 15.65 < 17.5$ and thin-slice channel bound `277.15 < 306.25 = 17.5^2` on $(C_5 \boxtimes G_{27})^{\boxtimes 2}$. |

---

## 5. Cross-Pollination Bridges (Track 1, Track 2, & Step 17 Pivot)

1. **Track 1 (`track1_lin_tracial`) — Exact Linear-Quotient Rigidity & `Thm 16-B1/B2/B3` Synthesis:**
   - **Exhaustive $r=2$ Quotient Theorem (`strike3_precision_and_crosspollinate.py`):** Exhaustive enumeration over all $7^4 = 2{,}401$ matrices $P = [I_2 \mid M]$ proves **every** edge-free $r=2$ linear quotient $G_S$ of $\mathbb{F}_7^4$ has $\alpha(G_S) \le 2$ (triangle-free $Z(S)$, max $|Z(S)| = 8$ attained by `M_H5`), and Strike 3B's `DualNPA_{1.5}^{tr}(G_S)` equals **`2.0000` linearly** (`LINEAR_INFEASIBLE` at `2.005`, beating `F_0^2 = 2.4725` and `Huber-L^2 = 2.291`).
   - **Exact Operator Match with Track 1 `Thm 16-B2`:** Strike 3B independently observed `LINEAR_INFEASIBLE` on $\overline{C_7}$ at $\bar\vartheta_7 = 2.10992$ (`eq_err = 8.70e-3`); Track 1's 5-line `Thm 16-B2` ($Q(1) = \frac{u_1}{u_2} Q(2) \approx 2.2470\,Q(2)$ contradicting $\operatorname{spec}(Q) \subseteq \{0, 1\}$) is the exact operator-algebraic proof of why our linear dual-Fourier ideal kills $\overline{C_7}$ before PSD constraints activate.
   - **Concrete Step 17 Joint Attack (`Track 1 + Strike 3B`):** Track 1's `Thm 16-B1` projects any $n$-dimensional tracial solution $\{Q(\xi)\}_{\xi \in \mathbb{Z}_7^n}$ at $\lambda = \vartheta_7^n e^{-\varepsilon n}$ onto $k$-coordinate Schrijver marginals, while `Thm 16-B3` proves $\dim(\operatorname{span}(\partial_1^+(j))) \ge 3$ on $\mathbb{F}_7$ (unlike $\mathbb{F}_5$, where 1D suffices). Crucially, *averaging* over coordinates destroys $Q^2 = Q$ (turning projections into POVMs $0 \preceq E \preceq I$, which dilute at $p_F \to 0$), whereas **restricting** $\{Q(\xi)\}$ to Track 1's forced 3D core-free frequency subspace $W = \operatorname{span}(\partial_1^+(j)) \cong \mathbb{F}_7^3$ **preserves exact idempotency $Q(\xi)^2 = Q(\xi)$** on every $\xi \in W$! Combining Track 1's Gibbs normalization (`Thm 16-B1`) with Strike 3B's exact 3D projection-algebra constraints (`DualNPA_2^{tr}` on $W$) is the sharpest non-diluting Step 17 pivot for $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$.
2. **Track 2 (`Z4_H150_152_4D`):**
   - **Honest Applicability Boundary:** `Z4_H150_152_4D` (`566` vertices, `52` symmetry orbits, `|N/H| = 16`) is a non-abelian $\mathbb{Z}_4$-rotation orbit quotient and **not** an abelian Cayley graph, so Strike 3B's abelian Dual-Fourier `Theorem 11.1` does not apply directly to it; Strike 3C's non-vertex-transitive Krein–Schur / Hermitian inertia or combinatorial/primal orbit closure remain the right tools for Track 2.
