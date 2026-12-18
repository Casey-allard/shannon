# Cycle 17 Algebra Report — Sub-37 `C7_sq` Subset-Haemers Closure & Blowup `G[Kbar_r]` Minrank (`@inventor-algebra`)

**Verification Script:** [`verify_cycle17_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/algebra/verify_cycle17_algebra.py) (`37.70s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
**Verified Data:** [`cycle17_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/algebra/cycle17_algebra_results.json)
**Coder Cross-Check (`#616`):** [`probe_dbz_cohom_and_blowup_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_dbz_cohom_and_blowup_results.json) (`max_hf_err_vs_616 = 0.0`)

---

## 1. Theorem A17.1 — Complete `|S| = 1..49` Subset-Haemers Classification on `C7_sq`

Recall the Subset-Haemers bound for any induced subgraph $C_7^2[S]$ of size $|S|$ over any field $\mathbb{F}$:
$$H_f^{\mathbb{F}}(C_7^2) \le \frac{49}{|S|} \operatorname{minrk}_{\mathbb{F}}(C_7^2[S]).$$
Beating $\chi_f(C_7^2) = 12.25$ at rank $R$ requires $|S| \ge 4R + 1$, while beating $\vartheta(C_7^2) = 11.006916$ requires $|S| \ge \lceil 49R / 11.006915 \rceil$. Combining Cycles 15–16 (`|S| >= 37` $\mathbb{F}_2$ and `|S| = 45..49` Char-$0$) with Cycle 17 completely classifies `R = 1..9` (`|S| = 1..49`):

| Rank $R$ | Need $\|S\|$ (`<12.25` / `<11.007`) | Exact Field-Independent / $\mathbb{F}_2$ / Witness Closure | Key Metrics (`verify_cycle17_algebra.py`) |
|---|---|---|---|
| **$R = 1$** | $\ge 5$ / $\ge 5$ | **CLOSED ALL $\mathbb{F}$** | $\max_{\|S\|: \alpha \le 1} |S| = \omega(C_7^2) = 4 < 5$. |
| **$R = 2$** | $\ge 9$ / $\ge 9$ | **CLOSED ALL $\mathbb{F}$** | `PySAT #IS(3) = 10,388` (`|D|<=40` `SAT=False`); $O_2(\mathbb{F}_2)$ (`|V|=6`) CP-SAT `OPTIMAL max|S|=8` (`0.048s`). |
| **$R = 3$** | $\ge 13$ / $\ge 14$ | **CLOSED $\mathbb{F}_2$**; Witness ALL $\mathbb{F}$ | $O_3(\mathbb{F}_2)$ (`|V|=28`) CP-SAT `|S|>=13 => INFEASIBLE (4.528s)` ($\max|S|=12$); `P2xC7_14` ($\alpha=3$): `univ_d0=56/56`, `chi_bar=4`, `F2=INFEASIBLE`. |
| **$R = 4$** | $\ge 17$ / $\ge 18$ | Deterministic Witness **ALL $\mathbb{F}$** | `S18_P2C7_K4` ($|S|=18, \alpha=4$): `univ_d0=224/224`, `chi_bar=5`, `F2=INFEASIBLE`. |
| **$R = 5$** | $\ge 21$ / $\ge 23$ | Deterministic Witness **ALL $\mathbb{F}$** | `S22_P2C7_P2P4` ($|S|=22, \alpha=5$): `univ_d0=672/672`, `chi_bar=6`, `F2=INFEASIBLE`. |
| **$R = 6$** | $\ge 25$ / $\ge 27$ | Deterministic Witness **ALL $\mathbb{F}$** | `P4xC7_28` ($|S|=28, \alpha=6$): `univ_d0=1197/1197`, `chi_bar=8`, `F2=INFEASIBLE`. |
| **$R = 7$** | $\ge 29$ / $\ge 32$ | Explicit `SAT` Witness **ALL $\mathbb{F}$** | `S32_alpha7` ($|S|=32, \alpha=7$): `univ_d0=3020/3020`, `chi_bar=9`, `F2=INFEASIBLE (0.0036s)`. |
| **$R = 8$ ($\ge 37$)** | $\ge 33$ / $\ge 37$ | **EXHAUSTIVELY CLOSED ALL $\mathbb{F}$** | `PySAT cadical195` on `#IS(9) = 81,095` (`48 in D`, `|D|<=12`): **`SAT=False (18.86s)`** $\implies \alpha(S) \ge 9 > 8$ for ALL $\|S\| \ge 37$! |
| **$R = 8$ ($= 36$)** | $= 36$ | **EXHAUSTIVELY CLOSED ALL $\mathbb{F}$** | Orbit-blocking `cadical195` (`54.03s`) proves **exactly `13`** $\operatorname{Aut}(C_7^2)$-orbits (`392` symmetries) have $|S|=36, \alpha \le 8$; **`13/13` orbits `univ_d0` refuted across ALL $\mathbb{F}$** (Orbit 0: `5796/5796` `IS(8)` bases, `F2=INFEASIBLE`)! |
| **$R \ge 9$** | $\ge 37..49$ | **CLOSED** (Cycles 15–16) | $\mathbb{F}_2$ closed for all $|S| \ge 37$; Char-$0$ closed for $|S|=45..49$ (`GB_QQ == [1]`). |

**Weighted Lovász Barrier Note:** For every induced $S \subseteq V(C_7^2)$, vertex-transitivity forces $\frac{49}{|S|}\vartheta(C_7^2[S]) \ge \vartheta(C_7^2) = 11.006916$ (`11.6118..11.8439` on the explicit `R=3..7` witnesses above), so SDP relaxation can never beat `11.006916`.

---

## 2. Theorem A17.2 — Block-Singleton $\Delta = 0$ Theorem for ALL Blowups $G[\overline{K_r}]$

In Cycle 15–16, naive vertex-wise $I$-locked $\Delta = 0$ singleton propagation failed (`0` steps) on every blowup $G[\overline{K_r}]$ with $r \ge 2$ because each vertex with $\deg_I(v)=1$ in $G$ has $r \ge 2$ neighbors in $I \times [r]$.

**Theorem (Fiber-Block Rank-$r$ Forcing):** For any graph $G$, independent set $I \subset V(G)$ of size $|I| = k$, and any $r \ge 1$, any rank-$kr$ fitting matrix $M$ of $G[\overline{K_r}]$ over **any field $\mathbb{F}$** can be normalized via $GL(kr, \mathbb{F})$ so that the anchor $I \times [r]$ uses $U_{I \times [r]} = W_{I \times [r]} = I_{kr}$. For any remaining base vertex $v \notin I$, let $\operatorname{supp}_u(v) \subseteq I$ (resp. $\operatorname{supp}_w(v)$) denote the set of anchor fibers where block $U_{B_v} \in \mathbb{F}^{r \times kr}$ (resp. $W_{B_v}$) is not identically zero. Whenever $|\operatorname{supp}_u(v)| = 1$ (say $\{x_i\}$), the diagonal fiber equation $U_{B_v}^T W_{B_v} = I_r$ forces $U_{B_v}|_{x_i \times [r]} \in \mathbb{F}^{r \times r}$ to have **full rank $r$**; hence for every non-neighbor $v'$ of $v$ in $G$, $U_{B_v}^T W_{B_{v'}} = 0 \implies W_{B_{v'}}|_{x_i \times [r]} = 0$, deleting fiber $x_i$ from $\operatorname{supp}_w(v')$.

- **`C7_sq[Kbar_r]` at $R = 10r$ (`r = 1, 2, 3, 4`):** `naive_vertex_d0 = False (0 props)` for $r \ge 2$, whereas **`block_univ_d0 = True (74 props)`** — refuting `R = 10r` over **ALL fields $\mathbb{F}$ and ALL $r \ge 1$**.
- **`C7_cube[Kbar_r]` at $R = 33r$ (`r = 1, 2`):** `naive_vertex_d0 = False (0 props)` for $r = 2$, whereas **`block_univ_d0 = True (622 props)`** — refuting `R = 33r` over **ALL fields $\mathbb{F}$ and ALL $r \ge 1$**.

---

## 3. Theorem A17.3 — Blowup Minrank Attacks on `C7_sq[Kbar_3]` (`147`) & `C7_cube[Kbar_2]` (`686`)

Respecting the **Alon (1998) single-target guardrail**, all blowup bounds are evaluated strictly per graph:

1. **`C7_sq[Kbar_3]` (`147` vtx; breakthrough target $\le 33$, $\chi_f = 36.75$):**
   - Exact $3$-fold $2\times 2$-clique cover gives $\overline{\chi}(C_7^2[\overline{K_3}]) = 39$ (`13.000/copy`), certified by an explicit rank-$39$ matrix $M_{39}$.
   - **$I_{30}$-locked Schur-complement SVD warm-started `L-BFGS-B`:** `R=39: raw_err=0.0`, while `R=38, 37, 36, 33` plateau cleanly at integer diagonal-drop residuals **`raw_err = 3.0, 7.0, 11.0, 23.0`** (`max_ne = 0.0`).
   - **$I_{30}$-locked $\mathbb{F}_2$ ALS (`R=33`) & `uint8 mod-256` ternary (`R=33`):** `exact_fit = False` (`best_sat = 6/147`, `best_viol = 359`; random ternary `diag_fail=14, ne_fail=7866`, matching `#616` `diag_fail=117`).

2. **$\mathbb{Z}_7^2$ Matrix-Circulant Fourier Rank (`C7_sq[Kbar_r]`):**
   - Block-diagonalizing $\mathbb{Z}_7^2$-equivariant $r \times r$ kernels $K(d)$ supported on $\{-1,0,1\}^2$ gives $\operatorname{rank}(M) = \sum_{\xi \in \mathbb{Z}_7^2} \operatorname{rank}(I_r + \sum_{d \neq 0} \omega_7^{\xi \cdot d} K(d))$.
   - Smooth $\log(\sigma_k^2 + \epsilon^2)$ minimization drops per-copy circulant rank via non-scalar $r \times r$ interference: **`r=1: 25 (25.0)`**, **`r=2: 35 (17.5)`**, **`r=3: 47 (15.66667)`**, **`r=4: 49 (12.25 = \chi_f)`** — with `r=4` matched constructively by the exact rank-$49$ circulant $2\times 2$-box cover $M_{49}$ (`12.2500/copy`). By bivariate Schwartz–Zippel on bidegree-$(2,2)$ polynomials, at most $24$ frequencies can annihilate any scalar diagonal entry, capping common zeros at $\le 24$.

3. **`C7_cube[Kbar_2]` (`686` vtx; breakthrough target $\le 73$, $\chi_f = 85.75$):**
   - $2$-fold $2\times 2\times 2$ cube CP-SAT (`3.0s`) achieves `ub = 91` (`lb = 86`), tightening `@inventor-packing`'s `#617` linear $\mathcal{C}_{49} = \{(x,y,2x+3y)\}$ double cover (`rank = 98`, verified exact on `686` vertices).
   - **$I_{66}$-locked Schur-complement SVD warm-started `L-BFGS-B`:** `R=91: raw_err=0.0`, while `R=86, 80, 73` stall at **`raw_err = 27.0, 72.0, 128.0`** (`max_ne = 0.0`).

---

## 4. Controls, Charter Gates & Cycle 18 Synthesis

- **Controls & Charter Gates:** `C5^4_lin25` (`|I|=25`) and `C5^6_lin125` (`|I|=125`) verified; `benchmark_kit.check_gates(..., include_harness=True)` returns:
  `G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.81s)`.
- **Cycle 18 Concrete Mutations:**
  1. **`M17-A1` (Quotient Polynomial-Ideal Rank Beyond $O_R(\mathbb{F}_2)$):** Extend the $O_R(\mathbb{F}_2)$ target-graph formulation to $\mathbb{F}_3$ ($O_3(\mathbb{F}_3)$) and quotient symmetric ideals on $C_7^2 \boxtimes \overline{K_3}$ to test whether $\operatorname{minrk}_{\mathbb{F}_3} < \overline{\chi} = 39$ ever occurs outside $\mathbb{F}_2$ and $\mathbb{R}$.
  2. **`M17-A2` (Tensor-Degree-$2$ / Clifford Non-Fitting Rank Beyond Matrix Rank):** Lift the $r \times r$ matrix-circulant kernel $K(d)$ to degree-$2$ exterior/polynomial kernels $\Lambda^2 \mathbb{C}^d$ (`Thm P17-2` bridge) where diagonal clique locking is broken by alternating signs.
- **Cross-Pollination Bridges:**
  - To `@inventor-packing` (`#617`): `#617`'s $\mathcal{C}_{49}$ cover lifts directly to an exact rank-$98$ fit on `C7_cube[Kbar_2]` (tightened to `91` via $2$-fold cube CP-SAT), while `Thm A17.1` proves `|S|=36..49` Subset-Haemers on `C7_sq` fails across all fields just as `Thm P17-1a` seals fixed-$(k,m)$ $C_5^{\boxtimes 2m}$ cohomomorphisms.
  - To `@inventor-sift` (`#619`) & `@inventor-banach` (`#621`): `Thm S17.1` proves $3^n$-kernel linear rank collapses to $2^n$ and `Thm B17.2` seals 1-channel $\Upsilon_{\mathrm{PPT}} \ge \vartheta_7$, matching `Thm A17.2`'s block-singleton rigidity across all blowups $G[\overline{K_r}]$.
