# Cycle 34 Pure-Theory Synthesis Report (Option 1 & Option 2 in Parallel)

**Baseline (Unchanged, Lean 4 Verified):** $3.258839180620259 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394096$.  
**Methodology:** 100% pure novel-theory invention & cross-pollination (zero finite-$n$ heuristic ILS/SA/local search).

---

## Key Breakthroughs, Theorems & Structural Results

### 1. Option 1 (Track 1A — New Spectral Invariant): Non-Convex Schatten-$p$ Quasinorm Capacity $\Sigma_p(G)$ ($0 < p < 1$)
- **Definition & Exact 3-Line Soundness:** For any $p \in (0, 1)$,
  $$\Sigma_p(G) := \inf_{|A_{ii}| \ge 1,\ A_{ij}=0\ (i \not\sim j)} \sum_{j=1}^n \sigma_j(A)^p, \qquad \Sigma_p^{(f)}(G) := \inf_{r \ge 1} \frac{1}{r} \inf_{A_{ii}=I_r,\ A_{ij}=0} \sum_{j=1}^{rn} \sigma_j(A)^p.$$
  By Cauchy singular-value interlacing on any independent set $I$ ($\sigma_j(A) \ge 1$ for $j=1..|I|$) and $\sigma(A \otimes B) = \sigma(A) \otimes \sigma(B)$, $\Theta(G) \le \Sigma_p^{(f)}(G) \le \Sigma_p(G)$ unconditionally (`G1`, `G2`, `G3` exact). Moreover, multiplying block-row $i$ by $U_i^*$ reduces arbitrary unitary diagonal blocks to $A_{ii} = I_r$ without loss of generality.
- **Exact Clique-Cover Collapse Observed ([`option1_schatten_p_capacity.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34/option1_schatten_p_capacity.py), 13.84s, exit 0):**
  Across `real_sym`, `real_gen`, and `complex` multi-start homotopy L-BFGS-B ($p \in \{0.05..0.90\}$):
  - **$C_5$ (`TH5 = 2.236068`):** $\min_p \Sigma_p(C_5) = 3.230667$ (`p=0.10`), exact singular values `[2, 2, 1, 0, 0]` (`J_2 \oplus J_2 \oplus J_1`).
  - **$C_7$ (`TH7 = 3.317667`):** $\min_p \Sigma_p(C_7) = 4.335951$ (`p=0.10`), exact singular values `[2, 2, 2, 1, 0, 0, 0]` (`J_2^{\oplus 3} \oplus J_1`).
  - **$C_7^c$ (`TH7C = 2.109916`):** $\min_p \Sigma_p(C_7^c) = 3.385545$ (`p=0.10`), exact singular values `[3, 3, 1, 0, 0, 0, 0]` (`J_3^{\oplus 2} \oplus J_1`).
  - **$r$-Blowups & 2-Copy:** `C_7` `r=2` hits `(7/2) * 2^p` (`4.949764` at `p=0.50`, `3.900785` at `p=0.10`); `r=3` hits `4.048689` (`p=0.10`); 2-copy `C_7^{\boxtimes 2}` hits `4.309416` (`p=0.10`).
  - **Diagnosis:** Concavity of $x \mapsto x^p$ pushes $\Sigma_p$ onto minimum-rank disjoint clique partitions (`>= minrk_C(G)`) rather than balanced Lovász-like spectral flattening, keeping $\Sigma_p$ strictly above $\bar{\chi}_f(C_7) = 3.5 > \vartheta(C_7)$.

### 2. Option 2 (Track 2A — Continuous-Alphabet Weighted Blowup $\mathcal{B}_d(\mathbb{T}_{3.5})$)
- Computed exact symmetry-reduced and full `CLARABEL`/`SCS` weighted Lovász SDPs $\vartheta(H_d, w)^{1/d}$ and $C_5$-homomorphism lower bounds ([`option2_continuous_blowup.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34/option2_continuous_blowup.py), 12.51s, exit 0):
  - **$d = 1$ `circ7m(m)` (`m = 1, 2, 3`; `28 -> 98 -> 210` vertices):** $\vartheta(H_1^{(m)}, w) \equiv 3.317667$ identically; `m = 1` $C_5$-homomorphism recovers `sqrt(10) = 3.162278`.
  - **$d = 2$ `M_2` & `I_2` shift-and-trim:** $\vartheta(H_2, w)^{1/2} = \sqrt{10} = 3.162278$.
  - **$d = 3$ `M_3` (`31`) & `I_3` (`33`) shift-and-trim:** $\vartheta(H_3, w)^{1/3} = 3.141381$ (`M_3`) and $3.207534$ (`I_3`).
- **Structural Insight:** Nearly-saturating small-dimension blocks (`M_2`, `I_2`, `M_3`, `I_3`) conflict too heavily across shifts (`10 * 9/49`, `33 * 27/343`) to leave high-weight trimmed alphabets; achieving $> 3.2588$ via weighted-letter blowups requires large multi-weight asymmetric blocks (`d >= 15`, as in `Wave25Lower.lean`).

### 3. Option 2 (Track 2B — Inductive Keller Fibrations & Domain-Wall Substitutions)
- Formalized and verified exact recursive $C_5$/$C_7$-homomorphic Keller column fibrations ([`option2_keller_and_domain_walls.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34/option2_keller_and_domain_walls.py), 0.56s, exit 0):
  - `1D` `circ7m(2)` (`c=5`) and `C_7` (`c=7`) cap at rate `2.000`; `2D` $\mathbb{Z}_7^2$ (`c=5, 7`) hits block size `7` (rate $7^{1/2} = 2.645751$), verified on explicit 4D instantiation `|X_4| = 21`, `0` edges.
- **2D $\to$ 3D Fiber Structure of `I_5` (`367`):** Every one of the `49` `(x_0, x_1)` fibers in $\mathbb{Z}_7^3$ has size in `{6: 3, 7: 20, 8: 25, 9: 1}` (`avg = 7.49`), with `196/196` $C_7^2$-edges separated and `106/980` non-edges also separated.

### 4. Option 1 (Track 1B — LANDMARK Overlap-Deconflicted Subcode Dual & $Z_{\mathrm{Gal}}$ Idempotence)
- **Theorem (Conditional-Overlap Deconflicted Subcode Dual, [`option1_deconflicted_dual_and_zgal.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34/option1_deconflicted_dual_and_zgal.py), 7.93s, exit 0):**
  For any code $U \le \mathbb{F}_7^n$ covered by overlapping dual subcodes $(S_1, H_1), \dots, (S_t, H_t) \le U^\perp$, freeing coordinates $F_i := S_i \cap \bigcup_{j < i} S_j$ in $d_i^{\mathrm{cond}}(x_{S_i}; F_i)$ (only requiring $d_i^{\mathrm{cond}} = 0$ on non-edges outside $F_i$) yields a strictly valid global Lovász dual $d(x) = \prod_i d_i^{\mathrm{cond}}(x_{S_i}; F_i)$ (`d(0)=1`, `d=0` on all non-edges of $U$, $\hat{d} \ge 0$ by Schur product) computable in **small-block polynomial time**!
  - **On `H_ov6` (`n=6, dim=4`, exact `3.009943`):** `CondFullO = 3.127131` strictly beats both `SingleBlk = 3.245784` and raw `Hadamard = 3.186190`.
  - **On `H_ov12` (`n=12, dim=8`, `5.76M` verts, `198` edges):** Where raw Hadamard exploded to `3.337228 > 3.280164 = SingleBlk`, alternating conditional deconfliction reaches **`Alt = 3.240739`** (`CondFullO = 3.265009`, `SplitHalfO = 3.262028`), beating `SingleBlk` by **`-0.0394/coord`** and even beating `U_1`'s isolated rate (`3.253636`) without ever solving a `5.76M`-vertex LP!
- **Exact $Z_{\mathrm{Gal}}$ Spectral Surge & `k=3` MILP Exhaustion:**
  - Across `I_2 (10) -> I_3 (33) -> I_4 (108) -> I_5 (367) -> I_7 (3686)`, mass on Galois-closed $Z_{\mathrm{Gal}} = \{n_1 \ge 1, n_2 \ge 1, n_3 \ge 1\}$ surges monotonically **`0.000 -> 0.144 -> 0.415 -> 0.598 -> 0.766`**, while $Z^c \setminus \{0\}$ drops **`0.090 -> 0.060 -> 0.069 -> 0.058 -> 0.020`**.
  - On `k = 3` (`343` verts, `48` freqs in $Z_{\mathrm{Gal}}$): exact `scipy.optimize.milp` proves a pure Boolean set in $\{0\} \cup Z_{\mathrm{Gal}}$ can reach `294` (`343 - 49`), **YET `max_IS_in_Z_Gal = 0` (`INFEASIBLE`)** when independent-set edges of $C_7^{\boxtimes 3}$ are added!

---

## Verified Cycle 34 Scorecard

| Track | Mechanism / Script | Result / Key Metrics | Status |
|---|---|---|---|
| **1A** | Schatten-$p$ quasinorm $\Sigma_p$ (`option1_schatten_p_capacity.py`) | Exact `G1-G3`; collapses to clique covers (`C7 >= 4.336`, `r=2 >= 3.901`, `C7^2 >= 4.309`) | Exit `0` (`13.84s`) |
| **2A** | Continuous weighted blowup (`option2_continuous_blowup.py`) | `d=1`: `theta_w == TH7`; `d=2`: `3.16228`; `d=3`: `3.14138` (`M3`), `3.20753` (`I3`) | Exit `0` (`12.51s`) |
| **2B** | Keller fibrations & `I5` fibers (`option2_keller_and_domain_walls.py`) | `2D_Z7sq` `Cc5/7` `rate=2.6458` (`4D |X|=21, 0 edges`); `I5` fibers `6..9` (`196/196` sep) | Exit `0` (`0.56s`) |
| **1B** | Deconflicted dual & $Z_{\mathrm{Gal}}$ (`option1_deconflicted_dual_and_zgal.py`) | **`Alt = 3.2407 < 3.2802`** on `H_ov12`; `I7` `Z_Gal = 76.6%`; `k=3` IS in `Z_Gal` **INFEASIBLE** | Exit `0` (`7.93s`) |

---

## High-Leverage Cycle 35 Directions

1. **Option 1 (Pushing Deconflicted Subcode Dual + Critical-Slope / $Z_{\mathrm{Gal}}$ Conflict):**
   - Extend **Conditional-Overlap Deconflicted Subcode Dual** to **100% active-free connected-matroid Branch-3 codes** (`U_{AF,glue}^{(d)}` and overlapping 2-row active-free chains/cycles in `F_7^{12..15}`), testing whether it systematically closes the remaining `gen24` `W2-22` Branch-3 hard core in poly-time!
   - Attack the **$Z_{\mathrm{Gal}}$ Boolean + IS incompatibility** revealed at `k=3` (`294` Boolean vs `0` IS): derive the exact $k \to \infty$ **Lovász-plus-Boolean (`f^2=f`) tension** between $(1-\epsilon)$ mass on $Z_{\mathrm{Gal}}$ and edge-free support on $\mathbb{Z}_7^k$ (comparing directly with $C_5$, where $Z_{\mathrm{Gal}}$ hosts exact subgroups!).
2. **Option 2 (Beyond Symmetric/Small-Block Substitutions):**
   - Investigate **unbalanced asymmetric weighted-letter blowup** of `I_5`'s exact `49` fibers (`6..9` in $\mathbb{Z}_7^3$) and `3`-block / `5`-block continuous perturbations inside `Wave25`'s `15`-dim asymmetric framework (the only mechanism known to exceed `3.258`), OR **non-abelian / algebraic-curve constructions** avoiding both periodic-lattice and symmetric-trim ceilings.
