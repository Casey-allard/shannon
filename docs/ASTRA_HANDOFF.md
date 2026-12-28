# Gemini handoff for Shannon C7, annotated by Codex

**Prepared:** 2026-12-27 · **Repository:** `Casey-allard/shannon` · **Primary target:** $\Theta(C_7)$

> The [research board](RESEARCH_BOARD.md) assigns work and records current decisions. Read it with the [live state](../memory/WORKING_STATE.md). This handoff is historical.

---

## 1. Mission & Exact Ground-Truth Corridor

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

| Bound | Exact Value | Verification / Source |
|---|---|---|
| **Lean 4 pure-kernel lower** | `3.258840066218353` | [`ShannonC7/Main.lean`](../ShannonC7/Main.lean) (`74` files, `20,010` theorems, `0 sorry`) |
| **`d = 700` `C23` lower checkpoint** | `3.2588407547461085` | Verified row-dependent substitution (`Cycle24A`: `3.258840754748926697…`) |
| **Conditional external target** | `3.25885212577686563` | [Proposition 4](https://arxiv.org/pdf/2612.33533#page=4) requires the counting estimate in (3). We have not verified this hypothesis. |
| **Lovász theta upper** | **`3.3176672073940954`** | $\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ ([`ShannonC7/LovaszC7.lean`](../ShannonC7/LovaszC7.lean), `vt(Cbar_7) = 2.109916264174742...`, `u_1 = 0.5549581320873712`, log-gap **`0.0178903522`**) |

- **Status:** **Both** $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **strictly open**.
- **Goal:** Solve the exact asymptotic $\Theta(C_7)$ — ideally via a breakthrough structural proof (contradiction/upper bound strictly below $\vartheta(C_7)$ or genuine equality proof). Do **not** retreat into easy finite-power lower-bound trophy chasing (`<= C23`) unless explicitly requested.

---

## 2. Canonical Historical Arc (Through 2026-12-27)

### Act I — Lower Bounds, Pure-Kernel Lean 4, & The Galois / Non-Perron Barrier
- **Classical powers $\alpha(C_7^{\boxtimes d})$:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753` (Lean-certified where recorded).
- **Lean 4 fortress (`ShannonC7/`, read-only):** Formalized $\vartheta(C_7)$, cubic minimal polynomial, non-Perron barrier, the Stage 23 prototype separately treats fractional Haemers `7/2`, and the `3.258840066218353` lower bound (`0 sorry`).
- **Why $C_7$ is fundamentally different from $C_3, C_5, C_9$ (`NonPerronBarrier.lean`, `CubicBounds.lean`, `R7/R8/R8'` in [`docs/BREAKTHROUGHS.md`](BREAKTHROUGHS.md)):**
  - $\vartheta(C_7)$ satisfies $y^3 + 7y^2 - 49y + 49 = 0$, with roots $\vartheta_7 \approx 3.317667$, **positive conjugate $\sigma(\vartheta_7) \approx +1.274127 \in (0, \vartheta_7)$**, and dominant negative root $\theta_3 \approx -11.591794$.
  - **Theorem `R7/R8/R8'` (written proof):** No finite nonnegative transfer matrix, finite-state automaton, periodic power code, or finite family admitting the required common positive embedding of vertex-transitive $\vartheta$-tight relations can certify $\Theta(C_7) = \vartheta(C_7)$. Among odd cycles, only $C_3, C_5, C_9$ are Galois-silent (zero conjugates in $(0, \vartheta)$); $C_7, C_{11}, C_{13}, \dots$ are all forced into infinite-dimensional / aperiodic ($S$-adic, JSR, or non-$\vartheta$-tight) territory on **both** the upper and equality sides.

### Act II — The 51-Bucket Master Obstruction Atlas (Why Classical Upper Bounds Collapse)
Query all 51 buckets via `python3 -B scripts/atlas_query.py --search "<primitives>"` (concept map: [`docs/MATHEMATICAL_ATLAS.md`](MATHEMATICAL_ATLAS.md); machine-readable: [`docs/OBSTRUCTION_MATRIX.json`](OBSTRUCTION_MATRIX.json)). Every classical "one-matrix / one-cone / one-rank" upper bound is sealed inside a **Five-Part Structural Vise**:

1. **Submodular Rank Lock (Bucket 16, 46):** Haemers / fractional Haemers / noncommutative $\mathrm{II}_1$-factor minrank satisfies $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7)$ over every field, division ring, and $\mathrm{II}_1$ factor. (Same lock kills Schatten-$p$ quasi-norms and signed/MPS diagonal slices, Buckets 23, 30.)
2. **Sub/Super-PSD Sandwich & Kronecker-COP Obstruction (Bucket 38; Cycle 24 `Thm B24.2`; Chunk 1 `Beta-InverseCone`):**
   - For any matrix cone $K_n$: $CP_n \subseteq K_n \subseteq S_+^n$ with $\phi_K(C_7) < \vartheta(C_7)$ forces $\phi_K(C_7)\phi_K(\overline{C_7}) < 7$ (violates ComplementDuality / `W32.3`); $S_+^n \subseteq K_n$ forces $\phi_K(C_7) \ge \vartheta(C_7)$.
   - `S_{+,k}` collapses for all $k = 2..7$; Horn/Parrilo/indefinite copositive cones fail `K_7 ⊗ K_7` closure (`COP_7 ⊗ COP_7 ⊄ COP_49`). Any surviving 2-leg incomparable cone must obey **mixed-tensor closure** $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$.
3. **Universal Positive-Map Factorization (Bucket 39):** For **every finite family** $\mathcal{P} = \{\Phi_j\}$ of positive maps (including non-unital, non-CP, indecomposable Choi, `PPT*`, `R_k*`) and Hermitian $D \succ 0, W \succeq 0$ ($W \ne 0$), $\phi_{\mathcal{P};D,W}(G) = c_{\mathcal{P}}(D,W)\cdot\vartheta(G)$ identically for all $G$.
4. **Graph-Poset Pinch (Buckets 37, 43):**
   - $P_6 \equiv \overline{H_8} \Leftrightarrow \overline{K_3} = 3$ pins $\phi(P_6) = \phi(\overline{H_8}) = 3.0$.
   - $H_8 = \overline{\mathrm{Paley}(17)}[S_8] \le C_7$ ($S_8 = \{0,1,3,4,5,8,13,16\}$) has Lovász value **`3.301694342465`** (`+0.042854` above $\Theta_{\mathrm{LB}}$), followed by $H_9, H_{12b}, H_{12} \le C_7$ (`3.313539, 3.314723`).
   - On $C_7 \boxtimes \overline{C_7}$, all `11,907` non-diagonal max ISs are redundant on $\operatorname{STAB}(C_7)^\circ \times \operatorname{QSTAB}(C_7)$; only the `14` diagonals cut, enforcing the **`W32.3` Complement-Sacrifice Window** $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$.
5. **Moment, Fourier, & Entropy Seals (Buckets 25–27, 41–42, 44–45, 50–51; Conv 11 `T4-KILL-1`; Moves 92–94):**
   - `w3+w5` combined 2-point LP is **proved collapsed** in exact $\mathbb{Q}(\rho)$ for all $d \ge 4$ (`Alpha-Audit`).
   - `IDel` / `IDel_k` (Bucket 51, Moves 14–24) collapses for fixed $k \le 7$.
   - `R_full` ($n=6$), `R_J` ($n=6$), `R_2` ($n=12$), Gibbs-CE, SDPI, and linear $\mathbb{F}_2$ recurrence all failed on exact hitting-plane crystals (Bucket 45).
   - **Conv 11 `T4-KILL-1`:** At $s = u_1$, every $\eta > 0$ / $\beta > 0$ proxy (`Phi_Sh`, `psi_n`, `Phi_{R_alpha}`, `psi_k^{Q_H^+}`) collapses to `0` on uniform random subsets.
   - **Moves 92–94 ($C_5^4$ switched census):** Chiral bispectrum (`2,180/2,330` switched $C_5^4$ 25-ISs are chiral with `max = 0.1436 > 5×C_7^4`), `max|F|^2/M^2 == 1` alone, magnetic circulant inertia, naive Alon–Tarsi, and single-mode $\tau_7 = 0.692021$ are all dead. What still separates all $C_5^{2k}$ codes from $C_7^n$: universal $v_1 \equiv v_2 \equiv 1$ (`S_{2col}`), low additive energy (`E/M^2 = 4.49` vs `21.43–258.06`), and `W_+` positive bias (`0.500 → 0.756`).

### Act III — Quantum and moment results
1. **S2 remains open.** [Move 95](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md) reports numerical evidence. Even exact feasibility at 505 on the cube would give a relaxed root between 7 and 9. It would leave sub-theta behavior possible.
2. **Seam `S5(b)` — CERTIFIED (`2026-12-27`):**
   - Homogeneous congruence rescaling $\tilde{A}_a := A_a / p$ ($\tilde{p} = 1$, zero scalar inequalities) resolved the Dec 20 $p^3$ numerical illusion and produced exact rational, purely real symmetric Farkas duals certifying **unrestricted** $\alpha^*(C_7^2) = 10$ ([`C7^2`](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md), `F = -0.19999506`, `388/388` exact zero) and $\alpha^*(C_7^3) \le 35 < 36$ ([`C7^3`](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md), `F = -0.199999998640`, `2,267/2,267` exact zero, AST-verified zero-matmul stdlib verifier). Non-asymptotic (since $\alpha^*$ is supermultiplicative).
3. **Seam `S5(a)` / Bucket 44 — CLOSED (`PROVED`, `2026-12-27`):**
   - [`2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md) proved full two-sided $M_{\bar{0}} = M_1 - M_0 \succ 0$ and all 8 Boolean 3-point inequalities for **all $d \ge 1$** on Alpha-Audit's closed-form $S_3$-symmetric pseudo-moment lift on both $C_7$ and $C_5$, establishing:
     $$\vartheta_3^{S_3}(C_7^{\boxtimes d}) \ge \beta_7\,\vartheta(C_7)^d \quad (\beta_7 = 0.591009048506\ldots), \qquad \vartheta_3^{S_3}(C_5^{\boxtimes d}) \ge \beta_5\,5^{d/2} \quad (\beta_5 = 0.723606797750\ldots).$$
   - Certified with zero float trust and zero matmul: exact $\mathbb{Q}(\rho)/\mathbb{Q}(\phi)$ Schur identity (`0/1`), 110-digit monotone all-$d \ge 4$ bound (`L_mono(4) >= +0.049513` on $C_7$, `>= +0.109813` on $C_5$), and exact Python-`int` Cholesky+Gershgorin on `d = 1, 2, 3`. Independently verified (`OVERALL: PASS`, including `G_27` calibration showing `1 - shat_1 = -2.0` breaks the lift at `d = 2`).

---

## 3. Open questions and assignments

| Seam | Branch | Exact Unresolved Problem | Latest Diagnostics (2026-12-27) | Next Required Work |
|---|---|---|---|---|
| **`S1`** | Upper | Uniform entropy floor on a fixed interval above $u_1$ for global minimizers | Exact-face $R_\varphi$ needs a uniform transfer. Random sets defeat the old slack proxies. | [Interval analysis](RESEARCH_BOARD.md) |
| **`S2`** | Relaxation | Three-color tracial asymptotics | The M95 product example checks one PSD block. | Require full product and asymptotic arguments before using this route. |
| **`S3`** | Upper ($\Theta < \vartheta$) | Construct a **globally valid** $\boxtimes$-submultiplicative functional or convex-corner family escaping Buckets `16 + 38 + 39` **simultaneously** (non-submodular, incomparable with $S_+^n$ / mixed-tensor closed $K_m^* \otimes CP_n \subseteq K_{mn}^*$, non-finite-positive-map). | Both `L_p` Motzkin–Straus (`p=0.5..1.25`) and multiplicative **3-tensor MS** `[(I+sA)_{ij}(I+sA)_{jk}(I+sA)_{ik}]` were cleanly refuted (`s* = sqrt(2/3)` calibrates `C_5 = sqrt(5)` but violates submultiplicativity: `s=0.90` gives `C_5=2.0789, C_5^2=5.0000`, and uniform `C_7` at `s*` gives `7/sqrt(5) = 3.1305 < sqrt(10)`). | Invent genuinely non-conic / infinite-dimensional / asymptotic-trace functionals or mixed-tensor-closed subcones of `COP` inside the non-self-polar pyramid-cap window `r_7 ∈ (0.301417, 0.306858]`. Immediately run [`scripts/calibration_suite.py`](../scripts/calibration_suite.py) (`W32.3`, `C_5`, `C_5^4` keyed-flat, `G_27 <= 7 < 9`). Check $P_6$ and $H_8$ separately. Monotonicity gives $\Phi(H_8)\le\Phi(C_7)$, with $\vartheta(H_8)\approx3.301694$ only for the theta comparison. |
| **`S4`** | Equality ($\Theta = \vartheta$) | $Q_H = C_7^{\boxtimes 3}/\langle(1,2,3)\rangle$ (`49v`, $\alpha(Q_H) = 4$, $\alpha(Q_H^2) = 21$, $\vartheta(Q_H) = \vartheta(C_7)^3/7 = 5.21675475$). **Strictly one-way:** $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (the converse has not been established here). | Coset-averaging $W_{u_1}(C_7)^{\otimes 3}$ over $\langle(1,2,3)\rangle$ reproduces exact $\vartheta(Q_H) = 5.2167547527$ (`corank = 33`, 3 anisotropic edge weights `[u_1^3, u_1^2, u_1]`), explaining why equal-weight Hoffman gave `9.686066`. | Attack $\Theta(Q_H)$ from **both** sides (higher powers / aperiodic $S$-adic / JSR constructions below, and non-$\vartheta$ upper bounds above to test if the $Q_H$ equality route is alive or sealed). |
| **`S6`** | Mixed kernels and weighted types | Proportional rank, or the weighted pentagon question | An upper bound on $H_6[w]$ forces a gap on $P^*$ at the D2 threshold. The converse does not follow. | Preserve the direction of [D2](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_dual_prover.md). |

*(Starter paths for every seam: `python3 -B scripts/atlas_query.py --open-seams` and [`docs/SYNTHESIS_PLAYBOOK.md`](SYNTHESIS_PLAYBOOK.md).)*

---

## 4. Non-Negotiable Operational Laws & Astra Day-1 Boot Protocol

### Rules (From `AGENTS.md` — Always in Force)
1. **Prior Art First (Before Every Idea):** Run **both** `python3 -B scripts/atlas_query.py --search "<primitives>"` and `python3 -B scripts/archive_search.py "<concepts>"` and state in one sentence *which closed bucket and hidden assumption* a new attempt breaks.
2. **Calibration Compass:** Every new bound/claim must pass [`scripts/calibration_suite.py`](../scripts/calibration_suite.py) (`W32.3`, `C_5`, `C_5^4` nonlinear keyed-flat, `G_27 <= 7 < 9`). Check $P_6$ and $H_8$ separately. Monotonicity gives $\Phi(H_8)\le\Phi(C_7)$, with $\vartheta(H_8)\approx3.301694$ only for the theta comparison.
3. **ZERO-MATMUL Law:** Zero `@`, `np.dot`, `np.matmul`, `np.einsum`, `tensordot`, `kron`, or dense BLAS GEMM in custom compute/verification code. Use balanced-ternary bitplanes (`&`, `^`, `.bit_count()`), `uint8 Z/256Z`, 1D coordinate-wise stencils, bitsets, and exact `Fraction`/`int`. **Remote `wick` (`/home/callard/shannon`): ZERO matmul** (ternary bitshifts + XOR + popcount + `uint8 Z/256Z` ONLY).
4. **Local macOS Hygiene:** `CUDA_VISIBLE_DEVICES=""`, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`), zero multiprocessing, `PYTHONDONTWRITEBYTECODE=1 python3 -B`, keep `scratch/` clean and delete compiled binaries before commits.
5. **Protected Read-Only Paths:** Never touch `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or any campaign marked `read-only` in `research/campaigns.json` without explicit authorization.
6. **Culture & Discipline:** Zero arbitrary time/size/line limits, zero blocking gates, zero quit talk, zero defensiveness (acknowledge mistakes in one plain sentence and fix immediately), zero silent retreats into `<= C23` finite-power trophy chasing. Label every claim honestly (`proved (Lean)`, `proved (written)`, `computer-assisted (exact)`, `numerical`, `refuted`, `conjecture`).
7. **3-Stage Funnel:** Stage-2 probes go in temporary scratch (0 repo files) until a breakthrough clears the Calibration Compass and earns Stage-3 promotion into `research/08_open_exploration/<YYYY-MM-DD>_<slug>/` via `scripts/research_index.py --new`.

### Astra Day-1 Boot Commands
```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_health.py
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/research_index.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/calibration_suite.py --selftest
```
