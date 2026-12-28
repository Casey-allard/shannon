# Canonical Project Handoff & Historical Debrief for Astra — `Casey-allard/shannon`

**Prepared:** 2026-12-27 · **Repository:** `Casey-allard/shannon` · **Primary target:** $\Theta(C_7)$

> Read this document on Turn 1, then read [`memory/WORKING_STATE.md`](../memory/WORKING_STATE.md) (`< 6 KB`). Do **not** load giant chronological logs (`docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `memory/archive/*`) wholesale — query [`scripts/atlas_query.py`](../scripts/atlas_query.py) and [`scripts/archive_search.py`](../scripts/archive_search.py) instead.

---

## 1. Mission & Exact Ground-Truth Corridor

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

| Bound | Exact Value | Verification / Source |
|---|---|---|
| **Lean 4 pure-kernel lower** | `3.258840066218353` | [`ShannonC7/Main.lean`](../ShannonC7/Main.lean) (`74` files, `20,010` theorems, `0 sorry`) |
| **`d = 700` `C23` lower checkpoint** | `3.2588407547461085` | Verified row-dependent substitution (`Cycle24A`: `3.2588407547489267`) |
| **External public lower record** | `3.25885212577686563` | `arXiv:2612.33533` (not re-audited in-repo; reference only) |
| **Lovász theta upper** | **`3.3176672073940954`** | $\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ ([`ShannonC7/LovaszC7.lean`](../ShannonC7/LovaszC7.lean), `vt(Cbar_7) = 2.109916264437976...`, `u_1 = 0.5549581320873712`, log-gap **`0.0178903522`**) |

- **Status:** **Both** $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **strictly open**.
- **Goal:** Solve the exact asymptotic $\Theta(C_7)$ — ideally via a breakthrough structural proof (contradiction/upper bound strictly below $\vartheta(C_7)$ or genuine equality proof). Do **not** retreat into easy finite-power lower-bound trophy chasing (`<= C23`) unless explicitly requested.

---

## 2. Canonical Historical Arc (Through 2026-12-27)

### Act I — Lower Bounds, Pure-Kernel Lean 4, & The Galois / Non-Perron Barrier
- **Classical powers $\alpha(C_7^{\boxtimes d})$:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753` (Lean-certified where recorded).
- **Lean 4 fortress (`ShannonC7/`, read-only):** Formalized $\vartheta(C_7)$, cubic minimal polynomial, non-Perron barrier, fractional Haemers `7/2`, and the `3.258840066218353` lower bound (`0 sorry`).
- **Why $C_7$ is fundamentally different from $C_3, C_5, C_9$ (`NonPerronBarrier.lean`, `CubicBounds.lean`, `R7/R8/R8'` in [`docs/BREAKTHROUGHS.md`](BREAKTHROUGHS.md)):**
  - $\vartheta(C_7)$ satisfies $y^3 + 7y^2 - 49y + 49 = 0$, with roots $\vartheta_7 \approx 3.317667$, **positive conjugate $\sigma(\vartheta_7) \approx +1.274127 \in (0, \vartheta_7)$**, and dominant negative root $\theta_3 \approx -11.591794$.
  - **Theorem `R7/R8/R8'` (written proof):** No finite nonnegative transfer matrix, finite-state automaton, periodic power code, or finite family of vertex-transitive $\vartheta$-tight relations can certify $\Theta(C_7) = \vartheta(C_7)$. Among odd cycles, only $C_3, C_5, C_9$ are Galois-silent (zero conjugates in $(0, \vartheta)$); $C_7, C_{11}, C_{13}, \dots$ are all forced into infinite-dimensional / aperiodic ($S$-adic, JSR, or non-$\vartheta$-tight) territory on **both** the upper and equality sides.

### Act II — The 51-Bucket Master Obstruction Atlas (Why Classical Upper Bounds Collapse)
Query all 51 buckets via `python3 -B scripts/atlas_query.py --search "<primitives>"` (concept map: [`docs/MATHEMATICAL_ATLAS.md`](MATHEMATICAL_ATLAS.md); machine-readable: [`docs/OBSTRUCTION_MATRIX.json`](OBSTRUCTION_MATRIX.json)). Every classical "one-matrix / one-cone / one-rank" upper bound is sealed inside a **Five-Part Structural Vise**:

1. **Submodular Rank Lock (Bucket 16, 46):** Haemers / fractional Haemers / noncommutative $\mathrm{II}_1$-factor minrank satisfies $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7)$ over every field, division ring, and $\mathrm{II}_1$ factor. (Same lock kills Schatten-$p$ quasi-norms and signed/MPS diagonal slices, Buckets 23, 30.)
2. **Sub/Super-PSD Sandwich & Kronecker-COP Obstruction (Bucket 38; Cycle 24 `Thm B24.2`; Chunk 1 `Beta-InverseCone`):**
   - For any matrix cone $K_n$: $CP_n \subseteq K_n \subseteq S_+^n$ with $\phi_K(C_7) < \vartheta(C_7)$ forces $\phi_K(C_7)\phi_K(\overline{C_7}) < 7$ (violates ComplementDuality / `W32.3`); $S_+^n \subseteq K_n$ forces $\phi_K(C_7) \ge \vartheta(C_7)$.
   - `S_{+,k}` collapses for all $k = 2..7$; Horn/Parrilo/indefinite copositive cones fail `K_7 ⊗ K_7` closure (`COP_7 ⊗ COP_7 ⊄ COP_49`). Any surviving 2-leg incomparable cone must obey **mixed-tensor closure** $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$.
3. **Universal Positive-Map Factorization (Bucket 39):** For **every finite family** $\mathcal{P} = \{\Phi_j\}$ of positive maps (including non-unital, non-CP, indecomposable Choi, `PPT*`, `R_k*`) and Hermitian $D \succ 0, W \succeq 0$ ($W \ne 0$), $\phi_{\mathcal{P};D,W}(G) = c_{\mathcal{P}}(D,W)\cdot\vartheta(G)$ identically for all $G$.
4. **Graph-Poset Pinch (Buckets 37, 43):**
   - $P_6 \equiv \overline{H_8} \Leftrightarrow \overline{K_3} = 3$ pins $\phi(P_6) = \phi(\overline{H_8}) = 3.0$.
   - $H_8 = \overline{\mathrm{Paley}(17)}[S_8] \le C_7$ ($S_8 = \{0,1,3,4,5,8,13,16\}$) pinches from below at **`3.301694342465`** (`+0.042854` above $\Theta_{\mathrm{LB}}$), followed by $H_9, H_{12b}, H_{12} \le C_7$ (`3.313539, 3.314723`).
   - On $C_7 \boxtimes \overline{C_7}$, all `11,907` non-diagonal max ISs are redundant on $\operatorname{STAB}(C_7)^\circ \times \operatorname{QSTAB}(C_7)$; only the `14` diagonals cut, enforcing the **`W32.3` Complement-Sacrifice Window** $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$.
5. **Moment, Fourier, & Entropy Seals (Buckets 25–27, 41–42, 44–45, 50–51; Conv 11 `T4-KILL-1`; Moves 92–94):**
   - `w3+w5` combined 2-point LP is **proved collapsed** in exact $\mathbb{Q}(\rho)$ for all $d \ge 4$ (`Alpha-Audit`).
   - `IDel` / `IDel_k` (Bucket 51, Moves 14–24) collapses for fixed $k \le 7$.
   - `R_full` ($n=6$), `R_J` ($n=6$), `R_2` ($n=12$), Gibbs-CE, SDPI, and linear $\mathbb{F}_2$ recurrence all failed on exact hitting-plane crystals (Bucket 45).
   - **Conv 11 `T4-KILL-1`:** At $s = u_1$, every $\eta > 0$ / $\beta > 0$ proxy (`Phi_Sh`, `psi_n`, `Phi_{R_alpha}`, `psi_k^{Q_H^+}`) collapses to `0` on uniform random subsets.
   - **Moves 92–94 ($C_5^4$ switched census):** Chiral bispectrum (`2,180/2,330` switched $C_5^4$ 25-ISs are chiral with `max = 0.1436 > 5×C_7^4`), `max|F|^2/M^2 == 1` alone, magnetic circulant inertia, naive Alon–Tarsi, and single-mode $\tau_7 = 0.692021$ are all dead. What still separates all $C_5^{2k}$ codes from $C_7^n$: universal $v_1 \equiv v_2 \equiv 1$ (`S_{2col}`), low additive energy (`E/M^2 = 4.49` vs `21.43–258.06`), and `W_+` positive bias (`0.500 → 0.756`).

### Act III — December 2026 Quantum & Moment Closeouts (Closing `[S2]` and `[S5]`)
Two of the six original seams are now definitively resolved:
1. **Seam `[S2]` — REFUTED ON $G_{27}$ (Move 95, `2026-12-27`):**
   - [`2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift`](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md) proved supermultiplicativity $k^*(G \boxtimes H) \ge k^*(G)k^*(H)$ (`Thm 95-1`), refuted synchronous 3-color tracial NPA-2 asymptotically on $G_{27}$ (`k*(G_27^3) >= 505 → 7.963374 > 7 = Theta(G_27)`, `Thm 95-2`), and gave `k*(C_7^3) >= 35.24 → 3.278526 > C23` (`Thm 95-3`). Finite-$d$ exact-$\mathbb{Q}$ certificates (`alpha_qc(C_7^2)=10`, `alpha_qc(C_7^3)<=35`) remain valid.
2. **Seam `[S5](b)` — CERTIFIED (`2026-12-27`):**
   - Homogeneous congruence rescaling $\tilde{A}_a := A_a / p$ ($\tilde{p} = 1$, zero scalar inequalities) resolved the Dec 20 $p^3$ numerical illusion and produced exact rational, purely real symmetric Farkas duals certifying **unrestricted** $\alpha^*(C_7^2) = 10$ ([`C7^2`](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md), `F = -0.19999506`, `388/388` exact zero) and $\alpha^*(C_7^3) \le 35 < 36$ ([`C7^3`](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md), `F = -0.199999998640`, `2,267/2,267` exact zero, AST-verified zero-matmul stdlib verifier). Non-asymptotic (since $\alpha^*$ is supermultiplicative).
3. **Seam `[S5](a)` / Bucket 44 — CLOSED (`PROVED`, `2026-12-27`):**
   - [`2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md) proved full two-sided $M_{\bar{0}} = M_1 - M_0 \succ 0$ and all 8 Boolean 3-point inequalities for **all $d \ge 1$** on Alpha-Audit's closed-form $S_3$-symmetric pseudo-moment lift on both $C_7$ and $C_5$, establishing:
     $$\vartheta_3^{S_3}(C_7^{\boxtimes d}) \ge \beta_7\,\vartheta(C_7)^d \quad (\beta_7 = 0.591009048506\ldots), \qquad \vartheta_3^{S_3}(C_5^{\boxtimes d}) \ge \beta_5\,5^{d/2} \quad (\beta_5 = 0.723606797750\ldots).$$
   - Certified with zero float trust and zero matmul: exact $\mathbb{Q}(\rho)/\mathbb{Q}(\phi)$ Schur identity (`0/1`), 110-digit monotone all-$d \ge 4$ bound (`L_mono(4) >= +0.049513` on $C_7$, `>= +0.109814` on $C_5$), and exact Python-`int` Cholesky+Gershgorin on `d = 1, 2, 3`. Independently verified (`OVERALL: PASS`, including `G_27` calibration showing `1 - shat_1 = -2.0` breaks the lift at `d = 2`).

---

## 3. The Exact 4 Remaining Open Seams (`S1`, `S3`, `S4`, `S6`) & Required Work

| Seam | Branch | Exact Unresolved Problem | Latest Diagnostics (2026-12-27) | Next Required Work |
|---|---|---|---|---|
| **`S1`** | Upper ($\Theta < \vartheta$) | On $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$, prove either: (1) $H(p) - n\ln\vartheta \ge cn$ **with uniform-in-$n$ equicontinuity at $\eta = 0^+$**; (2) exact $\eta = 0$ **$R_\varphi(p) \ge cn$** (sole surviving positive entropy relaxation); or (3) a random-set-immune $s \in (u_1, 0.6]$ inequality (e.g., `C1`/`SP`). | Exact $O(n\cdot 7^r)$ syndrome DP (`z_err <= 1.9e-15`) confirms individual `3-support` steps can dip negative (`n12_B` step 3: `−0.02455`), but **0 non-positive $R_\varphi$ found** across `n6_K, n6_Kstar, n12_A, n12_B` + 8 random `n=6` hitting planes under asymmetric multi-coset tilts (`min_fwd == single_coset_0` on all 12; `n12_A`: `0.631184`, reversal-avg `0.701355`). Also positive on uniform `s ∈ {0.56, 0.58, 0.60}`. | Either construct an explicit $p \in \mathcal{P}_n$ with $R_\varphi(p) \le 0$ (refuting (2), e.g., high-`|S(K)|` `n >= 21` structures where `R_φ/n` already fell to `0.04508`), **or** prove an all-$n$ lower bound on $R_\varphi$ / $T2\text{-}1$ $R_{\mathrm{conv}\text{-}J}$ / $s \in (u_1, 0.6]$ `C1`/`SP`. Remember: exact $\eta=0$ alone does not move $\Theta$ without uniform $\eta = 0^+$ stability. |
| **`S3`** | Upper ($\Theta < \vartheta$) | Construct a **globally valid** $\boxtimes$-submultiplicative functional or convex-corner family escaping Buckets `16 + 38 + 39` **simultaneously** (non-submodular, incomparable with $S_+^n$ / mixed-tensor closed $K_m^* \otimes CP_n \subseteq K_{mn}^*$, non-finite-positive-map). | Both `L_p` Motzkin–Straus (`p=0.5..1.25`) and multiplicative **3-tensor MS** `[(I+sA)_{ij}(I+sA)_{jk}(I+sA)_{ik}]` were cleanly refuted (`s* = sqrt(2/3)` calibrates `C_5 = sqrt(5)` but violates submultiplicativity: `s=0.90` gives `C_5=2.0789, C_5^2=5.0000`, and uniform `C_7` at `s*` gives `7/sqrt(5) = 3.1305 < sqrt(10)`). | Invent genuinely non-conic / infinite-dimensional / asymptotic-trace functionals or mixed-tensor-closed subcones of `COP` inside the non-self-polar pyramid-cap window `r_7 ∈ (0.301417, 0.306858]`. Immediately run [`scripts/calibration_suite.py`](../scripts/calibration_suite.py) (`W32.3`, `C_5`, `C_5^4` keyed-flat, `G_27 <= 7 < 9`, `P_6 = 3`, `H_8 = 3.301694`). |
| **`S4`** | Equality ($\Theta = \vartheta$) | $Q_H = C_7^{\boxtimes 3}/\langle(1,2,3)\rangle$ (`49v`, $\alpha(Q_H) = 4$, $\alpha(Q_H^2) = 21$, $\vartheta(Q_H) = \vartheta(C_7)^3/7 = 5.21675475$). **Strictly one-way:** $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (the converse is false). | Coset-averaging $W_{u_1}(C_7)^{\otimes 3}$ over $\langle(1,2,3)\rangle$ reproduces exact $\vartheta(Q_H) = 5.2167547527$ (`corank = 33`, 3 anisotropic edge weights `[u_1^3, u_1^2, u_1]`), explaining why equal-weight Hoffman gave `9.686066`. | Attack $\Theta(Q_H)$ from **both** sides (higher powers / aperiodic $S$-adic / JSR constructions below, and non-$\vartheta$ upper bounds above to test if the $Q_H$ equality route is alive or sealed). |
| **`S6`** | Upper (Non-Conic / Type) | **Track M:** Proportional-rank mixed kernel $M_{d,k} = W_{u_1}^{\otimes(d-k)} \otimes W_1^{\otimes k}$ ($k/d \to \theta$). **Track W:** Weighted $C_5$ fixed-type strictness $C(C_5, P) < \lambda(C_5, P)$ for non-uniform full-support $P$ (note: Step 19 `Thm D2` links $P^* = C_5[359,19,8,8,348]$ to $H_6$, so equality implies $\Theta(C_7) \ge 3.2589102 > \mathrm{C23}$ while strict seals $H_6$ and yields a non-$\vartheta$ Vrana point on $C_5[q]$, **not** directly $\Theta(C_7) < \vartheta(C_7)$). | Product-seeded Track M on $C_7$ snaps to `d=2` products for $k \le 2$ (`m_{3,1}=m_{4,1}=1.066803`, `m_{3,2}=m_{4,2}=1.100692`, `m_{4,4}=1.211522`), so fixed-$k$ `ln/d → 0`. Weighted $C_5$ `W_opt` (`diag = 1/q_i`) has `corank = 3` on `q_unif`, `q_sym_41114`, and `q_canon_Pstar` (`vt_w = 367.5885577399`); exact bitset $\alpha(C_5^d[T_P^d])/e^{d\lambda}$ holds `0.75 → 0.741 → 0.733` on 3-symbol path `P_3` (`d=4,6,7`). | **Track M:** Focus strictly on **proportional** $\theta = k/d \in (0, 1)$ beyond $d = 4$, not fixed $k \le 2$. **Track W:** Build an asymptotic/type-restricted upper bound calibrating `C_5 = sqrt(5)` exactly (not fractional Haemers `5/2` and not finite-$d$ `k^*(G^2)`), targeting non-uniform full-support $P$ (or `P^*`). |

*(Starter paths for every seam: `python3 -B scripts/atlas_query.py --open-seams` and [`docs/SYNTHESIS_PLAYBOOK.md`](SYNTHESIS_PLAYBOOK.md).)*

---

## 4. Non-Negotiable Operational Laws & Astra Day-1 Boot Protocol

### Rules (From `AGENTS.md` — Always in Force)
1. **Prior Art First (Before Every Idea):** Run **both** `python3 -B scripts/atlas_query.py --search "<primitives>"` and `python3 -B scripts/archive_search.py "<concepts>"` and state in one sentence *which closed bucket and hidden assumption* a new attempt breaks.
2. **Calibration Compass:** Every new bound/claim must pass [`scripts/calibration_suite.py`](../scripts/calibration_suite.py) (`W32.3`, `C_5`, `C_5^4` nonlinear keyed-flat, `G_27 <= 7 < 9`, `P_6 = 3`, `H_8 = 3.301694`).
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
