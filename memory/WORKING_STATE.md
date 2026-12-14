# Shannon $\Theta(C_7)$ — Living Working State

*This is the single compact working-memory anchor for `/home/callard/shannon`. Full 50-campaign / 4,145-file history (`.md`, `.lean`, `.tex`, `.py`, `.cpp`, `.cu`) lives at zero context cost in `memory/ARCHIVE_INDEX.sqlite` and is queried on demand via `scripts/archive_search.py`.*

---

## 1. Ground Truth & Calibration Compass

- **Target:** Exact asymptotic Shannon capacity $\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$.
- **Certified Corridor (UNCHANGED through Stage 41, commit `3fae8c6`):**
  - Pure-kernel Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, read-only): `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`
  - Independently audited `d = 700` `C23` lower checkpoint (`500,650,591` pairs verified `0` conflicts): `3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7))`
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**
- **Calibration Quartet (Diagnostic Compass — test new ideas here FIRST):**
  1. **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067978]$.
  2. **Gate `G1` ($C_5^{\boxtimes 2m}$ linear AND nonlinear keyed-flat):** Must NOT over-kill $C_5$ (`Theta(C_5) = sqrt(5)` is exact even on nonlinear keyed-flat $C_5^4$ codes).
  3. **Ghost `G0` & Null `A38-3`:** Upper bounds must separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (`G0`); empirical code patterns must beat size-matched random-MIS nulls (`A38-3`).
  4. **Positive Control (`Haemers G_27`):** `Theta(G_27) <= 7 < 9 = vartheta(G_27)` (known gap; `alpha(G_27^n) <= (7^n + 5^n)/2`, Stage 41 `Thm CS41-G27-Inertia`).

---

## 2. Diagnostic Map of Prior Mechanisms (Which Hidden Assumption Must Break!)

*Diagnostic map ONLY — never a stop sign. Always query `scripts/archive_search.py "<terms>"` to inspect the exact prior stage before building on or mutating any family below.*

1. **Constant-Degree Positivity / SDP / Quantum-Sound Relaxations (`-> vartheta` or `>= 3.2721`):**
   - Covers $\otimes$-closed copositive cones, $\vartheta', \vartheta^+$, 3-pt SDP (`Stage 35 Thm 35-T1.1`), `Las_{1.5}`, `Las_2^+` & `Las_2^{signed}` (Stage 41 supermultiplicativity + Opus Cor `A41-4`: $L_\infty^+(C_7) \ge 3.2721 > \text{C23}$, $L_\infty^{\mathrm{signed}}(G_{27}) \ge 7.31 > 7$), `NPA_k`, Parrilo $\mathcal{K}_1/\mathcal{K}_2$, Whole-Cube/Wilson-loop, abelian & non-abelian $SU(2)$ phase erasure (`H4`, `CS41-SU2-Quaternionic`), and univariate fixed-matrix Chebyshev SOS (`CS41-Chebyshev-Barrier`: $\Omega(7^{n/2})$ degree).
   - *Hidden assumption to break:* Constant degree / quantum-sound convexity (a single qutrit achieves $\vartheta(C_7)$) or univariate single-matrix SOS.
2. **Linear Rank / Submodular Valuations / Partition-Rank / Tensor Cuts (`>= 3.5`):**
   - Covers Haemers, fractional Haemers, slice rank, all-$s$ $\boxtimes$-sound partition rank & OpenAI Nov 24 `R1` crossing sums at EVERY order $s \ge 2$ and EVERY characteristic (Stage 41 flagship `CS41-All-s-PR` / `CS41-Cross-All-s`), modular/submodular valuations (fields, Artinian rings, semifinite vN algebras, 2-quasitraces), all rank-1 contractive $\ell_p$ (`p=2` unique), all unitarily invariant oblique idempotents, Plücker/Klein-quadric, and $\mathcal{H}_f^{\mathbb{H}} \equiv \mathcal{H}_f^{\mathbb{C}}$.
   - *Hidden assumption to break:* Submodularity / Grassmann rank / tensor-network cut monotonicity.
3. **Fixed-$k$ / $o(n)$-Marginal / Local-Slice / Entropic / Single-Marginal Entanglement (`p_F = 0.9479^n -> 0`):**
   - Covers $N_+^{o(n)}$, fixed-$r$ torus / `OA`, `C_6` radius-2 immersion (`B11`), single-marginal $\mathcal{DNN}$ entanglement entropy (`B13`: `3.6394^n`), smeared-slice `H_k` LPs (snap to $\vartheta^n$ at $n \ge k+2$), polymatroids (`Shannon == ZY98 == Ingleton`), cube-smear `EPnI`, Vertex-Bethe/TRW/Guerra/`Viennot`, and `Box`-complex cohomology (`<= 2`).
   - *Hidden assumption to break:* Fixed-order / local projection that dilutes when brick volume fraction $p_F = (2\vartheta/7)^n = 0.9479^n \to 0$.
4. **Unsigned Fourier Magnitude / Inverse Theorems / Phase-Retrieval & Checkerboard Probes:**
   - Covers universal giant-mode/Bohr/skewed-box inverse theorems (`Stage 36 Thm 36-T3.1`, killed by keyed-flat $C_5^4$), Stage 16 Cycle 3 phase-retrieval / negative lobes (`lobeDef`) + $\{\pm 3\}+\{\pm 3\}=\{0,\pm 1\}$ cubic skewness (`Sub-Theorem C1'`) + brick-offset entropy (`H_box_def`), Stage 24 `K_3 - 1`, Stage 26 Cycles 7–9 pure `{0,±3}` checkerboard & $S \subseteq [n]$ signed splits, Stage 27 `R2-4` 3-gauge odd-wrap drowning, and Stage 41 `S41-3/4` leverage tautology.
   - *Hidden assumption to break:* Phase-blindness, fixed-$|\widehat{f}|$ ghost assumptions, or pure `{0,±3}` support restrictions.
5. **Periodic / Finite-State / 5D-Monoid / Local-Search Primals (`<= 3.2593` or Packing Glass):**
   - Covers `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix $= \vartheta_7$), `ContinuousTorusAndCatalytic.lean` / Floor-Snap `M3-3`, `baseR5`/`H_6` monoids (`<= 3.259317`), rigid `C_7^5/Z_7` shift quotients, standalone `(3,3,3)` / cold fiber local search.
   - *Hidden assumption to break:* Finite-state periodicity or blind local swaps inside amorphous packing glass.
6. **Linear-Code Subproblem ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$):**
   - `88.24%` of $\Delta_2$ proved (`S26-C13-1` + `Thm T4-BUT` + `Cor M4-AlignedDenseV`); remaining `11.76%` island (`s < 0.0993 r`) has sole live pivot: **all-$r$ Edmonds 3-block basis-minimization** + canonical `min-B_W` `S41-10` frontier (Stage 41 Audit B `th_219 -> 4,494 holes, F_6 <= 0.6946`).

---

## 3. Genuinely Unsealed Mathematical Territory (Post-Stage 41)

Only these structural mechanism shapes have NOT been sealed by any Stage 1–41 theorem:
1. **Non-complement-symmetric asymptotic-spectrum functional $\Phi \in \Delta(\mathcal{G})$ inside `W32.3`** ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$, $\Phi(C_5)=\sqrt{5}$, $\Phi(G_{27}) < 9$).
2. **Strictly sub-partition-rank border tensor invariant** ($\widetilde{Q} < \widetilde{\operatorname{pr}}$) outside Haemers's `3.5` floor.
3. **Genuinely non-univariate, growing-degree ($\deg = c n$) multivariate SOS or classical non-quantum Bell-type global obstruction** coupling all $n$ coordinates without diluting at $p_F = 0.9479^n \to 0$.
4. **Aperiodic / growing-dimension constructive packing family** escaping `NonPerronBarrier.lean` (testing $\Theta(C_7) = \vartheta(C_7)$ directly).

---

## 4. Current Active Thread

- **Status:** Stage 41 (`Rev 99`, commit `3fae8c6`) complete and reconciled. Self-healing zero-cap archive search + non-blocking continuity hooks now active.
- **Active Focus:** Ready for direct, first-principles Socratic attack on $\Theta(C_7)$ — grounded automatically against all 4,145+ archive files (`.md`, `.lean`, `.tex`, `.py`, `.cpp`, `.cu`) via `scripts/archive_search.py` and calibrated via `scripts/calibration_suite.py` before any new claim or experiment is proposed.
