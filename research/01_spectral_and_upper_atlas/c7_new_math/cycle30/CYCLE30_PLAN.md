# Cycle 30 Plan — Deep-Theory Frontier Attack (Final Sprint 2 of 2: Cycles 29–30)

## Strategic Mandate
- **Option 1 ONLY (Final Sprint 2 of 2):** Spend **ZERO** effort grinding minor finite-$n$ lower-bound bumps above `3.258839180620259`. Target **ONLY** the final untested deep-theory seams capable of breaking `< 3.317667207395` (`Theta(C_7) < theta(C_7)`) or proving asymptotically `Theta(C_7) = 3.317667207395`.
- **Certified Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`), plus banked `alpha_q(C_7^{boxtimes 2}) = 10` and `alpha_q^*(C_7^{boxtimes 2}) in (10.300, 10.312)`.
- **Read-Only Legacy Constraint:** NEVER modify `upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, or `papers/arxiv_paper_c7_lower/`. Reference `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md`.

## Permanently Closed Branches (Zero Credit if Retried: Gen 1–24 + Cycles 1–29)
- All prior seals PLUS Cycle 29 seals: polystable complex-phase CVZ whitening (`F_sup_GL = N/xi`), Clifford/Majorana/Pauli/exterior `Wedge^k` reps, non-Hermitian `cb`/Haagerup/`Sym^2`/`P_anti` 2-copy splits, bipartite `PPT_{1|2}`, Krein `(p,q)` reps, high-fugacity Pirogov–Sinai `R_u -> 0`, complex-fugacity Cauchy contours, `Wedge^k(W_0^L)`, ramified `Z[2 cos(2pi/7)]` ideals/`R_7`-modules, Fejér–Lovász `T_7`, `t`-round correlated KMS, and Rödl/LLL `7/3`.

---

## Strict Deterministic Runtime & Hygiene Caps
- Standard runner command for ALL scripts:
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>
  ```
- **Coder probes:** **STRICTLY `< 45s`** (target `< 35s`, **100% deterministic**, zero wall-clock `break`!).
- **Inventor scripts:** **STRICTLY `< 60s`** standalone each (`exit 0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `<= 3s` SAT/MILP caps, **100% deterministic**).
- **Mandatory Controls & Gates:** `C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`, `Rule #1`, and `gate_harness.py` (`G1–G4`).

---

## `@lab-coder` Two STRICT `< 45s` Shared Probes (`cycle30/coder/`, target `< 35s`)
1. `probe_strassen_tripartite_and_ihara.py`:
   - Border-rank / `eps`-degeneration & co-homomorphism monotonicity checks on `C5, C7, C7_compl, Haemers27, K(7,3)`.
   - `D_m x S_3` symmetry-reduced tripartite 3-copy operator-space / biseparable-vs-entangled SDP & `D_7`-circulant convex feasible polytope baselines (`G1, G2, G3`).
   - Exact `I_G(-1)` independence-complex Euler characteristics & Ihara non-backtracking Hashimoto spectral radii / Mahler measures across `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)`.
2. `probe_concat_codes_and_mrrw_linear.py`:
   - Exact Chertkov–Chernyak loop-series signed odd-cycle corrections around Bethe fixed points on `C5, C7, C5_sq, C7_sq`.
   - Exact MacWilliams / Delsarte linear-code weight-enumerator LP for `F_7`-linear codes avoiding `{0,±1}^n` (`n = 5..15`) + exact asymptotic rate calculation for cross-block shift-glued / super-alphabet concatenated `C7` codes vs `3.258839` and `3.317667`.

---

## Four Deep-Theory Inventor Targets (`cycle30/{algebra,banach,packing,sift}/`, `< 60s` standalone each)

### Target A (`@inventor-algebra`) — `cycle30/algebra/`
- **`M30-A1` (Non-Polystable Strassen Border-Degenerations & Asymptotic Spectrum $\Delta(\mathcal{G})$):** Test `eps -> 0` border-degenerations preserving diagonal subrank on `T_{C5_sq}`, `T_{C7_sq}` and Strassen support functionals `zeta^theta` (`G1–G4`, `gate_harness.py`).
- **`M30-A2` (Universal Co-Homomorphism Monotonicity Obstruction):** Prove & verify why no graph `H` admitting `overline{C_7^{boxtimes k}} -> overline{H}` can beat `H_f^F(H)^{1/k} < 3.5` (`Thm A23.1`) while auditing whether non-polystable / higher-order asymptotic spectrum points separate from `min(vartheta, H_f)` (`G1–G4`, `Rule #1`).

### Target B (`@inventor-banach`) — `cycle30/banach/`
- **`M30-B1` (Tripartite $k=3$ Operator-Space Norms & 3-Copy Biseparable-vs-Entangled SDPs):** Test `M_N^{otimes 3}` minimal/maximal/Haagerup & Pisier `OH_n` norms + `D_m x S_3`-compressed 3-copy biseparable-vs-entangled non-commutative graph SDPs (`G1–G4`, `gate_harness.py`).
- **`M30-B2` (Universal $D_m$-Circulant Tensorizable-Norm Collapse Theorem):** Characterize the exact feasible polytope of `(f(C5), f(C7), f(C7_compl))` for `boxtimes`-submultiplicative, `D_m`-invariant convex functionals satisfying `G1` (`C5 = sqrt(5)`) and `G2` (`C7 * C7_compl >= 7`) (`Rule #1`).

### Target C (`@inventor-packing`) — `cycle30/packing/`
- **`M30-P1` (Finite-$L$ Odd-Torus Cohomology & Ihara/Bartholdi Graph Zeta Functions):** Test whether `I_G(-1)` Euler characteristics / Betti numbers or Hashimoto non-backtracking spectral radii / Mahler measures yield a `G1–G3` sound bound bypassing `lam -> inf` collapse (`C5..K(7,3)`).
- **`M30-P2` (Chertkov–Chernyak Loop-Series Signed Tensor-Network Duals):** Test loop-series signed odd-cycle expansions around Bethe / Lovász saddle points on `C5, C7, C5_sq, C7_sq, Haemers27, K(7,3)` (`G1–G4`, `gate_harness.py`).

### Target D (`@inventor-sift`) — `cycle30/sift/`
- **`M30-S1` (Asymptotic Cross-Block Nonlinear / Concatenated & Expander-Coupled $C_7$ Codes):** Test super-alphabet (`F_q` RS/AG) outer codes over `C_7^{boxtimes m}` (`m=2,3,5`) and cross-block shift-glued recurrences (Bohman–Holzman / Baumert–McEliece / Polak–Schrijver asymptotic blowup limits) vs `3.258839` and `3.317667`.
- **`M30-S2` (Sharp Asymptotic Ceiling for $\mathbb{F}_7$-Linear Codes Avoiding $\{0,\pm 1\}^n$):** Exact MacWilliams / Delsarte integer-weight LP ceiling (`n = 5..15`) vs `log_7(vartheta_7) = 0.616288` and exact super-alphabet product-code rate invariance theorem (`Rule #1`, `gate_harness.py`).

---

## Critique & Final 30-Cycle Master Verdict (`@gate-critic`) — `cycle30/critic/cycle30_scoreboard.md`
- Independently verify BOTH probes (**strict `< 45s`**, deterministic) and ALL 4 inventor scripts (**strict `< 60s`**, deterministic) under `1T / 2 GiB prlimit / -B -u -W error`.
- Enforce strict `C5^{4,6}_{lin,nonlin}`, `Rule #1`, and `gate_harness.py` (`G1–G4`).
- Write `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/critic/cycle30_scoreboard.md` including the **Definitive Cycle 29–30 Deep-Theory Frontier Verdict (and 30-Cycle Master Synthesis)**, then tag `@coordinator [done]`.
