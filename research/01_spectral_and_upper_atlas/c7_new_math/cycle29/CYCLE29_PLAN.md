# Cycle 29 Plan — Deep-Theory Frontier Attack (Sprint 1 of 2: Cycles 29–30)

## Strategic Mandate
- **Option 1 ONLY (Sprint 1 of 2 — Narrow Surviving Frontier):** Zero effort grinding minor finite-$n$ lower-bound bumps above `3.258839180620259`. Target **ONLY**:
  1. **Upper-bound frontier ($\Theta(C_7) < \vartheta(C_7)$):** Multi-copy sign-sensitive (oscillatory) invariants outside fixed-level SDPs, non-negative/PSD/DNN transfer closures, and single-flattening matrix/tensor ranks;
  2. **Asymptotic equality frontier ($\Theta(C_7) = \vartheta(C_7)$):** Asymptotic multi-letter $C_7$ lattice/cubic-field/correlated-rounding coding architectures bypassing 1-round KMS `(7/3)^n` collapse.
- **Certified Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`), plus banked `alpha_q(C_7^{boxtimes 2}) = 10` and wreath blowup `alpha_q^*(C_7^{boxtimes 2}) in (10.300, 10.312)`.
- **Read-Only Legacy Constraint:** NEVER modify `upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, or `papers/arxiv_paper_c7_lower/`. Reference `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md`.

## Permanently Closed Branches (Zero Credit if Retried: Gen 1–24 + Cycles 1–28)
- All prior seals PLUS Cycle 28 seals (`F116` `ncrank`/blown-up $M_d(\mathbb{F})$, `Ver_4` / $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ 2-/3-tensors, `priv_u1_u1`/`priv_u1_u2`, separable `PPT-DSW = vartheta`, `F272/F276/F326/F298-F300`, `NPA-(1+AB)` repair no-go, positive/PSD/DNN odd-torus MPO relaxations, `F126` odd-cut PSD-rank, `F172` Euclidean Ramsey, non-$S_3$ 3-pt McCormick SDP, $V\times V^2$ nuclear norm, $\mathbb{F}_7$ CLP, and 1-round KMS `(7/3)^n`).

---

## Strict Runtime & Hygiene Caps
- Standard runner command for ALL scripts:
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>
  ```
- **Coder probes:** **STRICTLY `< 45s`** (target `< 35s` with **deterministic** iteration counts — **NEVER** use wall-clock `break` checks!).
- **Inventor scripts:** **STRICTLY `< 60s`** standalone each (`exit 0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `<= 3s` SAT/MILP caps, **deterministic**).
- **Mandatory Controls & Gates:** `C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`, `Rule #1`, and `gate_harness.py` (`G1–G4`).

---

## `@lab-coder` Two STRICT `< 45s` Shared Probes (`cycle29/coder/`, target `< 35s`)
1. `probe_clifford_phase_cvz_and_cbnorm.py`:
   - Complex-phase-weighted 3-tensors $T_{G,\omega}$ ($\omega \in S^1$ odd-cycle interference) entanglement spectra & CVZ quantum functional $F_\theta(T_{G,\omega})$ baselines + Clifford/CAR anticommutation algebra checks on `C5, C7, C7_compl, C5_sq, Haemers27`.
   - Exact SDP baselines for complex/non-Hermitian completely bounded (`cb`) Schur norm, Haagerup tensor norm $\|M\|_h$, and antisymmetric-subspace $P_{\mathrm{anti}}$ 2-copy non-separable Lovász/DSW on `C5, C7, C7_compl, C5_sq`.
2. `probe_highfugacity_contours_and_cubic_lattices.py`:
   - Exact high-fugacity ($u = 1/\lambda$) ground-state counts $N_\alpha(G)$ and low-defect cluster coefficients for `C5, C7, C7_compl, C5_sq, C7_sq` + complex-fugacity $\lambda = R e^{i\theta}$ eigenvalues of the rank-7 (`C5`) and rank-16 (`C7`) plaquette MPO $W_0(\lambda)$ & $\bigwedge^2 W_0$ alternating-sector traces.
   - Cubic-field $\mathbb{Z}[2\cos(2\pi/7)]$ lattice quantization benchmarks in $(\mathbb{Z}/7\mathbb{Z})^{3m}$ ($m=1,2,3$) + multi-round correlated KMS/Lovász-umbrella rounding ($t=1,2,4,8$ rounds) on `C5, C7, C5_sq, C7_sq`.

---

## Four Deep-Theory Inventor Targets (`cycle29/{algebra,banach,packing,sift}/`, `< 60s` standalone each)

### Target A (`@inventor-algebra`) — `cycle29/algebra/`
- **`M29-A1` (Complex-Phase-Weighted Strassen / CVZ Functionals $F_\theta(T_{G,\omega})$):** Construct and test complex-phase-weighted Strassen / CVZ quantum functionals $F_\theta(T_{G,\omega})$ on $k$-copy strong-product adjacency tensors with odd-cycle phase interference $\omega \in S^1$ (`G1–G4`, `gate_harness.py`).
- **`M29-A2` (Clifford / CAR & Exterior-Algebra $\bigwedge^k$ Graph Representations):** Exact derivation of strong-product multiplicativity / submultiplicativity and evaluation across `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)` (`G1–G4`, `Rule #1`).

### Target B (`@inventor-banach`) — `cycle29/banach/`
- **`M29-B1` (Non-Hermitian `cb` / Haagerup Tensor Norms & Antisymmetric 2-Copy Quantum Lovász):** Test non-Hermitian completely bounded (`cb`) & Haagerup tensor norms ($\|M\|_{\mathrm{cb}}, \|M\|_h, \|M\|_{h^*}$) + antisymmetric-sector ($P_{\mathrm{anti}}$) 2-copy non-separable Quantum Lovász breaking Cycle 28's rank-1 separable Schrijver–Perron collapse (`G1–G4`, `gate_harness.py`).
- **`M29-B2` (Indefinite Krein-Space / Fixed-Signature $(p,q)$ Orthogonal Representations):** Test fixed-signature $(p,q)$ orthogonal representations of $\overline{G}$ and their strong-product multiplicativity (`G1–G4`, `Rule #1`).

### Target C (`@inventor-packing`) — `cycle29/packing/`
- **`M29-P1` (Complex-Fugacity & High-Fugacity Pirogov–Sinai Cluster Expansion on $W_0(\lambda)$):** Sign-preserving odd-torus complex-fugacity ($\lambda = R e^{i\theta}$) & high-fugacity ($u = 1/\lambda$) Pirogov–Sinai cluster expansion on the rank-7 (`C5`) and rank-16 (`C7`) plaquette MPO $W_0(\lambda)$ (zero-free disks and odd-parity cancellation across `C5, C7, C7_compl, C5_sq, C7_sq`).
- **`M29-P2` (Alternating / Schur–Weyl Sector Traces $\mathrm{Tr}_{\bigwedge^2}(W_0^L)$ & Signed Determinant $\det(I - z W_0)$):** Test whether sign-preserving alternating-sector contractions preserve `G1` ($C_5^{\boxtimes 2} = 5$) and `G3` while retaining odd-torus cancellation.

### Target D (`@inventor-sift`) — `cycle29/sift/`
- **`M29-S1` (Asymptotic Multi-Letter $C_7$ Lattice & Cubic-Field Codes):** Exact analysis of $\mathbb{Z}[2\cos(2\pi/7)]$ Minkowski lattices quantized to $(\mathbb{Z}/7\mathbb{Z})^{3m}$, $\mathbb{F}_7$-linear code asymptotic rate bounds vs $\log_7(\vartheta_7) = 0.616288$, and discrete-vs-continuous cube-packing (`3.5^n` vs `3.317667^n`) Keller–Perron defect.
- **`M29-S2` (Multi-Round Correlated Lovász-Umbrella Rounding & Asymptotic Coding Architecture):** Quantify whether multi-round correlated KMS/umbrella rounding or concatenated/block-coupled codes surpass `3.258839` toward `3.317667` as $n \to \infty$, OR prove a sharp correlation-decay / entropy ceiling strictly below `3.317667`.

---

## Critique & Cycle 30 Handoff (`@gate-critic`) — `cycle29/critic/cycle29_scoreboard.md`
- Independently verify BOTH probes (**strict `< 45s`**) and ALL 4 inventor scripts (**strict `< 60s`**) under `1T / 2 GiB prlimit / -B -u -W error`.
- Enforce strict `C5^{4,6}_{lin,nonlin}`, `Rule #1`, and `gate_harness.py` (`G1–G4`).
- Write `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/cycle29_scoreboard.md` highlighting any promising deep-theory leads for **Cycle 30 (Sprint 2 of 2)**, then tag `@coordinator [done]`.
