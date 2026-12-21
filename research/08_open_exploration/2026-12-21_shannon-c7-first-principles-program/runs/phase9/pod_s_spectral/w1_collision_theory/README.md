# Phase 9 / Pod S / worker `c7-s-w1` — Rényi-2 collision bound on the `u1` face

**Write scope:** only `runs/phase9/pod_s_spectral/w1_collision_theory/`. Prior dirs read-only; pinned compute command; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No proof and no certified nonlinear counterexample.** Target remains the clean sufficient conjecture
```
for all n and all p ∈ P_n = ker R_n ∩ Δ:   ||p||_2^2 ≤ 7^{-2n/3}
(⇒ H(p) ≥ H_2(p) = −ln||p||^2 ≥ (2/3) n ln 7).
```
Verified facts and obstructions:

1. **Exact face/Fourier structure** (Phase 8, rechecked): at `u1=1/(2cos(pi/7))`, `W_{u1}` has zero eigenvalues exactly at frequencies `±3`, so
   `P_n = {p≥0, sum=1 : p̂(ξ)=0 ∀ξ∈B^n\{0}} = {p: supp p̂ ⊂ {0}∪Z}`, `B={0,±1,±2}`, `Z=F7^n\B^n`, `dim ker R_n=7^n−5^n+1`.
2. **Equality point:** n=3 hyperplane `K=span(1,2,3)`, `H=K^⊥` (49 points), uniform `p_H`:
   `H=2ln7=3.89182029831`, `||p_H||^2=1/49=7^{-2}=7^{-2n/3}` exactly; Fourier constraint residual `9.1e-16`; a vertex of `P_3`. This is the tight case; any proof must be sharp there.
3. **Numerical evidence against counterexample n≤3** (Phase 8, unchanged):
   - n=2: max collision seen `0.063173156` (adaptive, lead/w5/earlier w1) and random-vertex sample max `0.060827087`; both `< target 0.074679708`; min entropy `2.846534263 > floor 2.594546865`. Extreme vertices are non-uniform weighted designs (support 21) and not subgroup/code uniforms.
   - n=3: random vertices max collision `0.013311061 < target 0.020408163`; hyperplane attains equality `1/49`; no point below floor/above target.
   - n=1: all vertices `H=1.527637785`, collision `0.230851008 < target 0.273275883`.
4. **Null MILP probe (not a proof):** a time-limited HiGHS MILP for minimum support (`min Σz_x`, `Aeq p=b`, `0≤p_x≤z_x`, `z_x∈{0,1}`) did not solve: n=2 incumbent support 22 / LP dual bound 10 after 60 s (but support 21 is known feasible), n=3 incumbent 124 / bound 13 after 120 s (hyperplane support 49 is feasible). It yields no useful lower bound and no counterexample; recorded in `outputs/01_reductions_and_status.json`.
5. **Obstructions to current proof routes:**
   - Max-atom LP and even the positive-definite autocorrelation LP (`r≥0`, Fourier supported in `{0}∪Z`, `r̂≥0`) give max `r_0=θ^{-n}`, which is strictly above `7^{-2n/3}` (Phase 8 w4). A proof must use the quadratic factorization `r=p*p̃` or entropy, not just linear constraints.
   - Support/entropy uncertainty: `supp p̂` can be almost `7^n`, so `|supp p||supp p̂|≥7^n` gives only `o(n)`; `p_x≤θ^{-n}` alone gives only `||p||²≤θ^{-n}`, weaker by `(θ/7^{2/3})^n≈0.9067^n`.
   - Alon–Füredi polynomial method handles linear hitting codes (`dim K≤n/3`) only; n=2 non-uniform extreme points show the full face is not exhausted by code uniforms.
   - Rényi-2 target is strictly stronger than the entropy floor: a collision violation would not by itself refute `H≥(2/3)n ln7`; need direct entropy counterexample.
6. **Attempted Fourier positivity/PSD/SOS ideas (not completed):**
   - `φ=p̂` is positive definite, `φ(0)=1`, `φ|_{\{B^n\setminus0\}}=0`, and `||p||²=7^{-n}||φ||²`; target ⇔ `||φ||²≤7^{n/3}`. No valid PSD/Delsarte bound was found; naive positive-definite extension/Christoffel and Schur-product bounds do not reach the sharp `7^{n/3}` (and linear/autocorrelation relaxations are too weak as above).
   - Weighted polynomial/level-set generalization of Alon–Füredi to non-subgroup supports was not obtained.
   - Marginal/compression route: every subset marginal lies in `P_|S|`, but entropy subadditivity and `H≥H_2` do not supply the needed sum floor.

**Exact missing lemma (open):** prove `||p||_2^2≤7^{-2n/3}` for all `p∈P_n`, or give an explicit nonlinear `p∈P_n` with larger collision. The entropy floor `H(p)≥(2/3)n ln7` is a separate open target. If the collision bound is proved, the `u1` face gets `nΔ≥n[(2/3)ln7−lnθ]=0.0980115451n` and `R≥0.0817265571>1/16`. No finite-only `Theta(C7)` claim.

## Files

- `scripts/01_reductions_and_status.py` — constants, W spectrum, n=3 hyperplane equality check, Phase-8 probe collection, MILP/obstruction ledger.
- `outputs/01_reductions_and_status.json` — machine-readable results.
- `README.md`, `submission.md`.

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_reductions_and_status.py` (<1 s). No `__pycache__`.
