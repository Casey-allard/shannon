---
name: shannon-c7-research
description: >-
  Runbook for attacking the exact asymptotic Shannon capacity Theta(C_7) from
  first principles: prior-art lookup across all 50+ stages, Calibration Compass
  testing (W32.3, C_5, G_27), dual-solver numerical verification, and
  WORKING_STATE.md continuity. Use whenever designing, testing, or auditing a
  mathematical conjecture, upper/lower bound, or computation on Theta(C_7).
---

# Shannon $\Theta(C_7)$ First-Principles Research Runbook

## 1. Ground Truth & Anti-Drift Target
- **Target:** $\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$.
- **Current Certified Corridor:** `3.2588407547461085 < Theta(C_7) <= 3.3176672073940954` (Lean 4 certified lower `3.258840066218353`, `d = 700` `C23` verified lower `3.2588407547461085`).
- Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain open.
- Never retreat into finite-power lower-bound trophy hunting (`<= C23`) unless explicitly requested.

## 2. Diagnostic Prior-Art Lookup (Before Proposing Any Mechanism)
Query the zero-context full-repo SQLite FTS5 index (all `.md`, `.lean`, `.tex`, and code across 50+ stages) using both your candidate phrasing AND underlying mathematical primitives:

```bash
PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"
# Search code implementations specifically:
PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<symbol>" --code
# Exact raw FTS5 phrase/boolean query:
PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py '"exact phrase" AND C_7' --raw
```

Prior hits are **diagnostic, never a ban** — read only the matched line ranges (`StartLine`/`EndLine`) to see *which hidden assumption collapsed before* so your new mechanism explicitly breaks a new assumption.

## 3. Calibration Compass (Run First On Any New Bound or Structural Claim)
Import canonical, self-verifying benchmarks from `scripts/calibration_suite.py`:
- **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7)<\vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$.
- **`C_5` Control (`build_cycle(5)`, `c5_nonlinear_keyed_flat_4d()`):** Must NOT over-kill $C_5$ (even nonlinear keyed-flat $C_5^4$ achieves $25 = (\sqrt{5})^4$).
- **Positive Control (`build_g27()`):** Haemers $G_{27} = \mathrm{SRG}(27,10,1,5)$ has $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ — verify any upper-bound engine can detect a known strict gap.
- **Null Control (`G0` / random-MIS):** Any empirical structural claim on optimal codes MUST beat size-matched random/local-search MIS nulls.

Self-test the suite anytime:
```bash
PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/calibration_suite.py --selftest
```

## 4. Numerical & Compute Discipline (Zero Single-Solver Traps)
- **Dual-Solver Verification:** Never rely on a single low-accuracy SDP/ADMM solve (`SCS` `1e-5` residual overshoots bit Stage 40). Cross-check with exact `CLARABEL` (`1e-9+`), exact rational/symbolic `sympy` receipts, or certified primal-dual brackets (exact matrix eigenvalue margin + affine residual margin).
- **Zero Artificial Caps:** Never impose arbitrary wall-clock cutoffs, premature kill gates, or silent shortcuts. Emit unbuffered milestone output for long runs.
- **Compute Hygiene:** Default `CUDA_VISIBLE_DEVICES=""` unless RTX 4090 is explicitly authorized; use `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch` for large builds; for discrete exponential searches on CPU, compile C++ (`g++ -O3 -march=native -fopenmp`) using bit-sliced balanced-ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` (`__builtin_popcountll` / AVX-512), and delete compiled binaries before commits.

## 5. Living Continuity
Whenever a real finding, refutation, or active Socratic step changes, update [memory/WORKING_STATE.md](../../../memory/WORKING_STATE.md) so fresh sessions and post-compaction turns resume seamlessly.
