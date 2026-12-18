# Spectral seat: scripts and data

Run every script as `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error <script> [args]`, with CPU only. The report is `../../seats/spectral.md`.

| script | what it does | output | arithmetic |
| :--- | :--- | :--- | :--- |
| `spectral_profile.py` | Solves the KKT system exactly. Computes C1 = A − D, x, y, the q-law of a and the coordinate covariances (identities asserted exactly), the K_T spectrum, u in K's eigenbasis, and the Fourier profile. Covers the witness, S65, p*, B, p₁⊗p₂ and the SPC chain ends at s = 3/5 and 123/200. | `spectral_profile.json`, `.log` | exact (sympy QQ) + float64 spectrum |
| `verify_exact.py` | Independent check with no imports from the other scripts and plain-Fraction elimination. Covers KKT validity, T = m₁m₂, C1 = A − D = 2V_h(2−x−y), D = 2q(a=2)+6q(a=3)−E² = V_h+E_p[d], C1 = E_p[u²+g−d], tr K = 1/m, and the sign of (m−T)/T. | `verify_exact.log` | exact |
| `fiber_split.py` | Fibre lower bounds implied by m ≤ T (their slack factors), own-marginal split ratios, cross-split covariances, support components, and q(a=3) by direction. | `fiber_split.json` | float64 |
| `local_budget.py` | Per-state d, u², g; the pointwise CSB (FP-1) and CSB1 tests; diagonal states. | `local_budget.json`, `.log` | float64 |
| `csb_exact_pstar.py` | CSB fails and CSB1 holds at p* and B. | `csb_exact_pstar.log` | exact |
| `csb1_products.py`, `csb1_tensor.py` | CSB1 at the record points for n = 1–5, at products up to n = 9, and the tensor-stability LP. | `csb1_products.json/.log`, `csb1_tensor.json/.log` | float64, LP (HiGHS) |
| `dnn_diag_lp.py` | Translation-invariant DNN relaxation of m₃(s), with q(a=3) ≥ c added. | `dnn_diag_lp.json/.log` | LP (HiGHS) |
| `theta_descent.py` | Pool of strict minima plus a Θ-adversarial descent constrained to m ≤ T, with a free control. Stopped by hand after 3–4 chains; logs only. | `theta_descent_*.log` | float64 |
| `theta_descent_targeted.py` | The same descent, started from the 16 below-line SPC chain ends (6 chains per s). | `theta_targeted_*.json/.log` | float64 |
| `exact_theta_min_615.py` | Exact re-solve of the lowest-Θ below-line points (s = 0.615: support 61, Θ = +0.0088, C1 = +0.1046, m < T exactly; s = 3/5: Θ = +0.0765). | `exact_theta_min_615.log` | exact + float λ_min |
| `cross_check_S59.py` | Independent replay of the marginals seat's S59 by both exact routes (sympy and plain Fractions): m < T, Θ = +5.59e-4, C1 = +0.0774, plus x, y and the local budget. | `cross_check_S59.log` | exact + float |
| `summary.py` | Separation table: basin values against below-line ranges, plus the targeted descents. Run before S59 was found, so its ranges cover 18 points. | `summary.json` | — |
