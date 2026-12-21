# Candidate `P1D-R2-SIGNED-MULTIFUGACITY-6A` — gate-only signed cancellation mirage (KILLED)

**Files:** `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` (current gate **2026-12-20-v7**, `passed:false`), `GATE_NOTE.txt`.

## Definition
For a finite graph `G` with independence polynomial `I_G(x)`, set

```
phi(G) = [ sum_{j=1}^6 a_j log I_G(lambda_j) ] / [ sum_{j=1}^6 a_j log(1 + lambda_j) ],
lambda = (0.1, 1, 10, 100, 500, 1000),
a = (-85645, 41825, -44308, 203198, -499933, 329951)/100000.
```

Since `I_{Kbar_m}(x)=(1+x)^m`, `phi(Kbar_m)=m` exactly. It is a signed finite linear combination ("multi-fugacity cumulant combination") of hard-core free energies, with negative coefficients providing cancellation beyond the positive free energy `F_HC(G;lambda)=log I_G(lambda)/log(1+lambda)`.

## Gate history and verdict

- **Gate v6 (2026-12-20-v6):** passed all checks on the 14 gate graphs.
- **Current gate v7 (2026-12-20-v7): FAILS** exactly
  - `gate0.monotonicity.P3_le_Kbar_2` (`P3=2.0137462 > 2=Kbar_2`),
  - `gate0.monotonicity.C4_le_Kbar_2` (`C4=2.0909536 > 2`),
  - `gate0.monotonicity.P6_le_Kbar_3` (`P6=3.2243409 > 3`).
  Other 19/22 v7 checks pass. Values: `C5=2.2514865`, `C7=3.2948646`, `Cbar7=2.1638773`, `C5_sq=5.0343598`, `C7_sq=10.0687042`, `C7_x_Cbar7=7.0806990`, `C9=4.3368937`, `Pet=4.1844761`.
- **Off-gate refutation (stronger):** any upper-bound spectral point must satisfy `phi(G) >= alpha(G)`. For the 4-vertex star `K_{1,3}`, `I=1+4x+3x^2+x^3`, `alpha=3`, but `phi(K_{1,3})=2.9337607248312847 < 3` (gap `0.066239`). Exact enumeration finds 275 alpha-violating graphs among all 1099 labelled graphs on 1..5 vertices (e.g. also the 4-vertex graph with `I=[1,4,1]`, `alpha=2`, `phi=1.9873161`). It is a false upper bound.

**Status: `killed`.** Retained as a gate-sensitivity record: a fitted signed-cancellation functional can pass an earlier finite gate yet fail new monotonicity checks and fail the elementary lower bound `alpha(G) <= phi(G)` off-gate. No survivor claim.
