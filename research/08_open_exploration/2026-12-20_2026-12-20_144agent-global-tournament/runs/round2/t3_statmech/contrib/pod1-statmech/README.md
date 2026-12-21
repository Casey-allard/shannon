# Pod 1d lead — Round 2 T-3 (ORD-6): signed-cancellation statistical mechanics

**Task:** `task-18` / timeline `r2-t3,reallocate`. **Status:** `killed` (no survivor; precise kills + one gate-v6-passing signed candidate refuted under gate v7 and by `alpha(K_{1,3})`).
**Files here:** `script.py` (runnable, ~1.7 s, stdlib only), `output.json` (exact captured output), `submission.json`, `README.md`; candidate at `candidates/signed_multifugacity/` (`manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` under current **2026-12-20-v6→v7**, `gate_result.json` = v7 `passed:false`).

## 1. Why signed cancellation is required (positive hard-core obstruction)

For the hard-core partition function `Z_G(lambda)=I_G(lambda)` with nonnegative weights:

- Any independent sets `I` of `G` and `J` of `H` give an independent set `I x J` of `G boxtimes H`; therefore
  `I_{G boxtimes H}(lambda) >= I_G(lambda) I_H(lambda)`, i.e. `log I` is superadditive under `boxtimes`.
- Also `I_G(lambda) >= (1+lambda)^{alpha(G)}` (sum over subsets of a maximum independent set), so the normalized
  `F_HC(G;lambda)=log I_G(lambda)/log(1+lambda)` satisfies `F_HC >= alpha` and `F_HC(Kbar_m)=m`.
- **Exact monotonicity kill for every `lambda>0`:**
  `I_Cbar7(lambda) - I_C5(lambda) = (1+7lambda+7lambda^2)-(1+5lambda+5lambda^2) = 2lambda+2lambda^2 > 0`,
  so `F_HC(Cbar7;lambda) > F_HC(C5;lambda)` for **all** positive `lambda`, violating the gate's co-homomorphism monotonicity `Cbar7<=C5`. At `lambda=500` it also fails submultiplicativity on `C5^2` (excess `+0.285183`) and `C7^2` (`+0.155586`); `C5^2` fails for every `lambda > 57.9113865`. Thus the Round-1 positive free-energy route is structurally dead and needs signed cancellation.

## 2. Signed families tested

### 2a. Real alternating fugacity (signed, exact kill for every `lambda>2`)
`phi_alt(G;lambda) = log|I_G(-lambda)| / log(lambda-1)`, so `phi_alt(Kbar_m)=m` exactly.
For `lambda>2`, `I_C5(-lambda)=1-5lambda+5lambda^2>0` and `I_Cbar7(-lambda)=1-7lambda+7lambda^2>0`, and their difference is
`2lambda(lambda-1)>0`; hence `phi_alt(Cbar7;lambda) > phi_alt(C5;lambda)` for every `lambda>2` — exact monotonicity kill (same mechanism as the positive free energy, with alternating signs).

### 2b. Complex fugacity (deterministic scan, numerical only)
`phi_z(G)=log|I_G(z)|/log|1+z|`, `phi_z(Kbar_m)=m`. A deterministic 6420-point grid/LCG sample in the complex plane (6410 regular evaluations) found **0** points passing gate v7 (minimum failed checks 5). Numerical evidence only; no proof over all `z`.

### 2c. Signed multi-fugacity cumulant combination (gate-v6 pass → v7 kill → off-gate refutation)
`phi(G)=sum_j a_j log I_G(lambda_j) / sum_j a_j log(1+lambda_j)`, `lambda=(0.1,1,10,100,500,1000)`,
`a=(-85645,41825,-44308,203198,-499933,329951)/100000`, so `phi(Kbar_m)=m` exactly. This is a genuinely signed linear combination of six hard-core free energies.

- **Gate v6 (2026-12-20-v6): passed all checks** on the 14 gate graphs.
- **Current gate v7 (2026-12-20-v7): FAILS** `gate0.monotonicity.P3_le_Kbar_2` (`2.0137462>2`), `C4_le_Kbar_2` (`2.0909536>2`), `P6_le_Kbar_3` (`3.2243409>3`); 19/22 checks pass. Values: `C5=2.2514865`, `C7=3.2948646`, `Cbar7=2.1638773`, `C5_sq=5.0343598`, `C7_sq=10.0687042`, `C7_x_Cbar7=7.0806990`, `C9=4.3368937`, `Pet=4.1844761`.
- **Off-gate refutation:** for the star `K_{1,3}`, `I=1+4x+3x^2+x^3`, `alpha=3`, but `phi=2.9337607248312847 < 3`. Any upper bound must satisfy `phi>=alpha`; this one is a false upper bound. Exact enumeration finds **275** alpha-violating graphs among all labelled graphs on 1..5 vertices (e.g. also `I=[1,4,1]`, `alpha=2`, `phi=1.9873161`).
- Retained as a kill/gate-sensitivity record (candidate directory).

### 2d. Two-activity log-ratio (finite difference)
`[log I(lambda)-log I(mu)] / log((1+lambda)/(1+mu))` also normalizes `Kbar_m` to `m`; a grid scan found no v7 pass. As `lambda,mu -> infinity` it tends to `alpha(G)` (so `C5 -> 2 < sqrt5` / `C7 -> 3 < Theta`-lower anchors fail); at small activities it behaves like `|V(G)|` and fails Gate 3. No passing point in the scan (numerical).

## 3. Verdict

No fresh all-d statistical-mechanics/entropy mechanism below `vartheta(C7)` survives. The only finite-gate passer found is a fitted signed combination that fails the tightened monotonicity gate v7 and is refuted by an elementary 4-vertex graph. The exact structural no-go (`I_{G boxtimes H} >= I_G I_H`, hence positive partition-function functionals are supermultiplicative and fail `Cbar7<=C5`) shows why signed cancellation is necessary; the exact alternating-fugacity monotonicity identity shows the most natural real signed family is still killed for all `lambda>2`.

## 4. Falsifiers / next steps

- Find a signed partition function or entropy family satisfying `Cbar7<=C5<=C7`, `C5>=sqrt5`, `C7<vartheta-1e-9`, and `phi>=alpha` on all finite graphs (not just the 14-gate set), with an all-d proof of submultiplicativity. Passing gate v7 alone is provisional and insufficient.
- Explicitly refuted: `F_HC` at any positive `lambda`; `phi_alt` at any `lambda>2`; the signed six-fugacity combination on `K_{1,3}`.

## 5. Hygiene

All compute used `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`; stdlib only; no `__pycache__`/binaries; all writes confined to `runs/round2/t3_statmech/contrib/pod1-statmech/`; Round-1 artifacts untouched; no git commit/push/switch/restore.
