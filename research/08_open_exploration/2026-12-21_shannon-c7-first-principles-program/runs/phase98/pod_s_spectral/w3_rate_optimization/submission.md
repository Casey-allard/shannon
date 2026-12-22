# W3 Phase-98 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase98). **Scope:** `runs/phase98/pod_s_spectral/w3_rate_optimization/` only. Pinned rules; no git/installs/pycache/outside writes.

## Key exact/rounding result
Exact Decimal baseline single-col A=n21 at p*=.5260475418008436:
**rate = 0.045075458809145327895062104727267680710067109733613033441707377264347585586202…**
vs target `.04507545880914533`: baseline is **below target by ≈2.105e−18**, pure rounding/truncation of target; float64 .04507545880914537 inverted sign. **Not a genuine new lower map.** No new map/factor strictly below baseline found.

## Generalized map / self-consistency
F2 `R'=R_B+Σ_y p_B(y)R_A(−Uy)`, `c_A/nA`; output pmax `H_{A,U}(μ)=max(pmax_B, max_k Σ_t μ_t q_{A,t}[k])`. For rank1 U=t_A⊗w, ℓ_w(y)=w·y, π_c distribution; H iterated p→fixed. Single-col e_j reduces Phase97 H; iid synthetic generalized-H and real B explored.

## Results
- **Explicit B=n21** (pmax .49685349459): best single j10 rate **.045076286441282046 > target**; 300 random+descent no improvement.
- **Explicit B=n30new** (pmax .51019044113): best single j22 rate **.045075908347573794 > target**; 100 random+descent no improvement.
- **Iid generalized H**: only single-coordinate e0 ≈ baseline; all multi-coordinate worse: e0+e1 .04559643; e0+2e1 .04683424; e0+e1+e2 .04603189; e0+2e1+3e2 .04784457. Reason coset table: c0 .94689781, c±1 .94630247(min), c±2 1.02585016, c±3 1.07097417; only ±1 below R0. Penalty condition for n21: `p1 −132.7 p2 −208.4 p3 > p_req≈.52604754179`; beating target needs >.526 mass on ±t* and negligible bad cosets; none found.
- **Ideal bounds:** n21 min/21=**.0450620225670575<target**; n12 min .046295>,n15 .045832>,n18 .045564>,n9 .046552>,n24 .045802> target; only n21 (and n42 below) ideal beats.
- **A=n42 (w2/v-w4):** R0=1.8934998254351374,Rmin=1.892904489177364 at (a=0,b=-t*); ideal rate **.045069154504222955<target**; effective at p* **.04507587262524264>target by4.14e−7**; requires min-coset mass **p_req=.5552415911466334>p*=.5260475418008436**. Needs multi-coset redistribution raising effective low-coset mass by .0292; no validated map found.
- **n63 bound-only** (minR42+R21min): ideal .04506677719/effective .04507339347 both <target, but actual coset min/achievable unconfirmed; no candidate claimed.
- n30/33/36/39/45/48/54/57/60 lower bounds >target; no A effective below baseline.

## What needed / guidance
A map must concentrate ≥p_req mass on the A minimum coset(s) without other cosets: n21 p_req≈.52604754 already attained by single-col p* (exact baseline rounding below target); genuine lower needs multi-column/nonlinear functional with effective min-coset mass >p* and negligible ±2/±3, or a generalized tower whose self-consistent pmax exceeds p*. n42 needs effective mass ≥.55524; p* insufficient. No such candidate found. Validation requires exact rank/hitting/D/coset-weighted Decimal+self-consistent fixed point. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged. Files README.md,submission.md/json,scripts/01_rate_bounds.py,outputs/01_rate_bounds.json/log.
