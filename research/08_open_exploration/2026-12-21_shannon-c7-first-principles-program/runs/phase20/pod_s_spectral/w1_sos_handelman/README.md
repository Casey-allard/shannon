# Phase 20 / Pod S / worker `c7-s-w1` — symmetry-reduced SOS/Handelman certificate attempt for `Q_{C0*}≥0` on `P3`

**Write scope:** only `runs/phase20/pod_s_spectral/w1_sos_handelman/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No actual SOS/Handelman certificate and no dual gap were produced.** We implemented/evaluated the corrected cubic `Q_{C0*}` at `C0*=.4048817487`, verified it is positive on known face points (min at H `L=Q/m²=.0022247374838`, p_outer `.0022248112`), found no P3 negative in random/SLSQP searches, and formulated the symmetry-reduced degree-3 Handelman LP. **Exact size:** group `G=F7³⋊signed coordinate perms`, order 16464; monomial orbit counts degree0..3 are `[1,1,20,564]`, i.e. **586 nonnegative orbit variables**; equality constraints are G-invariant polynomial coefficients in `z` (dim218), not assembled; LP/SDP not run. Remaining obstruction is assembly/solve of that 586-variable LP (or sparse Gram w2), no certificate claim.

## 1. Corrected `Q_{C0*}` and values (`outputs/01_C0star_values.json`)

`L_C0(p)=Q_C0(p)/m²=1−lnC0−C_full(p)/C0−target(p)` with corrected identity `Q=m²(1−lnC0)−(1/C0)Σp_xp_y²W_xy²−m ln(1/u1)Σp_xp_yW_xy a`.
At `C0*=0.4048817487`:

| point | C_full | target | L_C0* |
| :--- | ---: | ---: | ---: |
| **H n3** | .5878471828 | .4500370470 | **.002224737484** |
| p1³ n3 | .3575138405 | .4135814927 | .607570697476 |
| p1⊗p2 n3 | .4350501641 | .3663793558 | .463269206900 |
| uniform n3 | .0478297518 | .9293091787 | .856718409642 |
| H×H n6 | .3455643103 | .9000740940 | .150591726362 |
| uniform n6 | .002287685 | 1.8586183573 | .039891620638 |
| p_outer n6 | .0175382888 | 1.8586183573 | .002224811201 |

**Correction to Phase19 w1 claim.** Our earlier statement “no fixed C0 works globally” was based only on testing `C_H=.5878` and an arbitrary midpoint `Cstar=.6542`; it is **wrong**. w4’s optimized `C0*=.4048817487` makes all five known points positive (H min `.0022247375`, p_outer `.0022248112`). The tangent cubic route is not obstructed by known points; certificate remains open.

## 2. P3 search at C0* (no negative found)

- 30 random LP vertices: min `L=.4456905733`, max `.5542702565`.
- SLSQP from uniform: stays uniform `L=.8567184096`.
- SLSQP from .99H+.01uniform: min `L=.002224737469` at H (status4 numerical boundary; p_min −7e−14).
- SLSQP from random starts (valid): `.23220255`, `.24845841`, `.27072820`; one run diverged to infeasible huge negative (ignored).
All valid points positive; H is sampled minimum `.00222473748`. No counterexample to `Q_C0*≥0` on P3 found; not a proof.

## 3. Symmetry-reduced Handelman formulation (attempted; not solved)

Face parameterization `p=pH+Bz`, z∈R218; inequalities `g_i(z)=pH_i+(Bz)_i=p_i≥0` (343).
Degree-3 Handelman ansatz on P3:
```
Q_C0*(z) = Σ_{|α|≤3} c_α ∏_{i=0}^{342} g_i(z)^{α_i},   c_α ≥ 0.
```
Q is invariant under `G=F7³⋊(sign flips × S3)`, order **16464**. Averaging any representation gives orbit-sum coefficients. Exact Burnside orbit counts of monomials in p_i/g_i:
degree0:1, degree1:1, degree2:20, degree3:564 → cumulative **586 nonnegative orbit variables**. A nonsymmetric degree≤3 basis would have ~6.8M monomials; symmetry reduction to586 is the tractable target.

**Not completed:** expanding the 586 group-orbit sums in the z polynomial basis and matching Q's invariant coefficients (dense orbit sums up to16464 terms) was not assembled before wrap; no LP/SDP solver was run for Handelman. Therefore we have **no certificate, no solver objective/status, no dual gap/separation vector**. Exact remaining task: build the 586-column constraint matrix in an invariant polynomial basis (or use w2 sparse Gram SDP), solve feasibility, and if infeasible extract a dual certificate; if feasible verify coefficient identity and PSD/nonnegativity rigorously.

## Files / reproduce

- `scripts/jfull_lib.py`, `scripts/q_lib.py` — copied Phase19 exact Q/R_full evaluator.
- `outputs/01_C0star_values.json`, `outputs/02_handelman_status.json`.
- `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
