# qd-p1-w12 — Calibration of the degree-4 clique-localizer / NPA model on small m

**Agent:** `qd-p1-w12` (Pod 1, quantum upper) · **Lead:** `qd-pod1` · **Tree:** `tree-a7e8c2de89848c9d` · **Shared task:** `task-35`
**Status:** numerical calibration, honest negative on m=11 exclusion. Not a certificate.
**Scope:** wrote only under `runs/round1/pod1_quantum_upper/agents/qd-p1-w12/`; no git, no installs, no protected paths, no `__pycache__`/`.pyc`/binaries.

## TL;DR

1. **m=10 is classically feasible.** Exact HiGHS MILP gives `alpha(C7 ⊠ C7) = 10` with a verified 10-vertex independent set (`outputs/independent_set_m10.json`). No classical 11-set exists.
2. **Old degree-3 NPA-2 model (392 vars, 12 blocks, 53 eq, 44 ineq) solved with SCS:**
   - `max_p` at m=3,4,5,10: solved accurately, **p = 1/49 = 0.0204081632653** (to ~1e-15).
   - `max_p` at m=11: time-limited inaccurate point at **p = 0.0204026650** (~1/49 − 5.5e-6), min block eig −6.3e-5, res_pri 2.7e-4.
   - fixed `p = 1/49` feasibility at m=11: reaches p = 0.0204081632603 (within 5e-12 of 1/49), min eig −5.7e-5, eq residual 1.7e-9 — **near-feasible/inaccurate**.
   - fixed `p = 0.0005` at m=11: solved accurately feasible (expected; see semantics).
3. **Conclusion:** the degree-3 relaxation already admits pseudo-moments at m=11 with p ≈ 1/49, the same cap as m=10. The lead-reported cleaned reduced **degree-4 K-lift SCS diagnostic reaches p ≈ 0.020405** (tightened 746-equality model p ≈ 0.020408). Hence the **degree-4 clique-localizer K-lift is feasible at m=11 at the p=1/49 slice and does NOT exclude m=11**. It supplies only valid upper-bound inequalities, not an m=11 infeasibility/Farkas certificate.
4. **Surprise / semantic bug found:** CLARABEL `PSDTriangleConeT` uses **column-major** upper-triangle svec, while SCS 3.4 uses **row-major**. The prior w06 `clique_localizers._svec_rows_{real,complex}_psd` helpers are row-major — so the prior w06 full-K direct CLARABEL assembly handed CLARABEL permuted PSD rows (not the intended PSD matrices) for blocks of size ≥ 3. w02/direct_sdp `SvecBlock` is column-major and consistent with CLARABEL. Any cleaned/reduced model must match its solver's convention.

## Calibration table (SCS 3.4.0, diagnostic only)

Model: old degree-3 NPA-2 reduced (`npa3_data.build_npa3`; complex Hermitian blocks realified). SCS `eps_abs=eps_rel=1e-8`, `max_iters=300000`, `time_limit_secs=300`. Raw receipts: `outputs/old_degree3_scs.json`.

| m | task | SCS status | p | min block eig | eq max abs | ineq max viol | res_pri | time |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 3 | max_p | solved | 0.020408163265306 | −7.3e−16 | 1.3e−16 | −6.6e−18 | 8.7e−15 | 4.5 s |
| 4 | max_p | solved | 0.020408163265306 | −2.3e−17 | 2.0e−16 | 2.0e−15 | 1.8e−15 | 3.2 s |
| 5 | max_p | solved | 0.020408163280812 | −2.3e−13 | 8.6e−14 | 7.6e−10 | 7.6e−10 | 3.4 s |
| 10 | max_p | solved | 0.020408163263123 | −3.1e−11 | 8.7e−14 | 1.4e−15 | 1.6e−9 | 7.5 s |
| 11 | max_p | solved (inaccurate, time limit) | **0.020402665031** | −6.3e−5 | 2.6e−9 | −3.1e−10 | 2.7e−4 | 300.9 s |
| 3 | feas p=1/49 | solved | 0.020408163265 | −2.7e−9 | 1.3e−11 | 2.2e−12 | 9.7e−10 | 1.8 s |
| 4 | feas p=1/49 | solved | 0.020408163265 | −8.9e−10 | 3.4e−12 | 5.9e−13 | 2.5e−10 | 2.0 s |
| 5 | feas p=1/49 | solved | 0.020408163265 | −4.2e−9 | 1.4e−11 | 2.4e−12 | 9.5e−10 | 2.3 s |
| 10 | feas p=1/49 | solved | 0.020408163265 | −4.8e−19 | 1.6e−13 | 2.9e−13 | 1.2e−9 | 8.5 s |
| 11 | feas p=1/49 | solved (inaccurate, time limit) | **0.020408163260** | −5.7e−5 | 1.7e−9 | 3.3e−10 | 2.5e−5 | 300.5 s |
| 11 | feas p=0.0005 | solved | 0.000500000000 | −1.8e−9 | 1.4e−12 | 2.0e−10 | 2.8e−9 | 12.4 s |

The m=11 max_p/fixed-p runs are **time-limited inaccurate points**, not exact solutions. They are consistent with p=1/49 feasibility but are not certificates.

## Lead-reported degree-4 K-lift diagnostic

From lead `qd-pod1` messages (same pod; **not independently reproduced by w12** after the harness restart):
- cleaned reduced K-lift m=11 SCS: `p ≈ 0.020405`, dual `≈ −0.020403`;
- tightened 746-equality model m=11: `p ≈ 0.020408`.

This is within a few 1e-6 of 1/49 and shows the K-lift does **not** exclude m=11.

## Semantics: why the relaxation is feasible and what would be needed

- Normalization: `tau(X)=Tr(X)/d`, `tau(1)=1`. `H=sum_u A_i^u >= 0`, `H <= I`; `p=tau(A_a)`, `N p = tau(H) <= 1` (N=49). For a true standard POVM `H=I_d`, symmetry gives `N p=1`, i.e. **p=1/49** for every true m-message protocol in any dimension d.
- Therefore `p=1/49` is a complete WLOG **direct-feasibility slice**: infeasibility of the relaxed moment/localizer system at `p=1/49` would prove no m-message protocol exists (and would have a Farkas dual). Raw feasibility is trivial because the zero pseudo-moment (`p=0`, all non-identity moments 0, `M00=1`) is always feasible for every m and every lift; the feasible set is star-shaped around it (convex mix with evaluation-at-zero). Fixed small-p witnesses such as p=0.0005 are therefore expected and say nothing about m=11.
- `max p` is not `alpha*` and not an upper bound on `alpha*` in general: padding a protocol with zero dimensions scales non-identity moments by c<1, giving feasible pseudo-moments with any small p. At m=11, `max p ≈ 1/49` means the relaxation admits a d=1-like pseudo-moment even though no classical 11-set exists.
- **Farkas dual:** for m≤10 a primal feasible point exists at p=1/49 (classical independent set), so no Farkas infeasibility certificate can exist. At m=11 the old degree-3 SCS solve at p=1/49 yields dual objective ≈1e-7 ≈ 0, i.e. no dual ray with `b^T y < 0`; the point is near-feasible instead. No rational/interval dual was produced because there is no infeasibility to certify.
- **Expected role of the degree-4 localizer model:** it is a valid relaxation (its blocks are compressions of the degree-4 NPA moment matrix for valid PSD squares `(cH+dB_i(Q))^2`), but on this evidence it is too weak to exclude m=11: it is feasible at p≈1/49 for m=11. It can at most contribute valid inequalities toward a separate upper-bound argument (e.g. the still-open Gap Lemma strip inequality `Tr V_P <= 3`, `S_a >= 1`, `D>=9`), not a standalone `alpha*<=10` proof.

## svec-ordering check (important for any cleaned model)

`outputs/svec_convention_check.json`: for the PSD 3×3 block `[[1,.99,0],[.99,1,0],[0,0,1]]`:
- column-major svec: **CLARABEL Solved**, SCS infeasible;
- row-major svec: CLARABEL PrimalInfeasible, **SCS solved**.

`w02_direct_sdp.svec` is column-major; `w06._svec_rows_real_psd` is row-major. Hence the prior w06 full-K CLARABEL run (which passed row-major rows to Clarabel) enforced a permuted (wrong) PSD cone on all blocks of size ≥3. The w02 mode-X/E runs via direct_sdp were correctly ordered for CLARABEL (but numerically non-convergent). The lead's cleaned K-lift must use column-major for CLARABEL or row-major for SCS.

## Honest math assessment: does degree-4 localizer exclude m=11?

**No — on present evidence it only gives an upper-bound relaxation, not an exclusion.** The m=11 normalized feasibility problem (p=1/49) appears feasible (degree-3 time-limited pseudo-moment at p≈0.020408; lead K-lift SCS p≈0.020405/0.020408). Since p=1/49 is not excluded, no `alpha*(C7⊠²) <= 10` follows from this model. An exclusion would require either (a) a proof that the p=1/49 slice is infeasible with an exact Farkas dual `Y>=0` witness, or (b) a separate structural argument such as the Gap Lemma strip inequality. Neither was obtained here. The null result is robust across m=3..10 vs m=11: max-p is pinned at 1/49 on both sides.

## Files

| path | content |
|---|---|
| `scripts/scs_adapter.py` | SCS 3.4 adapter for `SDPData`; row-major svec; residual/eigen receipts |
| `scripts/run_old_degree3_scs.py` | runs old degree-3 max_p / fixed-p feasibility for m=3,4,5,10,11 |
| `scripts/check_svec_convention.py` | Clarabel vs SCS svec ordering + w02/w06 helper check |
| `scripts/find_independent_set.py` | exact MILP alpha(C7⊠C7)=10 + witness verification |
| `scripts/build_calibration_report.py` | assembles `outputs/calibration_small_m.json` |
| `outputs/old_degree3_scs.json` / `.log` | raw SCS receipts and log |
| `outputs/independent_set_m10.json` / `.log` | 10-vertex witness, alpha=10 |
| `outputs/svec_convention_check.json` / `.log` | convention tests |
| `outputs/calibration_small_m.json` | machine-readable summary of everything above |

## Reproduce

```bash
cd .../runs/round1/pod1_quantum_upper/agents/qd-p1-w12/scripts
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error run_old_degree3_scs.py --m 3 4 5 10 11 --tag old_degree3_scs --eps 1e-8 --max-iters 300000 --time-limit 300
$PY -B -W error find_independent_set.py
$PY -B -W error check_svec_convention.py
$PY -B -W error build_calibration_report.py
```

## Not done / limitations

- No independent degree-4 K-lift solve by w12 after the harness restart (lead-reported numbers labelled).
- Degree-3 m=11 results are time-limited SCS diagnostics, not certificates.
- m=2 not calibrated with the clique-localizer code (old degree-3 has 338 params at m=2 and the reduced block code requires m>=3 because the `OOdiff` message category is empty); conclusions concern m>=3.
- Gap Lemma strip inequality is outside this seat (other workers).
