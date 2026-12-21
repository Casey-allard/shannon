# w5_h3_verify — Phase 5 independent certification for H3 / Q²

**Worker:** `c7-s-w5` · **task:** `task-74` · **tree:** `tree-6be26c8968d658d3`
**Write scope:** only `runs/phase5/pod_s_spectral/w5_h3_verify/`. Prior phases and
other pods read-only. No git/installs/pycache/protected writes.

## Files

| Path | Purpose |
| :--- | :--- |
| `scripts/h3_cert.py` | Independent Q construction; verifies Phase-3 Q² 21-set (21 points, indices, 210 pairs, 0 conflicts); reads Phase-4 ρ₂(Q) bounds; derives exact H3 lower bound on C. |
| `scripts/phase5_audit.py` | Audit: H3 arithmetic, calibration anchors C5/C5²/C7²/G27 via own B&B + C5² witness, Phase-5 worker scan, w4 `01_q21_and_C_bounds.json` cross-check. |
| `scripts/verify_phase5.py` | Helper: wraps `verify_phase4` candidate filters (C5,G27,Q validity/submultiplicativity, √21 lower) and H3 exact arithmetic; `--selftest`. |
| `scripts/{graphs.py,number_field.py,verify_candidate.py,rho2_eval.py,verify_phase4.py,hom_density_cert.py}` | Read-only helpers copied for reuse (originals untouched). |
| `outputs/h3_cert.json` + `.log` | Q² 21-set, ρ₂ bounds, exact H3 C interval, calibration. |
| `outputs/phase5_audit.json` + `.log` | Audit + worker crosscheck + discrepancies. |
| `outputs/verify_phase5_selftest.json` + `.log` | Helper selftest and H3 arithmetic values. |

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w5_h3_verify
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/h3_cert.py
$PY -B -W error scripts/phase5_audit.py
$PY -B -W error scripts/verify_phase5.py --selftest --json-out outputs/verify_phase5_selftest.json
```

## Certified results

### 1. Phase-3 Q² 21-set (`outputs/h3_cert.json`)
With own `Q=Cay(Z7²,S_H)`, `S_H=π({-1,0,1}³\{0})`:
`runs/phase3/.../q2_21set.json` has **21 distinct points**; point-index encoding
matches `indices_Q2`; all **210 pairs** in `Q boxtimes Q` (strong product) checked
with own adjacency: **0 conflicts**. Hence `alpha(Q^2)>=21` (exact lower bound).

### 2. Phase-4 ρ₂(Q) bounds and H3 arithmetic
From w1 outputs:
- lower `rho2(Q)>=alpha(Q)=4` exact (Phase-4 α(Q)=4 verified);
- w1 rounded-dual upper `rho2(Q)<=4.006566105809835` (`objective 4.00001 +
  sum_abs_stationarity_residual 0.00655610581`; dual blocks min eig `8.24e-6>0`,
  valid under `|x_U|<=1`). Primal CLARABEL `3.99999998948` is 1.05e-8 below 4
  (`optimal_inaccurate`) — tolerance noise; lower bound remains exact 4.

For H3 `rho2(G⊠H) <= C rho2(G) rho2(H)`:
`rho2(Q²)<=C rho2(Q)²` and `21<=alpha(Q²)<=rho2(Q²)` imply
`C >= 21/rho2(Q)² >= 21/r_upper²`:
- exact rational lower **`280000000000000000000000000000 /
  214034292802989145985882436363 = 1.3082015799109814...`** ≥ **1.30819**;
- if `rho2(Q)=4` exactly: **`21/16 = 1.3125`**;
- theta-separation at `rho2=4` requires `C < theta(Q)/4 = 1.304188688185...`;
  even with our `rho2` upper bound, the strict sufficient threshold is
  `C < theta(Q)/rho2(Q) <= theta(Q)/4 = 1.3041887`.
- **Incompatibility exact:** `C_lower=1.30820158 > 1.30418869`, gap
  `0.00401289 > 0`. Therefore H3 with `C<=5/4=1.25` or any `C<1.3041887` is
  **dead**; any H3 constant must satisfy `C>=1.30819`. H3 itself remains open;
  no all-n Theta bound is claimed.

### 3. Worker outputs and cross-checks (`phase5_audit.json`)
At audit time Phase-5 Pod S worker output present: **only w4_h3_cert**
(`w1_h3_theory` had script only; w2/w3 no outputs yet).
- w4 `01_q21_and_C_bounds.json`: size 21, unique, 210 pairs, 0 conflicts,
  independent true; its `C_lower_rational` **exactly matches ours**
  (`280.../214...`), decimal `1.3082015799109814` matches; conditional
  `rho2(Q)<=4 ⇒ C>=21/16=1.3125` recorded. No discrepancy.
- w1/w2/w3 witnesses: no files to reproduce at audit time; audit scanned and found
  none. No alpha(G²) MILP witnesses for other graphs were present in pod_s
  outputs; none promoted.
- **Calibration anchors independently verified:** C5 α=2, θ=√5; C5² α=5 exact
  B&B with valid 5-set witness `{(i,2i mod5)}`; C7² α=10 exact B&B; G27 α=6 exact
  B&B (θ=9, H_f≤7 prior rank-7 cert).

## Discrepancies / tolerances
- w1 ρ₂ CLARABEL primal `3.99999998948` below exact α=4 by 1.05e-8
  (`optimal_inaccurate`) — do not report rho2(Q)<4; exact lower is 4. SCS
  `4.0000001627` above.
- ρ₂ upper `4.00656610581` is a **numerical rounded-dual** bound (blocks PSD to
  `8.24e-6`, stationarity residuals); it is not an exact rational certificate.
  Using rounded `4.00657` gives slightly weaker C lower `1.30819904`, still
  `>1.3041887`.
- w4 cross-check consistent; no contradictions found. w1/w2/w3 outputs absent at
  audit time (not an error; simply no claims to certify yet).
- H3 is open; the C lower bound only refutes H3 constants below 1.30819 and the
  earlier `C=5/4` conditional route. No finite-only C7 claim.
