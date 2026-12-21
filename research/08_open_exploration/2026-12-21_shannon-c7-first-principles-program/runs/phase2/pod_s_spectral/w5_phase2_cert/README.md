# w5_phase2_cert — Phase 2 independent certification/falsification support (Pod S)

**Worker:** `c7-s-w5` · **Phase 2** · **Write scope:** this directory only.
Phase-0/1 directories were read-only inputs. No git, package installs, `__pycache__`,
protected paths or other-pod writes.

## Files

| Path | Purpose |
| :--- | :--- |
| `scripts/anchors_check.py` | Phase-0 anchor recheck (theta, alpha ladder, C5 powers, G27). |
| `scripts/hom_density_cert.py` | Exact rational reflexive hom-density identities (`t(F,G^refl)`), multiplicativity, complement counterexample, utility/monotonicity counterexample. |
| `scripts/reflexive_lp_repro.py` | Independent reproduction of lead's 9-F reflexive-monomial LP, with tight-constraint and dual-marginal/stationarity/complementarity checks. |
| `scripts/reflexive_counterexample.py` | Exact-rational-density validity counterexamples to the reflexive-monomial LP candidates on **disconnected** graphs. |
| `scripts/vsc_cert.py` | Independent variable-split closure VSC perspective SDP (`CLARABEL`+tight `SCS`), C5/C7/C5²/C7². |
| `scripts/phi_box_cert.py` | Exact `r_+(C5)=r_+(C7)=2`, rank-10 integer Gram cert for `r_+(C7²)≤10`, rank-146 cert for `r_+(C7⁴)≤146`, `sqrt(11)<theta`. |
| `scripts/inertia_bound.py` | Adjacency inertia bounds for C5,C7,C7bar,G27,C5²,C7^n (correct strong-product eigenvalue product formula). |
| `scripts/esh_recheck.py` | Independent Aut(C_p^d)-orbit counts for w3's ESH orbit files + C7² probe values vs exact `theta²`. |
| `scripts/asymmetric_corner_cert.py` | Exact-rational-bracket verification of w4 `C_lambda` thresholds/incompatibility (Kbar2 C3 witness etc.). |
| `scripts/verify_phase2.py` | Verification helper: candidate filter (delegates to copied Phase-0 `verify_candidate.py`), Kbar2 C3 witness, hom-density identities; `--selftest` / `--candidate`. |
| `scripts/phase2_audit_report.py` | Automated cross-check of all worker outputs vs our certifications; writes audit JSON + discrepancy list. |
| `scripts/{verify_candidate.py,rho2_eval.py,graphs.py,number_field.py}` | Read-only Phase-1 helpers copied here for reuse (no modifications to originals). |
| `outputs/anchors_recheck.json` | Phase-0 anchors recheck (PASS, no discrepancies). |
| `outputs/hom_density_cert.json` | Exact hom-density tables/identities/counterexamples. |
| `outputs/reflexive_lp_repro.json` | Reproduced LP, margins, tight constraints, dual marginals/stationarity/complementarity. |
| `outputs/reflexive_counterexample.json` | Disconnected-graph counterexamples (exact t, exact alpha). |
| `outputs/vsc_recompute.json` | VSC two-solver values/residuals. |
| `outputs/phi_box_cert.json` | Exact rank-2 factors, rank-10/146 Gram verification, sqrt11<theta. |
| `outputs/inertia_bounds.json` | Inertia table + comparison data. |
| `outputs/esh_recheck.json` | Orbit-count matches + ESH probe tolerance checks. |
| `outputs/asymmetric_corner_cert.json` | Asymmetric-corner threshold checks. |
| `outputs/phase2_audit_report.json` | Consolidated audit; **discrepancies list**. |
| `outputs/certification.md` | Human-readable full certification report. |
| `outputs/verify_phase2_selftest.json` + logs | Helper selftest and raw logs. |

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w5_phase2_cert
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/anchors_check.py
$PY -B -W error scripts/hom_density_cert.py
$PY -B -W error scripts/reflexive_lp_repro.py
$PY -B -W error scripts/reflexive_counterexample.py
$PY -B -W error scripts/vsc_cert.py
$PY -B -W error scripts/phi_box_cert.py
$PY -B -W error scripts/inertia_bound.py
$PY -B -W error scripts/esh_recheck.py
$PY -B -W error scripts/asymmetric_corner_cert.py
$PY -B -W error scripts/verify_phase2.py --selftest --json-out outputs/verify_phase2_selftest.json
$PY -B -W error scripts/phase2_audit_report.py
```

## Headline results

- **Anchors:** all Phase-0 anchors re-verified; no discrepancies (`anchors_recheck.json`).
- **Exact hom densities:** `t(K2,C5^refl)=3/5`, `t(K2,(C5²)^refl)=9/25`,
  `t(K2,C7^refl)=3/7`, `t(K2,(C7²)^refl)=9/49`; multiplicativity exact for
  `F∈{K2,K3,P3,C4}` on products.  Complement hom densities nonmultiplicative exactly:
  `t(K2,C5bar)=2/5`, `t(K2,(C5²)bar)=16/25 ≠ (2/5)²` — lead notes' `0.2/0.32` are
  half-values (`|E|/n²`); conclusion unchanged.
  `f=1/t(K2,G^refl)` fails validity at C5 (`5/3<2`) and C7 (`7/3<3`), and has an exact
  monotonicity counterexample `G=K2⊔K1 ≤_c H=P3` with `f(G)=9/5>9/7=f(H)`.
- **Reflexive-monomial LP:** lead 9-F optimum `f(C7)=3.5` reproduced; dual marginals
  (`y≤0`, nonzero only `C6=-1`, `edgeless=-0.154151`), dual objective = primal log to
  `2e-15`, stationarity `c-A^Ty` residual `6.4e-15`, complementarity `2.4e-15`,
  tight constraints recorded.  w2 extended 38-F LP gives `f(C7)=√10=3.1623` (and
  `3.258840754747` with `Theta_lo` input).  **All these minimizers fail validity on
  disconnected graphs:** exact `t` and exact component-α give e.g.
  `K2⊔K1⊔K1` (α=3) `f≈0.187` (w2 ext), `P3⊔K1` (α=3) `f≈1.470`, and for lead LP
  `K3⊔K1` (α=2) `f≈0.59`.  w2 also reports monotonicity failures on connected pairs.
  Hence the sub-θ reflexive-monomial points are **invalid**, not spectral points.
- **VSC:** `C5=2.00000008/2.00000000`, `C7=3.00000001/3.00000000`,
  `C5²=5` (exact sandwich), `C7²=10.936722073` (CLARABEL; tight SCS agrees to 3e-8;
  Phase-1 w4 default-SCS value was low by 2.5e-4).  Non-submultiplicative finite trap.
- **Phi_box:** `r_+(C5)=r_+(C7)=2`, `Phi_box=3` exact via integer rank-2 Gram factors +
  rank-1 non-bipartite proof.  `r_+(C7²)∈[9,10]` exact integer rank-10 Gram (all 980
  nonedges negative); `sqrt(11)<theta` exact.  `r_+(C7⁴)≤146` (all 2,785,160 nonedges
  negative) → `Phi_box≤147`, root 3.482>θ.
- **Inertia:** our corrected table matches w3 exactly: C7→3, G27→6=α, C7²→21,
  C7³→117, C7⁴→825 (bounds far above α).  `I+A` is not an admissible zero-diagonal
  adjacency for the bound.
- **ESH:** all 9 w3 orbit files match our independent orbit counts (p5d1 2/1/1,
  p7d1 4/4/3, p7d2 63/627/5061).  C7² probes k3/k4 = `11.006915728`/`11.006915716`
  exceed exact θ²=`11.006915699` by `2.9e-8`/`1.7e-8` → solver tolerance, **not**
  strict improvement.  w3's C7² θ entry is `1.5e-5` high (`optimal_inaccurate`).
- **w4 `C_lambda`:** exact brackets verify `C7 below θ ⇒ λ>7/(3θ)=0.703305421...`,
  Kbar2/C3 requires `λ≤1/2` (witness `(λ,λ)`, sum `2λ>1`), gap `0.2033054>0`;
  G27 window `[9/14,3/4]` lies inside forbidden λ>1/2.  Tensor-root values θ-tight.
- **w1:** 120 small type classes θ=α to `2e-10`; named H5(U) numerical θ/θ' (full vs
  orbital agree ~1e-5); `03c` row 1 is time-limited MILP (`alpha=67`, not exact).
  We did not re-solve the 120 orbital SDPs; labels recorded.

## Tolerance rules and discrepancies

Any raw solver value below exact `α(G)` (or below the certified `Θ_lo`) is numerical
noise, never a valid lower bound/witness; use `tol≥1e-4` for solver tables or exact
certificates.  Detailed discrepancies are in `outputs/phase2_audit_report.json` and
`outputs/certification.md`; the major ones are the invalid sub-θ reflexive LP points,
w2's missing disconnected-graph validation, the lead-notes complement normalization
factor 2, ESH raw values above θ² by ~1e-8, and w3's C7² θ value 1.5e-5 high.
