# Phase 21 submission — `c7-s-w1`: full 586-orbit degree-3 Handelman LP

**Scope:** Phase 21, Pod S, task-132. Write scope only this directory.
**Verdict:** full586 orbit-sum degree-3 Handelman LP is **numerically infeasible**; rank137; Farkas `b·y=-0.0028355548`, `min A^Ty≈-1.7e-18`. No exact/rational Farkas verification and no max-feasible-residual computed (A,b not persisted; no heavy rerun). No finite-only Θ claim.

## 1. Full586 assembly

Read-only w4 orbit data: counts by degree `[1,1,20,564]`, raw member sums `1,343,58996,6784540`. Using w4 member arrays, we evaluated all586 orbit sums at 180 random positive affine face points `p=u+αQz` (plus40 held-out), at `C0*=0.404881748688`; `L_C0*=Q/m²` from corrected formula. Assembly time ~42–56 s; A shape220×586.

Results:
- train rank **137** (`sv_max=19.0567`, `sv_min=1.6759e−17`);
- HiGHS LP `c≥0, Ac=b`: **Infeasible** (status2);
- Farkas vector y (length180): `b·y=-0.002835554826845055<0`, `min Aᵀy=-1.7347e−18` (float zero), `||y||₂=11.825858`, `||y||₁=149.4145`, entries in [−1,1].
Thus no nonnegative c over all586 orbit sums matches L at these face points; hence no global degree-3 Handelman identity in this basis (modulo floating assembly).

## 2. Restricted41 attempt (superseded)

Basis const +20 degree2 pair orbits +p_i³ +19 type(2,1) ordered-pair orbits: 41 columns, rank21, LP infeasible. Superseded by full586 result; kept in `outputs/01_handelman_lp.json`.

## 3. Precision limitations / not done

- A,b were not persisted after full assembly; y is floating with 180 continuous entries (no simple ±1/rational pattern). **Exact/rational Farkas verification not performed**; rational rounding cannot be checked without reassembling A. Robust negative `b·y` but `min Aᵀy` is only float-zero.
- **Max feasible residual level** `max t s.t. Ac+t1=b,c≥0` not computed for same reason.
- Hence this is a floating numerical infeasibility/Farkas certificate, not a rigorous rational/interval certificate. Exact reassembly/verification remains the next audit step; no certificate claim.

## 4. Files

- `scripts/01_assemble_handelman.py`, `scripts/02_full586_lp.py`, `scripts/jfull_lib.py`, `scripts/q_lib.py`.
- `outputs/01_handelman_lp.json`, `outputs/02_full586_lp.json` (includes saved `farkas_y`), `outputs/03_farkas_status.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.

## Addendum: w2 rational Farkas/slack

Independent w2 assembly on 140 random positive P3 samples gives a rational Farkas y (denom1000; `y_num` in `w2_gram_or_dual/outputs/03_farkas_round.json`):
`q·y=-0.0012239837042946622`, `min Aᵀy=+1.1843951790732696e-09`, `max|y|=1`, `||y||1=108.266`; sufficient interval bounds `eps_q<1.13053378e-05`, `eps_A<1.09396780e-11` certify exact sampled infeasibility. `sign(y)` fails (`min Aᵀy=-4`). Slack: `max t` with `A c+t1=q` is `-0.3614980955`; minimax residual `s*=2.181555e-05`. This supplies the rigorous sampled-infeasibility/slack piece; w1's floating Farkas is consistent. Not an all-P3 certificate; no finite-only Θ claim.
