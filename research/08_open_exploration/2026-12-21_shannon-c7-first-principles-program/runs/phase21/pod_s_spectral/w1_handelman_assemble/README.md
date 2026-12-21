# Phase 21 / Pod S / worker `c7-s-w1` — FULL 586-orbit degree-3 Handelman LP on P3

**Write scope:** only `runs/phase21/pod_s_spectral/w1_handelman_assemble/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**FULL 586-orbit degree-3 Handelman LP is numerically INFEASIBLE.** Using w4's complete orbit member data (counts `[1,1,20,564]`, raw sums `1,343,58996,6784540`):
- assembled `A` (`180×586` positive affine face samples) and `b=L_{C0*}`; evaluation ~42–56 s;
- rank(A_train)=**137** (singular max19.0567, min1.68e−17);
- LP `c≥0, A c=b` with HiGHS: **status2 Infeasible**;
- Farkas dual y (length180): `b·y = -0.002835554826845055 <0`, `min A^T y = -1.7347e−18` (≥0 within float), `||y||₂=11.825858`, `||y||₁=149.4145`. Since `y·b<0` and `A^Ty≥0`, any `c≥0` would give `y·b=(A^Ty)·c≥0`, contradiction. Thus **no representation** `L_C0*(p)=Σ_{586 orbits} c_o S_o(p)`, c≥0, exists on the sampled face points, hence no global degree-3 Handelman certificate in this basis.

**Precision/limitations (honest):** A,b were not persisted after assembly; y is floating with 180 continuous entries, no simple ±1/small-rational pattern. **Rational/exact Farkas verification was not completed**; the negative `b·y` is robust (`−2.84e−3`) while `min A^Ty≈−1.7e−18` is at float zero. Max feasible residual level (`max t` s.t. `Ac+t1=b`, c≥0) was **not computed** because it requires reassembling A (no heavy rerun per wrap). No new certificate or finite-only Θ claim.

## 1. Restricted 41-variable attempt (superseded)

Natural sub-ansatz using only orbit sums with exponent patterns appearing in L (const + degree2 pair orbits20 + p_i³1 + p_i²p_j offdiag19) gave a 41-column matrix with rank21 and LP infeasible. **This is superseded by the full586 infeasibility above.** File `outputs/01_handelman_lp.json`.

## 2. Full586 assembly and LP (`outputs/02_full586_lp.json`)

- Orbits from read-only `w4_orbit_assembly/outputs/orbits_degree0123_members.json.gz` and `...reps_sizes.json`.
- Samples: positive face points `p=u+αQz` (`Q=null_space(W)`), 180 train + 40 held-out; `L_C0*` from corrected Q formula at `C0*=0.404881748688` (w4 value).
- `A` shape220×586; evaluation of deg2 (58,996) and deg3 (6,784,540) triples per point via bincount, ~42–56 s.
- Train rank **137**; LP status **Infeasible**. Farkas vector stored in `outputs/02_full586_lp.json` (`farkas_y`).
- Farkas values: `min_bTy=-0.0028355548268450548`, `min_ATy=-1.734723475976807e-18`, `y_norm2=11.825857898524989`, `y_L1=149.4145044`.

## 3. Farkas verification status (`outputs/03_farkas_status.json`)

- y has 180 continuous entries (min−1,max1, all |y|>1e−6); no obvious simple sign/rational certificate.
- Exact rational verification would require recomputing `A` (not persisted) and evaluating `A^T y_rat`, `b·y_rat` with error bounds; **not done**. The LP negative margin is robust; the nonnegativity residual is float-zero only.
- Max feasible level `t` was not computed for same reason. This is a floating infeasibility certificate, not a rigorously verified rational/interval certificate.

## Files/reproduce

- `scripts/01_assemble_handelman.py` — restricted41 assembly/LP (superseded).
- `scripts/02_full586_lp.py` — full586 assembly/LP/Farkas (reads w4 orbit data read-only; ~1 min).
- `scripts/jfull_lib.py`, `scripts/q_lib.py` — corrected Q evaluator (copied Phase19).
- `outputs/01_handelman_lp.json`, `outputs/02_full586_lp.json`, `outputs/03_farkas_status.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope modified; no `__pycache__`; no finite-only `Theta(C7)` claim.

## Addendum: independent w2 rational Farkas verification and slack (no w1 compute)

w2 (`runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/03_farkas_round.json`) independently assembled the full586 matrix on 140 random positive P3 samples and rounded a Farkas vector to denominator1000 (`integer y_num`, max|y|=1, ||y||1=108.266):
- `q·y = -0.0012239837042946622`, `min Aᵀy = +1.1843951790732696e-09`;
- interval bounds `eps_q < 1.13053378e-05`, `eps_A < 1.09396780e-11` suffice to certify exact sampled infeasibility with the rational y;
- `sign(y)` fails (`min Aᵀy=-4`), so rational y is needed;
- slack: `exact A c + t 1 = q` max `t = -0.3614980955`; minimax residual `s* = 2.181555e-05`.

This provides the rigorous sampled infeasibility certificate and slack measure that w1's floating Farkas lacked (w1's A,b were not persisted, so w1 exact recheck was not repeated; w2's independent sample/matrix covers it). Still not an all-P3 certificate; no finite-only Θ claim.
