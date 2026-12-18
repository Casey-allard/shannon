# Q-Ψ closure (Step 21, task-6): certified type-LP + primal-OA variant

Seat: `qpsi_cert` (qpsi-cert).  Work dir: `/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/`.
All computations run on wick, CPU only (CUDA_VISIBLE_DEVICES=""), scipy-HiGHS 1.18.1 / numpy 2.5.5.
Do not commit/push. This directory is the only thing written.

## TL;DR

- **Q-Ψ answer: the symmetrised Delsarte type-LP is strength-blind for d=1..12.**  At all 54
  feasible (d,T) cells the optimum equals θ^d (θ=3.3176672073940954; max |ratio−1| = 3.01e−13,
  |drop| ≤ 2.5e−14), i.e. **no exponential drop, no drop at all**.
- **Boundary resolved exactly.** T_max(d) = 0,1,1,2,3,3,4,4,5,6,6,7 = ⌊0.6d⌋ for d=1..12.
  The two HiGHS status-4 cells (d=11 T=7; d=12 T=8) are **infeasible**, not unresolved: exact
  rational Farkas certificates verified in Q(α) (integer multipliers Q=10⁴, 0 violations over
  353 / 443 non-edge types).  d=12 T=9,10 follow by monotonicity.
- **The task's literal 'primal OA' derivation is false** and its LP is an invalid overkill:
  OA strength does not force a_t = Mult(d;t)2^w/7^w; counterexample OA(7,2,7,1)={(i,2i)}; and
  the formula contradicts the edge constraint a_(d−1,1,0,0)=0 at T=1 for every d.
  The *correct* primal-OA constraints (projected difference distributions uniform) have the
  same row space as the spectral OA rows and the same optimum θ^d — no sharper type-level LP.
- **C5 gate G1 passes** (no overkill): all feasible C5 cells stay at √5^d (ratios 1 to 5e−15
  for d≤11).  One numerical caveat at d=12 (see Caveats).
- Correction to the brief: the LP boundary is **strictly below** the Rao-bound threshold at
  every d≤12 (e.g. d=12: LP 7, Rao allows 9) — it is not literally 'the Rao wall'.

## 1. The LP (normalised form actually solved)

Types t=(n0,n1,n2,n3), Σn_i=d; frequency types m likewise.  K_m(t) = [y^m x^t](Σ λ_i(j)y_i x_j)^d / Mult(d;t),
λ_0(j)=1, λ_i(0)=2 (i≥1), λ_i(j)=2cos(2πij/7).  Verified: K_0(t)=1, K_m(0)=N_m,
N_t=Mult(d;t)2^{t1+t2+t3}, N_t K_m(t)=N_m K_t(m) (exact in Z[α], α=2cos(2π/7)).
LP variables a_t≥0; a_(d,0,0,0)=1; a_t=0 on edge types (t1>0,t2=t3=0);
  Delsarte:   Σ_t a_t φ_m(t) ≥ 0   for all m≠0,      φ_m(t)=K_m(t)/N_m ∈[−1,1] (symmetric);
  OA(T):      Σ_t a_t φ_m(t) = 0   for all m≠0, wt(m)=m1+m2+m3 ≤ T;   maximize Σ_t a_t.
Row-normalising by N_m (φ=K/N) is an exact rewrite of the pilot's row-scaled K.  Symmetrisation
over D7 wr S_d is exact (averaging a feasible pair law preserves every constraint).

## 2. Independent validation (01_validate.py → results/01_validation.json)

- Exact DP over all degrees 0..d in Z[α] (integer triples, α³+α²−2α−1=0); float DP cross-check;
  K divisibility by Mult(d;t) exact.
- V1 Σ_m K_m(t)=7^d δ_{t,0}: exact all d; float max error 1.5e−8 at d=12 (relative ~1e−18).
- V2 orbit-weighted symmetry N_t K_m(t)=N_m K_t(m): **exact** all d (integer triple arrays equal).
  (The naive Mult(d;m)K_t(m) symmetry is false — pilot's 'sym_mult' fields record that.)
- V3 K_0(t)=1, V4 K_m(0)=N_m: 0 error all d.  V5 d=1 K = λ matrix: 0 error.
- V6 brute character sums: d=1,2,3 max abs err 1.6e−15, 9.8e−15, 4.1e−14.
- V8 real witnesses: k2 10-set min Delsarte 0.0694, max |T1 Fourier| 2.0196 (a_T1=1.2);
  k3 33-set 0.1444 / 3.1019 (0.848); k4 108-set 0.02281 / 0.374 (0.370).  All edge mass 0, a_0=1.
  None of these witnesses is OA strength 1 (consistent with the pilot).

## 3. Grid (04_grid.py → results/04_grid.json)

54 optimal cells, all value = θ^d:  max |V/θ^d−1| = 3.01e−13,  drop δ ∈ [−2.5e−14, 1.7e−14].
Primal residuals: a≥0, edge mass 0, anchor 1, min Delsarte ≥ −2.60e−9, max |OA residual| 3.54e−9.
Dual certificates (HiGHS duals y,v): y = −ineqlin.marginals ≥ −6.94e−8 (clipped ≥0),
E^T v − D^T y ≥ 1 with min slack −8.57e−9; v_anchor − V ∈ [−1.67e−7, 7.43e−8].
After bumping v_anchor by δ=8.6e−9 the dual is feasible → certified upper bound θ^d+8.6e−9.

| d | T_max (opt, all =θ^d) | first infeasible T | Rao max T | #opt |
|---|---|---|---|---|
| 1 | 0 | 1 | 1 | 1 |
| 2 | 1 | 2 | 1 | 2 |
| 3 | 1 | 2 | 3 | 2 |
| 4 | 2 | 3 | 3 | 3 |
| 5 | 3 | 4 | 5 | 4 |
| 6 | 3 | 4 | 5 | 4 |
| 7 | 4 | 5 | 5 | 5 |
| 8 | 4 | 5 | 7 | 5 |
| 9 | 5 | 6 | 7 | 6 |
| 10 | 6 | 7 | 7 | 7 |
| 11 | 6 | 7* | 9 | 7 |
| 12 | 7 | 8* | 9 | 8 |

`*` HiGHS status 4 (numerically unresolved) → settled by exact Farkas below; d≤10 first-infeasible
cells are HiGHS status 2.  `Rao max T` = largest T≤d with Σ_{i≤T/2} C(d,i)6^i ≤ θ^d.
The LP boundary is strictly tighter than Rao at every d (so 'boundary at the Rao wall' in the
brief is not literally right; it is an LP-only wall).  T_max=⌊0.6d⌋ is empirical for d≤12.

## 4. Exact resolution of the two status-4 cells (03_farkas_cert.py, qpsi_exact.py)

Farkas form: for feasible a (a≥0 non-edge, a_i0=1) a dual ray satisfies, with u≥0,
  Σ_m u_m φ_m(t) + v_anchor·1_{t=i0} ≤ 0 for every non-edge t  and  v_anchor>0  ⇒ contradiction.
Found via L1-minimising strict (margin-1) Farkas LP, rounded to common denominator Q=10⁴,
then **verified exactly in Q(α)**: sign of every c0+c1α+c2α² by certified rational α-bracket
(α∈[ALO,AHI], width 10⁻⁶⁰, f(lo)<0<f(hi), f'>0) and interval refinement.
- d=11 T=7: Q=10000, nD=363, nO=119, 353 non-edge targets, 0 violations, 0 zero-slack.
- d=12 T=8: Q=10000, nD=454, nO=164, 443 non-edge targets, 0 violations, 0 zero-slack.
- Therefore d=12 T=9,10 (and all higher T) are infeasible by monotonicity; also d=11 T=8 was
  HiGHS-status-2 infeasible and d=12 T=10 too.
Certificates (integer U,V plus row index lists) are in `results/03_farkas_certificates.json`.

## 5. The 'primal OA' variant (06_primal_oa.py → results/06_primal_oa.json)

**Literal formula [Refuted].**  OA(T) ⇏ a_t = Mult(d;t)2^{w(t)}/7^{w(t)}.
Counterexample: W={(i,2i) mod 7} is OA(7,2,7,1) (each coord is a permutation) and is an
independent set in C7²; its weight-1 difference counts are 0 (a_t=0 for all three weight-1
types), whereas the formula gives 4/7 each.  OA controls *projected* difference distributions
(equivalently the spectral vanish), not full difference counts.
**Literal LP [infeasible, not a drop].**  For every d=1..12, t=(d−1,1,0,0) has weight 1, is an
edge type (a_t=0), and the formula forces a_t=2d/7>0 ⇒ contradiction already at T=1.
The same edge-type contradiction kills the C5 literal analogue at T≥1 (overkill); so the
literal variant cannot be read as evidence of a drop.

**Correction.**  The correct primal-OA constraints are: for all s≤T and all projected types τ
of size s,  Σ_t a_t[∏ C(t_i,τ_i) − C(d,s)·Mult(s;τ)2^{w(τ)}/7^s]=0  (projected difference
distribution uniform).  Computed for (2,1),(4,2),(6,3),(8,4),(10,6),(11,6),(12,7): these rows
have the same rank as the spectral OA rows (e.g. d=8 T=4: 34=34, stack 34; d=10 T=6: 83;
d=12 T=7: 119; projection has more redundant rows: 329 vs 119).  The LP with projection rows
only gives the same optimum θ^d (for d=12 T=7 proj-only hit numerical status 4 but the both-set
LP gives 1778254.193744 vs 1778254.193767, ratio 1−1.3e−13).  So the symmetrised Q-Ψ LP is
*already* the full primal-OA LP; there is no sharper type-level primal-OA relaxation.

## 6. C5 analogue gate G1 (05_c5_gate.py → results/05_c5_gate.json)

Same construction with q=5 (3 classes, λ_i(j)=2cos(2πij/5)); validation V1–V4 and brute d≤2 pass.
tmax(C5): 0,1,1,2,2,2,3,4,4,4,5,5.  **All feasible values equal √5^d** (max |ratio−1| 5.3e−15,
d≤11): no overkill; the OA constraints never drop C5 below its known certificate.  This is
Gate G1 passed.  Caveat: at d=12 T=0..5 HiGHS returns ratio 1+1.465e−6 (even at tol 1e−8) —
an isolated solver-tolerance artefact (the LP value cannot exceed θ(C5)^d); flagged, not
investigated.  Implication for Q-Ψ: the strength-blindness is not an artefact of C7's algebra.

## 7. Prior art (diagnostic, from archive_search + review docs; not re-fetched online)

- **Rao 1947** (J. Roy. Statist. Soc. Suppl. 9, 128–139): OA lower bound N ≥ Σ_{i≤T/2} C(d,i)(q−1)^i.
  Used only for the comparison column above; LP boundary is stricter here.
- **Delsarte 1973** (Philips Res. Rep. Suppl. 10): association-scheme LP / dual-distance constraints —
  the framework of this LP.  **Bierbrauer–Gopalakrishnan–Stinson 1998** (Bull. ICA 22, 17–24):
  LP duality for OAs and codes; classical, no C7 strength-blind question.  Levenshtein (1998) universal bounds.
- Repo: `research/02_discovery_stages/stage16/wedge2_d4/c1_forensics.py::build_orbit_system` (D7 wr S_d orbit Delsarte, d=4, T=0;
  the same object at d=4); `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/sift/verify_cycle30_sift.py` (unsymmetrised
Delsarte + F7-linear Z/3Z-MacWilliams); `upper_attack_v6/gen21` Thm W2-1 (1st-moment shift-averaging /
MRRW1 collapse at level 1) and gen21 Las_2^+/Las_3^+ status.  Archive queries run:
`"orthogonal array"`, `"Rao"`, `"dual distance"`, `"build_orbit_system"`, `"symmetrised Delsarte"`.
Novelty claim: the C7 strength-blind measurement and the exact boundary certificates, not the LP machinery.

## 8. Files

- `qpsi_lib.py` — types, float and exact Z[α] DP for K, N_t, edge mask, validation helpers.
- `qpsi_exact.py` — certified α bracket + exact sign of c0+c1α+c2α².
- `01_validate.py` → `results/01_validation.json`
- `02_probe_lp.py`, `02b_resolve.py` — status-4 probing, solver variants, dual-ray extraction.
- `03_farkas_cert.py` → `results/03_farkas_certificates.json` (exact rational Farkas certs).
- `04_grid.py` → `results/04_grid.json` (full grid, residuals, dual summary).
- `05_c5_gate.py` → `results/05_c5_gate.json`.
- `06_primal_oa.py` → `results/06_primal_oa.json`.
- `results/07_extra_checks.json` — Rao thresholds, rank-stack equality, C5 d=12 note.
- `_hello.py`, `_dbg.py` are scratch artifacts; ignore/delete.

Reproduce (wick): `cd .../qpsi_cert && CUDA_VISIBLE_DEVICES="" /home/callard/shannon/.venv/bin/python -u 01_validate.py`
(then 03, 04, 05, 06; ~2–10 min total; 04 is the long one).

## 9. Caveats / what remains

1. Optimal-cell values are **numerical LP** results (residuals above), not exact algebraic
   certificates.  Only the two boundary infeasibility cells have exact rational (Q(α)) certificates.
   The duals are solver duals verified numerically; not rationalised.  A rational primal/dual
   certificate in Q(α) for the θ^d equality at T>0 is still open (not needed for the no-drop
   conclusion at this precision but would be the gold standard).
2. We did **not** find an analytic proof of why the LP is strength-blind; the table d≤12 is
   empirical.  (d≥13 untested.)
3. C5 d=12 ratio anomaly 1+1.465e−6 (solver tolerance) — unresolved; does not affect d≤11.
4. 'Rao wall' wording in the brief corrected: LP boundary is strictly below the Rao threshold
   (table above); T_max=⌊0.6d⌋ is an empirical 12-row pattern.
5. No genuine drop was found; no message-to-lead escalation was triggered by a drop.
6. No new spectral point / 368-set here (other seats). No source files modified; no commits.
