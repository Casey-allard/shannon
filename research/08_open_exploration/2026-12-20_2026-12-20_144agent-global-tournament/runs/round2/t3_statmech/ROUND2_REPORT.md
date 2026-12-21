# Round 2 T-3 (ORD-6) — fresh all-d statistical-mechanics / entropy mechanism: ROUND2 REPORT

**Tree:** `c5f2cc0dd3e255de` · **Task:** `task-18` (`r2-t3,reallocate`) · **Pod:** `pod1_transplant` · **Subteam:** `statistical_mechanics`
**Directory:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/` · **Headcount:** 4 (pod1-statmech + p1d-w1..w3; no new agents spawned)
**Gate:** `2026-12-20-v7` (all 18 candidate `gate_result.json` freshly rerun; see `ROUND2_GATE_RERUN.json`)
**Verdict:** `killed` — **0 survivors**, **0 v7 passes**, **18 candidates all `passed:false`**. No all-d bound below `vartheta(C7)`.

## 1. Roster and deliverables

| Agent | Role | Status | Candidates | v7 passes | Directory / key artifacts (under this workstream root) |
|---|---|---|---:|---:|---|
| `pod1-statmech` | subteam lead; signed multi-fugacity combination + positive/alternating exact kills | `killed` | 1 | 0 | `contrib/pod1-statmech/` (`submission.json`, `README.md`, `script.py`, `output.json`, `candidates/*`) |
| `p1d-w1` | worker: alternating/complex single-fugacity family + exact algebraic v7 kill | `killed` | 5 | 0 | `contrib/p1d-w1/` (`submission.json`, `README.md`, `script.py`, `output.json`, `candidates/*`) |
| `p1d-w2` | worker: entropy route inventory (annealed, Tsallis, signed inclusion-exclusion) | `killed` | 3 | 0 | `contrib/p1d-w2/` (`submission.json`, `README.md`, `script.py`, `output.json`, `candidates/*`) |
| `p1d-w3` | worker: fermionic determinant / Ihara zeta / matching / Pfaffian / monomer-dimer candidates | `killed` | 9 | 0 | `contrib/p1d-w3/` (`submission.json`, `README.md`, `script.py`, `output.json`, `candidates/*`) |

Every agent directory contains `submission.json`, runnable `script.py`, captured `output.json`, `README.md`, and candidate dirs with `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`. Full per-file SHA-256 hashes are recorded in `ROUND2_REPORT.json → members[].deliverables` and `candidate_gate_verdicts[].{evaluate_sha256,gate_result_sha256}`.

## 2. Candidate gate verdicts (gate `2026-12-20-v7`)

| Candidate id | Owner | v7 passed | # failed | Failed checks |
|---|---|---:|---:|---|
| `P1D-W1-ALT-HC-BEST` (`contrib/p1d-w1/candidates/alt_hardcore_best_min_slack/`) | p1d-w1 | False | 6 | `gate0.known_lower_bound.P3`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate3.C7_below_vartheta` |
| `P1D-W1-ALT-HC-LAM500` (`contrib/p1d-w1/candidates/alt_hardcore_lambda_500/`) | p1d-w1 | False | 6 | `gate0.known_lower_bound.P3`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `P1D-W1-CX-451P73-E0P1` (`contrib/p1d-w1/candidates/complex_451p7319_e0p1/`) | p1d-w1 | False | 6 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `P1D-W1-CX-500-E0P05` (`contrib/p1d-w1/candidates/complex_500_e0p05/`) | p1d-w1 | False | 6 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `P1D-W1-CX-BEST` (`contrib/p1d-w1/candidates/complex_best_complex/`) | p1d-w1 | False | 6 | `gate0.known_lower_bound.P3`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate3.C7_below_vartheta` |
| `T3-P1D-W2-ANNEALED-ENTROPY-500` (`contrib/p1d-w2/candidates/annealed_entropy_500/`) | p1d-w2 | False | 6 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `T3-P1D-W2-SIGNED-IE-R2-L2` (`contrib/p1d-w2/candidates/signed_ie_r2_l2/`) | p1d-w2 | False | 5 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `T3-P1D-W2-TSALLIS-QLOG-Q2-L100` (`contrib/p1d-w2/candidates/tsallis_qlog_q2_l100/`) | p1d-w2 | False | 19 | `gate0.known_lower_bound.C5_sq`, `gate0.known_lower_bound.C7`, `gate0.known_lower_bound.C7_sq`, `gate0.known_lower_bound.C7_x_Cbar7`, `gate0.known_lower_bound.P3`, `gate0.known_lower_bound.C4`, `gate0.known_lower_bound.P6`, `gate0.known_lower_bound.C9`, `gate0.known_lower_bound.Pet`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.validity.Kbar_2`, `gate1.validity.Kbar_3`, `gate1.validity.Kbar_4`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` |
| `R2-P1D-W3-FERMION-DET-MASS` (`contrib/p1d-w3/candidates/det_mass_signed/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-IHARA-ZETA-LOOP` (`contrib/p1d-w3/candidates/ihara_zeta_loop/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-MATCHING-POLY` (`contrib/p1d-w3/candidates/matching_polynomial/`) | p1d-w3 | False | 5 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C7_x_Cbar7`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-PFAFFIAN-MONOMER-DIMER` (`contrib/p1d-w3/candidates/pfaffian_monomer_dimer/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-QUAD-SPECTRAL-DET` (`contrib/p1d-w3/candidates/quadratic_spectral_det/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-SIGNED-HC-COMPLEX` (`contrib/p1d-w3/candidates/signed_hc_complex/`) | p1d-w3 | False | 5 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-SIGNED-HC-NEG-T01086` (`contrib/p1d-w3/candidates/signed_hc_negfugacity/`) | p1d-w3 | False | 5 | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-SIGNED-MONOMER-DIMER` (`contrib/p1d-w3/candidates/signed_monomer_dimer/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `R2-P1D-W3-VERTEX-DET` (`contrib/p1d-w3/candidates/vertex_det_correction/`) | p1d-w3 | False | 4 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `P1D-R2-SIGNED-MULTIFUGACITY-6A` (`contrib/pod1-statmech/candidates/signed_multifugacity/`) | pod1-statmech | False | 3 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3` |

Key values (full 14-key vectors in `ROUND2_REPORT.json` and each `output.json`):
- Lead `P1D-R2-SIGNED-MULTIFUGACITY-6A`: C5=2.2514865, C7=3.2948646, Cbar7=2.1638773, C5_sq=5.0343598, C7_sq=10.0687042, cross=7.0806990; passed gate v6, fails current v7 on P3<=Kbar_2 (2.0137462>2), C4<=Kbar_2 (2.0909536>2), P6<=Kbar_3 (3.2243409>3).
- w1 `P1D-W1-ALT-HC-LAM500` (z=-500): C5=2.2593824, C7=3.3135419, Cbar7=2.3135420; fails Cbar7<=C5, P3/C4/P6 monotonicities, C5_sq/C7_sq submultiplicativity. `P1D-W1-CX-500-E0P05`: C5=2.2585726, C7=3.3126972, Cbar7=2.3126973; fails Cbar7<=C5, P3/C4/P6, C5_sq/C7_sq.
- w2 `T3-P1D-W2-ANNEALED-ENTROPY-500`: C5=2.2592982, C7=3.3137617, Cbar7=2.3134403; fails 6 checks. `T3-P1D-W2-SIGNED-IE-R2-L2`: C5=8.243174, C7=12.542790, Cbar7=15.173794; fails 5 checks. Tsallis q=2: values ~1.01, fails 19 checks.
- w3: `R2-P1D-W3-SIGNED-HC-NEG-T01086`: C7=8.058907, Cbar7=9.847543, C5=5.755875; `R2-P1D-W3-SIGNED-HC-COMPLEX`: C7=4.211226; `R2-P1D-W3-FERMION-DET-MASS`: C7=12.850457; `R2-P1D-W3-IHARA-ZETA-LOOP`: C7=4.698873; `R2-P1D-W3-MATCHING-POLY`: C7=6.092085; `R2-P1D-W3-SIGNED-MONOMER-DIMER`: C7=7.120122; `R2-P1D-W3-PFAFFIAN-MONOMER-DIMER`: C7=6.061840. All fail v7.

## 3. Exact no-go results (written proofs / exact integer algebra)

1. **Positive hard-core free energy is dead for every `lambda>0`.** `I_Cbar7(lambda)-I_C5(lambda)=2lambda+2lambda^2>0`, so `F_HC(Cbar7;lambda)>F_HC(C5;lambda)` violates `gate0.monotonicity.Cbar7_le_C5`. Also `Z_{G⊠H}>=Z_G Z_H` because `I x J` is independent in `G⊠H`, so positive log-partition functionals are superadditive; `F_HC>=alpha`; `C5^2` fails submultiplicativity for `lambda>57.9113865`.
2. **Real alternating fugacity is dead for every `lambda>2`.** `phi_alt(G;lambda)=log|I_G(-lambda)|/log(lambda-1)`. Exact factors: `P3` difference `=-(2lambda-1)(lambda-2)` on `(2,tau)` and `-lambda` on `(tau,inf)` ⇒ `phi_alt(P3)<2`; `C4` diff `lambda(lambda-2)>0` ⇒ `C4>2`; `P6` diff `lambda(3lambda^2-7lambda+3)>0` ⇒ `P6>3`; `I_Cbar7(-lambda)-I_C5(-lambda)=2lambda(lambda-1)>0` with both positive ⇒ `Cbar7>C5`. On `lambda in (1,2)`, `C5<0<sqrt5`.
3. **Whole single-fugacity complex family is killed under v7.** `phi_z(G)=log|I_G(z)|/log|1+z|`. v7 anchors+monotonicities force `phi(P3)=phi(C4)=2` and `phi(P6)=3`. With `w=1+z=a+ib`, the `P3=2,C4=2` equations eliminate to resultant `16 a (a-1)^2 (a+1)=0`; the only real candidates `a=±1,b=0` give `z=0,-2` where `|1+z|=1` and `log|1+z|=0` (undefined); `a=0` gives `b^2=-1/3` nonreal. Deterministic complex scans: w1 181×181 grid + 4 refinements (0 passes), w3 7920 points (0), lead 6420 points (0).
4. **v7 anchor squeeze and anchor-algebra kills.** v7 requires `P3,C4>=2`, `P6>=3` and `P3,C4<=Kbar_2=2`, `P6<=Kbar_3=3`, so `phi(P3)=phi(C4)=2, phi(P6)=3` for every normalized functional with `phi(Kbar_m)=m`. Matching polynomial: `P3=2` forces `x=2`, then `mu_C4(2)=2` gives `phi(C4)=1≠2`. Negative real fugacity: `P3=2` forces `t=1/2` in `(0,1)`, then `phi(C4)=1`. Signed monomer–dimer: unique anchor solution `z=-1/3, beta=1/ln3`, but `M_C9(-1/3)=0` exactly, so `phi(C9)=-infinity`. No admissible anchor point in these families.
5. **Annealed/Tsallis entropy is dead for every parameter.** For all `lambda>1`, `Z_Cbar7(lambda)=1+7lambda+7lambda^2 > 1+5lambda+5lambda^2=Z_C5(lambda)`, so `ln Z/ln lambda` violates `Cbar7<=C5`; `C7<theta` needs `lambda>463.6771` while `C7_sq`/`C5_sq` submultiplicativity need `lambda<=182.6849`/`66.1585`; empty window. Every Tsallis `q!=1` has the same increasing-log monotonicity failure; `q>1` fails `Kbar_m` anchors, `q<1` fails `C7<theta` and submultiplicativity.

## 4. Killed ideas / families (all `killed`)

- Positive hard-core free energy `F_HC` — exact monotonicity kill ∀`lambda>0`.
- Real alternating fugacity `log|I_G(-lambda)|/log(lambda-1)` — exact kill ∀`lambda>2`.
- Whole single-fugacity complex family — exact v7 algebraic kill; scans 0 passes.
- Annealed entropy `ln Z_G(lambda)/ln lambda` and Tsallis q-log — exact monotonicity/empty-window kills; candidates fail 6/19 checks.
- Signed Möbius/edge inclusion–exclusion truncations — r=1 negative, r=2 overestimates and fails 5 v7 checks.
- Matching polynomial, negative fugacity, signed monomer–dimer, Pfaffian monomer–dimer, fermionic determinant, Ihara-zeta loop, vertex+determinant, quadratic spectral determinant — anchor-algebra kills or 0/155k scan passes; all candidates fail v7.
- Signed six-fugacity cumulant combination (lead) — passed v6, fails v7 monotonicity P3/C4/P6, and is an off-gate false upper bound: `alpha(K_{1,3})=3 > phi=2.9337607`; 275 alpha-violating graphs among 1099 labelled graphs on 1..5 vertices.
- Geometric mixtures `theta^{1-a-b} F_HC^a H^b` over 287 signed H × 160 weights — 45920 points, 0 passes.
- Shearer/Körner/complement entropy → fractional clique cover `3.5>theta`; Rényi/Sibson → `2.5/3.5`; BP/loop corrections tree-local/dilute; signed clique LP → `alpha`.
- **All 18 candidates** (table above) under gate v7. No survivor, no Θ(C7) bound moved.

## 5. Exploration coverage (numerical; exact kills above)

- w1 complex single fugacity: 181×181 grid + 4 refinement rounds, 0 passes; best min-slack −0.23071 at r=408.424, θ=2.0517 rad.
- w3: fermionic determinant 72000 pts; Ihara zeta 18000; vertex+det 6000; quadratic spectral det 220; matching 1800; signed monomer–dimer 38640; Pfaffian monomer–dimer 10668; complex fugacity 7920; negative real fugacity 400; mixtures 45920 — **all 0 v7 passes**.
- w2: entropy route ledger (positive hard-core, signed/alternating Shearer, Rényi/Sibson/Tsallis/negative-order, Körner/graph entropy, signed/complex Gibbs, Möbius/Ursell, BP/loop-correction) mapped to Buckets 1/3/7/9/18/28; none survives.
- Lead: deterministic complex grid 6420 pts, 0 v7 passes; all 1099 labelled graphs on 1..5 vertices checked for `phi>=alpha` (275 violations for the signed combination); off-gate star `K_{1,3}` refutation.

## 6. Prior art / closed buckets

Closest buckets named by workers: **28** (Lee–Yang / independence & matching polynomials), **7** (entropic/tree-locality), **1** (nonnegative packing/Shearer), **3/10** (spectral/fermionic determinant), **18** (Bohr/Fourier), **14/24** (3-tensor functors). Signed-cancellation candidates are not fixed-level Lasserre/Terwilliger SDP, not ℓ2/Hilbert/PSD, not field/submodular/Haemers rank, not degree-2 RLT/Shor, and not scalar 3-tensor functors. Round-1 kills (`F_HC`, θ-mixture, cluster truncation, Lee–Yang radius, Mayer virial) remain frozen and were not modified.

## 7. Artifact index and hygiene

- Machine-readable aggregate: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/ROUND2_REPORT.json`; fresh gate rerun ledger: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/ROUND2_GATE_RERUN.json`.
- Agent dirs: `contrib/pod1-statmech/`, `contrib/p1d-w1/`, `contrib/p1d-w2/`, `contrib/p1d-w3/`; each has `submission.json`, `README.md`, runnable `script.py`, captured `output.json`, plus candidate directories.
- All 18 candidate `gate_result.json` are fresh under `2026-12-20-v7` (`passed:false`); all reverified by the lead in `ROUND2_GATE_RERUN.json` (exit 2, 0.11–0.44 s each).
- Env lock: `CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`. Round-1 artifacts and protected paths untouched. No `__pycache__` or compiled binaries. No git commit/push/switch/restore.

## 8. Bottom line

No fresh all-d statistical-mechanics/entropy mechanism below `vartheta(C7)` survives. All signed families tested either have an exact algebraic/monotonicity obstruction or merely pass an earlier finite gate and are refuted by the current v7 monotonicity checks / an elementary off-gate `alpha` or `Cbar7<=C5` violation. The correct next step, if any, is to construct a signed object satisfying the v7 anchor squeeze `phi(P3)=phi(C4)=2, phi(P6)=3` **and** `phi>=alpha` on all small graphs **and** a genuine all-graph/all-d submultiplicativity proof; none is known.
