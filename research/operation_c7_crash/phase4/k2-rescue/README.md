# OPERATION C₇ CRASH — Phase 4 · seat `k2-rescue` (task-62)

**Task.** Monitor the relaunched corrected K2 SOS solve at s=.60, harvest value/x, verify feasibility/duality vs m₂(.60)=.093257070168; if it closes record a certificate; if short try CLARABEL/refinements; else extract the dual obstruction; check .56/.58. Anchor origin/main 8600bba · wick, CPU only, no commits. Scripts/logs in `/tmp/m1-global-cert/` (§6). Tags [Proved]/[Numerical]/[Idea]/[Refuted].

## 0. Bottom line

1. **[Numerical] Corrected K2 (Parrilo level-2, degree-8 SOS) does NOT close the n=2 gate.** At s=.60: dual bound .09312228, SCS-primal .09312628, candidate m₂(.60)=.093257070 → gap 1.31e−4 (K1 gap was 4.92e−4; K2 removes ~73%). At .58: .09215952 vs .09226539 (gap 1.06e−4). At .56: .09112714 vs .09116300 (gap 3.59e−5).
2. **[Phase-4 audit catch, fixed] The Phase-3 `k2_solve.py` had equality/inequality rows SWAPPED**: the 4324 type-(1,1,1,1) rows (where c≥0 slack belongs) were used as equalities, the other 1201 rows as inequalities. The harvested numbers .09312509/.09214649/.09112208 are still sound (they certify a different valid cone: SOS + nonneg monomials on the non-1111 types) but they are NOT K2. Assignment fixed (`k2_solve_s.py`: is4 → `<=`, non-is4 → `==`); all corrected numbers below are from the fixed cone. The qualitative verdict is unchanged (gap ~1.3e−4 at .60).
3. **Feasibility/duality verified (corrected .60 SCS, PID 2676304, 836 s, optimal_inaccurate)**: primal m=.09312628393, equality residual ≤2.2e−7, max inequality violation 5.68e−4, min PSD-block eig −4.0e−8; dual objective .09312228018 (normalized: λ·mult4=1.000000009), dual block min eig −3.2e−13, λ_ineq≥−6.4e−22. So **.0931223 ≤ K2* ≤ .0931263** (bracket width 4.0e−6). Same at .58: dual .09215875, primal .09215952 (width 7.7e−7); .56: dual .09112687, primal .09112714 (status optimal, width 2.8e−7).
4. **Dual obstruction**. The K2 dual is a near-feasible degree-4 pseudo-moment: 3412/4324 type-1111 λ_ineq>1e−7 and 1165/1201 equality-λ nonzero at .60; moment blocks PSD to 3e−13; value .09312228 < candidate .09325707. Hence no level-2 SOS certificate exists for m>~.0931223; K2's own optimum (~.093124) is the exact obstruction. The pseudo-moment is not realizable by an actual probability measure (that would be a counterexample beating the candidate).
5. **CLARABEL .60 failed** (cvxpy SolverError after ~10.5 min; called with max_iter=500); SCS is the only numeric source. Corrected .56 SCS returned status `optimal`; .58/.60 `optimal_inaccurate` (default SCS params in script: max_iters=20000, eps=1e−6).

## 1. K2 object and the constraint fix

Parrilo level 2: (Σ_i x_i²)²·Σ_{ab}M_{ab}x_a²x_b² ∈ SOS(quartics in x). After sign-flip averaging (Z₂)^49 + translation averaging (ℤ₇²):
  (Σ_i y_i)²(yᵀMy) = Σ_{α≤β} Q_{αβ} m_α(y)m_β(y) + Σ_{i<j} y_i y_j (yᵀ H_{ij} y) + Σ_{i<j<k<l} c_{ijkl} y_i y_j y_k y_l,
  y_i=x_i², m_α=y_i y_j, Q≽0 (1225×1225), H_{ij}≽0 (49×49), c≥0.
Block-diagonalized: 49 momentum Q blocks (15,325 real params) + 24 difference-class H blocks (29,400) ⇒ 44,725 params + m; constraints = 5525 degree-4 monomial orbits = **1201 equalities (types 4,31,22,211)** + **4324 inequalities (type 1111, c≥0)**. Coefficient map verified to 3.5e−11 (Phase 3).
Correct assignment (fixed): for E=is4 (4324 rows): (Ax)_e + m·mult4_e ≤ coeffW_e; for K=~is4 (1201): = . (A = coefficient map, 714,925 nonzeros.)
Swapped-assignment values (sound but different cone; label **K2′**): .56 .09112207666, .58 .09214649013, .60 .09312509066 (all optimal_inaccurate; 718 s / 718 s / 473 s) — i.e. K2′ ≈ corrected K2 − (5e−6..1.3e−5); no qualitative change.

## 2. Corrected K2 at .56/.58/.60 (candidate from the two-phase rational formula)

| s | candidate m₂(s) | DNN | K1 | K2 SCS primal | K2 dual bound | cand−dual |
|---:|---:|---:|---:|---:|---:|---:|
| .56 | .091162998 | .090851972 | .091080357 | .091127143 | .091126866 | 3.61e−5 |
| .58 | .092265388 | .090851972 | .091954625 | .092159520 | .092158753 | 1.07e−4 |
| .60 | .093257070 | .090851972 | .092765171 | .093126284 | .093122280 | 1.35e−4 |

Gap (candidate − K2 dual): .60 2.405e−3 (DNN) → 4.92e−4 (K1) → 1.35e−4 (K2). K2 removes ~73% of the K1 gap and still stops short.
The earlier .60 swapped-cone run (PID 2589603, log k2_060_scs_fixed2.log) gave m=.09312509066, `optimal_inaccurate`; post-check: eq residual ≤4.23e−6, ineq violation ≤5.22e−7, min block eig −1.77e−7, m from equality rows .093125103. (Kept for the ledger; not K2.)

## 3. Feasibility / duality verification (corrected SCS)

| s | status | time | eq res | max ineq viol | min block eig | m from eq rows | dual obj | gap(primal−dual) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| .56 | optimal | 741 s | 1.48e−7 | 1.18e−5 | −1.16e−7 | .09112714272 | .09112686586 | 2.8e−7 |
| .58 | optimal_inaccurate | 831 s | 1.52e−7 | 2.57e−4 | −2.55e−8 | .09215952015 | .09215875284 | 7.7e−7 |
| .60 | optimal_inaccurate | 836 s | 2.21e−7 | 5.68e−4 | −3.96e−8 | .09312628407 | .09312228018 | 4.0e−6 |

Dual check: normalized Σλ_e mult4_e = 1.000000009 (.60), 0.9999999928 (.58), 1.0000000001 (.56); dual PSD-block min eig −3.18e−13 (.60), −1.03e−12 (.58), −8.7e−14 (.56); λ_ineq min −6.4e−22 / −1.4e−21 / −2.3e−22 (≥0 to machine); dual support at .60: 3412/4324 λ_ineq>1e−7, 1165/1201 equality λ nonzero. Dual feasibility ⇒ K2* ≤ dual obj; primal approx feasibility (up to the ineq violation) ⇒ K2* ≈ .093124; both below candidate.
The SCS primal violation (5.7e−4 at .60 in one inequality row) is larger than the candidate gap: the *valid* numbers are the dual upper bound .09312228 (feasible to 3e−13) and the fact that SCS's primal ≈.0931263; neither exceeds candidate. Certifying K2* exactly from the SCS output would need a rationalisation of the blocks + slack (not done).

## 4. Obstruction statement / what it means for M1

- The n=2 global-optimality gate is **not closed by level 2**: after fixing the constraint assignment, K2 sits at ≈.093124 at s=.60 (candidate .093257), ≈.092159 at .58, ≈.091127 at .56. The obstruction is a **feasible K2 dual pseudo-moment** (degree-4, translation+symmetry averaged) with objective below candidate: moment blocks PSD to 3e−13, normalized, λ_ineq≥0; it is not realizable by a probability measure (else it would give a real p with pᵀW_s^{⊗2}p < m₂(s)).
- Consequently the IT-GAP chain stays conditional on global optimality for s>u₁; the next gate would be Parrilo level 3 (degree-10 SOS) or a non-SOS argument (P1/LC); K3 dimension would grow (degree-5 y-monomials), not attempted here.
- Independent global search (Phase 3) remains consistent: candidate is the best point found at .56/.58/.60.

## 5. Corrections ledger (this phase)

- **Equality/inequality swap in Phase-3 k2_solve.py** (found here): lines 109–112 used `is4` rows as equality, `~is4` as inequality. Fixed in k2_solve_s.py; all corrected runs use the fixed cone. The pre-fix runs were: .60 PID 2589603 (k2_060_scs_fixed2.log) and the .56/.58 prefixed runs (k2_056_scs.log / k2_058_scs.log, values .09112208/.09214649 — sound K2′ values). All four pre-fix processes are dead; no files overwritten by them after the fix (the fixed .56/.58/.60 wrote k2_sol_x_SCS_0.56/0.58/0.6.npy, k2_duals_SCS_*.pkl, k2_m_SCS_*.npy).
- CLARABEL .60 corrected: SolverError ('CLARABEL failed', after ~10.5 min, max_iter=500) — no value. Earlier CLARABEL on the pre-fix (wrong) cone was killed after ~11 min; no value.
- Phase-3 realification bug (already in Phase-3 README) is unrelated; corrected realification is eigenvalue-checked ([[A,−B],[B,A]] eigenvalues = those of Q, doubled).

## 6. Files (wick, /tmp/m1-global-cert/)

`k2_solve_s.py` (fixed cone; args s solver; saves x, m, duals per s), `k2_post.py` (residual/PSD check; args s tag), `k2_dual_analysis.py` (dual objective/feasibility), `k2_summary.py`.
Logs: corrected `k2_060_scs_fix3.log`, `k2_056_scs_fix.log`, `k2_058_scs_fix.log`, `k2_060_clarabel2.log`; pre-fix `k2_060_scs_fixed2.log`, `k2_056_scs.log`, `k2_058_scs.log`.
Solutions: `k2_sol_x_SCS_0.56.npy`, `k2_sol_x_SCS_0.58.npy`, `k2_sol_x_SCS_0.6.npy`; duals `k2_duals_SCS_0.56.pkl`, `k2_duals_SCS_0.58.pkl`, `k2_duals_SCS_0.6.pkl`; `k2_m_SCS_*.npy`; map `k2_map.npz`, `orb_reps.npy`.
Repro: `CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B k2_solve_s.py 0.60 SCS`; `python -B k2_post.py 0.60 SCS_0.6`; `python -B k2_dual_analysis.py 0.60 SCS_0.6`.
