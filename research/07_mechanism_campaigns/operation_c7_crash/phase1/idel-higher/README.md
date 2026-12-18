# OPERATION C₇ CRASH — Phase 1 · seat `idel-higher` (task-44)

**Date** 2026-12-16 · **Anchor** origin/main `c247351` · **Host** wick (CPU only, no commits) · **Dir** `research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/`
**Read** CHARTER, PHASE0_SYNTHESIS + errata, phase0/number-theory-deep, phase0/red-team, STEP23 number_theorist, STEP23 synthesis.
**Tags** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Corridor unchanged: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Headline

1. **[Proved, computer-assisted] `D_pc(7,2)=10=α(C₇²)`.** Exact count-profile feasibility at n=2, M=11 is INFEASIBLE; M=10 is the 10-code. Two independent tests: a convex-hull LP certificate (margin 0.3248) and an exact CP-SAT search (INFEASIBLE, 354 s). Phase-count is strictly stronger than the trace integrality relaxation (and than Delsarte).
2. **[Correction to Phase 0] The claim `D_int(7,3) ∈ {33,34}` is wrong.** Explicit B₃-symmetric integer autocorrelations exist at C=34 and C=35 (full 343-point verification). So **35 ≤ D_int(7,3) ≤ 36 = ⌊θ³⌋**; likewise **35 ≤ D_int^≥(7,3) ≤ 36**. The live range is {35,36}, not {33,34}; the C=34 MILP timeout was not an infeasibility proof and the record dropped LP-feasible 35,36.
3. **[Numerical] e₁,e₂,e₃ integrality does NOT explain the n=2 gap.** e₁ integrality — and even e₁ restricted to the 30 realisable trace values — is FEASIBLE at M=11; a penalty search for e₂,e₃ integrality finds no point (not proved). What *does* kill: trace integrality + the quantitative positivity bound N̂(ξ) ≥ 0.018786 (min positive |z|²) → INFEASIBLE. The binding object is the full count-vector set T (realisability).
4. **[Numerical] IDel₃ pre-test: the real 3-point LP forbids nothing.** Its value is 36=⌊θ³⌋ (feasible at 34,35,36; infeasible at 37). For the symmetric 34-N and 35-N a real N₃ completion exists; an H-symmetric *integer* N₃ for the symmetric 35-N does NOT (HiGHS, 0 s). Integrality of N₃ is the only possible content.

## 1. D_pc(7,2)=10 — exact count-profile feasibility

**Reduction.** A count profile at n=2 assigns to each of the 8 projective classes [ξ] a count vector
n(ξ)∈Z≥0⁷, Σn_a=M=11; z(ξ)=Σ_a n_a ζ^a; the Galois triple
λ(ξ)=(|z(ξ)|², |σ₂z(ξ)|², |σ₄z(ξ)|²) is determined by n(ξ). Enumerating all 12376 compositions of 11
(8008 for M=10) gives **854 distinct triples T₁₁** (578 for T₁₀). All arithmetic is exact in
K=Q(ζ₇)⁺ = Q(e₁), e₁=2cos(2π/7), e₂=2cos(4π/7): basis (1,e₁,e₂), e₁²=2+e₂, e₂²=1−e₁−e₂, e₁e₂=−1−e₂.
Each triple is 9 integer e-coordinates (X=2λ). **Warning:** multiplication in K is not componentwise;
the correct encoding uses the 3×3 multiplication matrices of the 2cos values (a first attempt was wrong;
the final model was validated by checking that the 10-code's triples satisfy every equation exactly).
**Equations.** a(d)=(7ⁿM)⁻¹Σ_ξ N̂(ξ)ζ^{−ξ·d}; require a(d)=0 for d∈{(1,0),(0,1),(1,1),(1,−1)}
(4 symmetrised pairs) and a(0)=1. The zero conditions are 4×3=12 rational linear equations on the
8 triples (using kξ within a class: Σ_iΣ_r λ_{i,r}·(2cos(r ξ_i·d)) = −M²); a(0)=1 is the trace sum rule
Σ_{ξ≠0} N̂(ξ)=49M−M²=418 (3 more coords). Any count profile satisfies these 15 equations.

**Tests (all at M=11 unless noted).**
- **CP-SAT exact search** (`p1_cpsat_pc2.py`, OR-Tools 9.15, 16 workers): 8 variables with
  `AddAllowedAssignments` over the 854 triples + the 15 equations. **M=11: INFEASIBLE in 354.2 s**;
  M=10: FEASIBLE in 3.7 s. The model is only a relaxation (it omits a(d)≥0, a(d)≤1), so its
  infeasibility is a proof for D_pc. Model consistency: the 10-code's triples satisfy all 15
  equations exactly (`p1_check_mulmat.py`).
- **conv(T) LP** (`p1_convrelax.py`): replace each λ(ξ) by conv(T₁₁) (854 points in R³, 124 facets),
  keep a_D=0, sum rule, 0≤a≤1. **Infeasible**: minimising the worst hull violation gives
  t*=0.324752; at M=10 feasible t*=−0.806704. Dual certificate in `convt_farkas.npz` (HiGHS).
- **Sum rule is essential**: without a(0)=1 the zero equations alone are feasible at M=11 (found in 1.2 s).
- **M=10 profile**: the 10-code gives a valid profile exactly (a=N/M, cost 0) ⇒ **D_pc(7,2)=10**.
- Also: D_pc(7,1)=3=α (phase 0 exact enum; re-used, not re-run).

Relaxation ladder at n=2, M=11 (all are necessary conditions for a count profile):

| relaxation | status |
|---|---|
| Delsarte LP (θ²=11.0069) | feasible |
| trace integrality T_i,Q_i∈Z (sum rule) | feasible (zero conjugates) |
| + positivity N̂≥0.018786 | **INFEASIBLE** |
| e₁ restricted to the 30 realisable trace values | feasible |
| e₁,e₂,e₃∈Z | no point found (penalty 1.24), not decided |
| triple ∈ conv(T₁₁) | **INFEASIBLE** (margin 0.3248) |
| triple ∈ T₁₁ (count profile) | **INFEASIBLE** (CP-SAT, 354 s) |

## 2. e₁,e₂,e₃ integrality: what it does and does not do

- **Trace MILP with the sum rule** (`p1_trace_milp.py`, final form): T=[34,13,6,13,20,48,48,27],
  Q=[27,21,19,21,23,31,31,25] at M=11, feasible **only with zero conjugates**; e₂ is non-integral
  (e.g. class (1,4): triple 38.438, 0.133, 9.429 → e₂=368.79, e₃=48.17; (1,5): e₂=272.05; (1,2): 0.52).
  Matches the phase-0 diagnosis (their numbers 624.30/142.09 came from another feasible point of the
  same relaxation; the exact values depend on the solver vertex).
- **e₁ quantisation does not cut.** The realisable trace values are only 30 integers
  T ∈ {6,13,20,…,153,167,174,181,195,230,237,293,363} (≡6 mod 7). Imposing T_i in this exact set
  plus all LP constraints is **FEASIBLE at M=11** (`p1_e1set.py`, HiGHS). Its e₂ values are still
  non-integral (164.95, 211.31, 30.50, 31.63, 3.79). So e₁ quantization alone fails to kill.
- **Positivity quantisation kills.** For a count vector with 7∤M, z(ξ)≠0 (else all n_a equal ⇒ 7|M);
  the exhaustive enumeration gives min positive |z|² over all 12376 compositions = **0.018786**.
  Adding N̂(ξ)≥0.018786 to the trace MILP (sum rule, T,Q∈Z) is **INFEASIBLE** (HiGHS).
  Threshold scan (`p1_eps.py`): feasible at ε≤0.005, infeasible at ε≥0.01. (Strict positivity alone —
  ε→0 — is feasible: the quantitative constant matters, not just "no zero conjugate".)
- **e₁,e₂,e₃∈Z**: a penalty search over the LP polytope (SLSQP on Σ sin²πe, 30 random starts,
  `p1_eint_opt.py`) found best value 1.24 (no zero). On the T-fixed face of the e₁-restricted solution
  (`p1_face_pen.py`) the e₃ penalty reaches ~10⁻²³ (e₃ integral is easy) while the e₂ penalty stays
  ≥1.415. **[Numerical hint] e₂ integrality is a genuine further cut; whether e₁,e₂,e₃∈Z is
  infeasible at M=11 is NOT proved.**
- **Conclusion.** e₁,e₂,e₃ integrality in the elementary-symmetric sense is not the mechanism.
  The binding condition is the finite set T₁₁ — i.e. realisability of the triple as |z(ξ)|² of an
  actual count vector. Equivalent to the conjunction of the trace/norm arithmetic and positivity;
  the positivity constant 0.018786 is exactly what the trace relaxation misses.

## 3. D_int(7,3): {33,34} is refuted — 35 ≤ D_int(7,3) ≤ 36

Definition (Step 23): N:Z₇³→Z≥0, N(0)=M, N=0 on B\{0} (B={−1,0,1}³), N(d)=N(−d), Σ_dN(d)=M²,
N(d)≤M, N̂(ξ)≥0. (D_int^≥ = same with Σ_dN(d)≥M².)

- **B₃-symmetric ansatz works.** Let N(d)=f(type(d)) where type(d)=sorted(|d₁|,|d₂|,|d₃|)∈{0,1,2,3}³
  (20 types; 3 zero types). 20 integer variables, 20 Fourier inequalities (one per ξ-type),
  sum rule. `p2_sym.py` (HiGHS).
  - **C=34: FEASIBLE (equality)**: f₃₄=[34,0,12,1,0,4,3,6,2,5,0,3,3,4,4,2,4,2,5,2]
  - **C=35: FEASIBLE (equality)**: f₃₅=[35,0,11,6,0,6,1,6,3,2,0,2,3,4,5,4,6,1,4,4]
  - **C=36: INFEASIBLE** in this B₃-symmetric ansatz (both = and ≥); also for the smaller
    subgroups tested (S3-all, S3-even, C3-all infeasible; S3-id, C3-even, C3-id timed out at 120 s;
    S2-all, S2-even also timed out).
  - Independent check (`p2_verify.py`): full 343-point complex Fourier: min N̂=0.029212 (C=34),
    0.064129 (C=35); sums = C²; N=0 on B\{0}; max N ≤ C. ⇒ **35≤D_int(7,3)≤36**,
    **35≤D_int^≥(7,3)≤36** (LP bound θ³=36.517→⌊⌋=36).
  - No 34-N existed in the record: the record only had a timeout. The correct live question is
    35 vs 36, not 33 vs 34. If 36 (the LP floor) is attainable, the n=3 integer gap is empty.
  - Sharpen attempt: lift f₃₅: N₃₆=N₃₅+u, Σ_reps u=35, N̂₃₅+1+A u≥0 (`p2_lift36.py`, 158 int vars, HiGHS).
    At the 600 s limit: no feasible point and no infeasibility proof (~2.6e4 nodes, gap 15%).
    **C=36 is open** (symmetric ansatz infeasible only).
- (D_int(7,2)=10=α unaffected; D_int(7,1)=3.)

## 4. IDel₃ pre-test: the real 3-point LP does not forbid anything

Built the full real 3-point LP over (N,N₃) (`p3_idel3_lp.py`): N₃(d,e)=#{x:x,x+d,x+e∈C} with
S₃-symmetry + negation; orbits of pairs: 9976 total (2102 forced zero, 7874 nonzero); marginals
Σ_eN₃(d,e)=M·N(d) for all 343 d; N₃(d,0)=N₃(d,d)=N(d); N₃≥0; N sum rule Σ_dN(d)=M²; N̂≥0.

- **LP feasibility: M=34,35,36 FEASIBLE; M=37 INFEASIBLE ⇒ LP value = 36 = ⌊θ³⌋**
  (= floor of the Delsarte LP; adding the N sum rule is essential — without it 37 was still feasible).
  ⇒ *the real 3-point LP forbids no 34-N (nor 35,36-N)*; it gives no improvement.
- **Fixed-N pre-test**: for the symmetric f₃₄ and f₃₅ (and all 423 nonzero H-orbits of pairs,
  H=⟨B₃,S₃⟩, 564 pair orbits) the real N₃ completion LP is feasible. So the LP sees no obstruction.
- **Integrality bites in the symmetric sector**: the H-symmetric **integer** N₃ MILP for f₃₅ is
  **INFEASIBLE in 0.0 s** (HiGHS, `p3_sym_n3.py`; 423 integer vars, 52 equations). LP feasible but
  integer infeasible ⇒ the only content of IDel₃ is the integer N₃ completion.
  (LP solution is fractional; full 7874-var integer N₃ MILP was not attempted.)
- **Status**: IDel₃(7,3) ≤ D_int(7,3) ∈ {35,36}; the natural conjecture is now IDel₃(7,3)=35 or
  lower. T2's "does the real 3-point LP forbid every 34 N?" → **NO**. It forbids none; the
  integer completion is essential.

## 5. What remains of the integrality route

- **n=2 is settled**: D_pc(7,2)=10; the obstruction is genuinely the count-vector set T₁₁ (not
  e₁-integrality, not trace integrality, not positivity alone). This is a finite-n fact: it does not
  give a rate.
- **n=3 has lost its tooth**: D_int(7,3)≥35 (LP floor 36); D_pc(7,3) not computed (count-vector
  enumeration at M=34 is ~C(40,6)≈3.8M compositions per class — feasible but heavy).
  If D_int(7,3)=36 then D_int(7,3)=⌊θ³⌋=the Delsarte floor (no integer gap at n=3); the arithmetic
  route would then rest on a gap appearing at larger n.
- The e₂-integrality hint: e₁ quantisation is feasible; e₂ quantization is where the trace face
  might still be cut (not proved). Positivity+trace is the confirmed cut.
- **Needed for a corridor move** (unchanged): a proof that D_int(7,n) ≤ (θ−ε)ⁿ infinitely often
  (or any L_int<θ), or an all-n substitute. Nothing here supplies one. The honest reading:
  the integrality route is *weaker* than recorded at n=3 (35 not 33) and *still open* only through
  finite-n integer programmes; no exponential arithmetic gap has been exhibited.

## 6. Files and reproduction (wick, CPU only, no commits)

- `p1_cpsat_pc2.py` — exact CP-SAT count-profile feasibility (M=11 INFEASIBLE 354 s; M=10 feasible).
- `p1_convrelax.py` — conv(T) LP (infeasible margin 0.3248; M=10 feasible); `p1_farkas.py` — dual certificate.
- `p1_trace_milp.py` — final trace MILP (sum rule); `p1_eps.py` — positivity threshold scan;
  `p1_e1set.py` — e₁∈30-value set MILP (feasible); `p1_eint_opt.py`, `p1_face_pen.py` — e₂,e₃ penalty searches.
- `p2_sym.py` — B₃-symmetric D_int witnesses f₃₄, f₃₅ + C=36 infeasible; `p2_verify.py` — independent verification;
  `p2_lift36.py` — C=36 lift MILP; `p2_sub.py` — subgroup-symmetry C=36 tests; `p2_dint3.py` — SA for ≥ (no find).
- `p3_idel3_lp.py` — real 3-point LP; `p3_fixed.py` — fixed-N N₃ LP; `p3_sym_n3.py` — H-symmetric N₃ LP/MILP.
- `p1_face_ranges.py`, `p1_face_rand.py`, `p1_e2_target.py` — e₂/e₃ range sampling and targeted e₂-integer search;
  `results.txt` — raw run summary; `p1_check_mulmat.py`, `p1_check_cpsat.py` — model-consistency checks on the 10-code; `p1_exact_witness.py` — exact K-arithmetic check (superseded: its point lacked the sum rule; kept only as a warning).
- Logs: `lift36.log`, `p2_sub.log`, `eint_opt.log`, `sa_ge_C34.log`; data: `convt_farkas.npz`, `pc_M10_sol.json`, `eint_best_a.npy`.
- Repro: `CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=8 /home/callard/shannon/.venv/bin/python -B <script>`.

## 7. Bottom line

**D_pc(7,2)=10 is now a theorem (finite exact check). D_int(7,3)∈{33,34} was wrong: 35≤D_int(7,3)≤36. e₁,e₂,e₃ integrality does not explain the n=2 gap; the count-vector realisability set T does. The real 3-point LP is blind (value 36=floor θ³). The integrality route at n=3 is weaker and less promising than recorded; no all-n gap is in sight.**