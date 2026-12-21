# qd-p1-w06 — direct m=11 feasibility / homogeneous Farkas SDP

**Pod 1 (quantum upper `alpha*(C7⊠²) <= 10`), tree `tree-a7e8c2de89848c9d`,
shared task `task-35`.**
**Status: formulation + exact/float small-dimension harness + interface spec;
NO Farkas certificate and NO `alpha*(C7⊠²) <= 10` claim.**

## What is delivered

| file | role |
|---|---|
| `FARKAS_SPEC.md` | full rigorous specification: homogenized cone `C`, direct `p=1` feasibility problem, homogeneous Farkas dual, exact `α*(C7⊠²)≤10` / m=11 mapping with no max-p objective, Slater/strictness conditions, as-built status, w07/w08/w17 interface. |
| `scripts/farkas_formulation.py` | reference library: `AffineSDP`, `ConicProblem`, `build_direct_from_affine`, `psd_block_from_full`, `load_w06_export`, CLARABEL bridge, exact `Fraction` `ExactReducedSDP` / `check_exact_direct_farkas` / `check_exact_raw_farkas`, exact direct↔max-p dual mapping (`D=0`), `as_built_trivial_point_check`. |
| `scripts/run_selftests.py` | fast 7-test synthetic harness (exact feasible/infeasible SDPs, homogenized strict Farkas, degenerate non-strict case, rejection controls, CLARABEL cross-checks). |
| `outputs/selftest.json` | captured self-test results (all 7 pass). |
| `scripts/validate_asbuilt_m11.py` | read-only load of prior `w06` m=11 export: raw `x=0` feasibility, vacuous raw Farkas proof, naive `p=1` trap, homogenized direct system dimensions/hashes. |
| `outputs/asbuilt_m11_check.json` | captured as-built validation (no solve/certificate claimed). |
| `submission.json` | machine-readable summary for the pod lead. |

## Formulation in six lines

Raw reduced affine K-lift: `E x = f`, `G x >= h`,
`B_k(x)=B_{k,0}+Σ x_iB_{k,i} ⪰ 0`, with `p=c^T x=τ(A_i^u)` and `c=e_p`.
Homogenize with `τ=τ(1)` and `ξ=(x,τ)`:
`E x - fτ = 0`, `G x - hτ >= 0`, `τB_{k,0}+Σx_iB_{k,i} ⪰0` (a closed
convex cone `C`).  The direct m=11 problem is `C ∩ {p=1} = ∅`; every genuine
m=11 protocol has `p=1/(49d)>0` and scales to `p=1`, and every `C` point
with `p=1` has `τ>=49` and scales back to a raw feasible point with `p>0`.
Farkas: `Y=(y_E,y_N,λ,Z_k)∈K^*`, `A^TY=0`, `b^TY=y_N<0` (normalize
`y_N=-1`).  This maps with `ν=-y_N` to the max-c dual with `D=0` exactly;
there is **no max-p objective** in the direct proof.

## Key honest findings

1. **The raw affine feasibility system is vacuous.**  The as-built `w06`
   m=11 K-lift has `x=0` feasible (`E·0=0`, `-h>=0`, `B_k(0)=B_{k,0}⪰0`), so
   no raw Farkas certificate can exist (`b^TY = <Y,s(0)> >= 0` for every
   dual-feasible `Y`).  The previous max-p SDP always has `p*>=0`, and its
   dual objective `D` is `>=0`; the schema margin `11-D` is bookkeeping only.
2. **Naive `p=1` in the raw variables is unsound.**  `Np<=1` forces
   `p<=1/49`; setting `p=1` with `τ(1)=1` fixed contradicts that single
   inequality (slack `-48`).  The homogenizing variable `τ` must stay free.
3. **As-built m=11 status (lead-provided SCS context).**  SCS diagnostics on
   the full K-lift reach `p≈0.0204` and on the tightened 746-equality model
   `p≈0.020408≈1/49`, so `C∩{p=1}` **appears feasible** for this model.
   Hence no Farkas exclusion exists for it, and none is claimed here; the
   K-lift is not tight enough to exclude m=11.  This worker did not run
   CLARABEL/SCS on the full 4,957-variable model.
4. **Strictness matters.**  A certificate must have `y_N<0` exactly.  A
   non-strict ray `y_N=0` is not a proof: T5 in `outputs/selftest.json` is a
   concrete infeasible homogenized toy with only `y_N=0` rays (non-closed
   cone image), where CLARABEL returns `NumericalError`.  For the converse
   "infeasible ⇒ strict certificate" one needs a closed-image / Slater-type
   qualification or facial reduction.

## Self-test summary (`outputs/selftest.json`)

All 7 tests pass:

* T1 feasible moment-like raw/direct SDP; CLARABEL `Solved`, raw point
  recovered by `x/tau` (`p≈0.3297>0`).
* T2 pure PSD infeasible; exact Farkas `Z=diag(0,1)`, margin `-1`;
  CLARABEL `PrimalInfeasible`, `b^Tz≈-1`.
* T3 mixed equality+inequality+PSD infeasible; exact rational dual
  `y_E=1, λ=6/5, Z=[[1,-3/5],[-3/5,1]]`, margin `-1/5`;
  CLARABEL `PrimalInfeasible`.
* T4 homogenized strict Farkas toy (`y_E=1,y_N=-1,λ=1,Z=0`, margin `-1`);
  exact direct↔max-p mapping `D=0`; symbolic identity `<Y,s(ξ)>=y_N`;
  CLARABEL `PrimalInfeasible`.
* T5 asymptotic/degenerate infeasible toy: raw `x=0` feasible, direct `p=1`
  infeasible, only non-strict `y_N=0` rays; CLARABEL `NumericalError`.
* T6 literal affine-interface builder shape/sign check.
* T7 rejection controls (negative `λ`, positive margin).

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w06
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_selftests.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/validate_asbuilt_m11.py
```

## Interface for w07/w08/w17

Feed reduced matrices via `build_direct_from_affine(n, A_eq, b_eq, A_ineq,
b_ineq, [psd_block_from_full(label,B0,[B1..Bn])...], c, meta)` (literal
`A_eq x=b_eq`, `A_ineq x>=b_ineq`, `B_k(x)⪰0`) or directly via
`AffineSDP` + `PSDBlockFloat` in svec form (`svec(B(x))=svec0+S@x`, sparse).
`sdp.direct_conic()` returns the standard-form CLARABEL problem in variables
`(x,τ)`; `solve_clarabel()` + `check_dual_float(z)` + `split_dual(z)` locate
and inspect a candidate; exact certification uses `ExactReducedSDP` and
`check_exact_direct_farkas`.  Details, sign conventions, required hashes/
metadata, and rational-verification requirements are in `FARKAS_SPEC.md` §5.
