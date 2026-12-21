# p1b-w3 — algebraic geometry / auxiliary polynomials: multidegree Hilbert-function test (killed)

**Agent:** `p1b-w3` · **Pod:** `pod1_transplant` · **Subteam:** `algebraic_geometry`
**Deliverables:** `script.py` → `output.json` (exact, 16.1 s, one JSON object);
`proof_operations.md` (10 operations with (a)–(d)); `prior_art.md` (19 remote archive
queries + targeted repo grep with paths/lines); `submission.json`.
**No candidate directory:** `is_candidate=false`, `gate_passed=false`.

## One-screen result

- **Operation tested:** replace Bucket 11's total-degree budget for the C7 polynomial
  vanishing method by the exact **multidegree downset / translate-space Hilbert function**
  (`B_d = min |↓supp(P)|`, `T_d = min dim span{τ_a P}` over feasible
  `P∈F_7[x_1..x_d]/(x_j^7-x_j)`, `P(0)≠0`, `P` zero on all non-edges of `C7^{boxtimes d}`).
  This genuinely breaks the total-degree assumption of Bucket 11 / Bucket 6.
- **Exact theorem (written proof in `proof_operations.md`, Operation 3):**
  `T_d = B_d = 5^d` for every `d>=1`. Hence `|I| <= 5^d` for every independent set in
  `C7^{boxtimes d}` and `Theta(C7) <= 5`.  This strictly improves the total-degree/Alon–Füredi
  dimension bound (rate `7`, `d=2`: 39 vs 25) but **does not beat**
  `vartheta(C7) = 3.3176672073940954` (`5 > vartheta`).  It is the polynomial-side dual of
  the known `d`-dimensional circulant minrank floor `>=5^d` (cycles 8/9/17, Bucket 2 lane).
- **Exact computation (`script.py`, `output.json`, pure F_7/F_5 arithmetic):**
  - `d=1`: `q(t)=∏_{a∈{2,3,4,5}}(t-a)=t^4+t^2+1` (mod 7), `q(0)=1`, values
    `[1,3,0,0,0,0,3]`, translate rank `5`; min over all 49 feasible `P` is `5`.
  - `d=2`: exhaustive over all `3432` downsets of `[0..6]^2`:
    **`B_2 = 25`, unique minimizer `h=(4,4,4,4,4,-1,-1)`** = box `{0,...,4}^2`.
    Total-degree downsets: `D<=7` infeasible (D=7 has 34 reduced monomials, full rank 34),
    first feasible `D=8` (39 monomials; Alon–Füredi `4d=8` tight).  Local group algebra
    `F_7[s,t]/(s^7,t^7)`: `dim W∩(s,t)^m = [8,6,3,1,0]` for `m=1..5`, leading-form ranks
    `H_1:{42}`, `H_2:{35×8, 36×49}`, `H_3:{30×8}`, `H_4:{25}` ⇒ **`T_2 = 25`**,
    attained by `q(x)q(y)` (rank 25).
  - `d=3`: `dim W∩(s,u)^m = [27,26,23,17,10,4,1,0]`, `H_m` dims `[3,6,7,6,3,1]`,
    monomial leading-form ranks `[294,245,210,175,150,125]`, global min `125 = 5^3`
    (matches `cycle9_algebra.md:43`).
- **Falsified prior claim:** `SLICE_RANK_PROBE_2026-12-17.md:19-21` reported a degree-7
  nullspace at `d=2`; exact rank is full (34/34) at `D=7`; first feasible `D=8`.
- **Calibration:** C5: `d=2` min downset `9` unique box `(2,2)`, `q_5(t)=t^2+1`, values
  `[1,2,0,0,2]`, translate ranks `3` (1D), `9` (2D), total-degree first feasible `D=4`
  (15 monomials).  `9 >= alpha(C5^2)=5` and rate `3 >√5`, so C5 is **not** killed.
  C7: `B_2=T_2=25 >= alpha(C7^2)=10` and `>= vartheta(C7)^2 = 11.006916`; C7 record codes
  `d=4..7` re-verified independent (sizes 108, 367, 1109, 3686; 0 adjacent pairs).

## Status labels

| Claim | Status |
|---|---|
| `T_d = B_d = 5^d` for all `d` (Operation 3) | **proved (written proof)**; **computer-assisted (exact arithmetic)** verified at `d=1,2,3` |
| `Theta(C7) <= 5` | proved (written proof) from the theorem; vacuous vs `vartheta` |
| d=2 `B_2=25` unique minimizer; `D_min=8`; `T_2=25`; d=3 `H_m` dims/min 125; C5 calibration; record-code independence | **computer-assisted (exact arithmetic)** (`script.py`) |
| Claim that multidegree/Hilbert-function polynomial method beats `vartheta(C7)` | **killed** (`5 > 3.317667`, already at `d=2`: `25 > 11.0069`) |
| Prior probe degree-7 nullspace at d=2 | **refuted** |

No numerical or conjecture-level values are used as Θ(C7) bounds; no Species-1 or Species-2
candidate is proposed.

## Closed buckets touched

- **Bucket 11 (Croot–Lev–Pach / Tao polynomial slice-rank on F_7^d):** primary.  Closed
  assumption broken by Operation 3: total-degree budget / symmetric Tao split replaced by
  the exact multidegree downset and translate-space Hilbert function.  All other operations
  (1, 2, 4, 5, 6, 9, 10) re-derive or are bounded by the already-closed degree/slice-rank
  walls (`4.800575^d`, `6.156205^d`, `7^{2/3}=3.6593`, `7^d`, `vartheta`).
- **Bucket 6 (higher-degree polynomial & tensor cones):** slot/diagonal-positivity vs
  misalignment dichotomy; our operation is a scalar polynomial fitting cone (no slot
  alignment), so only the total-degree assumption changes; result still `> vartheta`.
- **Bucket 2 / 16 (rank / Haemers / circulant minrank lane, overlap):** `T_d=5^d` coincides
  with the known circulant minrank floor `5^d` (cycles 8/9/17); Bucket 2's fractional
  Haemers locks the asymptotic rate at `3.5 > vartheta`, so this lane gives no new point.
- **Bucket 10 (Delsarte LP = vartheta)**, **Bucket 27 (fixed-level Lasserre)** and
  **Bucket 28 / 19 (rank-11 and parity-defect calibrations)** are only used as calibration
  references and remain closed.

## Falsifier

- Of the theorem: any feasible `P` with `dim span{τ_a P} < 5^d` (exhaustively checked at
  `d=1,2`; symbolic proof all `d`), or any independent set `>5^d` (impossible).
- Of the prior probe degree-7 claim: the 41×34 evaluation matrix at `d=2,D=7` over F_7 has
  full column rank 34 (`output.json: c7_d2_downset.total_degree_by_D["7"]`).
- Of any claim that the operation beats `vartheta`: exact `d=2` optimum `25 > 11.006916`.
