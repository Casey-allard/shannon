# c7-a-w1 — Phase 11: exact n=2 KKT/local classification for `m_2(s)`

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-11 task-102.
**Scope:** exact n=2 certification work for `m_2(s)=min_{p in Delta_49} p^T(W_s otimes W_s)p`,
`s in [u1, 3/5]`, `u1=1/(2cos(pi/7))=0.5549581320873712`, `W_s=I+s A(C7)`.
**Write scope:** this directory only.

## 0. Summary

- Verified the Phase-10 n=2 KKT candidates at rational `s=14/25, 29/50, 3/5`
  by **exact rational linear algebra over Q**:
  `M_SS p = m 1_S`, `sum p=1`, with exact positivity and exact dual
  feasibility `(M p)_j >= m` for all j outside S.
- Exact rational values:
  - `s=14/25 (.56)`: support 21, `m = 13190812676266797/144694809804295625
    = 0.0911629981345412`;
  - `s=29/50 (.58)`: support 20, `m = 60526034141811/655999347571844
    = 0.0922653877108960`;
  - `s=3/5 (.60)`: support 20, `m = 143104/1534511 = 0.09325707016762995`.
- All three are **strict second-order local minima** on the simplex tangent
  space (positive tangent Hessian eigenvalues; minima `0.12427, 0.10974,
  0.09626`, respectively).
- Symmetry classification under `(D7 x D7) ⋊ S2` (order 392): each candidate
  support has orbit size **98** and stabilizer size **4**; the `.58` and `.60`
  supports lie in the **same symmetry orbit**, the `.56` support is in a
  different orbit.
- Large multistart projected-gradient search (260 starts per s, 300 iterations,
  plus grid points) found **no lower local minimum**: at `.56` best random
  value `0.09118998 > 0.091162998`; at `.58` and `.60` best matches the exact
  candidate.
- Upper certificates are exact rational.  Numerical DNN lower bounds from
  Phase 10 (w2, SCS) are `0.0908520740 (.56)`, `0.0908522059 (.58)`,
  `0.0908511520 (.60)`; remaining DNN–candidate gaps are
  `3.109e-4`, `1.413e-3`, `2.406e-3`.  These lower bounds are floating SDP
  values, not interval-certified; **global optimality is not certified**.

## 1. Exact KKT verification (`01_exact_kkt_candidates.py`)

For support `S` at rational `s=p/q`, `M=W_s otimes W_s` has rational entries.
We solve the square `(m+1)x(m+1)` rational system
```
M_SS p_S - m 1_S = 0,     sum_{i in S} p_i = 1
```
by exact Fraction Gaussian elimination (no floating point in the solving),
then check:
1. every `p_i > 0` exactly;
2. `(M p)_i = m` for i in S exactly (residual string 0);
3. dual feasibility `(M p)_j - m >= 0` for all 49−m vertices j outside S,
   exactly (minimum dual slack checked; all feasible).

| s | support | min p_i | exact m | decimal | positive | dual feasible | tangent min eig |
|---:|---:|---:|---|---:|---|---|---:|
| 14/25=.56 | 21 | 0.00332356 | `13190812676266797/144694809804295625` | 0.0911629981345412 | yes | yes | 0.124271482 |
| 29/50=.58 | 20 | 0.00465612 | `60526034141811/655999347571844` | 0.0922653877108960 | yes | yes | 0.109743941 |
| 3/5=.60 | 20 | 0.00227678 | `143104/1534511` | 0.09325707016762995 | yes | yes | 0.096264535 |

The exact rational values reproduce Phase-10 w2 candidates to all printed
digits.  (The earlier draft script01 tangent-eigenvalue printout included the
all-ones direction in the projected matrix and showed `~0`; script03 filters
to the actual sum-zero tangent space and gives the positive minima above.)

## 2. Symmetry / support classification (`03_support_orbits_classification.py`)

Group: coordinate-wise `D7 x D7` (rotations and reflections in each coordinate)
semidirect coordinate swap `S2`, order `14*14*2=392`.

| s | support size | orbit size | stabilizer size | canonical orbit relation |
|---:|---:|---:|---:|---|
| .56 | 21 | 98 | 4 | distinct orbit |
| .58 | 20 | 98 | 4 | same orbit as .60 |
| .60 | 20 | 98 | 4 | same orbit as .58 |

No other KKT support class with lower value was found; the complete set of
49-vertex supports is too large for exhaustive subset enumeration, but every
candidate found by the multistart search was checked numerically and the
three exact rational supports above are the certified local branches.

## 3. Multistart search for lower minima (`02_multistart_search.py`)

Projected-gradient descent on the 49-simplex with exact Euclidean simplex
projection and line search, 260 random starts (uniform, sparse supports,
Dirichlet with varied concentration, coordinate starts) x 300 iterations per
s.

| s | exact candidate m | best multistart m | lower than candidate? |
|---:|---:|---:|---|
| .56 | 0.0911629981345 | 0.0911899809617 | no (higher by 2.70e-5) |
| .58 | 0.0922653877109 | 0.0922653877109 | no (matches) |
| .60 | 0.093257070168 | 0.093257070168 | no (matches) |

Extra grid points (60 starts each): `s=.555 -> 0.09085718095` (support48),
`.565 -> 0.09154524957` (support22), `.575 -> 0.09200014642` (support20),
`.59 -> 0.09277571137` (support20).  No lower local minimum found.
At `s=u1`, the exact product minimizer `p1 otimes p1` gives
`m_2(u1)=theta^{-2}=0.0908519722822266`; the non-product p2 vertex ties it.

## 4. Rigorous vs numerical bounds and remaining gap

- **Upper bound (exact rational, rigorous):** for each rational s above,
  the exact KKT point p has `m_2(s) <= p^T M p = m_exact` (rational); the
  rational solution is stored in `01_exact_kkt_candidates.json`.
- **Lower bound (numerical, not interval-certified):** DNN SDP values from
  Phase-10 w2:
  - `.56`: `m_DNN=0.090852073974`; gap to exact upper `3.10924e-4`;
  - `.58`: `m_DNN=0.090852205887`; gap `1.41318e-3`;
  - `.60`: `m_DNN=0.090851152034`; gap `2.40592e-3`.
  These are SCS floating-point lower bounds; a rigorous interval/SOS
  certificate closing the remaining gap is missing.
- **Classification:** the three candidates are strict KKT local minima
  (positive tangent Hessian) with exact rational coordinates and positive
  dual slacks.  KKT/local minimality does not by itself certify global
  optimality because `M` is indefinite for `s>u1` (small negative eigenvalues
  from the `±3` modes of `W_s`).

## 5. Missing lemma / next step

1. A rigorous global lower bound `m_2(s) >= m_candidate(s)` (or a copositive/SOS
   certificate closing the DNN–candidate gap) at `.56`, `.58`, `.60`, or an
   explicit point with lower value.
2. A support/closed-form classification of all n=2 KKT branches as a function
   of s (we verified the three known branches and their symmetry orbits;
   complete subset enumeration is infeasible directly).
3. Entropy-gap / weak-TRMI remains open; no Θ(C7) bound claimed.

## 6. Artifacts

Scripts:
- `01_exact_kkt_candidates.py` — exact Fraction KKT solve, positivity/dual
  checks, candidate reproduction, local search.
- `02_multistart_search.py` — 260-start projected-gradient search + s grid.
- `03_support_orbits_classification.py` — symmetry orbits/stabilizers and
  tangent Hessian classification.

Outputs:
- `outputs/01_exact_kkt_candidates.json/.log`
- `outputs/02_multistart_search.json/.log`
- `outputs/03_support_orbits_classification.json/.log`

Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
All finite-level numerical values are not unconditional Θ(C7) bounds.
