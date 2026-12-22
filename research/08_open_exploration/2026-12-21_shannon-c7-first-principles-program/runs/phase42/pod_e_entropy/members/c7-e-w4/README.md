# c7-e-w4 — Phase 42: P4 HiGHS random vertices evaluated; P5 timed out; Rφ .412254 below n9 but above n3 H

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 42; same roster) |
| Target | random-objective HiGHS vertices of full P4/P5 faces; evaluate R2/Rφ; seek below n9 `.006290758767`/`.429682791149`, n3 H `.081251211`/`.152490662`, or ≤0 |
| Status | **P4: 6 random Gaussian-objective vertices returned (all support625, rank625 constraints, residual~1e−14), evaluated. Min R2 `.215188752169` (s0), min Rφ `.412254432700` (s0).** Rφ `.412254` is **below n9 baseline `.429682791`** but above n3 H `.152490662`; R2 `.2152` is above both n9/n3 and above n6 min; no R2/Rφ≤0. **P5: 2 HiGHS runs hit 25s time limit, no vertex returned/evaluated.** EOH out of scope; corridor unchanged. |

## 1. P4/P5 LP setup

`W1=I+u1*Adj(C7)`; `R=W1[:5,:]` rank5; `A=R^{⊗n}` shape `5^n×7^n`,
`b=θ^{-n}1`; LP `min c·p` s.t. `A p=b,p≥0`, `c~N(0,I)`; HiGHS via
scipy.optimize.linprog, time_limit25s. P4: 2401 vars,625 equalities, A nnz
50625; P5:16807 vars,3125 equalities, nnz759375. `scripts/01_P4P5_lp.py`,
`outputs/P4P5_lp.json`. R2/Rφ evaluated by general p evaluator: tensor
W p for m, tensor D1 sum for E[a]/target, offset trie rows over support
(3^n offsets) for collision C_i/E[−lnC]/Eφ.

## 2. P4 vertices (n=4; all success, support625, basic)

| sample | time (cum) | max|Ap−b| | R2 | Rφ | R_J |
|---:|---:|---:|---:|---:|---:|
| **0** | 1.54 s | 1.27e−14 | **.215188752169** | **.412254432700** | .072396293928 |
| 1 | 4.13 s | — | .222243306377 | .423420859754 | — |
| 2 | 6.07 s | — | .219374757498 | .428730858468 | — |
| 3 | 8.16 s | — | .218408818573 | .419392429556 | — |
| 4 | 10.45 s | — | .237355382898 | .439214668664 | — |
| 5 | 13.46 s | — | .215470748957 | .418156388149 | — |

Each support size625 (nondegenerate basic, support=rank); min residual
1.27e−14, min p=0. All R2 positive; all Rφ positive. Best R2 `.215188752`
> n9 `.006290759`, n3 H `.081251211`, n6 min `.021955432`. Best Rφ
`.412254433` is below n9 `.429682791` (new lower n4 Rφ value) but still
far above n3 H `.152490662` and n6 `.296847404`. No R2/Rφ≤0.

## 3. P5 status

Two Gaussian objectives with time_limit25s both returned status1/Time limit
reached (no primal vertex; `fun=None`); time ~26s and ~51s cumulative.
**Zero P5 vertices returned/evaluated**; no P5 R2/Rφ values. No claim about
P5 minima; solver-time failure is not infeasibility. Baseline targets still
hold.

## 4. Coverage/status

P4:6/6 solves successful, 6 vertices evaluated (Gaussian only; sparse/
structured/targeted objectives not run). P5:2 timeouts,0 vertices. No
counterexample/≤0; n9 R2 min remains; Rφ n9 minimum is beaten by P4 sample0
(.412254<.429683), but n3 H .152491 remains best tested Rφ. No uniform
proof; no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_P4P5_lp.py` → `outputs/P4P5_lp.json`, `.log`
Read-only inputs: u1/θ definitions; prior baselines. Only this member dir
written; no pycache; no git.
