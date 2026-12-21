# c7-l-w1 — Phase 9: exact alpha(Q^2)=21 via normalized binary infeasibility

**Task task-94, Pod L.** Target: decide `alpha(Q^2) in {21,22}`.
**Final finite result: `alpha(Q^2) = 21` exactly** (finite Q_H result; not a
`Theta(C7)` proof).

## Key result: normalized binary a=0 MILP is INFEASIBLE (genuine status2)

Every binary size-22 support `U⊂V(Q)` has some `x∈U` with `x+e1∉U`
(otherwise `U` is a union of `e1`-cycles, so `|U|` is a multiple of 7,
contradicting 22). Translate `x→0`: wlog `u_0=1` and `u_1=0` (vertex 0=index
0, vertex 1=(0,1)). Therefore it suffices to solve the 49-binary-variable
system:

* `u_i∈{0,1}`; `sum_i u_i=22`; `u_0=1, u_1=0`;
* clique rows `sum_{i in C} u_i <=4` for all 1379 maximal cliques C of Q;
* sparse exact-assignment cuts `sum_{i in im} u_i <=21` for all known
  **binary** (a=0) orbit images `im` with `im_0=1, im_1=0`.

We loaded the known canonical union: **84 binary orbits**; their distinct
normalized images with `u0=1,u1=0` number **6763**. Model: 49 vars,
**8143 rows**, 158537 nonzeros, 6763 cuts. Direct HiGHS 1.16.1
(8 threads, parallel/presolve/symmetry on, heuristics 0, objective 0)
returned:

```
STATUS HighsModelStatus.kInfeasible  time=247.42s  nodes=18038
```

(`outputs/p9_result.json`, `outputs/p9_log.txt`,
`outputs/p9_infeasibility_certificate.json`, `outputs/p9_certificate.txt`.)
A 300s-limit first run was stopped at 40% (partial log saved
`p9_log_300s_partial.txt`); the relaunched 900s run completed at247s with
genuine **kInfeasible**.

### Logical chain to exact alpha=21

1. No unknown binary (a=0) size-22 row-fibre orbit exists — proved by the
   status2 infeasibility above (normalization covers all binary supports).
2. Nonbinary size-22 patterns: `a=#{x:m_x=2}` with `m_x∈{0,1,2}`,
   `2a+b=22`. Phase-8 synthesis/w3: all `a=1` (1 rep), `a=2` (10 reps),
   `a=3` (198 reps) HiGHS infeasible. Phase-9 lead/w3: `a>=4` infeasible
   (maximum feasible a=3). Together: **no size-22 row-fibre pattern exists**.
3. Hence any size-22 code has row counts in the (nonexistent) size-22
   row-fibre solution set ⇒ `alpha(Q^2)<=21`.
4. Verified 21-point independent set from Phase 3 gives
   `alpha(Q^2)>=21`.
5. Therefore **`alpha(Q^2)=21` exactly**.

## Files

* `scripts/p9_binary_proof.py`, `qh_common.py`, `csp_general.py`,
  `outputs/qh_max_cliques.json`.
* `outputs/p9_result.json` (status kInfeasible), `outputs/p9_log.txt` (full
  HiGHS log), `outputs/p9_log_300s_partial.txt` (earlier partial),
  `outputs/p9_infeasibility_certificate.json`, `outputs/p9_certificate.txt`.
* No binaries, scratch or pycache remain.

## Scope note

`alpha(Q^2)=21` is a finite 49-vertex quotient fact. It does not by itself
settle `Theta(C7)`; the Q_H theta-tightness question remains open.
