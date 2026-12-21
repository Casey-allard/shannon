# SUPERSEDED — pre-fix model runs; NOT valid results

The first version of `scripts/milp_c7d.py` mislabelled the fiber-alpha cuts:
fixing `k` coordinates leaves a fiber of dimension `d-k`, but the code enforced
`alpha_k` instead of `alpha_{d-k}`.  For d=3 this imposed sum <= 3 on 2-D
49-point fibers (invalid) and produced a spurious optimum 21; for d=4 the
d=4 seed had 28 violated fiber rows.  The error was caught by the seed
feasibility check (`constraint_rows_violated: 28`, first violated rows 2401..).

The code was corrected so cuts are indexed by the number j of VARYING
coordinates (sum over a 7^j fiber <= alpha_j, with alpha_1=3, alpha_2=10,
alpha_3=33, alpha_4=121, alpha_5=401).  The corrected d=3 solve returns
Optimal 33 and the d=4 seed satisfies all constraints (0 violated rows).

Files in this directory (`*d3_allcuts*`, `*d4_seedcheck*`) are kept only for
provenance and must NOT be cited as results.  Logs are in
`logs/superseded/`.
