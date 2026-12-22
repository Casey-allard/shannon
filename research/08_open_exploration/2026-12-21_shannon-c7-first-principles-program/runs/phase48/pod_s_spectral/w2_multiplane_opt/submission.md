# Phase 48 submission — continuous/local Rphi over 9 n9 coset simplices: no lower/counterexample

**Worker:** c7-s-w2 (task-213, tree-6be26c8968d658d3).

## Result
Exact sparse coset-simplex evaluator (CM Phase37 w2) applied to 9 planes:
C0,C1,C2,C3,C4 +4 lowest-Rphi common-base shears (s=[1,2],[6,5],[2,5],[5,2]).
Per plane vertex q={0:1} values (Rphi/R2):
C1 **.429682791139**/.261451487651; common_s1_2 & s6_5 .477095115040/.194811174010;
C3 .480685241416/.111998319064; C2 .481310713521/.271504684115; common_s2_5 &
s5_2 .482648522204/.134593782962; C4 .483797849572/.125286163881; C0
.516431574791/.006290758767.
**Best global Rphi=.42968279113892316 at C1 vertex {0:1}; no interior improved any
vertex; no Rphi below .429682791149; no Rphi≤0.** No plane lower vertex than C1.

## Search per plane (~347–359 evals,1.4–2.0s; total~3180 eval~15s)
14 random pair differences continuous t (golden bounded+grid), random sparse
Dirichlet supports k=2,3,5,10,20,50, local coset swaps, SLSQP on k5 support with
simplex constraint maxiter8 (success nit2–5, objective ≥ vertex). All best q/values,
K rows, evals/timings in `01_multiplane.json`.

## Coverage/caveats
Sparse supports only; no dense343 SLSQP; only14 random pair differences per plane
(not all342) + sparse starts/local swaps; no global minimum claim. No Rphi
counterexample; all numeric double; no exact certificate; no finite-only Theta(C7)
claim; no all-n proof.

## Files
- `scripts/01_multiplane_opt.py`
- `outputs/01_multiplane.json`, `02_summary.json`, `run.log`
