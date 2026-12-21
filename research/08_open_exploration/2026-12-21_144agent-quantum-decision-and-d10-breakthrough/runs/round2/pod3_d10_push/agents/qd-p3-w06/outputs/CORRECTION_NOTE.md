# Correction note — qd-p3-w06 Round 2 (also affects a Round-1 claim)

HiGHS 1.16.1 with a partial MIP start (`h.setSolution(num, idx, ones)`) first runs a
*feasibility-completion sub-MIP for the user-supplied variables* and prints a full
"Solving report" for it:

```
WARNING: User-supplied values fix only K / N discrete variables ...
Presolving model ...
Presolve: Optimal
  Status Optimal, Primal bound -K, Dual bound -K, Gap 0%
```

That first Optimal report is for the sub-problem where the supplied K variables are fixed to 1.
For our runs the supplied variables were the current fiber, so the report only certifies that
the fiber is maximal in allowed(c) (no additional point is compatible with all fiber points),
NOT the maximum independent set of the full allowed graph. After that first report the actual
full MIP starts ("Presolving model N rows N cols ...") and did not complete within our
45-55 s timeouts.

Soundness evidence:
- C7^2 calibration: a maximal non-maximum independent set of size 9 as partial warm start gave
  first report `Optimal -9`; the actual MIP then printed `Optimal -10` (= true alpha(C7^2)).
  With a non-maximal 4-point warm start the first report was `Optimal -10`.
- PS mask 14981 (134753 witness): partial warm start from a maximal 235-point independent set
  gave first report `Optimal -235`, although the 359-point fiber is a feasible independent set.

Consequences:
1. Round 2 messages claiming "exact alpha = fiber" for large masks are CORRECTED to OPEN.
2. The round-1 claim "mask 15867 exact alpha=363 via HiGHS Optimal" was the same fixed-fiber
   completion artifact and is RETRACTED. The round-1 directory is read-only and left untouched.
3. The "full C7^5 Optimal -367" log line did NOT prove alpha(C7^5)=367.
4. What remains exact: all fiber censuses, cross-independence checks, maximality, allowed masks,
   32 size-367 cosets allowed=16807, and small-mask MIS values (exact branch-and-bound = fiber).
5. Valid bounds for large masks: current fiber is a lower bound; if S is an independent set
   whose closed neighborhood lies in blocked (complement of allowed), then |Y| <= alpha(C7^5)-|S|
   for any independent Y in allowed. This gives the structural upper bounds in final_summary_r2.json.
