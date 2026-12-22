# Phase 48 / Pod S / c7-s-w2 — continuous/local R_phi optimization over n9 coset simplices

**Write scope:** this directory only (`runs/phase48/pod_s_spectral/w2_multiplane_opt/`).
No git/installs/pycache/other-pod writes.

## Bottom line: no R_phi below .429682791149 and no R_phi≤0; C1 vertex remains best

Exact sparse row-DP coset evaluator (Phase37 w2 CM) used on **9 hitting planes**:
C0 n9bestR2, C1 n9bestRphi, C2 orbit6split, C3 orbit5split, C4 bestgap,
plus the four lowest-R_phi common-base shears: s=[1,2], [6,5], [2,5], [5,2].
For each plane we evaluated vertex q=δ0 and searched continuous/sparse q∈Δ343.

| plane | vertex Rphi | vertex R2 | best Rphi found | best q |
|---|---:|---:|---:|---|
|C1 n9bestRphi|**.429682791139**|.261451487651|**.429682791139**|{0:1}|
|common_s1_2|.477095115040|.194811174010|.477095115040|{0:1}|
|common_s6_5|.477095115040|.194811174010|.477095115040|{0:1}|
|C3 orbit5split|.480685241416|.111998319064|.480685241416|{0:1}|
|C2 orbit6split|.481310713521|.271504684115|.481310713521|{0:1}|
|common_s2_5|.482648522204|.134593782962|.482648522204|{0:1}|
|common_s5_2|.482648522204|.134593782962|.482648522204|{0:1}|
|C4 bestgap|.483797849572|.125286163881|.483797849572|{0:1}|
|C0 n9bestR2|.516431574791|.006290758767|.516431574791|{0:1}|

**Global best Rphi .42968279113892316 at C1 vertex**, equal to known n9 best .429682791149
(no lower); no Rphi≤0.  No plane had lower vertex than C1.  **No interior q
improved over its plane's vertex.**

## Search performed per plane (~347–359 evals, 1.4–2.0s; total ~3180 evals ~15s)

1. Vertex q={0:1} validated (global best stays this).
2. 14 random pair differences s (nonzero coset, by translation vertex same);
   continuous t∈[0,1] via scipy minimize_scalar bounded + grid t=.001,.01,.05,.1,.5,.9,.99,.999.
   All pair minima ≥ vertex; pair_best_Rphi stays vertex.
3. Random sparse Dirichlet supports k=2,3,5,10,20,50 (6,6,8,8,4,2 each=34 starts).
4. Local coset swaps: random k=6 supports, 20 Dirichlet perturbations.
5. **SLSQP** on fixed k=5 support with simplex constraint, bounds[0,1], finite-diff
   gradient, maxiter8, ftol1e-8: success/nit2–5; best objective at/above vertex
   (returned near vertex; no lower).  `slsqp` status/nit/fun and evals saved per plane.
6. All best q/values/K rows/evals/timings in `01_multiplane.json`.

## Coverage/caveats
- Sparse supports only; **no dense343 SLSQP** and no exhaustive all342 pair differences
  (14 random pairs + sparse starts + local swaps per plane).  Dense q may exist beyond
  tested supports; no global minimum claim.
- No negative/counterexample for Rphi; all numeric double; no exact certificate;
  no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_multiplane_opt.py`
- `outputs/01_multiplane.json`, `02_summary.json`, `run.log`
