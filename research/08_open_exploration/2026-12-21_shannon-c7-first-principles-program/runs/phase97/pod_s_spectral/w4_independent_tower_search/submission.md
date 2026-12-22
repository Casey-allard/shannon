# Submission — c7-pod-s/c7-s-w4, solve-phase97 (CORRECTED against Phase96 closure)

**Scope:** `runs/phase97/pod_s_spectral/w4_independent_tower_search/` only. Prior dirs read-only.

## Results

- Authoritative current Phase96 closure: n45=2.0458388268806996,n54=2.4507313918908054,n57=2.5806834795243088,n60=2.713337323670911,n63=2.8400864301790019,n66=2.992425431624653,n69=3.132302610887622,n72=3.258812999753183. PHASE96_RESULTS first-wave n66=2.992577 is stale; closure exact replay2.9924254316 authoritative.
- Independent audit current closure records matched ≤1.7e−14; alternative single-column F2 nested decompositions A∈{n21,n12} from closure best states all ties within ~1e−14; NO new lower vs closure. Initial `new_lower_found=True` was only against stale n66 first-wave; corrected output flag `new_lower_found_vs_closure=false`.
- Multi-column U/multi-coset independent full search not completed for large nested B; ideal bounds small gaps; w1 pairwise/generalU six cases no improvement; w3 N300 maxdR0 extended N900 no improvements beyond300. Coverage limitation stated; no impossibility claim.
- No Rphi≤0; finite candidates not global; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_tower_audit.py`; `outputs/01_tower_audit.json`.
