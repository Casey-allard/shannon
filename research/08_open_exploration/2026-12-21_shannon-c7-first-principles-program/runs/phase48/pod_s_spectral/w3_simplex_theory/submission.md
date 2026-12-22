# W3 Phase-48 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-213, tree-6be26c8968d658d3). **Scope:** only `runs/phase48/pod_s_spectral/w3_simplex_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Setup/symmetry

Fixed hitting K dim3: p_q(y)=q_{Ky}/117649, q∈Δ343, P9 feasible. All vertices q=δ_c are translations and have identical metrics for fixed K. C0 vertex R2=.006290758767,Rphi=.516431574789,RJ−.020822570100,Rfull.003175784869. C1 vertex R2=.261451487648,Rphi=.429682791149,RJ.202629573138,Rfull−.047144442521.

## 2. KKT at δ0 and near-vertex slopes

Tangent directions e_g−e0 (342). First-order local min needs directional derivatives R2,Rphi≥0 all g; second-order Hessian PSD.
Using Phase37 quotient evaluator near q=(1−t)δ0+tδg:
- C0 sample g=1,2,3,13,57,89,112,153,307: at t=1e−4 **R2 slopes +2.21..+3.41**, **Rphi slopes +5.49..+9.38**; all positive. Examples t=.01: g1 R2.031979/Rphi.564075; g3 .040230/.552328; g89 .028372/.567111.
- C1 same g: **R2 slopes +1.98..+3.56**, **Rphi slopes +9.23..+10.97**; t=.01 R2.281–.297,Rphi.481–.492, all above vertex.
- Prior Phase37 w4 all342 single-coset directions fromδ0 at eps grid increased both metrics; w2 all342 pair midpoints minima at vertices, coordinate descent pushed weights to boundary; Phase31 w4 5730 points vertex minima. Observed strict local min δ0 (every vertex by translation) along all tested sparse rays; no global proof.

## 3. Nonconvexity/interior humps

R2/Rphi not convex. Pair midpoints far above vertices: C0 best midpoint R2.6056/Rphi1.0765; C1 .8625/1.1452. Uniform q=1/343: **R2=6.332394697,Rphi=6.659396020** (~9×uniform n1). Random sparse supports3–8,coordinate descent all ≥ vertex; best nonvertex C0 {0:.9999999992,307:7.7e−10}: R2.006290760512>vertex. No interior dip in2825+5730 scans; nonconvex multi-direction minima not excluded; full343 SLSQP not completed.

## 4. Rphi vs R2/equality/chords

φ(C)≥−lnC (equality iff uniform on support) ⇒ **Rphi≥R2 always**; equality iff all conditional C_i∈{1,1/2,...,1/7} uniform laws a.s. Vertex gaps C0 .510140816,C1 .168231303. Minimizing R2 not same as Rphi: C1 lower Rphi but higher R2; negative-R2 n12 witness Rphi.658>0.

Support s≤3 chord bounds (Phase47): s2 φ≥2ln2(1−C); s3 on[1/3,1/2] φ≥ln2+6(ln3−ln2)(1/2−C), on[1/2,1] φ≥2ln2(1−C). Expectations q-dependent; no uniform positive lower bound over Δ343; φ≥0 gives only Rphi≥−target; Rphi≤0⇒R2≤0. No R2≤0 n9 q found.

## 5. Tensor/additivity/search

Rphi/R2 additive under tensor products; coset q not product generally. Fix K, q=δ0 wlog; projected gradient/SLSQP on Δ343 using quotient evaluator; vertex derivatives positive along all sparse directions, interior minima require nonlocal moves. Search other hitting K (C1 lower Rphi higher R2), order/permutations, tensor products, EC/φ gap monitoring; no all-n proof.

## Files

- `scripts/01_simplex_theory.py` → `outputs/01_simplex_theory.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Verified/computed:** all vertices tied by translation; near-vertex slopes strictly positive for samples (R2+2.2–3.6,Rphi+5.5–11 at1e−4) and prior all342 scans vertex minima; nonconvex humps/pair midpoints/uniform q huge. **Proved:** Rphi≥R2; equality iff uniform conditionals. **Open:** global q-simplex vertex min proof; nonlocal interior dip; Rphi positivity/all-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
