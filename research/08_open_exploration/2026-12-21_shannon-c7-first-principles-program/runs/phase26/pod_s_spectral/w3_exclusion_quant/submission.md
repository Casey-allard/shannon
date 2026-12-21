# W3 Phase-26 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-147, tree-6be26c8968d658d3). **Scope:** only `runs/phase26/pod_s_spectral/w3_exclusion_quant/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Rigorous crystal exclusion from P_n

Equality crystal = probability supported on independent set S of C7^⊠n; W_xy=0 for distinct support ⇒ K_x diagonal, C_i=1, target=0 ⇒ R_J=R2=R_phi=R_full=0, D=0 (verified R_J≈2e-16). If p∈P_n too, at support x: (Wp)_x=p_x=T_n=θ^{-n}; sum gives |S|T_n=1 ⇒ θ^n=|S|≤α_n, impossible since θ²=11.0069157>α2=10, θ³=36.5172833>α3=33. **No equality crystal in P_n.**

Quantitative lower bounds for any normalized crystal (support m≤α_n):
- \(r_\infty\ge|1/m−T_n|\ge1/α_n−T_n\): **n2 .0091480277**, **n3 .0029187369**.
- support/ℓ1 residual ≥1−α_n T_n: **.0914802772** (n2), **.0963183171** (n3); unnormalized support solution has mass deficit ≥ same.
Uniform max-set crystals (Phase0 witnesses): n2 m10 support residual .00914803, total ∞ residual **.0600541194**, ℓ1 .7023148274, R_J2.2e-16,D0; n3 m33 support .0029187369, total ∞ **.0128723626**, ℓ1 1.3317096064, R_J2.0e-15,D0. Lower bounds rigorous; totals are samples not exhaustive crystal min.

## 2. Equality distributions (D=0) with nonzero R_J; distance to P_n

Single-slice support p=δ_a⊗q has only one slice ⇒ D=0, R_J=R_J(q). With q∈P_{n−1}:
- n2 δ_a⊗p1: R_J=.205000,D=0, ∞ residual **.21056**.
- n3 δ_a⊗p2: R_J=.234697,D=0, ∞ residual **.06347**.
- n3 δ_0⊗p1²: R_J=.410000,D=0, ∞ residual **.06347**.
None near P_n (min .06347 n3 >> sampled crystal .01287); no zero-residual equality found. Mismatch for q∈P_{n−1} at least |θ^{-1}−1|θ^{-(n−1)}=.21056 n2/.06347 n3.

## 3. D (surplus) vs face residual tradeoff

Mixtures p_t=(1−t) P_n point + t crystal: r(p_t)=t r(crystal).
- **n3 H→max crystal** (H D=.08125121,R_J=.08125121,r=0; crystal D=R_J=0,r∞=.01287236): t=.001 D=.082955,r1.29e-5; .01 D=.097904,r1.29e-4; .05 D=.156390,r6.44e-4; .2 D=.278618(max),r.002574; .4 D=.276528,.005149; .6 D=.201115,.007723; .8 D=.098376,.010298; 1 D=0,.012872. **D initially increases** (slope +1.70); no D→0 near P_n; reaches0 only at residual .01287.
- **n2 p2→max crystal** (p2 D=.11421466,RJ=.23469653,r0; crystal D0,r∞=.06005412): t=.01 D=.113738,r.000601; .05 D=.111520,r.003003; .1 D=.108099,r.006005; .25 D=.094556,r.015014; .5 D=.067206,r.030027; .75 D=.036351,r.045041; 1 D0,r.060054. Initial slope dD/dt≈−.0539 (dD/dr≈−.90); D small requires residual O(.01–.05), not near P_n.
- **No D→0 with residual→0 in these families.**

## Verdict / gaps

**Rigorous:** no independent-supported equality crystal in P_n; support ∞ lower bounds .00914803/.00291874; ℓ1 lower .0914803/.0963183. **Equality nonzero R_J:** single-slice δ⊗q D0 with R_J .205/.235/.410 but residual .2106/.0635, far from P_n. **Tradeoff:** n3 D rises before falling to0 at residual .01287; n2 D falls slowly dD/dr≈−.90 to0 at residual .06005. No D→0 near P_n; no general lower-bound proof for arbitrary D optimization beyond samples. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.

## Files

- `scripts/01_exclusion.py` → `outputs/01_exclusion.json`
- `README.md`, `submission.md`
