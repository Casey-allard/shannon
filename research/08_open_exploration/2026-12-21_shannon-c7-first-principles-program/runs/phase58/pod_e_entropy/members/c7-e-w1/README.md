# c7-e-w1 — Phase 58: all342 coset-ray derivatives at C1 q=δ0 — negative D2 everywhere, no ray drop

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 58 (`task-233`) |
| Target | Verify C1 q=δ0 baseline `.429682791149`; all342 coset rays q(t)=(1−t)δ0+t e_g: one-sided first/second derivatives at t=0+ by high-precision finite differences/Richardson; sign D2, most negative curvature; ray profiles/interior dips; exact Rphi candidates; seek below baseline/≤0; report h/accuracy/tables |
| Status | **Baseline verified `.429682791149` (R2 `.261451487652`). All342 rays evaluated at h=0.02,0.01,0.005,0.0025 (exact c1_coset eval_q): D1(h) positive for every ray (at h=.0025 range `5.389622–7.782998`); D2(h) NEGATIVE for every ray at every h (h=.005 range **`−310.047177–−100.517606`**, most negative g252; h=.0025 min **`−604.252039`** at g7), and magnitude grows as h→0. Fit reveals boundary singular law `Rphi(t)=R0+c t ln(1/t)+d t+…`, c>0 all rays (range `.521614–1.102396`, mean `.976751`, median `.986164`; c largest g7), so D1(0+)=+∞ slowly (∼c ln1/t), D2(0+)=−∞ for every ray: local concavity at boundary without any interior dip. Ray profiles at t∈{.01,.05,.1,.2,.25,.4,.5,.6,.75,1}: every value strictly above baseline; min profile **`.476347903519`** at g182,t=.01 (still `.046665` above baseline); no below-baseline/≤0. No proof; no unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase54.md](README_phase54.md), [README_phase48.md](README_phase48.md).
Natural logs; `u=u1`; `p_q(x)=q_{Kx}/|H|`, `q∈Δ343`; C1 K rows as Phase48.

---

## 0. Baseline and derivative results

- **Baseline q=δ0** exact: **Rphi `.429682791149131`**, R2
  `.261451487651482`, RJ `.202629573137674`, Rfull
  `−.047144442520557`, Ea `2.901287858253706`, target `1.708459928276`,
  Cfull `.189889019427542`. Verified via `c1_coset.eval_q`.
- **All342 rays** `q(t)=(1−t)δ0+t e_g`, g=1..342. Forward differences:
  `D1(h)=(R(h)−R0)/h`,
  `D2(h)=(R(2h)−2R(h)+R0)/h²`, h=0.02,0.01,0.005,0.0025; exact
  evaluator double precision; R(h) values exact to ~1e−12, D2 noise
  around1e−7 vs magnitudes hundreds.
- **D1 positive all342** at all h: at h=.0025 range **5.389622–7.782998**;
  D1(h) increases as h decreases (see sample table).
- **D2 negative all342** at all h:
  - h=.005: min **−310.047177** (g252), max −100.517606, negative342/342.
  - h=.0025: min **−604.252039** (g7), negative342/342; magnitudes grow
    roughly doubling as h halves.
- **Curvature is singular at the boundary, not a finite negative
  eigenvalue:** D1(h) grows as h→0 and D2(h) diverges to −∞. Fitting
  `D1(h)=c ln(1/h)+(c+d)` over h=.01,.005,.0025 gives c>0 for all rays:
  c range **`.521614271–1.102396068`**, mean `.976750533`, median
  `.986164495`, c max g7; max fit residual `.073508` (higher-order terms
  for some rays). Model `R(t)=R0+c t ln(1/t)+d t+…` predicts
  `D2(h)≈−2c ln2/h`, matching observed h scaling (e.g. g1 c=.984,
  D2(.005)=−273.78, D2(.0025)=−543.76 ≈2×).
- **Sample ray table** (D1 / D2 at h=.02,.01,.005,.0025):
  - g1 c=.984: D1 5.097/5.789/6.473/7.153; D2 −68.96/−138.24/−273.78/−543.76.
  - g2 c=.981: D1 5.136/5.791/6.479/7.151; D2 −63.39/−130.97/−275.24/−537.42.
  - g49 c=.793: D1 4.320/4.882/5.373/5.982; D2 −60.29/−112.48/−196.42/−486.85.
  - g245 c=.930: D1 4.701/5.312/5.956/6.602; D2 −61.10/−122.17/−257.78/−516.28.
  - g342 c=1.007: D1 5.113/5.809/6.517/7.205; D2 −57.43/−139.14/−283.15/−550.13.
  Full all342 D1/D2/c/d tables in `outputs/c1_ray_derivs.json`.
- **Richardson/accuracy note:** because D2~−2c ln2/h is singular at h=0,
  Richardson extrapolation of D2 does not converge to a finite value;
  it diverges as h↓. D1 is finite at each h>0 but diverges +log as h↓;
  its apparent "minimum slope"8.96 from Phase48 corresponds to a
  finite-difference step, not a bounded derivative. Sign D2<0 is robust
  (all342, all h); no numerical-noise ambiguity.

---

## 1. Ray profiles / interior dips

Exact Rphi evaluated at t∈{.01,.05,.1,.2,.25,.4,.5,.6,.75,1} for all342
rays (3420 exact values):
- **Every sampled Rphi is strictly above baseline** R0 `.429682791149`.
- **Minimum profile value `.476347903519`** at g182,t=.01; margin above
  baseline **`.046665112370`**. Maximum profile value `1.486104897267`.
- Count below baseline (tolerance1e−12): **0**; count Rphi≤0: **0**.
- Earlier Phase48 t=.25,.5,.75 scan also all above baseline (minimum
 1.0140097 at t=.25); adding near-zero t=.0025–.1 confirms no interior
  dip below baseline anywhere sampled.
- Thus every ray is **strictly increasing from its boundary minimum q=δ0
  at small t**, even though D2<0 near t=0: positive `c t ln(1/t)` plus
  linear term dominates the downward curvature. q=δ0 remains the ray
  minimum among tested points; no below-baseline or negative Rphi.

---

## 2. Artifacts / timing

- `scripts/c1_ray_derivs.py`: all342 ray finite differences, singular-law
  fit, sample tables, profile scans; uses Phase48 exact
  `scripts/c1_coset.py` evaluator plus `phi_collision.py`, `entropy_lib.py`.
- `outputs/c1_ray_derivs.json`: baseline, all342 D1/D2 h tables, fitted
  c,d/intercept/residual, profile values t=.01–1, best/min/max, counts.
- Script wall **37.38 s** (derivative evaluations + all profiles).
  No pycache/network/installs/git; writes only this member directory.

**Not done:** random tangent Hessian directions at δ0 or interior
mixtures (w2/w4); exact analytic proof of singular law; no below-baseline
Rphi, no interior dip, no Rphi≤0; no proof; no unconditional Theta claim;
EOH out of scope.

---

## 3. Handoff to lead

- Verified baseline C1 q=δ0 Rphi **`.429682791149131`**, R2
  `.261451487651482`.
- All342 rays: **D1(h)>0 all** (h=.0025 range5.3896–7.7830); **D2(h)<0
  all at all h** (h=.005 range−310.047 to−100.518, most negative g252;
  h=.0025 min−604.252 at g7); magnitude grows as h↓.
- Boundary singular law fitted `Rphi(t)=R0+c t ln(1/t)+d t`: c>0 all342
  (range.521614–1.102396, mean.976751, median.986164; max g7); hence
  D1(0+)=+∞ slowly, D2(0+)=−∞; negative curvature near boundary is real
  but singular and does **not** create interior lowering.
- Profiles all342×10 t: every Rphi above baseline; min `.476347903519`
  at g182,t=.01; zero below baseline/zero Rphi≤0. No improvement over
  C1 baseline; no proof; no unconditional Theta claim.
