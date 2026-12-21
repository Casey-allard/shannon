# Phase 23 submission — `c7-s-w1`: n=2 Handelman LP at u1

**Scope:** Phase 23, Pod S, task-137. Write scope only this directory.
**Verdict:** no actual Handelman certificate at degree≤4; degree3 (85 cols rank12) and degree4 (893 cols rank81) both LP-infeasible with Farkas duals; degree4 rational-rounded Farkas y/1000 verified on stored float A,b. No finite-only Θ claim.

## 1. n2 Q values (`C0*=.404881748688`)

p2: L=.1616844563, R_full=.2609146756 (`Cfull=.6129735246,target=.2285188583`);
p1²: L=.3843055794, R_full=.4099998068;
uniform2: L=.9591810653, R_full=1.4071988216. All positive; no baseline negative.

## 2. Orbit counts

G2 order392; monomial orbit counts degree0..4 `[1,1,10,73,808]` (cumulative85/893); generated reps/members in script.

## 3. Degree3 LP (`outputs/01_n2_handelman_d3.json`)

Face dim24; 300 train+120 test positive affine points; A 420×85; rank12; LP infeasible.
Farkas `b·y=-0.1651191083`, `min Aᵀy=-3.64e−17`, `||y||₂=17.153`; max slack `max t` with Ac+t1=b = `-0.2008263638`.

## 4. Degree4 LP (`outputs/01_n2_handelman_d4.json`)

A420×893; rank81 (`sv_max24.684536`, `sv_min4.77e−19`); LP infeasible.
Farkas `b·y=-0.001371775247`, `min Aᵀy=-1.084e−18`, `||y||₂=15.92012`; max slack `-0.0128443782701`.
Rational y/1000: `b·y=-0.000182585974`, `min Aᵀy=+1.25660713e−8` on stored A,b (y_num saved); certifies sampled infeasibility on floating A,b; no interval-exact proof. A,b saved `n2_d4_data.npz`.

## 5. Not attempted

Degree5+ or SOS Gram alternative not attempted (lead wrap after d4). No proof Q≥0/Q<0 globally; no finite-only Θ claim.

## 6. Files

`scripts/q2_lib.py`, `scripts/01_assemble_n2_handelman.py`; outputs `01_n2_handelman_d3.json`, `01_n2_handelman_d4.json`, `n2_d4_data.npz`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
