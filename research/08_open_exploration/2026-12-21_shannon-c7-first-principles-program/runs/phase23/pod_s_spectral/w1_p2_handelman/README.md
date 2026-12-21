# Phase 23 / Pod S / worker `c7-s-w1` — n=2 symmetry-reduced Handelman LP certificate attempt

**Write scope:** only `runs/phase23/pod_s_spectral/w1_p2_handelman/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No actual Handelman certificate for normalized `L_C0*≥0` on P2 at degree≤4.** Both degree-3 and degree-4 symmetry-reduced orbit-sum LPs are **infeasible** with Farkas duals; degree4 gives a rational-rounded Farkas y (denom1000) verified on the stored float A,b. No `Q<0` baseline found; no finite-only Θ claim.

## 1. n=2 values at `C0*=.404881748688` (`scripts/q2_lib.py`)

`L=1−lnC0−C_full/C0−target`, `C_full=m⁻²Σp_xp_y²W²`, `target=(ln(1/u1)/m)Σp_xp_yW a`, `m=θ⁻²`.
| point | C_full | target | L | R_full |
| :--- | ---: | ---: | ---: | ---: |
| p2 | .6129735246 | .2285188583 | **.1616844563** | .2609146756 |
| p1² | .5037270113 | .2757209952 | .3843055794 | .4099998068 |
| uniform2 | .1317646010 | .6195394524 | .9591810653 | 1.4071988216 |

All positive; no P2 negative baseline found here.

## 2. Orbit enumeration (G2 order392)

`G2=F7² translations (49) ⋊ signed coordinate permutations (C2²⋊S2, order8)`; exact monomial orbit counts degree0..4: **`[1,1,10,73,808]`** (cumulative d3:85, d4:893). Generated/reps/members in `scripts/01_assemble_n2_handelman.py`.

## 3. Degree-3 LP (`outputs/01_n2_handelman_d3.json`)

- P2 face dim24; 300 train+120 held-out positive random affine samples; A 420×85; eval 0.33 s.
- rank(A_train)=**12** (`sv_max=24.6845168`, `sv_min=3.09e−18`).
- HiGHS LP `c≥0, Ac=b`: **infeasible**.
- Farkas: `b·y=-0.165119108289`, `min Aᵀy=-3.64e−17` (float zero), `||y||₂=17.15337`.
- max slack `max t s.t. Ac+t1=b`: **−0.2008263638** (negative → no nonnegative c even with positive slack; infeasible).

## 4. Degree-4 LP (`outputs/01_n2_handelman_d4.json`)

- A 420×893; eval ~16–19 s; rank(A_train)=**81** (`sv_max=24.6845359`, `sv_min=4.77e−19`).
- LP **infeasible**; Farkas: `b·y=-0.00137177524748`, `min Aᵀy=-1.0842e−18`, `||y||₂=15.9201243`.
- max slack: **−0.0128443782701**.
- **Rational-rounded y/1000:** `b·y=-0.0001825859740`, `min Aᵀy=+1.25660713e−8>0` on stored float A,b (y_num saved in JSON; max rounding diff .000477). This certifies sampled infeasibility on the stored floating A,b; exact interval certification not done (A,b not rational-exact).
- `outputs/n2_d4_data.npz` stores A,b (420×893) for audit.

## 5. What was not done / status

- Degree5+ or SOS Gram alternative **not attempted** (lead stop after d4; orbit counts/size grow).
- No actual nonnegative certificate exists at d3/d4 on sampled P2 face points; Farkas duals imply no orbit-sum Handelman representation in these bases. No proof of Q≥0 or Q<0 across all P2 points; all numeric.
- No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/q2_lib.py` — n2 L/R_full evaluator.
- `scripts/01_assemble_n2_handelman.py` — group maps, orbit reps/members, face sampling, A assembly, LP/Farkas/max slack; run `... 3` or `... 4`.
- `outputs/01_n2_handelman_d3.json`, `outputs/01_n2_handelman_d4.json`, `outputs/n2_d4_data.npz`, `outputs/summary.json`.
- `README.md`, `submission.md`.

Run pinned; d3 <2 s, d4 ~16 s. No files outside scope; no `__pycache__`.
