# c7-e-w5 — Phase 27: n6 hitting-plane crystals; R_full negative; **R_J negative at K\*** while R2/R_phi stay positive

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-149`. **Harness PASS 5/5** (`outputs/ptc_phase27_report.json/.txt`).

## Lead K (verified)
`K=span_F7(v1,v2)`, `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`: `|K|=49`; all 48 nonzero k hit `{3,4}`; `K∩D6={0}` (both `{0,±1,±2}` and centered `{-1,0,1}`); `K⊂A6` allowed Fourier. `|K⊥|=2401`; row-difference set `D=K⊥∩{-1,0,1}^6` has **13** elements.
`p=uniform K⊥`: support 2401, Fourier support exactly K (49 coeffs, forbidden mass ~0), energy `θ^-6=.000749899526`; `Wp=θ^-6` on support (err <1e−10) and `≥θ^-6` off support ⇒ exact P6 u1 crystal.

**Lead K values (independently matched):** `E[a]=2.01228718899`, `C_full=.326405868418`, `R_full=−.065347000819` (negative), `R_J=.105648766900`, `R2=.190253473025`, `R_phi=.32882005056`; level `EC=[.494144236,.826584903,.728297467,.924794925,1,1]`; `E[−lnC]=[.704927829,.242819163,.326807438,.100659721,0,0]`; `Eφ=[.725259719,.253585174,.428182142,.106753694,0,0]`; target `1.18496067765`. `R_J≤R2≤R_phi` (R_full not ordered).
**Actual `H(p)−L6=ln2401−6lnθ=.58806927074`** (>R_phi). Brief numeric `4.47989` is `6ln(1+2u)`, not `ln2401−6lnθ`; flag. `6ln(1+2u)=4.479889569`.

## K\* negative-R_J plane (independently verified; w2 random_9858)
`v1=(4,2,1,4,3,0)`, `v2=(4,3,1,1,0,2)`. `|K|=49`, every nonzero hits `{3,4}`, `K∩D6={0}`, `|K⊥|=2401`, row support `D=K⊥∩{-1,0,1}^6` size **11**.
Uniform `K⊥`: exact P6 crystal (support 2401; energy `θ^-6`; `Wp=θ^-6` on support, `≥` off with errors <1e−9; Fourier support K, 49 coeffs). Independent values:
- `E[a]=1.77039155761`, `target=1.04251738583`, `C_full=.335985089360`, `R_full=.048171111078` (positive)
- `EC=[.734697064096,.737684887429,.692842833130,.958264331862,1,1]`
- **`R_J=−.020398119960` NEGATIVE**
- `R2=.030747107974` positive; `R_phi=.328194578472` positive; `H−L=.58806927074` positive.
Thus **R_J positivity is refuted at a u1 global minimizer crystal**; R2/R_phi positivity still holds at K\* (and across w2 scan). `R_full` is positive at K\* but negative at lead K: R_full relaxation fails too. Neither failure contradicts valid R2/R_phi/H−L hierarchy.

## w1/w2 audit
- **w1 `hitting_crystal.json`:** K49,Kperp2401; P6 residual <1e−18, Fourier only K; EC/EL/Ephi/R_J/R2/Rphi/Rfull/Cfull/Ea/HminusL match ours to ~1e−10 (HminusL .588069271).
- **w2 `02_verify_negative_rj.json`:** K\* basis, hitting48, H_size2401, Hcube11, `E_a=1.7703915576`, `target=1.0425173858`, `C_full=.33598508936`, `R_full=.04817111108`, `R_J=−.02039811996`, `R2=.03074710797`, `H−L=.58806927074` all independently reproduced.
- **w2 `01_scan_hitting_planes.json`:** 647 hitting planes found of 40,000 random tries; **96 planes with R_full<0**; min R_full `−.065347000818` at lead K; **min R_J `−.020398119960` at random_9858 = K\***; min R2 `.0219554322>0`; min `R_phi=.2968474043>0`. R2/Rphi≤0 not found.
- **w3/w4 outputs absent at harness run** (inventory logged; w4 only empty log). No w3/w4 claim accepted; independent K\* audit stands.
- No unconditional Θ claim; corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase27_harness.py`.
