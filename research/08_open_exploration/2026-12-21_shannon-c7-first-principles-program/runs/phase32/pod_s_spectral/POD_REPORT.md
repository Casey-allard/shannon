# Pod S — POD_REPORT (Phase 32)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-165` |
| Phase | 32 — sharp 3-moment/skewness envelope, Y∈[0,ln3], per-level proof |
| Write scope | `runs/phase32/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-32 complete |

## Verdict
**The sharp 3-moment (mean+variance+skewness) envelope PASSES at the n9 R2 shear and certifies a positive lower bound on R2.** Baseline K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: R2=.006290758767103,R_J=−.020822570099730,R_phi=.516431574789006,Ea2.801243955545724,target1.6495478150368095,C_full=.1915275531742883,R_full=+.003175784868794,H−L9=.8821039061113574,D39; C_i∈[.530629349,1],Y_i∈[0,.633691526]⊂[0,ln3]. Correct moments: μ=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; var=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]; κ3=[0,.000480695426,−.012927569734,.000012313454,0,−.002744899079,0,0,0]; raw m2=[.185286692200,.045206064762,.290139535937,.041740756806,0,.110927798169,0,0,0]; raw m3=[.079756546829,.011497062500,.165604549805,.008975028470,0,.039946488059,0,0,0]. Actual Σg=.027113328866837.

**3-moment envelope:** Y∈[0,L3=ln3], γ=κ3/v^{3/2}, p=(1−γ/√(γ²+4))/2, d=√(v/(p(1−p))), a=μ−p d, b=μ+(1−p)d; if 0≤a<b≤L3, **G3=μ+ln[(1−p)e^{−a}+p e^{−b}]** (p weight at b). Extended T-system Wronskian12e^{−y}>0; Hermite cubic q at a,b remainder f−q=e^{−ξ}/24(y−a)²(y−b)²≥0 ⇒q≤e^{−y}; E[e^{−Y}]≥two-point value; equality iff actual two-point law on{a,b}. Baseline per-level G3: i1 0; i2 .002319436705825 (=g actual); i3 .017264762491057 (g .017281463891); i4 .000726520848139 (g .000726528389); i6 .006774367226907 (g .006785899881); others0. **ΣG3=.027085087271928432** (loss vs actual .000028241594908 =0.104%); **R_J+ΣG3=+.0062625171721948925>0; margin over −R_J=+.006262517172>0 ⇒ PASSES ΣG3≥−R_J and certifies R2≥+.006262517>0**; c3=.0006958352413549881 vs c0=R2/9=.0006989731963447839 (99.55%). w5 conservative dual-adjusted ΣG3_adj=.02708505237420658; RJ+sum=.00626248227448>0; c_env3=.0006958313638>0; all adj≤actual; both pass. w2 raw LP sum .027085378887 overestimates levels1,3 by~8e−8 due dual tolerance; raw NOT valid as printed; corrected by w3 Hermite/w5 adj.
**G2 comparisons:** L=ln7 ΣG2=.015618537452,RJ+sum=−.005204033<0 fail; L=ln3 ΣG2=.019878462866,RJ+sum=−.000944107234<0 fail by .000944107234; baseline-specific support Lmax=.633691526 ΣG2=.023962102,RJ+sum+.003139532>0; atomic exact gaps=.027113329 recovers R2 exactly (data-specific). w4 is 2-moment/support G2, not G3.
**Support tested:** w1 n9 baseline minC .530629; n9 bestRphi minC .455594419 (global min tested), maxY .786152296<ln3; n6/n9 direct crystals minC≥.488815; no violations. n12 per-atom not recomputed by w1; w4 support rows no violation. Structural all-crystal proof C_i≥1/3 not supplied.
**All tested crystals pass G3:** n9 baseline unique tested G2(L3) failure (−.000944107), passes G3 +.006262517. Other negative-RJ crystals already pass G2(L3): n6 K* RJ−.020398,G2 .040928; n6 bestR2 RJ−.011569,G2 .027755; n12 K6star×2 RJ−.040796,G2 .081857; n15 n6star⊕n9R2 RJ−.041221,G2 .060807. RJ>0 crystals trivially pass; random n6 647 planes positive_shortfall_count0. Since G3≥G2, all pass G3; no counterexample. Complete n12 per-atom not done by w1; w4 tested direct sums/support.
**Per-level proof attempt (w3):** conditional analytic/Hermite certificate given baseline moments/nodes inside[0,ln3]; q≤e^{−y} via nonnegative remainder, matches moments0..3, so E[e^{−Y}]≥two-point value; sums give R2≥RJ+ΣG3=.006262517>0 (c≥.000695835) at this crystal. Dense q≤f max violation0; float64 moments; no rational/interval enclosure. Not uniform all-crystal/all-n: uniform moment/node control, structural C_i≥1/3, boundary Radau/Lobatto if nodes exit [0,ln3], G3 nonconvex; residual slack from 3-atom levels i2,i5 (~1.67e−5,1.15e−5)/i3 (7.5e−9); 4-moment/atomic could recover c0 but distribution-specific.
**Audit/flags:** w5 final pass:true,audit_complete:true; verified baseline moments,G3 theory/formula/sharpness,w3 exact/w5 adj,w4 flags,w1 corrected moments. w2 raw LP overestimate flagged (raw diagnostic only; no final summary; fallback docs). w4 is G2 not G3. w1 Phase32 moments match (maxdiff≤5.3e−13) but its H_minus_L field still wrong −4.9556265 vs actual .882103906111; ignore that field. No exact/rational/interval per-level proof; floats only. No finite-only Θ claim; corridor unchanged.

## Blockers
Uniform all-crystal/all-n ΣG3≥−RJ+cn proof absent; node feasibility/boundary formulas; structural C_i≥1/3 proof; rational interval enclosure; G3 nonconvex; residual 3-atom slack; w2 raw corrected; w4 G2; w1 H−L field bug. No R2≤0; R_phi positive; no finite-only Θ claim.

Files: PHASE32_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_moments_crystals/,
w2_3moment_envelope/, w3_3moment_theory/, w4_atomic_envelope/,
w5_phase32_audit/.
