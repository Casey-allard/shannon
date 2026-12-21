# Pod S — Phase 17 LEDGER (task-121, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN. All writes under
`runs/phase17/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AD1 | n=6 face/tangent structure | VERIFIED (w4) | N117649; rank W^⊗6=15625; affine/tangent dim102024; support H×H2401, outside115248; H×H vertex; tangent cone{z∈kerW6:z_out≥0}; product tangent dim436; nonproduct complement101588. |
| AD2 | Explicit nonproduct P6 p_outer | VERIFIED (w4,w1,w2,w3,lead) | H6=ker(1,2,3,1,2,3), size16807; D6 coset weight sums12.6035613368,counts[105,104×6]; W6 p_outer=θ^-6=.0007498995262 all cosets; H×H⊂H6 so z=p_outer−p0 feasible t∈[0,1]. |
| AD3 | p_t table | VERIFIED (w1,w2,w3,lead) | t0 .3049813259077/.1625024221773; .001 .312993094038/.165283111919; .01 .365359608761/.190331379579; .1 .710509695857/.442205463152; .5 1.776281817718/1.511383334563; 1 p_outer 2.460887309354/2.301911489432 (lead sparse Rφ2.460887309353969,R2 2.3019114894321,target1.8586183573165376,Eφ4.31950566667,Eneg4.16052984675,EH4.39259777711; w1 coset evaluator validated7e-14,m error≤1e-18). Slopes at0 Rφ+8.011768,R2+2.78069; monotone increase. |
| AD4 | First variation at H×H | VERIFIED (w4) | levels i=1,2,4,5 deterministic C=1; φ(1−ε)≈(ε/2)(1+ln(2/ε)), derivative→−∞ wrt C; generic feasible nonproduct directions 1−C_i=a_i t+O(t²),a_i>0 ⇒ Rφ right derivative +∞ positive barrier; no first-order negative Rφ; Rφ not differentiable/C² at H×H,no finite Hessian. Product uniform ray slopes~19.616/5.122 positive. R2 deterministic levels d/dt[−lnC_i]=−C_i'(0)≥0; nondeterministic levels0,3 may either sign; full derivative not computed by w4; p_t slope+2.78069. |
| AD5 | Mixtures/tangent search | VERIFIED NEGATIVE (w1,w2,w3,w5) | w1 hyperplane-product mixtures support4753:0.5P11+0.5P22 Rφ1.086573181/R2.916789898;0.1P11+0.9P22 Rφ.622491034; cross same; n3 tangent v=H2−H1,d=v⊗H1/H1⊗v ε1e-4 Rφ.305841168/R2.162693945 slopes+8.598418/+1.915229. w2 H×H+Q×H t.1 .570841594/.353864347,c.095140266;t.5 .955649959/.781305696,c.159274993;Q×Q t.5 1.086573181/.916789898,c.181095530. w5 H×H+coset mixture t.001/.01/.1 Rφ.312798/.360107/.624305,R2.165203/.189534/.427541. w3 final full p_t ray t=.001/.01/.1/.5/1 matching w1; nonproduct .5 mixtures H×H+H_g⊗H_h g=h=(1,0,0)/(1,1,1) support4802 Rφ1.20124595/R2 1.02918985,c.20020766/c2.17153164; H_dir124⊗H_dir124 support4753 Rφ1.08657318/R2.91678990,c.18109553/c2.15279832; all above H×H. |
| AD6 | w5 audit | PASS | pass true discrepancies empty; own sequential evaluator; H×H support2401 q pairs21609 Rφ=.3049813259074,R2=.1625024221775,chain residual2.2e-13; p1^⊗6 support15625 q pairs1771561 Rφ=1.967741593173,R2=1.583778157244=6×p1,W residual6.5e-19;5 small n3 sparse-vs-dense diff≤1.4e-16; p_outer heavy not independently re-evaluated by w5 but w1/lead/w2/w3 match. |
| AD7 | **No Rφ≤0/below H×H** | VERIFIED sampled | Best H×H Rφ=.304981325907,R2=.162502422177; per-coordinate c=.0508302209846,c2=.02708373702955; all nonproduct tested above. No counterexample. |
| AD8 | Global positivity/minimality | OPEN | Search not exhaustive; full P6 dim102024 not optimized; no proof Rφ≥.304981325907 or R2≥.162502422177 on P6 or Rφ≥c n; need global inequality/rigorous branch. |
| AD9 | R2 nondeterministic level signs | OPEN | At H×H levels0,3 may either sign; w4 no full directional derivative along p_outer−p0; finite p_t positive/monotone; no general sign proof. |
| AD10 | Untested nonproduct directions/finite-t | NOT DONE | Other H6/kernel points, full mixture weight optimization, far from ray, random large-support P6 points; finite-t dips not ruled out. |
| AD11 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no p Rφ≤0; no all-n proof; if uniform positive c then weak TRMI conditional Θ(C7)<θ; no finite-only claim. |

## One-line Phase-17 outcome
n=6 nonproduct search negative: H×H .304981325907/.162502422177 remains best;
p_outer uniform H6 support16807 Rφ2.460887309354/R2 2.301911489432, p_t ray
monotone (slopes+8.011768/+2.78069); all mixtures/tangents above; Rφ generic
nonproduct first variation +∞ barrier; no counterexample/global proof; R2
nondeterministic signs/finite-t dips open; sample only; corridor unchanged.
