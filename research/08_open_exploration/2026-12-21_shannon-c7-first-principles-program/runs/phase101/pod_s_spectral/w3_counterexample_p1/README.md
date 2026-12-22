# Pod S / W3 Phase 101 — independent P1max counterexample search for B=n21,n24new,n30new

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase101; parent `c7-pod-s`) |
| scope | `runs/phase101/pod_s_spectral/w3_counterexample_p1/` only |
| status | complete audit: **no P1>p* counterexample and no full coset cost<gamma found**; best P1 n21=.4968534945908336,n24new=.4984566348240828 (from sparse/dense SA search), n30new known global best=.5101904411334428 at ambient coordinate col22 (w2/w4/Phase100; our RREF-coordinate SA under-searched at .499164 and is superseded); all gaps to p*=.5260475418008436 negative; full costs all>21gamma; no upper proof/branch-and-bound completed beyond empirical coverage |

## 0. Setup / exact full-cost condition

B distributions p_y=U^wt/Z with full Z (n21 Z7.832192218161073; n24new Z10.509473441956604; n30new Z18.92239902041133). For functional v, π_c=Pr(v·y=c), c∈F7; P1=π1+π6. Only ±t* cosets below R0; full coset cost=`Σ_c π_c R21(c t*) = R0−δP1 +(R2−R0)π2 +(R3−R0)π3` (R(±2t*)=R2=R(±5t*)=1.025850155424; R(±3t*)=R3=1.070974171844). Gamma comparison: full cost<21*gamma=**.946584634992052**; P1>p*=.5260475418008436 is necessary but **not sufficient** because π2/π3 penalties (c2=.078952345, c3=.124076362) can overwhelm. Any counterexample must be checked on all π_c, not P1 alone.

## 1. Search results (real outputs)

Files: `outputs/01_p1_search.json/log`, `outputs/02_ambient_seeds.json/log`, `outputs/03_known_best.json`.

* **B=n21 D7721:** best P1=**.4968534945908336** (gap to p* −.029194047210); achieved by coordinate/linear v=[..,−1 at 10,..]; π=[.5031465054,.2484267473,0,0,0,0,.2484267473]; full cost=.946602015266923; rate=.045076286441282046; **>gamma by8.2763e−7**; beats_gamma=False. SA evals84,314 (15.8s).
* **B=n24new D22755:** best P1=**.4984566348240828** (gap −.027590906977); v coords [1,0,..,1 at11/6 at11 depending sign] from SA; π=[.43825682,.2492283174,.0316432726,0,0,.0316432726,.2492283174]; full cost=.951597682026201; rate=.045314175334581; **>gamma by2.387e−4**; beats_gamma=False. SA evals61,368 (44.6s).
* **B=n30new D355543:** known global best P1=**.5101904411334428** at ambient coordinate **col22** (w2/w4/Phase100; ourexplicit ambient column scan `03_known_best.json` confirms). π=[.4898095589,.2550952206,0,0,0,0,.2550952206]; full cost=.946594075299050; rate=.045075908347574; **>gamma by4.495e−7**; beats_gamma=False. Gap to p* −.015857100667. Our RREF-coordinate SA search found .499164695780 (evals3545,50s) and ambient-seed attempt .499283421489, **below known .51019044**; those searches under-searched n30 because coordinate-seed functional mapping was wrong (RREF basis not orthonormal/ambient-coordinate columns did not directly map through RREF V); explicit ambient coordinate scan fixes best known; report global best .51019044, do not claim our SA best as global.
* **No candidate P1>p***: gaps n21−.02919,n24new−.02759,n30new−.015857. Adjacent n24 P1 .49846 full cost actually much worse .9516 because π2=π5=.03164; shows P1 threshold alone insufficient and full-cost check essential.
* **No full cost <21gamma** in any tested candidate; all best full rates above gamma. Baseline exact single-col n21 asymptotic rate .045075458809145327895 is only rounding-level below target; no genuine new record.

## 2. Search coverage / limits

* n21: all coordinate starts+random180 starts+hillclimb/random perturbations,84,314 exact evals; best equals max coordinate; no P1>p*.
* n24new: coordinate+random180 starts+hillclimb,61,368 evals; best .4984566; no P1>p*.
* n30new: RREF-coordinate random35 starts+hillclimb 3,545 evals found .499164; ambient coordinate scan finds known .510190441; exhaustive full F7^d (d19) impossible; no proof upper bound P1<p*; search under-sampled relative n21/n24 due cost per eval; w2/w4/Phase100 best .51019044 cited.
* No branch-and-bound/upper proof for P1max completed; Phase100 hyperplane certificate bounds outside mass for any β (min outside .09091898>Bmax), but does not directly bound P1; a P1 upper proof would need e.g. dual/Fourier/covering argument. We report empirical no-counterexample and honest coverage limits.
* Any future P1>p* candidate must compute full π0..π6 (correct Z) and full cost; only count if full cost<21gamma; must satisfy rank/hitting/D/Decimal proof (not reached).

## 3. Bounds / conclusion

* No counterexample to P1max(B)≤p* found; best known P1: n21 .496853494591, n24new .498456634824, n30new .510190441133; all <p*=.5260475418008436.
* No functional whose full coset cost beats gamma; best tested full rates: n21 .04507628644>gamma,n24 .04531417533>gamma,n30 .04507590835>gamma.
* Recurrence-only; no Θ overclaim/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
