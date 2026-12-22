# W3 Phase-99 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase99). Scope `runs/phase99/pod_s_spectral/w3_multicoset_rate/` only. **Correction:** first rank2 run was INVALID (filtered digits {0,1,6} but explicit D uses signed {-1,0,1}, missing -1; fake .026 rates withdrawn). Fixed category mapping, verified weights sum1, rerun; current outputs/JSON valid.

## Rank≥2 / multi-coset search — no below gamma
F2 cost `c_A=Σ_y p_B(y)R_A(−Uy)`, rate c_A/nA; output pmax generalized `H_{A,U}=max(pmax_B,max_k Σ_t μ_t q_{A,t}[k])`. Only ±t* coset below R0; penalty condition n21 needs p1−132.7p2−208.4p3 >p_req≈.526; rank≥2 linear sign combinations landing outside {0,±t*} cost heavily.
Explicit signed B results:
- **B=n21 D7721**: single best j10 rate **.045076286441282046>target**; rank2 collinear best c=.9467461486601142 rate **.045083149936195915>** (all210 pairs); noncollinear best c=.9884446176155532 rate **.047068791315026344>**; none below.
- **B=n30new D355543**: single j22 rate **.045075908347573794>**; rank2 collinear best c=.9467461486601142 rate .045083149936195915> (70 sampled pairs); noncollinear .9884487721490696 rate .04706898914995569>; none below.
- **B=n24new** not separately rebuilt in compact run (w1/w4 cover other B); no claim.
- Search structured finite vector list; not exhaustive all U. No rank2/multi-coset map below gamma; baseline exact .045075458809145327895… remains rounding-level below target only.

## n63 outer-A audit
- target R63=**2.8397539049761558**; current2.8400864301790016.
- **Corrected pure-kernel outer A=n42,B=n21 bound:** R_B=R21(0)=.9468978101682337; c≥minR42=1.8929044891785722 ⇒ **R≥2.839802299346806 > target by .00004839437**; even ideal coset mapping on B=n21 cannot beat gamma. Phase98 lowerbound minR42+minR21=2.839206963 double-optimistic (minR21 is coset, not kernel base); corrected.
- w2 Phase99 structured: current nested coset min2.8394910939225193, eff rate at p* **.04507576595247>gamma** (reqp .5585502307); blockdiag min achievable2.8392069630890404, eff rate **.04507573468658>gamma** (reqp .5406445685). No rate lower/record.
- Ranks/structured q w2 validated; no new candidate; no propagation.

## Files/limits
README.md,submission.md/json,scripts/01_rank2_n63.py,outputs/01_rank2_n63.json/log. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged. Limits: structured rank2 samples, B n24new not rebuilt here, w2 structured n63 coverage cited; no global no-go.
