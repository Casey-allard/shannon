# Pod S / W3 Phase 98 — recurrence-rate optimization audit (self-consistent F2 maps / alternative A)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase98; parent `c7-pod-s`) |
| scope | `runs/phase98/pod_s_spectral/w3_rate_optimization/` only |
| status | complete audit: **no genuine new map/A-Factor lowers recurrence rate**; exact baseline single-column rate `0.045075458809145327895…` is **below the rounded target `0.04507545880914533` by ≈2.1e−18** purely from rounding (not a genuine map improvement); explicit B n21/n30new maps worse; iid multi-column generalized-H patterns worse except single-coordinate baseline; n42 ideal-only promising but effective single-col at p* worse and needs p≥.55524; n63 bound-only; no candidate validated below baseline |

## 0. Exact baseline / rounding clarification

Phase97/98 recurrence baseline single-column A=n21 (active coord13):
* p* = .5260475418008436; R21(0)=.9468978101681191, R21(t*)=.946302473908208, delta=.000595336259…;
* exact Decimal using exact q0/q1 and exact coset tokens:
  **rate_single_exact = 0.045075458809145327895062104727267680710067109733613033441707377264347585586202…**
* Target written `.04507545880914533`. Exact baseline is **below target by 2.105e−18** (roundoff level of decimal target, not a new construction/map improvement). Float64 comparison gave .04507545880914537 vs target, which inverted the sign; the Decimal result is authoritative. **No genuine lower than baseline was found.**
* p required to beat target at n21 single-col: `0.5260475417897741` (float; exact baseline p*=0.5260475418008436). Ideal n21 coset-min lower bound rate = R21min/21 = **.0450620225670575**, below target; hence n21 is the only known A whose ideal lower bound beats target, but realized single-col is within ~1.4e−5 of ideal.

## 1. Generalized self-consistent map

For F2 with top A and B distribution μ on D_B (weights p_B), `D'={(y,x):y∈D_B,x∈T_A(−Uy)}`. Exact additive formula (Z_A constant; n21/n12/n42 coset spectra/factor arguments):
* `R' = R_B + c_A(U,μ)`, `c_A = Σ_y p_B(y) R_A(−Uy)`;
* output prefix coordinates retain B coordinate marginals; A-block coordinate k has mass `q'_k = Σ_t μ_t q_{A,t}[k]`, so `p' = H_{A,U}(μ) = max(pmax_B, max_k q'_k)`.
For rank1 `U=t_A⊗w`, `−Uy=ℓ_w(y)t_A`; if ℓ values c∈F7 with distribution `π_c`, then `c_A=Σ_c π_c R_A(c t_A)` and generalized H is `H_{A,w}(p)=max(p,max_k Σ_c π_c(p) q_{A,c t_A}[k])`; fixed point iterated p_{m+1}=H(p_m); effective rate = `c_A(p_fixed)/nA`. This is the self-consistent generalization of Phase97's single-column H (w=e_j gives π from Bernoulli p on coordinate). For multi-column/rank≥2 linear U, distribution of Uy is a convolution/linear image of B joint law; same formulas hold with μ_t. Gaussian/iid synthetic B model used for generalized H exploration (independent ternary coordinates with nonzero marginal p, ± symmetric), and explicit real B sets n21 D7721 and n30new D355543 were also searched.

## 2. Searches / results (all saved `outputs/01_rate_bounds.json`)

* **Explicit B=n21 (D7721, pmax .4968534945908336):** best single coordinate j=10 gives c=.946602015266923, incremental rate **.045076286441282046 > target**; 300 random functionals + coordinate descent found no improvement over single coordinate (same c). No below-target map.
* **Explicit B=n30new (D355543, pmax .5101904411334428):** best single coordinate j=22 c=.9465940752990497, rate **.045075908347573794 > target**; 100 random functionals+descent no improvement. No below-target map.
* **Iid generalized-H search** (supports 2–4 coefficients; fixed-point iterated; ~108 patterns): only single-coordinate e0 rates ≈ baseline (float .04507545880914502; exact baseline .0450754588091453279); all multi-coordinate patterns worse, e.g:
  * e0+e1: rate .04559643018412459 > target
  * e0+2e1: .04683424311009083
  * e0+e1+e2: .04603189221582618
  * e0+2e1+3e2: .04784456743212149
  Because R_A(c t*) is much higher for c=±2,±3 (tab: c0 .94689781, c±1 .94630247, c±2 1.02585016, c±3 1.07097417; only ±1 below R0). Any multi-coordinate linear functional introduces π_{±2},π_{±3} with severe penalty; random search found none beating single coordinate. Exact penalty condition for n21: `p1 −133.4 p2 −210.7 p3 > p_req≈.526` (tab2−R0 /delta ≈132.7, tab3−R0≈124.1 /delta≈208.4). Thus beating target likely requires a linear functional with ≥.526 mass on {±t*} and <~.0035 mass on ±2t* (with p3~0); no such map found on explicit B or iid/asymptotic model.
* For rank≥2/general U: R_A image must still concentrate on {±t*} (any other coset above R0 costs ≥.0559 per mass). Concentrating a linear image of a large high-entropy B on two points is still effectively rank-1 on the dominant mass; no construction found; general bounds below.

## 3. Alternative A factors / n42 / n63 (including w2/v-w4 cross-check)

* Known full coset minima from spectra: n3 .15249/3=.050830>target; n6 .29685/6=.049475>; n9 min baseline .418965/9=.046552>; n12 min .555536/12=.046295>; n15 min .687485/15=.045832>; n18 min .820149/18=.045564>; **only n21 ideal bound .045062022567<target**. n24 exact nested min=baseline1.0992368/24=.045802>target (no low coset).
* **A=n42 (w2 Phase98 exact structured outer spectrum, v-w4 audited):** R42(0)=1.8934998254351374, min R42=1.892904489177364 at (a=0,b=−t*); **ideal rate_min=.045069154504222955<target**; delta≈.00059533626; effective slope `R42(0)−delta*p*` rate at p* = **.04507587262524264 > target by~4.14e−7**. To beat target at current p* requires effective min-coset mass **p_req42=.5552415911466334 > p*=.5260475418008436**. Single-column n42 map cannot; a multi-coset/multi-column map would need increase effective low-coset mass by .0292 while avoiding other cosets (next other-b coset lower bound1.893200284>Rmin but above min; all other cosets add cost). No validated map achieving p42≥.55524 found; flagged as ideal-only promising requiring joint concentrated mapping/boost of pmax or structured redistribution.
* **n63 bound-only:** using minR42+R21min=2.839206963085572 ideal lower bound rate .04506677719<target; effective lower bound at p* .04507339347<target, but actual n63 coset minimum/achievable map unconfirmed—no candidate/validation claimed.
* Other alternatives n30/33/36/39/45/48/54/57/60 lower bounds rates >target (w2), cannot beat target even ideally. No A validated with effective rate below baseline.

## 4. Ideal bounds / what would be needed

* Absolute ideal lower bound over all A=rank/factors considered: n21 min coset `R21min/21=.0450620225670575`; n42 `R42min/42=.045069154504222955`. These ideal bounds are below target but require concentrating essentially all mass on minimum cosets. For n21 target needs effective probability >p_req≈.52604754178977 on {±t*} with negligible bad cosets; single-col at p* achieves .52604754180084 giving exact baseline .0450754588091453279. For n42 needs effective mass ≥.5552415911466334 on min coset; p* .526 insufficient; a multi-coset/multi-column map or B with higher pmax/low-coset concentration is needed.
* Higher-pmax B would help single-col: solve c(p)=R0−delta p <21*target ⇒ p>preq; p_max possible1 gives ideal .04506202257. But recurrence fixed point remains p*=.52604754; to raise p above p* need an operation whose A-block coordinate nonzero mass exceeds p* (generalized H fixed point self-consistency), or alternate B distributions/towers with higher pmax without R penalty. No such map found.
* Validation: no new candidate below baseline; any future candidate must supply exact rank/hitting/D, coset-weighted Decimal formula, self-consistent pmax fixed point; no claims made here. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 5. Files

* `scripts/01_rate_bounds.py` → `outputs/01_rate_bounds.json` (+log): tab21/coset penalties, p_req, exact Decimal baseline rate/p*, ideal bounds, explicit B search n21/n30new, iid generalized-H patterns, exact q/token receipt.
* Pinned env; no git/installs/pycache/outside writes. w2 alt-A/n42/n63 and w5/v-w4 audit values cited read-only; no modifications outside scope.
