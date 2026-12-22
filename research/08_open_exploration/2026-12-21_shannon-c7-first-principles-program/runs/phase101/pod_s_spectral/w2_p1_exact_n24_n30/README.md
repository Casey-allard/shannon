# Phase 101 / Pod S / c7-s-w2 — P1max and full-gain bound for B=n24new,n30new

**Write scope:** this directory only (`runs/phase101/pod_s_spectral/w2_p1_exact_n24_n30/`).
Exact weights p=u^wt/Z (Z recomputed), sparse-support exhaustive P1 search, dense
SA; full cost bound with R21(c t*) scalar table; recurrence-only; no Θ overclaim.

## Z verification / earlier console diagnostic
**Correct full Z:** n24new **10.509473441956604**, n30new **18.92239902041133**
(recomputed from u^wt sums; p normalized sums1). Earlier console print
`Z 421596.../14420859...` came from a wrong diagnostic expression (used p[0]),
**not used in any P1/full-gain calculation**; p weights themselves used
u^wt/fullsum and are correct. P1 values match Phase100:
n24new **.49845663482408264** (Phase100 .82408276 float), n30new
**.5101904411334428** (Phase100 .1334426).

## Result: no P1>p*, no full-gain beat; sparse-support exact coverage + dense SA
p*=.5260475418008436; γ=.04507545880914533; R21 scalar table along c·t*:
R0=.9468978101681138,Rmin(c=±1)=.946302473908208,
R(c=±2)=1.025850158?, R(c=±3)=1.070974...; δ=.000595336259905821.

- **n24new (D22755,L24):**
  - **Exhaustive all support≤1,≤2, and ALL C(24,3)=2024 support-3 functionals**
    (coefficients nonzero; masks over7^k): max P1 = **.49845663482408264**,
    attained at support-2 v (cols2,13 coefficients) same as Phase100.
  - Full distribution π=[.43825682,.24922832,.03164327,0,0,.03164327,.24922832];
    c=±2 penalty mass .0632865 makes **full cost .951597682026 > R0**; effective
    gain/delta = **−7.8945** (strongly negative). Dense SA (3000 iters) found
    no higher P1.
- **n30new (D355543,L30):**
  - **Exhaustive all support≤1 and ALL C(30,2)*36 support-2 functionals**:
    max P1=**.5101904411334428** at coordinate v=e22 (pmax); **600 random
    support-3 triples** found no higher; dense SA (300 iters) no higher.
  - Distribution π=[.48980956,.25509522,0,0,0,0,.25509522] (only 0,±1);
    full cost=.946594075299, effective gain/delta=**.5101904411332793 < p***
    (fails by .0158571).
- **No counterexample/P1>p* found; no full-cost beat γ.** Not an exact proof
  over all dense functionals for n24new/n30new (sparse classes exhaustive;
  dense SA only). n24new only support≤3 exact plus SA; n30new support≤2 exact
  plus sampled support3/SA. Consistent with Phase100 P1 search and Phase100
  hyperplane no-go for rank≥2. No candidate record/validation/propagation.

## Full-gain bound
For rank1 U=t_A⊗v, cost=Σ_c π_c R21(c t*). Necessary to beat γ: effective
gain/delta>p*, i.e. (R0−Σπ_c R21(c t*))/δ>p*, equivalently
π_±1 − Σ_{c=±2,±3} ((R21(c t*)−R0)/δ)π_c > p*. For n24new best P1 has ±2 mass
.0633 causing heavy penalty (effective negative); n30new best is pure
coordinate with eff .51019<p*. Thus even the highest P1 found does not yield a
valid gain bound beat.

## Coverage/caveats
Exact sparse support enumerations; dense P1max remains open (SA/search only);
R21 scalar values from Phase94 spectrum double O1e−12; numeric; no exact
rational certificate; no global-min/all-n proof; recurrence-only; no finite-only
Theta(C7).

## Files
- `scripts/01_p1_exact.py`
- `outputs/01_p1_exact.json`, `run.log`; README/submission.
