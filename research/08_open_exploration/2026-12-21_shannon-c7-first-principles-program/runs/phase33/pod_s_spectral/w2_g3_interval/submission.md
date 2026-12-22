# Phase 33 submission — rational interval certificate for 3-moment G3 (n9 baseline)

**Worker:** c7-s-w2 (task-168, tree-6be26c8968d658d3).

## Certificate method
Fraction interval arithmetic (all endpoints rational, outward-rounded 1e-18 grid);
sqrt via integer isqrt; exp degree12 Taylor + explicit remainder; log atanh degree8
(ln3 degree14) + explicit tail.  u1 isolated by exact sign change/monotonicity of
p(u)=u^3-2u^2-u+1 on [554958132087/1e12,554958132088/1e12].  Exact symbolic prefix
polynomials from D9=39 baseline vectors give interval mu,var,kappa3,EC.  Branch
checks p in(0,1),0<a<b<ln3 passed (nondeg levels1,2,3,5); deterministic levels0,4,6,7,8
G3=0.  Sharpness: cubic Hermite q<=e^-y by e^{-xi}/24(y-a)^2(y-b)^2>=0; two-point
measure attains.

## Certified intervals (rational in outputs)
R_J ∈ [-10411285105312423/500000000000000000, -650705299493459/31250000000000000]
 = [-.020822570210624846,-.02082256958379069].
sumG3 ∈ [13542444418985231/500000000000000000,
 27085285701556239/1000000000000000000]
 = [.027084888837970462,.027085285701556237] (contains w3 .027085087271928432).
sum_actual_gaps ∈ [.027113328609244265,.02711332901311886].
sumG3 - sumactual ∈ [-2.8440175e-5,-2.8030126e-5] <0: G3<actual rigorously, loss~2.82e-5.

## Certified lower bound / c0 comparison
**R_J + sumG3 >= r_lo = 391394914209101/62500000000000000
= 0.006262318627345616 >0** (explicit rational; upper .006262716117765551).
**c3_lo = r_lo/9 = 391394914209101/562500000000000000
= 0.0006958131808161795**; c3_hi=.0006958573464183945.
c0=R2/9=.0006989731963447839; **c3_lo<c0** (shortfall3.160e-6): full baseline R2
is NOT certified; certificate rigorously proves R2>=R_J+sumG3>=r_lo≈.0062623>0
and SigmaG3>=-R_J margin r_lo.

## Caveats
Coarse outward-rounded rational intervals width ~1e-6 in sums (still 4000x below
margin); no float-only claim.  Phase32 raw LP sum not used.  No finite-only
Theta(C7) claim; no all-n proof.
## Files
- `scripts/01_interval_G3.py`
- `outputs/01_interval_certificate.json`, `run.log`, `02_certificate_summary.json`
