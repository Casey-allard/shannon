# Pod S / W3 Phase 33 — support-conditioned barG interval certificate (partial: float validation only; no rational certificate completed)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-168, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase33/pod_s_spectral/w3_barG_interval/` only |
| status | **PARTIAL** — independent float64 support-class/atom enumeration and barG validation complete; rational interval certificate code implemented but did not finish within wrap; **no rigorous rational lower bound/c_bar output produced** |

## 0. What is complete (float64 validation, not a certificate)

Independent enumeration of baseline K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
* |K⊥|=7^6=117649; D9∩K⊥ differences **D=39**; weight counts by a: {0:1,2:1,3:2,4:7,5:10,6:10,7:5,8:2,9:1} (sum39; Z≈2.4159773526).
* Support-class/atom enumeration over all prefixes reproduces Phase32 w3 **sum barG=.027110716433222493**, sum g=.027113328866835512, R_J+sum barG=**.006288146333490507>0**, c_float=(RJ+sumbarG)/9=**.000698682925943390** (float64).
* Per-level barG = [2.78e−16,.002319436705825,.017281463891032,.000723915954922,2.22e−16,.006785899881443,2.2e−16,2.2e−16,2.2e−16] vs g=[...,.000726528388536,...]; **barG≤g numerically all levels** (equality to ~1e−15 except level4 residual2.6124e−6).
* Support classes: active levels have masses:
  level2 s2 mass .207041106 (μ=.336584481,v=0), s3 .792958894 (μ=.165618901,v=0);
  level3 s1 .100206040 (μ=0), s2 .171277985 (μ=.633691526,v=0), s3 .728515975 (μ=.551226805,v=0);
  level4 s2 .463994162 (μ=.241175972,**v=8.5720219e−5**,G=3.7072999e−5), s3 .536005838 (μ=.165674832,v=0);
  level6 s1 .100206040, s2 .145620540 (μ=.446347600,v=0), s3 .754173420 (μ=.329571577,v=0);
  levels1,5,7,8,9 deterministic class3/1 with v=0,G=barG=0. Only level4 s2 carries internal variance, hence residual2.6124e−6.

## 1. Rational-interval certificate: implemented, NOT completed

`scripts/interval_lib.py` implements rational (Fraction) interval arithmetic with conservative certified enclosures:
* `ilog`: range reduction x=2^k y with y∈[1,2); atanh series ln y=2Σ z^{2n+1}/(2n+1), remainder ≤2 z^{2N+1}/((2N+1)(1−z²)).
* `iexp`: range reduction t=x/2^m≤1/2; Taylor through N plus remainder ≤ t^{N+1}/((N+1)!)(1/(1−t)); squared m times; negative via reciprocal.
* `IV` add/sub/mul/div/pow; all endpoints Fraction.

`scripts/01_barG_certificate.py` implements:
* u1 bracket from f(u)=u³−2u²−u+1=0 (monotone decreasing on[0,1]);
* exact polynomial weight counts for D=39, prefix groups, support classes s∈{1,2,3}; W_p,C_p,Y_p intervals via log of C; class masses/mu/v; G formula; barG=μ+lnΣ_s a_s exp(G_s−μ_s); target/RJ intervals; rational rbar/cbar output.
* Identical prefix atoms are cached/aggregated (reduces 185 prefixes to unique atoms) and precision was moderated (u bracket width1e−5; log N7; exp N8), but the process still ran >30s CPU without reaching output before wrap and was stopped. **No `outputs/01_barG_certificate.json` was produced.**

Therefore in this deliverable **there is no certified rational r_bar, no certified c_bar, no interval widths for barG/RJ, and no rigorous validation of barG≤g**. The float validation above is not a certificate. The interval script is left in scope as a work item; likely bottlenecks are Fraction gcd on repeated nested exp/log with huge denominators from rational powers of u1 (degree up to18). Faster options: MPFI/directed Decimal, exact rational-polynomial coefficient assembly before evaluation, or fallback to the G3 interval certificate (w2).

## 2. Fallback status

* Phase32 G3 float: sumG3=.027085087272; RJ+sumG3=.006262517172>0; c3=.000695835241. **Not independently interval-certified here.**
* Lead may use w2's G3 interval fallback if completed; this worker has no certified rational bound to report.

## 3. Files

* `scripts/02_support_float.py` → `outputs/02_support_float.json` — independent float support classes/atoms, barG/g sums, classes, barG≤g flags.
* `scripts/interval_lib.py`, `scripts/01_barG_certificate.py` — incomplete rational interval certificate implementation (no JSON output).

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Complete:** independent float64 enumeration/validation of barG values/support classes; supports Phase32 w3 numbers and float positivity RJ+barG=.006288146333>0. **Not complete:** rigorous Fraction interval enclosure; no rational lower bound r_bar>0, no certified c_bar, no verified interval widths or barG≤g certificate. Must report Phase33 as partial/uncertified; use G3 interval fallback if needed. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
