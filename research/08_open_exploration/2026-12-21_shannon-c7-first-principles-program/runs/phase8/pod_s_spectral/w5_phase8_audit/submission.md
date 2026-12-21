# w5_phase8_audit — Phase 8 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-89** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only
`runs/phase8/pod_s_spectral/w5_phase8_audit/`; prior dirs read-only.

## Deliverables
`README.md`, `submission.md`; scripts `face_cert.py`, `phase8_audit.py` (+ copied
helpers); outputs `face_cert.json`, `verify_phase8_audit.json` + logs.

## Certified results
- **B^n Fourier constraints (B={0,±1,±2}):**
  n=2: 24 real cos/sin rows, rank24=5²−1, linear kernel dim25=7²−5²+1,
  probability affine face dim24=7²−5².
  n=3: 124 rows, rank124=5³−1, linear kernel dim219=7³−5³+1, affine face
  dim218=7³−5³. All match; equivalence `P_n=ker R_n∩Δ` via zero Fourier
  modes {3,4} plus frequency0.
- **Analytic bounds:** for p∈P_n, W^⊗n p=θ^{-n}1 and W diagonal=1 gives
  `p_x≤θ^{-n}`; hence `H(p)≥−ln max p≥nlnθ` (n=2 floor2.3985238; n=3 3.5977857).
- **Structured exact face points** `p=1/7^n(1+ε cos(2π·3x0/7))`: n=2 H=
  3.82719/3.59819/3.59034 for ε=.5/.99/1; n=3 H=5.77310/5.54410/5.53625; all
  satisfy p≤θ^{-n}, H>nlnθ and H>target(2/3)nln7.
- **Random LP vertices P2:** 150 random objective extreme points sampled; min
  H=2.90696321564, all ≥2lnθ, **0 below target 2.5945468654** (min margin
  +0.3124); sample only, not exhaustive/global proof.
- **Calibrations:** full uniform H=nln7; hyperplane n=3 H=ln49=2ln7=
  (2/3)·3ln7 equality; direct-sum n=6 H=4ln7=(2/3)·6ln7 equality; hyperplane
  ratio .09341109194701235.
- **Lead n2 candidate** (`lead/outputs/n2_extreme_best.npy`): shape49,sum1,min0;
  maxp=0.0844298641≤θ^{-2}=0.0908519723; **H=2.9013456641 > target 2.5945468654**
  (margin +0.30680); Fourier B² residual 2.9e-15, `max|W²p−θ^{-2}1|=5.1e-16`;
  numerically in P2; slightly below our random-sample min but still above target;
  not a counterexample.
- **Workers:** at audit time only lead n2 npy files existed; w4 only a probe
  script; no w2/w3 extreme points/counterexample to certify. Discrepancies list
  empty. `H≥(2/3)nln7` remains open for general nonuniform face; no finite-only
  C7 claim.
