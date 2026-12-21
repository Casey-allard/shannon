# w5_phase8_audit — Phase 8 independent audit of the u1 face entropy floor

**Worker:** `c7-s-w5` · **task-89** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase8/pod_s_spectral/w5_phase8_audit/`. Prior dirs and
other pods read-only. No git/installs/pycache/protected writes.

## Files
| Path | Purpose |
| :--- | :--- |
| `scripts/face_cert.py` | Fourier B^n zero-constraint rank/dimension n=2,3, kernel-vs-face dims, structured exact face family, random LP vertices of P2, calibrations. |
| `scripts/phase8_audit.py` | Audit of face cert, lead n=2 candidate (entropy/Fourier/W²p residual), worker-output scan; writes `outputs/verify_phase8_audit.json`. |
| `scripts/{number_field.py,graphs.py,verify_candidate.py,verify_phase4.py,verify_phase5.py}` | Read-only helpers copied. |
| `outputs/face_cert.json`, `outputs/verify_phase8_audit.json` + logs | Results/audit. |

## Reproduction
```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w5_phase8_audit
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/face_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase8_audit.py
```

## Certified results (`face_cert.json`)
- **B={0,±1,±2} (size5), B^n\{0}; n=2:** real cos/sin constraint rows **24**,
  rank **24** (=5²−1); linear kernel dim **25** (=7²−5²+1); probability
  affine face dim **24** (=7²−5²). **n=3:** rows **124**, rank **124**
  (=5³−1); linear kernel dim **219** (=7³−5³+1); affine face dim **218**
  (=7³−5³). All rank/dimension checks match.
- **Equivalence with R_n:** W_u1 Fourier eigenvalues are w0=7/θ top,
  w1,w2 nonzero, and **w3=w4=0**; R_n=W^⊗n−θ^{-n}J^⊗n has zero eigenvalue
  exactly on frequency 0 and on frequencies with some coordinate in {3,4};
  kernel frequency set = {0}∪Z, complement B^n\{0}. Thus
  `P_n=ker R_n∩Δ = {p≥0,sum1: p̂(f)=0 ∀f∈B^n\{0}}`.
- **Pointwise/entropy bounds:** for p∈P_n, `W^⊗n p=θ^{-n}1` and W has diagonal
  entries 1, so `p_x≤(W^⊗n p)_x=θ^{-n}`; hence
  `H(p)≥−ln max p≥n ln θ`. (n=2 floor 2.3985238, n=3 floor 3.5977857.)
- **Structured exact face family:** `p=1/7^n (1+ε cos(2π·3x0/7))` (Fourier
  support only top + zero modes 3/4) is an exact face point; samples:
  n=2 ε=0.5/0.99/1: H=3.82719/3.59819/3.59034; n=3: H=5.77310/5.54410/5.53625;
  all satisfy max p≤θ^{-n} and H>nlnθ and H>target (2/3)nln7.
- **Random LP extreme points of P_2 (150 random linear objectives):** sample
  **min H=2.90696321564**, all ≥2lnθ=2.39852, **0 of 150 below target
  (2/3)2ln7=2.59455** (min above target by 0.3124). This is a sample, not an
  exhaustive/global proof.
- **Calibrations:** full uniform H=nln7; hyperplane n=3 H=ln49=2ln7=
  (2/3)·3ln7 **equality**; direct-sum n=6 plain/block density H=4ln7=
  (2/3)·6ln7 equality; hyperplane ratio `0.09341109194701235` (Phase 7 exact).

## Lead / worker audit (`verify_phase8_audit.json` PASS)
- **lead `n2_extreme_best.npy` (n=2 candidate):** shape49, sum1,min0,
  maxp=0.0844298641≤θ^{-2}=0.0908519723; **H=2.90134566411291 > target
  2.5945468654** (margin +0.30680); Fourier residual over B²\{0}
  `2.9e-15`; `max|W²p−θ^{-2}1|=5.1e-16`; p is numerically in P2. It is slightly
  below our random-sample min 2.90696 but still above target; not a counterexample.
- **Worker outputs at audit time:** only lead npy files (and w4 probe script, no
  output); no w2/w3 extreme points/counterexample JSON existed to certify. No
  contradictions found.
- **Discrepancies:** none in checked objects. Note: entropy lower target
  `(2/3)nln7` remains **unproved for general/nonuniform face**; samples/lead
  candidate only; no finite-only C7 claim. `H≥nlnθ` is proved analytically for
  all P_n via p_x≤θ^{-n}.
