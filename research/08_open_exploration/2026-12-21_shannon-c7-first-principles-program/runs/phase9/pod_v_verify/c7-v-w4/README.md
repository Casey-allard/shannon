# c7-v-w4 — Phase-9 audit: Pod S u1-face collision/entropy floors, Fourier support, SOS/polynomial methods

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-95`
Window 2026-12-21 16:00–16:07 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 11 candidates (`S9-01..S9-10`, `ALL9-01`) |
| [submission.md](submission.md) | full phase-9 audit report |
| `scripts/audit_n1_collision.py` | independent n=1 analytic collision bound/extremal p1 check |
| `scripts/audit_face_dims.py` | independent Fourier rank/dim check n=2,3 |
| `scripts/audit_weak_trmi.py`, `audit_hitting_codes.py`, `audit_face_counterexample.py` etc | copied phase6–8 receipts |
| `outputs/` | captured stdout of checks |

## FINAL ANSWER
**No complete proof for n≥2 exists in audited Pod S/phase9 material; no certified counterexample to the u1-face collision/entropy floor found.** Corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`; no unconditional Theta bound.

**New exact:**
- **n=1 collision bound PROVED:** Fourier only modes 0,±3 ⇒ `p_x=(1/7)(1+2ρcos(2π3x/7−φ))`; positivity forces `ρ≤u1`; hence `||p||²≤(1+2u1²)/7=0.2308510081 < 7^{-2/3}=0.2732758833` (strict margin .0424248751), attained by p1 (`H=1.527638>1.297273`). Independently verified (`outputs/audit_n1_collision.out`).
- **Naive degree-2 PSD-multiplier/SOS impossible:** `M=-I+AᵀHA` not PSD since `ker(A)` dim `7^n−5^n=2,24,218`, `vᵀMv=−||v||²<0`; copositivity/higher-degree/nonlinear needed (`outputs/audit_face_dims.out`).

**Open/negative:**
- General `P_n` n≥2: `||p||²≤7^{-2n/3}`, `H≥(2/3)nln7`, H2 floor **OPEN**, no certified counterexample. n3 hyperplane equality `1/49`, `H=ln49`, vertex; n2 sampled max collision .063173<.0746797, minH2.8465>2.5945; n3 random max collision .01415-.01562<1/49; n4 structured pass target7^{-8/3}=.00557706; cosets/products pass.
- n2 moment SDP .0908520 / autocorr LP .09085197 / pair .0907953 all >target .0746797; Qhull incomplete; sparse random supports no feasible (finite).
- Collision bound stronger than needed: n3 collision H2=ln49=3.89182 vs sufficient `H≥17/16·3lnθ=3.822647`; point in gap would refute collision conjecture but still pass TRMI(1/16) route; none found.
- s>u1 not attempted; H3 unchanged: universal C open no upper, rigorous lower C≥1.444393409 (Paley13), C≥1.304518791 (Q cert); H3 F2(Q)<θ dead.
- Pod S root `PHASE9_RESULTS` present; w5 audit PASS discrepancies []; honest/open labels; minor non-material root numeric/wording notes. Pod E root corroborates no proof/no counterexample. See `submission.md`.
