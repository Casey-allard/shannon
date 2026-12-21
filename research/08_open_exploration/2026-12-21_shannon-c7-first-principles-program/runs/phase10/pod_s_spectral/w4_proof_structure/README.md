# Phase 10 / W4 — proof-structure sprint: u1 face entropy gap / collision

**Worker:** `c7-pod-s/c7-s-w4` (task-97, tree-6be26c8968d658d3)
**Write scope:** `runs/phase10/pod_s_spectral/w4_proof_structure/` only.

## 0. Bottom line

**No proof and no counterexample** for the u1-face collision bound
`||p||²≤7^{-2n/3}` (strong) or the weaker entropy gap
`H(p)≥(17/16)n lnθ` (at u1 `L_n=n lnθ`). Honest proof-structure obstructions and
targets recorded below. No finite-only `Θ(C7)` claim.

## 1. Targets and known endpoints

At u1 (`θ=7/(1+2u1)=3.3176672074`, `L_n=n lnθ`):

- weak entropy gap: `H/n ≥(17/16)lnθ=1.2742157556`;
- strong entropy floor: `H/n ≥(2/3)ln7=1.2972734327`;
- sufficient strong collision bound: `||p||²≤7^{-2n/3}`;
- sufficient weak collision bound: `||p||²≤θ^{-17n/16}` (since `H≥H2=−ln||p||²`).

Known tight points:

| point | n | H | L | H−(17/16)L | ‖p‖² | target `7^{-2n/3}` | weak `θ^{-17n/16}` |
|---|---:|---:|---:|---:|---:|---:|---:|
| p1 | 1 | 1.5276378 | 1.1992619 | +.253422 | .2308510 | .2732759 | .27965 |
| p2 | 2 | 2.8465343 | 2.3985238 | +.298103 | .0631732 | .0746797 | .07820 |
| p_H | 3 | 3.8918203 | 3.5977857 | +.069173 | .0204082 | .0204082 | .02190 |

All known points pass both weak and strong floors; p_H saturates the strong
collision floor `1/49=7^{-2}` and has the smallest known entropy-gap margin.

## 2. Why simple max-atom/support arguments cannot give the +6.25% gap

- `p_x≤θ^{-n}` gives only `H≥n lnθ=1.199n`; the target is `1.2742n`.
- For any `a=θ^{-n}`, a distribution with `1/a=θ^n` atoms at mass `a` and an
  infinitesimal remainder has `H→n lnθ`. Thus **max-atom alone cannot prove the
  gap, even with arbitrarily large support**; one needs constraints on the
  two-level/tail mass distribution (second moment/collision or equation
  `W^{⊗n}p=θ^{-n}1`).
- Entropy is concave ⇒ its minimum on `P_n` is at a vertex. Vertex criterion:
  support size `≤5^n`, box-character columns independent, unique positive
  solution. Known minimal supports: p1 n1=5, p2 n2=21, p_H n3=49; nonlinear
  vertices exist (n=2 p2 nonuniform), so the Alon–Füredi linear-code proof
  (`dim K≤n/3`) does not exhaust `P_n`.
- `W^{⊗n}p=θ^{-n}1` gives `p^TWp=θ^{-n}` and
  `||p||²=θ^{-n}−offdiag_energy`; bounding offdiag energy is equivalent and no
  spectral/Cauchy bound was found (W kills the zero modes carrying z).
- Phase-9 known relaxations n=2 all stop near the max-atom/θ^{-n} value:
  level-1 moment SDP `.0908520328`, PD-autocorrelation LP `.0908519723`,
  pair-mass majorization `.0907952843`, all `>7^{-4/3}=.0746797084`
  (prior Phase-9 w3 outputs, cited read-only). Thus they do not prove the
  target; a proof needs genuinely stronger copositive/higher-degree or
  nonlinear entropy structure.

## 3. SOS/copositive status

- Naive degree-2 PSD-multiplier SOS
  `C0−||p||²=p^T(−I+A^THA)p+const`, `−I+A^THA⪰0`, is **impossible**:
  `ker(A)` has dim `7^n−5^n=2,24,218` and on nonzero `v∈ker A` the quadratic
  form is `−||v||²<0`.
- Equivalent formulation: `p=u+z`, `z∈V` zero-mode subspace dim `7^n−5^n`,
  `z_x≥−7^{-n}`, maximize `||z||²` (copositive QP).
- Phase-9 lead reports degree-2 S+N relaxation n=2 infeasible at target
  `.07468` with SCS; the relaxed optima sit at `θ^{-n}=.09085197...`. No
  explicit higher-degree copositive/SOS certificate was found here.
- n=1 collision bound is proved analytically:
  `||p||²≤(1+2u1²)/7=.2308510081<7^{-2/3}`.

## 4. Open structure / next proof target

The missing lemma remains either:

1. strong: `||p||₂²≤7^{-2n/3}` (⇒ `H≥H2≥(2/3)nln7`; equality p_H n=3);
2. weak: `||p||₂²≤θ^{-17n/16}` ⇒ `H≥(17/16)nlnθ` (all known points pass).

Need a copositive/higher-degree SOS certificate, a nonlinear support/entropy
inequality, or a structural theorem on extreme points of `P_n`. Counterexample
search n≤3 found none.

## 5. Files

- [scripts/01_proof_structure.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase10/pod_s_spectral/w4_proof_structure/scripts/01_proof_structure.py>)
- [outputs/01_proof_structure.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase10/pod_s_spectral/w4_proof_structure/outputs/01_proof_structure.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase10/pod_s_spectral/w4_proof_structure/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
