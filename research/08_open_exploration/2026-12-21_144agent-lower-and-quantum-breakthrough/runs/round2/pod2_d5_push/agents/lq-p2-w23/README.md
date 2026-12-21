# lq-p2-w23 — Round 2: d=5 theory / Fourier-multiplier LP diagnostics

Agent `lq-p2-w23`, Pod 2 reallocated to the d=5 push (`pod2_d5_push`, tree
`tree-cf3b9aaf4be9b9c1`, shared task `task-30`). All writes are inside this
directory only. No agents spawned, no git, no protected/round1 writes.

**Hard stop status:** the lead's Round-2 hard stop arrived while the Delsarte
LP had just completed. Assignment parts (b) LP-guided construction and (c)
targeted local search were therefore **not executed**. **No zero-conflict
M>=368 witness was found or produced** (no `discrete_z7` candidate exists in
this directory; no sha256 candidate, shared verifier not invoked on a
candidate).

## Files

| file | description |
|---|---|
| `d5_delsarte_lp.py` | exact-orbit-arithmetic Delsarte/Fourier-multiplier LP for `alpha(C_7^{boxtimes d})`, solves with scipy HiGHS; includes exact `Q(s)` (`s=2cos(2pi/7)`) orbit-transform construction and `Decimal` sign routine |
| `delsarte_lp_d1.json` | sanity output d=1: optimum 3.317667207394095 = vartheta(C7) |
| `delsarte_lp_d5.json` | full d=5 output (56 orbit types, T matrix, dual F values, Fourier values) |
| `submission.json` | final manifest |

No `__pycache__`, `.pyc`, binaries or large temp files were created (verified
with `find`).

## Method / commands

```
cd .../runs/round2/pod2_d5_push/agents/lq-p2-w23
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_delsarte_lp.py 1
... d5_delsarte_lp.py 5
```

### LP derivation (Delsarte / Fourier multipliers)

Graph `C_7^{boxtimes d} = Cay(Z_7^d, B)`, `B={0,+-1}^d\{0}`. For an independent
set `I`, all nonzero pairwise differences lie in `D\{0}` where
`D = Z_7^d \ (B union {0})`.

* Primal: inner distribution `a_x = (1/|I|)#{(p,q) in I^2: p-q=x}`,
  `a_0=1`, `a_x>=0`, `a_x=0` outside `D union {0}`, Fourier transform
  `\hat a(chi) = |sum_{p in I} chi(p)|^2/|I| >= 0`; maximise `sum_x a_x = |I|`.
* Dual: minimise `1 + f(0)` over real even `f` on `Z_7^d` with
  `\hat f(chi) >= 0 for all chi` and `f(x) <= -1 for x in D\{0}`.
  Averaging over the signed coordinate-permutation group `(C2)^d wr S_d`
  (automorphisms preserving `B`) reduces `f` to 56 orbit-type variables
  (counts of absolute coordinates in `{0,1,2,3}`), 50 inequality constraints
  (all types except zero and the 5 pure-abs-1 types of `B`), and 56 Fourier
  nonnegativity constraints.

Exact Fourier orbit transform: entries are sums of `cos(2pi m/7)` over orbits,
living in `Q(s)`, `s=2cos(2pi/7)`, `s^3+s^2-2s-1=0`; the script builds the
integer triples in the basis `{1,s,s^2}` exactly (`U` in the JSON) and
evaluates them at 80-digit Decimal `s`. LP solve itself is float HiGHS
(numerical).

## Captured results

**d=1 sanity** (`delsarte_lp_d1.json`): optimum `3.317667207394095`, floor 3;
recovers `vartheta(C_7)=7cos(pi/7)/(1+cos(pi/7))` to 1e-15.

**d=5** (`delsarte_lp_d5.json`):
* HiGHS status: optimal (success true), 56 types, 50 allowed-difference types.
* **Delsarte LP optimum = `401.94265850107047`** (`1+f0`, `f0=400.94265850107047`).
* `vartheta(C_7)^5 = 401.9426585010709`; difference `-4.5e-13` (float noise).
  So the full 56-orbit Delsarte/Fourier-multiplier LP **attains exactly the
  Lovasz theta product value** and gives **no improvement** over the known
  bound: **`alpha(C_7^{boxtimes 5}) <= floor(vartheta(C_7)^5) = 401`.**
* min Fourier value `-4.55e-12` (numerically zero); 20 of 56 dual orbit-type
  Fourier values are strictly positive in the returned optimum (sparse
  active support; full `F_values`/`Fourier_values` in JSON).
* **Certified upper bound remains 401** (rigorous from Lovasz theta
  multiplicativity `alpha(G^{boxtimes d}) <= vartheta(G)^d`, classical); the
  LP value itself is numerical (no exact rational certificate was completed
  before the hard stop; the optimum is the algebraic number
  `vartheta^5`, not rational).

**Other propagated bounds for d=5 (all weaker than 401; diagnostics only):**
* fractional clique cover / volume: `(7/2)^5 = 525.21875`;
* Hoffman ratio bound on `Cay(Z_7^5,B)`: degree `|B|=242`, character
  eigenvalues `lambda_chi = prod_i (1+2cos(2pi chi_i/7)) - 1`; minimum
  `lambda_min = 81*(1+2cos(6pi/7))-1 = -65.95695...` (character
  `(0,0,0,0,3)`), giving `N*(-lambda_min)/(deg-lambda_min) ~ 3599.7`;
* slice bounds: 7 coordinate slices are `C_7^{boxtimes 4}` with
  `alpha <= floor(vartheta^4) = 121` -> `M <= 847`; fixing 2 coordinates
  gives `49*alpha(C_7^3) = 49*33 = 1617`; none competes with 401.

**Conclusion for d=5:** the best rigorous upper bound on `alpha(C_7^5)` from
these methods is **401**; the Delsarte Fourier LP cannot beat the Lovasz theta
floor. Since the current verified record is M=367 and the certified-baseline
threshold is **M=368**, the window remains `[367, 401]`; 368 is not excluded
by these spectral/LP bounds. No LP extreme-point-guided construction or local
search was run (hard stop). Any future M>=368 candidate must be stored as
`WITNESS_FORMAT` `discrete_z7` d=5 and pass `tools/pod2_exact.py` plus
`checks/verify_lower_and_quantum.py --witness`.

## Closed-bucket / constraint check

This is upper-bound diagnostics via classical Lovasz theta / Delsarte LP on the
discrete Cayley graph plus lower-bound search support. No closed Bucket 1-37
engine is revived; nothing is claimed as a new upper-bound theory or as a
certified numeric improvement; LP values are labelled numerical.
