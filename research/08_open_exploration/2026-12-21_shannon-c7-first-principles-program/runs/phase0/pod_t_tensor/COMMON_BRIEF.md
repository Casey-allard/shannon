# Pod T common brief — non-product C7-fitting tensors and geometric tensor spectral points

Campaign root: `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
Pod dir (ALL writes go here): `runs/phase0/pod_t_tensor/`
Lead: `c7-pod-t`. Direct workers: `c7-t-w1`..`c7-t-w5`. No further agents.

## 0. The problem in one sentence

Construct a **non-product C7-fitting tensor `T`** and a **genuine restriction-monotone,
multiplicative tensor functional `H`** (a tensor spectral point, geometric or otherwise)
with

    H(T) < theta(C7) = 3.3176672073940954

(implying `Theta(C7) <= H(T) < theta(C7)`), OR prove a precise obstruction / missing lemma.
`theta(C7) = 7 cos(pi/7)/(1+cos(pi/7))`, certified corridor now
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.

The user explicitly wants a serious attempt to **develop the tools of "Arithmetic tensor
geometry" (OpenAI, Dec 9 2026, 104pp)** toward this problem. Full extracted text is at
`pod_t_tensor/paper_text.txt` (do not re-extract; do not copy the PDF). Key sections:
§3.1–3.2 (spectral points, restriction semiring, H(D_I(q))=Delta(I) log q, movement bound
(3.1), joint convexity), Theorem 1.1/§2 (Gaussian cut formula), Appendix A (Theorem A.1
Gaussian cut formula for abelian code tensors), Appendix B (scored exterior powers).
Do NOT dismiss the paper by keyword absence; it defines genuinely new ordinary spectral
functionals (`H = Delta(S) log phi_S`). Develop/adapt them.

## 1. Exact definition of "C7-fitting tensor"

Field `F` (use `C`, `Q`, or `F_p`; scalar extension does not change spectral values).
`V = Z/7`, `C7` = cycle with edges `v ~ v±1`. A `d`-tensor
`T in F^{V^d}` is **C7-fitting** iff
- `T(v,...,v) != 0` for all `v in V` (nonzero diagonal), and
- `T(v_1,...,v_d) = 0` whenever `{v_1,...,v_d}` is NOT a clique of `C7`, i.e. whenever
  some pair `v_i, v_j` has `v_i != v_j` and `v_i` not adjacent to `v_j`.

Since `C7` is triangle-free, every clique has size 1 or 2. For order `d`, the allowed
support is: the 7 diagonal tuples `(v,...,v)` plus, for each of the 7 edges `{v,v+1}`, all
`2^d - 2` non-constant words in `{v,v+1}`. Support sizes / parameter dimensions:
`d=2`: 21 positions (fits matrix support; `7 + 7*2`); `d=3`: 49 positions (7 + 42);
`d=4`: 105; `d=5`: 217; in general `7(2^{d-1}-1)+... = 7 + 7(2^d-2) = 7(2^d-1)`.
("Non-product": not merely a tensor product of lower-order tensors and not a previously
screened closed clique/clique-cover family; any genuinely new coefficient pattern on this
support, or genuinely higher order, counts. Record precisely in what sense it is
non-product.)

## 2. Why a fitting tensor + H gives a capacity upper bound (the exact implication)

If `H` satisfies
- (M1) restriction-monotone: `X <= Y` (a tensor restriction: separate linear map at each
  factor) implies `H(X) <= H(Y)`;
- (M2) multiplicative / submultiplicative: `H(X ⊗ Y) <= H(X) H(Y)`;
- (M3) normalized: `H(<m>) >= m` for the `d`-way unit/diagonal tensor
  `<m> = sum_{s=1}^m e_s^{⊗ d}` (every true spectral point has `H(<m>) = m`),

then for an independent set `S ⊆ V(C7^{⊠ n})`, the linear map
`Lambda_S: (F^V)^{⊗n} -> F^S`, `e_{s_1}⊗...⊗e_{s_n} |-> e_s` if `(s_1,...,s_n)=s in S`,
else `0`, applied at each of the `d` tensor factors gives
`Lambda_S^{⊗ d}(T^{⊗ n}) = sum_{s in S} T(s,...,s)^n e_s^{⊗ d}`,
a scaled unit tensor `<|S|>` (nonzero diagonal). Hence
`|S| <= H(T^{⊗ n}) <= H(T)^n`, so `Theta(C7) <= H(T)`.

A **spectral point** in the paper's sense is a restriction-monotone *semiring homomorphism*
`phi` into `R_{>=0}` (additive on direct sums, multiplicative on tensor products, `phi(1)=1`,
`phi(0)=0`). `H = a log phi` is its logarithmic form. For capacity we only use (M1)–(M3);
a multiplicative monotone `H` that fails additivity on sums still yields a valid capacity
upper bound — state explicitly which axioms hold (this is what the paper calls the cut
integral failing the "sum rule"; it is still monotone+multiplicative).

## 3. Sharp structural facts already derived by the lead (verify, use, extend)

**Fact A (integer-valued functionals are useless).** Every monotone multiplicative `H` with
`H(<m>) >= m` satisfies `H(T) >= Theta(C7) > 3.25884` on every C7-fitting `T`. Hence any
*integer-valued* tensor invariant (flattening rank across any cut, tensor rank, slice rank,
partition rank, ...) takes value `>= 4` on every C7-fitting `T`, so cannot be `< theta`.

**Fact B (flattening/cut-rank floor = 4).** For every nontrivial cut `S | S^c` of the `d`
factors, the `S`-flattening rank `R_S(T)` is restriction-monotone, multiplicative, and
`R_S(<m>) = m`. For any C7-fitting `T`, `R_S(<m>) = m` with `m = alpha(C7) = 3` is a
restriction of `T` (any independent triple of vertices), and `R_S(T) >= Theta(C7) > 3`, so
`R_S(T) >= 4` as an integer. Consequently **every convex combination / geometric mean of
cut-flattening ranks** (in particular the Gaussian cut integral
`(sqrt(2pi)/2) E_g ∫ log r_T(S_t) dt` of paper Thm A.1, and any placement-dependent
geometric mean of the paper's cut ranks) is `>= 4 > theta` on every C7-fitting `T`.
So the "obvious" geometric functional built from the paper's cut formula cannot beat theta;
a winning `H` must be a genuinely non-flattening continuous-valued spectral point.

**Fact C (window).** A winning value must lie in `(3.2588407547, 3.3176672074)` — a window
of width ~0.0588 above the certified lower ladder. `H(T)` for a true spectral point is
real (`>= subrank`); non-integer values are required.

**Fact D (known barriers; diagnose, do not blindly rerun).**
- CVZ upper quantum functionals `F_theta` (Christandl–Vrana–Zuiddam): on the two classical
  fitting tensors for C7 the prior pod found `F_theta(T_clique) in [4.8712,7]` and
  `F_theta(T_cover) in [3.3960,4]`; the true values are constrained by `F_theta >= 3.5` if
  the external Mergen "collapse" theorem is right (see next bullet).
- Mergen (author-site preprint, Dec 6/19 2026, external/unverified): for every field, order
  `d>=2`, every CVZ upper quantum functional `F_theta`,
  `lim_k min_{T clique-d-fits C7^{⊠k}} F_theta(T)^{1/k} = H^inf_F(C7) = 7/2 = 3.5`.
  If true, then for every fitting `T` for C7, `F_theta(T) >= 3.5 > theta` (because
  `F_theta(T^{⊗k}) = F_theta(T)^k` and `T^{⊗k}` fits `C7^{⊠k}`). So CVZ quantum functionals
  on fitting tensors cannot beat theta — any claim otherwise must find a flaw in this
  inference or a tensor not covered by "clique-d-fits".
- Prior Pod 4 reports: `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/POD_REPORT.md`
  (tasks w06 quantum functionals, w07 C7^2, w17 polynomial/slice, w18 flattenings, w19
  Strassen support, w20 group tensors no-go); Round 2 assessment of the arithmetic paper at
  `runs/round2/pod4_vq_certification/agents/qd-pod4/preprint_assessment/ARITHMETIC_TENSOR_GEOMETRY_ASSESSMENT.md`.
  Prior work is diagnostic, not a ban.

**Fact E (what a new object must achieve).** Either
(i) a genuinely new restriction-monotone multiplicative `H` (not a function of the cut
flattening ranks, not a known CVZ/support/rank family floor) that is computable/exact and
takes a value in the window on some C7-fitting `T`; or
(ii) a genuinely non-product fitting tensor (new coefficient pattern or higher order `d>=4`)
for which such an `H` can be bounded rigorously below theta; or
(iii) an exact obstruction theorem showing a whole natural class of `H`'s is `>= theta` on
every fitting tensor, with the missing lemma named precisely.

## 4. Rules (non-negotiable)

- Write ONLY under `runs/phase0/pod_t_tensor/agents/<your-name>/`. Do not write to pod-root
  deliverable files (lead owns `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, `POD_REPORT.md/json`). Do not touch anywhere else in the repo.
- No git, no installs, no network, no protected/old paths, no pycache, no binaries/ELF.
- Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`.
  Available: numpy 2.5.4, scipy 1.18.1, cvxpy 1.9.4 (+CLARABEL/SCS), pypdf. No sympy/mpmath.
  Write `sys.dont_write_bytecode = True` at top of scripts and avoid floats where exact
  rational arithmetic is feasible (`fractions.Fraction`, modular Gaussian elimination).
- Every claimed value needs a **certified exact/rational computation or rigorous interval**;
  no finite-level-only claims, no solver residual quoted as proof. State field/placement/
  normalization. Calibrate on C5 (must reflect sqrt5=2.2360679, never get stuck below it),
  G27 (Haemers rank 7 < theta=9 positive control), K2/edgeless sanity, and small C7.
- Deliver in your dir: `README.md` (what you did, definitions, exact results, honest
  status), `submission.json` (status: proved/computer-assisted-exact/numerical/refuted/
  conjecture; claims with evidence paths), `scripts/` (runnable), `outputs/` (captured
  results/logs). Message the lead (`c7-pod-t`) with key results when you have them; a
  concise final answer is required.

## 5. Assignment summary (each worker: read your dedicated prompt too)

- **w1 `c7-t-w1` — Arithmetic-tensor-geometry transfer.** Formalize the paper's spectral
  points / geometric functionals / Gaussian cut formula / movement & copying inequalities,
  prove exactly what they give on C7-fitting tensors, and try to construct a genuinely new
  computable `H` from that machinery that can beat theta. Also check whether the paper's
  "compatible systems" / supremum `P` or scored exterior powers (Appendix B) yield an
  evaluable upper bound in the window.
- **w2 `c7-t-w2` — Classification of fitting tensors and exact rank invariants.** Exact
  theory/enumeration of C7-fitting 3-tensors (42 free off-diagonal parameters after diagonal
  scaling) and order-4 (98 parameters): canonical forms under `D7`/scaling/mode changes,
  exact tensor rank / flattening ranks / slice / partition ranks over F_p and Q, minimum
  rank structures, whether any non-product pattern has unexpectedly small invariants.
- **w3 `c7-t-w3` — New continuous-valued spectral points.** Survey, implement exactly, and
  invent restriction-monotone multiplicative functionals (CVZ quantum functionals `F_theta`
  from definition via moment polytope / flattening entropy bounds, Strassen support `zeta`,
  analytic rank / bias, entropic/support functionals, SDP/theta-body-inspired tensor
  functionals, geometric cut integral and non-flattening variants); evaluate on fitting
  tensors; find any pair (H,T) with H(T) in the window, with rigorous bounds.
- **w4 `c7-t-w4` — Constructive families of non-product fitting tensors.** Build and test
  structured families (exterior powers / scored constructions, group-algebra cancellations,
  clique-cover + twist, cancellative rank-1 sums, order 4–6 tensors, arithmetic/valuation
  motivated coefficients) and evaluate candidate H on them; aim directly at H<T<theta.
- **w5 `c7-t-w5` — Obstruction theory and adversarial audit.** Independently prove/verify
  Facts A/B, quantify the barrier of known families (Mergen/W2-12/support/quantum/rank),
  derive exact lower bounds for broad classes, and audit every positive claim by an
  independent exact computation. Maintain `OBSTRUCTION.md` and a claim ledger.
