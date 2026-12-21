# c7-v-w3 — Independent adversarial audit of Pod T (non-product C7-fitting tensors / tensor spectral points)

Timeline tree `tree-6be26c8968d658d3`, shared task `task-51`.
Role: direct worker `c7-v-w3` of Pod V (lead `c7-pod-v`).
Write scope: only `runs/phase0/pod_v_verify/c7-v-w3/`.

Pinned invocation for everything in `scripts/`:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`
(no pycache, no installs, no git).

## Status (updated 2026-12-21 UTC)

- Pod T was empty at assignment. Current state of `runs/phase0/pod_t_tensor/`:
  `paper_text.txt` (the supplied *Arithmetic tensor geometry* preprint, 5314 lines),
  `COMMON_BRIEF.md` (lead brief), and empty per-agent directories
  `agents/{c7-pod-t,c7-t-w1..w5}/`. **No OBJECT/CALIBRATION/BLOCKER/LEDGER/
  submission or candidate tensor/functional file has appeared yet.**
- A 20-second poller is logging every new Pod T file to `outputs/pod_t_poll.log`.
- Independent audit rubric + standalone checkers are in place and self-tested
  (see Inventory and `outputs/*.out|json`). Calibration receipts in
  `outputs/calibration_w3.{out,json}` (exact intervals + MILP α + SDP θ diagnostics).
- Verdict ledger `submission.json` / `submission.md` will be filled per Pod T
  candidate as files appear; the brief-level review below is not a verdict on a
  delivered candidate.

## 1. What would count as a solution (exact obligation being audited)

For a graph `G` (here `C7`), an order-`k` (`k>=2`) tensor `T in F^{V^k}` is
**G-fitting** iff
1. `T(v,...,v) != 0` for every `v in V(G)`; and
2. `T(v_1,...,v_k) = 0` whenever `{v_1,...,v_k}` is NOT a clique of `G`
   (some pair is distinct and non-adjacent).

For triangle-free `C7`, allowed support at order `k` is exactly the `7`
diagonal positions plus, for each of the `7` edges, the `2^k-2` non-constant
words on that edge: `7 + 7(2^k-2) = 7(2^k-1)` positions (`k=3`: 49; `k=4`: 105).
A **C7-fitting tensor** is any coefficient assignment on this support with all
7 diagonal entries nonzero. "Clique tensor" `T^(k)_{C7}` = the all-ones
assignment; a **non-product** candidate must differ from it in a way not already
killed by the prior-art seals (Section 4).

A **tensor spectral point** `phi` (Strassen; *Arithmetic tensor geometry* s3.1)
is a restriction-monotone semiring homomorphism into `R_{>=0}`:
- (S0) `phi(0)=0`, `phi(T)>0` for `T != 0`;
- (S1) normalization `phi(1)=1` (equivalently `phi(D(d))=d` for all `d`, where
  `D(d)=sum_{i=1}^d e_i^{xk}` is the diagonal/unit tensor; also `phi(any nonzero
  simple tensor)=1`, `1 <= phi(T) <= rank(T)`);
- (S2) restriction monotonicity: `T' <= T` (a linear map at each factor,
  `T'=(A_1(x)...(x)A_k)T`) implies `phi(T') <= phi(T)`;
- (S3) direct-sum additivity: `phi(T (+) S) = phi(T) + phi(S)`;
- (S4) tensor multiplicativity: `phi(T (x) S) = phi(T) phi(S)`.

Logarithmic form `H = a log phi` is additive under direct sums (not
multiplicative); the paper's `H` is logarithmic. Any claim mixing "H(<m>)>=m"
with "H(X(x)Y)<=H(X)H(Y)" is using `H` in the multiplicative/spectral
convention; check the normalization used in the actual evaluation.

**Weaker profile that still suffices for an all-n bound:** (S1 in the form
`phi(D(d)) >= d`, or `=d`), (S2), and submultiplicativity
`phi(T^{x n}) <= phi(T)^n`. This is what slice rank / partition rank /
flattening rank / cut-integral functionals satisfy; they need NOT be additive.
A **log-additive** `H` with `H(D(d))=log d`, restriction-monotone and
subadditive `H(T^{x n}) <= n H(T)` gives the same conclusion via
`Theta(G) <= exp(H(T))`.

**Exact implication (what the checker verifies numerically on small powers).**
Let `T` be G-fitting, `phi` satisfy (S1')+(S2)+(S4 submult), and let
`S subset V(G)^{⊠n}` be independent. The coordinate projection
`Lambda_S^{x k}` sends `T^{x n}` to the diagonal tensor with entries
`(T(s,...,s))^n != 0` (`s in S`); hence
`|S| = phi(D_{|S|}) <= phi(Lambda_S^{x k} T^{x n}) <= phi(T^{x n}) <= phi(T)^n`.
Taking `n -> infinity`, `Theta(G) <= phi(T)`. Therefore a candidate needs:
1. a well-defined G-fitting `T` (verified by `check_fitting`);
2. a functional `phi` whose FOUR laws/weak profile are actually proved (not
   only tested on examples) OR an explicit theorem reducing it to a known
   valid functional;
3. a **rigorous** evaluation `phi(T) < theta(C7) = 3.3176672073940954...`
   (exact rational / interval arithmetic, no unproved optimizer bound, no
   finite-level-only number, no floating-point-only residual);
4. no hidden collapse to ordinary `theta` / known sealed closures / prior art.

## 2. Verdict vocabulary (per candidate)

- **VALID / PROVED FRAGMENT** — definitions and stated laws verified/proved for
  the stated domain; fragment is correct, evaluation may still be above theta.
- **CONDITIONAL** — implication valid assuming named external/unproved lemma;
  gap explicitly identified.
- **REFUTED** — explicit counterexample / law violation / fitting failure /
  all-n contradiction (e.g. `phi(T) < 33^{1/3}` while `T` is fitting and the
  laws hold on the falsifier suite).
- **UNSUPPORTED / OVERCLAIM** — finite-level numeric, unproved law, wrong
  normalization, or evaluation not rigorous.
- **PRIOR-ART DUPLICATE** — collapses to an already sealed family (see below).

## 3. Minimum independent checks per candidate (the falsifier kit)

1. `check_fitting(T, adj, order)` — allowed support vs actual support,
   diagonal entries nonzero, structural collapse flags (scaled clique tensor /
   diagonal-only / symmetric / support pattern).
2. `run_law_audit(phi)` — normalization on `D(1),D(2),D(3)` and simple tensors,
   monotonicity on random integer restriction maps (incl. singular/rectangular),
   additivity on direct sums (incl. rectangular-generator pair that detects
   max-of-flattening-rank non-additivity), multiplicativity on tensor products,
   homogeneity `phi(2T)=2phi(T)`, submultiplicative square.
   *A finite suite can REFUTE, never PROVE; a pass means "not yet falsified".*
3. **All-n implication numerical witness:** materialize `T^{x n}` for
   `n=1,2` (`n=3` if sparse), verify:
   - `T^{x n}|_{I x I x I}` is diagonal with nonzero entries for explicit
     maximum independent sets `I` of `C7` and `C7^2` (and `C7^3`), and
   - `phi(T^{x n}) >= alpha(C7^n)` (certified `3, 10, 33`) and
     `phi(T^{x n}) = phi(T)^n` (or `<=`).
   A valid spectral point on any fitting tensor MUST obey
   `phi(T) >= 33^{1/3} = 3.2075343...`; if a candidate returns below this,
   at least one hypothesis is false and the report names it.
   Imported records (not re-certified here) raise the red-flag floor to
   `367^{1/5} = 3.2578659...` and the certified corridor lower
   `3.2588407547461085`.
4. **Rigorous evaluation comparison:** bracket `phi(T)` with exact rationals
   (or exact algebraic number / proven interval enclosure) and compare against
   the exact rational bracket of `theta(C7)` (root of
   `x^3+7x^2-49x+49` in `(3,4)`; derivative `3x^2+14x-49 > 0` there, unique).
5. **Prior-art collapse check** (Section 4), and explicit statement of which
   axiom each claim actually uses.

## 4. Calibration constants (independently certified here)

| Fact | Value | How certified here |
|---|---|---|
| `alpha(C5)=2`, `alpha(C5^2)=5`, `alpha(C5^3)=10`, `alpha(C5^4)=25` | exact | HiGHS MILP + exact zero-conflict witness (`outputs/calibration_w3.*`) |
| `Theta(C5)=vartheta(C5)=sqrt(5)=2.2360679...` | exact | root of `x^2-5` in (2,3), rational bracket |
| `alpha(C7)=3`; `alpha(C7^2)=10`; `alpha(C7^3)=33` | exact | HiGHS MILP + witness |
| `vartheta(C7)=7cos(pi/7)/(1+cos(pi/7))` | `3.3176672073940954...` | root of `x^3+7x^2-49x+49` in (3,4), unique, exact rational bracket |
| `alpha(G27)=6` | exact | explicit `SRG(27,10,1,5)` 27-line model + MILP + witness |
| `Theta(G27) <= 7 < 9 = vartheta(G27)` | `rank_Q(I-A_G27)=7` | exact Fraction Gaussian elimination (`I-A` has nonzero diagonal, zero on non-edges) |
| `Theta(C7)` certified corridor | `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` | imported prior-audited record; used only as necessary condition |

Note on the brief's "G27 theta=6": in this repo's calibration suite
`alpha(G27)=6`, `vartheta(G27)=9`, `Theta(G27) in [6,7]` (Haemers rank 7);
there is no `theta=6` value for G27.

## 5. Prior-art map relevant to Pod T (diagnostic, read from repo)

- `Thm S30-3C.1` (Stage 30, repaired): on the all-ones closed-neighbourhood
  clique tensor `T_G^{(k)}` (`k>=3`) there is an explicit monomial border
  degeneration `<4> <=_deg T_{C7}^{(k)}`, so **every** monotone
  `⊠`-multiplicative spectral point evaluates `>= 4` on `T_{C7}^{(k)}`
  (`>= 3` on `T_{C5}^{(k)}`, `>= 8` on `T_{H27}`). Hence any result on the
  standard clique tensor with value `< 4` is REFUTED, and `T_clique` cannot be
  the non-product winning tensor.
- `gen1 Thm 9` + `Thm 34-T2.3` (Stage 34): for every graph-universal
  `⊠`-sound fitting support family with connected common intersection
  `calT = cap S`, every slice-rank, Strassen support `rho^theta`, and CVZ
  quantum functional `F_theta` pullback is `>= H_f^{overline F}(G)` (`= 3.5`
  on C7). All C7-fitting tensors (support only on closed cliques) are
  `T`-fitting for `T` = complete graph on `[k]`, so this seal applies to
  **every** C7-fitting tensor `T`, not only the clique tensor.
- `Thm CS41-All-s-PR`, `CS41-Cross-All-s` (Stage 41, conditional on S34
  T2.1/T2.2(1)): every `⊠`-sound partition-rank invariant and every OpenAI
  `R1` crossing sum at every order/characteristic is `>= 3.5` on C7.
- **Unsealed openings named in the record:** strictly sub-partition-rank
  border invariant `tilde Q < tilde pr`; genuinely non-crossing / new spectral
  points in `Delta(Tensors_k)` outside the sealed list; the *Arithmetic tensor
  geometry* geometric functionals (no evaluation on a non-product C7-fitting
  tensor exists yet).
- `Fact A` of Pod T's brief (integer-valued monotone-multiplicative normalized
  invariants are `>= 4 > theta` on every C7-fitting tensor) is **correct**;
  short proof: the exact implication of Section 1 gives `H(T) >= Theta(C7) >
  3.2588`, and integrality rounds up to 4. So any candidate valued in integers
  is dead on arrival. This also implies every **flattening-rank / cut-integral
  average** candidate is `>= 4`: nontrivial cut ranks are integers `>= 4`
  (provided the functional is a positive average over them normalized on
  `D(d)`).

## 6. Brief-level review of `COMMON_BRIEF.md` (not a candidate verdict)

- Section 2 implication is **sound** modulo notation:
  with `H` multiplicative/normalized, `|S| <= H(Lambda_S^{xk} T^{xn}) <=
  H(T^{xn}) <= H(T)^n`; if `H` is the paper's logarithmic additive `H`, the
  correct chain is `log|S| <= H(T^{xn}) <= nH(T)`, i.e. `Theta <= exp(H(T))`.
  The brief occasionally writes `H(<m>)>=m` and `H(X(x)Y)<=H(X)H(Y)` (so `H`
  there is the spectral value `phi`), while the paper uses `H = a log phi`.
  Flag to check in every delivered formula: is the reported number `phi(T)`
  or `log phi(T)`? The window `(3.2588, 3.3177)` is in `phi` units.
- Fact B's cut-integral paragraph: the Gaussian integral of logarithmic cut
  ranks is **pointwise** `>= log 4` on every C7-fitting tensor at a 3-point
  placement because every nontrivial cut rank is an integer `>= 4` and the
  trivial-cut intervals contribute `log 1 = 0`; the prefactor times expected
  Gaussian range is exactly the mean width normalization, so the normalized
  value is `>= 4`. Subtlety: formula (A.1) is **proved in the paper only for
  abelian code tensors**; for general fitting tensors the integral is a
  *definition* of a monotone multiplicative (not additive) functional whose
  normalization on `D(d)` must be checked, not an instance of Thm A.1. The
  pointwise `>=4` conclusion is still valid; quote it with this caveat.
- Fact D's quantum-functional `>=3.5` inference is valid conditional on the
  external Mergen statement ("lim_k min over k-power clique-fitting tensors of
  F_theta^{1/k} = 3.5") and also follows (for the sealed list) from
  `gen1 Thm 9` + `T34-T2.3` as noted above. Mergen is external/unverified and
  must be marked CONDITIONAL, not proved here.
- Section 3 Fact A's phrase "every monotone multiplicative H" should read
  "every monotone **submultiplicative** H"; multiplicativity on tensor powers
  is stronger than needed and the capacity implication only uses
  submultiplicativity (and `H(0)=0`, nonnegativity).

## 7. Inventory

Scripts (all standalone, zero shared code with Pod T; import only stdlib +
numpy/scipy/cvxpy):
- `scripts/auditlib_w3.py` — exact rational brackets (`sqrt5`, `theta_C7`),
  graph library (C5, C7, G27 SRG), strong products, exact `alpha` MILP,
  exact rank over Q, Lovasz-theta SDP diagnostic, fitting predicates,
  sparse tensor ops (grouped-leg product, direct sum, restrictions,
  flattenings), law test helpers.
- `scripts/calibrate.py` — outputs `outputs/calibration_w3.{out,json}`.
- `scripts/lawcheck.py` — spectral-point law suite + negative controls
  (`outputs/lawcheck_selftest.*`).
- `scripts/fitting_implication.py` — fitting-tensor audit + explicit
  `T^{xn}|_S` diagonal checks + `phi` power checks
  (`outputs/fitting_selftest.*`).
- `scripts/addendum_audit.py` — ADDENDUM/P3 soundness/support/certificate checks.
- `scripts/verify_extra_claims.py` — denseness of degeneration certificates, universal no-go, witness-overclaim counterexample.
- `scripts/verify_matching_enum.py` (inline in outputs/verify_matching_enum.out) — independent 8470-matching enumeration + min hitting set 36.
- `scripts/build_submission.py` — generates `submission.json`.

Outputs: `outputs/calibration_w3.*`, `outputs/lawcheck_selftest.*`,
`outputs/fitting_selftest.*`, `outputs/pod_t_poll.log`.

Deliverables: this `README.md`, `submission.json`, `submission.md`.

## 8. Live claim ledger

| candidate id | pod | files | claim (short) | verdict |
|---|---|---|---|---|
| (none yet) | T | — | Pod T has not delivered any candidate/tensor/functional file as of the timestamp above | — |

Brief-level items tracked for audit in deliverables:
- `T-BRIEF-A` integer-valued invariants >=4 on C7-fitting T: **VALID** (logic above).
- `T-BRIEF-B` cut-integral / Gaussian functional >=4 on C7-fitting T: **VALID with caveat** (monotone multiplicative not additive; formula (A.1) only proven for abelian codes).
- `T-BRIEF-D` CVZ `F_theta >= 3.5` on fitting tensors: **CONDITIONAL on external Mergen**; also implied for sealed functionals by `gen1 Thm 9` + `T34-T2.3`.


## 9. FINAL AUDIT OUTCOME (Pod T root docs received 12:54-12:57 EST)

Pod T delivered `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`
(plus ADDENDUM and worker outputs). **No valid `H(T)<theta` and no corridor
movement.** Full per-candidate verdicts are in [`submission.json`](submission.json)
(13 entries) and [`submission.md`](submission.md).

Accepted fragments: sound pattern-fitting capacity implication (scope is
broader than literal DIAGNOSIS "zero outside cliques"; root ratification
needed); Facts A/B; Stage-34 seals; **P3 monomial-degeneration seal at `>=4`
for every P3-fitting tensor with `>=21` nonzero off-diagonal triples**
(8470 matchings / 7952 hyperedges / min hitting set 36 independently
reproduced); no universal true-diagonal `<4>` monomial degeneration; S30
certificate fails on P3 at (4,5,3) exponent -1; sparse escape locus
`<=20` nonzero off-diagonal with lead's explicit 27-nnz support ranks (7,7,7);
T_cover pinned to 4; T_clique F2 `D4<=T` certificate verified.
Errata recorded for OBJECT/CALIBRATION/worker docs (s>=4 clique support
parenthetical false; S30 "every clique-fitting T" overclaim; P3 maximality
only among AND-closed classes — 3 maximal 77-support sound families exist;
`w_i>0` only non-collinear; w4 `p3_universal_witness.py` docstring overclaim;
w4 `p3_hitting_set.json` stale; alpha(C7^2) cover bound 14 is not exact 10).
