# Independent audit — optimal-face Booleanity campaign

**Audit task:** task-20 (`result-auditor`), tree `tree-9397f39c91e7da39`.
**Date:** 2026-12-20.
**Scope:** `README.md`; `notes/booleanity_fw.md`, `notes/booleanity_epsilon.md`,
`notes/booleanity_sdp.md`, `notes/fourier_clique.md`, `notes/lead_rlt2_lp.md`;
all five scripts and JSON results.
**Only file written by this task:** this note. Scripts were rerun on temporary
copies of the campaign, not on the workspace files.

## 0. Overall verdict

**PASS on the scientific verdict and decisive claims, with documentation
corrections before commit.** The campaign's main positive result is real and
independently verified: the symmetry-reduced RLT-2+Shor/PSD LP at `d=2`
certifies `Phi_2(theta) <= U = 157 - 38s - 70s^2 = 0.76770581262025... < 1`
with an exact `Q(s)` dual certificate and a rational enclosure below 1. The
`C5^2` calibration gives exactly 1 and allows its explicit 5-code. The
Fourier/box analytic result is a correct per-`d` **non-uniform** bound, not a
constant-gap all-`d` theorem. All d=4 and epsilon-slice numbers are correctly
labeled local feasible lower bounds; in particular the d4 value `.3277972`
is below the old `.357178` reference **without** proving a global decrease,
while d2 `.4327566325` and d3 `.3742609275` exceed the supplied baselines.

**Final honest verdict:** finite-`d=2` strict upper `Phi_2(theta)<1` is
computer-assisted/certified; no `d`-uniform constant-gap bound, no
`Theta(C7)` improvement, and no claim about exact `Phi_2` is established.
Supplied `.357178`/`.429810` are not maxima, only prior local lower bounds.

Required corrections are listed in §5; the most substantive are a sign typo
in the `booleanity_sdp.md` parenthetical explaining the clique lower bound,
and an evidence-pointer error in `booleanity_epsilon.md` claiming a d=1
normalization calibration is in the saved JSON when that code path was not run.
None affects the exact certificate or the final verdict.

## 1. PASS/FAIL matrix

| # | Claim / obligation | Verdict | Evidence |
|---|---|---|---|
| 1 | Exact symmetry-reduced RLT2+Shor/PSD LP formulation and normalization | **PASS** | independently rebuilt 10-orbit LP; all constraints valid operator consequences; own HiGHS solve agrees |
| 2 | Exact dual certificate in `Q(s)`, `U=157-38s-70s^2` | **PASS** | own exact `Fraction`/cubic-field arithmetic: stationarity all 10 coords exact; all nonzero inequality duals strictly positive; exact dual objective tuple `(157,-38,-70)` |
| 3 | Rational enclosure proves `U<1` | **PASS** | independent interval `[0.767621572, 0.76783414913]`; `U-1` upper `-0.23216585087<0` |
| 4 | Aut-averaging soundly gives invariant LP upper bound | **PASS** | group order 392; M-Fourier, RLT Fourier/normalization, box and clique RLT all valid; averaging preserves objective and PSD/linear constraints |
| 5 | `C5^2` calibration allows 1; explicit Boolean code feasible | **PASS** | LP optimum 1.0; code `{(t,2t mod5)}` independent, size 5, Fourier-clean, Phi=1 |
| 6 | Lead independent RLT2 LP agrees | **PASS** | `lead_rlt2_lp.py` rerun: C7² `0.7677058126202668`, dual stationarity `3.11e-14`; exact certificate float agrees to `2e-14` |
| 7 | m/d=2 upper is only finite-d and not Theta/asymptotic | **PASS** | notes/README explicitly limit scope; no corridor claim |
| 8 | d1/d2/d3 baselines: d2 and d3 exceed supplied `.429810`/`.357178` | **PASS** | independently validated `_cert_x`: d1 `.4917601403006565`, d2 `.43275663247737`, d3 `.37426092745127` |
| 9 | d4 best local `.3277972` is below old `.357178` and is a lower bound only | **PASS** | independent rebuild of raw/cert x4: Phi `.32779720001474`/`.327797200011478`, residuals ~1e-13; note explicitly says lower bound does not prove global decrease |
| 10 | No local max mistaken for upper | **PASS** | all FW/epsilon/fourier values called local/feasible lower bounds; no upper from local search |
| 11 | Epsilon-slice normalization: raw RHS needs factor `sigma^2=rho^{2d}` | **PASS** | derived and checked against JSON `RHS_raw_mass_scaled` vs `RHS_task_probability_normalized`; at theta RHS=0; literal 3.3177 infeasible |
| 12 | Epsilon local values d2/d3 and no trend to 1 | **PASS as local lower bounds** | full rerun matches saved JSON substantively; d2 theta `.4327566325`; d3 theta `.3685684222`; slices match table |
| 13 | Fourier concavity bound and irrationality argument | **PASS** | `Phi_d<=1-r_d(1-r_d)/theta^d<1`; extreme-point proof valid; theta^d irrational for all d via positive conjugate |
| 14 | No constant-gap d-uniform bound from this route | **PASS** | gap upper `1/(4theta^d)->0`; 100-digit examples; no uniform `c<1` claimed |
| 15 | Naive Fourier-moment LP no-go and no-clique benchmark | **PASS** | ratios `1.000,1.402879,2.241625`; H benchmark `Phi=.745250679` violates clique (sum1.4905); max-entry reaches1 at d3 |
| 16 | Scripts rerun under CPU env / reproducible | **PASS** | sdp, lead, fourier, epsilon rerun; FW reduced path exit0; saved substantive values identical |
| 17 | Documentation/witness file pointers | **PASS with corrections** | see §5: clique lower-bound parenthetical typo, d1 calibration not in JSON, README wording, links |

## 2. Exact RLT2+PSD certificate — independent verification

Definitions checked: `theta=7cos(pi/7)/(1+cos(pi/7))`, `c=theta^2/49=
0.224630932633023...`, `s=2cos(2pi/7)` root of `s^3+s^2-2s-1=0`, so
`s^3=1+2s-s^2` and `s^4=-1-s+3s^2`.

**Soundness of the averaged constraints.** For `x in P_2(theta)` let
`X=xx^T` and average `(x,X)` over `Aut(C7^2)` (order 392). Convex averaging
preserves PSD/linear constraints and the linear objective `tr X`. Translation
averaging gives `x=c 1`; D4+translation averaging gives the ten orbit values
`a_(0,0),...,a_(3,3)` with `X_uv=a_orb(v-u)`. Every advertised LP row is a
valid consequence:

- `M=[[1,c1^T],[c1,X]]>=0`; in Fourier basis this is `lambda_k>=0` for all k
  and the 2x2 zero-frequency block condition `lambda_0>=49c^2`.
- Fourier RLT multiplying `sum_v x_v chi(v)=0` by `x_u` gives `X l_chi=0`,
  i.e. `lambda_k=0` on the 24 `B_0\{0}` frequencies (5 D4 orbits).
- Normalization RLT `X 1=theta^2 x` gives `lambda_0=49c^2`; hence the moment
  PSD condition is exact.
- Box RLT from `x_i>=0`,`1-x_i>=0` gives `0<=X_ij<=c`; ten orbit bounds.
- Clique RLT: `g_Q=1-sum_{u in Q}x_u>=0`. Multiplying by `x_w` gives
  `y_{w,Q}<=c`; multiplying by `1-x_w` gives
  `y_{w,Q}>=x_w+sum_Q x_u-1=5c-1` (not `1-5c`; see §5). Ten distinct clique
  rows.
- Objective `tr X/theta^2=49a_0/theta^2=a_0/c`.

LP dimensions and counts independently reproduced: 10 variables, 6 equality
rows (5 Fourier-orbit zeros + normalization), 49 inequality rows (9 nonzero
Fourier orbits + 20 box + 20 clique), 10 distinct clique rows. Own independent
HiGHS solve gives `0.7677058126202885` (script `.7677058126202672`, diff
`~2e-14`). The lead's independent implementation gives `.7677058126202668`.

**Exact dual verification.** I independently rebuilt the cubic-field arithmetic
(`+`,`*`, inverse, rational interval with `s in [1246979/1000000,1246980/1000000]`,
where `f(lo)<0<f(hi)`, `f'(lo)>0`), reconstructed the exact cosine table from
Chebyshev recurrence, built the 10-orbit Fourier matrix and all ten orbit rows,
and checked the reported support duals from `results/booleanity_sdp.json`.

- **Stationarity:** `A_eq^T z_eq + A_ub^T z_ub = (1/c,0,...,0)` is **exact**
  in `Q(s)` for all 10 coordinates (zero residual; own exact arithmetic, not
  only the script's assertion).
- **Dual signs:** the four nonzero inequality multipliers are strictly positive
  on the independent rational interval:
  `lambda>=0(0,2)` in `[0.08262287,0.08263057]`,
  `lambda>=0(0,3)` in `[0.20202240,0.20202768]`,
  `a>=0(0,1)` in `[4.31167277,4.31172169]`,
  `clique<=c(0,3)` in `[14.28007056,14.28012048]`. All other inequality
  duals are zero. Equality multipliers may have either sign.
- **Exact objective:** with the reported exact triples (e.g.
  `eq(0,1)=(-2/7,-8/7,8/7)`, `clique<=c(0,3)=(8,20,-12)`), the dual objective
  sums to `(157,-38,-70)`, i.e. `U=157-38s-70s^2`, exact.
- **Rational enclosure:** independent interval gives
  `U in [191905393/250000000, 76783414913/100000000000]
  = [0.767621572, 0.76783414913]`, and
  `U-1 in [-58094607/250000000, -23216585087/100000000000]`
  with upper endpoint `-0.23216585087<0`. This proves `U<1` by rational
  arithmetic. Equality `U=...` matches the script's JSON to roundoff.
- **Primal calibration:** LP primal `a` vector gives `lambda_0=2.47249373888351`
  against target `2.4724937388835095`, `lambda_min=-1.2e-15`, box bounds and
  residual checks pass.

**`C5^2` calibration.** With `B0(C5)={0,±1}²`, the analogous LP gives
`phi_upper=1.0`; the explicit code `C={(0,0),(1,2),(2,4),(3,1),(4,3)}` is
pairwise non-confusable, has sum 5=`theta_5^2`, all clique sums<=1, and
vanishing forbidden Fourier coefficients. This is a valid no-overkill
calibration. `C7,d=1` analog gives `.6038754716096764` matching the lead LP;
`C5,d=1` gives `.61803398875` (not contradictory to the local `.497058`
quantity, which is below this upper bound).

**Scope:** the certificate proves an upper bound on the symmetry-reduced
RLT2+Shor/PSD relaxation (degree-2 moment SDP with RLT rows), which is a valid
upper bound on `P_2(theta)`. It is not a degree-4 Lasserre SDP and does not
prove `Theta(C7)<vartheta(C7)`. The lead note and README state this correctly;
the booleanity_sdp title's "degree-4 moment" wording should be aligned with
"RLT2+Shor/PSD quadratic-moment LP" (see §5).

## 3. Local lower-bound checks and baseline corrections

Independent evaluation of saved FW vectors (raw and certified), using
`np.fft.fftn` for the `B0\{0}` Fourier zeros, all `2^d`-clique translates,
`0<=x<=1`, and `Phi=sum x^2/theta^d`:

| d | witness | sum residual | forbidden FFT max | clique max | Phi | supplied baseline |
|---:|---|---:|---:|---:|---:|---:|
|1|`d1_random_gauss_002` cert|0|1.3e-16|1|0.4917601403006565|0.491760|
|2|`d2_random_gauss_010` cert|3.6e-15|5.9e-15|0.999999999999898|0.43275663247737|0.429810|
|3|`d3_random_gauss_001` cert|7.1e-15|3.4e-14|0.999999999999852|0.37426092745127|0.357178|
|4|`tensor_u1_pow4_cont` raw|5.97e-13|1.75e-11|1.0000000000000004|0.327797200014740|0.357178 (reference)|
|4|`tensor_u1_pow4_cont` certified|4.26e-14|1.40e-13|0.999999999999806|0.327797200011478|0.357178 (reference)|

These match the JSON's stored residuals/Phi. Consequences confirmed:

- **d2 `.4327566325 > .429810`** by `2.9466e-3`; **d3 `.3742609275 > .357178`**
  by `1.7083e-2`. Hence both supplied values are only prior local lower bounds,
  not maxima.
- **d4 `.3277972 < .357178`** by `.0293808`; all 27 recorded d4 endpoints are
  below `.357178` (JSON `n_records_above_reference=0`). But the note correctly
  states this is a shallow, unconverged pilot **lower bound** and does not prove
  `Phi_4<.357178` globally. The d4 chain is not converged at its cap
  (`converged=False`; history still increasing). No upper-bound claim uses d4.
- The d1 value `.4917601403006564` is consistent with the exact theta-face
  enumeration in the epsilon note; the Fourier-probe d1 value
  `.491760140387742` differs by `8.7e-11` (floating vertex enumeration), below
  any claimed accuracy and immaterial to all verdicts; quote the common
  `.4917601403` value.
- The `b=1,2` cosine seeds are constant on the affine hull because their
  Fourier support lies inside `B0`; the d4 JSON high-mode fractions
  `1.2e-16,6.4e-16,1.75e-16,1.9e-15` support this. Dual-hyperplane scaled
  indicators are all clique-infeasible (min scaled clique max `1.059640`);
  `C7^4` 108-code seed is a valid independent set (sum108<θ⁴), used only as an
  LP objective. These are correctly labeled.
- The `booleanity_fw.py` stopping rule is a heuristic local FW ascent, not a
  global-max optimality certificate; with convex objective, stopping when the
  linear oracle gives no increase is not by itself a proof of global maximality.
  The notes never call these upper bounds. They should avoid calling the
  endpoints "local maxima" (README wording; see §5) unless a local optimality
  claim is intended; "best feasible local lower bound/endpoint" is safer.

**Epsilon slice verification.** Derivation checked:
`Q(x)=7^{-d}[lambda_0 sigma^2 + sum_{chi in B0\{0}} fhat_d(chi)|hat x(chi)|^2]`
with `lambda_0=(7/theta)^d`, `sigma=rho^d`. `Q(x)<=sigma` rearranges to

```
sum fhat_d(chi)|hat x(chi)|^2 <= lambda_0 sigma(theta^d-sigma)
= (7/theta)^d rho^d (theta^d-rho^d)       (raw x).
```

Dividing by `sigma^2=rho^{2d}` gives the probability-normalized RHS
`(7/theta)^d(theta^d/rho^d-1)`. Thus the prompt's literal probability RHS
must be multiplied by `rho^{2d}` when used with unnormalized counts `x`.
Saved JSON checks support this: for d=2,rho=3.28, `sigma^2=10.7584^2=
115.743`, `RHS_raw=11.902329...`, `RHS_task_probability_normalized=
0.102833965...`, ratio `115.743`; every reported point satisfies the
mass-scaled form. At `rho=theta`, `RHS=0`; theta-face points have
`max|hat x|` on forbidden modes `1.79e-13` (d2) and `9.25e-11` (d3).
`rho=3.3177` literal is infeasible: `Q(x)>=sigma^2/theta^d>sigma`. This
correction is mathematically right and correctly implemented in the script.

**Epsilon full rerun.** The d=2,3 epsilon script was rerun on a temporary copy
with the mandated CPU environment; it exited 0 in **98.54 s** (workspace
reported 171.2 s under earlier load) and all substantive values match the
saved JSON exactly (differences only in `elapsed_seconds`,
`generated_at_utc`, and per-run wall times). Reported d2 theta-face
`.432756632478`, d3 `.368568422157`; all rho-slice values match the note
table. Every accepted `best_stats` passes sum, nonnegativity, clique, and
`Q<=sigma` checks to the stated tolerances. These are local lower bounds only;
no slice upper bound certified and d4 not completed. The note's stronger
supplied lead d3 value `.3747991262` and the FW d3 `.3742609275` are correctly
above the independent epsilon run's `.368568422157`; it does not treat any as
an optimum.

## 4. Fourier–clique analytic report

- **Concavity/extreme-point bound.** `F(x)=sum x_a(1-x_a)` is concave on
  `[0,1]^N`; on the slice `sum x=s`, its minimum occurs at an extreme point
  with `floor(s)` ones, one `r={s}`, rest zeros, where `F=r(1-r)`. Hence
  `Phi=||x||^2/s<=1-r(1-r)/s`. Valid for every finite d.
- **Irrationality.** `theta` is a conjugate of the irreducible cubic
  `t^3+7t^2-49t+49`; the positive conjugate `theta_2=7cos(3pi/7)/(1+cos(3pi/7))
  ~1.273...` is strictly between 0 and theta. If `theta^d` were rational,
  applying the embedding would give `theta_2^d=theta^d`, impossible because
  `0<theta_2/theta<1`. Hence `r_d in (0,1)` and `B_d<1` for every d. Correct.
- **No constant gap.** `r(1-r)<=1/4`, so `1-B_d<=1/(4theta^d)->0`; the
  100-digit examples (`d=21` gap `1.31e-14`, etc.) support this. Therefore
  this bound does not prove a uniform `c<1`; the note says exactly that.
- **Fourier identities** (`g=1-K*x`, `hat g(chi)=-hat K(chi)hat x(chi)`,
  Parseval formulas for A,C,D) were derived consistently and the rerun
  reproduces residuals `<4e-13` d2 and `<3.2e-12` d3. The pointwise identity
  `x(1-x)>=xg` follows from `g<=1-x`, `x>=0`.
- **No-gos.** Quadratic Fourier-moment LP ratios `1.000,1.402879,2.241625`
  for d=1,2,3 mean it cannot prove `Phi<1` for d>=2; correct as a relaxation
  no-go. No-clique H benchmark has Phi `.745250679` but violates clique
  (`2theta^3/49=1.4905>1`); C5² code attains Phi=1. Max-entry LP gives1 at d3
  and establishes that no uniform sup-norm bound `x_a<=c<1` across d>=3 can
  hold. (The script tests d=1,2,3; the wording should say no uniform bound over
  d>=3, not that every d>=4 point attains1 separately.)
- **Minor reproducibility note:** exploratory d3 values `.3777` (Fourier note)
  and `.3807423` (FW note) are explicitly not in the saved JSON. Keep them
  labeled exploratory/unreproduced and out of headline claims.

## 5. Required corrections before commit

1. **`notes/booleanity_sdp.md` clique-lower-bound parenthetical (around line
   136) is wrong.** It says `(1-x_u)(1-sum_Q x_v)>=0` gives
   `y>=1-c-4c=1-5c`. The expansion is
   `y>=x_u+sum_Q x_v-1=c+4c-1=5c-1`. The script
   (`bub=1-(L+1)c` with row `-y`) and lead note/README correctly use
   `5c-1`; only the prose parenthetical must be fixed. Using `1-5c` would be
   a weaker, automatically satisfied constraint and would not define the
   certified LP.
2. **`notes/booleanity_epsilon.md` §"Definitions..." lines 93–96 claims the
   d=1 calibration is in the JSON.** The saved `results/booleanity_epsilon.json`
   contains no `calibration_d1_independent_set`: the script only computes it
   inside `if prob.d == 1`, while the reported run used `--d 2 3`
   (`normalization_checks_by_dimension` has keys 2 and 3 only; grep finds no
   calibration). Either run `checks/booleanity_epsilon.py --d 1 ...` and
   merge the calibration, or reword to "the formula is verified analytically
   and by the mass-scaled vs probability RHS checks for d=2,3 (the d=1 branch
   exists but was not run)." The normalization identity itself is correct.
3. **README wording:**
   - Title "**d=4 falsification**" overstates a shallow local lower bound. A
     lower bound `.327797<.357178` does **not** falsify a d4 rebound or an
     upper statement. Retitle to "d=4 shallow pilot lower bounds" or similar.
   - "Feasible local maxima at d=3 are `0.3742609275` ... and `0.3807423`
     (scratch)" — call these "feasible local lower bounds/endpoints", not
     maxima; and `.3807423` is not stored in any JSON (only a note remark).
     Either mark it plainly "unreproduced scratch exploration" or omit it
     from headline/ledger.
   - The claim in row 3 that the old `.357178` is "not the maximum" is valid
     only because larger feasible points exist; phrase as "not an optimum,
     since feasible values above it were found." It is not a certified
     maximum.
4. **`notes/booleanity_sdp.md` file links lines 8–9:** from `notes/` they
   should be `../checks/booleanity_sdp.py` and `../results/booleanity_sdp.json`
   (like the lead note); currently broken relative paths.
5. **Terminology:** the booleanity_sdp title/§2 calls this "RLT-2 / degree-4
   moment" though the object is an RLT2+Shor/PSD quadratic-moment LP
   (degree-2 moment matrix), as the lead note and README scope paragraphs
   correctly clarify. Rename the title/heading to "RLT2+Shor/PSD" or add an
   explicit one-line disclaimer so readers do not think a full degree-4
   Lasserre SDP was solved.
6. **Minor:** `notes/lead_rlt2_lp.md` says the script "reproduces the user's
   C5 d1 baseline 0.497058 under direct LP/FW calculation"; the lead script's
   saved JSON only produces the RLT upper `.6180339887` for C5,d1 and does
   not compute `.497058`. Either cite that number as supplied/prior or state
   it is compatible/below the upper. Also quote the consistent d1 FW value
   `.4917601403` rather than Fourier probe's `.491760140388` (difference
   `8.7e-11`).

None of these corrections changes the exact certificate `U=157-38s-70s^2`,
the RLT2+PSD upper bound, C5² calibration, local-lower labels, epsilon
normalization, or the no-uniform-bound conclusion.

## 6. Reproduction and timings

All runs used CPU-only environment:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`
(with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` for epsilon/NPA/FW).

| script | exit | wall time | comparison to saved workspace JSON |
|---|---:|---:|---|
| `booleanity_sdp.py` | 0 | 0.38 s (reported 0.06 s internal) | only `solve_time_s`/`elapsed_s` differ; substantive values identical |
| `lead_rlt2_lp.py` | 0 | 0.31 s | only `elapsed_s` differs; all cases identical |
| `fourier_clique_probe.py` | 0 | 12.84 s | only search `seconds`/`timing_seconds` differ; values identical |
| `booleanity_epsilon.py --d 2 3` | 0 | 98.54 s (saved run 171.2 s) | only generated/timing fields differ; all Phi/residuals identical |
| `booleanity_fw.py` reduced single-path | 0 | 88.13 s | full ~400 s pilot not rerun per lead instruction; saved best witnesses independently rebuilt and validated |
| `booleanity_fw.py --pilot` (saved) | — | 406.5 s recorded | not rerun; 25 d4 seeds/106 LP calls; JSON provenance notes pilot config and no numerical annotation |

The reduced FW smoke ran with one seed per d1–3, two iterations, no random/subset
starts, zero d4 continuation, and `--d4-phase1-iters 0`; it exercised the
same `build_polytope`/`solve_lp`/`fw_chain`/certification path and wrote only
a temporary smoke output. All saved d1–d4 best witnesses were independently
re-evaluated (§3), which is stronger verification of the reported local-lower
numbers than the smoke run alone.

## 7. Bottom line

- **Certified result:** `Phi_2(theta) <= 157-38s-70s^2 < 1` by exact
  `Q(s)` dual plus rational enclosure; this is a valid finite-d=2 upper bound
  on the stated optimal-face Booleanity parameter under the RLT2+Shor/PSD
  relaxation. `C5^2=1` calibration passes.
- **Lower-bound discipline:** all d4 and epsilon values are feasible-point
  local lower bounds only. Supplied `.429810`/`.357178` are **not** maxima:
  d2 `.4327566325` and d3 `.3742609275` exceed them; d4 best `.3277972` is
  below `.357178` but cannot prove a decline.
- **Epsilon normalization is corrected:** multiply the probability RHS by
  `rho^{2d}` for unnormalized `x`; literal 3.3177 is infeasible.
- **No uniform analytic bound:** per-d trivial bound is rigorous but gap→0;
  quadratic Fourier-moment route fails at d≥2; no constant-gap all-`d` theorem
  or `Theta(C7)` implication.
- **PASS on final verdict**, with the documentation corrections in §5 before
  commit (especially the `5c-1` parenthetical and the epsilon JSON calibration
  pointer).

## 8. Resolution addendum (corrections verified after task-20 reopening)

All required corrections in §5 items 1–5 (and the lead-note wording part of
item 6) have now been applied and were re-verified against a pre-correction
copy:

- **`notes/booleanity_sdp.md`** now correctly derives
  `y_{u,Q} >= 5c-1` from `(1-x_u)(1-sum_Q x)>=0`; the wrong `1-5c`
  parenthetical is gone. The title/section headings/scope now say
  "RLT-2+Shor/PSD quadratic-moment" rather than "degree-4 moment", matching
  the lead note and README. File links now use `../checks/...` and
  `../results/...`.
- **`notes/booleanity_epsilon.md`** now states that the d=1 calibration is in
  the script's d=1 branch (`--d 1`) and that the saved main JSON is the
  d=2,3 run recording only mass-scaled d2/d3 checks. The normalization
  formula and factor `rho^{2d}` are unchanged and correct.
- **`README.md`** title is now "d=4 pilot local lower bounds, epsilon slices,
  and a certified upper bound at d=2"; `.357178` is described as "not an
  optimum since larger feasible values exist"; d3 values are called
  "feasible local lower bounds/endpoints"; `.3807423` is explicitly
  "unreproduced exploratory scratch run, not in JSON." No remaining claim
  treats a lower bound as a d4 upper bound.
- **`notes/lead_rlt2_lp.md`** now distinguishes the direct LP/FW baseline
  `.497058...` from the RLT2 upper bound `.6180339887` for C5,d1 instead of
  saying the script reproduces that baseline.
- **`checks/booleanity_sdp.py` and `results/booleanity_sdp.json`** contain the
  renamed relaxation description; a substantive comparison after ignoring
  timing and the renamed `meta.relaxation` string is identical to the audit
  rerun (certificate `U=(157,-38,-70)`, LP `.7677058126202672`, all
  calibrations/residuals unchanged). The script was independently rerun and
  exited 0. No full FW/epsilon rerun was needed for these wording/metadata
  edits.
- **One cosmetic item remains:** `notes/fourier_clique.md` still quotes the
  d1 vertex-enumeration value as `0.491760140388` (vs the FW/README value
  `0.4917601403`; difference `8.7e-11`, non-blocking and explicitly noted as
  floating vertex enumeration). This does not affect any bound or verdict.

The audit's final verdict and PASS/FAIL matrix (§1) are unchanged:
**PASS on the scientific verdict, with all required corrections resolved.**
The exact `Q(s)` certificate `Phi_2(theta) <= 157-38s-70s^2 < 1` stands;
`C5^2=1` passes; d4/epsilon values remain local lower bounds only; the old
`.357178`/`.429810` numbers are not optima; epsilon normalization needs the
`rho^{2d}` factor for unnormalized `x`; and no constant-gap all-`d` bound or
`Theta(C7)` implication is claimed.
