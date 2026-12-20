# Independent audit of the alpha-star C7-square campaign

**Audit task:** task-11 (`result-auditor`), tree `tree-b790fff5a1364df6`.
**Date:** 2026-12-20.
**Scope:** `README.md`, `notes/source_status.md`, `notes/proof_reconstruction.md`,
`notes/operator_lemmas.md`, `notes/npa_audit.md`, `notes/povm_search.md`,
`notes/c7_cube_extension.md`, all three scripts and their JSON results, and the
two source artifacts plus the live URLs checked on 2026-12-20.
**Only file written by this task:** this note. Because the three scripts write
`results/*.json`, they were rerun on a temporary copy of the campaign under
`/tmp`, not in the workspace; the workspace results were not rewritten.
(During the audit another team process regenerated the workspace
`npa_probe.json` and `povm_search.json` at 13:59; only timing/path fields
changed, and all substantive values matched this audit's independent rerun.)

## 0. Overall verdict

**PASS on the campaign's final scientific verdict and on source/proof honesty,
with one required correction to a proof line and several minor arithmetic or
wording corrections.** No critical overclaim of proof, no unsupported
refutation, and no incorrect decisive numerical claim was found.

**Final consistent verdict:** the author's claimed proof is **unverified from
the accessible record, not refuted**. The classical 10-message code and Beigi's
bound give `10 <= alpha*(C7^2) <= floor(theta(C7)^2) = 11`; hence **this audit
leaves `alpha*(C7^2) in {10, 11}`**. The campaign does not decide which value
holds. The same applies to the claimed `alpha*(C9^2)=18` and to the higher-power
claims: they are cited preview statements, not facts established here.

| # | Critical claim / obligation | Verdict | Basis |
|---|---|---|---|
| 1 | Public source is only a 4-of-25-page preview; supplied review URL is 404 | **PASS** | PDF page count/text, live hashes, HTTP status, sitemap, GitHub API, CDX, arXiv API |
| 2 | No overclaim that the author's proof is verified or refuted | **PASS** | Every note labels the full proof unverifiable/not refuted; `R_B,d_B,B` explicitly called unavailable |
| 3 | Exact `alpha*` definition and separation from `alpha_q`, `alpha_p`, tracial/projective parameters | **PASS**, with one wording fix in `povm_search.md` | Definitions agree across notes; `alpha_q <= alpha*` direction stated correctly |
| 4 | Defect identity `sum_Q d(Q)=n^2-4m`, `d(Q)>=0`, equivalence to gap lemma `sum_Q d(Q)>=9` | **PASS** | Independent re-derivation below; arithmetic verified |
| 5 | Level-1 NPA gives only `theta(C7)^2` and an explicit feasible `m=11` moment witness; no exclusion | **PASS** | Solver outputs plus independent rebuild of full 540x540 matrix |
| 6 | POVM search is numerical only, not a certified exclusion | **PASS**, with corrections to two side statements | Note and JSON explicitly disclaim certificate; values reproduced |
| 7 | Cube numbers `theta^3=36.517...`, formal RHS `36.307...>36`, theorem needs `n>=6k` | **PASS** | Independent arithmetic and hypothesis check |
| 8 | Standard operator inequalities and explicit wrong-form counterexamples | **Theorem PASS; one written proof line FAIL as written** | `operator_lemmas.md` §2.2 uses a false intermediate lemma; repair given in §3.1 below |
| 9 | All scripts exit 0 under mandated environment and reproduce saved results | **PASS** | Rerun in temporary copy; substantive JSON values identical |
| 10 | Final verdict is consistent with accessible evidence | **PASS** | "claim unverified, not refuted; `alpha* in {10,11}`" |

## 1. Source verification (live, 2026-12-20)

The saved files are byte-for-byte the current public files:

- `sources/paper_page.html`: SHA-256 `8e4f33429914c759f40b671f764ccadd3f48a95187e85de74878343f38884ebd`
  (live HTTP 200, 11991 bytes, same hash).
- `sources/paper_preview.pdf`: SHA-256 `e2eb9e02ebf84805fa54539c089f46b8b35e159d0b5b57d8bd3d50fa6a7dee35`
  (live HTTP 200, 111716 bytes, same hash).
- `sources/paper_preview.txt`: SHA-256 `f3e3e42ef5d4fd606a3eefda2dc0d7caf8543594f49b07d1eb17ac84edb3d197`.

PDF inspection with `pypdf`:

- exactly **5 PDF pages**;
- pages 1-4 are the manuscript pages numbered 1-4 (title/abstract, introduction,
  main contributions, contributions/parameter hierarchy);
- page 5 is the end slip: "End of preview", "This preview shows the first 4 of
  25 pages of the manuscript. The full manuscript is pending institutional
  review.";
- the page and PDF contain **no proof text, no definitions, no lemma/theorem
  proof bodies and no proof equations**. The headline bound formulas and exact
  values are displayed in the abstract/introduction/contribution list.

Live URL checks:

- `.../entanglement-assisted-zero-error-odd-cycles.html` -> HTTP 200; the saved
  58-line HTML contains "Verified Note Preprint", "Verified as a note Dec 17,
  2026", "Note Preprint", "3 review rounds", "Updated Dec 19, 2026", the
  AI-agents/no-separate-human-review validation statement, and only links to
  the PDF, sitemap/index, stylesheet and MathJax.
- `.../entanglement-assisted-zero-error-odd-cycles-review.html` -> **HTTP 404**.
- Sitemap contains the `-odd-cycles.html` entry but no review page or proof
  artifact.
- GitHub API: the paper directory has only
  `entanglement-assisted-zero-error-odd-cycles.html` and `.pdf`; the PDF was
  first added in commit `730aad273225e9278f7422efe0c2d0be762786ee`
  ("Agentic Information Theory: add 4-page preview PDFs and Preview buttons",
  author date 2026-12-20T16:57:38Z); the HTML had an earlier abstract-only
  commit. No TeX, Lean, ZIP, code, full PDF or review page appears.
- Author's public GitHub account exposes only `gokhanmergen.github.io`,
  `deep-pink`, and `hd-opm`; the latter two are unrelated and contain no proof
  artifact for this paper.
- Web Archive CDX returned `[]` for both the constructed review URL and the PDF
  URL; arXiv API title/author search returned `totalResults=0`.

Conclusion: the source facts in `source_status.md` are independently confirmed.
The paper's page claim "formally verified in Lean 4" is only a page claim; no
public machine-checkable artifact was found. No note claims otherwise.

**Wording correction (minor, two files):** `proof_reconstruction.md` lines
14-15 ("no displayed equations") and `operator_lemmas.md` line 24 ("no lemma
statements or equations") should say "no proof, no definitions, no lemma
statements and no proof equations" rather than "no equations". The preview
*does* display the main bound formulas (for example the `(n^2-9)/4` and
`theta^k-(6/25)n^{k-2}/2^k` inequalities and exact values). The concurrently
updated `source_status.md` line 38 already uses the qualified wording ("only
summary formulas in the introductory prose/contribution list").
`source_status.md` line 35 also prints `beta*(C_{2k+1})=2`; the PDF's overbars
are lost by text extraction, and the notes elsewhere correctly identify these as
odd-cycle **complements**.

## 2. Definitions and parameter distinctions

The notes use the correct unrestricted CLMW/entanglement-assisted independence
number:

```
alpha*(G) = max m such that there exist finite d, PSD rho_i^u (i in [m], u in V(G))
and PSD H with Tr H = 1 and
    sum_{u in V} rho_i^u = H   for every i,
    rho_i^u rho_j^v = 0        for all i != j and u = v or u ~_G v.
```

Equivalently, with Alice POVMs `{A_i^u}` and shared state giving Bob marginal
`H`: `beta_i^u = H^{1/2}(A_i^u)^T H^{1/2}` (on the support) satisfy the same
relations. `proof_reconstruction.md` §2.2, `npa_audit.md` §1 and
`povm_search.py` use this definition consistently.

The parameter distinctions are correct:

- `alpha_q <= alpha*` (projective maximally-entangled strategies are a subset),
  so an upper bound on `alpha_q` such as the prior `alpha_q(C7^2)=10` result is
  **not** an upper bound on `alpha*`;
- `alpha_q <= alpha_p <= beta* <= alpha_*^frac <= theta` and
  `alpha_q <= alpha* <= alpha_*^frac <= theta` give no comparison between
  `alpha*` and `alpha_p` or `beta*`;
- the Cycle 25/27/28 "NPA-(1+AB)" numbers concern projective/fractional blow-up
  parameters and do not bound unrestricted `alpha*`;
- `Tracial-NPA_2=10.067...` concerns a projective/tracial packing parameter and
  is not a bound on `alpha*`.

These cautions agree across `npa_audit.md`, `povm_search.md` and
`c7_cube_extension.md`.

**Wording correction (important, not affecting the search):**
`povm_search.md` line 210 says an `m=11` witness "must be genuinely
noncommuting and non-projective and use non-uniform support." The valid
deduction is weaker: it must be noncommuting (the basis-diagonal/commuting case
is proved impossible for `m=11` by an independent-set argument), and it must
use **non-projective POVMs and/or a non-uniform reduced state**, since
`alpha_q=10` rules out only projective measurements on the maximally entangled
state. General projective POVMs on a non-uniform state are not excluded by the
known `alpha_q=10` fact. The JSON summary already uses the correct "and/or."

## 3. Independent checks and corrections

### 3.1 Operator lemmas: Powers-Størmer proof line is invalid as written

`operator_lemmas.md` §2.2 claims, for Hermitian `D=X-Y`, `S=X+Y>=0`:
"Since `S +/- D = 2X, 2Y >= 0`, we have `-S <= D <= S`, hence `|D| <= S` (the
standard spectral lemma ...)." **That implication is false** for noncommuting
Hermitian matrices.

Explicit 2x2 counterexample:

```
S = [[2,1],[1,2]] >= 0,      D = sqrt(3) * diag(1,-1).
```

`S-D` and `S+D` both have determinant 0 and trace 4, hence are PSD
(eigenvalues 0,4), so `-S <= D <= S`. But `|D| = sqrt(3) I_2`, and
`S - |D|` has eigenvalue `1 - sqrt(3) < 0`, so `|D| <= S` fails.

This does not disprove Powers-Størmer; it means the displayed short derivation
has a gap and must be repaired. The final trace step is still true. A valid
repair: write `D = sum_i lambda_i |i><i|` in an orthonormal eigenbasis. From
`-S <= D <= S` we get, for every `i`,

```
|lambda_i| = |<i|D|i>| <= <i|S|i>.
```

Hence

```
Tr(|D| S) = sum_i |lambda_i| <i|S|i> >= sum_i lambda_i^2 = Tr(D^2).
```

The rest of the derivation (`A-B = XD+DY`, unitary trace-norm variational
formula, `Tr(|D|X) >= 0`, `Tr(|D|Y) >= 0`) is correct. The theorem and all
numerical tests in `operator_inequalities.py` remain valid. **Required edit:**
replace the false "`|D| <= S`" step by the eigenbasis argument (or an equally
valid standard proof).

The script's rerun gives **25 tests: 23 passed, 0 failed, 2 unavailable**; the
two unavailable entries are exactly the proof-specific `R_B,d_B,B` and
"halved defect"/Lovász-slack statements. Of the 23 passed records, 8 are checks
that a wrong candidate form really is violated (the successful counterexample
tests); 15 are positive standard inequalities/bookkeeping checks. The JSON
summary and note explain this, but reporting "23 standard facts passed" would be
misleading.

The tested standard facts (PS for PSD pairs, fidelity ordering, HS/unitary/twisted
CS with `M>=0`, block-PSD factorization, `||X||_1<=sqrt(d)||X||_2<=d||X||_2`,
Loewner-sandwich and rank/Frobenius sufficient conditions, explicit `C_n` theta
dual certificate, Hamming/clique bookkeeping) are mathematically sound. The
counterexamples in §§2.5, 3.3, 4.2 are valid; the arithmetic `theta(C7)^2`,
`(n^2-9)/4`, and Hales values is correct.

### 3.2 Defect identity, nonnegativity and gap equivalence

Independent re-derivation:

- For each `2x2` clique `Q`, `A_i(Q)=sum_{u in Q} rho_i^u` is PSD and
  `A_i(Q) <= H` (partial sum of `H`). For `i != j`, `Q` is a clique, so every
  cross-term `rho_i^u rho_j^v` (`u,v in Q`) vanishes and `A_i(Q)A_j(Q)=0`.
- Let `P_i` be the support projection of `A_i(Q)`. These are pairwise
  orthogonal. `A_i(Q)<=H` implies `ker H subset ker A_i(Q)`, and
  `A_i(Q)=P_i A_i(Q) P_i <= P_i H P_i`. Therefore
  `sum_i Tr A_i(Q) <= Tr((sum_i P_i)H) <= Tr H = 1`. Hence
  `d(Q)=Tr(H-sum_i A_i(Q)) >= 0`.
- Every vertex belongs to exactly four anchored `2x2` cliques. Double
  counting gives
  `sum_Q Tr(sum_i A_i(Q)) = sum_i sum_u 4 Tr rho_i^u = 4m`, so
  `sum_Q d(Q) = n^2 Tr H - 4m = n^2 - 4m`.
- Thus `m <= (n^2-9)/4` is exactly `n^2-4m >= 9`, i.e.
  `sum_Q d(Q) >= 9`, for every protocol. This is an exact equivalence, not an
  approximation. For odd `n`, `n^2-4m` is `1 mod 4`, so the theta bound leaves
  only `D=5` below `D=9`; the claimed theorem is precisely the exclusion of
  `D=5` (and at `n=7,9` the classical Hales code attains `D=9`).
- The explicit non-uniform example
  `H=[[1/2,3/10],[3/10,1/2]]`, `A_1=(8/25)e_1e_1`,
  `A_2=(8/25)e_2e_2` indeed has `0<=A_i<=H`, `A_1A_2=0`, and
  `R(Q)=H-A_1-A_2` with eigenvalues `-3/25=-0.12` and `12/25=0.48`, trace
  `0.36>0`. So `d(Q)>=0` does not make `R(Q)` PSD; the notes do not assume it
  does.

The reconstruction correctly states that the missing gap lemma is not proved,
and does not present a proof as verified.

**Arithmetic corrections in `proof_reconstruction.md`:**

1. §3.3 (F7) says `delta := theta(C_n)^2-(n^2-9)/4 in (1.006,1.016)`. The lower
   end is fine (`delta_7=1.006915699...`), but the upper end is exceeded for
   large `n`: `delta_n -> 9/4 - pi^2/8 = 1.01629944986...`; e.g.
   `delta_100=1.0162487377` and `delta_1000=1.0162989425`. Replace the interval
   by, e.g., `[delta_7, 9/4-pi^2/8) ≈ [1.006916, 1.016300)`. The qualitative
   claim `delta>1` and the conclusion remain true.
2. §3.5 says the "same argument gives `n^2-4m>=0`, i.e. `floor(n^2/4)`, which
   is 12 for `n=7` and 5 for `n=5`." For `n=5`, `floor(25/4)=6`, not 5. (`12`
   at `n=7` is correct.) The point that this is far weaker than 10 remains.

**Clarification in §3.4:** the quoted axis-only bounds `23.223...` (n=7) and
`39.240...` (n=9) are `n*theta(C_n)` (`7*theta_7`, `9*theta_9`) and are valid
after **reoptimizing the axial edge weight**. Setting `beta=0` while retaining
the full-certificate `alpha=theta^2/(2c)` makes the (0,0) eigenvalue negative
and is not itself a dual certificate. The numerical values and conclusion
(axis-only is much weaker) are correct.

### 3.3 NPA level-1 audit

The symmetry reduction and the explicit witness check out:

- `Aut(C7^2)` has order `392`; ordered vertex-pair orbits are the ten
  sorted-distance types with counts `1,4,4,4,4,8,8,4,8,4` (sum 49). Closed
  orbits `(0,0),(0,1),(1,1)` give `b=0`. The invariant moment matrix has 21
  scalar variables (`p` plus 10 `a_d` plus 10 `b_d`), full `m=11` moment
  matrix size `1+11*49=540`, trivial block 50 and standard block 49. The
  block/Fourier conditions are the correct ones; the separate scalar condition
  `N p^2 <= S` is handled in §2.3 (with `S=1`, `p=1/49` satisfies it). A minor
  wording fix is to include that scalar condition in the "exactly" list in
  §2.2 rather than only in §2.3.
- The LP subfamily `a=(1,0,...,0)` gives
  `t*=-0.09993089080365877`,
  `m*=11.006915699018135`, versus `theta_7^2=11.006915699018139` (difference
  `3.55e-15`). The analytic relation `t*=-1/(theta_7^2-1)` was checked.
- Rerun statuses: CLARABEL and SCS report `optimal` at `m=10,11` and
  `infeasible` at `m=12` and `m=11.1`. Bisection: CLARABEL bracket
  `11.0069158673..11.0069159269`; SCS bracket
  `11.0069141388..11.0069150925`. **Caveat:** the SCS upper endpoint has status
  `optimal_inaccurate`, not `infeasible`; the "upper nonoptimal" bracket is a
  solver-accuracy bracket, not a rigorous infeasibility certificate. The note
  already says these thresholds are numerical and not a proved dual
  certificate. The decisive point does not depend on them.
- I independently rebuilt the full 540x540 matrix from the saved
  `b_orbit_values`, `a=(1,0,...)`, `p=1/49` and the vertex/orbit definitions,
  without importing `npa_probe.py`: shape `(540,540)`, min eigenvalue
  `-2.0031872167728188e-15`, max `11.022398808927687`, min entry `0.0`,
  first-row-sum violation `1.11e-16`, cross-message zero-product violation
  `0.0`, sum-consistency violation `3.33e-16`. Thus an explicit feasible
  level-1 moment matrix at `m=11` exists (up to floating roundoff), and
  **level-1 NPA cannot exclude `m=11`**. The level-1 threshold is numerically
  `theta(C7)^2>11`, not an exclusion below 11. The note states exactly this.
- The degree-3 counts are recorded, not solved. Internal arithmetic is
  consistent (`543` before zero products; `117+55=172` killed; `371` left;
  `+21=392` real parameters; block orders `21+6+12+12+24+10+3+6+6+12=112`).
  I did not independently re-derive the orbit counts beyond rerunning the
  script; they are explicitly a proposed next computation and are not used in
  any verdict. The script's statement that the 540x540 complex SDP was too
  heavy for its 60 s probe is a timing/engineering report, not a mathematical
  obstruction.

### 3.4 POVM search audit

The substantive results match the JSON and rerun:

- `alpha(C7^2)=10` by HiGHS MILP and an explicit 10-vertex independent set
  (independently checked pairwise nonconfusable);
- theta SDP `11.006915724697796`, closed form `11.006915699018139`, floor 11;
- basis-diagonal/commuting `m=11` impossibility proof is valid (any positive
  diagonal entry selects one vertex per message; confusability of two positive
  entries would contradict the zero-product condition, so the selected vertices
  form an independent set of size `m <= alpha=10`);
- full-rank feasible `m=10` frames in `r=2..6` verify `Fo=0` and frame error
  `<=1.2e-16`;
- 10 restarts in `r=3..6`, including 2 warm starts, give smallest
  `Fo=0.3125920609135062` (warm r=4), all nonzero. No witness found. This is
  **numerical negative evidence only**, explicitly not a certified exclusion;
  no claim is made for `r=1,2` or `r>6`, and nonzero local minima are not lower
  bounds on the global minimum.

Corrections/clarifications:

1. **Transpose convention in §1.** With
   `|psi>=sum_k sqrt(lambda_k)|k>_A|k>_B` and Alice effects `A_i^u`, the Bob
   residual matrix elements are
   `(beta_i^u)_{ab} = sqrt(lambda_a lambda_b) (A_i^u)_{ba}`, so
   `beta_i^u = rho^{1/2}(A_i^u)^T rho^{1/2}` (not without the transpose).
   Correspondingly the zero-product condition reads
   `A_i^T rho A_j^T=0`, equivalently `A_j rho A_i=0`; after swapping labels it
   is the stated `A_i rho A_j=0` for all `i != j`. The actual frame search
   works directly with `beta` and is unaffected.
2. **Equation (P) is not an equivalence as written.** For PSD `E_g,E_h` and
   state `rho_B`, `Tr(rho_B E_h E_g)=<psi|(I tensor E_h E_g)|psi>` vanishes
   when the vectors `(I tensor E_g)|psi>` and `(I tensor E_h)|psi>` are
   orthogonal, but this does **not** imply the operator equality
   `E_h rho_B E_g=0`. Counterexample: `rho_B=|+><+|`,
   `E_h=|0><0|`, `E_g=|1><1|` on `C^2`; `E_hE_g=0` gives
   `Tr(rho_B E_hE_g)=0` and orthogonal outcome vectors, while
   `E_h rho_B E_g=(1/2)|0><1| != 0`. Only the implication
   `E_h rho_B E_g=0 => Tr(rho_B E_h E_g)=0` is general. Since (P) is explicitly
   not the `alpha*` condition and is not used in the code, this is a side-note
   correction, not a defect in the search. State it as a stronger "on-support
   operator orthogonality" condition, or define it directly, rather than as an
   equivalence.
3. Line 210's "must be non-projective and use non-uniform support" overclaim is
   covered in §2 above; replace with "noncommuting and must use non-projective
   POVMs and/or a non-uniform reduced state."
4. The "additional exploratory" observations in §3 (free-frame penalized Adam,
   duplicated-message stationary point) are not in the JSON and not reproducible
   from committed artifacts; they are explicitly labeled non-committed context
   and must not be cited as evidence.

### 3.5 Cube extension audit

All decisive arithmetic and scope statements check out independently:

- `theta_7 = 7 cos(pi/7)/(1+cos(pi/7)) = 3.317667207394095...`;
  it satisfies `t^3+7t^2-49t+49=0` (numeric residual `0.0`; roots include
  `3.31766721...`, and `f(3.31766720739409)<0<f(3.31766720739410)` with
  `f'>0` nearby).
- `theta_7^2 = 11.006915699018139...`,
  `theta_7^3 = 36.5172832691837...`, floor `36`;
  `delta_3 = theta_7^3 - 36 = 0.5172832691837...`;
  `D_(7,3)=(6/25)*7/8 = 0.21`;
  formal RHS `36.3072832691837... > 36`. The published deficit covers only
  `0.21/0.517283... = 40.60%` of the required gap; `c* = 8( theta_7^3 - 36)/7
  = 0.591180879067...`, a factor `2.46325366...` above `6/25`.
- Theorem 1(c) requires `k>=3` and odd `n>=6k`. At `(7,3)`, `7<18`, so the
  theorem does not apply; for fixed `n=7`, no `k>=3` is covered. The nine
  certified cases do not include `C7^3` or any `C7^k, k>=3`.
- `alpha(C7^3)=33` is recorded in `RESULTS.md` row `d=3` as the pure-kernel Lean
  result `alpha_c7_pow3`/`alpha_c7_pow3_le`; Beigi gives
  `alpha*(C7^3)<=36`, hence `alpha*(C7^3) in {33,34,35,36}` from the accessible
  record. This is not an improvement of the integer upper bound.
- `C5` counterexample outside the hypothesis: `(n,k)=(5,4)` gives
  `theta(C5)^4=25`, `D=0.375`, RHS `24.625<25<=alpha(C5^4)<=alpha*(C5^4)`;
  indeed `alpha(C5^2)=5` gives `alpha(C5^4)>=25`. So `n>=6k` is load-bearing.
- Fractional/other-ordering obstructions:
  `chi_bar_f(C7)=7/2`, `(7/2)theta_7^2=38.5242049466...` (floor 38);
  `chi_bar_f(C7^2)=49/4`, `alpha_*^frac(C7)>=3`, so
  `(49/4)*3=36.75>36`; `10^{3/2}=31.6227766...<33<=alpha*(C7^3)` and
  `10*3=30<33`, so the naive power/product upper bounds fail. The conditional
  `alpha*(C7^3)<=35` route via `alpha_*^frac(C7^2)<72/7` is correctly labeled
  conditional; the inference direction `alpha*(C7^2)=10 <= alpha_*frac` is not
  usable as an upper bound.
- The phrase "single-coordinate trace-norm alternation fails at C7^3" is not in
  the preview; the cube note correctly records it as an unverified claimed
  observation and separates it from what the preview states.

Minor presentation note: `c7_cube_extension.md` §9 calls the preview "5 pages =
cover + first 4 of 25 pages"; the PDF has four manuscript pages plus an "End of
preview" slip, not an extra cover. Not mathematically material.

## 4. Script reruns (mandated environment)

Each script was copied with the campaign to `/tmp/alpha_star_audit.CAAEDi/campaign`
and run from that copy with:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error ...
```

(`npa_probe.py` additionally used its documented `OPENBLAS_NUM_THREADS=1
OMP_NUM_THREADS=1`; `povm_search.py` was given
`--json results/povm_search.json` in the temporary copy so its result file could
be compared.)

| script | exit | wall time | output comparison with workspace JSON |
|---|---:|---:|---|
| `checks/operator_inequalities.py` | 0 | 0.50 s | byte-identical |
| `checks/povm_search.py` | 0 | 20.62 s | only `runtime_sec` differs (20.26 in audit rerun vs 18.02 in workspace JSON) |
| `checks/npa_probe.py` | 0 | 8.54 s | only timing fields, solver solve times and temporary `script` path differ (8.15 s workspace elapsed vs 7.88 s audit rerun); all substantive values identical |

Key stdout: operator `tests=25 passed=23 failed=0 unavailable=2`; NPA
`LP m*=11.006915699018135`, full witness min eig `-2.0031872167728188e-15`,
`feasible(1e-10)=True`; POVM smallest `Fo=0.3125920609135062`,
`certified_exclusion=false`, theta `11.006915724697796`.

The reruns confirm the saved JSONs are reproducible (up to timing/path noise;
the workspace `npa_probe.json`/`povm_search.json` timing fields were refreshed
by a concurrent rerun during this audit, with no substantive change) and the
campaign has not hidden a failing assertion behind a nonzero exit code.

## 5. Bottom line for the lead

- **The campaign is honest and internally consistent:** the accessible public
  material is only a four-of-twenty-five-page preview plus an HTML abstract;
  the review URL is 404; no public proof/Lean/code artifact exists; the author's
  theorem is **unverified, not refuted**; `alpha*(C7^2)` remains in `{10,11}`
  in this audit.
- **No change to the final scientific verdict is needed.**
- **Required edits before treating the notes as clean:**
  1. replace the invalid `|D| <= S` step in `operator_lemmas.md` §2.2 by the
     eigenbasis trace argument above;
  2. correct `proof_reconstruction.md` §3.3 F7's `delta` interval and §3.5's
     `floor(25/4)=6`;
  3. replace `povm_search.md` line 210's "non-projective and non-uniform" claim
     by the valid "noncommuting, and non-projective and/or non-uniform" version;
  4. fix the transpose/indexing convention and the non-equivalent `(P)` chain in
     `povm_search.md` §1;
  5. qualify the "no equations" wording in `proof_reconstruction.md` and
     `operator_lemmas.md` (headline formulas are displayed, but there are no
     proof/definition/lemma equations; `source_status.md` has already been
     qualified) and optionally clarify the axis-only reoptimization and the n=5
     cover/end-slip wording.

None of these edits alters the campaign's verdict, the defect reduction, the
level-1 NPA non-exclusion, the numerical-only status of the POVM search, or the
cube arithmetic/scope conclusion.
