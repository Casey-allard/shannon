# c7-e-w5 — Phase 8: entropy-gap reductions, candidate margins, member-claim audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-88` (phase 8).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase8_report.json/.txt`).
**Status:** `partial` — exact implications verified; 16-row candidate margin
table computed with exact rational/interval arithmetic where possible. All
known window candidates satisfy `H≥(17/16)L_n`, `H2≥(17/16)L_n`,
`q_x≤m^{1/16}`, `‖p‖²≤m^{17/16}`, `H≥(2/3)n ln7` and TRMI(1/16)/TRMI(β0);
u1 hyperplane is tightest and hits H/H2 floor equalities. **No proof of the
entropy-gap lemma (H≥(17/16)L_n or H≥(2/3)n ln7) for all window global
minimizers was obtained; no certified-global violation was found.**
**No finite-only Theta claim; EOH out of scope; corridor unchanged.**

---

## 0. Deliverables and run command

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py`, `scripts/exact_cert.py`, `scripts/renyi_cert.py` | verified exact rational/interval core reused from phases 1–7 |
| `scripts/phase8_harness.py` | deterministic phase-8 harness: implications, entropy gap/candidate table, member-claim audit |
| `outputs/ptc_phase8_report.json` / `.txt` | machine/human-readable report (PASS, 5 checks; 16 table rows) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase8_harness.py
```

Pinned Python 3.15.0, numpy 2.5.4, scipy 1.18.1; deterministic; no RNG,
network, installs, pycache. All writes inside this member dir.

Labels: **EXACT** rational/algebraic; **RIGOROUS** exact Fraction interval
arithmetic; **NUMERIC** double-precision evidence; **CONDITIONAL** relies on
unproved lemma; **OPEN** unproved.

Constants: `u1=.5549581320873712`, `theta=3.3176672073940954`,
`ln theta=1.199261887580058`, `ln7=1.9459101490553132`,
`delta0=(2/3)ln7−ln theta=.098011545123484`,
`beta0=delta0/ln theta=.081726557092`.
`(2/3)ln7=1.297273432704 > (17/16)ln theta=1.274215755554`; `beta0>1/16=.0625`.

---

## 1. Exact implications (verified symbolically + rational interval constants)

1. **`H≥(17/16)L_n ⇒ nΔ≥I_q/16 ⇒ TRMI(1/16)`.**
   `nΔ_n=H−L_n`. If `H≥(17/16)L_n`, then `nΔ_n≥L_n/16`.
   `I_q=L_n−nΛ_n ln(1/s)≤L_n` since `Λ_n≥0`, `ln(1/s)≥0`. Hence
   `nΔ_n≥L_n/16≥I_q/16`, i.e. TRMI(1/16). No need for `I_q≤H`.
2. **`H≥(2/3)n ln7 ⇒ H≥(17/16)L_n` and `TRMI(β0)` with `β0>1/16`.**
   `L_n/n≤ln theta` (DNN/theta) ⇒ `(17/16)L_n≤(17/16)n ln theta`;
   `(2/3)ln7>(17/16)ln theta` (verified in rational intervals), so
   `H≥(17/16)L_n`.
   Also `Δ_n=(H−L_n)/n≥(2/3)ln7−ln theta=delta0`; and
   `I_q/n≤ln theta` ⇒ `β0 I_q/n=(delta0/ln theta)(I_q/n)≤delta0`
   for `β0=.081726557>.0625=1/16`. Hence TRMI(β0).
3. **Face norm floor `‖p‖²≤7^{−2n/3}` on u1 face ⇒ `H≥(2/3)n ln7`.**
   `H≥H2=−ln Σ p_x²`; norm bound ⇒ `H2≥(2n/3)ln7`. Applies to any p
   satisfying the norm bound (in particular u1 face `ker R_n∩Δ`, where
   `m=theta^{-n}`); no automatic extension to s>u1 global minimizers.
4. **Equivalence `q_x≤m^{1/16} ⇔ H2≥(17/16)L_n ⇔ ‖p‖²≤m^{17/16}`.**
   `q_x=Σp²/m=‖p‖²/m`, `H2=−lnΣp²=L_n+ln(1/q_x)`. Then
   `H2≥(17/16)L_n ⇔ ln(1/q_x)≥L_n/16 ⇔ q_x≤e^{−L_n/16}=m^{1/16}`
   `⇔ ‖p‖²=m q_x≤m^{17/16}`. Verified: equivalence flags agree on all 16 rows.

On the candidate table, `H≥(17/16)L_n` holds exactly on precisely the rows
where TRMI(1/16) holds; `H≥(2/3)n ln7` holds precisely where `H≥(17/16)L_n`
and TRMI(β0) hold (all window rows); outside rows fail as expected.
**All stated implications are exact; none is an unconditional proof of the
entropy gap for all global minimizers.**

---

## 2. Candidate margin table (16 rows; exact intervals where rational)

`*` = exact rational/algebraic interval row; other u1 face rows are numeric
(phase-5 w1 data). Full per-row intervals are in
`outputs/ptc_phase8_report.json#entropy_table`.

| candidate | n,s | H | L_n | H−(17/16)L_n | H−(2/3)nln7 | q_x vs m^{1/16} | ‖p‖² vs m^{17/16} | Δ | status |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- | :--- | ---: | :--- |
| **u1 hyperplane p_H*** | 3,u1 | 3.89182030 | 3.59778584 | **+.069173** | **0 (=)** | .745251 ≤ .798627 | .020408 ≤ .021870 | .0980115 | global at u1; tightest |
| **H deform s=.6*** | 3,.6 | 3.89182030 | 3.53274823 | +.138275 | **0 (=)** | .698324 ≤ .801880 | .020408 ≤ .023435 | .1196907 | KKT/SOSC **NON-GLOBAL** |
| S62* | 3,.6 | 3.96863339 | 3.54959708 | +.197186 | +.076813 | .701091 ≤ .801036 | .020147 ≤ .023019 | .1396788 | exact local KKT/global candidate |
| S65* | 3,.6 | 3.99857484 | 3.54857948 | +.228209 | +.106755 | .684669 ≤ .801087 | .019695 ≤ .023044 | .1499985 | exact local KKT/global candidate |
| p** | 3,.6 | 4.04839993 | 3.56002932 | +.265869 | +.156580 | .705607 ≤ .800514 | .020066 ≤ .022765 | .1627902 | exact KKT candidate/open |
| n2 S20* | 2,.6 | 2.73546576 | 2.37239540 | +.214796 | +.140919 | .753303 ≤ .862194 | .070251 ≤ .080406 | .1815352 | exact KKT candidate/open |
| n1 BranchA* | 1,.6 | 1.51166411 | 1.18113331 | +.256710 | +.214391 | .770042 ≤ .928838 | .236349 ≤ .285089 | .3305308 | exact global n=1 |
| n4 p2⊗p2* | 4,.6 | 5.47093152 | 4.74479080 | +.429591 | +.281838 | .567466 ≤ .743379 | .004935 ≤ .006465 | .1815352 | product (interval derived from n2) |
| u1 p2 (numeric) | 2,u1 | 2.84653426 | 2.39852378 | +.298103 | +.251987 | .695342 ≤ .860787 | .063173 ≤ .078204 | .2240052 | u1 face |
| u1 p1⊗p1 (numeric) | 2,u1 | 3.05527557 | 2.39852378 | +.506844 | +.460729 | .586583 ≤ .860787 | .053292 ≤ .078204 | .3283759 | u1 face |
| u1 uniform n2 (num) | 2,u1 | 3.89182030 | 2.39852378 | +1.343389 | +1.297273 | .224631 ≤ .860787 | .020408 ≤ .078204 | .7466483 | u1 face |
| u1 p1⊗p2 (num) | 3,u1 | 4.37417205 | 3.59778566 | +.551525 | +.482352 | .532553 ≤ .798627 | .014584 ≤ .021870 | .2587955 | u1 face |
| u1 p1³ (num) | 3,u1 | 4.58291335 | 3.59778566 | +.760266 | +.691093 | .449256 ≤ .798627 | .012303 ≤ .021870 | .3283759 | u1 face |
| u1 uniform n3 (num) | 3,u1 | 5.83773045 | 3.59778566 | +2.015083 | +1.945910 | .106464 ≤ .798627 | .002915 ≤ .021870 | .7466483 | u1 face |
| *crystal n2 s=.7 OUTSIDE* | 2,.7 | 2.48172787 | 2.34027416 | −.004813 | −.112819 | .912832 > .863927 | .087907 > .083197 | .0707269 | certified global outside **FAIL** |
| *s=1 n2 code10 OUTSIDE* | 2,1 | 2.30258509 | 2.30258509 | −.143912 | −.291962 | 1 > .865964 | .1 > .086596 | 0 | s=1 crystal **FAIL** |

Observations:
- **All window candidates pass all entropy/H2/qx/norm/TRMI(1/16)/TRMI(β0)
  checks.** u1 hyperplane is tightest: `H−17/16L≈+.069173`,
  `H−floor23=0` equality, `q_x=.745251≤m^{1/16}=.798627` (~6.7% margin),
  `norm²=.020408≤m^{17/16}=.021870` (~6.7% margin).
- **H deformation at s=.6:** `p_H` exact boundary KKT strict SOSC, non-global;
  `H=H2=ln49` equality in both H and H2 floors; entropy gaps pass
  (`H−17/16L≈+.1383`, `q_x=.698324`, `norm²=.020408`). It also passes
  TRMI(1/16) and TRMI(β0) but **fails TRMI(1/8)** (ratio .11694495). Thus
  entropy gap alone is not a substitute for global-minimality/TRMI(1/8).
- Outside-window crystal s=.7 fails H gap (`−.004813`), H floor, H2 gap,
  qx/norm bounds, and TRMI(1/16); s=1 code10 fails all and TRMI=0. Window and
  global structure are essential.
- Exact rows use rigorous interval arithmetic; u1 face p1,p2,p1⊗p2,uniform
  rows are numeric from phase-5 data. All boolean flags are generated in
  `entropy_gap.table`; `H_floor⇒Hgap⇒TRMI(1/16)`, `H_floor⇒TRMI(β0)`,
  `qx⇔norm⇔H2` equivalences, and `u1 norm floor⇒H floor` all pass.

---

## 3. Phase-8 member claim audit

- **w1 `entropy_floor_candidate.json`:** rows hold on window candidates
  (equality at u1 hyperplane and H deformation); outside rows fail; note
  explicitly unproved. Consistent.
- **w1 `entropy_gap_table.json`:** tightest H gap `.069173` and tightest H2
  gap at u1 hyperplane; `c_required=lnθ/16=.074953868`; all window rows pass
  `17/16`, H2 floor, `2/3` floor; matches our table.
- **w1 `known_ratio_table.json`:** min known window ratio `.093411091947` at
  u1 hyperplane; all candidate betas below `.0934` not refuted by known
  points; 1/8 refuted. Consistent.
- **w2 `01_face_entropy_search.json`:** numeric face sampling n1 7 vertices,
  n2 400 LP points, n3 357 points; **zero violations** of H/H2/norm/qx floors;
  max norm/qx ratio `.933165<1` at n3 hyperplane; no violation; evidence only.
- **w4 `entropy_gap_table.json`:** extends table (u1 points, refined s=.56–.60,
  n4 p2⊗p2 u1, etc.); all window rows pass entropy/norm/qx bounds; consistent.
- **w4 `ph_artifact_check.json` and `global_search_n3.log` — CORRECTION to
  earlier phase-7 note:** w4's earlier `global_search.log` at s=.5552,.5560
  reported p_H tied with global m. The new checks show `p1⊗p2` (a fixed u1
  face point) has **strictly lower energy than p_H for every s>u1 tested**
  (`pH_minus_product>0` all rows), and refined global search logs have
  `pHtie=False` throughout (e.g. s=.5552 global m=.0273917130 < p_H
  .0273934186; s=.5560 .0274161659 < .0274236578). Thus the earlier p_H tie
  was a local/FISTA artifact; **p_H is not a global minimizer for s>u1**.
  This is consistent with lead's warning and corrects our phase-7 audit note.
- **w3 late outputs:** `01_entropy_gap_checks.json`: 14 rows, all six window failure lists empty; min H/H2 gap17 margins `.069173`, H/H2 floor equality; consistent. `02_face_n1_exact.json`: 7 n=1 u1-face vertices, max norm² `.230851≤.273276`, min H `1.527638>1.297273`, H/H2 floor/gap hold; no violation.
- **w4 `global_search_n3.json`:** numeric multi-start FISTA rows all `pH_is_global_tie=False`; p1⊗p2 beats p_H for s>u1; explicitly not a global certificate. Confirms the correction above.
- **No entropy-gap proof and no new certified-global violation found** in
  phase-8 member artifacts at run time. All conditional statements remain
  conditional on unproved entropy-gap/TRMI lemmas.

---

## 4. Positive / negative steps and missing lemma

**Positive (verified):**
- Exact reductions 1–4 with rational-interval constants; equivalences checked
  on all 16 candidate rows.
- 16-row candidate table: all window candidates pass H gap, H2 gap, norm/qx,
  H floor and TRMI(1/16)/TRMI(β0); u1 hyperplane tightest; H deformation
  equality in H/H2 floors (non-global); outside crystal s=.7 and s=1 code fail.
- Member tables/searches consistent; w4 earlier p_H tie corrected
  (p1⊗p2 lower energy for s>u1).

**Negative / open:**
- **No proof** of `H≥(17/16)L_n` or `H≥(2/3)n ln7` for all window global
  minimizers; no proof of `‖p‖²≤7^{−2n/3}` on entire u1 face. The u1
  hyperplane sharply attains both H and H2 floors; any proof must allow
  equality and use global structure.
- Nonlinear u1 face points beyond sampled points not classified; linear K⊥
  polynomial method (phase 7) gives dimK≤n/3 and ratio≥beta0 only for linear
  Fourier support. Whether a nonlinear face point can lower H below floor is
  open; no counterexample found (w2 400/357 points zero violations).
- H deformation shows entropy gaps hold on a non-global KKT/SOSC point at
  s=.6 while TRMI(1/8) fails; entropy gaps imply only TRMI(1/16)/TRMI(β0), not
  TRMI(1/8). No global-minimizer violation of H gap/floor found.
- Conditional Theta upper bound via H gap: beta=1/16 gives
  `Theta≤3.3141480544` (phase-7 w1 integration) **if H_gap proved**; H floor
  gives beta0=`3.31277934` conditional. Both conditional; corridor unchanged
  `3.2588407547461085≤Theta≤3.3176672073940954`.
- Global optimality n=2 s<1, n=3 p*/continuation, n=4 open; K1 n=2 gap .52746%.
  No finite-only Theta claim; EOH out of scope.

**Cleanest missing lemma:** prove `H(p)≥(17/16)L_n` for all global minimizers
on the window (weaker than H floor), or the stronger `H(p)≥(2/3)n ln7` / u1
face norm floor; then TRMI(1/16) (resp. β0) and conditional Theta<theta follow.
All known candidates satisfy them, with equality at the u1 hyperplane.

---

## 5. Provenance

Read-only: phase-8 `PHASE8_BRIEF.md`, `PHASE7_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`, `W6_C1.md`; phase-5/6/7 w5 reports and data; phase-5 w1
`u1_face_search.json`; phase-8 w1 outputs (`entropy_floor_candidate`,
`entropy_gap_table`, `known_ratio_table`), w2 `01_face_entropy_search.json`,
w4 outputs (`entropy_gap_table`, `ph_artifact_check`, `global_search_n3.log`,
`entropy_gap_table.log`). Outside files read-only; no writes outside this
member dir; no git/installs/network/pycache.
