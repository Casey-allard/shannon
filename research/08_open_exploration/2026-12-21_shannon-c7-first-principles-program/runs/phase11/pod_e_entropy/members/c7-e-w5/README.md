# c7-e-w5 — Phase 11: Gibbs-coupling binary-entropy target — REFUTED by uniform global minimizers

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-100` (phase 11).
**Harness status:** `PASS`, **7/7 checks** (`outputs/ptc_phase11_report.json/.txt`).
**Status:** `partial` — target `M_bin(p)=Σp_x h_bin(p_x/m)−nΛ_n ln(1/s) ≥ c n>0`
is **REFUTED for every c>0** by exact uniform global minimizers at s=u1
(n≥2), and by p1^4 at n=4. Row-entropy refinement inequality is valid but
too weak; true H−L/TRMI remains positive at uniform points. Positive margins
verified for other nonuniform candidates. No unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables and command

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase11_harness}.py`,
`outputs/ptc_phase11_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase11_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. All writes inside this member dir.

---

## 1. Definitions and u1-hyperplane verification (stored exact p_H)

`h_bin(t)=−t ln t−(1−t)ln(1−t)`; `h1(t)=−t ln t`. `r_x=p_x/m_n`;
`M_bin(p)=Σ_x p_x h_bin(r_x)−nΛ_n ln(1/s)`; `c_p=M_bin/n`;
`M_h1(p)=Σ_x p_x h1(r_x)−nΛ_n ln(1/s)`.

At u1 hyperplane: stored exact `p_H=1/49` on the 49-state
`H={x0+2x1+3x2=0}`, `m=θ^{-3}`, `r=p_x/m=θ^3/49=.74525068` for all support
states. Rigorous intervals (`phase11_harness.py`):
`Σp h_bin(r)=[.56749271,.56749306]` (~.56749291);
`Σp h1(r)=[.21912916,.21912951]` (~.21912951);
`nΛ ln(1/u1)=E ln(1/u1)=[.45003683,.45003727]` (~.45003705) with
`E=nΛ=6u1³/(1+2u1³)=.76424796`, `ln(1/u1)=.588862606`;
`nΔ=H−L=ln49−3lnθ=[.29403425,.29403466]` (~.29403464).
- Binary margin `M_bin=[+.11745489,+.11745661]≈+.11745586>0`;
  `c_p=.03915195`; `β_p=c_p/lnθ=.0326464`.
- `h1` margin `M_h1=.21912951−.45003705=−.23090754<0` — **h1 fails** at this
  global minimizer. `h1` is not a lower bound on row entropy; binary h is
  the target. (Our earlier phase-10/11 exploratory note that "h1 fails" is
  confirmed; the main target with binary h was still initially checked.)

---

## 2. Uniform refutation [INDEPENDENTLY VERIFIED]

At s=u1, uniform `p_x=7^{-n}` lies in `P_n=kerR_n∩Δ` (Fourier support `{0}`,
allowed), hence is an **exact global minimizer** with `m=θ^{-n}`. Then
`r=p/m=(θ/7)^n`, `Λ=2u1/(1+2u1)=.5260475418`, and
`M_bin(n)=h_bin(r_n)−nΛ ln(1/u1)`, `c_p=M_bin/n → −Λ ln(1/u1)=−.3097697262`.

Independent computation (uniform formula plus exact p intervals, and direct
numeric `add_numeric_row`) reproduces w2/w4:

| n | r=(θ/7)^n | Σp h_bin(r)=h_bin(r) | nΛ ln(1/u1) | **M_bin** | c_p=M/n | H−L (positive) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .47395246 | .69178962 | .30976973 | **+.382019891** | +.38201989 | .746648261 |
| 2 | .22463093 | .53270700 | .61953945 | **−.086832451** | −.04341623 | 1.493296523 |
| 3 | .10646438 | .33905882 | .92930918 | **−.590250355** | −.19675012 | 2.239944784 |
| 4 | .05045906 | .19986469 | 1.23907890 | **−1.039214211** | −.25980355 | 2.986593046 |

- n≥2 uniform global minimizers have `M_bin<0`; therefore
  `M_bin≥c n>0` is **false for every c>0** (not merely unproved).
- n1 uniform is positive `+.382019891`; asymptotically `c_p→−.3095`.
- Also `p1^4` at n=4 (product of global p1 vertices at u1, exact kernel point):
  `M_bin=−.022906638`, `c_p=−.005726659`, `H−L=1.313503589>0`; this is a
  **nonuniform** second family refuting the target.
- **Not a refutation of true H−L/TRMI:** uniform `H−L=n ln(7/θ)=n ln(1+2u1)=
  .7466482615 n>0` (n2 1.4932965, n3 2.2399448, n4 2.9865930). `M_bin` is
  only the binary row-refinement lower bound; actual `H(Y|X)` is larger
  (e.g. uniform n3 `H(Y|X)=H−L+E ln(1/u)=2.2399448+.9293092=3.1692540`
  while `M_bin=−.5902504`). True H−L/TRMI status unchanged; w2/w4 refute
  only the row-entropy sufficient target.

---

## 3. Positive nonuniform margins (still valid)

`M_bin>0` and `H−L≥M_bin` for all other stored candidates tested (exact
rational rows with intervals; numeric u1 face rows from phase-5 p1 formula/p2):

| candidate | M_bin | c_p=M/n | β_p=c_p/lnθ | H−L |
| :--- | ---: | ---: | ---: | ---: |
| Hdef s=.6 | .14996621 | .04998874 | .0416829 | .35907207 |
| S62 s=.6 | .24783612 | .08261204 | .0688857 | .41903631 |
| S65 s=.6 | positive (report) | | | |
| p* s=.6 | .20110129 | .06703376 | .0558958 | .48837061 |
| u1 hyperplane | .11745586 | .03915195 | .0326464 | .29403464 |
| u1 p1 | +.38201989 | +.38201989 | .3185458 | .74664826 |
| u1 p2 | .26373303 | .13186651 | .1099564 | .44801049 |
| u1 p1⊗p1 | positive (report) | | | |
| u1 p1⊗p2 | positive (report) | | | |
| u1 p1³ | positive (report) | | | |
| n4 p2⊗p2 s=.6 | positive (report) | | | |
| n1 BranchA s=.6, u1 p2 etc. | positive (report) | | | |

- **Positive list** excludes known failures `u1_uniform_n2/n3/n4`, `u1_p1^4_n4`.
- Minimum positive `M_bin` among listed is u1 hyperplane `.11745586`
  (`c_p=.03915195`); S62 has larger `c_p=.08261204`; p* `.06703376`.
- Target implication (for any candidate where M>0): if `M_bin(p)≥c n`, then
  `H−L≥M≥c n`, so `Δ≥c`; `I_q/n≤lnθ` gives
  `β I_q/n=(c/lnθ)(I_q/n)≤c≤Δ`, i.e. TRMI(β) with β=c/lnθ>0; Phase-7
  conditional integration gives Θ<θ. At hyperplane c=.03915195 yields
  β=.0326464 (<1/16; threshold c for β=1/16 is lnθ/16=.074953867). Any
  universal c>0 suffices for strict conditional Θ<θ, but target is refuted
  as a universal positive statement by uniform n≥2/p1^4. No unconditional Θ claim.

---

## 4. Row-entropy refinement and KKT audit

At stationary/global p: `K_xy=p_yW_xy/m`, row sums 1 on support,
`K_xx=r_x=p_x/m`. Merging all y≠x in row K_x gives binary `(r_x,1−r_x)`;
entropy is nondecreasing under refinement, so `H(K_x)≥h_bin(r_x)`;
therefore `H(Y|X)=Σp_x H(K_x)≥Σp_x h_bin(r_x)`.
Identity `H(Y|X)=H(p)−L_n+nΛ_n ln(1/s)` gives
`H−L_n=H(Y|X)−nΛ_n ln(1/s)≥M_bin(p)`.
Verified numerically on exact rows (Hdef,S62,S65,p*,n2S20,n1BranchA) and
u1 hyperplane: row sums10 error<1e-9, H_Y|X≥Σp h_bin; e.g. hyperplane actual
`H(Y|X)=.74407168` vs weighted h `.56749291` (gap .17657877). The inequality
is valid but loose; uniform/h1 failures show it cannot prove universal
positive gap as a lower bound.

---

## 5. Phase-11 member claim audit (including cap-aware φ failure)

- w1 `uniform_u1_margin.json`; w2 `01_gibbs_entropy.json`,
  `02_uniform_refutation.json`; w4 `M_counterexamples.json`/`M_table.json`:
  uniform n≥2 M_bin negative, p1^4 negative; our independent table matches
  values to ~1e-9 (w2/w4 expected n2 −.086832451, n3 −.590250355,
  n4 −1.039214211, n1 +.382019891; p1^4 −.022906638).
- w3 `01_gibbs_entropy_margins.json`/`02_binary_bound_refutation.json`:
  consistent uniform refutation and positive nonuniform margins; no
  unconditional proof fragment.
- w3 `03_phi_row_bound.json` — **cap-aware φ row bound still fails:**
  `φ_s(r)=h_bin(r)` if `r≥1−s`, else
  `−rln r−sln s−(1−r−s)ln(1−r−s)`; `Ψ=Σp φ_s(r)−nΛln(1/s)`.
  It revives uniform n2 (`Ψ=.376014221,c=.188007110`), n3
  (`Ψ=.002639449,c=.000879816`); but uniform n4 u1 `Ψ=−.394651<0` and
  H×H n6 `Ψ=−.213077<0`; so `Ψ≥c n` is also false on global minimizers.
  Cap-aware strengthening does not rescue universal positivity.
- No new global counterexample to true H−L/TRMI or to any entropy floor
  stronger than the refuted M_bin/φ targets; corridor unchanged; no
  finite-only Θ claim; EOH out of scope.

---

## 6. Provenance

Read-only: phase-11 brief, PHASE10 synthesis; phase-5 w1 p1/p2/n2_minimizers;
phase-0 pstar/W6; phase-10 w5 report; phase-11 w1–w4 outputs (`uniform_u1_margin`,
`01_gibbs_entropy`, `02_uniform_refutation`, `01_gibbs_entropy_margins`,
`02_binary_bound_refutation`, `03_phi_row_bound`, `M_counterexamples`,
`M_table`). All outside files read-only; writes only in this member dir.
