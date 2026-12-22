# c7-e-w2 — Phase 54: independent φ/g evaluator, candidate feasibility, crystal G margins, LP αβ optimization

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-230`) |
| Target | independent φ/g evaluator; exhaustive known-crystal evaluation; LP optimize αβ on dense constraints g(C)≤φ(C); report feasibility/margins/crystals |
| Status | **candidate `(α,β)=(-.8025,2.4934)` feasible on dense grids; all 14 known crystals have G<Rphi (positive margins); no bound reaching/exceeding Rphi.** LP max-min-G optimum ≈`(-.96027,2.69974)` (feasible adjustment) gives min G `.152488` at n3; candidate min G `.151266` at n3; n9 candidate G `.409826` (matches lead `.409867` within α rounding), margin `.019857`, below actual Rphi `.429683` and above R2 `.261451`. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_phi_lp.py`, `outputs/01_phi_lp.json` |

---

## 0. φ(C) evaluator and candidate feasibility

`φ(C)=min_m,k H(q)` two-level formula; implemented high-accuracy with
support m=2..7, k=1..m−1, `Δ=sqrt((C−1/m)m/(k(m−k)))`, `a=1/m−(k/m)Δ`,
`b=a+Δ`; endpoints φ(1/7)=ln7, φ(1)=0. Checked φ≥−lnC (Rényi bound).

Candidate `g(C)=α(−lnC)+β(1−C)`, **α=−0.8025, β=2.4934**:
- dense grid 20,046 points including breakpoints 1/m and near endpoints;
  min margin `φ−g = 0.0` at C=1; no negative margin (feasible_grid true).
- independent 200,001-point grid: min margin **0.0 at C=1**, no violation.
- Interior margin positive; near C→1 margin→0 because φ decays
  superlinearly while g has finite slope α+β=1.6909. Rigorous pointwise
  proof is still **numerical dense-grid evidence**, not an analytic proof.

## 1. Known-crystal G and margins for candidate αβ

`Elog_i=Σ E[−ln C_i]=R2+target`, `S_i=Σ(1−EC_i)`,
`G=α Elog_i+β S_i−target`. Candidate table (all G>0, G<Rphi):

| crystal | R2 | R_phi | target | G | Rphi−G |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n3 line | .081251 | .152491 | — | .151266 | .001225 |
| n6 Rphi-min | .171955 | .296847 | — | .293383 | .003464 |
| n6 R2-min | .021955 | .327422 | — | .288054 | .039368 |
| n6 K* | .030747 | .328195 | — | .281680 | .046514 |
| n6 leadK | .190253 | .328820 | — | .270103 | .058717 |
| n9 C1 Rphi-min | .261451 | .429683 | 1.708460 | **.409826** | **.019857** |
| n9best R2-min | .006291 | .516432 | — | .423940 | .092492 |
| n12 D141 bestorder | .341589 | .569253 | 2.244910 | .532043 | .037210 |
| n12 D171 negR2 witness | −.091654 | .631184 | — | .456027 | .175157 |
| n12 D149 negR2 witness | −.012315 | .658238 | — | .528418 | .129820 |
| n15 D141⊕line record | .422840 | .721744 | — | .683309 | .038435 |
| n18 C1² record | .522903 | .859366 | — | .819652 | .039714 |
| n21 old C1²⊕line | .604154 | 1.011856 | — | .970918 | .040938 |
| n21 new D141⊕C1 | .603041 | .998936 | — | .941869 | .057067 |

- **Candidate matches lead n9 G `.409867` to α rounding** (`-.8025` vs
  more precise LP α gives .4098–.4099); G n9 `.409826` < Rphi `.429683` and
  > R2 `.261451`. It does **not** improve the n9 bound over Rphi.
- Min candidate G = `.151266` at n3 line; min margin `.001225` at n3
  line. All G positive; **no G exceeds Rphi** (impossible if g≤φ; margins
  all positive, as required).
- D171/D149 negative-R2 witnesses still have positive G and positive
  margins; their negative R2 only affects R2, not G.

## 2. LP over α,β on dense C constraints `g(C)≤φ(C)`

- **Max worst pointwise margin:** LP on grid gives α≈1, β≈0,
  margin≈1.1e−8≈0; true supremum0 due C=1 row `g(1)=0=φ(1)`. `g=−lnC`
  is the Rényi lower bound, feasible.
- **Feasible region:** no finite upper bound on α+β from grid alone
  (LP unbounded; near C=1 φ−g→0 for any finite slope); box extremes
  depend on imposed bounds and are not meaningful. Candidate is interior
  aside from C=1 contact.
- **Maximize min_i G_i over 14 known crystals** with pointwise
  constraints on a 50,001-point grid:
  - Raw LP optimum `α=-.960587711, β=2.700155531`, z=`.152490690526`;
    independent 200k-grid check found tiny violation `−7.8e−8` at
    C≈.58762 (solver tolerance), so raw value not strictly feasible.
  - **Feasible adjusted** `α=-.960271536, β=2.699742020`, a 0.002 step
    toward known feasible candidate → 200k-grid min margin **0.0 at C=1**,
    no violation; min G **`.152488241`** at n3 line; n9 G `.405153`
    (lower than candidate `.409826`); margins all positive (min margin
    `2.42e−6` at n3).
  - Thus max-min-G favors n3-line equality (near `Rphi_n3=.152490663`),
    not n9; candidate αβ is slightly suboptimal for min G but gives a
    larger n9 G than the min-G optimum.
- **No valid `g≤φ` can give G>Rphi** because `G=ΣE g(C_i)−target ≤
  ΣE φ(C_i)−target = Rphi` pointwise. Search for such a bound is
  mathematically impossible under validity; only smaller positive G
  (weaker than actual Rphi) obtained. Candidate does not close toward
  proving Rphi≤0 or all-n positivity; no lower bound beyond pointwise
  g≤φ is proved analytically.

## 3. Coverage / limits

- φ/g evaluator dense grids up to200,001 C points; candidate feasibility
  numerical, not analytic/interval proof; LP solved on 20k/50k grids;
  crystal list 14 known minimizers/records (n3–n21 plus negative-R2
  witnesses); D171/D149 EC loaded/recomputed; n12 D141 EC from Phase47.
- No analytic proof of `φ−g≥0` for all C; no rigorous interval
  certificate; no proof g gives uniform positive margin (margin→0 at C=1);
  max-min-G LP subject to feasibility tolerance; no all-n theorem; no
  Rphi≤0 or improvement; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase54/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_phi_lp.py
```

| file | content |
| :--- | :--- |
| `scripts/01_phi_lp.py` → `outputs/01_phi_lp.json` | φ/g evaluator; candidate feasibility dense grids; 14-crystal EC/target/G/margins; LP max worst margin, region extremes, max-min-G and feasible adjusted values |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- **Candidate α=-.8025,β=2.4934 feasible numerically** (dense min margin0
  at C=1); n9 G `.409826` (lead `.409867` rounding), margin `.019857`,
  below Rphi `.429683`; no G>Rphi for any valid g; all crystal margins
  positive; min G `.151266` n3; D171/D149 still G>0.
- **LP max-min-G feasible adjusted** α=-.960271536,β=2.699742020, min G
  `.152488` at n3; n9 G `.405153`; raw LP optimum had −7.8e−8 dense
  violation; candidate better for n9 but slightly worse minG.
- No analytic proof, no rigorous interval certificate, no uniform margin
  (zero at C=1), no Rphi≤0/drop, no unconditional Theta claim; EOH out of
  scope; corridor unchanged.
