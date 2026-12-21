# c7-e-w5 — Phase 23: independent `R_J/B2/R2` evaluator on `P2`; membership/KKT/vertex audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-138` (phase 23).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase23_report.json/.txt`).
**Status:** `partial` — independent evaluator matches known n2 values; P2
membership/KKT and known vertex ranks verified. **p2** is the lowest tested
n2 u1 point: `R_J=.2346965315`, `B2=.2261146690`, `R2=.3114687463`; p1²
`R_J=.40999981`, `B2=.38905688`, `R2=.52792605`, `R_phi=.65591386`; uniform
n2 `R_J=R2=1.40719882`, `B2=1.06024939`; S20 s=.6 `R_J=.19338871`,
`B2=.18977042`. w1–w4 minima/slopes/segments/vertices consistent; **no
negative or below-p2 point found; no exact/interval/SOS global certificate
was produced** (all searches numeric/lab, vertex lists nonexhaustive). No
unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase23_harness}.py`,
`outputs/ptc_phase23_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase23_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: sequential `q_i`, `C_i=Σq_i²`, `E C_i`, `z_i=1−E C_i`;
`target=μln(1/s)=nΛln(1/s)`; `R_J=Σ−ln(E C_i)−target`;
`B2=Σ(z_i+z_i²/2)−target ≤ R_J ≤ R2=ΣE[−ln C_i]−target ≤ R_phi ≤ H−L`.

---

## 1. Independently evaluated values (all bounds positive)

| candidate | n,s | E C | Var C | R_J | B2 | R2 | R_phi |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| p1 | 1,u1 | [.709737] | [.0513769] | .204999903 | **.194528442** | .263963026 | .327956932 |
| **p1²** | 2,u1 | [.709737,.709737] | [.0513769,.0513769] | **.409999807** | **.389056883** | .527926052 | .655913864 |
| **p2** | 2,u1 | [.739722,.850667] | [.0421436,.0369240] | **.234696531** | **.226114669** | .311468746 | .431685351 |
| uniform n1 | 1,u1 | [.362994] | [0] | .703599411 | .530124693 | .703599411 | .739932891 |
| **uniform n2** | 2,u1 | [.362994,.362994] | [0,0] | **1.407198822** | **1.060249386** | 1.407198822 | 1.479865782 |
| S20 | 2,s=.6 | [.803039,.880569] | [.0444008,.0318235] | .193388709 | **.189770421** | .262097522 | .359222727 |

- **p2:** `R_J=.2346965315`, `B2=.2261146690`, `R2=.3114687463`; covariance
  matrix `[[.0421436,−.0117576],[−.0117576,.0369240]]`; support21.
- **p1²:** `R_J=.409999807`, `B2=.389056883` (=2×p1 B2 .194528442),
  `R2=.527926052`, `R_phi=.655913864`.
- **uniform n2:** `R_J=R2=1.40719882` (EC constant; Var=0);
  `B2=1.060249386` (=2×.530124693).
- **S20 s=.6:** `R_J=.193388709`, `B2=.189770421` (not in u1 P2).
- All rows satisfy `B2≤R_J≤R2≤R_phi`; no negative and no n2 u1 point below
  p2 among these (uniform much larger).

---

## 2. P2 membership, KKT and vertex checks (independent)

`P2=ker R_2∩Δ` at s=u1; `m=θ^{-2}=.090851972282`.
- `p2,p1²,uniform n2`: energy `p^T W p=θ^{-2}` (errors <1e−15);
  `Wp=θ^{-2}` on support and `≥θ^{-2}` off support (KKT residual <1e−9);
  forbidden Fourier mass fraction ≈0 (p2 ~1e−29, p1² ~2e−32, uniform ~2e−33).
- Box-character matrix `V_full` rows `B²\{0}` (24 rows) ×49 states has
  **rank 24** ⇒ kernel dim `49−24=25`, affine dim `49−24−1=24`.
- Vertex criterion `rank E_S=T` (E_S rows B² incl 0; columns support):
  **p2 support T=21, rankE=21, rankV=20, min sv=2.141 → vertex (nonlinear)**;
  **p1² T=25, rankE=25, rankV=24 → vertex**;
  **uniform T=49, rankE=25<49 → not a vertex**.
  (Ranks numeric SVD; clear separation; exact algebraic p2 values in Q(u1)
  from phase-12 w1 not rederived here.)

---

## 3. Phase-23 member claim audit

- **w1 `wider_rj_search.json`:** n2 17 starts min at p2 `.2346965315`;
  n3 1200 mixtures/200 dirs min H `.0812512111`; products `p1^4=.81999961`,
  `p2^2=.46939306`, `S20^2=.38677742`, `p1^2xp2=.64469634`,
  `HxH=.16250242`, `H^3=.24375363` match. No negative/below-p2; numeric.
- **w2 `01_p2_opt.json`:** 340 points incl SLSQP/Powell; `any_RJ_le_0=False`,
  `any_B2_le_0=False`, `below_p2_RJ=False`, `below_p2_B2=False`;
  min R_J `.2346965315`, min B2 `.2261146694` at p2; S20 check `.193388709/
  .189770421`; slopes at p2 in directions uniform,p1²,LP0-2 all positive
  (~1.10–1.56 R_J, 1.02–1.43 B2). Numeric only.
- **w3 `01_P2_structure.json`:** fixed values p2/p1²/uniform match;
  random vertices all above; 199 segments reported concave-like (midpoint
  above average; no interior minimum found); p2–uniform targeted segment
  increases from p2. Heuristic, not a proof.
- **w4 `p2_scan.json`:** 150 random LP vertices; min at `LPvertex108` equals
  p2 `.2346965315/.2261146694`; mixtures min R_J `.55902738`; rays min
  `.24425550 > p2`; base matches; note explicitly "numeric/lab; LP vertices
  random-objective sample, not exhaustive; no interval/SOS certificate."
- **No exact/analytic proof** that `min_{P2}R_J=R_J(p2)` or
  `min B2=B2(p2)`; no interval/SOS/rational global certificate; vertex list
  not exhaustive; no negative/counterexample; n2 positivity does not lift
  automatically to n≥3. No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 4. Provenance

Read-only: phase-23 brief, PHASE22 synthesis; phase-5 w1 n2_minimizers;
phase-0 pstar/W6; phase-23 w1 `wider_rj_search`, w2 `01_p2_opt`, w3
`01_P2_structure`, w4 `p2_scan`. Writes only in this member dir.
