# c7-e-w5 — Phase 25: independent slice evaluator; slices are NOT face points at H, p2, H×H

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-144` (phase 25).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase25_report.json/.txt`).
**Status:** `partial` — independent parent `R_J/R2/R_phi` evaluator matches
known values; independent first-coordinate slice evaluator tests face
membership (energy/KKT/Fourier) and computes chain/amortized gaps.
**Products/uniform slices are face; H, p2, H×H and s=.6 candidate slices are
NOT face.** H u1 tight point has 0/7 face slices (uniform affine lines,
energy `.142857>θ^-2=.090852`, diagonal q with own-m R_J=R2=0); p2 0/7 face;
H×H 0/7 face. No all-n induction/amortized potential proved; no counterexample
to parent positivity; no invalid support-`E L`; no unconditional Θ; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase25_harness}.py`,
`outputs/ptc_phase25_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase25_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: slice `p_a(z)=p(a,z)/w_a`, `w_a=Σ_zp(a,z)`; face test `P_{n−1}`
at u1: energy `p_a^T W^{⊗(n−1)}p_a=θ^{−(n−1)}`, `W p_a=θ^{−(n−1)}` on
support and `≥` off support, forbidden Fourier mass ≈0. Slice own-m
`m_slice=energy` is used when evaluating its q/R_J/R2 (nonface slices are
not normalized by `θ^{−(n−1)}`).

---

## 1. Parent values verified (within 3e−6)

H n3 `R_J=R2=.0812512111`, `R_phi=.15249066`; H×H `.162502422=2H`.
p2 `.2346965315/.311468746/.431685351`; p1² `.409999807/.527926052/
.655913864`; uniform n2 `R_J=R2=1.407198822`; p1³ `.614999710`; p1⊗p2
`.439696435`; uniform n3 `2.110798232`; S62 `.210744610`; S65 `.232441664`;
p* `.252733911`; p1 `.204999903`.

---

## 2. Slice face membership (first coordinate, 7 slices per candidate)

| parent | n→n−1 | positive slices | face slices | key finding |
| :--- | :--- | ---: | ---: | :--- |
| p1² | 2→1 | 5 | **5/5** | slices p1 (support5, energy θ^−1) |
| **p2** | 2→1 | 7 | **0/7** | all nonface; a0 support3, energy .447920 vs θ^−1 .301417 (err .146503), R_J .185725,R2 .221635,B2 .177819; a1 R_J≈0; avg slice R_J .120482,R2 .134231 |
| uniform n2 | 2→1 | 7 | **7/7** | slices uniform n1, energy θ^−1 |
| **H u1** | 3→2 | 7 | **0/7** | each slice uniform on 7-point affine line in F7², mass 1/7; energy **.142857 vs θ^−2=.090852** (err .052005); forbidden Fourier frequencies; W restricted diagonal ⇒ own-m q diagonal, **R_J=R2=0**, Λ=0 |
| p1³ | 3→2 | 5 | **5/5** | slices p1² face (support25) |
| p1⊗p2 | 3→2 | 5 | **5/5** | slices p2 face (support21) |
| uniform n3 | 3→2 | 7 | **7/7** | slices uniform n2 face |
| **H×H** | 6→5 | 7 | **0/7** | slices (line-uniform n2)⊗H n3, support343, energy **.003912 vs θ^−5=.002493** (err .001424); nonface |
| S62 s=.6 | 3→2 | 7 | **0/7** | tested against u1 P2, energy/KKT mismatch; nonface |
| S65 s=.6 | 3→2 | 7 | **0/7** | nonface |
| p* s=.6 | 3→2 | 7 | **0/7** | nonface |

- **Tight H point fails naive slices∈face induction**: all H slices are
  nonface affine-line uniforms; their energy exceeds θ^−2 and q is diagonal
  (R_J=R2=0), while parent H has R_J=.08125121.
- p2 (least R_J/B2 in P2) also has all 7 slices nonface; so no immediate
  "slices∈face + induction" at either tight point.
- Products/uniform behave as expected; H×H slices nonface.

---

## 3. Slicing/amortized gaps (parent R_J minus mass-weighted slice R_J, using slice own m)

| parent | parent R_J | avg slice R_J | gap_J | parent R2 | avg slice R2 | gap_R2 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| p1² | .409999807 | .204999903 | **.204999903** (=R_J(p1)) | .527926052 | .263963026 | .263963026 |
| p1³ | .614999710 | .409999807 | **.204999903** (=R_J(p1)) | .79188908 | .52792605 | .26396303 |
| p1⊗p2 | .439696435 | .234696531 | **.204999903** (=R_J(p1)) | .57543177 | .31146875 | .26396303 |
| uniform n3 | 2.110798232 | 1.407198822 | **.703599411** (=R_J(uniform n1)) | 2.110798232 | 1.407198822 | .703599411 |
| H u1 | .081251211 | **0** (line slices R_J=0) | .081251211 | .08125121 | 0 | .08125121 |
| H×H | .162502422 | .081251211 (=H; w2 analytic) | **.081251211** (surplus) | .162502422 | .081251211 | .081251211 |
| p2 | .234696531 | .120481873 | .114214659 | .311468746 | .134231304 | .177237442 |
| S62 s=.6 | .210744610 | .116162356 | .094582254 | .28790137 | .156330019 | .13157136 |
| S65 s=.6 | .232441664 | .126359103 | .106082561 | .315644814 | .173897753 | .141747061 |
| p* s=.6 | .252733911 | .145039359 | .107694551 | .343801065 | .182743488 | .161057576 |

- Products gaps equal the R_J (and R2) of the removed first factor; uniform n3
  gap `.7035994=R_J(uniform n1)`; H×H surplus `.0812512=H R_J`.
- For H, parent R_J `.0812512` is entirely "lost" in nonface slices
  (avg slice R_J=0), so any induction needs a compensation/amortized term;
  no such potential proved. p2/S62 etc gaps positive numerically; slices
  nonface; slicing identity `parent=avg slice+gap` is a tautological numeric
  decomposition here, not an inequality proof.

---

## 4. Phase-25 member audit

- **w2 `01_slicing_decomp.json`:** slice classification matches ours:
  products p1²,p1³,p1⊗p2/uniform all_face True; H,p2,S62,S65,p* all_face
  False; H line slices R_J=R2=0,Λ=0, face_residual `.052005`, is_face False;
  H×H weighted slice R_J `.081251211=H`, surplus `.081251211`; no
  induction failures/counterexample.
- **w4 `slices.json`:** p2 n2 all 7 slices `is_face_u1=False`; slice a0 own-m
  R_J `.18572509,R2 .22163549,B2 .17781937` matches our evaluator; numeric.
- **w3 `01_slices.json`:** rows incl p1 n1 trivial P0 slices energy1 R0;
  no proof/counterexample.
- **No amortized potential/induction theorem**; no counterexample to parent
  R_J/R2/R_phi positivity; no invalid support-`E L`; no unconditional Θ claim;
  corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 5. Provenance

Read-only: phase-25 brief, PHASE24 synthesis; phase-5 w1 n2_minimizers;
phase-0 pstar/W6; phase-25 w1 outputs, w2 `01_slicing_decomp`, w3
`01_slices`, w4 `slices`. Writes only in this member dir.
