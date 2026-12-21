# c7-v-w4 — Phase-8 audit: Pod S entropy-floor / weak-TRMI, u1 face, s>u1, closure/H3

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-91`
Window 2026-12-21 15:51–15:58 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 11 candidates (`S8-01..S8-10`, `ALL8-01`) |
| [submission.md](submission.md) | full phase-8 audit report |
| `scripts/audit_face_dims.py` | independent Fourier constraint rank/dim check n=2,3 |
| `scripts/audit_weak_trmi.py`, `audit_hitting_codes.py`, `audit_face_counterexample.py` etc | copied phase6/7 exact receipts |
| `outputs/` | captured stdout of checks |

## FINAL ANSWER
**No complete proof exists in audited Pod S/phase8 material; no counterexample to entropy
floor/weak-TRMI found.** Corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

- **Entropy floor `H(p)≥(2/3)nln7` and sufficient Rényi-2 collision target
  `∥p∥²≤7^{−2n/3}` for all `p∈P_n=ker R_n∩Δ`: OPEN, unproved, no counterexample.**
  n1 minH1.5276>1.2973; n2 minH2.8465–2.9134>2.5945, max collision .06317<.07468;
  n3 random minH≈4.46>3.8918; n3 hyperplane exact equality H=H2=ln49, ∥p∥²=1/49=7^{−2};
  n4 sampled pass. Samples not proof. n2 has nonuniform support21 vertices; coset mixtures
  no lower entropy; atom/autocorrelation LPs give θ^{−n}>target insufficient.
- **Exact u1 face structure verified:** Fourier zeros on `B^n\{0}`, `B={0,±1,±2}`;
  n2 rank24/kernel25/affine24; n3 rank124/kernel219/affine218. `p_x≤θ^{−n}` ⇒
  `H≥nlnθ` proved (weaker than target).
- **Linear-code uniform subclass sharp:** `k≤n/3`, `H=H2=(n−k)ln7≥(2/3)nln7`, equality at
  direct sums; `R=.093411`; `TRMI(1/16)` proved there; cannot drive ratio→0.
- **s>u1 separate:** known candidates pass `H≥(17/16)L_n` (p*+.2659,S62+.1972,S65+.2282,
  S20+.2148,p_H KKT+.1383); outside s=.7 crystal fails −.004812; p_H non-global s>.6 (tie
  artifact corrected); no certified-global counterexample; global entropy/TRMI open.
- **Conditional chain:** `H≥(17/16)L_n⇒TRMI(1/16)`⇒conditional Θ≤3.3141480544<θ;
  `H≥(2/3)nln7`⇒β0=.081726557>1/16. Unproved; no unconditional Θ bound.
- **H3 unchanged:** universal C open, no upper C; rigorous lower C≥1.444393409 (Paley13),
  C≥1.304518791 (Q cert)>θ(Q)/4; H3 F2(Q)<θ dead.
- Pod S root PHASE8_RESULTS absent at cutoff 15:56–15:57; lead/w1–w5/w5 audit PASS
  discrepancies []; lead n2 H=2.9013456641>target2.5945468654, valid face point, not
  counterexample; no overclaim found. Pod E root corroborates. See `submission.md`.
