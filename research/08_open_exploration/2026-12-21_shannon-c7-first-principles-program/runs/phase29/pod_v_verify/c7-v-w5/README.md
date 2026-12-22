# c7-v-w5 (Phase 29) — n12 4D hitting P12 crystals; no R2/Rφ≤0 (n12 minima R2 +.05270254, Rφ +.61607142); R_J/Rfull negative only relaxations; H−L 1.17613854; alpha record

**No complete proof or R2/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase29.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — no R2≤0/Rφ≤0 at n12

- **Geometry/identity:** 4D `K≤F7^12` hitting `{3,4}` has K size2401,
  nonzero2400, `K∩{0,±1,±2}^12={0}`, K⊂A12; uniform p on K⊥ size
  `7^8=5,764,801` is an exact P12 u1 minimizer (`W^{⊗12}p=θ^{-12}1`).
  `D=K⊥∩{0,±1}^12`, `W_d=u1^wt`, `Z=ΣW_d`, row `K_x(x+d)=W_d/Z`
  translation-invariant; D-trie; target=E[a]ln(1/u1);
  `R2=ΣE[−lnC]−target`, `Rφ=ΣEφ(C)−target`;
  **actual H−L=8ln7−12lnθ=1.17613854148181>0**.
- **Direct sums additive (verified Pod E w1/w3/w4, Pod S w5, Pod V w1/w4):**
  - `K6⊕K6`: D169, R2 `.380506946052`, Rφ `.657640101119`,
    R_J `.211297533798`, Rfull `−.130694001636`.
  - `K*⊕K*`: D121, **R2 `.061494215950`, Rφ `.656389156946`**,
    R_J `−.040796239919`, Rfull `+.096342222157`.
  - `K6⊕K*`: D143, R2 `.221000581001`, Rφ `.657014629032`,
    R_J `.085250646940`, Rfull `−.017175889740`.
  - `n9best⊕line`: D117, R2 `.087541969856`, Rφ `.668922237743`;
    `K*+line+line`: D99, R2 `.193249530152`, Rφ `.633175904380`.
  All R2/Rφ positive; tensor additivity matches ≤1e−14.
- **Pod E w2 updated 712 planes (704 greedy attempts) supersedes the earlier
  132-plane/root-E headline:** `any_R2≤0=False`, `any_Rφ≤0=False`,
  `any_RJ≤0=True`, `any_Rfull≤0=True`.
  - **min R2=.06149421594990212** at K*⊕K*.
  - **min Rφ=.616071422755** at greedy_334 (Hcube123, E[a]=3.540783115212,
    Cfull=.114456592833, Rfull=+.082524858096, R_J=.218101080934,
    R2=.278943577140, Rφ=.616071422755).
  - **min Rfull=−.274558079785** at greedy_66 (Hcube171, E[a]=4.277573002496,
    Cfull=.105996976931, R_J=.482522570871, R2=.657937525551,
    Rφ=.982157959791).
- **Pod E w4 shear search (693 evaluated shears / 798 hits; final):**
  `negative_R2=[]`, `negative_Rφ=[]`.
  - **min R2=+.052702540200370684** at `K*+K*_shear312`, basis
    `[[4,2,1,4,3,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0],
    [0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,4,3,1,3,0,2]]`;
    D121, E[a]=3.540783115212, target=2.085034771661,
    Cfull=.112885980272, Rfull=+.096342222157, **R2=+.052702540200**,
    Rφ=+.655616628668.
  - **min Rφ=+.617144435353** at `K6+line+line_shear123`, basis
    `[[1,1,2,4,6,1,0,0,0,0,0,0],[5,3,2,1,5,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]`;
    D99, E[a]=3.298887483828, Cfull=.116104455676, Rfull=+.210673533256,
    R2=.333537474830, Rφ=+.617144435353.
  - Pod E w4 random14 R2 ~.297–.737, Rφ ~.7355–1.0426 positive.
  - Pod S w2 n9best+line shears best R2 `.087541969856`/Rφ `.668922237744`,
    no improvement.
- **Combined n12 tested minima: R2 +.05270254020037 (w4 shear), Rφ
  +.616071422755 (w2), both positive.** n12 is worse than n9 minima
  (`.006290758767/.429682791149`), no crossing. **No R2≤0/Rφ≤0 found;
  coverage nonexhaustive; float64 no exact minima/interval/rational cert.**
- **n12 negative relaxations:** R_J negative at K*⊕K* `−.040796239919`;
  Rfull negative min `−.274558079785` at greedy_66, K6⊕K6 `−.130694001636`,
  K6⊕K* `−.017175889740`, many random/shear. At every tested negative
  R_J/Rfull point **R2 and Rφ remain positive and H−L=1.17613854148181>0**;
  only those lower-bound relaxations fail. No R2/Rφ counterexample; no Θ
  bound; R2/Rφ uniform positivity remains open.

## 1. Theory / hygiene

- 4D hitting K ↔ 400 PG(3,7) projective points /2400 nonzero vectors each
  having some coordinate value ±3 (cover all three F7*/±1 classes);
  equivalently `K∩{0,±1,±2}^12={0}`, K⊂A12; uniform K⊥ exact P12 minimizer.
  Shears lower R2 but tested positive; n9 remains lower. No proof uniform
  R2/Rφ≥cn; no finite-only promotion; no Pod T.
- **Root E18:16:48 is stale/partial:** headline says w2 132 planes/minRφ
  `.633176` and omits w4 shear; actual updated w2 JSON has **712 planes**,
  minRφ **+.616071422755**; final w4 shear has **minR2 +.05270254020037**,
  minRφ+.617144435353, negative lists empty. Root E `.061494/.633176` are
  superseded higher values, still positive. Do not quote root headline as
  final minima.
- Pod S w5 Phase29 early `pass false` pending w1/w2/w4; core n6/n9/n12
  direct sums verified. Pod S w2 shear no improvement. Root S absent at poll.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6/P9/P12; R2/Rφ positive tested incl
  n12; H u1 Rφ .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074;
  K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted;
  Q baseline w4 vertex .159996678354<p2 .161684483225; p2 min sampled P2
  R_J/B2; no npy from me; no pycache. **No complete proof; no corridor
  movement.**
