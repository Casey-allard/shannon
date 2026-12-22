# c7-v-w5 (Phase 27) — lead n6 crystal verified; NEW R_J-negative n6 face crystal; R2/Rφ positive; actual H−L .58806927; n9 positive; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase27.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — lead n6 hitting-plane crystal verified

- **K/face:** `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; K size49, 48 nonzero
  all hit `{3,4}`; `K∩D6={0}`; `K⊂A6`; `K⊥` size **2401**; uniform p on K⊥
  satisfies `W^{⊗6}p=θ^{-6}1` to residual ≤**6.5e−19** (energy
  m=.0007498995261957682), exact P6 u1 minimizer. Row support D6∩K⊥ size13,
  weight counts `{0:1,4:4,5:8}`, rows13 nonzero neighbors.
- **Values (independent Pod V w1 high precision/w4, Pod E w1/w2/root):**
  Ea=2.01228718898936, target=1.18496067764912; EC
  `[.494144235970949,.826584903128902,.728297466966624,.924794924653616,1,1]`;
  E[−ln C] `[.704927828761115,.242819162841107,.326807437768301,
  .100659721304762,0,0]`; Eφ `[.725259719344566,.253585173595404,
  .428182141758561,.106753693509873,0,0]`.
  **Cfull=.326405868418334, Rfull=−.065347000818146 (negative),
  R_J=.105648766899413, R2=.190253473026168, Rφ=.328820050559285**
  all positive.
- **Actual H−L=.588069270740904 positive** (`ln2401−6lnθ`; H=7.78364059622,
  L=7.19557132548). **The brief's `H−L≈4.47989` is WRONG.** Rfull≤H−L holds;
  negative Rfull kills only the Rfull relaxation, not H−L. Lead hierarchy
  Rfull<R_J<R2<Rφ<H−L.
- **Pod S w1 earlier verify output** giving EC0=.3264/RJ=1.010/R2=1.217/
  Rφ=1.431 is inconsistent with Cfull product and contradicted by Pod S w5's
  own PASS values; wrong/do not use. Pod S w2 plane values below likewise
  inflated/invalid.

## 1. NEW negative-R_J n6 face crystal (R_J positivity FAILS at n6)

- **Pod E w2 647-plane scan** found K `v1=[4,2,1,4,3,0]`,
  `v2=[4,3,1,1,0,2]` (tag random_9858): K size49, hitting true,
  `K∩D6={0}`, K⊥ size2401, P6 `Wp=θ^{-6}1` residual2.2e−19.
  Ea=1.77039155760588, target=1.04251738583028. EC
  `[.734697064095677,.737684887429027,.692842833129666,.958264331862281,1,1]`;
  E[−lnC] `[.308297022422584,.313162605401054,.395942935069864,.055861930911726,0,0]`;
  Eφ `[.435397443186617,.427036505831561,.449034184941200,.059243830343667,0,0]`.
  **Cfull=.335985089359851, Rfull=+.048171111078547 (positive),
  R_J=−.020398119959694 (NEGATIVE), R2=+.030747107974951 (positive),
  Rφ=+.328194578472768 (positive), H−L=.588069270740905>0.**
- **Pod V w4 `audit_n6_hitting_second.out` reproduces** all values. Pod V w2
  direct (`410_random9858_direct.txt`) same EC/R_J `−.020398119959774`, but its
  printed R2/Rφ `−.020398`/21.296 are formula bugs (used −ln mean / wrong φ);
  not used. **Pod S w2 values RJ=.209125/R2=.263106/Rφ=.464594 for same
  Cfull/target are inflated invalid evaluator; discard.**
- **Rfull>R2 here (.048171>.030747)** — valid demonstration Rfull/R2 not
  ordered. Negative R_J kills only the R_J relaxation; R2/Rφ/H−L stay positive.
  No contradiction to Θ bounds; R_J positivity cannot be used as a uniform
  bound; R2/Rφ uniform proof still missing.
- **Scan summary:** any_RJ_le0 **True**; any_R2_le0 **False**; any_Rφ_le0
  **False**; **96/647 Rfull negative**; min Rfull=−.065347000818 (lead);
  min R_J=−.020398119960; min R2=+.021955432225; min Rφ=+.296847404341.
  647 planes from40000 random tries — nonexhaustive, not full classification.
  No R2≤0/Rφ≤0 point found.

## 2. n9 results all positive; nonexhaustive

- `K9=K6⊕<1,2,3>` hitting; K⊥ support117649; m/θ=1;
  Cfull=.1918767702, **Rfull=+.01590421027, R_J=.18689997809,
  R2=.27150468411, Rφ=.48131071351** all positive; H−L=.8821039061; all8 m3
  lines same. Three direct m3-line blocks: Cfull .2031390063,
  Rfull=R_J=R2=.2437536333, Rφ=.4574719889 positive. K6 negative Rfull is
  offset by positive H3 block (+.081251) additively.
- Random69/5000 K6⊕K3 hitting planes: min Rfull=.01590421027, minRJ=.06085309,
  minR2=.10320664, minRφ=.44933807; **0 negative**. 0/3000 general random 3×9
  matrices hit {3,4} (rare; no sample). **No n9 failure found; nonexhaustive.**

## 3. Theory / which bounds fail

- Fourier support of uniform-on-K⊥ is K; K⊂A6 (zero-mode union) ⇒ p∈P6 exact
  u1 Gibbs minimizer with Wp=θ^{-6}1; hitting+`K∩D6={0}` ensures no
  forbidden ±1/±2 frequency. Crystal is a legitimate P6 point, so negative
  R_J/Rfull are genuine **relaxation failures on the face**, not off-face
  artifacts.
- Valid hierarchy R_J≤R2≤Rφ≤H−L; Rfull≤H−L; Rfull/R2/R_J not ordered.
  At lead all ordered; at negative-RJ plane Rfull>R2>R_J. Rfull/RJ negative
  at n6 plane only invalidates those lower-bound relaxations; actual H−L
  .588069 positive. R2/Rφ positive at every tested plane; no uniform proof.
  No Θ bound or finite-only promotion; no Pod T.

## 4. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33; α(Q_H²)=21; m4 exact state; θ(Q), θ-tightness,Θ(C7)
  open. Four bounds were positive at previously tested P_n points; NEW n6
  exceptions Rfull−.065347 and R_J−.020398; R2/Rφ still positive at the
  negative-RJ plane. H u1 Rφ .15249066,R2=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 positive P2 new min .1703205175864; c_H
  .027083737 stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Bellman roots≤1 at c_H; Q baseline w4 vertex
  .159996678354<p2 .161684483225; p2 min sampled P2 R_J/B2;
  n2 polynomial identity≤1.55e−15. No Pod T phase27.
- **Hygiene:** brief H−L value wrong; Pod S w1/w2 n6 inflated values invalid;
  Pod V w2 R2/Rφ formula bug (use w4); 647-plane scan nonexhaustive; n9
  general unsampled; binary npys prior flagged; no npy from me; root E/S
  absent at poll; no pycache from me. **No complete proof; no corridor
  movement.**
