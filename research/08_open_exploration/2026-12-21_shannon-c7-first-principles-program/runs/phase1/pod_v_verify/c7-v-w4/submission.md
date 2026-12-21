# c7-v-w4 — Phase-1 independent adversarial audit of Pod L and Pod E

**Auditor:** `c7-pod-v/c7-v-w4` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-57`
**Window:** 2026-12-21 13:10–13:50 EST. Write scope: `runs/phase1/pod_v_verify/c7-v-w4/` only.
Machine-readable companion: [`submission.json`](submission.json) — 28 candidates (`L1-01..L1-13`, `E1-01..E1-15`).

## 0. FINAL ANSWER: does any complete proof exist?

**NO.** Neither pod produced a complete proof of `Theta(C7)=theta` or `Theta(C7)<theta`.
Corridor unchanged: `3.2588407547461085 < Theta(C7) <= theta(C7) = 3.3176672073940954`.
Every new all-n statement is either a proved fragment/negative result or an
explicitly unproved candidate; all conditional Theta numbers
(`3.3093664483`, `3.3078383416`, `3.3165633946`) are conditional only.

- **Pod L:** proved new structural fragments — weighted-theta compression ceiling
  `theta_w(G_A)<=theta^m`, perfect-conflict no-go, `m=1` singleton-only equality
  classification, product-code defect tautology, noninteger-weight bound — plus
  exhaustive/computer-assisted finite screens (`m=1`: 1317 families/72 types;
  `m=2`: 83,181 maximal codes, 980 max 10-codes, 3 orbits). **No `(m,A)` with
  `R_m(A)=theta` exists; L* remains open.** New finite target: 8 `m=3` coset-line
  systems with 49-vertex quotient `Q_H`, `theta(Q_H)=theta^3/7`, `alpha=4`;
  `Theta(Q_H)=theta(Q_H)` would give `Theta(C7)=theta`. Unproved.
- **Pod E:** no all-n proof of TRMI(1/8) or EOH(9/20,1/2). New proved universal
  all-n/all-p lemmas (cap-defect KL identity; collision/variance bounds;
  `I_q`–`Lambda` envelope; `I_q/n>=c_I(s)`). Corrected S62/S65 status (TRMI holds,
  EOH fails). **Retracted** a sign-errored non-crystallinity "lemma" (U3);
  non-crystallinity remains OPEN. Certified-global `n=2` crystal points at
  `s>=0.70` refute both inequalities for interval enlargement (outside stated
  windows). Global optimality of `n=2 s<1`, `n=3 p*`, `n>=4` remains open; no
  global counterexample inside the stated windows. **Weighted-C5 is correctly
  labelled NOT A PROOF ROUTE** (PV-CORR-WC5-01) and TRMI/EOH are unaffected;
  mixed-LM affineness is unchanged conditional reformulation.

## 1. Independent reproductions (my code, exact Fractions unless noted)

| check | result | artifact |
|---|---|---|
| TRMI/EOH ratios at exact `n=1 s=3/5`, `n=2 s=3/5`, `n=3 p*`, `n=2` rational points | PASS: n1 `.310747/.689267`; n2 s=3/5 `.163601/.468871`; n3 p* `.145288/.452159` (min; TRMI β=1/8 margin `.020288`, β=1/7 `.002431`; EOH c=.45 margin `.002159`); n3 C1 `.395917720` | `outputs/verify_entropy_points.out` |
| Improved conditional bounds (own scipy brentq/quad) | PASS: TRMI(1/8) `<=3.3093664483149583`; TRMI(1/7) `<=3.30783834159953`; EOH `<=3.3165633946162583` (matches w3; w4 phase0 constant-floor `3.3165802608` is a weaker valid bound) — CONDITIONAL only | `outputs/verify_conditional_improved.out` |
| n=2 S13 crystal outside-window counterexample (exact closed form) | PASS fail both: s=.7 m=289/3001 TRMI `.061471604` EOH `.301899787`; s=.75 m=49/505 `.061631093/.304314502`; s=.8 m=81/829 `.061605458/.306220120` | `outputs/verify_crystal_s13.out` |
| Pod L w3 flat representation `G1=I+u1 A`, rank 5, `c.u_x=theta^{-1/2}` | PASS: eigs `0,0,.753020x2,1.692021x2,2.109916`; rank 5; error `2.2e-16`; `M*` min eig `1.7e-16` | `outputs/verify_flat_rep.out` |
| Pod L w5 tight quotient `H=<(1,2,3)>`: Q_H on Z7² | PASS: `|S|=26`, degree 26, `alpha(Q_H)=4` (HiGHS), `theta(Q_H)=5.21675475278` = `theta^3/7` (diff `4.3e-11`); `(7 theta_Q)^{1/3}=3.3176672074` | `outputs/verify_quotient_tight.out` |
| Pod L w2 systematic witnesses (4,6,n10),(5,7,n12) | PASS box-avoiding (exact 3^L enumeration; 728/2186 nonzero u all good); rates `3.21409585`, `3.11152903` (known D values, no improvement) | `outputs/verify_sys_m4_L6_n10.out`, `verify_sys_m5_L7_n12.out` |
| Pod L m=2 980 max 10-codes / maximal histogram 83181 | confirmed by my phase-0 MILP alpha(C7²)=10 and w4/lead outputs (980; 28/9016/73157/980 sum 83181); orbit/family Burnside counts reported only | `submission.json` L1-06 |
| w3 universal lemmas U0–U2 | derivations re-checked valid; phase-0 28 rows all margins ≥ −2.2e-16; `Delta≥ln(1/q_x)/n≥−ln(1−Λ)/n≥Λ/n`, variance bounds, envelope valid | `submission.json` E1-05 |
| S62/S65 distinction | S62 `3*Delta/Iq=.1272978`, S65 `.1371899` (>1/8; <1/7); EOH `.3405417/.3583618` (<.45); `m_S62=.0287362 > m_pstar=.02843799` ⇒ non-global | `submission.json` E1-03 |

## 2. Verdict table

VF = valid/proved fragment; C = conditional; R = refuted; O = overclaim; P = prior-art; OPEN.

| id | pod | object | verdict |
|---|---|---|---|
| L1-01 | L | weighted-theta compression ceiling `theta_w(G_A)<=theta^m`, `R_m<=theta` | VF (two proofs valid; compression + flat rep verified) |
| L1-02 | L | perfect-conflict no-go (incl. `s<=4`; `theta_w=alpha_w<=alpha_m<theta^m`) | VF |
| L1-03 | L | exact `m=1` classification: `theta_w=theta` iff all 7 singletons; 1317/72/68; 2nd `1+sqrt5` | VF (analytic + computer-assisted; SDP numeric) |
| L1-04 | L | refuted proposed no-go class `{sizes<=alpha_m/2}`; no unconditional exclusion of all m | VF logical |
| L1-05 | L | umbrella equality identity; product-code defect identity tautological | VF (gap open) |
| L1-06 | L | `m=2` exact catalog: 83,181 maximal; 980 codes; 3 orbits; disjoint families | VF computer-assisted (980+hist verified; orbits reported) |
| L1-07 | L | `m=2` θ_w screens: separated-pair merges keep `theta_w≈theta^2`; 10-code merges lower; random/induced below theta | C/finite numerical |
| L1-08 | L | 8 `m=3` coset lines; `Q_H` 49 vertices, `theta=theta^3/7`, `alpha=4`; `Theta(Q_H)=theta(Q_H) => Theta(C7)=theta` | VF conditional reduction (one quotient verified; capacity open) |
| L1-09 | L | w2 systematic linear codes; `D_7(5)` open; R=8 best; set-cover reduction invalid; no improvement | VF / prior-art |
| L1-10 | L | recursive products/re-encoding; noninteger weights bound; fractional/theta weights collapse | VF / finite screen |
| L1-11 | L | w1 random/small systems, induced subsets, exact N=1,2,3; unproved weighted-theta monotonicity conjecture | finite lab; conjecture open |
| L1-12 | L | w4 exact engine/catalog/rational PSD certificates; two weighted-theta formulations agree | VF computer-assisted |
| L1-13 | L | overall L*: no theta-tight system; no all-m impossibility | OPEN (honest negative) |
| E1-01 | E | TRMI(1/8) candidate + non-crystallinity | C/OPEN (no all-n proof; outside-window global failures) |
| E1-02 | E | EOH(9/20,1/2) candidate + non-crystallinity | C/OPEN on window; R as KKT inequality & enlargement |
| E1-03 | E | S62/S65 correction: TRMI holds, EOH fails | VALID correction |
| E1-04 | E | certified-global `n=2` S13 crystal refutes enlargements `s>=.70` | VALID (exact features; global cited Stage-30) |
| E1-05 | E | universal all-n/all-p lemmas U0–U2 + envelope `c_I(s)` | VF |
| E1-06 | E | draft non-crystallinity Lemma U3 (`s_c=.59938`) | REFUTED derivation / retracted in final docs; OPEN |
| E1-07 | E | improved conditional Theta bounds | C (correct arithmetic; hypotheses unproved) |
| E1-08 | E | DNN exact floor `vartheta^{-n}`; no global certification of p*/n2 | VF negative |
| E1-09 | E | n=4 products exact KKT; no nonproduct below p2⊗p2; no global cert | finite lab/C |
| E1-10 | E | copositivity/KKT+SOSC; averaging invalid; tensorization product-stable but can't start | VF negative diagnostics |
| E1-11 | E | w5 PTC harness 15/15 PASS; n=1 interval certificate; n=2 crossing brackets | VALID verification (key values reproduced) |
| E1-12 | E | weighted-C5 labelled NOT A PROOF ROUTE (PV-CORR-WC5-01) | COMPLIANCE confirmed |
| E1-13 | E | mixed-LM affineness unchanged conditional; d=6 prediction prior | P/C (no new phase-1 proof) |
| E1-14 | E | sharp constants/intervals finite data | VALID finite data (conditional sharpness) |
| E1-15 | E | overall Pod E phase-1 verdict | OPEN (honest; no complete proof) |

## 3. Key findings / corrections

1. **Pod L new proved fragments are sound.** The compression proof
   (`W_{v,a}=1_{v in A_a}/sqrt(w_a)`, `Z=W X W^T`) is valid; independent numeric
   check of the flat representation confirms rank 5 and `c.u_x=theta^{-1/2}`.
   Perfect-conflict no-go is valid (`theta_w=alpha_w` for perfect graphs;
   `alpha_w<=alpha_m<theta^m`). `m=1` classification is sound (analytic
   singleton-only argument conditional on the phase-0 unique X*). Product-code
   defect identity is a tautology, as w3 states.
2. **Pod L θ_w-tight ≠ capacity-tight.** Separated-pair merges at `m=2` and the
   8 coset lines at `m=3` achieve `theta_w=theta^m` numerically (within
   `2.3e-7`/SDP), so the weighted-theta screen cannot exclude them. Their
   weighted capacity `R(G_A,w)=theta^m` is open. The 49-vertex quotient `Q_H`
   is the concrete finite target; I independently verified `|S|=26`, `alpha=4`,
   `theta(Q)=theta^3/7` for `H=<(1,2,3)>`. **No proof of `Theta(Q_H)=theta(Q_H)`.**
3. **Pod L w2 no improvement and an honest retraction.** Systematic witnesses
   reproduce only known `D_7(4)=10`, `D_7(5)>=12`; `D_7(5) in {12,13}` open;
   row-type set-cover reduction is invalid (false negatives) and is explicitly
   flagged "must not be cited as upper bounds". Prior-art duplicate of the
   Step-19 linear thread remains.
4. **Pod E corrected S62/S65.** The phase-0/phase-1 summary sentence "both TRMI
   and EOH fail at S62/S65" was wrong for TRMI: S62 ratio `.127298`, S65
   `.137190`, both `>1/8`; only EOH fails (`.340542/.358362`). w2/w1/w5/lead all
   corrected the brief and results.
5. **Pod E non-crystallinity U3 retracted.** Draft proof had a sign error
   (`alpha_n>m1^{-n}` gives `1/alpha_n<m1^n`, not `m1^n<1/alpha_n`); final
   README/RESULTS/LEDGER explicitly retract it. Non-crystallinity on `(u1,1)`
   is a separate OPEN obligation for both TRMI and EOH. Any stale mention of
   U3 as proved must be ignored.
6. **Pod E outside-window global failures.** Exact n=2 S13 crystal formula
   `m=1/(9+4/(1+s)^2)` gives TRMI ratios `.06071–.06163` and EOH `.30190–.30952`
   at `s=.70...95` — both fail for any enlargement containing `s>=.70`.
   Global status is the Stage-30 certified record (cited, not re-run); exact
   features independently reproduced. The stated windows `[u1,3/5]` and
   `[14/25,3/5]` are not refuted. Local branches cross EOH at `s≈.612057`,
   TRMI at `s≈.659499` (outside windows).
7. **Pod E conditional bounds (correct arithmetic, not bounds).**
   TRMI(1/8) -> `Theta<=3.3093664483`; β=1/7 -> `3.3078383416`;
   EOH+non-crystallinity -> `3.3165633946`. All require unproved all-n
   inequalities (and non-crystallinity / global optimality of p*).
8. **Pod E global certification gap.** DNN floor is exactly `vartheta^{-n}` for
   all `n,s>=u1` (proved); gaps 2.58% (n=2) and 3.71% (n=3 p*); Lasserre-2 gap
   3.24%; spectral PSD impossible (W_s has negative eigenvalue at s=.6).
   No global counterexample inside the windows at n=3/4.
9. **Weighted-C5 / mixed-LM compliance.** Pod E root docs correctly carry
   "Weighted-C5 strict gap is NOT a proved route to Theta(C7)<theta (PV-CORR-WC5-01);
   TRMI/EOH unaffected." Mixed-LM affineness remains conditional on unproved
   discrete convexity (L); d=6 `alpha(C7^6)>=1121` prediction is prior phase-0
   material, not a proved bound and not new phase-1 content.

## 4. Prior art
- Pod L w2 = 2026-12-16 Step-19 linear thread (`D_pm`, theta bound `2.606193906`,
  Conjecture L, `[13,8]_7`); unchanged.
- Pod L theta dual/orthonormal representation/defect identities extend phase-0
  Pod L w3 record; weighted-theta SDP is standard Lovasz.
- Pod E universal bounds build on phase-0 Renyi/cap-defect identities; S62/S65
  and S13 crystal data are prior phase-0/Stage-30 record; TRMI/EOH remain new
  candidates from phase 0/1.
- Mixed-LM and weighted-C5 are prior campaigns; no new proof.

## 5. Coverage / timing
Phase-1 Pod L and Pod E content was polled repeatedly from 13:10 to 13:50.
Pod E root `PHASE1_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`
present at 13:41; Pod L root `PHASE1_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.json` present at 13:43. All worker READMEs/submissions
present by 13:43 (Pod L w1–w5; Pod E w1–w5; Pod E w3 no separate scripts?—w3
had scripts/outputs). Anything written after 13:50 was not audited.

## 6. Reproduce
Run from this directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:
```
C7_CAMPAIGN_ROOT=<campaign_root> python3 scripts/verify_entropy_points.py
python3 scripts/verify_conditional_improved.py
python3 scripts/verify_crystal_s13.py
python3 scripts/verify_flat_rep.py
python3 scripts/verify_quotient_tight.py
python3 scripts/verify_systematic_code.py <path-to-w2-json>
python3 scripts/build_submission.py
```
