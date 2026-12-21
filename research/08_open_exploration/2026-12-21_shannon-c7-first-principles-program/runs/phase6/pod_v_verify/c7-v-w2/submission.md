# c7-v-w2 — Phase 6 submission: Pod E audit (two exact refutations; global-minimizer interior OPEN)

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-83; tree-6be26c8968d658d3). **Target (read-only):** `runs/phase6/pod_e_entropy/`. **Machine-readable:** `submission.json` (8 entries, 7 doc issues).

## 0. Explicit answer

**No complete proof of an all-n TRMI/RENI bound; no new certified-global Θ bound; corridor unchanged; no strict Theta<theta bound.** Pod E phase 6 gives **two exact rational refutations** and leaves the global-minimizer interior question OPEN:

- **REFUTED (certified GLOBAL minimizer, n=3, s=u1):** p= uniform on H={x∈Z7³: x1+2x2+3x3=0}, |H|=49, is an exact rational global minimizer of pᵀW_{u1}^{⊗3}p (m=θ^{-3}; exact Q(u1) check W p=θ^{-3}1 all 343 coords) with **TRMI ratio nΔ/Iq=.093411091947 < 1/8**, RENI(3/2) ratio .718453 <1. Refutes TRMI(1/8)/RENI(3/2)/RENI-LP/u1-face floors on the closed window [u1,3/5]; overturns all phase-2..5 “no certified-global in-window counterexample”; conditional Θ≤3.3093664483 not assertable on closed window.
- **REFUTED (boundary KKT + reported SOSC, n=3, s=.56,.57,.58,.59,.60):** same p is **exact rational KKT** inside the window (on-support constant m_H(s)=(1+2s³)/49; off-support strictly >m; at .6 m=179/6125, off=192/6125, slack=13/6125), with TRMI ratios .095906… .116945 <1/8 and RENI .73792… .90317 <1. **Not global for s>u1** (m_H(.6)=.02922449 > p*≈.02844); refutes all-KKT/SOSC TRMI/RENI for s>u1 (root: through ~.614/~.626; inside-window .56–.6 exact). KKT-universal constant ≤.0934110919 (inf s→u1+) / ≤.11694495 at .6.
- **OPEN:** TRMI(1/8)/RENI(3/2) for **global minimizers only on strictly (u1,3/5]** is NOT refuted; known global candidates pass (p* .145288/RENI1.1532; S62 .12729784/RENI1.00439). No all-n proof; no new global certificate (K1 gap .000491897 unchanged); n=2 s<1, p*, n=4 global optimality open. Stationary-class all-n theorem (uniform unique stationary s∈(u1,1]; TRMI/RENI proved) unaffected.

## 1. Verdict ledger

| id | claim | verdict |
| :--- | :--- | :--- |
| P6-U1-GLOBAL-COUNTEREXAMPLE | exact rational global minimizer at n=3,s=u1 violates TRMI/RENI/floors | **REFUTED** |
| P6-U1-FACE-FLOORS-REFUTED | u1 entropy/collision floors + prior closed-window conditional numbers | **REFUTED** |
| P6-BOUNDARY-KKT-SOSC-COUNTEREXAMPLE | exact rational boundary KKT at s=.56–.60 violates TRMI/RENI/LP | **REFUTED** |
| P6-GLOBAL-MINIMIZER-OPEN-INTERIOR | global-minimizer TRMI/RENI on strictly (u1,3/5] | **CONDITIONAL/OPEN** (not refuted, no proof) |
| P6-INDEPENDENT-SET-KKT-BARRIER | Δ=0 independent-set KKT coverage barrier + support-stationary non-KKT example | **VALID_FRAGMENT** |
| P6-STATIONARY-AND-GLOBAL-CERT-UNCHANGED | phase-5 stationary theorem; K1/global cert unchanged | **PRIOR_ART/OPEN** |
| P6-ROOT-DOCS-MAIN-AUDIT | corrected PHASE6_RESULTS.md/POD_REPORT/BLOCKER/LEDGER K7/JSON remaining_open_range | **VALID_FRAGMENT** |
| P6-RESIDUAL-DOC-OVERCLAIMS | stale JSON headline/boundary n3, w2/w4/w5 READMEs still say s>u1 KKT open/S62 tightest (LEDGER K3 corrected 15:35) | **OVERCLAIM** (documentation; main math corrected) |

## 2. Independent exact receipts (this scope)

- `outputs/71_face_counterexample_exact.txt`: from w2 lowest rational face point (tag lp_random_0). p support=49 exactly H={x1+2x2+3x3=0}, all entries 1/49. Exact Fractions in Q[u]/(u³−2u²−u+1): **W_{u1}^{⊗3}p==θ^{-3}1 for all 343 coords, 0 errors**. Decimal60: m=θ^{-3}=.027384293421517529; H=3.891820298110626610; Δ=.098011545123484064; E_q[a]=.764247963111200495; Λ=.254749321037066832; **Iq=3.147748615734456807**; **nΔ/Iq=.093411091947012350 < .125**; RENI D32=3.274085858735496746; **8nΔ/D32=.718453084144868391<1**; Δ<lnθ/8=.149907735947507267; H<(9/8)·3lnθ=4.04750887058; q_x=.745250678962933 > θ^{-3/8}=.637804666521.
- `outputs/73_H_KKT_exact.txt` (exact Fraction): s=.56/.57/.58/.59/.60, on-support constant True, offmin−m>0, KKT=True; exact m as above; ratios .095906178/.100960697/.106153849/.111482934/.116944948; RENI .737921926/.777445859/.818171146/.860085348/.903172812 (all fail).
- `outputs/72_Hbranch_s_gt_u1.txt`: numeric grid u1,…, .6: pmin=.020408>0, onres<1e−17, offmin>0 for s>u1; ratio grows .093411→.116945.
- Note: first version of `60_entropy_indep.py` D32 Z summed disallowed zero-a pairs; fixed before phase6 use. My earlier Iq mistakes (missing m, extra factor3) corrected; final receipts 71/73 match w1/w2/w3/w5 digits.

## 3. Root-doc/status audit

- **Corrected main text (15:34):** PHASE6_RESULTS.md, POD_REPORT.md, BLOCKER.md, LEDGER K7, PHASE6_RESULTS.json `remaining_open_range`, ROSTER state: (A) u1 global exact counterexample → closed-window TRMI/RENI/floors REFUTED; (B) p_H exact KKT/SOSC for s>u1 → all-KKT/SOSC REFUTED; p_H non-global for s>u1; (C) global minimizers on strictly (u1,3/5] only remaining OPEN; S62 only tightest among earlier enumerated KKT excluding p_H; stationary theorem stands; no Θ bound; corridor unchanged. Main narrative is honest.
- **Residual stale/contradictory claims to fix:** (1) `PHASE6_RESULTS.json` headline still “Remaining open range is s>u1 boundary KKT / open interval”, boundary_kkt_evidence.n3 “S62 tightest” — stale vs remaining_open_range/H; (2) LEDGER K3 was stale at 15:34 but corrected at 15:35 to “tightest among enumerated subclass excluding missed p_H … class refuted by p_H”; final LEDGER consistent with K7; (3) w2 README/04_structured KKT search “no violation at s=3/5” (276 exact KKT families missed H); w4 README “No KKT counterexample at s=3/5; s>u1 remains open”; w5 README “no counterexample claimed yet for s>u1” — stale vs w1/w3 exact H deformation and root corrected main; w1/w3 READMEs corrected. (4) w4 02 docstring says n3 .6 k≥35.55/“no independent-set KKT”; correct k≥343/10.648=32.213, only k=33 possible; code/JSON correct; root corrected. (5) Root beyond-window numbers s=.62/.65 (TRMI false through ~.614, RENI through ~.626) are outside [u1,.6]; not audited by me; inside-window exact refutation at .56–.6 stands.
- **Independent-set barrier:** k(1+2s)^n≥7^n valid; n1 k≥3.1818>α1=3, n2 k≥10.12397>α2=10, n3 u1 ≥36.517>33, .6 ≥32.213 only k=33 (w4: 1016 orbits fail coverage), n4 ≥102.495→{107,108} unresolved. Only Δ=0 independent-support uniform KKT; p_H is not independent-set; not a TRMI proof. Support-stationary p=1/2 on {0,2} has Δ=0<TRMI but fails coverage — coverage essential.
- **Global/stationary:** phase-5 stationary-class all-n theorem unaffected; full-support KKT=stationary uniform. K1 n=2 exact lower .092765173 gap .000491897 unchanged; no new global cert; p*, n2 s<1, n4 OPEN; no finite-only Θ claim; EOH out of scope.

## 4. Deliverables

`README.md`; `submission.json`; `submission.md`; `scripts/{60_entropy_indep.py,75_build_submission_p6.py}` carried `03/04/poll`; `outputs/{71,72,73 receipts,pod_e_poll.log}`. All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
