# c7-v-w2 — Phase 7 submission: weak-TRMI(beta>0) / conditional Θ<θ audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-87; tree-6be26c8968d658d3). **Target:** `runs/phase7/pod_e_entropy/`. **Machine-readable:** `submission.json` (10 entries, 7 doc issues).

## 0. Explicit answer
**No complete proof of weak TRMI(beta) for any beta>0; no unconditional Θ(C7) bound; corridor unchanged `3.2588407547461085 ≤ Θ ≤ θ=3.3176672073940954`.** Valid phase-7 results: (i) conditional reduction any positive uniform beta on closed [u1,.6] ⇒ Θ<θ, with rigorous conditional interval bounds; (ii) polynomial method k≤n/3 for linear K hitting{3,4}, direct sums ratio .093411, proven ratio lower .081726557; (iii) sampling/known-candidate evidence only for H/L2 floors. No weak TRMI proof; no global minimizer counterexample below .093411; global-minimizer TRMI on strictly (u1,.6] remains OPEN. Residual root-doc overclaims flagged below.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P7-CONDITIONAL-REDUCTION-FORMULA | any positive uniform beta ⇒ Θ<θ; chain checked | **VALID_FRAGMENT** (conditional only) |
| P7-CERTIFIED-CONDITIONAL-BOUNDS | w1 rigorous interval table 1/16…005; independent scratch matches | **VALID_FRAGMENT** (conditional on unproved TRMI) |
| P7-NO-WEAK-TRMI-PROOF | no proof any beta>0; candidates below known min .093411; global interior open | **CONDITIONAL/OPEN** |
| P7-POLYNOMIAL-LINEAR-K-LEMMA | k≤n/3; ratio≥.081726557; direct sums .093411; no ratio→0 | **VALID_FRAGMENT** |
| P7-ENTROPY-FLOOR-ROUTE-A | H≥(2/3)nln7 on window global minimizers ⇒ Δ≥δ0 ⇒ TRMI(β0=.081726557) | **CONDITIONAL** (unproved) |
| P7-L2-FACE-ROUTE-B-OVERCLAIM | linear-Fourier H2 theorem valid; all-u1-face open; NOT sufficient for s>u1 global minimizers | **OVERCLAIM** (window scope) |
| P7-FACE-GLOBAL-SEARCH-AND-W4-TIE | coverage no lower point; FISTA "pH ties global" false (p1⊗p2 lower energy) | **VALID_FRAGMENT/negative** |
| P7-W4-SUBGROUP-ERRATA-AND-INTEGRATION | w4 Hq/Iq/beta wrong then fixed; w4 integration assertion failed | **VALID_FRAGMENT** |
| P7-GLOBAL-CERT-STATIONARY-PRIOR | K1 gap .000491897; no new cert; stationary theorem/phase6 refutations stand | **PRIOR_ART** |
| P7-ROOT-DOCS-AUDIT-OVERCLAIMS | root wording/K lower bound/FISTA tie/L2 sufficiency errors | **OVERCLAIM** (documentation) |

## 2. Verified numerical receipts
- Conditional integral formula: Θ≤θ exp(−∫ xβ(s) ds/s), xβ root of G_s(x)=F_s(x)+βx ln(1/s)=βL1(s). My scipy (`outputs/81_conditional_beta.txt`): β=1/8→3.3093664483; 1/16→3.31414702; 1/32→3.31613606; .05→3.31498102; .005→3.31748375; .081732→3.31277786. w1 rigorous N64 uppers: 3.3141480544, 3.3161364819, 3.3149817923, 3.3121615592 (.09), 3.3127793430, 3.3174837906; all <θ. w5 N80 weaker consistent. **Conditional on unproved TRMI(β).**
- K family (`outputs/82_Kfamily_audit.txt`): P=∏(f_i²−2) deg2n, zero on K\{0}, at0 (−2)^n≠0; 2n≥6k ⇒ k≤n/3. Direct sums of (1,2,3) k=1,2,3 verified all 7^k−1 codewords hit {3,4}; ratios .093411091947 each. δ0=(2/3)ln7−lnθ=.09801154512348; δ0/lnθ=.08172655709>1/16; for every K: nΔ/n≥δ0 and Iq≤nlnθ ⇒ ratio≥δ0/lnθ>0. Higher rate impossible; ratio cannot→0. Minimum over all K .093411 NOT proved (only direct sums/sampled).
- Route A: H≥(2/3)nln7 all window global minimizers ⇒ Δ≥δ0 and Iq/n≤lnθ ⇒ TRMI(β0=.08172655709)>1/16. Holds all known candidates (p*, S62, S65, p1,p2,p1⊗p2, H equality, products); fails outside crystal s=.7. Unproved.
- Route B overclaim: H2≥(2/3)nln7 proved only for linear Fourier support (coset-uniform); general u1 face sampled but open; u1 face does NOT imply s>u1 global minimizer H floor. w3 README "by global minimality on window global minimizers" unsupported.
- FISTA tie false: E(pH)−E(p1⊗p2) positive at all s>u1: +1.699e−6(.5552), +7.361e−6(.556), +3.668e−5(.56), +7.572e−5(.565), +1.174e−4(.57), +2.090e−4(.58), +3.117e−4(.59), +4.256e−4(.6); p_H not global s>u1; no global counterexample; interior global open.

## 3. Root-doc errors to fix (PHASE7_RESULTS.md/POD_REPORT.md/LEDGER/BLOCKER at 15:47)
1. "candidates below .093411 and **above all other known window ratios**" backwards → other known ratios are larger; candidates are below all known ratios.
2. "cannot refute weak TRMI below .093411" overstates: proven K bound .081726557; direct sums .093411; min over all K unproved; β=.09 not protected by K theorem.
3. "numeric p_H ties global at s≈.5552/.5560": false (p1⊗p2 lower energy); FISTA artifact; remove.
4. Route B u1-face L2 floor listed as sufficient for window global-minimizer TRMI: only u1 face; use route A H floor on all s>u1 global minimizers separately; correct w3 README.
5. w4 structured_subgroups initial Hq/Iq/beta bug fixed by 15:44 (current values correct); w4 conditional integration assertion-failed/not used. w5 PASS 6/6 consistent.

All runs pinned; no git/installs/pycache. Deliverables: README.md, submission.json, submission.md, scripts/60,85+carried, outputs/81,82,pod_e_poll.log,pod_e_snapshot_final.json.
