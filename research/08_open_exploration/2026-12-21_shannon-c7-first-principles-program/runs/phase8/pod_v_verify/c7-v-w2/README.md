# c7-v-w2 — Phase 8 audit of Pod E: entropy-gap H≥(17/16)L_n for window global minimizers

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-91; tree-6be26c8968d658d3). **Scope:** only `runs/phase8/pod_v_verify/c7-v-w2/`; target read-only `runs/phase8/pod_e_entropy/`.
**Status:** FINAL. Root docs audited: PHASE8_BRIEF, PHASE8_RESULTS.md/json, LEDGER, BLOCKER (POD_REPORT/ROSTER pending at snapshot); workers w1–w5.

## Bottom line

**NO proof of the entropy-gap lemma `H(p)≥(17/16)L_n`, nor `H≥(2/3)n ln7`, nor the H2/collision/norm sufficient form for all window global minimizers; NO certified-global violation found; NO unconditional Θ bound; corridor unchanged.** Root PHASE8_RESULTS/LEDGER are honest (“unproved”, “no proof”, no counterexample); only minor numeric/label slips.

## Verified exact reductions
- `I_q=L_n−nΛ_n ln(1/s)≤L_n` (Λ≥0, ln(1/s)≥0). **`H≥(17/16)L_n` ⇒ `nΔ=H−L_n≥L_n/16≥I_q/16` ⇒ `nΔ≥I_q/16`, i.e. TRMI(1/16)**; Phase-7 integration then gives conditional Θ≤3.3141480544. Conditional only.
- `H2=−lnΣp²=L_n+ln(1/q_x)` exactly; `H≥H2`; so `H2≥(17/16)L_n` ⇔ `ln(1/q_x)≥L_n/16` ⇔ **`q_x≤m_n^{1/16}` ⇔ `||p||²≤m_n^{17/16}`**. (Stronger sufficient inequality.)
- Constant floors: `H≥(17/16)n lnθ=1.27421576n` implies `H≥(17/16)L_n` since L_n≤nlnθ; **`H≥(2/3)n ln7=1.29727343n`** is stronger and implies target + TRMI(β0), β0=.08172655709>1/16. Any `H≥L_n+c n` gives TRMI(β) for β≤c/lnθ; β=1/16 needs c≥lnθ/16=.07495386797.
- u1-face norm floor `||p||²≤7^{-2n/3}` is **u1 face only** and does NOT automatically extend to s>u1 global minimizers. Root correctly separates this.
- H deformation s=.6 passes all entropy gaps (H=H2=ln49 equality floors) but is non-global KKT/SOSC and ratio .11694495 fails TRMI(1/8): gaps imply only TRMI(1/16)/β0, not 1/8 — consistent, not a contradiction.

## Candidate margins (exact/interval; all known window candidates pass)
Tightest **u1 hyperplane H (n=3)**: H=H2=ln49=3.89182029811; L=3lnθ=3.59778566274; **gap17=+.06917303145**; gap23=0 (equality); norm²=1/49=.02040816327 ≤ m^{17/16}=.02186983 (margin .00146167); q_x=.7452506790 ≤ m^{1/16}=.79862674 (margin .05337606); Δ=.0980115451; ratio .09341109195. H×H n6 gap17=.13834606, gap23=0, norm margin .00006180, qx margin .08240609.
S62: H=3.968633392, L=3.549596? (L=H−3Δ=3.968633−.419036=3.549597), gap17=+.197186, gap23=+.076813; H2 gap17=.133268. S65 .228209/.106755 (H2 gap17 .157033). p* .265869/.156580 (H2 .126196). n2 S20 .214796/.140919 (H2 .135013). p1 .253422/.230364; p2 .298103/.251987; p1⊗p2 .551525/.482352; **n4 S20⊗S20** gap17=.429591, gap23=.281838, H2 gap17=.270026; **u1 p2⊗p2** H=5.693069, L=4.797048, gap17=.596206, gap23=.503975, H2 gap17=.405211. Outside crystal n2 s=.7: H=2.481728, L=2.340274, gap17=−.004812 FAIL, gap23=−.112817; s=1 fails. My independent arithmetic matched these and w4 entropy_gap_table JSON (current).

## Searches (negative coverage only)
- **u1 face w2:** n1 all 7 vertices H1.527638, norm² .230851; n2 400 LP vertices max norm² .0610242<bound, max ratio .78032, min H=2.901026; n3 357 points (56 affine hyperplane cosets+uniform+300 LP vertices) min H=ln49 equality, max norm² 1/49, max atom .0273843=m cap, max ratio .933165, min margins +.069173; n4 40 sampled linear hyperplanes + 80,207 products (README says 80,247; minor count slip) max norm² .00471125, min H=5.419458, margins .32260/.26094; n5 5 lines; 0 violations; n4 full face not enumerated (dim1776,N2401). Not a proof.
- **Global n3 w4:** targeted multi-start FISTA from p1⊗p2/pH/refined KKT/random at s=.5552,.556,.56,.57,.58,.59,.60 gives best m .0273917130,.0274161659,.0275362449,.0276806425,.0280413002,.0282464671,.0284379907; all pHtie=False; gap17 .5509→.2659, gap23 .4814→.1566, beta .2400→.1453. **Phase-7 pH tie corrected as artifact:** direct energies at .5552 E(p_H)=.0273934186371 vs E(p1⊗p2)=.0273917200142 (diff +1.699e−6); .6 diff +4.256e−4; p1⊗p2 strictly lower all s>u1; pH not global. No global window counterexample; global-min TRMI strictly (u1,.6] OPEN. FISTA numeric only, not a global certificate.
- w5 phase8 PTC harness PASS 5/5: constants/intervals, exact reductions, candidate table equivalence flags true/all window pass/outside fail, inventory; no proof accepted from harness. w1 README/blocks UNPROVED; w4 README partial/negative; w2 negative coverage.

## Prior valid fragments unchanged
Linear K^⊥ (Fourier support linear K hitting{3,4}): k≤n/3, H=(n−k)ln7≥(2/3)nln7, ratio≥δ0/lnθ=.08172655709>1/16; direct sums attain .093411; covers only linear Fourier support at u1, not nonlinear u1 face, not s>u1 global minimizers. Phase5 stationary-class theorem, phase6 u1 global counterexample ratio .093411<1/8 and all-KKT/SOCS refutation stand. Phase7 conditional Θ bounds: β=1/16→3.3141480544, 1/32→3.3161364819, .09→3.3121615592, β0→3.3127793430, .005→3.3174837906, all <θ, conditional on unproved TRMI(β). K1 n=2 exact lower .092765173 gap .000491897 unchanged; no new global cert; p*, n2 s<1, n4 global open. No unconditional Θ bound; EOH out of scope.

## Root-doc minor slips (not proof overclaims; fix if possible)
1. PHASE8_RESULTS sec1 outside s=.7 text “H=2.48173<2.54843” — correct target is (17/16)L=2.486541 (gap −.004812); 2.54843 is unrelated (~17/16×2.3985).
2. PHASE8_RESULTS sec1 table row “p2⊗p2 n4 | H=5.470932 ... gap17 .429591” is actually n4 S20⊗S20; u1 p2⊗p2 has H=5.693069, gap17 .596206, H2 gap .405211. Text “n=4 p2⊗p2 gap17 .429591; n=4 S20² .429591” and LEDGER G3 “p2⊗p2 n4 .429591/.270026” conflate labels; LEDGER G5 also says 80207 products vs w2 README 80247.
3. PHASE8_RESULTS sec0 “w5 independent soon” stale; w5 PASS 5/5 done.
4. w5 narrative old approximations S62 L≈3.55965/gap17≈.186, n4≈.374; correct S62 L=3.549597/gap17=.197186, S20²=.429591; its interval table/main table correct.
5. w4 README u1 p1 row initially stale .04280/.09160 then corrected to .230851/.279650; current JSON/README consistent (I reran their 01 script once—avoid any further out-of-scope writes).
6. w1/w2/w3/w4/w5 all explicitly no entropy-gap proof; no overclaim of UNPROVED status.

## Receipts (this scope)
- `scripts/60_entropy_indep.py` carried; `scripts/90_build_submission_p8.py` → `submission.json` (5 entries: CONDITIONAL×2, VALID_FRAGMENT×2, PRIOR_ART×1; doc issues 7); carried 03/04/poll.
- `outputs/pod_e_poll.log`, `outputs/pod_e_snapshot_final.json`; phase7 receipts 81/82 referenced.

All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
