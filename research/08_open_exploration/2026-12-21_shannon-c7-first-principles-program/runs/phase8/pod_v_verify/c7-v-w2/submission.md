# c7-v-w2 — Phase 8 submission: entropy-gap H(p)≥(17/16)L_n audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-91; tree-6be26c8968d658d3). **Target:** `runs/phase8/pod_e_entropy/`. **Machine-readable:** `submission.json` (5 entries, 7 doc issues).

## 0. Explicit answer
**No proof of the entropy-gap lemma `H(p)≥(17/16)L_n`, nor the stronger `H≥(2/3)n ln7`, nor the H2/collision/norm sufficient form for all window global minimizers; no certified-global violation found; no unconditional Θ(C7) bound; corridor unchanged.** Root PHASE8_RESULTS/LEDGER honestly mark these UNPROVED; all known window candidates pass with margins; tightest is the u1 hyperplane; outside crystals fail; global interior remains open.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P8-ENTROPY-GAP-LEMMA-UNPROVED | H≥(17/16)L_n / H≥(2/3)nln7 / H2-collision floor for all window global minimizers | **CONDITIONAL/OPEN** (no proof, no counterexample) |
| P8-EXACT-REDUCTIONS | H≥17/16L ⇒ TRMI(1/16); H2↔qx↔norm equivalence; constant floors; conditional only | **VALID_FRAGMENT** |
| P8-FACE-AND-GLOBAL-SEARCH-NEGATIVE | u1 face/global searches no violation; pH tie artifact corrected; no global counterexample | **VALID_FRAGMENT/negative** |
| P8-LINEAR-K-AND-PRIOR-FRAGMENTS | linear K^⊥ H floor/rate, stationary theorem, phase6 refutations, phase7 conditional constants unchanged | **PRIOR_ART** |
| P8-ROOT-DOCS-AUDIT | PHASE8_RESULTS/LEDGER honest UNPROVED/no violation; minor numeric/label slips only | **VALID_FRAGMENT** |

## 2. Verified facts/receipts
- **Reductions:** Iq=L_n−nΛln(1/s)≤L_n; H≥(17/16)L_n ⇒ nΔ=H−L_n≥L_n/16≥Iq/16 ⇒ TRMI(1/16) (then Phase7 conditional Θ≤3.3141480544, conditional only). H2=L_n+ln(1/qx) exactly; H≥H2; H2≥(17/16)L_n ⇔ qx≤m^{1/16} ⇔ norm²≤m^{17/16}. H≥(2/3)nln7 (1.29727343n) > (17/16)nlnθ (1.27421576n) ⇒ target and TRMI(β0=.08172655709)>1/16. u1-face norm floor ||p||²≤7^{-2n/3} is u1-only; s>u1 separate. H deformation s=.6 passes gaps (H=H2=ln49) but is non-global KKT/SOSC and ratio .116945 fails 1/8: gaps imply only TRMI(1/16)/β0.
- **Candidate margins:** tightest u1 hyperplane H=H2=ln49=3.89182030, L=3lnθ=3.59778566, gap17=+.06917303, gap23=0, norm²=1/49=.02040816≤m^{17/16}=.02186983 (margin .00146167), qx=.74525068≤m^{1/16}=.79862674 (margin .05337606), ratio .09341109. S62 gap17=.197186/.076813; S65 .228209/.106755; p* .265869/.156580; n2 S20 .214796/.140919; n4 S20² .429591/.281838; u1 p2⊗p2 .596206/.503975. Outside crystal s=.7 gap17=−.004812 FAIL. All window known pass.
- **u1 face w2:** negative coverage n1 7 vertices; n2 400 LP vertices; n3 357 points minH=ln49 equality, max ratio .933165, 0 violations; n4 sampled lines+products 0 violations; n4 full face not enumerated. **Global n3 FISTA (w4):** corrected artifact: p1⊗p2 strictly lower than pH all s>u1 (+1.699e−6 at .5552, +4.256e−4 at .6); targeted best m .0273917130→.0284379907; pH not global; no global counterexample; global-min TRMI on (u1,.6] OPEN. w5 PASS 5/5; w1/w2/w4 README all unproved/no proof.
- **Prior:** linear K^⊥ k≤n/3, H≥(2/3)nln7, ratio≥.081726557; direct sums .093411; only linear Fourier support at u1, not nonlinear face/s>u1. Conditional Θ bounds unchanged; K1 gap .000491897; no new global cert; no unconditional Θ.

## 3. Root-doc minor slips (documentation; no proof overclaim)
1. PHASE8_RESULTS sec1 outside s=.7 “H=2.48173<2.54843” — correct target (17/16)L=2.486541; 2.54843 unrelated.
2. Table row “p2⊗p2 n4 H=5.470932 gap17 .429591” is n4 S20⊗S20; u1 p2⊗p2 H=5.693069 gap17=.596206 H2gap=.405211; text and LEDGER G3 conflate labels. LEDGER G5 says 80207 products vs README 80247.
3. “w5 independent soon” stale (PASS 5/5 done).
4. w5 narrative old approximations S62 L≈3.55965/gap17≈.186, n4≈.374; correct S62 L=3.549597,gap17=.197186, S20²=.429591; its interval table correct.
5. w4 README u1 p1 row initially stale (.04280/.09160) then corrected (.230851/.279650); current JSON/README consistent. H deformation equality but non-global/TRMI1/8 fail is correctly explained.

Deliverables: README.md, submission.json, submission.md, scripts/60,90+carried, outputs/pod_e_poll.log, pod_e_snapshot_final.json. All runs pinned.
