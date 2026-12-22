# Pod E — Phase 64 brief (goal round 63): at all known Rphi crystals (n3–n24) and minimizers across s window, compute I_q, H−L, R2, R_phi and ratio I_q/R_phi; test dimension-free boundedness and whether positivity of Rphi could imply weak TRMI via Iq≤C Rphi

**Phase 64 · task-251 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase64/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Definitions / locate exact formulas

Prior exact trie evaluator (e.g. phase54 w1 `trie21.py`, phase60/61/63 w5 harness) returns per depth EH=expected Shannon entropy of prefix conditional, Ephi, EL etc:
- **HminusL = Σ_depth EH − target = H(X)−L**, where target=Ea*ln(1/u); H(X)=ΣEH (for uniform p_q = n ln7). Verified values ~ n*ln(7/θ)=n*.098011 (n9 .8821039,n15 1.47017,n18 1.7642078,n21 2.0582424,n24 2.3522771).
- **R2=ΣE[−lnC]−target**, **Rphi=ΣEφ(C)−target**, target=Ea ln(1/u), u=1/(2cos(pi/7)).
- **I_q**: locate exact definition in prior weak-TRMI/entropy scripts, e.g. `runs/phase60/pod_v_verify/c7-v-w1/shannon_calib/entropy.py` (`I_q`), `audit_weak_trmi_conditional.py`, Phase56 synthesis: I(X;Y)=n(ln7−h_row)=.889492n; possible formulas: mutual info I(X;Y)=H(X)−H(X|Y), conditional/row mutual information, or I_q=n L_n−ln? Use the exact prior formula and state it explicitly; if ambiguity report both standard mutual information I(X;Y)=H(X)−H(X|Y) (uniform X⇒H(X)=n ln7, H(X|Y)=Σ EH? or H(Y|X)?) and any prior I_q, with numerical values. Coordinate with w3 theory. The task's bridge is Iq≤C Rphi; positivity of Rphi could imply weak TRMI if I_q bounded by C·Rphi dimension-free.

## Known crystals to catalog (n3–n24; exact values from prior verified outputs)

- n3 hitting line L=(1,2,3): rank1,D3,Rphi .152490662954,R2 .081251211089,RJ .081251211089,Rfull .081251211089,H−L? compute.
- n6 Rphi-min/K6min rank2,D11,Rphi .296847404341,R2 .171954789950; also n6 R2-min orbit/Kstar/leadK if present in outputs.
- n9 C1 rank3,D41,Rphi .429682791149,R2 .261451487651,RJ .202629573137674,Rfull−.047144442520557,H−L .882103906111; other n9 crystals (`n9best` Rphi~.5164, local Rphi) and **minimizers across s window** from Phase48/49 outputs (six minimizers/coset probability patterns, 30 fine states/75 transitions etc; locate `runs/phase48/pod_e_entropy/...` outputs/PHASE48/49 synthesis); q=δ0 C1 baseline vs s window q variations.
- n12: newest D153 .559088280290,D153,R2 .334066366978,RJ .251794567452,Rfull−.144404680290; older D141 .569253308209,D141,R2 .341589235681; D153 permutation intermediate .564248133089; D171 Rphi .631184,R2 −.091654; D149 Rphi .658238,R2 −.012315.
- n15 newest .711578943243 (D153×line,D459); older .721743971163 (D141×line,D423).
- n18 newest .855935684631 (D153×K6min,D1683); old record .859365582298 (n9C1²,D1681); D141×K6min .866100712550 (D1551).
- n21 newest .988771071439 (D153×C1,D6273); old absolute .998936099358 (D141×C1,D5781); old n9C1²×line1.011856245252 (D5043); full-shear best .? etc.
- n24 newest D153²1.118176560579 (D23409), other additive products D18819 1.141261734392,D18513 1.152783088972,D14641 1.187389617365; other known n24 from phase54/earlier if any.
Locate exact rows for each from phase outputs/ledgers; do not invent values. Compute/verify exact trie evaluator (or reuse saved rows) for each.

## Tasks

1. **w1:** catalog all known crystals n3–n24 + n9 minimizers across s window; compute I_q (exact formula from prior scripts), H−L,R2,Rphi,RJ/Rfull,target,Ea; table with Iq/Rphi, (H−L)/Rphi etc; ratios vs n; test boundedness/trends; look for outliers/unbounded; deliver table/scripts.
2. **w2:** independent computation of I_q/H−L etc for same catalog (own evaluator or prior outputs), verify ratios, fit dimension dependence (constant? growing? decay?), adversarial crystals/minimizers across s window; assess boundedness; report.
3. **w3:** theory definitions/identities for I_q vs H, L, Rphi; bounds (I_q≤? Rphi?), whether positivity of Rphi can imply weak TRMI via Iq≤C Rphi; analyze dimension-free constant possibility and obstructions; no overclaim.
4. **w4:** independent catalog/ratio check + minimizers across s window; search worst Iq/Rphi (large Iq/small Rphi) among known/adjacent crystals; test boundedness; report.
5. **w5:** PTC audit exact evaluator/formulas/sample catalog ratios and any claimed bound/counterexample; PASS/FAIL.

## Deliverables

Root `PHASE64_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
