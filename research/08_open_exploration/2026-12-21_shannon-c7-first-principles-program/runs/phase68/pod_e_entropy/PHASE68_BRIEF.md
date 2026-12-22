# Pod E — Phase 68 brief (goal round67; timeline solve-phase68, team board full): from final n15 .687484956051(D563) construct n15⊕K6min for n21 (~.984332312) and n15⊕n9C1 for n24 (~1.117167747); verify rank6/7, hitting, D, additivity; compare old records

Write ONLY under `runs/phase68/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Factors

**n15 final record D563** canonical RREF identity order (Phase67 w1 final; exact Decimal Rphi .68748495605098631939, float .6874849560509868; rank5,pivots[0,1,2,5,9],hitting bad0/16806,D563):
`[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]`
R2 .42503544806341464,RJ .30796384157479,Rfull−.2749749750577495,H−L1.4701731768522612,Ea5.228641366336081,target3.0789513795739736,Cfull .0605687373390242,Z4.349988393135243.
**K6_Rphimin** rank2,D11: rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`; Rphi .29684740434135826,R2 .17195478994956326,RJ .14589101945006488,Rfull .04817111107854677,H−L .5880692707409045,Z1.8005087623960396.
**n9 C1** rank3,D41: rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`; Rphi .42968279114913055–.429682791149131,R2 .2614514876514813–.2614514876514815,RJ .20262957313767127–.2026295731376715,Rfull−.047144442520557384,H−L .8821039061113567,Z2.4159773526158603.

## Products (contiguous direct sum block diag, n15 coordinates then new factor)

- **n21 = n15 ⊕ K6min**: rank7 (5+2),D=563×11=6193; predicted Rphi .6874849560509868+.296847404341358=.984332360392345; R2=.596990238012978; RJ=.453854861024855; Rfull=−.226803863979203; H−L=2.058242447593166. Compare current n21 record `.9887710714387481` (D153×C1): predicted NEW n21 record improvement ~.004438711046.
- **n24 = n15 ⊕ n9 C1**: rank8 (5+3),D=563×41=23083; predicted Rphi .6874849560509868+.429682791149131=1.117167747200118; R2=.686486935714896; RJ=.510593414712461; Rfull=−.322119417578307; H−L=2.352277082963618. Compare current n24 record D153²1.1181765605792: predicted NEW n24 record improvement ~.001008813379.
(Beware lead approximate ~.984332312 / ~1.117167747; compute exact additive/full.)

## Tasks

w1 reuse Phase66 w1 tensor scripts; construct block diag K21/K24; exact full product D-trie + brute hitting all nonzero (7^7−1=823542;7^8−1=5764800); verify rank7/8,hitting bad0,D6193/23083,Rphi/R2/RJ/Rfull, additivity; compare old records. w2 independent construction/validation and exact additive; w3 theory/baseline verify; w5 PTC audit. Deliver root PHASE68_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README/submission/scripts/outputs.
