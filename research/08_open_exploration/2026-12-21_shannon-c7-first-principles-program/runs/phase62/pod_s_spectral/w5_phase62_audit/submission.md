# w5_phase62_audit — Phase 62 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-246** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. D153 baseline recorded; no Phase62 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase62_baselines.json`, `outputs/verify_phase62_audit.json` (valid JSON).

## Baseline
D153 identity K rows above; Rφ=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937; D153,rank4,hitting2400 bad0; identity exact order optimal; EC list in baselines. Prior w4 negR2 −.09185907847529506,D173.

## Pending
No Phase62 w1/w2/w4 candidates/orders/edits or w3 structure outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3/w4 present; w1 partial)
w2 DP order value diff2.3e−12 rounding no improvement;66 swaps identity;1200 perms none;anneal2500 none;288 edits best diff5e−16 rounding;row repl worse. w4 573 evals best .5590882802896151 diff−1.33e−15 rounding,no new negative R2,no Rφ≤0. w3 D153v2 complete,identity DP optimal,300 perms worse,b* margin .458255. w1 deep anneal partial evals2061/unique2039/46.03s complete=false,best .5590882802896218 rounding,no final docs. No genuine Rφ<.5590882802896164/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 deep anneal COMPLETE
3 independent runs total351405 proposals/97698 valid/95411 sum per-run unique RREFs,times464.56+180.44+179.16s;best unchanged Phase61 record .5590882802896164,D153,R2 .3340663669789663;no lower/no Rφ≤0. Top50 mostly D153, other D sizes present (main153:48,155:2;b153:44,143:3,133:3;c153:31,143:7,133:3,151:6,141:3). Variant d seed failed unused. Stochastic not exhaustive; semi-audit; no finite-only Θ claim.
