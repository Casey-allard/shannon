# c7-v-w2 — Phase 14 audit: sequential full-row entropy / scalar collision bound (Pod E)

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-114; tree-6be26c8968d658d3). **Scope:** only `runs/phase14/pod_v_verify/c7-v-w2/`; target read-only `runs/phase14/pod_e_entropy/` plus phase14 roots scan. **Status:** FINAL. Audited Pod E PHASE14_BRIEF/RESULTS.md/json, LEDGER, BLOCKER, POD_REPORT, ROSTER, w1–w5 artifacts; Pod S phase14 checked for entropy relevance (none; unrelated Q_H² code search).

## Bottom line

**No complete proof of Θ(C7); corridor unchanged `3.2588407547461085≤Θ≤θ=3.3176672073940954`; no unconditional Θ.** Sequential chain rule and exact φ(C) collision bound are valid. **All tested candidates have Rφ>0; minimum +.15249066 at H n3 u1 (c=.05083022); no Rφ≤0 found.** But **uniform proof of Rφ≥c n or R2≥c₂ n is MISSING/unproved**; no certified-global counterexample; conditional TRMI/Θ only. Root Pod E honest about this.

## 1. Validated definitions/identities (my independent implementation `scripts/150_seq_phi_indep.py`, receipt `outputs/151_seq_phi_pilot.txt`)
- q_i(·|x,y_<i) from K_x(y)=p_yW_xy/m row prefix sums; chain rule H(Y|X)=Σ_i E H(q_i); H−L=Σ_i E H(q_i)−nΛln(1/s); residual ≤7e−14 (w1/w2/w4/w5; my independent matches pilot to displayed digits).
- φ(C)=min{H(r):r∈Δ7,Σr_j²=C}: exact enumeration support m≤7,k atoms b>a,m−k a; S=sqrt((mC−1)/(k(m−k))), a=(1−kS)/m,b=a+S,a≥0, plus uniform; φ(1/7)=ln7,φ(.2)=ln5,φ(.5)=ln2,φ(1)=0; φ≥−lnC≥1−C. My enumeration matches w1/w5.
- q_i support≤3 (y_i∈{x_i,x_i±1}); C_i∈[1/3,1]; C_i=1 at deterministic prefixes.

## 2. Pilot values (my independent receipt151; match lead/w1/w2/w4/w5)
Rφ: p1 +.327956932; p2 +.431685351; p1² +.655913864; p1³ +.983870797; p1⊗p2 +.759642283; H u1 **+.152490663 (min; c=.050830221)**; H .6 +.197298457; uniform n1/2/3 +.739932891/+1.479865782/+2.219798673. Eφ/target/EH/gap/loss: p1 .465817/.137860/.466236/.328376/.000419; p2 .660204/.228519/.676529/.448010/.016325; H .602528/.450037/.744072/.294035/.141544; uniform n3 3.149108/.929309/3.169254/2.239945/.020146.
Tensor products: q factorizes, C_i sequence concatenates, **Rφ,R2 additive** (φ not atomwise additive): H×H n6 Eφ1.20505542,target.90007410,Rφ+.30498132=2H,EH1.48814336,gap.58806927,loss.28308794; H³+.45747199; H^{⊗m}=m*.152490663>0; p1⁴+1.31182773,p1⁵+1.63978465,p1⁶+1.96774159; p2²+.86337070,p2³+1.295056; p1²⊗p2+1.08759921; p1²⊗p2²+1.51928456; H⊗p1+.48044759; uniform nR=n*.739932891>0.

## 3. Wider coverage all positive; w4 S65 outlier
- Known exact: S62 +.40748063 (Eφ .66529914,target .25781851,EH .67685482); **S65 correct +.43965000** (Eφ .70813756,target .26848756,EH .71848292,H3.998574844,m.02876547253; w1/w2/w3/w5 agree); p* +.48309750; n2 S20 .6 +.35922273; S20² +.71844545; n1 BranchA .6 +.32912720; K⊥n4 u1 +.94504581; Hdef .6 +.19729846.
- **w4 S65 row Rφ=.42944103 is an outlier/different point** (Eφ .69711558,target .26767454,EH .71163395,H3.992366,m.02877044561); root flags it; do not cite w4 S65. w4 min H u1 and all-positive unaffected.
- w2 final (corrected; transient bug fixed): 76 points all positive, any_R_le_0=False, min H u1 .15249066; 30 n2 LP vertices+10 mixtures, 15 n3 LP vertices+8 mixtures, S62/S65/p*/S20; at u1 all face points global; s=.6 S62/S65/p*/S20 local KKT non-global (positive anyway). R2 values all positive: min H u1 .08125121 (c2=.02708374); p1 .263963,p2 .311469,p1³ .791889,p1⊗p2 .575432,H .6 .166621,uniform n1/2/3 .703599/1.407199/2.110798,S62 .287901,S65 .315645,p* .343801,n2 S20 .262098.

## 4. Why positivity is unproved; obstructions/conditional chain
- **Simple φ≥1−C fails at H:** Σ(1−E C_i)=.412153<target .450037, margin −.037884. Exact φ and Rényi-2 −lnC pass all tested but unproved uniformly.
- **Pointwise per-coordinate proof impossible:** q_i support≤3,C_i≥1/3; C_i can1 (deterministic); H u1 E_C=[.587847,1,1], E H/Eφ [.744072,0,0]/[.602528,0,0] — levels2,3 deterministic adjacent; cost carried at level1. Need global cross-coordinate/prefix/KKT structure. w3 g(p) bound fails for p>p*; no uniform lower bound on ΣEφ(C_i) or ΣE[−lnC_i] obtained.
- Best caps from H: c≤.05083022098 (φ), c₂≤.02708373703 (−lnC). Conditional only: if Rφ≥c n then Δ≥c ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; H c→β=.04239; R2 c₂→β=.02258. All conditional/unproved; no unconditional Θ; global cert unchanged (p*,n2 s<1,n4 global open; K1 n2 lower .092765173 gap .000491897).

## 5. Artifact/root audit
- w2 `01_rphi_search.json` transient at17:26:27 had wrong n≥2 sequential values (p2 EH .643309 vs .676529; Eφ .627725 vs .660204; R .399206 vs .431685; p1² .79714/.52070; uniform n2 .8112; wrong E_C levels) from prefix recursion; corrected script17:26:41/output17:26:45 now matches pilot. No final issue.
- w4 transient `sequential_phi.json` had huge Eφ (4.688e8 p2, .19686 p1) before correction; final 21 rows match pilot; w4 S65 outlier persists and root flags it.
- w5 PTC harness **PASS6/6**; pilot within6e−6; chain residual≤5.4e−14; φ grid bounds; member claim audit; S65 outlier noted.
- w3 has no README/submission in audit inventory though scripts/output exist; root cites w3 obstruction only; g(p) not independently deep-checked. w2 README 'min per n n2 +.35922273 at S20 .6' is local non-global KKT; global u1 n2 min p2 +.43168535; distinguish quantifier, all positive.
- Root Pod E PHASE14_RESULTS/LEDGER/BLOCKER/POD_REPORT honest: tested positivity not uniform proof; min/caps; 1−C failure; R2; w4 S65 outlier; w5 PASS6/6; no overclaim/no unconditional Θ/no complete proof. No other phase14 pod entropy claims (Pod S unrelated Q_H² search).

## Receipts
- `scripts/150_seq_phi_indep.py` (my independent φ/sequential implementation); `scripts/160_build_submission_p14.py` → `submission.json` (7 entries: VALID×1, VALID_FRAGMENT×4, CONDITIONAL×1, PRIOR_ART×1; 7 doc issues); `scripts/60_entropy_indep.py` carried; carried03/04/poll.
- `outputs/151_seq_phi_pilot.txt` (independent pilot table); `outputs/phase14_poll.log`; `outputs/pod_e_snapshot_final.json`.

All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
