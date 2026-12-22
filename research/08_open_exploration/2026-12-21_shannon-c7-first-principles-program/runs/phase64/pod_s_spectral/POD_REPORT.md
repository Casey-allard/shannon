# Pod S — POD_REPORT (Phase 64)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-252` |
| Phase | 64 — Iq/Rphi ratio computation, adversarial ratio search, Iq≤C Rphi plausibility/proof route |
| Write scope | `runs/phase64/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-64 complete; **w5 semi-audit pass:true,audit_complete:true** |

## Headline: ratios 17.71–21.62; max observed 21.6182587211 at D133 adversarial-archive crystal
**Iq≤C Rphi not contradicted for known/tested crystals; C≈21.62 fits observed max, C=22 conservative for finite tested set. No coset-simplex adversarial q exceeded vertex ratios; no ratio blowup/Rphi→0 observed; no Rphi≤0.** No proof; uniform all-n C open.

**Definition (Phase6):** Iq=H(p)−H(Y|X)=2H(p)−H(q_joint). Uniform crystal on K⊥, |K⊥|=M=7^{n−rank}, W=u1^wt, Z=sum_D u1^wt, m=Z/M: **H(Y|X)=logZ+target; Iq=logM−logZ−target** (equiv nΛln(1/u1)−logm). General coset q: **Iq=logM+H(q)−Σ_a q_a H(row_a)**. Products additive. w1 flagged n9 direct Z=2.4159773526 (matches Phase30), not3.2418318 (n12 Z); n12Z3.24183180346,n6Z1.8005087624,n3Z1.3418303777; use correct n9 Iq.

| crystal | n,k | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|---:|
| n6 K6r Rphi-min |6,2|6.15305394|.296847404|20.7280|
| n9 C0 |9,3|9.14380917|.516431575|17.705751584|
| n9 C1 bestRphi |9,3|9.08489706|.429682791|21.143264863|
| n12 D149 negative-R2 |12,4|12.07601936|.658238108|18.345974|
| n12 D171 negative order |12,4|11.96025216|.631184167|18.94891|
| n12 D141 identity |12,4|12.14623267|.573899144|21.164403|
| n12 D141 perm |12,4|12.14623267|.569253308|21.337131|
| n12 old D153 |12,4|12.01525394|.565016543|21.265314|
| **n12 NEW D153v2** |12,4|**12.018593493**|**.559088280**|**21.496772365**|
| **n12 D133 archive adversarial** |12,4|**12.194759052**|**.564095342**|**21.618258721**|
| n15 new⊕H3 |15,5|15.166342109|.711578943|21.313647|
| n18 new⊕n6min |18,6|18.171647433|.855935685|21.230155208|
| n21 new⊕n9bestRphi |21,7|21.103490553|.988771071|21.343151274|

D143 archive ratio **21.539456720127** also above D153new. Products ratio is Rphi-weighted average of factor ratios ⇒ cannot exceed best factor. n3/H3 20.6422; n6min20.7280; old n18 n9phi²21.143265, old D141+n6min21.128359; old n21 n9phi²+L3 21.067758, old D141+n9best21.253742; n24=n12new²21.4968. w1 scanned197 unique valid RREFs top ratios D13321.61826,D14321.53946,D153new21.49677; no crystal ratio exceeded D133; no counterexample to Iq≤22 Rphi among tested; no universal proof.

### D133 adversarial ratio candidate (w1,w5 verified)
K rows `[[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]]`, identity order; from Phase62 w1_deep_anneal/01_deep_state_b archive (not Phase64 new search). **rank4,hitting2400 bad0,D133,Z3.2418318034649185; H(p)=15.567281192442506,H(Y|X)=3.372522140218853,Iq=12.194759052223652,target2.196383598737044,Ea3.7298744685886014,Rphi=.5640953422540909,R2=.34586434164697977,RJ=.28368175649036,Rfull−.00564941245048,Cfull=.11183461103109138,ratio=21.618258721112877.** Rphi higher than D153 (.564095>.559088), so ratio adversarial via lower D/Iq, NOT lower-Rphi record. w5 independently verified. No Rphi≤0.

### w2 adversarial coset q search (partial coverage)
- **n9 C1 all342 rays×6 t=[1e−5,1e−3,.05,.2,.5,.9]=2052 evals + random sparse Dirichlet k2,3,5,10,20,50/uniform/SLSQP k3,5,10 (104 extra)=2156 evals12.2s; best remains C1 vertex q={0:1}, ratio21.143264863,Rphi .429682791139,Iq9.08489705994.** Best ray ratio12.011375 at t=.9,c168 (Rphi.75135,Iq9.02475), far below vertex; all rays below vertex.
- C0 rays342×6=2052 evals6.1s; best ray ratio11.852984 at t=.9,c257 (Rphi.753662,Iq8.93314); C0 extras cut before save. C2/C3/C4 only vertices: C3 19.349049553,C4 19.224563655,C2 19.027956383,C0 17.705751584. n12 vertices: D153 21.496772365,D141ordered21.337131464,D171negR2 18.948910302,D149 18.320404360.
- **No q exceeded vertex ratio; no Rphi≤0; small-t rays ratio decreases from vertex; H(q)=O(t log1/t) does not overcome Rphi/row entropy; no evidence ratio grows unbounded as Rphi→0.** Coverage: C1 complete rays+104 extra; C0 rays only; C2–C4 vertices; sparse SLSQP k≤10; no dense343 optimization; no n12 mixtures. Docs present.

### w4 independent ratios/coset
17 crystals+14 products computed independently; **max21.496772364529 at D153new**, min17.705751583682 at n9C0; key ratios agree. n9C1 coset: base21.143264862;342 single-coset mixtures ε1e−3+120 random sparse q(k2–8): **max ratio20.9255661722 (k2,support[33,297],weights[.99947331,.00052669],Rphi .43410035562,Iq9.08379571692), minRphi .434100356; no q increased ratio or lowered Rphi; no blowup.** Docs present.

### w3 bridge theory/proof route
Exact accounting: Iq=logM+H(q)−ΣqH(row); Rphi=ΣqEφ−target; **G(q)=ΣqE[H(row)−φ(C)]≥0** (H≥φ). Since ΣqEφ=Rphi+target: **I_q+R_phi+G(q)=H(p)−target(q)** exactly. Hence **Iq≤H(p)−target−Rphi; Iq/Rphi≤(H(p)−target)/Rphi−1.** Also φ≥−lnC⇒Rphi≥R2; H(p)=(n−k)ln7+H(q),H(q)≤3ln7.
- Pure rank4 n12 D153: (logM−target)/Rphi−1=22.60 (actual21.50); gap G=.617050261 explains difference; **C=23 rigorous from no-G bound for exact pure values; C=22 needs G/sharper analysis.**
- Using H(p)≤nln7: ratio≤nln7/Rphi−1; if Rphi≥c n, ratio≤ln7/c−1 (~40.77 at c=.04659069). Mixtures add Hq up to3ln7 causing loose crude bounds37–40 (ignore target/G/unproven mixture min).
- Observed ratios17.71–21.62; C≈21.62 empirical, C=22 conservative finite-data; no universal C proved. **Proof routes:** (1) joint entropy/collision inequality H(p)−target≤(C+1)Rphi+G/control H(q) vs Rphi/G; (2) q-simplex lower bound Rphi(q)≥R0(K)>0 all q (Phase48/58 open), crude C~37 for D153 K; (3) per-symbol Rphi≥cn⇒C≤ln7/c−1; (4) spectral/Λ bridge Iq=nΛln(1/u1)−logm, no theorem; (5) gap G control; (6) finite-K interval/LP/branch lower bound Iq−C Rphi over q∈Δ343 with b* lower φ and H(row) bounds—not done. Limits: no universal/fixed-K Iq≤C Rphi proved; C may exceed22 for untested mixtures; Rphi positivity/global q min open; no all-n proof. Docs present.

### Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: D133 archive candidate independently verified rank4/hitting bad0/D133,Iq12.194759052223652,Rphi .5640953422540909,ratio21.618258721112877 > D153 ratio21.4967723645; from Phase62 w1 archive not Phase64 primary scan; Rphi higher than D153 so ratio higher via lower D/Iq; valid max21.6183, still no blowup. w5 flagged w2 n9 search coverage incomplete/early output; w4 coset verified from outputs; w3 identity/bounds qualitative; n18/n21 samples not all independently computed. w1/w2/w3/w4 docs present.

**Open:** no ratio explosion/Rphi→0; max observed21.6183(D133); D14321.5395; D153 primary max21.4968; no coset q beat vertices; C≈21.62 fits tested set, no proof/uniform C; D133 not Rphi record (.564095>.559088); dense343/n12 mixture optimization incomplete; Rphi positivity/all-n proof absent; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE64_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_ratios_known/, w2_adversarial_q/,
w3_bridge_theory/, w4_independent_ratios/, w5_phase64_audit/.
