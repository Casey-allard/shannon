# Pod S lead submission — Phase 64 (task-252)

- Claimed task-252; same five workers under runs/phase64/pod_s_spectral/.
- **Iq/Rphi known crystals range17.71–21.62; max observed21.618258721112877 at
  D133 adversarial-archive crystal (w1,w5 verified), above D143
  21.539456720 and main D153 .559088 record21.4967723645. No coset-simplex
  adversarial q exceeded vertex ratios; no ratio blowup/Rphi→0 observed.
  Iq≤C Rphi NOT contradicted for known/tested; C≈21.62 fits observed max,
  C=22 conservative finite set; NO uniform proof. No Rphi≤0.**
- Definition Phase6 Iq=H(p)−H(Y|X); uniform crystal K⊥ M=7^{n−rank},
  Z=sum_D u1^wt: H(Y|X)=logZ+target, **Iq=logM−logZ−target**. General coset
  q: Iq=logM+H(q)−ΣqH(row). Products additive. w1 flagged n9 direct
  Z=2.4159773526, not3.2418318(n12 Z); use correct n9 Iq.
- Table: n6min20.728003,n9C0 17.705752,n9C1 21.143265,D149neg18.345974,
  D171negorder18.94891,D141identity21.164403,D141perm21.337131,oldD153
  21.265314,**D153new21.496772365** (Iq12.018593493,Rphi.559088280),
  **D133archive21.618258721** (Iq12.194759052224,Rphi.564095342254),
  D143archive21.539456720,n15new21.313647,n18new21.230155,n21new21.343151;
  old n18 n9phi²21.143265, old D141+n6min21.128359, old n21 n9phi²+L3
  21.067758, old D141+n9best21.253742,n24new²21.4968. Products ratio
  Rphi-weighted avg of factor ratios ⇒ cannot exceed best factor. w1 archive
  197 valid RREFs top D133,D143,D153new; no ratio>22; no universal proof.
- D133 K rows [[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],
  [0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]],identity order,from
  Phase62 w1 archive; rank4/hitting2400 bad0,D133,Z3.2418318034649185,
  H(p)=15.567281192442506,H(Y|X)=3.372522140218853,Iq12.194759052223652,
  target2.196383598737044,Ea3.7298744685886014,Rphi .5640953422540909,R2
  .34586434164697977,RJ.28368175649036,Rfull−.00564941245048,Cfull
  .11183461103109138,ratio21.618258721112877. Rphi higher than D153 so
  adversarial via lower D/Iq, not Rphi record. w5 verified.
- w2: n9C1 all342 rays×6 t=[1e−5,1e−3,.05,.2,.5,.9]=2052 evals + random sparse
  Dirichlet k2..50/uniform/SLSQP k3,5,10 (104 extra)=2156 evals12.2s; best
  remains C1 vertex ratio21.143264863,Rphi.429682791139,Iq9.08489705994; best
  ray12.011375 t.9,c168,Rphi.75135,Iq9.02475. C0 rays2052 evals6.1s best ray
  11.852984; C0 extras cut un-saved. C2/C3/C4 vertices only (C3 19.34905,C4
  19.22456,C2 19.02796,C0 17.70575). n12 vertices D15321.4968 max. No q
  exceeded vertex/no Rphi≤0; small-t ratio decreases; no unbounded ratio
  evidence. Coverage incomplete flagged (C1 complete rays+104; C0 rays only;
  sparse SLP k≤10; no dense343;no n12 mixtures). w2 docs present.
- w4:17 crystals+14 products independent;max21.496772364529 D153new,min
  17.705751583682 n9C0; coset n9C1 base21.143264862;462 single-coset+random
  sparse q max ratio20.9255661722 (k2 support[33,297],weights[.99947331,
  .00052669],Rphi.43410035562,Iq9.08379571692,minRphi), no q increased ratio;
  no blowup. docs present.
- w3: exact Iq+Rphi+G(q)=H(p)−target(q),G=ΣqE[H(row)−φ(C)]≥0; Iq≤H(p)−
  target−Rphi; ratio≤(H(p)−target)/Rphi−1; H(p)=(n−k)ln7+H(q),Hq≤3ln7.
  Pure D153 no-G bound22.60 (actual21.50),gapG.617050261; C=23 rigorous no-G
  pure,C=22 needsG; mixtures loose37–40; if Rphi≥cn,C≤ln7/c−1≈40.77. Observed
  17.71–21.62; C≈21.62 empirical,C22 conservative finite; no universal C.
  Proof routes: joint entropy/collision+G,Hq control;q-simplex lower bound
  Rphi(q)≥R0(K);per-symbol Rphi≥cn;spectral/Λ bridge;finite-K interval/LP/
  branch over q∈Δ343—none done. No all-n proof;docs present.
- w5 semi-audit final pass:true,audit_complete:true: D133 archive verified
  max ratio21.618258721; w2 coverage incomplete flagged; w4 coset verified;
  w3 qualitative; n18/n21 samples not all independently computed; no Rphi≤0/
  no blowup; no finite-only Θ.
- Open: no ratio explosion/Rphi→0; max21.6183 D133,D14321.5395,D153 primary
  21.4968; no coset q beat vertices; C≈21.62 fits tested,no proof/uniform C;
  D133 not Rphi record; dense343/n12 mixtures incomplete; Rphi positivity/
  all-n proof absent; float64 only;no exact/interval cert;no finite-only Θ
  claim;corridor unchanged.
