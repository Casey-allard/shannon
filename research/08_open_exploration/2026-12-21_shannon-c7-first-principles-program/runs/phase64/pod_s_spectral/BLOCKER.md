# Pod S — Phase 64 BLOCKER/HEADLINE (task-252, tree-6be26c8968d658d3)

**Iq/Rphi over known crystals ranges17.71–21.62. Max observed ratio
21.618258721112877 at D133 adversarial-archive crystal (valid rank4/hitting
verification w1,w5), above main D153 .559088 record ratio21.4967723645 and D143
21.539456720127. No coset-simplex adversarial q exceeded vertex ratios; no
ratio blowup/Rphi→0 observed. Iq≤C Rphi NOT contradicted for known/tested;
C≈21.62 fits observed max, C=22 conservative for finite tested set. NO proof;
uniform all-n C open. No Rphi≤0 counterexample.**

**Definitions:** Phase6 Iq=H(p)−H(Y|X); uniform crystal on K⊥,M=7^{n−rank},
W=u1^wt, Z=sum_D u1^wt, m=Z/M: H(Y|X)=logZ+target, **Iq=logM−logZ−target**
(Phase6 eq nΛln(1/u1)−logm). General coset q: **Iq=logM+H(q)−Σq_a H(row_a)**;
Rphi=ΣqEφ−target. Products additive in Iq,Rphi.

**Main table:** n6min Iq6.15305394,Rphi.296847404,ratio20.7280; n9C0 Iq9.14380917,
Rphi.516431575,ratio17.705751584; n9C1 Iq9.08489706,Rphi.429682791,ratio
21.143264863; n12 D149neg Iq12.07601936,Rphi.658238108,ratio18.345974;n12
D171negorder Iq11.96025216,Rphi.631184167,ratio18.94891; D141 identity
Iq12.14623267,Rphi.573899144,ratio21.164403;D141perm Iq12.14623267,Rphi
.569253308,ratio21.337131;oldD153 Iq12.01525394,Rphi.565016543,ratio21.265314;
**new D153v2 Iq12.01859349,Rphi.559088280,ratio21.496772365**; **D133 archive
Iq12.19475905,Rphi.564095342,ratio21.618258721**; **D143 archive ratio
21.539456720**; n15 new Iq15.16634211,Rphi.711578943,ratio21.313647; n18 new
Iq18.17164743,Rphi.855935685,ratio21.230155; n21 new Iq21.10349055,Rphi
.988771071,ratio21.343151; n18 old n9phi² Iq18.16979412,Rphi.859365582,ratio
21.143265; n18 old D141+n6min ratio21.128359; n21 old n9phi²+L3 ratio21.067758;
n21 old D141+n9best ratio21.253742; n24=n12new² ratio21.4968. Products ratio
Rphi-weighted average of factor ratios ⇒ cannot exceed best factor. **w1 Z
discrepancy:** direct n9 Z=2.4159773526 (matches Phase30), not3.2418318 (that is
n12 Z); n12Z3.24183180346,n6Z1.8005087624,n3Z1.3418303777; use correct n9 Iq.

**D133 ADVERSARIAL RATIO CANDIDATE (w1,w5 verified):** K rows [[1,0,0,0,2,0,0,2,
0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,
4,6,4,4]],identity order, from Phase62 w1_deep_anneal/01_deep_state_b archive
(not Phase64 new search). **rank4,hitting2400 bad0,D133,Z3.2418318034649185,
H(p)=15.567281192442506,H(Y|X)=3.372522140218853,Iq=12.194759052223652,target
2.196383598737044,Ea3.7298744685886014,Rphi=.5640953422540909,R2
.34586434164697977,RJ.28368175649036,Rfull−.00564941245048,Cfull
.11183461103109138,ratio21.618258721112877.** Rphi higher than D153 (.564095>
.559088), so ratio adversarial via lower D/Iq, NOT lower-Rphi record. D143 also
above D153new; w1 scanned197 unique valid RREFs top ratios D13321.61826,
D14321.53946,D153new21.49677; no crystal ratio exceeded D133; no counterexample
to Iq≤22 Rphi tested; no universal proof. w1/w5 docs present.

w2 ADVERSARIAL COSET q SEARCH: n9 C1 **all342 rays×6 t=[1e−5,1e−3,.05,.2,.5,.9]
=2052 evals + random sparse Dirichlet k2,3,5,10,20,50/uniform/SLSQP k3,5,10
(104 extra)=2156 evals12.2s; best remains C1 vertex q={0:1}, ratio
21.143264863,Rphi.429682791139,Iq9.08489705994.** Best ray ratio12.011375 at
t=.9,c168 (Rphi.75135,Iq9.02475), far below vertex; all rays below vertex. C0
rays342×6=2052 evals6.1s best ray ratio11.852984 t.9,c257 (Rphi.753662,Iq
8.93314); C0 extras cut before save. C2/C3/C4 only vertices: C3 19.349049553,
C4 19.224563655,C2 19.027956383,C0 17.705751584. n12 vertices D15321.496772,
D141ordered21.337131,D171negR2 18.948910,D149 18.320404. **No q exceeded
vertex ratio; no Rphi≤0; small-t rays ratio decreases; H(q)=O(t log1/t) does not
overcome Rphi/row entropy; no evidence unbounded ratio as Rphi→0.** Coverage C1
complete rays+104 extras; C0 rays only;C2–C4 vertices;sparse SLSQP k≤10; no
dense343; no n12 mixtures. w2 docs present.

w4 INDEPENDENT:17 crystals+14 products computed; max ratio21.496772364529(D153new),
min17.705751583682(n9C0); H3 20.642238,n6min20.728003,n9C1 21.143265,D141perm
21.337131,D141identity21.164403,oldD15321.265314; new n15 21.313647,n18
21.230155,n21 21.343151; old n21 21.253742,D141+K6+line21.055583; negative-R2
products18.76–20.17. Coset n9C1 base ratio21.143264862;342 single-coset mixtures
ε1e−3+120 random sparse q(k2–8): **max ratio20.9255661722 (k2,support[33,297],
weights[.99947331,.00052669],Rphi.43410035562,Iq9.08379571692), minRphi
.434100356; no q increased ratio/lowered Rphi; no ratio blowup.** docs present.

w3 BRIDGE THEORY: exact identity **Iq+Rphi+G(q)=H(p)−target(q)** with
G(q)=Σq E[H(row)−φ(C)]≥0 (H(row)≥φ). Hence **Iq≤H(p)−target−Rphi; Iq/Rphi≤
(H(p)−target)/Rphi−1.** φ≥−lnC⇒Rphi≥R2; H(p)=(n−k)ln7+H(q),H(q)≤3ln7.
Pure rank4 n12 D153: (logM−target)/Rphi−1=22.60 (actual21.50); gapG=.617050261
explains; C=23 rigorous from no-G bound for exact pure values,C=22 needs G/
sharper. Mixtures add Hq up to3ln7 giving loose crude37–40. If Rphi≥cn ratio≤
ln7/c−1 (~40.77 at c=.04659069). Observed ratios17.71–21.62; C≈21.62 empirical,
C=22 conservative finite set; no universal C proved. Proof routes:(1) joint
entropy/collision inequality H(p)−target≤(C+1)Rphi+G/control Hq vs Rphi/G;
(2) q-simplex lower bound Rphi(q)≥R0(K)>0 all q (Phase48/58 open) crude C~37
for D153 K;(3) per-symbol Rphi≥cn⇒C≤ln7/c−1;(4) spectral/Λ bridge Iq=
nΛln(1/u1)−logm no theorem;(5) gapG control;(6) finite-K interval/LP/branch
lower bound Iq−C Rphi over q∈Δ343 with b* lower φ+H(row) bounds not done.
No universal/fixed-K Iq≤C Rphi proved;C may exceed22 untested mixtures;Rphi
positivity/global q min open;no all-n proof. docs present.

w5 SEMI-AUDIT final **pass:true,audit_complete:true**: D133 archive candidate
independently verified rank4/hitting bad0/D133,Iq12.194759052223652,Rphi
.5640953422540909,ratio21.618258721112877>D15321.4967723645;from Phase62 w1
archive not Phase64 primary scan;Rphi higher than D153 so ratio higher via
lower D/Iq;valid max observed21.6183,still no blowup. w5 flagged w2 n9 search
coverage incomplete/early output;w4 coset verified from outputs;w3 identity/
bounds qualitative;n18/n21 samples not all independently computed;w1/w2/w3/w4
docs present.

**Open:** no ratio explosion/Rphi→0;max observed21.6183(D133);D14321.5395;
D153 primary21.4968;no coset q beat vertices; C≈21.62 fits tested set,no proof/
uniformC;D133 not Rphi record(.564095>.559088);dense343/n12 mixtures incomplete;
Rphi positivity/all-n proof absent;float64 only;no exact/interval cert;no
finite-only Θ;corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
