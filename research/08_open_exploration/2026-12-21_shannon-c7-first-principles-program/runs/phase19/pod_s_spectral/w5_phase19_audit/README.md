# w5_phase19_audit — Phase 19 independent audit of tangent-cubic Q_C0

**Worker:** `c7-s-w5` · **task-127** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase19/pod_s_spectral/w5_phase19_audit/`.

## Files
- `scripts/tangent_audit.py` — verifies target=Ea ln(1/u1), C_full/R_full/target and Q_C0 tangent relation from our Phase18 independent evaluator; cross-checks w1/w4; writes `outputs/tangent_audit.json`.
- `outputs/tangent_audit.log`, `outputs/verify_phase19_audit.json`.

## Certified results
- **Definitions:** C_full=Σ_x p_x Σ_y K_x(y)²; target=nΛln(1/u1)=E_q[a]ln(1/u1); correct tangent lower bound **Q_C0(p)=1−ln C0−C_full/C0−target**. Identity target−E_q[a]ln(1/u1) residual <1e-12 all cases.
- **H n3:** C_full=.587847182779, target=.450037047006, R_full=.081251211089; **Q_C0=1(H)=−.037884229785**; **Q_C0=C_full(H)(H)=+.081251211089>0**, equal R_full.
- **p1:** C=.709737283274, T=.137860497579, Rf=.204999903400; Q1=.152402219146, QC=.204999903400.
- **p2:** C=.612973524595,T=.228518858260,Rf=.260914675613; Q1=.158507617145,QC=.260914675613.
- **p1³:** C=.357513840491,T=.413581492738,Rf=.614999710200; Q1=.228904666771,QC=.614999710200.
- **p1×p2:** C=.435050164065,T=.366379355839,Rf=.465914579012; Q1=.198570480095,QC=.465914579012.
- **uniform n3:** C=.047829751776,T=.929309178658,Rf=2.110798232355; Q1=+.022861069566,QC=2.110798232355.
- **H×H n6:** C=.345564310301,T=.900074094011,Rf=.162502422178; **multiplicative C_full(H×H)=C_full(H)²** diff −2.7e−14; **target additive** diff −2.1e−13; Rfull additive diff2.9e−13; Q1=−.245638404313, QC=.162502422178.
- **p_outer n6 (w4 record):** C=.017538288828,T=1.858618357316,Rf=2.184750497754; Q1=−.876156646144,QC=2.184750497754 (not independently recomputed by w5; support16807).
- **Tangent relation verified:** Q_C0(p)≤R_full(p) on C0 grid for all cases; equality at C0=C_full to <1e-12; Q is the convexity tangent line.
- **Worker audit:** w1 roots for H/uniform/p1³/p1×p2 match our tangent Q; known C0 intersection [0.402909,0.905590]; no counterexample. w4 points match H/uniform/H×H within1e-12; best single C0 over five known points C0=.40488175, min L=.00222474>0; common interval [.402909,.405824]; only known points, no global proof. w1's outer_stats refer to a different outer object than w4 p_outer; do not conflate.
- **Formula discrepancy flagged:** w4 records assigned literal Q=m²(1−lnC0)−(m²/C0)Σ−ln(1/s)Σ_energy differs from correct tangent line; lead's expected H numbers match correct Q_C0 used here. `pass:true`, discrepancies empty. No finite-only Θ claim.
