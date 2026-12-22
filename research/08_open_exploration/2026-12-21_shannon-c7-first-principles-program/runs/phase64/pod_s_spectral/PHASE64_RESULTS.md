# Pod S — PHASE 64 RESULTS (task-252, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase64/pod_s_spectral/`. **Status:** Phase-64 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** compute I_q/R_phi ratios, search adversarial ratio (large Iq small
Rphi), test whether Iq≤C Rphi plausible; analyze proof route.

# HEADLINE: Iq/Rphi over known crystals ranges 17.71–21.62; max observed
# 21.6182587211 at D133 adversarial-archive crystal (valid rank4/hitting, w5
# verified), above main D153 .559088 record ratio 21.4967723645. No coset-simplex
# adversarial q exceeded vertex ratios; no ratio blowup/Rphi→0 observed.
# Iq≤C Rphi NOT contradicted for known/tested; C≈21.62 fits observed max,
# C=22 conservative for finite tested set. NO proof; uniform all-n C open.

**Definition (Phase6):** I_q=H(p)−H(Y|X)=2H(p)−H(q_joint). Uniform crystal p
on K⊥, |K⊥|=M=7^{n−rankK}, W_xy=u1^{wt}, m=Z/M, row q_x(d)=u1^{wt}/Z:
**H(Y|X)=logZ+target; I_q=logM−logZ−target** (Phase6 equiv nΛln(1/u1)−logm).
General coset q: **I_q=logM+H(q)−Σ_a q_a H(row_a)**. Products additive in Iq,Rphi.

**Main ratio table (uniform crystals):**
| crystal | n,k | Iq | Rphi | ratio |
|---|---:|---:|---:|---:|
| n6 K6r Rphi-min |6,2|6.153054|.296847404|20.7280|
| n9 C0 |9,3|9.143809|.516431575|17.7058|
| n9 C1 bestRphi |9,3|9.084897|.429682791|21.1433|
| n12 D149 negative-R2 |12,4|12.076019|.658238108|18.3460|
| n12 D171 negative order |12,4|11.960252|.631184167|18.9489|
| n12 D141 identity |12,4|12.146233|.573899144|21.1644|
| n12 D141 perm |12,4|12.146233|.569253308|21.3371|
| n12 old D153 |12,4|12.015254|.565016543|21.2653|
| **n12 NEW D153v2** |12,4|**12.018593493**|**.559088280**|**21.496772365**|
| **n12 D133 archive adversarial** |12,4|**12.194759052**|**.564095342**|**21.618258721**|
| n15 new⊕H3 |15,5|15.166342|.711578943|21.3136|
| n18 new⊕n6min |18,6|18.171647433|.855935685|21.230155208|
| n21 new⊕n9bestRphi |21,7|21.103490553|.988771071|21.343151274|
**D143 archive ratio 21.539456720127** (also above D153new; third D133>D143>D153new>D141perm; w1 archive scan197 unique valid RREFs top ratios D13321.61826,D14321.53946,D153new21.49677; no crystal ratio exceeded D133; no counterexample to Iq≤22 Rphi among tested; no universal proof).
Products additive ⇒ ratio is Rphi-weighted average of factor ratios; cannot
exceed best factor ratio. n3/H3 ratio20.6422; n6min20.7280; n9C1 21.1433;
D141perm21.3371; D153v2 21.4968; D133 archive21.6183.

**D133 ADVERSARIAL-RATIO CANDIDATE (verified w1,w5):** K rows [[1,0,0,0,2,0,0,2,
0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,
4,6,4,4]], identity order; from Phase62 w1_deep_anneal/01_deep_state_b archive
(not Phase64 new search). **rank4,hitting2400 bad0,D133,Z3.2418318034649185,
H(p)=15.567281192442506,H(Y|X)=3.372522140218853,Iq=12.194759052223652,
target2.196383598737044,Ea3.7298744685886014,Rphi=.5640953422540909,R2
.34586434164697977,RJ.28368175649035976,Rfull−.005649412450479119,Cfull
.11183461103109138. IQ/Rphi=21.618258721112877** — max observed ratio; Rphi is
not lower than D153 (.564095>.559088), so this is ratio adversarial not Rphi
record. w5 independently verified rank4/hitting bad0/D133/ratio. No Rphi≤0.

---

## 1. w1 known ratio audit + D133 archive validation
`01_iq_ratios.json`: factors/products table; **max among primary known records
D153new ratio21.496772364529036**; min n9C0 17.70575158. Archive scan of197
candidate states found D133 top ratio21.618258721112877 (three equivalent rows
same stats), validated in `02_adversarial_ratio_candidate.json`: rank4,hitting
2400 bad0,D direct133,Iq12.194759052223652,Rphi.5640953422540909,ratio21.61826.
Thresholds: no C contradiction; no ratio>22 observed. w1 docs present.
**Note w5 flagged D133 comes from Phase62 w1 archive, not Phase64 w1 primary
records; ratio higher due lower D/Iq while Rphi slightly higher than D153.**

## 2. w2 adversarial coset q search (n9 C0/C1 etc)
Saved searches: **C1 full rays all342×6 t=[1e−5,1e−3,.05,.2,.5,.9]=2052 evals
plus random sparse Dirichlet k2,3,5,10,20,50/uniform/SLSQP supports k3,5,10;
total2156 evals,12.2s. Best remains C1 vertex q={0:1}: ratio21.143264863,Rphi
.429682791139,Iq9.08489705994.** Best ray ratio12.011375 at t=.9,c168 (Rphi
.75135,Iq9.02475), far below vertex; all rays below vertex. C0 rays342×6=2052
evals6.1s; best ray ratio11.852984 at t=.9,c257 (Rphi.753662,Iq8.93314); C0
extra random/SLSQP cut before save. C2/C3/C4 only vertices: C3 19.349049553,C4
19.224563655,C2 19.027956383,C0 17.705751584. n12 vertices: D153 21.496772365,
D141ordered21.337131464,D171negR2 18.948910302,D149 18.320404360. **No q
exceeded vertex ratio; no Rphi≤0; small-t rays ratio decreases from vertex;
H(q)=O(t log1/t) does not overcome Rphi/row entropy; no evidence ratio grows
unbounded as Rphi→0.** Coverage: C1 complete rays+104 extra; C0 rays only;
C2–C4 vertices; sparse SLSQP k≤10; no dense343 optimization; no n12 mixtures.
w2 docs present.

## 3. w4 independent ratio table and coset check
17 crystals+14 additive products independently computed. **Max ratio
21.496772364529036 at n12 D153new**; min17.705751583681767 at n9C0. Key ratios
H3 20.642238382; n6min20.728003175; n9C1 21.143264862; D141perm21.337131463;
D141identity21.164402854; D171negR2 19.495313?; D149edit18.345974; oldD153
21.265313532. Products new n15 21.313646578,n18 21.230155208,n21 21.343151274;
old n21 21.253741603,D141+K6+line21.055582979;negative-R2 products18.76–20.17.
Coset q n9C1: base ratio21.143264862;342 single-coset mixtures ε1e−3 +120
random sparse q(k2–8): **max ratio20.9255661722 (k2,support[33,297],weights
[.99947331,.00052669],Rphi.43410035562,Iq9.08379571692), min Rphi .434100356;
no q increased ratio or lowered Rphi.** No ratio blowup; no Rphi≤0. w4 docs
present.

## 4. w3 bridge theory/proof route (complete; docs present)
Exact accounting: for general coset q, Iq=logM+H(q)−Σ_c q_c H(row_c),
Rphi=Σq Eφ−target; define nonnegative gap G(q)=Σq E[H(row)−φ(C)]≥0
(H(row)≥φ(C) from φ=min entropy). Since Σq Eφ=Rphi+target:
**I_q+R_phi+G(q)=H(p)−target(q)** exactly. Hence
**I_q≤H(p)−target(q)−R_phi; I_q/R_phi ≤ (H(p)−target(q))/R_phi−1.**
Also φ≥−lnC⇒Rphi≥R2;G≥0. H(p)=(n−k)ln7+H(q), H(q)≤3ln7; pure cosets Hq=0.
Using H(p)≤nln7: ratio≤nln7/Rphi−1; if Rphi≥c n ratio≤ln7/c−1 (~40.77 at
c=.04659069). Pure rank4 n12 D153: (logM−target)/Rphi−1=22.60 (actual21.50);
gap G=.617050261 at D153 accounts for difference; C=23 rigorous from no-G bound
for exact pure values, C=22 needs G/sharper. Mixtures add Hq up to3ln7 causing
loose crude bounds37–40 (ignore target/G/unproven mixture min). Observed ratios
17.71–21.62; C≈21.62 empirical, C=22 conservative finite-data; no universal C
proved. Proof routes: (1) joint entropy/collision inequality H(p)−target≤
(C+1)Rphi+G, control H(q) vs Rphi/G; (2) q-simplex lower bound Rphi(q)≥R0(K)>0
all q (Phase48/58 open), crude C~37 for D153 K; (3) per-symbol Rphi≥cn⇒
C≤ln7/c−1; (4) spectral/Λ bridge Iq=nΛln(1/u1)−logm, no theorem; (5) gap G
control; (6) finite-K interval/LP/branch lower bound of Iq−C Rphi over q∈Δ343
with b* lower φ and H(row) bounds—not done. Limits: no universal/fixed-K
Iq≤C Rphi proved; C may exceed22 for untested mixtures; Rphi positivity/global q
min open; no all-n proof; no finite-only Θ. docs present.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: D133 archive candidate
independently verified rank4/hitting bad0/D133,Iq12.194759052223652,
Rphi.5640953422540909,ratio21.618258721112877 > D153 ratio21.4967723645; from
Phase62 w1 archive not Phase64 primary scan; Rphi higher than D153, so ratio
higher due lower D/Iq; valid max observed ratio21.6183, still no blowup. w5
flagged w2 n9 search coverage incomplete/early output; w4 coset ratio verified
from outputs; w3 identity/bounds qualitative; n18/n21 sample Iq not all
independently computed by w5. w1/w2/w3/w4 docs present. **Open:** no ratio
explosion/Rphi→0; max observed ratio21.6183(D133); D153 primary max21.4968;
no coset q beat vertices; C≈21.62 fits finite tested set, no proof/uniform C;
D133 not Rphi record (.564095>.559088); dense343/n12 mixture optimization
incomplete; Rphi positivity/all-n proof absent; float64 only; no exact/interval
cert; no finite-only Θ; corridor unchanged.

## 6. Files
`PHASE64_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_ratios_known/`,
`w2_adversarial_q/`, `w3_bridge_theory/`, `w4_independent_ratios/`,
`w5_phase64_audit/`.
