# c7-v-w1 — Phase-20 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 20. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-131. **Write scope:** only
`runs/phase20/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase19_baseline.md`, `submission_phase19_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Critical mixture R_full correction

Own `outputs/mixture_rfull_audit.json` / `scripts/audit_certificates_phase20.py`.
Mixture p=0.8 uniform(H×H)+0.2 uniform(H2×H2), H=ker(1,2,3),H2=ker(1,2,4)
per block; support4753 normalized. W6p row mass constant m=θ^-6=.000749899526196
(dev7.6e−19). **C_full=m^-2 Σ p_xp_y²W_xy² with W²=s^{2a} =.199885639488**;
μ=2.049388510089,Λ=.341564751681,target1.206808258269; **R_full=.403201620267**,
per n **.067200270044 > c_H=.027083737**; R_full−6c_H=.240699198>0.
Prior .11489899/.26667963 came from double p_y in row entries (w1*w2*p6[y]
then multiply p[y]); peer w2 W¹ gave Cfull .381298/Rfull −.2426345 (false
negative). **c_cap=.0191498317 is UNFOUNDED/retracted; corrected per-n cap
of mixture=.067200270; H remains tightest known per-n R_full .0812512111/3.**
Corrected E w1 mixture: EZ=.1810153742,R_rep=.5023650529 (not own recomputed),
Cfull=.1998856395,Rfull=.4032016203,rootA .711868/rootB .786078 at cH.
Stale E w2 potential_mixture (mix=HxH values,c_cap_old) must not be cited.

## 2. Bellman potentials

Finite-DAG W_A=E[remaining C-product],W_B=E[remaining path probability]
harmonic eigenvalue1; V_rho=W/ρ^remaining gives TV=ρ³V exactly, terminal1,
root=e^{−R+cn}; root≤1 iff R≥cn; normalized super-solution equivalent to
target (not independent shortcut). Current E w1 LP after fix: min_root=
harmonic_root with root_slack~0: p1 .8370125904,p1² .7005900764,p2 A
.8192297677/B .8132252061,H u1 .9999999999999976≈1,p1³ .5864027146,p1⊗p2
A .6857056300/B .6806797363,uniform .1313950268,S62 .8591732202,S65
.8434432368,p* .8633163594; H×H≈1.0000000000002; mixture rootB .786078/A
.711868. All tested roots≤1 at cH (float tolerance at H/H×H saturation).
Earlier E w1 snapshot reversed LP constraint sign giving spurious
min_root0/negative slack; fixed before final, not a certificate.
E w4 corrected: min known H .0812512111/cap .027083737; mixture_search best
λ0 H×H; roots_gt1_cH only H×H 1.0000000178 float. V≡1 fails positive-prob
p1 family prefixes (max ratio1.640224); no positive-prob cycle with
R_rep/R_full≤0 found. Operators A(C_j) controls E[Z]/R_rep; B(q_j(Y_j))
controls C_full/R_full; no universal V/ρ proof/certificate across all
global minimizers.

## 3. SOS / Handelman certificates

Q_C0=1−lnC0−C_full/C0−target≤R_full valid; H Q(1)=−.03788423 (R1/1−C
failure), Q(C_full)=+.08125121=R_full; C0*=.40488175, min sampled tangent
.00222474 at H. **Pod S w1: NO actual SOS/Handelman certificate and no
dual gap; symmetry-reduced degree3 Handelman LP has586 nonnegative orbit
variables (group order16464, orbit counts [1,1,20,564]), equality
constraints NOT assembled, LP/SDP NOT RUN, no PSD matrices/objective/gap/
dual/separation vector.** Pod S w2: no SOS/moment SDP solved, no PSD/
rational certificate/dual direction; 39 sampled candidates L>0 min
+.00222473893 at H; dense degree4 Gram 59,340 monomials/1.76e9 entries;
not run. w3 no Q<0 at C0*, min .002224761, no n6 nonproduct recompute, no
SDP/B&B/dual; w4 local/symmetry p_outer isolated, no family; w5 PASS
confirms formula/values/no certificate. No exact rational/PSD/Handelman/
dual proof and no polynomial counterexample; sampled positivity only.

## 4. Carried

R_full valid≤H−L, not ordered vsR2 generally; R_J≤R2≤Rφ≤H−L; sampled
positive H R_J=R_full=.0812512111,H×H .1625024222; no uniform/global proof.
Support bound refuted at H×H n6 (EL2.196965>EH1.488143;Sgap1.296891>gap
.588069). m4 Q_H² best225,no code≥226; **225≤α(Q_H²)≤299** (θ²299.548039152,
θ′=θ no improvement;rowfibre LP321.5625/MILP dual320 weaker); no
α≥260/290/300 or θ-tightness proof. α(Q_H²)=21; Phase13 exact α
1123=15,0123=14,1122=14,1113=15,1112=15; deg68∈{14,15}; nontight0113=14,
0012=10. α(C7⁴)=108 never upper; Phase12 n2 LB1/16 invalid/correct0;
Phase11 lower .0908519569864053 valid separately; CE/Fourier refutations
carried; no new Θ bound.

## 5. Receipts

`outputs/selftest_phase20.json`, `outputs/phase20_claim_audit.json`,
`outputs/certificates_phase20_audit.json`, `outputs/mixture_rfull_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
