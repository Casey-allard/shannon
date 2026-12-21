# c7-v-w1 — Phase-11 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 11 (goal round 10), shared
task-103, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase11/pod_v_verify/c7-v-w1/`; phase0–10 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase10_baseline.md`, `submission_phase10_baseline.md`;
phase10 hash baseline `outputs/phase10_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-11 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Carried exact α(Q_H²)=21 (α(G′)=20 finite relation), no size-22 code; no
Phase-11 counterexample.** Finite only; θ(Q)=5.21675 unchanged.

Phase-11 focus findings:
* **CE lower-bound uniform positivity is REFUTED (for every c>0), while the
  CE inequality itself remains valid.** Exact global minimizers at u1 —
  uniform p on F7^n (n≥2), p1⁴, H×H, H³ — have
  `M_bin=Σp h_bin(p_x/m)−nΛln(1/s)<0`: uniform n3 **M_bin=−.59025035525**
  (c=−.19675011842); uniform n2 −.08683245115; n4 −1.03921421129;
  n5 −1.43594052453; p1⁴ −.02290663792; H×H −.213078; H³ −.671861 (Pod E
  values). CE inequality H−L≥M_bin holds but gives a negative lower bound;
  true H−L=2.23994>0 at uniform n3, so this is **not** a counterexample to
  the entropy gap/H−L>0 or weak TRMI; it refutes the intermediate target
  `M_bin≥cn` for all global minimizers and corrects Phase-10 wording
  "positive at all known candidates". Pod S w2 also finds negative M at n3
  face vertices (max-atom −.01113, random −.04212) though true H/collision
  pass. No proof of weak TRMI/entropy gap/counterexample to H≥L+cn.
* **Exact n2 u1 max-atom/entropy theorem audited (new rigorous finite bound):**
  p∈P2 at u1 ⇒ Wp=θ^-2 1; t=θ²p ⇒ Wt=1, t≥0, diagonal1 nonnegative ⇒
  t_x≤1 ⇒ **p_x≤θ^-2=.0908519722822** exactly (no LP tolerance).
  Entropy fill with cap m=θ^-2: k=11, r=.0006283048955 ⇒
  **H(p)≥2.40164893935209 > L2=2lnθ=2.39852377516012** (margin+.0031251642).
  But target (17/16)L2=2.54843151111 is NOT reached (gap−.14678257), and
  collision/Rényi-2 target remains open; finite n2,u1 only; no uniform c>0
  all-n/window proof; no Θ implication.
* **n=2 global optimality not certified; nonproduct KKT candidates only
  local.** Pod A exact rational KKT candidates m2<m1² at s=.56,.58,.60
  (supports21/20/20; m values .09116299813,.09226538771,.09325707017; exact
  positive p, zero on-support residual, positive off-support slack,
  λ_min(W_tangent)>0). Own exact Fraction check: m2<m1² strictly at all
  three. But global certification open: K1 lower bounds .09108036/.09195460/
  .09276517, gaps 8.26e-5/3.11e-4/4.92e-4, K1_certified false; DNN lower
  θ^-2=.09085197 below; SOS K1 at s=.56 infeasible; Pod A w4 no new global
  cert within1e-6. No certified-global nonproduct minimizer proof or global
  counterexample.

---

## 2. Detailed audits / receipts

### CE uniform counterexample (own independent exact/Decimal audit)
`scripts/audit_ce_phase11.py` → `outputs/ce_phase11_audit.json`.
At u1: W PSD; W1=(1+2u)=7/θ row sum; uniform p n3 gives
W^⊗3p=(7/θ)^3/343 1=θ^-3 1; p^TWp=θ^-3; Wp=m1 ⇒ exact global minimizer.
H=ln343=5.8377304472; L=3lnθ=3.59778566274; H−L=2.23994478443>0.
r=p_x/m=θ³/343=.106464382709; h_bin(r)=.339058823407;
Λ=E_q[a]/n=2u/(1+2u)=.526047541801; nΛln(1/u)=.929309178658;
**M_bin=.339058823407−.929309178658=−.590250355251**; c=M/3=
−.196750118417<0. CE inequality 2.23994≥−.59025 true; negative floor.
Pod E w2/w3/w4 independently report uniform n=2..6, p1⁴, H×H, H³ negative;
Hdef positive; h1 variant fails at hyperplane too. Pod S w5 CE audit PASS
with discrepancy noting uniform/coset negative; true gap/collision not
refuted. Pod S w4 Gibbs theory table agrees.

### n2 exact max-atom + entropy (own audit)
`outputs/ce_phase11_audit.json` + Pod S w3 exact_t_bounds read-only.
t=θ²p ⇒ Wt=1; diagonal1, nonnegative ⇒ t_x≤1 ⇒ p_x≤θ^-2 exact.
Entropy fill k=11,r=1−11θ^-2 gives
Hmin=2.401648939352093>L2=2.398523775160116 (margin+.003125164192);
(17/16)L2=2.54843151110762; gap−.146782571756. Exact algebraic upper bound,
no LP tolerance; finite n2/u1 only; not target17/16/collision/uniform c.

### n2 KKT/nonproduct/global status (own) 
`scripts/audit_n2_phase11.py` → `outputs/n2_phase11_audit.json`.
Pod A w4 `phase11_summary.json`: exact rational KKT at s=14/25,29/50,3/5:
m=13190812676266797/144694809804295625, 60526034141811/655999347571844,
143104/1534511; own Fraction compare to m1²=(1+s−s²)²/(5−s−s²)²:
m2<m1² strictly (diffs ~7.4e-5,4.77e-4,9.49e-4). min_p>0, offslack>0,
λ_min W tangent .12427/.10974/.09626. K1 lowers .09108036/.09195460/
.09276517 gaps8.26e-5/3.11e-4/4.92e-4; K1_certified false; DNN lower
.09085197 below; w2 SOS K1 s=.56 status infeasible; w5 DNN rational
certificate artifact incomplete/truncated at snapshot and even if complete
DNN lower <candidate. Hence nonproduct m2<m1² is exact strict-local/KKT
evidence only, **global optimality not certified**; no global n2 exact value.
No counterexample to global nonproduct either.

### Other Phase-11 status
* Pod E w1/w2/w3/w4 refute CE uniform positivity; w1 product global margins
  negative (p1⁴−.022907; H×H−.213078; H³−.671861); no weakTRMI/entropy-gap
  proof; no counterexample to true floors.
* Pod S w2 t-space counterexample search: no violation of H/collision;
  CE negative at some face vertices. w3 exact n2 bound above. w5 CE audit
  PASS with discrepancies note negative CE at uniform/cosets; true H−L>0.
* Pod A no proof/counterexample; CE obstruction w3 confirms uniform n2/n3
  negative; n2 exact KKT only local; DNN/K1 gaps; no global cert. w1/w4
  searches no better global candidate.
* Carried weak-TRMI conditional integration intervals consistent and all
  conditional upper<θ; boundary β≤.093411091947; linear-K ratio≥.0817265571;
  ratio→0 impossible linear; nonlinear open. α(Q_H²)=21 carried exact.
* No new Θ bound; corridor unchanged.

---

## 3. Files / receipts

```
c7-v-w1/
├── README.md, README_phase10_baseline.md, submission.md,
│   submission_phase10_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase11.py, audit_phase11_claims.py,
│           audit_ce_phase11.py, audit_n2_phase11.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried scripts)
└── outputs/ selftest_phase11.json/txt, phase11_claim_audit.json/txt,
    ce_phase11_audit.json/txt, n2_phase11_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase10_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof of Θ(C7)/equality/strict bound. Phase-11:
CE uniform-positivity target **refuted** at exact global minimizers (uniform
n≥2, p1⁴, products) while CE inequality valid; no counterexample to true
entropy gap H−L>0 or weak TRMI; no proof of any positive uniform β. Exact n2
u1 max-atom bound proves H≥2.40164894>L2 (finite, below17/16 target); n2
nonproduct m2<m1² exact KKT local only, global certification open. Carried
α(Q_H²)=21 exact valid; no new Θ bound; corridor unchanged.
