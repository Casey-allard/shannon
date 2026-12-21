# c7-v-w1 — Phase-14 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 14 (goal round 13),
shared task-114, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase14/pod_v_verify/c7-v-w1/`; phase0–13 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase13_baseline.md`, `submission_phase13_baseline.md`;
phase13 hash baseline `outputs/phase13_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-14 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

* **Sequential full-row entropy / scalar collision bound R_φ survives all
  tested points (positive) but is UNPROVED uniformly; no counterexample.**
  Own independent implementation reproduces all 10 lead-pilot rows exactly
  (to displayed digits; chain-rule identity residual ≤1e-15). Pod E w2 76
  points all R_φ>0; minimum **+.15249066** at H n3 u1 (per-n c=.05083022);
  Pod E w4 21 points all positive; H×H n6 R_φ=+.304981326 (=2 R_φ(H));
  Hdef s=.6 +.19729846; n2 S20 +.35922270; S62 +.40748063; S65 +.42944104;
  p* +.48309750; uniform n1/2/3 +.73993289/+1.47986578/+2.21979867; p1
  +.32795693, p2 +.43168535, p1³ +.98387080, p1⊗p2 +.75964228. No R_φ≤0
  found. Analytic proof absent: R_φ tensorizes additively (unlike binary
  row bound), R₂=ΣE(−ln C_i)−target positive on checked points, but R₁
  (1−C bound) is negative at H (−.03788423); per-coordinate conditionals can
  be deterministic adjacent (`p=1,C=1,φ=0` vs positive target) at H levels
  i=2,3. Cross-coordinate/prefix structure required; no uniform c proof.
* **m=4 Q_H² code search (G=Q_H rep(1,1,2,3), α(G)=15 exact, θ=17.30745617):
  best verified code remains product 15×15=225; NO code ≥226 found.**
  Own verification: G 343 vertices degree80 edges13720; α=15 witness
  independent; product A×A size225 all 25200 pairs 0 conflicts; lift to C7⁸
  size49·225=11025 (targets 226→11074, 248→12152). Pod S search (ILS,
  row-fibre, structured) found no gain; row-fibre clique LP upper321.5625,
  120s MILP incumbent310/dual upper320 (above225, not tight). θ(G²)=θ(G)²=
  299.54803915209 ⇒ integer
  α(G²)≤299; θ′=θ numerically (corrected w4; no Schrijver improvement on
  G²). Thus **225≤α(Q_H²)≤299 exact open**; no α(Q_H²)≥260/290/300 claim;
  no product-optimality or θ-tightness proof; no counterexample.
* **Carried Phase-13 finite results valid:** α(Q_H²)=21 exact;
  m=4 quotient exact α: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,
  (1,1,1,3)=15,(1,1,1,2)=15; deg68 (0,1,1,2) ∈{14,15} (own no16
  kInfeasible187.1s + lower14); non-tight (0,1,1,3)=14,(0,0,1,2)=10.
  **α(C7⁴)=108 NOT exact and NEVER upper** (authority108≤α≤112, Lean114;
  lift upper m≤16). No finite promotion to Θ(C7).

---

## 2. Sequential row-entropy audit details

`scripts/audit_row_entropy_phase14.py` → `outputs/row_entropy_phase14_audit.json`.
Definitions verified: W_s^{⊗n}, p, m=pᵀWp, K_x(y)=p_yW_xy/m,
q(x,y)=p_xK_x(y); q_i(y_i|x,y_<i)=Σ_suffix K_x(prefix,y_i,suffix)/
Σ_{y_i,suffix}K_x(prefix,y_i,suffix); H(Y|X)=Σ_i E H(q_i);
H(p)−L_n=H(Y|X)−E_q[a]ln(1/s); C_i=Σ q_i²; φ(C)=min Shannon entropy of
7-symbol distribution with collision C (two-level minimizers b>a;
φ(1/7)=ln7,φ(.2)=ln5,φ(.5)=ln2,φ(1)=0; φ≥−ln C≥1−C); target
E_q[a]ln(1/s)=nΛln(1/s); R_φ=ΣEφ(C_i)−target.

Own computed pilot table (verified against lead to displayed digits):
| point | Eφ | target | Rφ | EH | gap H−L | loss |
|---|---:|---:|---:|---:|---:|---:|
| p1 n1 u1 | .46581743 | .13786050 | **+.32795693** | .46623639 | .32837590 | .00041897 |
| p2 n2 u1 | .66020421 | .22851886 | **+.43168535** | .67652935 | .44801049 | .01632514 |
| p1² n2 u1 | .93163486 | .27572100 | **+.65591386** | .93247279 | .65675179 | .00083793 |
| p1³ n3 u1 | 1.39745229 | .41358149 | **+.98387080** | 1.39870918 | .98512769 | .00125690 |
| p1⊗p2 n3 u1 | 1.12602164 | .36637936 | **+.75964228** | 1.14276574 | .77638639 | .01674410 |
| H n3 u1 | .60252771 | .45003705 | **+.15249066** | .74407168 | .29403464 | .14154397 |
| H n3 s=.6 | .65960992 | .46231146 | **+.19729846** | .82138353 | .35907207 | .16177361 |
| uniform n1 | 1.04970262 | .30976973 | **+.73993289** | 1.05641799 | .74664826 | .00671537 |
| uniform n2 | 2.09940523 | .61953945 | **+1.47986578** | 2.11283598 | 1.49329652 | .01343074 |
| uniform n3 | 3.14910785 | .92930918 | **+2.21979867** | 3.16925396 | 2.23994478 | .02014611 |

Chain-rule residual EH−(gap+target) ≤2e-15; H n3 u1 per-level E_C=
[.58784718,1.0,1.0], E_H=[.74407168,0,0], E_φ=[.60252771,0,0];
p1/p1²/p1³ levels E_C=.70973728 each; p2 levels .73972229,.85066665;
p1⊗p2 levels .70973728,.73972229,.85066665.
Pod E w2 README/search: 76 tested points, any_R≤0 false, min +.15249066 at
H n3 u1; min per n n1 .32795693(p1), n2 .35922273(S20 s=.6),
n3 .15249066(H u1). Pod E w4: 21 points all Rφ>0; H×H .304981326,
Hdef .19729846, S20 .35922270, S62 .40748063, S65 .42944104, p* .48309750;
no negative. Pod E w1 19 rows all positive; Pod E w5 PTC pass (values within
6e-6). Pod E w3 theory: Rφ tensorizes additively; R₂ positive on checked
points (H .08125121); R₁ negative at H (−.03788423) so simple 1−C bound
insufficient; deterministic-adjacent conditional obstruction at H levels
i=2,3 (C=1,φ=0 vs positive target). No all-n proof; no counterexample to
Rφ positivity/entropy gap.

## 3. Q_H² code audit details

`scripts/audit_qh2_codes_phase14.py` → `outputs/qh2_codes_phase14_audit.json`.
Own checks: G adjacency from Phase12 `A_E_1123.npy` shape343, symmetric,
zero diagonal, regular degree80, edges13720; witness15 distinct conflicts0;
product225 all25200 pairs checked, conflicts0 (independent in G⊠G);
H=<(1,1,2,3)> size7, H∩D4={0}; lift size49·225=11025, target226 lift11074,
target248 lift12152.
Pod S w2: no independent set larger than product found; best_size225,
found_gain_over_product false; full product verified; targets≥226/≥248 not
reached; no new upper bound claimed. Row-fibre maximal-clique model
(14798 cliques): LP upper321.5625; MILP time limit120s incumbent sum310,
dual upper320; above225, not tight. Products saturated: N_closed(A)=all343;
single-row move gains≤0. Structural w3 sampled46 max sets: private
neighbour independent size≤1, no construction>225; no product-optimality
proof. w4 corrected theta_prime: θ=17.30745617218466,
θ'=17.307456172184615 tight; tensor X⊗X feasible for θ'(G²) valueθ²;
θ'(G²)=θ(G²)=299.548039152, α(G²)≤299; only small S_size label discrepancy
flagged by w5 (S_nonzero80, D4 incl0 81). No improvement on G². Thus
225≤α(Q_H²)≤299; exact open; no α≥260/290/300 claim; no θ-tightness
Θ(Q_H)=θ(Q_H) proof; no counterexample.

## 4. Carried corrections (never revert)

α(C7⁴)=108 is NOT exact/never upper; authority only108≤α(C7⁴)≤112,Lean114;
lift upper m≤16. Phase13 n2 B&B correction: Phase12 LB1/16 invalid
(max-seen vs min open); correct LB0; Phase11 rigorous lower
.0908519569864053 valid separately; n2 global open. CE uniform-positivity
refuted (Phase11), wildcard Fourier-width refuted (Phase12) carried; no new
entropy/weakTRMI proof. α(Q_H²)=21 exact carried; finite only. No new Θ bound.

## 5. Files / receipts

```
c7-v-w1/
├── README.md, README_phase13_baseline.md, submission.md,
│   submission_phase13_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase14.py, audit_phase14_claims.py,
│           audit_row_entropy_phase14.py, audit_qh2_codes_phase14.py,
│           audit_weak_trmi_linear_K.py, audit_weak_trmi_conditional.py,
│           run_all.sh, build_certificates.py, selftest.py,
│           hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase14.json/txt, phase14_claim_audit.json/txt,
    row_entropy_phase14_audit.json/txt, qh2_codes_phase14_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase13_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Sequential
row-entropy scalar bound Rφ positive on all tested candidates (own pilot
matches; min +.15249066 at H n3 u1) but unproved uniformly; no counterexample;
per-coordinate obstruction/R₁ negative at H. Q_H² code best225 (product
verified), no≥226; bounds225≤α≤299; no α≥260/290/300/θ-tightness claim.
Carried α(Q_H²)=21 and Phase13 m4 exact closures valid; α(C7⁴)=108 never
used; corridor unchanged.
