# c7-v-w1 — Phase-14 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 14. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-114. **Write scope:** only
`runs/phase14/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase13_baseline.md`, `submission_phase13_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried exact **α(Q_H²)=21 (α(G′)=20 finite relation)**; finite only.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Sequential row-entropy / scalar collision bound

Own `scripts/audit_row_entropy_phase14.py` →
`outputs/row_entropy_phase14_audit.json`. Definitions verified: K_x(y)=
p_yW_xy/m; q_i(y_i|x,y_<i)=Σ_suffix K_x(prefix,y_i,suffix)/prefix mass;
H(Y|X)=Σ_i E H(q_i); H−L=H(Y|X)−E_q[a]ln(1/s); C_i=Σq_i²; φ(C)=min
7-symbol entropy with collision C (two-level minimizers, φ≥−lnC≥1−C);
target=E_q[a]ln(1/s); Rφ=ΣEφ(C_i)−target.
Own pilot matches lead exactly: p1 Eφ.46581743,target.13786050,Rφ
+.32795693,EH.46623639,gap.32837590,loss.00041897; p2
.66020421/.22851886/+.43168535/.67652935/.44801049/.01632514;
p1² .93163486/.27572100/+.65591386/.93247279/.65675179/.00083793;
p1³ 1.39745229/.41358149/+.98387080/1.39870918/.98512769/.00125690;
p1⊗p2 1.12602164/.36637936/+.75964228/1.14276574/.77638639/.01674410;
H u1 .60252771/.45003705/+.15249066/.74407168/.29403464/.14154397;
H s=.6 .65960992/.46231146/+.19729846/.82138353/.35907207/.16177361;
uniform n1/2/3 Rφ +.73993289/+1.47986578/+2.21979867. Chain-rule residual
≤2e-15. Per-level H C=[.58784718,1,1], Eφ=[.60252771,0,0], EH=
[.74407168,0,0]; p1/p1²/p1³ EC=.70973728 each; p2 .73972229,.85066665.
Pod E w2: 76 points all Rφ>0, any_R≤0 false; min+.15249066 at H n3 u1;
min per n n1+.32795693,n2+.35922273(S20 s=.6),n3+.15249066. Pod E w4:
21 points all positive (H×H+.304981326,Hdef+.19729846,S20+.35922270,
S62+.40748063,S65+.42944104,p*+.48309750); no Rφ≤0. w1 19 rows positive;
w5 PTC pass within6e-6. w3 theory: Rφ tensorizes additively; R₂ positive
(H+.08125121); R₁ negative at H (−.03788423) so 1−C bound insufficient;
deterministic-adjacent conditionals at H levels i=2,3 (C=1,φ=0 vs positive
target) obstruct per-coordinate proof. **No uniform c proof; no counterexample.**

## 2. m=4 Q_H² codes

Own `scripts/audit_qh2_codes_phase14.py` →
`outputs/qh2_codes_phase14_audit.json`. G=A_E_1123:343 vertices, symmetric,
zero diagonal, degree80,edges13720; witness15 independent; product225 all
25200 pairs conflicts0 (independent in G⊠G); H=<1,1,2,3> size7,H∩D4={0};
lift49·225=11025; target226→11074,248→12152.
Pod S w2: best_size225, found_gain_over_product false, no code≥226; no new
upper claim. Row-fibre 14798 cliques LP upper321.5625; 120s MILP incumbent
310, dual upper320; above225, not tight. w3 structural46 sampled maxsets:
private independent size≤1, no construction>225, no product-optimality
proof. w4 corrected theta_prime: θ=17.30745617218466,θ'=17.307456172184615
tight; θ'(G²)=θ(G²)=θ²=299.548039152, α(G²)≤299; no Schrijver improvement.
Thus **225≤α(Q_H²)≤299 exact open**; no α≥260/290/300 claim; no θ-tightness
proof; no counterexample.

## 3. Carried corrections/results

Phase13 exact m4 α: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,(1,1,1,3)=15,
(1,1,1,2)=15; deg68 (0,1,1,2)∈{14,15}; non-tight (0,1,1,3)=14,(0,0,1,2)=10.
α(Q_H²)=21 exact Phase9; finite only. α(C7⁴)=108 NOT exact/never upper;
authority108≤α≤112,Lean114; lift upper m≤16. Phase12 n2 B&B LB1/16 invalid;
correct LB0; Phase11 lower .0908519569864053 valid separately; n2 global
open. CE uniform-positivity refuted, Fourier-width refuted carried; no new
proof/new Θ bound.

## 4. Receipts

`outputs/selftest_phase14.json`, `outputs/phase14_claim_audit.json`,
`outputs/row_entropy_phase14_audit.json`, `outputs/qh2_codes_phase14_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
