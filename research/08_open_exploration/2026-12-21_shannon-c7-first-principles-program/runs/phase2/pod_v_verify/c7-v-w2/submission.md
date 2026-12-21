# c7-v-w2 — Phase 2 submission: independent adversarial audit of Pod S (F_2 closure / Q_H / new closures)

**Worker:** `c7-v-w2` (Pod V, lead `c7-pod-v`; task-63; timeline `tree-6be26c8968d658d3`).
**Target (read-only):** `runs/phase2/pod_s_spectral/` — 108 files; root docs README, LEDGER Q1–Q24, BLOCKER B1–B5, PHASE2_RESULTS, POD_REPORT.md/json, ROSTER at 14:13 EST; worker dirs w1–w5 + lead.
**Machine-readable ledger:** `submission.json` (13 audited entries, 10 doc issues). **Phase 1:** `runs/phase1/pod_v_verify/c7-v-w2/`.

## 0. Bottom line

- **No complete proof exists in Pod S phase 2; no new admissible strict monotone multiplicative invariant/closure with value below θ(C7); corridor unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`. **0 solution claims.**
- **Q_H theta-tightness:** Pod S phase-2 files contain **no Q_H / quotient / coset-line mentions** (grep 0 hits through snapshot); **no Pod S contribution to Q_H theta-tightness** and no closure/spectral-point claim about Q_H to audit. My independent calibration (`scripts/30`, `outputs/30_qh_calibration.txt`): all 8 quotient graphs `Q_H` (`H=<(1,b,c)>`, `bc≡±1 mod 7`) have |S_H|=26, degree 26, Lovász theta SDP `5.216754757` = `θ³/7=5.21675475274` to 4.3e-9, and exact `α(Q_H)=4` (HiGHS MILP optimal for all 8). `Θ(Q_H)=θ(Q_H)` remains OPEN (Pod L phase-2 target); `θ(Q_H)` is an upper bound, not equality; a valid upper bound on Θ(Q_H) must be ≥4 and any claimed strict `<5.21675475` must respect certified code rates (Pod L: greedy 17-set in Q_H² → rate 17^{1/2}=4.123).
- **F_2 wording:** Pod S phase-2 root docs do **not** repeat Phase-1 overclaims; they say "θ-tight rho2 closure" / "numerically θ-tight" only as focus/evidence, and list fixed-level ρ₂ deficits halving as evidence `r_n→1`. No claim that F₂ is a spectral point, no θ-tight theorem. **S0 weighted-C5 compliance maintained:** BLOCKER B4 says a strict weighted-C5 gap gives a new point only for the weighted blow-up category, no C7 conclusion follows; PHASE2_RESULTS §4 says weighted-C5 reduction remains broken/not established; w1 §1.3 re-derives the obstruction; **no relapse** to "weighted-C5 gap ⇒ Θ(C7)<θ".
- **Main new hypothesis (reflexive hom-density monomials) is exactly falsified for F≤5 and its larger-F sub-θ LP extremals are invalid.** All other candidates are killed, θ-tight, prior art, or conditional.

## 1. Verdict ledger (details/checks in submission.json)

| id | object/claim | verdict |
| :--- | :--- | :--- |
| P2-REFLEXIVE-MONOMIALS | `f(G)=∏_F t(F,G^refl)^{e_F}`, `t=hom/n^{|F|}` | **REFUTED** (exact identity → f(C7)≥3.5 for F≤5; larger-F LP sub-θ points invalid on disconnected/random graphs & non-monotone) |
| P2-CLOSURE-OTHER-HYPOTHESES | target/cover closure, catalytic closure, ordinary hom-density monomials, operator norm | **REFUTED** (exact identities/counterexamples; no new point) |
| P2-ASYMMETRIC-CORNER-CLAMBDA | `C_λ(G)=conv(TH(Ḡ)∪λVP(G))` | **REFUTED** (λ>0.7033054 needed for C7<θ; K̄2/C3 validity λ≤1/2; W32.3 product f(C7)f(C7̄)≥7 requires λ≤0.7033054) |
| P2-TENSOR-ROOT-CORNERS | `D_k^A,D_k^B` | **REFUTED as strict engine** (value exactly θ for vertex-transitive; axioms open) |
| P2-SINGLE-CORNER-RIGIDITY | single convex corner at C5 with same value √5 strictly larger than TH | **VALID_FRAGMENT** (numerical two solvers; not a functor; not a Θ bound) |
| P2-ESH-HIERARCHY | exact subgraph hierarchy levels k=3,4,5 | **VALID_FRAGMENT** (C5,C7 = α=2,3 finite-level; C7² k=3,4 = θ²=11.0069157 no drop; k=5 not completed; no closure) |
| P2-INERTIA-BOUNDS | Cvetković inertia bound on C7^n | **PRIOR_ART** (B_n: 3,21,117,825,5853,45765,… roots→7>θ; useless) |
| P2-THETA-PRIME-TYPE-REFINEMENT | w1 candidate `F_{θ'}` | **CONDITIONAL** (finite-level first strict θ'<θ separation; G27 fails; P1–P4/asymptotic gap open; no f(C7)<θ) |
| P2-WEIGHTED-C5-VRANA-OBSTRUCTION | weighted-C5 gap ⇒ only weighted-category point; no C7 conclusion; W32.3 | **VALID_FRAGMENT** (reaffirms S0; w1) |
| P2-OTHER-BOUNDS-AND-PRIOR-ART | θ′, fractional clique cover, H_f, PSD box, G_p, rank closures | **PRIOR_ART** (θ-tight or ≥θ or useless) |
| P2-W5-CERTIFICATIONS | independent exact/numeric rechecks | **VALID_FRAGMENT** |
| P2-QH-THETA-TIGHTNESS-PODS | Q_H contribution check + calibration | **NOT_A_CANDIDATE** (no Pod S Q_H work; independent calibration only) |
| P2-FINAL-ROOT-DOCS-AUDIT | root docs overclaim/S0/F₂ check | **VALID_FRAGMENT** (no late overclaim; minor count/numerical-proof wording issues) |

## 2. Key findings and exact receipts

### 2.1 Reflexive hom-density monomials — full kill
- **Exact algebra (valid):** `I+A_{G⊠H}=(I+A_G)⊗(I+A_H)` ⇒ `t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}` is exactly strong-product multiplicative; monomials `f(G)=∏_F t(F,G^refl)^{e_F}` exactly multiplicative, `f(K_n)=1`, and on edgeless `K̄_m`: `t(F,K̄_m)=m^{-d_F}` (`d_F=|V|-c(F)`; connected F: `d_F=|V|-1`), so validity on all `K̄_m` requires `−Σe_F d_F ≥1`. Positive-exponent monomials fail validity on `K̄_m` (→0 or ≡1). Single negative `1/t(K2)` gives C5 5/3<2, C7 7/3<3; `t(K2,C5)=3/5 > 3/7=t(K2,C7)` for C5≤_cC7 (not cohom-monotone).
- **EXACT IDENTITY (my independent `scripts/32`: all 31 connected unlabeled F≤5 generated from scratch; brute-force hom counts on C6^refl,C7^refl):** `hom(F,C7^refl)/7 = hom(F,C6^refl)/6` exactly for all 31 F. Hence `t(F,C7)=t(F,C6)(6/7)^{d_F}` and `f(C7)=f(C6)·(7/6)^{−Σe_F d_F}`. Validity `f(C6)≥α(C6)=3` and edgeless growth `≥1` give **`f(C7) ≥ 3·(7/6)=7/2=3.5 > θ` EXACTLY**. The LP optimum 3.5 (lead 9-F, w2 all-F≤5, w5 reproduce) is this identity; dual marginals only C6 (−1) and edgeless (−ln(7/6)=−0.15415068...). w2 found the same identity independently. (First failure at F=C6: hom=858 vs 987, (7/6)·858=1001.)
- **Larger F:** w2 extended LP with extras `C6,C7,C8,C9,P6,P7,P8` drops finite-testbed LP to `√10=3.16227766<θ` (and with `f(C7)≥Θ_lo` constraint to `Θ_lo`), **but these extremal monomials are invalid**: w5 exact rational counterexamples on disconnected graphs — extended LP: `K2⊔K1⊔K1` (α=3) f≈0.187, `P3⊔K1` (α=3) f≈1.470; Theta_lo-pinned 0.195, 1.455; lead 9-F: `K3⊔K1` (α=2) f≈0.590, `P3⊔K1` f≈2.847. w2 also: 12 random/connected validity violations (e.g. rand_n9_12 f=0.5286<α=3) and cohom monotonicity violations (conn5_2→conn5_21, 2.0862>2.0); `f(C7)=3.16228<Θ_lo=3.25884` already impossible for a valid upper bound. So no valid strict engine; all-graph validity includes disconnected unions (w2's wider validation omitted them; w5 caught).
- **Root-doc note:** root docs call LP 3.5 "numerical, not exact rational proof"; for F≤5 the numeric LP is explained by the exact identity (my 32 & w2), so the **bound is exact for F≤5** (though the LP solve itself is numeric). Root docs also say "38 connected F≤5" — there are 31 connected F≤5; 38 = 31 + C6,C7,C8,C9,P6,P7,P8.

### 2.2 Asymmetric / tensor-root corners (w4, w5)
- **K̄2 forcing:** C1+C3 force `C(K̄_m)=simplex`, `f(K̄_m)=m`. Wrong-side corners killed (VP: C7 7/3<3; TH: θ(C7̄)=2.1099<3; antiblocker same).
- **C_λ exact kill:** for vertex-transitive G, `f_λ(G)=1/max(1/θ(G), λ α(G)/n)`. C7<θ needs `λ>7/(3θ)=0.7033054213915806`; K̄2 validity/C3 needs `λ≤1/2`; exact gap 0.2033054214. W32.3 product `f(C7)f(C7̄)≥7` holds iff `λ≤7/(3θ)` — exactly opposite to lowering C7. G27 window `[9/14,3/4]` is inside the forbidden region; λ=3/4 deceptive (C7 3.111, G27 6, but K̄2 4/3<2, product 6.564<7). w5 `asymmetric_corner_cert` PASS with exact rational bracket on λ_min. **REFUTED.**
- **Tensor-root D_k^A/B:** value exactly θ for vertex-transitive (C5 √5, C7 θ, C7² θ², G27 9); never below; C2-right/C3/convexity open; strict C5 enlargement `x=(0.8,0.4,0,0,0.4)` verified by two solvers. **Dead as strict engine; axioms open.**
- **Single-corner set rigidity:** conv(TH(C5)∪{x}) strictly larger, max geo 1/√5 (CLARABEL 0.447213595, SCS 0.447213834) — numerical; refutes "tight ⇒ equal TH" for single convex corners; for C1–C4 functors open. Not a Θ bound.

### 2.3 w3 nonconic / ESH / inertia
- **ESH:** C5 k=3,4,5 = 2.00000000 = α(C5) (vs θ=2.236); C7 k=3,4,5 = 3.00000000 = α(C7) (vs θ=3.3177) — strict finite-level drop at n=1; **C7² k=3 = 11.006915728, k=4 = 11.006915716 = θ(C7)²=11.006915699 within +2.9e-8/+1.7e-8 (solver tolerance; NO drop at n=2)**; k=5 not completed (5061 orbits). Finite-level trap: at n=1 ESH=α (known), at n=2 =θ²; no all-n closure; not a Θ bound. w5 esh_recheck PASS (orbit counts C5 2/1/1, C7 4/4/3, C7² 63/627/5061).
- **Inertia (Cvetković, exact cubic-field counts):** C7^n bounds `B_n=n0+min(n+,n−)`: 3,21,117,825,5853,45765,5514885897 (n=12), 1.0148569e25 (n=30); roots 3,4.5826,4.8910,5.3594,5.6686,5.9807,…,6.8163 → 7 > θ; B₂=21>θ²; zeros at n=6,12,30. w5 matches w3 n=1..4. Useless; prior art.
- **θ′, fractional clique cover, rank/box:** θ′(C5)=2.23606798, θ′(C7)=3.31766720, θ′(C7̄)=2.10991631, θ′(C7²)=11.0069274 vs θ(C7²)=11.0069308 (solver-noise equality); χ̄_f(C7^n)=(7/2)^n rate 3.5; H_f(C7)=3.5; Φ_box(C7²)≤11, C7⁴≤147 root 3.482; G_p≥3.512. No sub-θ all-n bound.
- **w5 PSD-box cert exact:** r₊(C5)=r₊(C7)=2, Φ=3; C7² exact integer rank-10 Gram (all 980 nonedges negative; rank mod 1000003=10) ⇒ Φ_box≤11; exact rational θ bracket gives √11<θ; C7⁴ rank-146 witness (all 2,785,160 nonedges negative) ⇒ Φ_box≤147. PSD box not submultiplicative (Φ(C7)²=9<10≤Φ(C7²)); no closure.

### 2.4 w1 weighted-type / θ′ refinement
- **Vrana obstruction:** strict weighted-C5 gap ⇒ spectral point on weighted blow-up `C5[q]` (742 vertices) via G-join + Zuiddam, **not** `f(C7)<θ`; no recorded inequality links C7 to weighted blow-up. W32.3: any spectral point `f≤θ` pointwise satisfies `f(C7)f(C7̄)≥7` and `f(C7̄)≤θ(C7̄)=7/θ` ⇒ `f(C7)≥θ`; strict C7 point needs `f(C7̄)>2.109916264`. Weighted-C5 gap supplies no such value. Known points cross: θ(C5)=√5<5/2=H_f(C5), θ(C7)=3.31767<3.5=H_f(C7), but H_f(G27)≤rank_Q(I−A)=7<9=θ(G27); no single known point realizes inf on all. **Reaffirms S0: weighted-C5 gap is NOT A PROOF ROUTE to Θ(C7)<θ.**
- **Exact types n≤4 (all 120 C5 types):** α=θ=θ′ to ≤2e-10; finite deficits `θ<e^{nλ}` are convergence to Marton (Vrana Prop 3.4), not asymptotic upper bounds.
- **Named H₅(U):** N=120, edges 720, α=25 exact (HiGHS gap 0), θ=30.0000000, **θ′=29.0018117<θ** (first strict finite type-class separation); still ≥α and far from e^{5λ}=55.9017; roots θ′^{1/5}=1.9610, θ^{1/5}=1.9744, e^λ=2.2361. **My independent full 120×120 SCS (`scripts/33`): θ=29.99999220, θ′=29.00183860, separation ≈0.998** — confirms finite-level separation (SCS matches w1 full SDP SCS; CLARABEL full attempt too slow). n=6 type α=45 exact, θ≈45.000308, θ′≈45.0000; n=7 types numerical only (w1 03c row 1 time-limited α=67 status 1, not exact — w5 flags).
- **Candidate F_{θ′}:** α≤θ′≤θ; graph-level cohom monotonicity of θ′ proved (pushforward Y=PXP^T, fibers cliques, X≥0; proof audited valid); uniform pin `F_{θ′}(C5,U)=log√5`; finite separation above. **NOT proved:** P1–P4 (concavity/subadditivity/P3), asymptotic gap lemma E′; θ′(G27)=9 fails ≤7 quality; as a pointwise θ-strengthening W32.3 forces f(C7)=θ even if spectral. No f(C7)<θ. **CONDITIONAL/OPEN, finite-level only.**

### 2.5 w2 other closures (exact kills)
- **Target closure** `f_β(G)=inf{β(T):G≤_cT}` equals β for monotone β (trivial); for β=Φ_box (recorded Φ_box(C7)=3, Φ_box≥α), `f_β(C7)=3`, but if submultiplicative then `f_β(C7²)≤9`, contradicting `f_β(C7²)≥α(C7²)=10` — **not submultiplicative**; cannot give all-n bound.
- **Catalysis:** submultiplicative F ⇒ sup transform =F; supermultiplicative ⇒ inf transform =F; θ,χ̄_f,H_f multiplicative ⇒ both=F; α/ρ₂ supermult ⇒ inf=α/ρ₂ (ρ₂(C5)=2<√5 invalid as Θ UB); sup at C5 ≥5/2>θ; `F^p` only p=1 valid (√θ(C5)=5^{1/4}=1.495<2); no new valid parameter.
- **Ordinary loopless hom-density monomials** `C n^b ∏ t_F(G)^{a_F}`, `t_F=hom/n^{|F|}`: t_F(K1)=0 for edge-F, t_F(K̄_m)=0 or 1, so finite nonzero at K1 forces all a=0; then M=C n^b, M(K1)=1 ⇒ C=1, cohom K_n≤_cK1≤_cK_n forces M(K_n)=1 ⇒ b=0, contradicting validity on K̄_m — **impossible**. (Exact t_K2: K1 0, K̄2 0, K2 1/2, K3 2/3, C5 3/5, C7 3/7.)
- **Operator norm** ‖I+A_G‖_op=1+ρ(A_G) exactly multiplicative but K̄_m→1<m; |V|/(1+ρ) at C5=5/3<2. Dead.

### 2.6 w5 certifications
Anchors PASS (no discrepancies); exact hom-density tables + multiplicativity + complement nonmultiplicativity (t(K2,C5̄)=2/5, t(K2,(C5²)̄)=16/25≠4/25; lead notes' 0.2/0.32 were |E|/n² — corrected in root docs); reflexive LP repro 3.5; disconnected-graph exact counterexamples; VSC recompute (C5 2.000000084/1.9999999998, C7 3.000000012/2.9999999956, C5² 5 exact sandwich, C7² 10.9367220726 CLARABEL / tight SCS 10.9367220403; Phase-1 w4 default SCS 10.936467412 was 2.5e-4 low); phi_box cert PASS; inertia PASS; ESH recheck PASS; asymmetric_corner PASS; phase2_audit_report lists discrepancies/tolerances. VSC is finite-level prior art only: non-submultiplicative trap VSC(C5)=2<√5 but VSC(C5²)=5>4.

## 3. Root-doc audit (README, LEDGER Q1–Q24, BLOCKER B1–B5, PHASE2_RESULTS, POD_REPORT, ROSTER)

- **No late overclaim / no solution:** all docs say no corridor movement, no new strict spectral point/closure below θ; finite-level values labelled numerical/tolerance-limited; F_{θ′} labelled LIVE finite-level only with G27 fail and P1–P4 open; tensor-root axioms open and value θ; no unproved all-n claim promoted. **VALID_FRAGMENT.**
- **S0 weighted-C5:** compliant; no relapse. BLOCKER B4: strict weighted-C5 gap gives new point only for weighted blow-up category, no C7 conclusion follows; PHASE2_RESULTS §4/§9.4: weighted-C5 reduction remains broken/not established (Phase 0 audit); w1 re-derives. ✓
- **F₂ wording:** no Phase-1 overclaims repeated; root docs only say "θ-tight rho2 closure"/"numerically θ-tight" in focus/evidence; no "not a spectral point" fact claim, no θ-tight theorem. ✓
- **Reflexive status/refutations:** Q1–Q7 correct and honest: exact multiplicativity proved; positive exponents killed; single negative killed; F≤5 exact identity → 3.5; larger-F sub-θ LP extremals explicitly falsified on disconnected graphs and monotonicity. ✓
- **Minor doc issues (not overclaims):**
  1. Root docs say "all 38 connected F≤5" (PHASE2_RESULTS §2.2, LEDGER Q5, POD_REPORT): there are **31** connected F≤5; 38 = 31 plus `C6,C7,C8,C9,P6,P7,P8`.
  2. Root docs/w5 say LP 3.5 is numerical, not an exact rational proof. For F≤5 it **is exact** via the identity `hom(F,C7^refl)=(7/6)hom(F,C6^refl)` for all 31 F (w2 + my scripts/32 exact integer check); the LP solve itself is numeric. Understated exactness, not overclaim.
  3. `w3 theta(C7²)` value 11.006930759 is 1.5e-5 above exact θ²=11.006915699 (`optimal_inaccurate`); ESH probes at 11.0069157 are closer; w5 flags.
  4. w1 n=7 type row in `03c` time-limited (α=67 status 1) — not exact; w5 flags.
  5. POD_REPORT typo "weighted-bloy-up".
- **POD_REPORT.md/json present** at 14:13:47 along with README/LEDGER/BLOCKER/PHASE2_RESULTS/ROSTER; 108 files at snapshot.

## 4. Files & receipts

| file | purpose |
| :--- | :--- |
| `README.md` | phase-2 rubric, Q_H section, carry-over, poll log, ledger |
| `submission.json` | 13 audited entries + 10 doc issues |
| `submission.md` | this narrative |
| `scripts/30_qh_calibrate.py` → `outputs/30_qh_calibration.{txt,json}` | independent Q_H calibration (8 graphs: degree26, θ vs θ³/7, α=4) |
| `scripts/31_reflexive_lp_check.py` → `outputs/31_reflexive_lp_check.{txt,json}` | independent bit-for-bit redo of lead 9-F LP (f(C7)=3.5) |
| `scripts/32_reflexive_extended_check.py` → `outputs/32_reflexive_extended_check.{txt,json}` | all 31 connected F≤5 from scratch; exact identity `hom(F,C7)/7=hom(F,C6)/6`; exact proof f(C7)≥3.5 |
| `scripts/33_theta_prime_type5.py` → `outputs/33_theta_prime_type5.{txt,json}` | independent full 120×120 SCS θ, θ′ on H₅(U) (29.9999922, 29.0018386; separation ≈0.998) |
| `scripts/34_build_submission_p2.py` | builds submission.json |
| `scripts/{00,02,03,04,20,22,poll}` | carried phase-0/1 harness; poller log `outputs/pod_s_poll.log` |

All runs pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. One independent full-SCS attempt on C7² (phase 2 not needed) and CLARABEL full 120×120 θ attempt were killed unfinished; not used.
