# c7-v-w2 — Phase 11 submission: Gibbs-coupling CE bound audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-103; tree-6be26c8968d658d3). **Target:** `runs/phase11/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 4 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7) exists. The Phase-11 Gibbs-coupling binary entropy target `M_bin(p)=Σp h_bin(p_x/m_n)−nΛln(1/s)≥c n` is REFUTED for every c>0 (even c=0) on exact global minimizers, notably uniform p=7^{-n} at s=u1 for all n≥2 and H^{⊗m} m≥2. The true entropy gap `H−L_n≥c n`, weak TRMI(β>0), collision/norm/H2 and PZ conditions remain OPEN/unrefuted; no proof and no certified-global counterexample; no n=2 global certificate in Pod E; no unconditional Θ bound; corridor unchanged.**

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P11-CE-BINARY-TARGET-REFUTED | M_bin≥c n for all global minimizers | **REFUTED** (uniform u1 n≥2; H²,H³,K⊥,p1^4) |
| P11-CAP-AWARE-PHI-S-BOUND | φ_s row bound proved; φ_s target also insufficient | **VALID_FRAGMENT** (rank bound valid; target false) |
| P11-TRUE-ENTROPY-GAP-TRMI-OPEN | true H−L≥c n / weak TRMI / collision/PZ | **CONDITIONAL/OPEN** (no proof, no counterexample) |
| P11-SLACK-POSITIVE-MARGINS-AUDIT | exact slack Δ; positive sparse margins; quadratic bound weak | **VALID_FRAGMENT** |
| P11-PRIOR-STATUS-AND-GLOBAL | phase7 conditional bounds, linear K⊥, phase6 refutations, α(Q_H²)=21, K1 unchanged | **PRIOR_ART** |
| P11-ROOT-DOCS-AUDIT | root correctly refutes CE target, keeps true gap open, no n2 global claim | **VALID_FRAGMENT** |

## 2. Verified receipts
- Uniform at u1 global for all n: r_n=(θ/7)^n, Λ_u=.5260475418; M n1 +.382019891,n2 −.0868324511,n3 −.5902503553,n4 −1.0392142113,n5 −1.4359405245,n6 −1.7965701274,n7 −2.1349530036,n8 −2.4604065110; c→−.3097697262. My `outputs/111_CE_uniform_check.txt`.
- H^k global: H² n6 M−.213077538,H³ n9−.671860654,H⁴ n12−1.182279,H⁶ n18−2.242245,H¹⁰ n30−4.293555. My `outputs/110_CE_Hpowers_check.txt`. K⊥ n4 −.40453350,n5 −.97400924; p1^4 n4 −.022906638.
- CE inequality valid but Δ large: H−L=M+Δ; uniform n2 Δ=1.580128; H×H Δ=.801146; actual H−L positive (.746648n uniform; k*.294035 H^k).
- φ_s(r)=h_bin(r) if r≥1−s else −rlnr−slns−(1−r−s)ln(1−r−s); H(Y|X)≥Σpφ_s≥Σp h_bin; Ψ uniform n1 +.382020,n2 +.376014,n3 +.002639,n4 −.394651,n5 −.768574,n6 −1.118733,H×H −.213078. φ_s insufficient.
- Positive sparse M_bin: H .117456(c .039152), Hdef .149966, S62 .247836, S65 .243936, p* .201101, n2 S20 .249466, p1 .242940, p2 .263733, p1⊗p2 .197735, p2⊗p2 .227417, n4 p1⊗H .033585 tightest. 36 rows 29 positive/7 nonpositive. Quadratic bound h_bin≥4ln2 t(1−t) verified; M_quad negative uniform/H×H −.215436.
- True gap/TRMI/PZ remain open; any c>0 ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via phase7. Conditional bounds unchanged (1/16→3.3141480544; 1/32→3.3161364819; .09→3.3121615592; β0→3.3127793430; .005→3.3174837906). K1 n=2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 OPEN; no n=2 global cert in Pod E; finite α(Q_H²)=21 theorem remains; phase6 TRMI(1/8)/KKT refutations/phase5 stationary theorem stand; no unconditional Θ; corridor unchanged.
- Root docs honest: CE target REFUTED; true gap open; φ_s insufficient; no overclaim; w5 PASS7/7; n=2 global not claimed.

Deliverables: README.md, submission.json, submission.md, scripts/60,120+carried, outputs/110,111 receipts,pod_e_poll.log,pod_e_snapshot_final.json. All runs pinned.
